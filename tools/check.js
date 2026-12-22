// The checks to run before opening a pull request, in one command, with a summary at the end.
//   node tools/check.js           build --check, fuzz, tile test, scan, tour stops, comparison with the reference build, the page without workers, page size
//   node tools/check.js --viewer  also the browser tests for navigation, labels, cases and links
//   node tools/check.js --full    all of the above plus zoom audits and set-up time, ignoring previous results
//   node tools/check.js --quick   only build --check, fuzz and tour stops
// Run `node tools/ref.js` first (after fetching main) so there is a reference build to compare with; without one those steps are skipped.
// Browser steps are skipped if Playwright is not installed. Exits 1 if anything that must hold does not.
const cache=require('./check-cache.js');
const {spawn,execFileSync}=require('child_process'),fs=require('fs'),path=require('path'),zlib=require('zlib'),{ROOT,BUILD,REF,hasRef,stops,PLANES}=require('./lib.js');
const full=process.argv.includes('--full'),quick=process.argv.includes('--quick'),tool=f=>path.join(__dirname,f),rows=[];let failed=false;
const viewer=full||process.argv.includes('--viewer');
let reused=0;
if(quick&&viewer)throw Error('Use --quick alone, without --viewer or --full');
const run=(name,args,env)=>new Promise(res=>{const t0=Date.now(),p=spawn(process.execPath,args,{cwd:ROOT,env:Object.assign({},process.env,env||{})});let out='';
  p.stdout.on('data',d=>out+=d);p.stderr.on('data',d=>out+=d);
  p.on('close',code=>{const L=out.trim().split('\n');console.log('\n=== '+name+'  ('+((Date.now()-t0)/1000).toFixed(0)+' s)\n'+(L.length>30&&name!=='diff against the reference'?L.slice(0,8).concat('   ...',L.slice(-18)):L).join('\n'));res({code,out,last:L[L.length-1]||''})})});
const row=(name,text,ok)=>{rows.push([name,text,ok===undefined?'':ok?'ok':'FAILED']);if(ok===false)failed=true};
async function pool(jobs,n){const q=jobs.slice();await Promise.all(Array.from({length:n},async()=>{while(q.length)await q.shift()()}))}

(async()=>{
  const key=cache.inputs();
  let results={};
  if(full&&key)cache.clear();
  if(!full&&cache.load(key)){
    // Even a viewer-only edit must rebuild index.html. Check the generated
    // engine again before accepting any results from the previous run.
    const r=await run('build',['build.js']);
    if(r.code!==0){row('build','did not finish',false);summary();return}
    results=cache.load(key)||{}
  }
  const checked=async(name,args)=>{
    if(Object.hasOwn(results,name)){
      const out=results[name];
      reused++;
      console.log('=== '+name+' (reused, identical engine and check inputs)');
      return {code:0,out,last:out.trim().split('\n').pop()}
    }
    const r=await run(name,args);
    if(r.code===0)results[name]=r.out;
    return r
  };
  { // the build, alone: nothing else may read build/ while it is being written
    const r=await checked('build --check',['build.js','--check']),m=r.out.match(/check: (\d+) tiles compared, (\d+) differ/);
    row('build --check',m?m[1]+' tiles compared, '+m[2]+' differ':'did not finish',r.code===0&&!!m&&m[2]==='0');if(r.code!==0||!m){summary();return}
  }
  const engine=key&&cache.engineHash(),ref=hasRef(),jobs=[];
  // stops.js loads the current route for both builds. With identical engine
  // files and default settings it would execute the very same test twice.
  const same=ref&&!full&&key&&fs.readFileSync(path.join(BUILD,'engine.js')).equals(fs.readFileSync(path.join(REF,'engine.js')));
  if(!quick)for(const name of ['detail','coverings','urethra','venous','alveoli','bowel','glands','gastric','gastric-vessels','abdominal-vessels','hepatic','sinusoids','pancreatobiliary','splenic','colonic','adipose','skin','hair','sebaceous','apocrine','receptors','subcutis','bone','myology','spine','ball','forearm','hand','knee','foot','pelvis','renal','urinary','ovary','uterine','tubal','spermatic','seminal','ejaculatory','prostatic','prostate','glomeruli','mammary','thyroid','endocrine','immune','lymphoid','marrow','stroma','peripheral','microvessels','optic','papilla','valves','maturation','nephron','sweat','ileocecal','retinal','ciliary','lashes','cortical','sulci','hippocampus','diencephalon','cerebellum','brainstem','cord','neck','ear','eye','head-glands','larynx','oral','sinonasal','conduction','cardiac-valves','endocardium','thoracic-vessels','bronchi','thoracic-airway','pulmonary','chest-wall','mediastinum','nodes','landmarks','pathology','library-scale','fl-stains','chl-stains','reactive','tb','giardia','hgsc','stic','placenta','moles','gestational','mfs','lgfms','derm','ibd','celiac','alzheimers','oa','mpn','mpn-blood','mpn-fibrosis','mpn-spleen','histio']){
    jobs.push(async()=>{const r=await checked(name,[tool(name+'.js')]);row(name,r.last,r.code===0)})}
  jobs.push(async()=>{const r=await checked('fuzz',[tool('fuzz.js')]),m=r.out.match(/samples (\d+) bad (\d+)/);row('fuzz',m?m[1]+' samples, '+m[2]+' bad':'did not finish',r.code===0&&!!m)});
  if(!quick)jobs.push(async()=>{const r=await checked('tile test',[tool('tiles.js')]),m=r.out.match(/tiles: tiles (\d+) samples (\d+) mismatches (\d+) \| repeated samples (\d+) not repeatable (\d+)/);
    row('tiles',m?m[1]+' tiles, '+m[3]+' pixels that depend on their tile; '+m[4]+' repeated samples, '+m[5]+' not repeatable':'did not finish',r.code===0&&!!m)});
  if(!quick)jobs.unshift(async()=>{const r=await checked('scan',[tool('scan.js')]),m=r.out.match(/scan: tiles (\d+) bad (\d+)/);row('scan',m?m[1]+' tiles, '+m[2]+' bad':'did not finish',r.code===0&&!!m)});
  jobs.push(async()=>{const count=o=>[(o.match(/<<</g)||[]).length,(o.match(/FIND FAILED/g)||[]).length],r=await run('tour stops',[tool('stops.js')]),[fl,ff]=count(r.out);
    let t=stops().length+' stops, '+fl+' flagged as mostly empty, '+ff+' not found';
    const ok=r.code===0&&ff===0;
    if(same)t+='  (identical reference engine)';
    // A new target may be absent from the older anatomy. Report that
    // comparison separately. Only the current slide must find every stop.
    else if(ref){
      const q=await run('tour stops, reference build',[tool('stops.js')],{BUILD:REF}),[flags,misses]=count(q.out);
      t+=q.code===0||misses?'  (reference: '+flags+' flagged, '+misses+' not found)':'  (reference check failed)'
    }
    row('tour stops',t,ok)});
  if(same&&!quick)row('diff','working and reference engines are byte-identical',true);
  else if(ref&&!quick)jobs.push(async()=>{const r=await run('diff against the reference',[tool('diff.js')]);row('diff',r.last.replace(/^diff: /,'')+'   (read the list above)',r.code===0?undefined:false)});
  if(!quick)jobs.push(async()=>{const r=await run('page without workers',[tool('noworker.js'),'throw']);
    if(r.code===3)row('noworker','skipped: playwright is not installed');else{const m=r.out.match(/noworker: missing (\d+) errors (\d+)/);row('noworker',m?'missing '+m[1]+', page errors '+m[2]:'did not finish',r.code===0&&!!m)}});
  if(viewer)for(const name of ['viewer','labels','atlas','cases','links','tests/gestational'])jobs.push(async()=>{
    const r=await run(name,[tool(name+'.js')]);
    if(r.code===3)row(name,'skipped: playwright is not installed');else row(name,r.last,r.code===0)});
  if(full){for(const [pl,sx] of [[0,0],[0,1],[1,0],[1,1],[2,0]])jobs.push(async()=>{const r=await run('zoom-level audit, '+PLANES[pl]+(sx?' male':' female'),[tool('lod.js'),String(pl),String(sx),'12'].concat(ref?['--ref']:[]));
      row('lod '+PLANES[pl]+(sx?' m':' f'),r.last.replace(/^lod: /,''),r.code===0?undefined:false)});
    jobs.push(async()=>{const r=await run('set-up time',[tool('time.js'),'setup']);row('set-up',r.out.trim().split('\n').map(l=>l.replace(/\s+/g,' ')).join('; '),r.code===0?undefined:false)})}
  await pool(jobs,Math.max(1,Number(process.env.CHECK_JOBS)||2));
  if(!ref)row('reference','no reference build: diff'+(full?', audit comparison':'')+' skipped (node tools/ref.js)');
  { // page size and the two numbers the README quotes
    const html=fs.readFileSync(path.join(ROOT,'index.html'));let gz;try{gz=execFileSync('gzip',['-9','-c',path.join(ROOT,'index.html')],{maxBuffer:1<<26}).length}catch(e){gz=zlib.gzipSync(html,{level:9}).length}   // the README's figure is from gzip -9; Node's own zlib comes out about 1% larger
    const kb=v=>Math.round(v/1000),readme=fs.readFileSync(path.join(ROOT,'README.md'),'utf8');
    const m=readme.match(/about (\d+) KB, or (\d+) KB compressed/),s=readme.match(/tour has (\d+) stops/),n=stops().length;
    row('page',html.length.toLocaleString('en-US')+' bytes, '+gz.toLocaleString('en-US')+' compressed = '+kb(html.length)+' KB / '+kb(gz)+' KB'+(m?'; README says '+m[1]+' / '+m[2]:''),m?(+m[1]===kb(html.length)&&+m[2]===kb(gz)):undefined);
    if(s)row('tour length',n+' stops; README says '+s[1],+s[1]===n)
  }
  if(!failed)cache.save(key,engine,results);
  summary()})();
function summary(){const ORDER=['build','fuzz','tiles','scan','tour stops','detail','coverings','urethra','venous','alveoli','bowel','glands','gastric','gastric-vessels','abdominal-vessels','hepatic','sinusoids','pancreatobiliary','splenic','colonic','adipose','skin','hair','sebaceous','apocrine','receptors','subcutis','bone','myology','spine','ball','forearm','hand','knee','foot','pelvis','renal','urinary','ovary','uterine','tubal','spermatic','seminal','ejaculatory','prostatic','prostate','glomeruli','mammary','thyroid','endocrine','immune','lymphoid','marrow','stroma','peripheral','microvessels','optic','papilla','valves','maturation','nephron','sweat','ileocecal','retinal','ciliary','lashes','cortical','sulci','hippocampus','diencephalon','cerebellum','brainstem','cord','neck','ear','eye','head-glands','larynx','oral','sinonasal','conduction','cardiac-valves','endocardium','thoracic-vessels','bronchi','thoracic-airway','pulmonary','chest-wall','mediastinum','nodes','landmarks','pathology','library-scale','fl-stains','chl-stains','reactive','tb','giardia','hgsc','stic','placenta','moles','gestational','mfs','lgfms','derm','ibd','celiac','alzheimers','oa','mpn','mpn-blood','mpn-fibrosis','mpn-spleen','histio','diff','noworker','viewer','labels','atlas','cases','links','tests/gestational','lod','set-up','reference','page','tour length'],at=r=>ORDER.findIndex(k=>r[0].startsWith(k));
  rows.sort((a,b)=>at(a)-at(b)||(a[0]<b[0]?-1:1));console.log('\n=== summary');const w=Math.max(...rows.map(r=>r[0].length));
  if(reused)console.log('  Reused '+reused+' deterministic engine checks with identical inputs. Use --full to rerun everything.');
  for(const r of rows)console.log('  '+r[0].padEnd(w+2)+r[1]+(r[2]?'   '+r[2]:''));console.log(failed?'\ncheck: FAILED':'\ncheck: passed');process.exit(failed?1:0)}
