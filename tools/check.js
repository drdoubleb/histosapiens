// The checks to run before opening a pull request, in one command, with a summary at the end.
//   node tools/check.js           the build, random samples, tile test, scan, tour stops, anatomy and case tests, comparison with the reference build, the page without workers, page size
//   node tools/check.js --viewer  also the browser tests for navigation, labels, cases and links
//   node tools/check.js --full    all of the above plus zoom audits and set-up time
//   node tools/check.js --quick   only the build, random samples and tour stops
//   node tools/check.js --cases skinscc ka [--related]   build and test the named cases during development
//   ... --fresh                   skip cached results except in --cases mode, which always runs fresh
// Run `node tools/ref.js` first (after fetching main) so there is a reference build to compare with; without one those steps are skipped.
// The README's numbers, the case and tour stops and the random samples come first. If one of them fails the run ends there, because the slide or
// the README has to change and everything would run again. Any later failure lets the rest finish, so that one run shows them all.
// Checks that pass are kept (check-cache.js) even if another fails, and are not run again until something they read has changed.
// Browser steps are skipped if Playwright is not installed. Exits 1 if anything that must hold does not.
const cache=require('./check-cache.js');
const {spawn,execFileSync}=require('child_process'),fs=require('fs'),os=require('os'),path=require('path'),zlib=require('zlib'),{ROOT,BUILD,REF,hasRef,stops,PLANES}=require('./lib.js');
const has=f=>process.argv.includes(f),full=has('--full'),quick=has('--quick'),fresh=has('--fresh'),viewer=full||has('--viewer');
const focused=has('--cases');
if(has('--related')&&!focused)throw Error('Use --related with --cases');
if(focused&&(quick||viewer||fresh))throw Error('Use --cases separately from --quick, --viewer, --full and --fresh');
if(quick&&viewer)throw Error('Use --quick alone, without --viewer or --full');
// One check for each processor core. Each takes up to about half a gigabyte, and a browser more, so allow 2 GB of memory for each.
const JOBS=Math.max(1,Number(process.env.CHECK_JOBS)||Math.min(os.availableParallelism(),8,Math.floor(os.totalmem()/2**31)));

// One script for each organ, tissue or case: tools/<name>.js. It passes if it exits 0, and its last line goes in the summary. Add new ones here.
const TESTS=`detail coverings urethra venous alveoli bowel glands gastric gastric-vessels abdominal-vessels hepatic sinusoids tests/liver tests/liver-masses tests/liver-hilar tests/liver-zoom tests/liver-cells pancreatobiliary splenic colonic
  adipose skin hair tests/hair-rows tests/scalp sebaceous apocrine receptors subcutis bone myology spine ball forearm hand knee foot pelvis renal tests/renal tests/gonadal urinary ovary uterine tubal
  spermatic seminal ejaculatory prostatic prostate glomeruli tests/glomerular mammary thyroid endocrine immune lymphoid marrow stroma peripheral microvessels optic papilla
  tests/endocarditis tests/pfe tests/myxoma valves maturation nephron sweat ileocecal retinal ciliary lashes cortical sulci hippocampus diencephalon galen cerebellum medulloblastoma brainstem cord pia neck ear eye
  head-glands larynx oral sinonasal conduction cardiac-valves endocardium thoracic-vessels bronchi thoracic-airway pulmonary chest-wall mediastinum
  nodes landmarks tests/gut-lining tests/codes tests/quiz tests/lists tests/biopsy pathology library-scale pathology-memory fl-stains tests/breast tests/centrocytes tests/small-b chl-stains tests/nlphl tests/plasmablastic tests/mastocytosis tests/mastocytoma reactive tb giardia infections hgsc stic tests/cervix placenta moles gestational tests/mitosis tests/colon-nuclei tests/bowel-catenin tests/whole-cells tests/vessel-nuclei tests/sections mfs lgfms tests/wdlps tests/desmoid derm scc ibd celiac
  alzheimers tests/lewy tests/caa tests/stroke tests/glioma tests/meningitis oa tests/ra tests/ra-nodule tests/psoriasis tests/eczema tests/psa tests/bone-density tests/graves tests/muscle tests/fvptc tests/urothelial tests/aplastic tests/hip-fracture tests/gout tests/cppd mpn mpn-blood mpn-fibrosis mpn-spleen histio syndromes tests/men tests/how`.split(/\s+/);
const BROWSER=['viewer','labels','atlas','cases','links','library-ui','tests/gestational','tests/how-page','tests/theme','tests/quiz-page','tests/own-page','tests/biopsy-page','tests/electron-page'],SCANS=8;
const ORDER=['build','fuzz','tiles','scan','tour stops',...TESTS,'diff','noworker',...BROWSER,'lod','set-up','reference','page','tour length'];

const T0=Date.now(),rows=[],live=new Set(),tool=f=>path.join(__dirname,f+'.js');
const ENDS=['page','tour length','tour stops','pathology','landmarks','fuzz','build --check'];   // a failure of one of these ends the run, except with --quick
let failed=false,ended=false,reused=0;
const row=(name,text,ok)=>{rows.push([name,text,ok===undefined?'':ok?'ok':'FAILED']);if(ok===false){failed=true;if(!quick&&ENDS.includes(name))ended=true}};
for(const s of ['SIGINT','SIGTERM'])process.on(s,()=>{for(const p of live)p.kill();process.exit(1)});

const LISTS=/^(diff|zoom)/;   // these are read, not only passed: print them whole, and again when they are reused
const print=(name,note,out)=>{const L=out.trim().split('\n');console.log('\n=== '+name+'  ('+note+')\n'+(L.length>30&&!name.startsWith('diff')?L.slice(0,8).concat('   ...',L.slice(-18)):L).join('\n'))};
// The line for the summary: the last one, or the error if the script failed with one.
const result=(code,out)=>{const L=out.trim().split('\n');return {code,out,last:code!==0&&L.find(l=>/^\w*Error\b.*: ./.test(l))||L[L.length-1]}};
const run=(name,args,env)=>new Promise(res=>{const t0=Date.now(),p=spawn(process.execPath,args,{cwd:ROOT,env:Object.assign({},process.env,env||{})});let out='';live.add(p);
  p.stdout.on('data',d=>out+=d);p.stderr.on('data',d=>out+=d);
  p.on('close',code=>{live.delete(p);print(name,((Date.now()-t0)/1000).toFixed(0)+' s',out);res(result(code,out))})});
// The same for a check of the engine alone, which may use the result of an earlier run.
async function checked(name,args){
  const key=cache.key(args),old=fresh?undefined:cache.get(name,key);
  if(old!==undefined){reused++;if(LISTS.test(name))print(name,'reused',old);else console.log('=== '+name+' (reused)');return result(0,old)}
  const r=await run(name,args);
  if(r.code===0)cache.put(name,args,key,r.out);
  return r}

(async()=>{
  if(fresh)cache.clear();
  { // the build, alone: nothing else may read build/ while it is being written
    const r=await run('build',['build.js']);if(r.code!==0){row('build','did not finish',false);return summary()}
  }
  // A partial run never reads or populates the comprehensive result cache.
  if(focused){
    const r=await run('selected cases',[tool('pathology'),...process.argv.slice(2)],{BUILD:path.join(ROOT,'build')});
    row('selected cases',r.last,r.code===0);
    return summary()
  }
  { // page size and the two numbers the README quotes
    const html=fs.readFileSync(path.join(ROOT,'index.html'));let gz;try{gz=execFileSync('gzip',['-9','-c',path.join(ROOT,'index.html')],{maxBuffer:1<<26}).length}catch(e){gz=zlib.gzipSync(html,{level:9}).length}   // the README's figure is from gzip -9; Node's own zlib comes out about 1% larger
    const kb=v=>Math.round(v/1000),readme=fs.readFileSync(path.join(ROOT,'README.md'),'utf8');
    const m=readme.match(/about (\d+) KB, or (\d+) KB compressed/),s=readme.match(/tour has (\d+) stops/),n=stops().length;
    row('page',html.length.toLocaleString('en-US')+' bytes, '+gz.toLocaleString('en-US')+' compressed = '+kb(html.length)+' KB / '+kb(gz)+' KB'+(m?'; README says '+m[1]+' / '+m[2]:''),m?(+m[1]===kb(html.length)&&+m[2]===kb(gz)):undefined);
    if(s)row('tour length',n+' stops; README says '+s[1],+s[1]===n)
  }
  const ref=hasRef(),first=[],rest=[],alone=[];
  // With the same engine and default settings, the reference's stops and the comparison would only repeat what is known.
  const same=ref&&!fresh&&cache.usable()&&fs.readFileSync(path.join(BUILD,'engine.js')).equals(fs.readFileSync(path.join(REF,'engine.js')));
  const test=name=>async()=>{const r=await checked(name,[tool(name)]);row(name,r.last,r.code===0)};

  first.push(async()=>{const r=await checked('fuzz',[tool('fuzz')]),m=r.out.match(/samples (\d+) bad (\d+)/);row('fuzz',m?m[1]+' samples, '+m[2]+' bad':'did not finish',r.code===0&&!!m)});
  if(!quick)first.push(test('pathology'),test('landmarks'));
  // Then the long ones, so that the short ones fill the gaps at the end.
  rest.push(async()=>{const r=await checked('build --check',['build.js','--compare']),m=r.out.match(/check: (\d+) tiles compared, (\d+) differ/);
    row('build --check',m?m[1]+' tiles compared, '+m[2]+' differ':'did not finish',r.code===0&&!!m&&m[2]==='0')});
  first.push(async()=>{const count=o=>[(o.match(/<<</g)||[]).length,(o.match(/FIND FAILED/g)||[]).length],r=await run('tour stops',[tool('stops')]),[fl,ff]=count(r.out);
    let t=stops().length+' stops, '+fl+' flagged as mostly empty, '+ff+' not found';
    const ok=r.code===0&&ff===0;
    if(same)t+='  (identical reference engine)';
    // A new target may be absent from the older anatomy. Report that
    // comparison separately. Only the current slide must find every stop.
    else if(ref){
      const q=await run('tour stops, reference build',[tool('stops')],{BUILD:REF}),[flags,misses]=count(q.out);
      t+=q.code===0||misses?'  (reference: '+flags+' flagged, '+misses+' not found)':'  (reference check failed)'
    }
    row('tour stops',t,ok)});
  if(!quick){
    const parts=[];
    for(let k=1;k<=SCANS;k++)rest.push(async()=>{const r=await checked('scan '+k+'/'+SCANS,[tool('scan'),'--part',k+'/'+SCANS]),m=r.out.match(/scan: tiles (\d+) bad (\d+)/);
      parts.push(m&&(r.code===0||+m[2])?[+m[1],+m[2]]:null);
      if(parts.length===SCANS){const ok=parts.every(Boolean),sum=i=>parts.reduce((n,v)=>n+v[i],0);row('scan',ok?sum(0)+' tiles, '+sum(1)+' bad':'did not finish',ok&&sum(1)===0)}});
    if(viewer)for(const name of BROWSER)rest.push(async()=>{
      const r=await run(name,[tool(name)]);
      if(r.code===3)row(name,'skipped: playwright is not installed');else row(name,r.last,r.code===0)});
    if(same)row('diff','working and reference engines are byte-identical',true);
    else if(ref)rest.push(async()=>{const r=await checked('diff against the reference',[tool('diff')]);row('diff',r.last.replace(/^diff: /,'')+'   (read the list above)',r.code===0?undefined:false)});
    if(full)for(const [pl,sx] of [[0,0],[0,1],[1,0],[1,1],[2,0]])rest.push(async()=>{const r=await checked('zoom-level audit, '+PLANES[pl]+(sx?' male':' female'),[tool('lod'),String(pl),String(sx),'12'].concat(ref?['--ref']:[]));
      row('lod '+PLANES[pl]+(sx?' m':' f'),r.last.replace(/^lod: /,''),r.code===0?undefined:false)});
    rest.push(async()=>{const r=await checked('tile test',[tool('tiles')]),m=r.out.match(/tiles: tiles (\d+) samples (\d+) mismatches (\d+) \| repeated samples (\d+) not repeatable (\d+)/);
      row('tiles',m?m[1]+' tiles, '+m[3]+' pixels that depend on their tile; '+m[4]+' repeated samples, '+m[5]+' not repeatable':'did not finish',r.code===0&&!!m)});
    rest.push(async()=>{const r=await run('page without workers',[tool('noworker'),'throw']);
      if(r.code===3)row('noworker','skipped: playwright is not installed');else{const m=r.out.match(/noworker: missing (\d+) errors (\d+)/);row('noworker',m?'missing '+m[1]+', page errors '+m[2]:'did not finish',r.code===0&&!!m)}});
    for(const name of TESTS)if(name!=='pathology'&&name!=='landmarks')rest.push(test(name))
  }
  // A timing means nothing beside other work.
  if(full)alone.push(async()=>{const r=await run('set-up time',[tool('time'),'setup']);row('set-up',r.out.trim().split('\n').map(l=>l.replace(/\s+/g,' ')).join('; '),r.code===0?undefined:false)});
  if(!ref)row('reference','no reference build: diff'+(full?', audit comparison':'')+' skipped (node tools/ref.js)');

  const total=first.length+rest.length+alone.length,q=[...first,...rest];let open=first.length,done=0;
  const stop=()=>{for(const p of live)p.kill();summary(total-done)};
  if(ended)return stop();
  await Promise.all(Array.from({length:JOBS},async()=>{
    while(q.length&&!(ended&&q.length<=rest.length)){   // once a quick check has failed, start only the other quick ones
      const job=q.shift();await job();done++;
      if(first.includes(job))open--;
      if(ended&&!open)return stop()}}));
  for(const job of alone)await job();
  summary()})();

function summary(left){
  const at=r=>ORDER.findIndex(k=>r[0].startsWith(k)),w=Math.max(...rows.map(r=>r[0].length));
  rows.sort((a,b)=>at(a)-at(b)||(a[0]<b[0]?-1:1));
  console.log('\n=== summary  ('+((Date.now()-T0)/60000).toFixed(1)+' minutes, up to '+JOBS+' at a time)');
  if(reused)console.log('  Reused '+reused+' engine checks that passed before with identical inputs. Use --fresh to run everything again.');
  for(const r of rows)console.log('  '+r[0].padEnd(w+2)+r[1]+(r[2]?'   '+r[2]:''));
  if(left)console.log('\n  Stopped early: the other '+left+' checks did not run or finish. Correct the failure above and run this again.');
  console.log(failed?'\ncheck: FAILED':'\ncheck: passed');process.exit(failed?1:0)}
