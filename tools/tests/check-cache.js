// Exercise the real runner on a tiny slide, without touching the working
// build or its stored results. Run with node tools/tests/check-cache.js.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {spawnSync}=require('node:child_process');
const dir=fs.mkdtempSync(path.join(os.tmpdir(),'histo-checks-'));
const file=name=>path.join(dir,name),write=(name,s)=>fs.writeFileSync(file(name),s);
function run(args,env={}){
  const r=spawnSync(process.execPath,['tools/check.js',...args],{cwd:dir,encoding:'utf8',env:{PATH:process.env.PATH,...env}});
  return {ok:r.status===0,out:r.stdout+r.stderr}
}
// The checks reused by a --quick run, out of the comparison and the samples.
function quick(expected,{env,args=[],ok=true}={}){
  const r=run(['--quick',...args],env),reused=[...r.out.matchAll(/^=== (.*) \(reused\)$/gm)].map(m=>m[1]).sort();
  assert.equal(r.ok,ok,r.out);
  assert.match(r.out,ok?/check: passed/:/check: FAILED/);
  assert.match(r.out,/fresh stop check/);
  assert.deepEqual(reused,expected,r.out);
  assert.equal(fs.readFileSync(file('index.html'),'utf8'),fs.readFileSync(file('viewer.html'),'utf8'))
}
const both=['build --check','fuzz'],stopsScript="console.log('fresh stop check')";
try{
  for(const name of ['build','src/viewer','src/pathology','src/how','tools'])fs.mkdirSync(file(name),{recursive:true});
  for(const name of ['check.js','check-cache.js','lib.js'])fs.copyFileSync(path.join(__dirname,'..',name),file('tools/'+name));
  write('build.js',`const fs=require('fs');
    if(process.argv.includes('--compare'))console.log('check: 1 tiles compared, 0 differ');
    else{fs.copyFileSync('viewer.html','index.html');fs.copyFileSync('src/slide.js','build/engine.js')}`);
  write('viewer.html','STOPS=[1\n];');
  write('src/slide.js','slide');
  write('src/viewer/landmarks.json','[]');
  write('src/how/assemble.cjs','');
  write('tools/places.js','');
  write('tools/fuzz.js',"require('./places.js');console.log('samples 1 bad 0')");
  write('tools/stops.js',stopsScript);
  write('README.md','tour has 1 stops');
  quick([]);
  quick(both);
  // A change to the page alone runs nothing again. A changed test, or a file it loads, runs again by itself.
  // The slide and the tour are read by both.
  for(const [name,s,expected] of [
    ['viewer.html','changed layout STOPS=[1\n];',both],
    ['src/viewer/landmarks.json','[1]',both],
    ['tools/places.js','// changed',['build --check']],
    ['src/pathology/fixture.js','// new case source',['fuzz']],
    ['src/assemble.cjs','// new assembly rules',['fuzz']],
    ['tools/fuzz.js',"require('../src/viewer/landmarks.json');console.log('samples 2 bad 0')",['build --check']],
    ['src/viewer/landmarks.json','[2]',['build --check']],
    ['tools/fuzz.js',"require('fs');console.log('samples 1 bad 0')",['build --check']],
    ['src/how/recipes.js','// a file it might open',['build --check']],
    ['tools/places.js','// changed again',['build --check']],
    ['tools/fuzz.js',"require('../src/how/assemble.cjs');console.log('samples 1 bad 0')",['build --check']],
    ['src/how/recipes.js','// a file it draws with',['build --check']],
    ['tools/fuzz.js',"console.log('samples 1 bad 0')",['build --check']],
    ['src/slide.js','changed',[]],
    ['viewer.html','STOPS=[2\n];',[]],
    ['build/checks.json','corrupt',[]],
    ['build/checks.json','{"digest":"old","results":{"fuzz":"samples 1 bad 0"}}',[]]
  ]){write(name,s);quick(expected);quick(both)}
  quick([],{env:{STAIN:'p57'}});quick(both);
  // Node options are set for good on some machines: other options, other results.
  const env={NODE_OPTIONS:'--max-old-space-size=2048'};
  quick([],{env});quick(both,{env});
  quick([],{args:['--fresh']});
  quick(both);
  // A stored result that has been altered is not used.
  const stored=JSON.parse(fs.readFileSync(file('build/checks.json'),'utf8'));
  stored.fuzz.out='samples 3 bad 0';write('build/checks.json',JSON.stringify(stored));
  quick(['build --check']);
  // A failure keeps what passed beside it, and is itself never kept.
  write('src/slide.js','third');
  write('tools/stops.js',stopsScript+";console.log('FIND FAILED')");quick([],{ok:false});quick(both,{ok:false});
  write('tools/stops.js',stopsScript);quick(both);
  write('tools/fuzz.js',"console.log('samples 1 bad 1');process.exit(1)");
  quick(['build --check'],{ok:false});quick(['build --check'],{ok:false});
  write('tools/fuzz.js',"console.log('samples 1 bad 0')");
  // In a whole run a wrong number in the README ends it before any check.
  write('README.md','tour has 5 stops');
  let r=run([]);
  assert.ok(!r.ok);assert.match(r.out,/tour length.*FAILED/);assert.match(r.out,/Stopped early/);
  assert.doesNotMatch(r.out,/=== (fuzz|tour stops)/);
  // A failed case stop lets the other quick checks finish and starts no others.
  write('README.md','tour has 1 stops');
  write('tools/pathology.js',"throw Error('stop off target')");
  write('tools/landmarks.js',"console.log('landmarks passed')");
  r=run([],{CHECK_JOBS:'1'});
  assert.ok(!r.ok);assert.match(r.out,/pathology +Error: stop off target +FAILED/);assert.match(r.out,/landmarks +landmarks passed +ok/);
  assert.match(r.out,/fresh stop check/);assert.match(r.out,/Stopped early/);assert.doesNotMatch(r.out,/=== (scan|detail|build --check)/);
  // Any later failure lets the rest run: here every other script is missing.
  write('tools/pathology.js',"console.log('cases passed')");
  r=run([]);
  assert.ok(!r.ok);assert.doesNotMatch(r.out,/Stopped early/);
  for(const name of ['scan','tiles','detail','histio'])assert.match(r.out,new RegExp('^  '+name+' .*FAILED$','m'));
  assert.match(r.out,/pathology +cases passed +ok/);

  // A case selection must never masquerade as a full result, or vice versa.
  // Run the actual field checks on a one-colour model with a stain, a
  // syndrome and an unrelated case that throws if it is drawn.
  fs.copyFileSync(path.join(__dirname,'..','pathology.js'),file('tools/pathology.js'));
  write('viewer.html','STOPS=['+Array.from({length:40},(_,i)=>"{id:'s"+i+"',basic:true,sys:'test'}").join(',')+'\n];');
  write('src/slide.js',`module.exports=()=>{
    const f={id:'field',t:'Field',s:'Test',w:10,x:0,y:0,pl:0};
    const c={id:'one',name:'One',type:'test',system:'test',stops:[f],stains:['red']};
    const pathologies=[c,{...c,id:'two',compareWith:'one'},{...c,id:'pair',members:['one']},{...c,id:'skip'}];
    let active,stain;
    const rgb=()=>[active?1:0,stain?1:0,0];
    return {pathologies,stains:new Map([['red',{scope:'test'}]]),setPlane(){},setSex(){},
      setPathology(id){if(id==='unknown')throw RangeError();if(id==='skip')throw Error('unrelated case');active=id},
      setStain(id){if(id==='unknown')throw RangeError();stain=id},
      identify(){return {organ:'Test',part:'Test',rgb:rgb()}},
      renderTile(x,y,p,n,out){for(let i=0;i<n*n;i++)out.set([...rgb(),255],i*4)}
    }
  }`);
  const before=fs.readFileSync(file('build/checks.json'));
  r=run(['--cases','one,one','--related']);
  assert.ok(r.ok,r.out);assert.match(r.out,/3 cases, 6 fields, .*6 stain checks/);
  assert.doesNotMatch(r.out,/=== (fuzz|tour stops|scan)/);
  assert.deepEqual(fs.readFileSync(file('build/checks.json')),before);
  for(const args of [[],['missing'],['one','skip'],['one','--full']])assert.ok(!run(['--cases',...args]).ok);
  console.log('Check runner passed for reuse, changed inputs, overrides, damaged files, kept results and early stops.')
}finally{fs.rmSync(dir,{recursive:true,force:true})}
