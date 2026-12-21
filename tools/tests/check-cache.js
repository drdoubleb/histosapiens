// Exercise the real --quick runner on a tiny slide, without touching the
// working build or its cache. Run with node tools/tests/check-cache.js.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {spawnSync}=require('node:child_process');
const dir=fs.mkdtempSync(path.join(os.tmpdir(),'histo-checks-'));
const file=name=>path.join(dir,name),write=(name,s)=>fs.writeFileSync(file(name),s);
function check(reused,env={}){
  const r=spawnSync(process.execPath,['tools/check.js','--quick'],{cwd:dir,encoding:'utf8',env:{PATH:process.env.PATH,...env}});
  assert.equal(r.status,0,r.stderr+r.stdout);
  assert.match(r.stdout,/check: passed/);
  assert.match(r.stdout,/fresh stop check/);
  assert.equal(r.stdout.includes('Reused 2 deterministic'),reused,r.stdout);
  assert.equal(fs.readFileSync(file('index.html'),'utf8'),fs.readFileSync(file('viewer.html'),'utf8'))
}
try{
  for(const name of ['build','src/viewer','tools'])fs.mkdirSync(file(name),{recursive:true});
  for(const name of ['check.js','check-cache.js','lib.js'])fs.copyFileSync(path.join(__dirname,'..',name),file('tools/'+name));
  write('build.js',`const fs=require('node:fs');
    fs.copyFileSync('viewer.html','index.html');
    fs.copyFileSync('src/slide.js','build/engine.js');
    if(process.argv.includes('--check'))console.log('check: 1 tiles compared, 0 differ')`);
  write('viewer.html','STOPS=[1\n];');
  write('src/slide.js','slide');
  write('src/viewer/landmarks.json','[]');
  write('tools/fuzz.js',"console.log('samples 1 bad 0')");
  write('tools/stops.js',"console.log('fresh stop check')");
  write('README.md','tour has 1 stops');
  check(false);
  write('viewer.html','changed layout STOPS=[1\n];');
  check(true);
  check(false,{STAIN:'p57'});
  for(const [name,s] of [['src/slide.js','changed'],['viewer.html','STOPS=[2\n];'],['src/viewer/landmarks.json','[1]'],
    ['tools/fuzz.js',"console.log('samples 2 bad 0')"],['build/engine.js','stale'],['build/checks.json','corrupt']]){
    write(name,s);check(false)
  }
  check(true);
  console.log('Engine check cache passed for viewer edits, changed inputs, overrides and stale or damaged files.')
}finally{fs.rmSync(dir,{recursive:true,force:true})}
