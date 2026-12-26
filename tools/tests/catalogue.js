// Exercise the actual assembly path in a small copy with no slide geometry.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {spawnSync}=require('node:child_process'),{ROOT}=require('../lib');
const root=fs.mkdtempSync(path.join(os.tmpdir(),'histo-catalogue-'));
const file=p=>path.join(root,p),put=(p,s)=>fs.writeFileSync(file(p),s),copy=p=>fs.copyFileSync(path.join(ROOT,p),file(p));
function build(error){
  const run=spawnSync(process.execPath,['build.js'],{cwd:root,encoding:'utf8'});
  if(!error)assert.equal(run.status,0,run.stderr);
  else{assert.notEqual(run.status,0);assert.match(run.stderr,error)}
}
try{
  for(const d of ['tools','src/pathology','src/viewer'])fs.mkdirSync(file(d),{recursive:true});
  for(const p of ['build.js','src/08_pathology.js','src/assemble.cjs','tools/debug.js'])copy(p);
  fs.cpSync(path.join(ROOT,'src/playground'),file('src/playground'),{recursive:true});
  for(const name of ['01_core','08_section','08scc'])put('src/'+name+'.js','');
  put('viewer.html','/*__ENGINE__*/');
  put('src/09_api.js','const API=[...pathologyLibrary().values()];');
  for(const p of ['atlas','library','links'])put('src/viewer/'+p+'.js','');
  put('src/viewer/landmarks.json','[]');
  put('src/pathology/200-focus.js',"const id='focus';register([{id,stops:[{id:'cells'}]}]);");
  put('src/pathology/100-pair.js',"const id='pair';register([{id,members:['focus']}]);");
  build();
  const normal=fs.readFileSync(file('index.html'),'utf8');
  const catalogue=require(file('build/engine.js'))();
  assert.deepEqual(catalogue,require(file('tools/debug.js')).API);
  assert.deepEqual(catalogue.map(c=>c.id),['pair','focus']);
  assert.deepEqual(catalogue[0].stops,[{id:'cells'}]);
  for(const [entry,error] of [
    ["id:'pair',stops:[]",/duplicate case ID pair/],
    ["id:'one',stops:[{id:'a'},{id:'a'}]",/duplicate finding a/],
    ["id:'two',stops:[{id:'a'}],compareWith:'missing'",/unknown case missing/],
    ["id:'three',stops:[{id:'a'}],normalCase:'focus'",/reference shadows case focus/]
  ]){
    put('src/pathology/300-bad.js','register([{'+entry+'}]);');
    build(error);assert.equal(fs.readFileSync(file('index.html'),'utf8'),normal)
  }
  console.log('Catalogue assembly passed for file order, scope, shared findings, the debugger and invalid links.')
}finally{fs.rmSync(root,{recursive:true,force:true})}
