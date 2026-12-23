const assert=require('node:assert/strict'),fs=require('node:fs'),os=require('node:os'),path=require('node:path');
const {spawnSync}=require('node:child_process');
const root=fs.mkdtempSync(path.join(os.tmpdir(),'slide-snapshot-'));
const file=name=>path.join(root,name),write=(name,s)=>fs.writeFileSync(file(name),s);
try{
  for(const p of ['src/pathology','tools','build/ref/build'])fs.mkdirSync(file(p),{recursive:true});
  for(const p of ['src/pathology/example.js','README.md','build.js','viewer.html','index.html','build/ref/build/engine.js','build/checks.json'])write(p,'original');
  fs.copyFileSync(path.join(__dirname,'../snapshot.js'),file('tools/snapshot.js'));
  write('tools/check.js',`
    const fs=require('fs'),assert=require('assert/strict');
    assert.equal(fs.readFileSync('build/ref/build/engine.js','utf8'),'original');
    assert.equal(fs.readFileSync('src/pathology/example.js','utf8'),'original');
    fs.writeFileSync('index.html','snapshot');fs.writeFileSync('build/checks.json','cache');
    if(process.argv.includes('--change'))fs.writeFileSync('../../src/pathology/example.js','new');
    if(process.argv.includes('--fail'))process.exit(1);
  `);
  const run=(...args)=>spawnSync(process.execPath,['tools/snapshot.js',...args],{cwd:root,encoding:'utf8'});
  assert.equal(run('--cases','example').status,0);
  assert.ok(!fs.existsSync(file('out/snapshot-checks.json')));
  assert.equal(run('--viewer').status,0);
  assert.equal(fs.readFileSync(file('out/snapshot-checks.json'),'utf8'),'cache');
  assert.equal(run('--fail').status,1);
  const stale=run('--change');
  assert.equal(stale.status,2);assert.match(stale.stderr,/inputs changed/);
  for(const name of ['index.html','build/checks.json'])assert.equal(fs.readFileSync(file(name),'utf8'),'original');
  assert.deepEqual(fs.readdirSync(file('out')),['snapshot-checks.json']);
  console.log('Snapshot isolation, stale results, failures and cleanup passed.')
}finally{fs.rmSync(root,{recursive:true,force:true})}
