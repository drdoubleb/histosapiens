// Run a normal check on an isolated copy, including edits not yet committed.
// Once the snapshot is ready the original page can be edited and rebuilt.
//   node tools/snapshot.js --viewer
const fs=require('node:fs'),path=require('node:path'),{spawnSync}=require('node:child_process');
const {createHash}=require('node:crypto');
const root=path.resolve(__dirname,'..'),out=path.join(root,'out');
const inputs=['build.js','README.md','viewer.html','src','tools'];
function files(base){
  return inputs.concat(['build/ref/build/engine.js','build/ref/REF'].filter(name=>fs.existsSync(path.join(base,name))))
}
function digest(base){
  const hash=createHash('sha256');
  function add(name){
    const file=path.join(base,name),s=fs.lstatSync(file);
    if(s.isDirectory()){
      for(const child of fs.readdirSync(file).sort())add(path.join(name,child));
    }else if(s.isFile()){
      hash.update(JSON.stringify([name,s.size])).update(fs.readFileSync(file))
    }else throw Error('Expected a regular source file: '+name)
  }
  for(const name of files(base))add(name);
  return hash.digest('hex')
}
function run(dir,args){
  const id=digest(root),tag=id.slice(0,12);
  for(const name of files(root))fs.cpSync(path.join(root,name),path.join(dir,name),{recursive:true});
  if(digest(dir)!==id||digest(root)!==id)throw Error('Inputs changed during copy. Start the snapshot again.');
  const build=path.join(dir,'build');
  fs.mkdirSync(build,{recursive:true});
  // Only the snapshot writes here. Reuse deterministic results using check.js's
  // input keys. Never publish them to a working build being edited concurrently.
  const local=path.join(build,'checks.json'),saved=path.join(out,'snapshot-checks.json');
  const seed=[saved,path.join(root,'build','checks.json')].filter(p=>fs.existsSync(p))
    .sort((a,b)=>fs.statSync(b).mtimeMs-fs.statSync(a).mtimeMs)[0];
  if(seed&&!args.includes('--fresh'))fs.copyFileSync(seed,local);
  console.log('Snapshot '+tag+' ready. You can now edit and rebuild the working slide.');
  const result=spawnSync(process.execPath,['tools/check.js',...args],{cwd:dir,stdio:'inherit'});
  if(result.error)throw result.error;
  if(!args.includes('--cases')&&fs.existsSync(local))fs.renameSync(local,saved);
  if(result.status!==0){
    console.error('Snapshot '+tag+' failed or stopped.');return 1
  }
  if(digest(root)!==id){
    console.warn('Snapshot '+tag+' passed. Working inputs changed and have not been verified by this run.');return 2
  }
  console.log('Snapshot '+tag+' passed. Working inputs still match.');return 0
}
if(process.env.BUILD||process.env.REF)throw Error('Unset BUILD and REF to use isolated checks.');
fs.mkdirSync(out,{recursive:true});
const dir=fs.mkdtempSync(path.join(out,'snapshot-'));
try{process.exitCode=run(dir,process.argv.slice(2))}
finally{fs.rmSync(dir,{recursive:true,force:true})}
