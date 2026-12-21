// Only deterministic engine checks may use this local cache. Record the
// inputs the tools actually read, including uncommitted files. The viewer's
// HTML, links and interaction tests always run against a newly built page.
const fs=require('fs'),path=require('path'),{createHash}=require('crypto');
const {ROOT,BUILD}=require('./lib.js');
const file=path.join(BUILD,'checks.json');
const hash=data=>createHash('sha256').update(data).digest('hex');
const engineHash=()=>hash(fs.readFileSync(path.join(BUILD,'engine.js')));
function inputs(){
  if(['BUILD','REF','PLANE','SEX','PATHOLOGY','REF_PATHOLOGY','STAIN','REF_STAIN','NODE_OPTIONS'].some(k=>process.env[k]!==undefined))return null;
  const files=['build.js','src/viewer/landmarks.json'];
  for(const dir of ['src','tools']){
    for(const name of fs.readdirSync(path.join(ROOT,dir)).sort())if(name.endsWith('.js'))files.push(dir+'/'+name)
  }
  // The build, fuzz and anatomy tests read the same raw STOPS array.
  // stops.js also reads locateIn, so that check is always run separately.
  const stops=fs.readFileSync(path.join(ROOT,'viewer.html'),'utf8').match(/STOPS=\[([\s\S]*?)\n\];/)[0];
  return hash(JSON.stringify([process.versions,process.platform,process.arch,process.execArgv,stops,
    files.map(f=>[f,hash(fs.readFileSync(path.join(ROOT,f)))])]))
}
function load(key){
  if(!key)return;
  try{
    const {digest,results}=JSON.parse(fs.readFileSync(file,'utf8'));
    if(results&&Object.hasOwn(results,'build --check')&&digest===hash(key+engineHash()+JSON.stringify(results)))return results
  }catch{} // missing, truncated or obsolete cache: run the checks
}
function save(key,engine,results){
  if(!key||key!==inputs()||engine!==engineHash())return;
  const digest=hash(key+engine+JSON.stringify(results)),tmp=file+'.'+process.pid;
  fs.writeFileSync(tmp,JSON.stringify({digest,results}));
  fs.renameSync(tmp,file)
}
// A failed or interrupted forced rerun must not leave the previous pass active.
function clear(){fs.rmSync(file,{force:true})}
module.exports={inputs,engineHash,load,save,clear};
