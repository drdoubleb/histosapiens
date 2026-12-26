// The results check.js may use again. Each passing check is stored with a hash
// of what it reads: the built engine, its own script and every file that script
// loads, the tour stops, and Node with its options. A result is used only while all
// of that is the same, so an edit to one test runs that test again and an edit
// to the slide runs them all. Only deterministic engine checks belong here.
// The browser tests and timings are always run.
const fs=require('fs'),path=require('path'),{createHash}=require('crypto'),{createRequire}=require('module');
const {ROOT,BUILD,REF}=require('./lib.js');
const file=path.join(BUILD,'checks.json'),LIB=path.join(__dirname,'lib.js'),DEBUG=path.join(__dirname,'debug.js'),COMPARE=path.join(ROOT,'build.js');
const HOW=path.join(ROOT,'src','how','assemble.cjs');
const hash=data=>createHash('sha256').update(data).digest('hex');
const list=(dir,ext)=>fs.readdirSync(path.join(ROOT,dir)).filter(f=>f.endsWith(ext)).sort().map(f=>path.join(ROOT,dir,f));
// A setting that changes what the tools draw or compare with turns reuse off.
const usable=()=>!['BUILD','REF','PLANE','SEX','PATHOLOGY','REF_PATHOLOGY','STAIN','REF_STAIN'].some(k=>process.env[k]!==undefined);

// A script and everything it loads with require('./...'). A missing script counts as empty: running it reports the fault.
const text=f=>fs.existsSync(f)?fs.readFileSync(f,'utf8'):'';
function loads(script){
  const seen=new Set(),todo=[script];
  while(todo.length){
    const f=todo.pop();
    if(seen.has(f))continue;
    seen.add(f);
    if(f.endsWith('.js'))for(const m of text(f).matchAll(/require\(\s*['"](\.[^'"]*)['"]\s*\)/g))try{todo.push(createRequire(f).resolve(m[1]))}catch{} // named in a comment
  }
  return [...seen]
}
function key(args){
  if(!usable())return null;
  const files=new Set([path.join(BUILD,'engine.js')]);
  const src=[...list('src','.js'),...list('src/pathology','.js'),path.join(ROOT,'src','assemble.cjs')];
  let ref=args.includes('--ref');
  for(const f of loads(path.resolve(ROOT,args[0]))){
    files.add(f);
    if(f===LIB)continue;                                     // reads the engines and the tour stops, counted here
    if(f===DEBUG||f===COMPARE){src.forEach(f=>files.add(f));continue}   // read the plain source, and build.js the tour stops
    if(f===HOW){[...src,...list('src/how','')].forEach(f=>files.add(f));continue}   // the page that explains the drawing, with parts of the engine
    if(!f.endsWith('.js'))continue;
    const s=text(f);
    if(/\bREF\b/.test(s))ref=true;
    // Any other script that opens files or starts programs counts as reading everything.
    if(/['"](node:)?(fs|child_process|worker_threads)\b|require\(\s*[^'"\s]|\bimport\s*\(/.test(s))
      for(const f of [...src,...list('src/viewer',''),...list('src/how',''),...list('tools','.js'),...['build.js','viewer.html','README.md'].map(f=>path.join(ROOT,f))])files.add(f)
  }
  if(ref)files.add(path.join(REF,'engine.js'));
  const stops=fs.readFileSync(path.join(ROOT,'viewer.html'),'utf8').match(/STOPS=\[([\s\S]*?)\n\];/)[0];
  return hash(JSON.stringify([process.versions,process.platform,process.arch,process.execArgv,process.env.NODE_OPTIONS||'',args.slice(1),stops,
    [...files].sort().map(f=>[path.relative(ROOT,f),fs.existsSync(f)?hash(fs.readFileSync(f)):''])]))
}
// A missing, truncated or older file means that nothing is reused.
function all(){try{const r=JSON.parse(fs.readFileSync(file,'utf8'));return r&&typeof r==='object'?r:{}}catch{return {}}}
function get(name,k){
  const r=k&&all()[name];
  return r&&r.key===k&&r.sum===hash(k+r.out)?r.out:undefined
}
// Saved as each check passes, so a failure elsewhere or an interrupted run
// does not lose it. Not saved if an input changed while the check ran.
function put(name,args,k,out){
  if(!k||k!==key(args))return;
  const r=all(),tmp=file+'.'+process.pid;
  r[name]={key:k,sum:hash(k+out),out};
  fs.writeFileSync(tmp,JSON.stringify(r));
  fs.renameSync(tmp,file)
}
function clear(){fs.rmSync(file,{force:true})}
module.exports={usable,key,get,put,clear};
