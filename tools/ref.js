// Build a reference engine from a commit, to compare the working build against.
//   node tools/ref.js [git-ref=main]      -> build/ref/build/engine.js and build/ref/index.html
// Fetch first (`git fetch origin main`) and pass origin/main or FETCH_HEAD if the local main may be behind.
// The tools that compare (diff.js, lod.js --ref, ba.js, time.js, truth.js) read it from there; REF=dir points them elsewhere.
const {execFileSync}=require('child_process'),fs=require('fs'),path=require('path'),{ROOT}=require('./lib.js');
const ref=process.argv[2]||'main',dir=path.join(ROOT,'build','ref');
const sha=execFileSync('git',['-C',ROOT,'rev-parse','--short',ref],{encoding:'utf8'}).trim();
fs.rmSync(dir,{recursive:true,force:true});fs.mkdirSync(dir,{recursive:true});
const tar=execFileSync('git',['-C',ROOT,'archive',ref,'src','build.js','viewer.html'],{maxBuffer:1<<28});
execFileSync('tar',['-x','-C',dir],{input:tar});
const out=execFileSync(process.execPath,[path.join(dir,'build.js')],{encoding:'utf8'}).trim();
fs.writeFileSync(path.join(dir,'REF'),ref+' '+sha+'\n');
console.log('reference',ref,sha,'|',out);
