// The engine built from the plain source, with a way to evaluate an expression inside it: for looking at shapes, organ lists and
// intermediate values that the engine's interface does not expose.
//   const {API,ev}=require('./tools/debug.js');  API.setPlane(1);  ev('plane().ORG.length')
//   PLANE=1 SEX=0 node tools/debug.js "plane().ORG.find(o=>o.name==='Uterus').ext"
// It reads src/ directly, so it needs no build and sees unsaved experiments as soon as they are written.
const fs=require('fs'),path=require('path'),dir=path.join(__dirname,'..','src');
const src=fs.readdirSync(dir).filter(f=>f.endsWith('.js')).sort().map(f=>fs.readFileSync(path.join(dir,f),'utf8')).join('\n');
module.exports=new Function("'use strict';\n"+src+"\nreturn {API,ev:function(s){return eval(s)}};")();
if(require.main===module){const {API,ev}=module.exports;API.setSex(+process.env.SEX||0);API.setPlane(+process.env.PLANE||0);
  if(!process.argv[2]){console.log('usage: [PLANE=p] [SEX=s] node tools/debug.js "expression"');process.exit(1)}
  ev('plane()');const v=ev(process.argv[2]);console.log(typeof v==='object'?JSON.stringify(v,(k,x)=>ArrayBuffer.isView(x)?'['+x.constructor.name+' '+x.length+']':typeof x==='function'?'[function]':x,1):v)}
