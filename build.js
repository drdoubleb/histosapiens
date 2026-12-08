// Builds the single-file page.
//   node build.js
// Concatenates src/*.js (in filename order) into one engine function, injects it into viewer.html,
// and writes index.html (the page GitHub Pages serves) plus build/engine.js (for the Node tools).
const fs=require('fs'),path=require('path');
const here=__dirname;
const src=fs.readdirSync(path.join(here,'src')).filter(f=>f.endsWith('.js')).sort()
  .map(f=>fs.readFileSync(path.join(here,'src',f),'utf8')).join('\n');
const engine="function HistoEngine(){'use strict';\n"+src+"\nreturn API;}\n";
fs.mkdirSync(path.join(here,'build'),{recursive:true});
fs.writeFileSync(path.join(here,'build','engine.js'),engine+"if(typeof module!=='undefined')module.exports=HistoEngine;\n");
const html=fs.readFileSync(path.join(here,'viewer.html'),'utf8').replace('/*__ENGINE__*/',()=>engine);
fs.writeFileSync(path.join(here,'index.html'),html);
console.log('index.html',(html.length/1024).toFixed(0)+' KB','| engine',(engine.length/1024).toFixed(0)+' KB');
