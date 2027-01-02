// Builds the single-file page.
//   node build.js            build index.html and build/engine.js
//   node build.js --check    also verify that the built engine renders exactly what the plain source does
//   node build.js --compare  only verify that, writing nothing (tools/check.js runs it beside the other checks)
// Assembles the catalogue and the rendering engine, injects them into viewer.html,
// and writes index.html (the page GitHub Pages serves) plus build/engine.js (for the Node tools).
const fs=require('fs'),path=require('path');
const here=__dirname,compare=process.argv.includes('--compare');
// Keep the catalogue factory outside HistoEngine. The page and Node tools
// use the complete list. Worker source includes only the rendering keys.
const {catalogue,src}=require('./src/assemble.cjs');

// The engine keeps its working state (stain accumulators, the last Voronoi lookup, and so on) in module-level variables. In JavaScript every
// write of a fractional number to such a variable allocates a small object. This step moves the numeric ones into slots of one Float64Array,
// which costs nothing to write. The source stays readable; only the built engine is rewritten. Rendering is about 12% faster for it.
// A variable qualifies if it is declared at module level as `let name=<number>;`, is only ever given numbers, and its name is not also used for a
// local variable, a parameter or inside a string. Anything the step gets wrong fails loudly: the built engine is parsed here, and
// `node build.js --check` renders a few hundred tiles with and without the step and compares them.
const WHOLE=['vI','vJ','wI','wJ','fcI','fcJ','gaI','gaJ','gSex','gPl','tcN','ftI','ftJ','gnT'];   // whole-number bookkeeping: left as it is
function slotify(src){
  const n=src.length,lets=[],taken=new Set(),ids=t=>t.match(/[A-Za-z_$][\w$]*/g)||[];let strs='';
  // the end of a declaration list starting at `from`: its `;`, or the bracket that closes the enclosing group
  const listEnd=from=>{let d=0,j=from;for(;j<n;j++){const c=src[j];if(c==='('||c==='['||c==='{')d++;else if(c===')'||c===']'||c==='}'){if(d===0)break;d--}else if((c===';'||c==='\n')&&d===0)break}return j};
  const parts=t=>{const out=[];let d=0,a=0;for(let j=0;j<t.length;j++){const c=t[j];if(c==='('||c==='['||c==='{')d++;else if(c===')'||c===']'||c==='}')d--;else if(c===','&&d===0){out.push(t.slice(a,j));a=j+1}}out.push(t.slice(a));return out};
  // one pass over the code: skip comments and strings, track bracket depth, note every declaration
  for(let i=0,depth=0;i<n;i++){const c=src[i];
    if(c==='/'&&src[i+1]==='/'){while(i<n&&src[i]!=='\n')i++;continue}
    if(c==="'"||c==='"'){let j=i+1;while(j<n&&src[j]!==c){if(src[j]==='\\')j++;j++}strs+=src.slice(i+1,j)+'\n';i=j;continue}
    if(c==='('||c==='['||c==='{'){depth++;continue}
    if(c===')'||c===']'||c==='}'){depth--;continue}
    if((c==='l'||c==='c'||c==='v')&&!/[\w$.]/.test(src[i-1]||' ')){const m=/^(let|const|var)(?=[\s{\[])/.exec(src.slice(i,i+6));if(!m)continue;
      const from=i+m[1].length,to=listEnd(from);
      if(depth===0&&m[1]==='let'&&src[to]===';')lets.push([i,from,to]);                                  // a module-level `let ...;`
      else if(depth>0)for(const d of parts(src.slice(from,to))){const t=d.trim();for(const id of /^[{\[]/.test(t)?ids(t.split('=')[0]):ids(t).slice(0,1))taken.add(id)}
      i=from-1}
  }
  let m;const fr=/function\s*[\w$]*\s*\(([^)]*)\)/g;while((m=fr.exec(src)))for(const id of ids(m[1]))taken.add(id);     // parameters
  const ar=/\(([^()]*)\)\s*=>/g;while((m=ar.exec(src)))for(const id of ids(m[1]))taken.add(id);
  const a1=/(?<![\w$.])([A-Za-z_$][\w$]*)\s*=>/g;while((m=a1.exec(src)))taken.add(m[1]);
  const ca=/catch\s*\(([^)]*)\)/g;while((m=ca.exec(src)))for(const id of ids(m[1]))taken.add(id);
  // Collect the exceptions in three passes. Re-scanning the entire engine
  // for each potential slot made adding a large set of renderers expensive.
  for(const m of strs.matchAll(/(?<![\w$])([A-Za-z_$][\w$]*)/g))taken.add(m[1]);
  for(const m of src.matchAll(/(?<![\w$.])([A-Za-z_$][\w$]*)(?=\s*=(?!=)\s*(?:null|undefined|true|false|new\b|['"\[{]))/g))taken.add(m[1]);
  for(const m of src.matchAll(/[{,]\s*([A-Za-z_$][\w$]*)\s*:/g))taken.add(m[1]);
  const slots=new Map();
  for(const [,from,to] of lets)for(const d of parts(src.slice(from,to))){const q=d.match(/^\s*([A-Za-z_$][\w$]*)\s*=\s*(-?[\d.]+(?:e-?\d+)?|NaN)\s*$/);if(!q)continue;const name=q[1];
    if(WHOLE.includes(name)||taken.has(name))continue;
    // The plain source would not run with two of one name. As slots they would share a value without a word.
    if(slots.has(name))throw new Error('Two module-level variables are named '+name);
    slots.set(name,slots.size)}
  const names=[...slots.keys()],re=names.length?new RegExp('(?<![\\w$.])('+names.map(v=>v.replace(/\$/g,'\\$')).join('|')+')(?![\\w$])','g'):null;
  const sub=t=>re?t.replace(re,(m0,v)=>'$N['+slots.get(v)+']'):t;
  // rebuild: uses become slot reads and writes, and the declarations themselves become plain assignments
  let out='',at=0;
  for(const [i,from,to] of lets){out+=sub(src.slice(at,i));const keep=[],asg=[];
    for(const d of parts(src.slice(from,to))){const q=d.match(/^\s*([A-Za-z_$][\w$]*)\s*=/);if(q&&slots.has(q[1]))asg.push(sub(d.trim()));else keep.push(sub(d))}
    out+=(keep.length?'let '+keep.map(k=>k.trim()).join(',')+';':'')+(asg.length?asg.join(';')+';':'');at=to+1}
  out+=sub(src.slice(at));
  return {code:'const $N=new Float64Array('+names.length+');\n'+out,names};
}
// The built engine goes out without its comments, blank lines and indentation. The comments are a third of the source, and they are for whoever
// reads src/, not for the page. Strings are copied as they are. (The source has no block comments, template literals or regular-expression
// literals; if it ever gains one that this step mishandles, the built engine fails to parse here or `--check` reports the difference.)
function strip(code){
  const n=code.length;let out='';
  for(let i=0;i<n;){const c=code[i];
    if(c==='/'&&code[i+1]==='/'){while(i<n&&code[i]!=='\n')i++;continue}
    if(c==="'"||c==='"'){let j=i+1;while(j<n&&code[j]!==c){if(code[j]==='\\')j++;j++}out+=code.slice(i,j+1);i=j+1;continue}
    out+=c;i++}
  return out.split('\n').map(l=>l.trim()).filter(l=>l).join('\n');
}
const wrap=body=>strip(catalogue)+"\nfunction HistoEngine(){'use strict';\n"+body+"\nreturn API;}\n";
const slotted=slotify(src),engine=wrap(strip(slotted.code));
// Resolve all public case IDs before writing either output. This also catches
// duplicate IDs before a Map can silently overwrite an older registration.
const library=new Function(engine+';return pathologyLibrary()')();
if(!library.size)throw new Error('Empty pathology catalogue');
for(const c of library.values()){
  if(c.normalCase&&library.has(c.normalCase))throw new Error('Normal reference shadows case '+c.normalCase);
  for(const id of [...(c.members||[]),...(c.compareWith?[c.compareWith]:[])])
    if(!library.has(id))throw new Error(c.id+' references unknown case '+id);
  const ids=new Set();
  for(const st of c.stops){
    if(!st?.id||ids.has(st.id))throw new Error(c.id+' missing or duplicate finding '+st?.id);
    ids.add(st.id)
  }
}
fs.mkdirSync(path.join(here,'build'),{recursive:true});
if(!compare)fs.writeFileSync(path.join(here,'build','engine.js'),engine+"if(typeof module!=='undefined')module.exports=HistoEngine;\n");
// Search data and controls belong to the page only. Workers get the engine alone.
const viewerFile=name=>fs.readFileSync(path.join(here,'src','viewer',name),'utf8');
const landmarks=JSON.stringify(JSON.parse(viewerFile('landmarks.json'))).replace(/</g,'\\u003c');
const atlas='const landmarks='+landmarks+';\n'+viewerFile('atlas.js');
const quizData=JSON.stringify(JSON.parse(viewerFile('quiz.json'))).replace(/</g,'\\u003c');
const taken=JSON.stringify(JSON.parse(viewerFile('biopsies.json'))).replace(/</g,'\\u003c');
const quiz=viewerFile('questions.js')+'\nconst quizData='+quizData+';\n'+viewerFile('quiz.js')+'\n'+viewerFile('own.js');
const html=fs.readFileSync(path.join(here,'viewer.html'),'utf8')
  .replace('/*__LINKS__*/',()=>['codes.js','lists.js','links.js','share.js'].map(viewerFile).join('\n'))
  .replace('/*__LIBRARY__*/',()=>'const {tour:biopsyStops,quiz:biopsyQuiz}='+taken+';\n'+viewerFile('biopsy.js')+'\n'+viewerFile('library.js'))
  .replace('/*__QUIZ__*/',()=>quiz)
  .replace('/*__ENGINE__*/',()=>engine).replace('/*__ATLAS__*/',()=>atlas);
if(!compare)fs.writeFileSync(path.join(here,'index.html'),html);
console.log('index.html',(html.length/1024).toFixed(0)+' KB','| engine',(engine.length/1024).toFixed(0)+' KB','|',slotted.names.length,'state variables in typed slots');
// The page on how it is drawn. (The small copy that tools/tests/catalogue.js builds has none.)
const how=path.join(here,'src','how','assemble.cjs');
if(!compare&&fs.existsSync(how)){
  const page=require(how).page(strip,html);
  fs.writeFileSync(path.join(here,'how-it-works.html'),page);
  console.log('how-it-works.html',(page.length/1024).toFixed(0)+' KB')
}

if(compare||process.argv.includes('--check')){ // the built engine (typed slots, comments stripped) must render exactly what the plain source renders
  const A=(new Function(wrap(src)+'return HistoEngine()'))(),B=(new Function(engine+'return HistoEngine()'))();
  const n=48,a=new Uint8ClampedArray(n*n*4),b=new Uint8ClampedArray(n*n*4);let tiles=0,bad=0,seed=7;
  const rnd=()=>{seed=(seed*1103515245+12345)&0x7fffffff;return seed/0x7fffffff};
  const m=fs.readFileSync(path.join(here,'viewer.html'),'utf8').match(/STOPS=\[([\s\S]*?)\n\];/);
  const stops=(new Function('return ['+m[1]+']'))().filter(s=>!s.home);
  for(const c of A.pathologies)for(const st of c.stops)
    for(const stain of ['',...(c.stains||[])])stops.push({...st,path:c.id,stain});
  for(const st of stops){for(const E of [A,B]){E.setPathology(st.path);E.setStain(st.stain);E.setPlane(st.pl|0);E.setSex(st.sex!==undefined?st.sex:0)}
    for(let k=0;k<6;k++){const px=k<3?st.w/900*Math.pow(2,k-1):Math.pow(2,rnd()*9-2),x=st.x*1000+(rnd()-0.5)*st.w,y=st.y*1000+(rnd()-0.5)*st.w;
      A.renderTile(x,y,px,n,a);B.renderTile(x,y,px,n,b);tiles++;
      let same=true;for(let i=0;i<a.length;i++)if(a[i]!==b[i]){same=false;break}
      const ia=A.identify(x,y,px),ib=B.identify(x,y,px);
      if(!same||ia.organ!==ib.organ||ia.part!==ib.part){bad++;if(bad<5)console.log('MISMATCH',st.t,x,y,px)}}}
  console.log('check:',tiles,'tiles compared,',bad,'differ');if(bad)process.exit(1);
}
