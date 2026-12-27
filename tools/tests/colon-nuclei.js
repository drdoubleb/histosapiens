// Are the nuclei of colorectal carcinoma whole? The long nuclei of the glands reach
// past the cells beside them, and a gland's edge can fall across any cell next to it.
// Follow every nucleus along its own outline in the finished picture, at each site.
const {API,ev}=require('../debug.js'),assert=require('node:assert/strict');
API.setSex(0);API.setPlane(0);API.renderTile(0,0,1,8,new Uint8ClampedArray(256));
const FIELDS=[ // case, plane, what is there, x and y in µm
  ['colon',1,'well-formed glands',-60787,677705],['colon',1,'ulcer margin',-61090,677900],
  ['colon',1,'malignant glands',-56816,672466],['colon',1,'cribriform growth',-56500,675700],
  ['colon',1,'invasive front',-51433,671561],['colon',1,'lymph node',-52870,664050],
  ['colon',0,'liver',-96770,580246],['colon',0,'nests in the liver',-114930,636208],
  ['colon',0,'brain',40083,42842],['earlycolon',1,'early surface',-56610,673188],
  ['earlycolon',1,'early invasion',-54426,673010],['fap',1,'primary in FAP',-60937,678422]];
const dark=(x,y,red=170)=>API.identify(x,y,0.25).rgb[0]<red;
// What each kind of cell keeps for a nucleus: the center, half its length and width,
// its direction, and how it tapers and bends.
const fits=ev(`()=>{
  const all=[],read=(key,size,f)=>{const F=crcCache[key];
    if(F)for(let k=0;k<F.length;k+=size)if(F[k]===F[k]&&F[k+1]===F[k+1]){const n=f(F,k);if(n)all.push([key+' '+F[k]+' '+F[k+1],...n])}};
  for(const set of [0,1,2,3])read(set,14,(F,k)=>F[k+4]&&F[k+13]===1?['gland',...F.subarray(k+2,k+8),F[k+10],F[k+11]]:0);
  read('solid',6,(F,k)=>{const a=h2(F[k],F[k+1],2103)*PI,z=h2(F[k],F[k+1],2104),q=F[k+5];
    return q?['solid',F[k+3],F[k+4],q*(4.5+1.52*z),q*(3.25+0.98*z),cos(a),sin(a),0,0]:0});
  read('lymphocytes',7,(F,k)=>F[k+4]?['lymphocyte',F[k+2],F[k+3],F[k+4],0.88*F[k+4],F[k+5],F[k+6],0,0]:0);
  return all}`);
const sizes=[],turns=[];
let glands=0,near=0;
for(const [id,plane,site,X,Y] of FIELDS){
  API.setPlane(plane);API.setPathology(id);
  const W=70,seen=new Map(),count={gland:0,solid:0,lymphocyte:0};
  for(let y=Y-W;y<Y+W;y+=20)for(let x=X-W;x<X+W;x+=20){
    for(let v=0;v<20;v+=2)for(let u=0;u<20;u+=2)API.identify(x+u,y+v,0.5);
    for(const [key,...n] of fits())seen.set(key,n)
  }
  let cut=0;
  const long=[];
  for(const [kind,x,y,l,w,c,s,taper,bend] of seen.values()){
    // Cells fade where the reactive stroma gives way to the lamina propria.
    if(Math.abs(x-X)>W-8||Math.abs(y-Y)>W-8||kind==='lymphocyte'&&!dark(x,y,118))continue;
    count[kind]++;
    let missing=0;
    for(let q=0;q<20;q++){
      // 0.84 of the way out: inside the slight irregularities of the outline.
      const a=q*Math.PI/10,g=0.84*Math.cos(a);
      let t=g;
      if(kind==='gland')for(let n=0;n<9;n++)t=g/(1-0.16*(1-t*t));
      const u=t*l,v=0.84*Math.sin(a)*w*(1+taper*t)+bend*(u*u-0.4*l*l);
      if(!dark(x+u*c-v*s,y+u*s+v*c))missing++
    }
    if(missing>1)cut++;
    if(kind==='gland'){sizes.push(l/w);long.push([x,y,l,w,c,s])}
  }
  const total=count.gland+count.solid+count.lymphocyte;
  assert(total>40,site+': '+total+' nuclei');
  assert(cut<=total*0.01,site+': '+cut+' of '+total+' nuclei are not whole');
  // Neighbors overlap and lie at different angles, unlike a row of equal cells.
  for(const [x,y,l,w,c,s] of long){
    let best=1e9,turn=0;
    for(const [a,b,,,e,f] of long){const d=Math.hypot(a-x,b-y);if(d&&d<best){best=d;turn=Math.abs(c*f-s*e)}}
    if(best<20){glands++;turns.push(Math.asin(Math.min(1,turn))*180/Math.PI);if(best<w*2)near++}
  }
}
const mean=v=>v.reduce((a,b)=>a+b)/v.length,spread=v=>{const m=mean(v);return Math.sqrt(mean(v.map(a=>(a-m)**2)))};
const between=(v,a,b,text)=>assert(v>=a&&v<=b,text+' '+v.toFixed(2));
assert(glands>600,glands+' nuclei of glands');
between(mean(sizes),2,2.8,'length to width');between(spread(sizes),0.3,0.8,'spread of length to width');
between(mean(turns),9,25,'degrees between neighbors');between(near/glands,0.25,0.7,'share that overlap');
// No nucleus ends on a straight edge between two tissues. A whole nucleus can touch
// the border of a gland, but only along a short stretch.
for(const [id,plane,site,X,Y] of FIELDS){
  API.setPlane(plane);API.setPathology(id);
  const N=240,step=0.35,part=[],red=[];
  for(let k=0;k<N*N;k++){const q=API.identify(X+(k%N-N/2)*step,Y+(Math.floor(k/N)-N/2)*step,step);part.push(q.part);red.push(q.rgb[0])}
  const edge=new Uint8Array(N*N),done=new Uint8Array(N*N);
  for(let k=2*N;k<N*N-2*N;k++)if(k%N>1&&k%N<N-2)for(const o of [1,-1,N,-N])
    if(red[k]<118&&part[k+o]!==part[k]&&red[k+o]>red[k]+45&&red[k+2*o]>118)edge[k]=1;
  let ends=0;
  for(let k=0;k<N*N;k++){
    if(!edge[k]||done[k])continue;
    const run=[k];done[k]=1;
    for(const p of run)for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++){
      const q=p+b*N+a;
      if(edge[q]&&!done[q]&&part[q]===part[p]){done[q]=1;run.push(q)}}
    const xs=run.map(p=>p%N),ys=run.map(p=>Math.floor(p/N));
    if(Math.hypot(Math.max(...xs)-Math.min(...xs),Math.max(...ys)-Math.min(...ys))*step>2.6)ends++
  }
  assert(ends<2,site+': '+ends+' nuclei cut off at a border')
}
console.log('Colorectal carcinoma: '+glands+' nuclei of glands and those of nests and stroma are whole at twelve sites.');
