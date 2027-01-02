// The mitosis that the tumors and the regenerating crypts share. Is each figure
// whole, do phases and teeth vary, does every teaching field show the phase that
// its caption describes, and are mitoses as scarce in ETT and PSTT as published
// counts say?
const {API,ev}=require('../debug.js'),assert=require('node:assert/strict');
API.setSex(0);API.setPlane(0);API.renderTile(0,0,1,8,new Uint8ClampedArray(256));
const between=(v,a,b,text)=>assert(v>=a&&v<=b,text+' '+v.toFixed(3));
const PHASE=['','plate from its side','plate from a pole','gathering','parting','Y','three groups'],
  PIECES=[0,1,1,1,2,1,3];
// The number of separate pieces of at least so many places in a mask of n by n.
function pieces(mask,n,least=1){
  const seen=new Uint8Array(mask.length);
  let count=0;
  for(let i=0;i<mask.length;i++){
    if(!mask[i]||seen[i])continue;
    const stack=[i];
    let size=0;
    seen[i]=1;
    while(stack.length){
      const j=stack.pop(),x=j%n;
      size++;
      for(const m of [x?j-1:-1,x<n-1?j+1:-1,j-n,j+n])if(mask[m]&&!seen[m]){seen[m]=1;stack.push(m)}
    }
    if(size>=least)count++
  }
  return count
}
// Drawn alone, a plate, ring, clump or Y is one piece. Parting plates are two
// pieces, and the groups of a tripolar division three. No figure reaches farther
// than 1.2 times its radius, and none crosses the border of its cell, which side
// places to the right of its middle.
const figure=ev(`(r,z,poles,step,n,side=99)=>{
  const mask=new Uint8Array(n*n),h=(n-1)/2;let area=0,reach=0,right=-99;
  for(let k=0;k<n*n;k++){
    const u=(k%n-h)*step,v=(floor(k/n)-h)*step;
    mitosis(u,v,r,z,0.12,poles,side-u);
    if(nM>0.5){mask[k]=1;area+=step*step;reach=mx(reach,hyp(u,v)/r);right=mx(right,u)}}
  return {mask,area,phase:mitPhase,reach,right}}`);
for(let k=0;k<1100;k++){
  const z=(k+0.37)/1100,poles=k%4?2:3,r=poles>2?6.4:3.6+2.2*((k*7)%11)/10,step=0.2,
    n=2*Math.ceil(1.32*r/step)+1,q=figure(r,z,poles,step,n);
  assert.equal(pieces(q.mask,n),PIECES[q.phase],PHASE[q.phase]+' '+z.toFixed(4));
  between(q.area/r/r,0.35,2.8,PHASE[q.phase]+' area');
  between(q.reach,0.65,1.23,PHASE[q.phase]+' reach');
  if(k%5===0){const s=r*(0.3+0.6*((k*3)%7)/7);assert(figure(r,z,poles,step,n,s).right<s-0.1,'inside the cell '+z.toFixed(4))}
}
// Most plates lie edge-on, and few figures are parting.
{
  const share=new Array(7).fill(0),phase=ev('z=>{mitosis(0,0,5,z,0.12);return mitPhase}');
  for(let k=0;k<6000;k++)share[phase((k+0.5)/6000)]+=1/6000;
  between(share[1],0.53,0.61,PHASE[1]);between(share[2],0.11,0.17,PHASE[2]);
  between(share[3],0.19,0.27,PHASE[3]);between(share[4],0.04,0.08,PHASE[4])
}
// Every plate has some relief along its sides. A minority have a long tooth, and
// their number varies widely. The outline is read every 0.1 µm along both sides.
{
  const outline=ev(`(r,z)=>{
    mitosis(0,0,r,z,0.08);
    if(mitPhase!==1)return [];
    return [1,-1].map(s=>{
      const e=[];
      for(let v=-0.74*r;v<=0.74*r;v+=0.1){
        let t=0.5*r+1.6;
        while(t>-0.8*r&&(mitosis(s*t,v,r,z,0.08),nM<0.5))t-=0.06;
        e.push(t)}
      return e})}`),longest=[],numbers=[];
  for(let k=0;k<420;k++){
    const sides=outline(5,(k+0.5)/420);
    if(!sides.length)continue;
    let best=0,count=0;
    for(const e of sides)for(let i=1;i<e.length-1;i++){
      if(e[i]<e[i-1]||e[i]<=e[i+1])continue;
      let a=e[i],b=e[i];
      for(let j=i-1;j>=0&&j>i-14&&e[j]<=e[i];j--)a=Math.min(a,e[j]);
      for(let j=i+1;j<e.length&&j<i+14&&e[j]<=e[i];j++)b=Math.min(b,e[j]);
      const tall=e[i]-Math.max(a,b);
      best=Math.max(best,tall);
      if(tall>0.25)count++
    }
    longest.push(best);numbers.push(count)
  }
  const over=h=>longest.filter(v=>v>h).length/longest.length;
  assert(Math.min(...longest)>0.25);
  between(over(0.5),0.85,1,'slight teeth');between(over(1),0.12,0.45,'long teeth');
  assert(Math.max(...numbers)-Math.min(...numbers)>5,numbers.join(' '))
}
// Follow the figures while the slide is drawn. The one that covers the place most
// is in figureAt, with its coverage as n, and all that were drawn in figuresAt.
ev(`(()=>{const draw=mitosis;
  mitosis=function(u,v,r,z,px,poles,room){
    const h=draw(u,v,r,z,px,poles,room),last=globalThis.figureAt;
    globalThis.figuresAt.add(z);
    if(!last||nM>last.n)globalThis.figureAt={u,v,r,z,poles,n:nM,phase:mitPhase};
    return h}})()`);
const probe=(x,y,px=0.2)=>{
    globalThis.figureAt=null;globalThis.figuresAt=new Set();
    const q=API.identify(x,y,px);
    return Object.assign(q,{figure:globalThis.figureAt,drawn:globalThis.figuresAt})},
  use=(id,plane,sex=0)=>{API.setSex(sex);API.setPlane(plane);API.setPathology(id);API.setSex(sex);API.setPlane(plane)};
// Each teaching field is centered on a whole figure, in the phase that its
// caption describes.
for(const [id,finding,phase,words] of [
  ['acc','adrenal-mitosis',5,/form a Y/],['hgsc','atypical-mitosis',5,/Y-shaped/],['osteo','tripolar-mitosis',6,/Three groups/],
  ['hgsc','stic-mitosis',1,/short dark bar/],['idc','atypia-and-mitosis',1,/dark bar/],['pbl','pbl-mitosis',1,/dark bar/],
  ['gbm','pleomorphism-and-mitosis',1,/dark metaphase plate/],['astro3','mitosis',1,/ragged plate/],['celiac','crypt-mitosis',1,/dark bar/],
  ['skinscc','suprabasal-mitosis',1,/dark bar/],['dnmb','internodular-mitosis',2,/form a ring/],
  ['embryonal','embryonal-mitosis',2,/form a ring/],['med','mitotic-activity',4,/Two groups/],
  ['larynxscc','mitosis',4,/two groups/],['mel','dermal-mitosis',4,/two dark groups/]]){
  const c=API.pathologies.find(c=>c.id===id),s=c.stops.find(s=>s.id===finding),name=id+'/'+finding;
  use(id,s.pl,s.sex??c.sex??0);
  const q=probe(1000*s.x,1000*s.y);
  assert.match(q.part,/mitotic figure|atypical mitosis|crypt mitosis/,name);
  assert.equal(PHASE[q.figure?.phase],PHASE[phase],name);
  assert.match(s.s,words,name);
  between(Math.hypot(q.figure.u,q.figure.v),0,1,name+' distance from the middle')
}
// The second dividing cell of the medulloblastoma, to the right of the first.
use('med',1);
assert.equal(PHASE[probe(41944,126296).figure?.phase],PHASE[3]);
// All figures in a field of the tissue, each at the place nearest its middle.
// ETT and other places where the label fits are counted, too.
function search(x0,x1,y0,y1,step,label=/./){
  const found=[];
  let n=0,inside=0;
  for(let y=y0;y<y1;y+=step)for(let x=x0;x<x1;x+=step){
    const q=probe(x,y,0.4),f=q.figure;n++;
    if(label.test(q.part))inside++;
    if(!f)continue;
    const d=Math.hypot(f.u,f.v),k=found.findIndex(o=>o.z===f.z&&Math.hypot(o.x-x,o.y-y)<60);
    if(k<0)found.push({...f,x,y,d});else if(d<found[k].d)found[k]={...f,x,y,d}
  }
  return {found,area:inside/n*(x1-x0)*(y1-y0)/1e6}
}
// Is a figure as whole in its cell as it is alone? Walk to its middle, then map
// the dark chromatin around it. Where chromatin fades out by itself, the figure is
// still drawn on the next place. Where it is not, something cuts it.
function whole(id,f){
  let best=f.d,{x,y}=f;
  for(let s=4;s>0.05;s/=1.6)for(const [a,b] of [[1,0],[-1,0],[0,1],[0,-1],[1,1],[-1,-1],[1,-1],[-1,1]]){
    const q=probe(x+a*s,y+b*s).figure;
    if(q&&q.z===f.z&&Math.hypot(q.u,q.v)<best){best=Math.hypot(q.u,q.v);x+=a*s;y+=b*s}}
  const step=0.3,m=2*Math.ceil(1.5*f.r/step)+1,h=(m-1)/2,mask=new Uint8Array(m*m),drawn=new Uint8Array(m*m);
  let dark=0,cut=0;
  for(let k=0;k<m*m;k++){
    const q=probe(x+(k%m-h)*step,y+(Math.floor(k/m)-h)*step);
    if(q.drawn.has(f.z))drawn[k]=1;
    if(q.figure&&q.figure.z===f.z&&q.figure.n>0.5&&q.rgb[0]<130){mask[k]=1;dark+=step*step}}
  for(let k=0;k<m*m;k++)if(mask[k])for(const o of [k-1,k+1,k-m,k+m])if(!drawn[o])cut+=step;
  const alone=figure(f.r,f.z,f.poles??2,step,m),
    where=id+' '+[x/1000,y/1000].map(v=>v.toFixed(4)).join(', ')+' '+PHASE[alone.phase];
  assert.equal(pieces(mask,m,9),PIECES[alone.phase],where);
  between(cut,0,1.6,where+' cut off, µm');
  // The cells of the crypts and of thin epithelium are drawn a little smaller.
  between(dark/alone.area,0.45,1.5,where+' area')
}
// Mitoses are scarce in ETT and PSTT.
const counts=[];
for(const [id,step,label] of [['ett',7,/^ETT/],['pstt',10,/^PSTT/],['choriocarcinoma',8,/^Choriocarcinoma/]]){
  use(id,1);
  const box=id==='choriocarcinoma'?[-22000,-20800,849600,850800]:[-24500,-20500,841000,846000],
    {found,area}=search(...box,step,label),density=2*found.length/area;
  counts.push(id+' '+density.toFixed(1));
  if(id==='choriocarcinoma')between(density,18,60,id);else between(density,0.8,5,id);
  for(const f of found.slice(0,24))whole(id,f)
}
// No figure is cut, even in a cell at the surface, at the edge of a nest, gland
// or pearl, or where the infiltrate thins out.
let checked=0;
for(const [id,x,y,least,plane=0,sex=0] of [
  ['tonguescc',-60.79,161.4,3,1],['larynxscc',1.36,239.05,4],['skinscc',267.27,671.07,1],
  ['pbl',-71.32,160.46,1,1],['pbl',-71.83,155.33,2,1],['cin3',-10.85,883.63,6,1],['cin1',-9.65,883.3,2,1],
  ['cervixscc',-10.9,883.2,8,1],['mixed-gct',9.49,962.28,2,0,1],['embryonal',12.4,953.5,6,0,1],
  ['uc-bladder',9.4,874.4,4,0,1],['hgsc',-54.07,837.44,3],['acc',-62.16,677.29,1],['osteo',110.19,1207.98,2],
  ['gbm',-26.5,46.5,4],['astro3',-36.79,42.55,1],['astro3',-37.5,41.9,3],['med',41.9,126.3,4,1],['mel',-251.09,492.44,1],['celiac',-48.02,694.7,3]]){
  use(id,plane,sex);
  const {found}=search(1000*x-260,1000*x+260,1000*y-260,1000*y+260,3.6);
  assert(found.length>=least,id+' '+found.length+' mitoses');
  for(const f of found)whole(id,f);
  checked+=found.length
}
// These figures lie against a lumen, the front of a nest or a neighboring cell and
// must stay inside their own cell.
for(const [id,x,y,plane=0,sex=0] of [
  ['hgsc',-45.2716,550.8734],['hgsc',-58.84,833.7262],['uc-pelvis',71.3191,744.7017,0,1],
  ['uc-ureter',49.8576,803.7204,0,1],['uc-ureter',49.473,803.0635,0,1],['tonguescc',-59.9105,161.2769,1],
  ['cervixscc',-11.3751,882.5557,1],['cin1',-12.1371,883.2263,1],['dnmb',-38.2072,126.0387],
  ['larynxscc',1.7348,239.4151],['skinscc',266.7854,673.3931],['embryonal',11.7745,957.6775,0,1],
  ['pbl',-71.114,157.9282,1]]){
  use(id,plane,sex);
  const {found}=search(1000*x-4,1000*x+4,1000*y-4,1000*y+4,2);
  assert(found.length,id+' '+x+', '+y+' does not divide');
  whole(id,found.sort((a,b)=>a.d-b.d)[0]);
  checked++
}
// The cell in which the owner found a mitosis still divides.
use('ett',1);
assert.equal(API.identify(-20351.8,846638.7,0.2).part,'ETT · mitotic figure');
console.log('mitoses: whole figures, '+checked+' of them in tissue, phases, teeth and 15 teaching fields; per 2 mm² '+counts.join(', '))
