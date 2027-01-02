// The gliomas that grow without an edge, those with one, and the normal glia around them. The diffuse gliomas are compared cell by cell in the fields that they
// share: how many nuclei there are, which of them take up each stain, and what the probes for 1p and 19q count. Neurons, normal glia and vessels are the controls.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
E.setPlane(0);E.setSex(0);
const use=(id,stain='')=>{E.setPathology(id);E.setStain(stain)},at=(x,y,px=0.5)=>E.identify(x*1000,y*1000,px);
const between=(v,a,b,what)=>assert(v>=a&&v<=b,what+': '+(+v).toFixed(3)+', not '+a+' to '+b);
const pct=v=>(100*v).toFixed(0)+' %',cases=new Map(E.pathologies.map(c=>[c.id,c])),stop=(id,f)=>cases.get(id).stops.find(s=>s.id===f);
const DIFFUSE=['oligo','astro2','astro3','gbm'],NEW=['oligo','astro2','astro3','pilocytic','pxa','sega'];
// Every point of a square field (middle in mm, width and pixel in um), in one stain.
function field(id,stain,x,y,w,px){
  use(id,stain);const n=Math.round(w/px),out=[];
  for(let j=0;j<n;j++)for(let i=0;i<n;i++)out.push(E.identify(x*1000+(i+0.5-n/2)*px,y*1000+(j+0.5-n/2)*px,px));
  return out}
const brown=q=>q.rgb[0]-q.rgb[2]>18,dark=q=>q.rgb[0]<150,inNucleus=q=>q.rgb[0]>q.rgb[2]-15;   // (over the blue of a nucleus brown is nearly gray)
// The same cell at the same magnification gives the same answer in the cases that share a field.
for(const ids of [DIFFUSE,['pilocytic','hemangioblastoma']]){
  const seen=new Map();
  for(const id of ids)for(const s of cases.get(id).stops){
    const view=[s.x,s.y,s.w,s.h,s.pl,s.stain].join();
    if(seen.has(s.id))assert.equal(view,seen.get(s.id),id+'/'+s.id+' is another field');else seen.set(s.id,view)}
}
for(const f of ['infiltrating-cortex','tumor-cells','mutant-idh1','atrx'])for(const id of DIFFUSE)assert(stop(id,f),id+' lacks '+f);

// The processes of an astrocyte stand or fall with its nucleus: those of one in the last of the white matter run on among the neurons, and none shows in it.
use('','gfap');
assert.equal(at(42.0985,71.431,0.25).part,'Astrocyte');assert(at(42.0985,71.431,0.25).rgb[2]>at(42.0985,71.431,0.25).rgb[0]+20,'brown over the nucleus of an astrocyte');
for(const [x,y] of [[42.107,71.422],[42.110,71.421],[42.113,71.419],[42.115,71.417],[42.120,71.414]])assert(at(x,y,0.25).rgb[0]-at(x,y,0.25).rgb[2]>45,'a process is cut off before '+x+', '+y);

// A capillary has its whole width along both sides of the line that it follows. Only at its tips may a line across the field meet less than 2.6 um of it.
{ use('oligo');let n=0,thin=0;
  for(const [x,y] of [[-33.96,44],[-39.1,46.7]])for(let j=-20;j<20;j++)for(const v of [0,1]){
    let run=0;
    for(let i=-600;i<=600;i++){
      if(i<600&&/capillary/.test(at(x+(v?6*j:0.25*i)/1000,y+(v?0.25*i:6*j)/1000,0.25).part))run++;
      else if(run){n++;if(run*0.25<2.6)thin++;run=0}}}
  assert(n>200&&thin<0.045*n,'capillaries cut lengthwise: '+thin+' of '+n)}

// ----- how many cells, and which of them -----
const C=[-33.96,44,300,0.75],X=[-34.46,48.62,300,0.75],he={},cortex={},share={};
const nucleus=(id,q,edge=150)=>q.rgb[0]<edge&&(id==='gbm'?/viable tumor|pleomorphic glial|infiltrating edge/:/tumor cell|gemistocyte|mitotic/).test(q.part);
for(const id of DIFFUSE){he[id]=field(id,'',...C);cortex[id]=field(id,'',...X);share[id]=he[id].filter(q=>nucleus(id,q)).length/he[id].length}
between(share.oligo,0.05,0.11,'nuclei of the oligodendroglioma');between(share.astro2,0.04,0.09,'nuclei of grade 2');
assert(share.astro3>1.5*share.astro2&&share.gbm>share.astro3,'nuclei by grade '+DIFFUSE.map(id=>id+' '+pct(share[id])).join(', '));
{ // Grade 3 keeps the cells of grade 2.
  let both=0,n=0;he.astro2.forEach((q,i)=>{if(!nucleus('astro2',q))return;n++;if(nucleus('astro3',he.astro3[i]))both++});
  assert(both>0.9*n,'grade 3 keeps '+pct(both/n)+' of the nuclei of grade 2')}
{ // The nuclei of the oligodendroglioma are round and alike, those of the astrocytomas are not: compare the spread of their areas and how far they are from a disc.
  const shapes=id=>{
    const n=400,on=field(id,'',-33.96,44,200,0.5).map(q=>nucleus(id,q,185)),seen=new Uint8Array(n*n),A=[],R=[];
    for(let s=0;s<n*n;s++){
      if(!on[s]||seen[s])continue;
      const run=[s];seen[s]=1;let edge=false,x=0,y=0;
      for(const k of run){const i=k%n,j=(k-i)/n;x+=i;y+=j;if(!i||!j||i===n-1||j===n-1){edge=true;continue}for(const q of [k-1,k+1,k-n,k+n])if(on[q]&&!seen[q]){seen[q]=1;run.push(q)}}
      if(edge||run.length<40)continue;
      x/=run.length;y/=run.length;let m=0;for(const k of run)m+=(k%n-x)**2+(Math.floor(k/n)-y)**2;
      A.push(run.length*0.25);R.push(2*Math.PI*m/run.length/run.length)}   // (1 for a disc, more for anything else)
    const mean=v=>v.reduce((a,b)=>a+b,0)/v.length,a=mean(A);return {n:A.length,area:a,spread:Math.sqrt(mean(A.map(v=>(v-a)**2)))/a,long:mean(R)}};
  const o=shapes('oligo'),a=shapes('astro2');
  between(o.area,38,58,'area of a nucleus in the oligodendroglioma');
  assert(o.spread<0.3&&a.spread>1.3*o.spread,'spread of nuclear area '+o.spread.toFixed(2)+' and '+a.spread.toFixed(2));
  assert(o.long<1.06&&a.long>1.1,'outline of the nuclei '+o.long.toFixed(3)+' and '+a.long.toFixed(3))}

// ----- stains -----
// The share of the nuclei in a field that is brown. those: which nuclei.
const marked=(id,stain,base,F,those)=>{const q=field(id,stain,...F);let n=0,b=0;base.forEach((p,i)=>{if(!those(p))return;n++;if(inNucleus(q[i]))b++});assert(n>60,id+' '+stain+' has '+n+' points');return b/n};
const neuron=q=>dark(q)&&/yramid|^Neuron|^Layer/.test(q.part),wall=q=>dark(q)&&/apillary|arteriole|venule/.test(q.part),tumor=id=>q=>nucleus(id,q);
const atrx={oligo:[0.9,1],astro2:[0,0.02],astro3:[0,0.02],gbm:[0.9,1]},p53={oligo:[0,0.12],astro2:[0.7,0.95],astro3:[0.7,0.95],gbm:[0,0.25]},
  ki67={oligo:[0.005,0.07],astro2:[0.003,0.05],astro3:[0.05,0.16],gbm:[0.17,0.36]};
const found=[];
for(const id of DIFFUSE){
  between(marked(id,'atrx',cortex[id],X,tumor(id)),...atrx[id],id+' ATRX');
  // (the glioblastoma names everything in this field after itself)
  if(id!=='gbm'){between(marked(id,'atrx',cortex[id],X,q=>dark(q)&&/^(Layer|Cerebral|Oligodendrocyte|Astrocyte|Microglial)/.test(q.part)),0.5,1,id+' ATRX in normal nuclei');between(marked(id,'atrx',cortex[id],X,wall),0.6,1,id+' ATRX in vessels')}
  between(marked(id,'p53',he[id],C,tumor(id)),...p53[id],id+' p53');
  const k=marked(id,'ki67',he[id],C,tumor(id));found.push(id+' '+pct(k));between(k,...ki67[id],id+' Ki-67');
  // Mutant IDH1 colors the bodies of tumor cells and nothing else.
  const q=field(id,'idh1',...X);let body=0,cell=0,other=0,rest=0;
  cortex[id].forEach((p,i)=>{if(/tumor cell|gemistocyte/.test(p.part)&&!dark(p)){cell++;if(brown(q[i]))body++}else if(neuron(p)||wall(p)){rest++;if(brown(q[i]))other++}});
  if(id==='gbm'){assert(!q.some(brown),'glioblastoma stains for mutant IDH1')}
  else{if(id==='oligo')between(body/cell,0.75,1,'IDH1 in the cells of '+id);assert(other<0.06*rest,id+': IDH1 in normal cells '+other+'/'+rest)}
}
for(const stain of ['idh1','braf-v600e','ttf1','p53'])for(const F of [C,X])assert(!field('',stain,F[0],F[1],200,1).some(brown),stain+' in normal brain');
between(marked('','atrx',field('','',...C),C,dark),0.8,1,'ATRX in normal white matter');

// ----- 1p and 19q -----
// Count the spots of each color. In the oligodendroglioma one copy of 1p and of 19q is gone from the tumor cells and from no other.
const base={};
function spots(id,stain,mine){
  const w=120,px=0.25,n=w/px,F=[-33.959,44.005,w,px],q=field(id,stain,...F),count=[0,0];base[id]??=field(id,'',...F).map(mine);
  for(const k of [0,1]){
    const on=q.map((p,i)=>{const [r,g,b]=p.rgb;return base[id][i]&&(k?g>150&&g>r+50:r>150&&r>g+50)}),seen=new Uint8Array(n*n);
    for(let s=0;s<n*n;s++)if(on[s]&&!seen[s]){count[k]++;const run=[s];seen[s]=1;for(const t of run)for(const o of [t-1,t+1,t-n,t+n])if(on[o]&&!seen[o]){seen[o]=1;run.push(o)}}}
  assert(count[1]>12,id+' '+stain+' shows '+count[1]+' green signals');return count[0]/count[1]}
const mine=q=>/tumor cell|gemistocyte/.test(q.part),ratio=[];
for(const stain of ['1p-fish','19q-fish']){
  const o=spots('oligo',stain,mine),a=spots('astro2',stain,mine),b=spots('astro3',stain,mine);ratio.push(o,a);
  between(o,0.38,0.66,'red to green in the oligodendroglioma, '+stain);between(a,0.85,1.15,'red to green in grade 2, '+stain);between(b,0.85,1.15,'red to green in grade 3, '+stain)}
{const q=field('','1p-fish',-30,45,200,0.25);let r=0,g=0;for(const p of q){if(p.rgb[0]>150&&p.rgb[0]>p.rgb[1]+50)r++;if(p.rgb[1]>150&&p.rgb[1]>p.rgb[0]+50)g++}between(r/g,0.7,1.4,'red to green in normal brain')}

// ----- GFAP, CD34 and reticulin in normal brain -----
{ // Star-shaped astrocytes in the white matter, and few in the middle layers of the cortex. Each has the name of its kind, and none stands in the other's place.
  const q=field('','gfap',-30,45,400,1),n=400,on=q.map(p=>p.rgb[0]-p.rgb[2]>50),seen=new Uint8Array(n*n);let stars=0;
  for(let s=0;s<n*n;s++)if(on[s]&&!seen[s]){const run=[s];seen[s]=1;for(const t of run)for(const o of [t-1,t+1,t-n,t+n])if(on[o]&&!seen[o]){seen[o]=1;run.push(o)}if(run.length>24)stars++}
  between(stars/0.16,80,420,'astrocytes for each square millimeter');
  between(field('','gfap',...X).filter(brown).length/X[2]**2*X[3]**2,0.005,0.12,'GFAP in the middle of the cortex')}
for(const stain of ['cd34','reticulin']){
  // (a pixel on the edge of a vessel may have the name of what lies beside it)
  const q=field('',stain,-60.1,83.3,420,0.7),hit=q.filter(p=>stain==='cd34'?brown(p):Math.max(...p.rgb)<95),out=hit.filter(p=>!/arteriole|venule|apillary|Perivascular|Pia|rachnoid|Leptomeningeal/.test(p.part));
  assert(hit.length>200,stain+' finds no vessel');assert(out.length<0.1*hit.length,stain+' outside the vessels '+out.length+'/'+hit.length+': '+out[0]?.part)}

// ----- what the tumors do to the brain around them -----
const spared=[[27,76],[-27,79],[9,88],[62,76],[44,122],[25,101],[53,46],[-9,20],[-58,62],[-70,100]];
for(const id of NEW)for(const [x,y] of spared)for(const px of [0.5,4,32]){use(id);const a=at(x,y,px);use('');assert.deepEqual(a,at(x,y,px),id+' at '+x+', '+y)}
{ // The sulcus beside the diffuse gliomas is a slit, and it is lined with pia on both sides.
  const across=(id,x0,y0,x1,y1)=>{use(id);const l=Math.hypot(x1-x0,y1-y0),n=Math.round(l/0.004);let last=0,gap=0;
    for(let k=0;k<=n;k++)if(at(x0+(x1-x0)*k/n,y0+(y1-y0)*k/n).part==='Pia mater'){if(last)gap=Math.max(gap,(k-last)*l/n);last=k}return gap};
  for(const line of [[-46,40,-46,46],[-36,45,-36,49.5],[-36,31,-41,31]]){
    const normal=across('',...line);for(const id of ['oligo','astro2','astro3']){const w=across(id,...line);assert(normal>0.6&&w>0.1&&w<0.8*normal,id+': sulcus at '+line+' '+w.toFixed(2)+' mm, normally '+normal.toFixed(2))}}}
{ // The subependymal giant cell astrocytoma lifts the callosum and bends the septum away. Ependyma covers all of its free surface.
  const first=(id,part,x0,y0,x1,y1)=>{use(id);const n=Math.round(Math.hypot(x1-x0,y1-y0)/0.01);for(let k=0;k<=n;k++){const q=at(x0+(x1-x0)*k/n,y0+(y1-y0)*k/n,2);if(part.test(q.organ+' '+q.part))return k*0.01}return -1};
  const up=first('',/entricle/,9,50,9,70)-first('sega',/entricle/,9,50,9,70),aside=first('',/Septum/,-8,61.6,8,61.6)-first('sega',/Septum/,-8,61.6,8,61.6);
  between(up,4,7,'the callosum is raised, mm');between(aside,1.2,3,'the septum is moved, mm');
  use('sega');let lined=0,met=0;
  for(let k=0;k<160;k++){ // in from the fluid toward the middle of the tumor
    const t=Math.PI*(0.75+0.75*k/160),c=Math.cos(t),s=Math.sin(t);let wet=false;
    for(let r=11;r>3;r-=0.004){const q=at(10.9+r*c,61.1-r*0.72*Math.abs(s)*Math.sign(-s||1)*-1,1);if(q.part==='Lateral ventricle')wet=true;else if(wet){met++;if(/ependyma|Choroid|plexus/i.test(q.organ+q.part))lined++;break}}}
  assert(met>60&&lined>0.9*met,'ependyma over the tumor '+lined+'/'+met)}
{ // The xanthoastrocytoma ends against the cortex within a few micrometers, and so does its mutant BRAF.
  use('pxa','braf-v600e');let a=0,b=0,n=0;
  for(let x=-61.3;x<-59.7;x+=0.01){let y=83.2;while(!/^Pleomorphic xanthoastrocytoma · (?!reactive)/.test(at(x,y,1).part)&&y<84.4)y+=0.002;n++;if(brown(at(x,y+0.02,1))||brown(at(x,y+0.03,1)))a++;if(brown(at(x,y-0.012,1)))b++}
  assert(a>0.7*n&&b===0,'BRAF on either side of the border '+a+' and '+b+' of '+n)}
{ // Rosenthal fibers lie in the tumor and in the scar round both cysts. Inhibin stains the stromal cells of one tumor and nothing in the other.
  const F=[-41.13,124.7,300,1];assert(!field('pilocytic','inhibin',...F).some(brown),'inhibin in the pilocytic astrocytoma');
  const q=field('hemangioblastoma','inhibin',...F);between(q.filter(brown).length/q.length,0.35,0.85,'inhibin in the hemangioblastoma');
  const rods=(id,x,y)=>field(id,'',x,y,400,2).filter(p=>/Rosenthal/.test(p.part)).length/40000;
  between(rods('pilocytic',-40,125.5),0.015,0.12,'Rosenthal fibers in the tumor');assert(rods('hemangioblastoma',-43.38,129)>0.0005&&rods('hemangioblastoma',-41.5,124.5)===0,'Rosenthal fibers beside the hemangioblastoma')}
between(field('sega','ttf1',10,61,300,1).filter(brown).length/90000,0.03,0.2,'TTF-1 in the giant cell astrocytoma');

// ----- the same look at every magnification -----
// The mean color of a field from farther off against the close view, in every stain of each case.
const mean=(id,stain,x,y,px,w=256)=>{use(id,stain);const n=w/px,T=Math.min(n,64),t=new Uint8ClampedArray(T*T*4),s=[0,0,0];for(let b=0;b<n;b+=T)for(let a=0;a<n;a+=T){E.renderTile(x*1000-w/2+a*px,y*1000-w/2+b*px,px,T,t);for(let k=0;k<T*T;k++)for(let c=0;c<3;c++)s[c]+=t[4*k+c]}return s.map(v=>v/n/n)};
let worst=[0];
for(const [id,...places] of [['oligo',[-33.3,44],[-36.3,44.7],[-34.46,48.62]],['astro2',[-33.96,44],[-35.96,43.25],[-33,41.2]],['astro3',[-33.96,44],[-33,41.2]],['gbm',[-33.96,44]],
  ['pilocytic',[-41,124]],['pxa',[-60,89]],['sega',[10,61]],['hemangioblastoma',[-41.5,124.5]]])for(const stain of ['',...cases.get(id).stains.filter(s=>!/fish/.test(s))])for(const [x,y] of places){
  const near=mean(id,stain,x,y,1);
  for(const px of [4,8,16,32]){const far=mean(id,stain,x,y,px),d=Math.max(...far.map((v,i)=>Math.abs(v-near[i])));if(d>worst[0])worst=[d,id,stain||'H&E',px,x,y];assert(d<(stain?16:9),id+' '+(stain||'H&E')+' changes by '+d.toFixed(1)+' at '+px+' um per pixel, '+x+', '+y)}}
console.log('Gliomas: nuclei '+DIFFUSE.map(id=>pct(share[id])).join(', ')+' of the same field, Ki-67 '+found.join(', ')+', red to green '+ratio.map(v=>v.toFixed(2)).join(' ')+', greatest change of tone '+worst[0].toFixed(1)+' ('+worst.slice(1,4).join(' ')+')');
