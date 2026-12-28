// Bacterial meningitis: pus in the subarachnoid space and along the vessels, none beyond the pia, and Gram-positive cocci in pairs. The exudate matches that
// of Naegleria cell by cell, apart from the organisms.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine(undefined,1,0);
const at=(x,y,px=0.3)=>E.identify(x*1000,y*1000,px),use=(id,stain='')=>{E.setPathology(id);E.setStain(stain)};
const BM='bacterial-meningitis',cell=/^(Neutrophil|Macrophage|Lymphocyte|Red cell|Apoptotic neutrophil)$/,ameba=/trophozoite$/;
// ---- one exudate, two organisms ----
{let n=0,same=0,amebae=0,cocci=0;
  for(let i=0;i<300;i++)for(let j=0;j<180;j++){const x=-60.18+i*0.0006,y=94.92+j*0.0006;use(BM);const a=at(x,y).part;use('naegleria');const b=at(x,y).part;
    if(a==='Diplococci'){cocci++;continue}if(ameba.test(b)){amebae++;continue}
    if(cell.test(a)||cell.test(b)){n++;if(a===b)same++}}
  assert(n>5000&&same/n>0.90&&amebae>150&&cocci>60,'shared exudate '+[n,same,amebae,cocci])}
// ---- the Gram stain ----
{use(BM,'gram');const violet=({rgb:[r,g,b]})=>r<90&&g<80&&b>r+20;let n=0,ok=0,wrong=0,off=0;const w=760,m=new Uint8Array(w*w);
  for(let j=0;j<w;j++)for(let i=0;i<w;i++){const q=E.identify(-60190+i*0.12,95045+j*0.12,0.12),b=q.part==='Diplococci';if(b){m[j*w+i]=1;n++;if(violet(q))ok++}else{off++;if(violet(q))wrong++}}
  assert(n>2500&&ok/n>0.85&&wrong/off<0.002,'Gram '+[n,ok,off,wrong]);
  // Each pair is about 2 µm long and 0.9 µm wide.
  const long=[],wide=[];
  for(let s=0;s<w*w;s++)if(m[s]===1){const q=[s],P=[];m[s]=2;let edge=false;while(q.length){const p=q.pop(),i=p%w,j=(p-i)/w;P.push([i,j]);if(!i||!j||i===w-1||j===w-1){edge=true;continue}for(const r of [p-1,p+1,p-w,p+w,p-w-1,p-w+1,p+w-1,p+w+1])if(m[r]===1){m[r]=2;q.push(r)}}
    if(edge||P.length<40)continue;let L=0,A=0;for(let k=0;k<P.length;k+=3)for(let l=k;l<P.length;l+=3){const d=Math.hypot(P[k][0]-P[l][0],P[k][1]-P[l][1]);if(d>L)L=d}A=P.length;long.push((L+1)*0.12);wide.push(A*0.0144/((L+1)*0.12))}
  long.sort((a,b)=>a-b);wide.sort((a,b)=>a-b);const mid=v=>v[v.length>>1];
  assert(long.length>25&&mid(long)>1.6&&mid(long)<2.6&&mid(wide)>0.55&&mid(wide)<1.1,'pairs '+long.length+', '+mid(long)+' × '+mid(wide))}
use('','gram');for(let i=0;i<4000;i++){const q=at(-60.2+(i%63)*0.003,94.9+(i/63|0)*0.003);assert(!(q.rgb[0]<90&&q.rgb[1]<80&&q.rgb[2]>q.rgb[0]+20),'violet in Normal · '+q.part)}
// ---- where the pus is ----
use(BM);
for(const [x,y] of [[-40,20.5],[-17,22],[-60,97],[-60,98.4]])assert.match(at(x,y,20).part,/purulent exudate|Leptomeningeal|Blood/,'exudate at '+x+', '+y);
{ // Neutrophils up to the pia, none in the cortex beneath, except beside a vessel.
  let above=0,beneath=0;for(let k=0;k<9000;k++){const x=-45.9+0.7*((k*457%9000)/9000),y=25.65+0.8*(k/9000),q=at(x,y);if(q.part==='Neutrophil'){use('');const o=at(x,y).part;use(BM);if(/^(Layer|Neuron|Pyramidal|Capillary|Cerebral)/.test(o))beneath++;else above++}}
  assert(above>250&&beneath===0,'neutrophils '+above+' above and '+beneath+' beneath the pia')}
{let n=0;for(let k=0;k<9000;k++){const x=-45.12+0.16*((k*457%9000)/9000),y=25.68+0.24*(k/9000);if(at(x,y).part==='Neutrophil')n++}assert(n>60,'neutrophils along the vessel '+n)}
assert.match(at(-30.95,15.3).part,/thrombus in a vein|Neutrophil/);
// ---- what stays as it is ----
for(const [x,y] of [[0,82],[-40,60],[10,45],[12,128],[42,116],[-52.85,128.25],[20,200],[-30,300]])for(const px of [0.5,4,32]){use(BM);const a=at(x,y,px);use('');assert.deepEqual(a,at(x,y,px),'spared at '+x+', '+y)}
for(const pl of [0,2]){E.setPlane(pl);const [x,y]=pl?[27.3,26.3]:[41.9,35.5];use(BM);const a=at(x,y);use('');assert.deepEqual(a,at(x,y),'another section')}
console.log('Bacterial meningitis passed for the shared exudate, Gram-positive pairs, the pia as a barrier, spread along vessels and spared tissue.');
