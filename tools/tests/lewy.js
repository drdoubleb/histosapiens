// Parkinson's disease and dementia with Lewy bodies: which pigmented neurons go and which stay, where Lewy bodies and neurites lie, and what α-synuclein
// leaves alone. The normal nigra and locus coeruleus are checked with them.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.5)=>E.identify(x*1000,y*1000,px),brown=({rgb:[r,g,b]})=>r>b+30&&r>g+12;
const use=(pl,id,stain='')=>{E.setPlane(pl);E.setPathology(id);E.setStain(stain)};
function share([x0,y0,x1,y1],n,test,px){let k=0;for(let j=0;j<n;j++)for(let i=0;i<n;i++)if(test(at(x0+(x1-x0)*(i+0.37)/n,y0+(y1-y0)*(j+0.61)/n,px)))k++;return k/(n*n)}
const pigment=q=>/^(Pigmented neuron|Lewy body)$/.test(q.part);
// ---- substantia nigra, transverse midbrain ----
const compacta=[25.2,25.0,27.9,27.0],left={};
for(const id of ['','dlb','parkinson']){use(2,id);left[id]=share(compacta,330,pigment)}
assert(left['']>0.02,'pigmented neurons in Normal '+left['']);
const kept=id=>left[id]/left[''];
assert(kept('dlb')>0.3&&kept('dlb')<0.75&&kept('parkinson')>0.1&&kept('parkinson')<0.45&&kept('parkinson')<0.8*kept('dlb'),
  'nigra keeps '+kept('dlb').toFixed(2)+' and '+kept('parkinson').toFixed(2));
// Neuromelanin is brown on H&E and stays so on the immunostain, in Normal too. Nothing else there is.
for(const id of ['','parkinson']){
  use(2,id,'asyn');let other=0;
  for(let i=0;i<200;i++)for(let j=0;j<200;j++){const q=at(26.4+i*0.006,25.6+j*0.006);
    if(brown(q)&&!/Pigmented neuron|Lewy|neuromelanin|pigment/i.test(q.part))other++}
  assert(other<40,(id||'Normal')+' has '+other+' brown points outside neurons and neurites')
}
// ---- locus coeruleus, sagittal ----
{const box=[22.55,107.2,23.2,112],n={};for(const id of ['','parkinson']){use(1,id);n[id]=share(box,260,pigment)}
  assert(n['']>0.01&&n.parkinson<0.6*n['']&&n.parkinson>0.05*n[''],'locus coeruleus '+n['']+' '+n.parkinson)}
// ---- cortex and hippocampus ----
const cingulate=[8.0,43.7,9.4,45.1];
{const lewy=q=>q.part.startsWith('Cortical Lewy body'),n={};
  for(const id of ['','dlb','parkinson']){use(0,id,'asyn');n[id]=share(cingulate,300,q=>lewy(q)&&brown(q))}
  assert(n.dlb>0.0004&&n['']===0&&n.parkinson===0,'cortical Lewy bodies '+JSON.stringify(n));
  // In this Parkinson's disease the cortex is that of the normal slide.
  for(let k=0;k<900;k++){const x=8+1.4*((k*37%900)/900),y=43.7+1.4*(k/900),px=[0.5,2,8][k%3];
    use(0,'parkinson','asyn');const a=at(x,y,px);use(0,'','asyn');assert.deepEqual(a,at(x,y,px))}}
{const neurite=q=>q.part==='Lewy neurite',ca2=[29.2,98.4,30.1,99.1],ca1=[29.2,102.0,30.1,102.7];
  use(0,'dlb','asyn');const a=share(ca2,300,neurite),b=share(ca1,300,neurite);
  assert(a>0.004&&a>5*b,'neurites in CA2 '+a+' and CA1 '+b)}
// The putamen, thalamus and cerebellum are left as they are.
for(const [x,y] of [[27,78],[9,78],[44,122],[62,60],[-30,20]])for(const px of [0.5,4,32]){
  use(0,'parkinson');const a=at(x,y,px);use(0,'');assert.deepEqual(a,at(x,y,px),'spared at '+x+', '+y)}
console.log('Lewy body disease passed for loss in the nigra and locus coeruleus, cortical inclusions, CA2 neurites and spared cortex.');
