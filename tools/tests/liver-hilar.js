// The perihilar cholangiocarcinoma: the stricture, the ducts above it, the nerve and the stains. Then the small vessels in the collagen of both
// cholangiocarcinomas. Coordinates in um.
const {API,ev}=require('../debug.js'),{rng}=require('../lib.js'),assert=require('node:assert/strict');
API.setPlane(0);API.setSex(0);
const use=(id,stain='')=>{API.setPathology(id);API.setStain(stain);API.identify(-91706,587505,1)},at=(x,y,px=0.5)=>API.identify(x,y,px);
const reaction=(id,stain,label,Q)=>{use(id,stain);let s=0,n=0;for(const [x,y] of Q){if(!label.test(at(x,y).part))continue;s+=ev('oMarker');n++}assert.ok(n>30,id+' '+stain+' '+n);return s/n};
// Widths in mm of what a horizontal line meets at a level
const across=(id,y,x0,x1,want,step=20)=>{use(id);let n=0;for(let x=x0;x<x1;x+=step){const q=at(x,y,4);if(want.test(q.organ+' / '+q.part))n++}return n*step/1000};
{
  const y=639600,before=across('',y,-40000,-26500,/duct \/ Lumen/),after=across('ecca',y,-40000,-26500,/duct \/ Lumen/);
  assert.ok(before>2.5&&after<0.35*before&&after>0.1,'lumen at the stricture '+before+' '+after);
  const vein=id=>across(id,y,-33000,-15000,/^Portal vein \/ (Blood|Lumen|Red cell)/i,40),v=[vein(''),vein('ecca')];assert.ok(v[0]>5&&Math.abs(v[1]-v[0])<0.12,'the portal vein is only touched: '+v);
  // It narrows over several millimeters, without a step.
  const width=[];for(let y=630000;y<=650000;y+=1000)width.push(across('ecca',y,-40000,-26500,/duct \/ Lumen/));
  const low=width.indexOf(Math.min(...width));assert.ok(low>6&&low<14&&width.every((w,i)=>!i||Math.abs(w-width[i-1])<1.3),'the duct narrows gradually '+width.map(w=>w.toFixed(1)));
  // Above the stricture the ducts are wide. Below it nothing changes.
  const up=[-56000,-50000].map(x=>{const w=id=>{use(id);let n=0;for(let y=606000;y<632000;y+=25)if(/hepatic duct/i.test(at(x,y,4).organ)&&/Lumen|bile/i.test(at(x,y,4).part))n++;return n*0.025};return [w(''),w('ecca')]});
  assert.ok(up.some(([a,b])=>a>0.3&&b>1.35*a),'ducts above the stricture '+JSON.stringify(up));
  const below=Array.from({length:120},(_,i)=>[-42000+(i%12)*1500,652500+Math.floor(i/12)*2600]),look=()=>below.map(([x,y])=>{const q=at(x,y,1);return q.organ+'/'+q.part});
  use('');const native=look();use('ecca');assert.deepEqual(look(),native,'below the tumor')
}
// Tumor lies in the sheath of a nerve, whose fibers are whole. The lining of the slit is dysplastic. The glands stain for keratin 7.
{
  use('ecca');const seen={};for(let y=640950;y<641750;y+=10)for(let x=-36820;x<-36020;x+=10){const p=at(x,y).part.replace(/^.* · /,'');seen[p]=(seen[p]||0)+1}
  const nerve=(seen['Nerve fascicle']||0)+(seen.Endoneurium||0)+Object.entries(seen).reduce((s,[k,n])=>s+(/axon|myelin|schwann|fiber/i.test(k)?n:0),0);
  assert.ok(nerve>500&&seen['perineural invasion']>60&&(seen['Perineurium']||0)>60,JSON.stringify(seen));
  const G=[];const r=rng(9);while(G.length<900)G.push([-36400+r()*2600,638600+r()*2400]);
  assert.ok(reaction('ecca','ck7',/malignant gland/,G)>0.6&&reaction('ecca','arginase-1',/malignant gland/,G)<0.02);
  use('ecca');assert.ok(G.filter(([x,y])=>/desmoplastic/.test(at(x,y).part)).length>0.5*G.length)
}
// Small vessels run through the collagen of both cholangiocarcinomas, and an endothelium lines the vein that holds tumor. CD34 shows them.
for(const [id,x,y] of [['icca',-91400,581900],['ecca',-35200,639200]]){
  use(id,'cd34');const r=rng(17);let vessel=0,wall=0,collagen=0;
  for(let k=0;k<9000;k++){const p=at(x+(r()-0.5)*1200,y+(r()-0.5)*1200).part,m=ev('oMarker');
    if(/(capillary|· vein)$/.test(p)){vessel++;if(m>0.5)wall++}else if(/stroma$/.test(p)){collagen++;assert.ok(m<0.5,p+' '+m)}}
  assert.ok(vessel>0.003*collagen&&vessel<0.05*collagen&&wall>0.15*vessel&&wall<0.8*vessel,id+' small vessels '+[vessel,wall,collagen])
}
console.log('Perihilar cholangiocarcinoma passed: stricture, wide ducts, nerve, stains and small vessels.');
