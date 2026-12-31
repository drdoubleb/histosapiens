// Masses of the liver: one site and one outline for four of them, the architecture, nuclei and stains that tell them apart, the liver around them,
// and the perihilar carcinoma with the ducts above it. Coordinates in um.
const {API,ev}=require('../debug.js'),{rng}=require('../lib.js'),assert=require('node:assert/strict');
API.setPlane(0);API.setSex(0);
const use=(id,stain='')=>{API.setPathology(id);API.setStain(stain);API.identify(-91706,587505,1)},at=(x,y,px=0.5)=>API.identify(x,y,px);
const X0=-93500,Y0=578500,masses=['hcc','hca','fnh','icca'],own={hcc:/^(Hepatocellular carcinoma|Bile |Nuclear)/,hca:/^(Hepatocellular adenoma|Unpaired artery|Thin-walled vein)/,fnh:/^(Focal nodular|Bile ductule)/,icca:/^Intrahepatic chol/};
const more=(a,b,times,what)=>assert.ok(a>times*b,what+': '+a.toFixed(3)+' against '+b.toFixed(3));
// The edge along 24 rays. It lies within 1.4 mm of the shared outline, and strays from it by more than a few um.
const edge={};
for(const id of masses){
  use(id);edge[id]=[];
  for(let k=0;k<24;k++){
    const t=k*Math.PI/12;let a=5000,b=13000;
    while(b-a>8){const m=(a+b)/2;if(own[id].test(at(X0+m*Math.cos(t),Y0+m*Math.sin(t),65).part))a=m;else b=m}
    const depth=ev(`hmDepth(${X0+a*Math.cos(t)},${Y0+a*Math.sin(t)})`);edge[id].push(depth)}
  const lo=Math.min(...edge[id]),hi=Math.max(...edge[id]);
  assert.ok(lo> -1400&&hi<1400&&hi-lo>200,id+' edge '+lo.toFixed(0)+' to '+hi.toFixed(0))
}
// The liver around the three that arise in a normal liver is pushed aside next to them and untouched farther out.
{
  const r=rng(5),far=[],near=[];
  while(far.length<260||near.length<260){
    const x=X0+(r()-0.5)*26000,y=Y0+(r()-0.5)*24000,d=ev(`hmDepth(${x},${y})`);
    if(d<-2400&&far.length<260)far.push([x,y]);else if(d<-900&&d>-1200&&near.length<260)near.push([x,y])}
  const look=P=>P.map(([x,y])=>{const q=at(x,y,1);return q.organ+'/'+q.part});
  use('');const a=look(far),b=look(near);
  for(const id of ['hca','fnh','icca']){
    use(id);assert.deepEqual(look(far),a,id+' reaches too far');
    const moved=look(near).filter((v,i)=>v!==b[i]).length;assert.ok(moved>20,id+' should push the liver beside it: '+moved);
    assert.ok(!look(near).some(p=>own[id].test(p.split('/')[1])),id+' outside its edge')}
}
// Inside there is no portal tract, bile duct or central vein.
const inside=(n,seed,min=900)=>{const r=rng(seed),P=[];while(P.length<n){const x=X0+(r()-0.5)*18000,y=Y0+(r()-0.5)*16000;if(ev(`hmDepth(${x},${y})`)>min)P.push([x,y])}return P};
const P=inside(2600,3,1500);
for(const id of masses){use(id);const bad=P.map(([x,y])=>at(x,y).part).filter(p=>/^(Portal|Bile duct$|Central vein|Interlobular)/.test(p));assert.equal(bad.length,0,id+' '+bad[0])}
// Plates: how far a hepatocyte lies from the nearest sinusoid. Nuclei: how many a square millimeter holds, and how large they are.
const plates=(id,Q,sheet)=>{
  use(id);const open=(x,y)=>/sinusoid|Red cell|Kupffer/.test(at(x,y,0.8).part);let sum=0,n=0;
  for(const [x,y] of Q){
    if(n===130)break;if(!/hepatocytes|parenchyma|plates|pseudoglands|solid|fatty/.test(at(x,y).part))continue;
    let d=90;for(let k=0;k<10;k++){const c=Math.cos(k*Math.PI/5),s=Math.sin(k*Math.PI/5);for(let l=3;l<d;l+=3)if(open(x+l*c,y+l*s)){d=l;break}}sum+=d;n++}
  // The cells come from a lattice: that of the normal plates, or that of a sheet.
  ev(sheet?`globalThis.nucleusAt=(x,y)=>{sheetCell(x,y,${sheet});sheetNucleus(x,y,0.5,${sheet},1.5,0.8);return [shI+','+shJ,shR,1]}`:
    'globalThis.nucleusAt=(x,y)=>{const i=floor((0.8*x+0.6*y)/20),j=floor((0.8*y-0.6*x)/20),k=plateAt(i,j),C=livPlates;return [i+","+j,C[k+2],C[k+5]?2:1]}');
  let count=0,area=0;const [X,Y]=sheet?[-91500,582000]:[-91610,587830];
  const seen=new Map();for(let y=Y-280;y<Y+280;y+=5)for(let x=X-280;x<X+280;x+=5){const [key,r,k]=globalThis.nucleusAt(x,y);if(r)seen.set(key,[r,k])}
  for(const [r,k] of seen.values()){count+=k;area+=k*Math.PI*r*r}
  delete globalThis.nucleusAt;return {depth:sum/n,density:count/0.3136,area:area/count}
};
const normal=plates('',P),shape=Object.fromEntries([['hcc','HCT[0]'],['hca','HCAT'],['fnh','FNT']].map(([id,sheet])=>[id,plates(id,P,sheet)]));
more(shape.hcc.depth,normal.depth,1.8,'plates of the carcinoma');
for(const id of ['hca','fnh'])assert.ok(shape[id].depth<1.7*normal.depth,id+' plates '+shape[id].depth.toFixed(1)+' normal '+normal.depth.toFixed(1));
more(shape.hcc.density,normal.density,1.7,'crowding in the carcinoma');more(shape.hcc.area,normal.area,1.3,'nuclei of the carcinoma');
for(const id of ['hca','fnh'])assert.ok(Math.abs(shape[id].density/normal.density-1)<0.2&&Math.abs(shape[id].area/normal.area-1)<0.15,id+' nuclei '+JSON.stringify(shape[id])+' normal '+JSON.stringify(normal));
// Stains: the mean reaction of the places with a label
const reaction=(id,stain,label,Q=P)=>{use(id,stain);let s=0,n=0;for(const [x,y] of Q){if(!label.test(at(x,y).part))continue;s+=ev('oMarker');n++}assert.ok(n>30,id+' '+stain+' '+n);return s/n};
const cells=/hepatocytes|parenchyma|plates|pseudoglands$|solid|fatty|Hepatic sinusoid/,any=/./;
const R=(stain,...ids)=>ids.map(id=>reaction(id,stain,cells));
{const [c,a,f]=R('reticulin','hcc','hca','fnh');more(f,c,2,'reticulin framework');more(a,c,1.6,'reticulin framework of the adenoma')}
// Endothelium: walk from a hepatocyte to the first sinusoid and see whether its wall stains.
const capillaries=id=>{
  use(id,'cd34');const q=rng(13);let n=0,on=0;
  for(const [x,y] of P){
    if(n===160)break;if(!/hepatocytes|parenchyma|plates|pseudoglands$|solid|fatty/.test(at(x,y).part))continue;
    const t=q()*2*Math.PI,m=[];
    for(let l=0;l<70;l+=0.5){const p=at(x+l*Math.cos(t),y+l*Math.sin(t),0.3).part;m.push(ev('oMarker'));if(p==='Hepatic sinusoid'){n++;if(Math.max(...m.slice(-7))>0.35)on++;break}if(!/hepatocytes|parenchyma|plates|pseudoglands|solid|fatty|canalic/.test(p))break}}
  return on/n
};
const vessels=Object.fromEntries(['','hcc','hca','fnh'].map(id=>[id||'normal',capillaries(id)]));
assert.ok(vessels.hcc>0.85&&vessels.hca>0.15&&vessels.hca<0.75&&vessels.fnh<0.35&&vessels.normal<0.2,'CD34 '+JSON.stringify(vessels));
{const [c,a,f]=R('glypican-3','hcc','hca','fnh');assert.ok(c>0.2&&a<0.02&&f<0.02,'glypican-3 '+[c,a,f])}
{const [c,a,f]=R('lfabp','hcc','hca','fnh');assert.ok(a<0.03&&f>0.4&&c>0.15,'LFABP '+[c,a,f])}
{const [c,a]=R('glutamine-synthetase','hcc','hca');assert.ok(c>0.45&&a<0.06,'glutamine synthetase '+[c,a]);
  use('fnh','glutamine-synthetase');let pos=0,n=0,beside=0,m=0;for(const [x,y] of P){if(!/hepatocytes/.test(at(x,y).part))continue;const on=ev('oMarker')>0.4;n++;if(on)pos++;if(ev(`fnScar(${x},${y})`)<70){m++;if(on)beside++}}
  assert.ok(pos/n>0.25&&pos/n<0.8&&beside/m<0.12,'map '+(pos/n).toFixed(2)+' beside the septa '+(beside/m).toFixed(2))}
// Cholangiocarcinoma: glands express keratin 7 and no arginase. Trapped hepatocytes do the opposite. The middle has fewer of them.
{
  const Q=[];for(let k=0;k<3000;k++){const t=k*2.399963,a=ev(`hmDepth(0,0)`);void a;const s=0.86+0.13*((k*0.618034)%1);Q.push([X0+9400*s*Math.cos(t),Y0+8300*s*Math.sin(t)])}
  const gland=/cords and tubules/,trapped=/trapped hepatocytes/;
  assert.ok(reaction('icca','ck7',gland)>0.6&&reaction('icca','arginase-1',gland)<0.02);
  assert.ok(reaction('icca','arginase-1',trapped,Q)>0.5&&reaction('icca','ck7',trapped,Q)<0.05);
  assert.ok(reaction('icca','albumin-ish',gland)>0.08);
  use('icca');const part=(lo,hi)=>{const L=P.filter(([x,y])=>{const d=ev(`hmDepth(${x},${y})`);return d>lo&&d<hi});return L.filter(([x,y])=>gland.test(at(x,y).part)).length/L.length};
  more(part(1500,3500),part(6500,9000),1.35,'cells at the edge and in the middle')
}
// The capsule of the carcinoma closes most of the way round. The vein beside it holds tumor and blood.
{
  use('hcc');let closed=0;for(let k=0;k<72;k++){const t=k*Math.PI/36;let hit=false;for(let d=6200;d<11500&&!hit;d+=15)hit=/capsule/.test(at(X0+d*Math.cos(t),Y0+d*Math.sin(t),4).part);if(hit)closed++}
  assert.ok(closed>=54,'capsule in '+closed+' of 72 directions');
  const seen={};for(let y=585000;y<586000;y+=20)for(let x=-101200;x<-100200;x+=20){const p=at(x,y,2).part;seen[p]=(seen[p]||0)+1}
  assert.ok(seen['Hepatocellular carcinoma · tumor in a portal vein']>300&&seen['Portal vein · blood']>60&&seen['Portal vein · wall']>40,JSON.stringify(seen))
}
// The adenoma is fatty and bleeds. The hyperplasia is not and does not.
{const part=(id,re)=>{use(id);return P.filter(([x,y])=>re.test(at(x,y).part)).length/P.length};
  assert.ok(part('hca',/^Fat droplet$/)>0.10&&part('hca',/hemorrhage/)>0.01&&part('fnh',/^Fat droplet$|hemorrhage/)===0&&part('fnh',/scar|septum|artery/)>0.08)}

// ----- perihilar carcinoma -----
// Widths in mm of what a horizontal line meets at a level
const across=(id,y,x0,x1,want,step=20)=>{use(id);let n=0;for(let x=x0;x<x1;x+=step){const q=at(x,y,4);if(want.test(q.organ+' / '+q.part))n++}return n*step/1000};
{
  const y=639600,before=across('',y,-40000,-26500,/duct \/ Lumen/),after=across('ecca',y,-40000,-26500,/duct \/ Lumen/);
  assert.ok(before>2.5&&after<0.35*before&&after>0.1,'lumen at the stricture '+before+' '+after);
  const vein=id=>across(id,y,-33000,-15000,/^Portal vein \/ (Blood|Lumen|Red cell)/i,40),v=[vein(''),vein('ecca')];assert.ok(v[0]>5&&Math.abs(v[1]-v[0])<0.12,'the portal vein is only touched: '+v);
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
{use('hcc','cd34');let n=0,on=0;for(let x=-101100;x<-100200;x+=1.5){if(at(x,585480,0.3).part==='Portal vein · endothelium'){n++;if(ev('oMarker')>0.6)on++}}assert.ok(n>1&&on===n,'endothelium of the vein '+[n,on])}
console.log('Liver masses passed: one site for four, plates '+normal.depth.toFixed(0)+' um deep in Normal, '+shape.hca.depth.toFixed(0)+' in HCA, '+shape.fnh.depth.toFixed(0)+' in FNH, '+shape.hcc.depth.toFixed(0)+' in HCC; '+[normal,shape.hca,shape.fnh,shape.hcc].map(s=>s.density.toFixed(0)).join(', ')+' nuclei per mm2; stricture, wide ducts and nerve of the perihilar carcinoma.');
