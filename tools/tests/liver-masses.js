// Masses of the liver: one site and one outline for five of them, the architecture, nuclei and stains that tell them apart, the liver around them,
// and the perihilar carcinoma with the ducts above it. Coordinates in um.
const {API,ev}=require('../debug.js'),{rng}=require('../lib.js'),assert=require('node:assert/strict');
API.setPlane(0);API.setSex(0);
const use=(id,stain='')=>{API.setPathology(id);API.setStain(stain);API.identify(-91706,587505,1)},at=(x,y,px=0.5)=>API.identify(x,y,px);
const X0=-93500,Y0=578500,masses=['hcc','hca','iha','fnh','icca'],own={iha:/^(Inflammatory|Bile ductule|Unpaired artery|Thin-walled vein|Perivascular)/,hcc:/^(Hepatocellular carcinoma|Bile |Nuclear)/,hca:/^(Hepatocellular adenoma|Unpaired artery|Thin-walled vein)/,fnh:/^(Focal nodular|Bile ductule)/,icca:/^Intrahepatic chol/};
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
  for(const id of ['hca','iha','fnh','icca']){
    use(id);assert.deepEqual(look(far),a,id+' reaches too far');
    const moved=look(near).filter((v,i)=>v!==b[i]).length;assert.ok(moved>20,id+' should push the liver beside it: '+moved);
    assert.ok(!look(near).some(p=>own[id].test(p.split('/')[1])),id+' outside its edge')}
}
// Without a capsule the edge curves around the central veins beside it. Each keeps its wall and the hepatocytes around it, which stain for glutamine synthetase.
for(const id of ['hca','iha','fnh']){
  use(id);const veins=[];let kept=0;
  for(let k=0;k<1400;k++){const t=k*Math.PI/700;for(let q=0.955;q<1.09;q+=0.0035){const x=X0+9400*q*Math.cos(t)*Math.cos(-0.3)-8300*q*Math.sin(t)*Math.sin(-0.3),y=Y0+9400*q*Math.cos(t)*Math.sin(-0.3)+8300*q*Math.sin(t)*Math.cos(-0.3);
    if(at(x,y,3).part!=='Central vein')continue;const v=veins.find(v=>Math.hypot(v[0]-x,v[1]-y)<150);if(!v)veins.push([x,y])}}
  for(const [x,y] of veins){
    // The middle of the vein: halfway between its walls, in two directions
    let X=x,Y=y;for(let n=0;n<4;n++){const reach=(a,b)=>{let l=0;while(l<90&&at(X+a*l,Y+b*l,1).part==='Central vein')l+=2;return l};X+=(reach(1,0)-reach(-1,0))/2;Y+=(reach(0,1)-reach(0,-1))/2}
    let r=0;while(r<90&&at(X+r,Y,1).part==='Central vein')r+=2;
    for(let k=0;k<32;k++)for(const l of [r+8,r+22,r+36]){const p=at(X+l*Math.cos(k*Math.PI/16),Y+l*Math.sin(k*Math.PI/16)).part;assert.ok(!own[id].test(p),id+' cuts the vein at '+[X,Y].map(v=>(v/1000).toFixed(3))+': '+p)}
    kept++}
  assert.ok(kept>=12,id+' veins at the edge: '+kept)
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
const normal=plates('',P),shape=Object.fromEntries([['hcc','HCT[0]'],['hca','HCAT'],['iha','IHT'],['fnh','FNT']].map(([id,sheet])=>[id,plates(id,P,sheet)]));
more(shape.hcc.depth,normal.depth,1.8,'plates of the carcinoma');
for(const id of ['hca','iha','fnh'])assert.ok(shape[id].depth<1.7*normal.depth,id+' plates '+shape[id].depth.toFixed(1)+' normal '+normal.depth.toFixed(1));
more(shape.hcc.density,normal.density,1.7,'crowding in the carcinoma');more(shape.hcc.area,normal.area,1.3,'nuclei of the carcinoma');
for(const id of ['hca','iha','fnh'])assert.ok(Math.abs(shape[id].density/normal.density-1)<(id==='iha'?0.3:0.2)&&Math.abs(shape[id].area/normal.area-1)<0.15,id+' nuclei '+JSON.stringify(shape[id])+' normal '+JSON.stringify(normal));
// Stains: the mean reaction of the places with a label
const reaction=(id,stain,label,Q=P)=>{use(id,stain);let s=0,n=0;for(const [x,y] of Q){if(!label.test(at(x,y).part))continue;s+=ev('oMarker');n++}assert.ok(n>30,id+' '+stain+' '+n);return s/n};
const cells=/hepatocytes|parenchyma|plates|pseudoglands$|solid|fatty|Hepatic sinusoid/;
const R=(stain,...ids)=>ids.map(id=>reaction(id,stain,cells));
{const [c,a,i,f]=R('reticulin','hcc','hca','iha','fnh');more(f,c,2,'reticulin framework');more(a,c,1.6,'reticulin framework of the adenoma');more(i,c,1.6,'reticulin framework of the inflammatory adenoma')}
// Endothelium: walk from a hepatocyte to the first sinusoid and see whether its wall stains.
const capillaries=id=>{
  use(id,'cd34');const q=rng(13);let n=0,on=0;
  for(const [x,y] of P){
    if(n===160)break;if(!/hepatocytes|parenchyma|plates|pseudoglands$|solid|fatty/.test(at(x,y).part))continue;
    const t=q()*2*Math.PI,m=[];
    for(let l=0;l<70;l+=0.5){const p=at(x+l*Math.cos(t),y+l*Math.sin(t),0.3).part;m.push(ev('oMarker'));if(p==='Hepatic sinusoid'){n++;if(Math.max(...m.slice(-7))>0.35)on++;break}if(!/hepatocytes|parenchyma|plates|pseudoglands|solid|fatty|canalic/.test(p))break}}
  return on/n
};
const vessels=Object.fromEntries(['','hcc','hca','iha','fnh'].map(id=>[id||'normal',capillaries(id)]));
assert.ok(vessels.hcc>0.85&&['hca','iha'].every(id=>vessels[id]>0.15&&vessels[id]<0.75)&&vessels.fnh<0.35&&vessels.normal<0.2,'CD34 '+JSON.stringify(vessels));
{const [c,...rest]=R('glypican-3','hcc','hca','iha','fnh');assert.ok(c>0.2&&rest.every(v=>v<0.02),'glypican-3 '+[c,rest])}
{const [c,a,i,f]=R('lfabp','hcc','hca','iha','fnh');assert.ok(a<0.03&&i>0.4&&f>0.4&&c>0.15,'LFABP '+[c,a,i,f])}
{const [c,a,i]=R('glutamine-synthetase','hcc','hca','iha');assert.ok(c>0.45&&a<0.06&&i<0.06,'glutamine synthetase '+[c,a,i]);
  use('fnh','glutamine-synthetase');let pos=0,n=0,beside=0,m=0;for(const [x,y] of P){if(!/hepatocytes/.test(at(x,y).part))continue;const on=ev('oMarker')>0.4;n++;if(on)pos++;if(ev(`fnScar(${x},${y})`)<70){m++;if(on)beside++}}
  assert.ok(pos/n>0.25&&pos/n<0.8&&beside/m<0.12,'map '+(pos/n).toFixed(2)+' beside the septa '+(beside/m).toFixed(2))}
// C-reactive protein and serum amyloid A mark the inflammatory adenoma and stop at its edge.
{
  const near=[];for(let k=0;k<700;k++){const t=k*2.399963,s=1.10+0.05*((k*0.618034)%1);near.push([X0+9400*s*Math.cos(t),Y0+8300*s*Math.sin(t)])}
  const [i,a,f]=R('crp','iha','hca','fnh'),[s]=R('saa','iha'),out=['crp','saa'].map(q=>reaction('iha',q,/parenchyma/,near));
  assert.ok(i>0.35&&a<0.06&&f<0.06&&s>0.25&&out[0]<0.08&&out[1]<0.03,'acute-phase proteins '+[i,a,f,s,...out].map(v=>v.toFixed(3)));
  // Its sinusoids are wide in places, and thick arteries, foci of inflammation and ductules lie between the plates.
  use('iha');const L=P.map(([x,y])=>at(x,y).part),part=re=>L.filter(p=>re.test(p)).length/L.length;
  assert.ok(part(/dilated sinusoid|pool of blood/)>0.04&&part(/dilated sinusoid|pool of blood/)<0.25&&part(/thick-walled artery/)>0.0012&&part(/^Lymphocyte$/)>0.003&&part(/focus of inflammation/)>0.002,
    [/dilated sinusoid/,/pool of blood/,/thick-walled artery/,/^Lymphocyte$/,/focus of inflammation/].map(re=>re.source+' '+part(re).toFixed(4)).join(', '))
}
// Every pseudogland of the carcinoma lies inside a plate: a ring of cells parts its lumen from the sinusoids.
{
  use('hcc');const inside=/pseudogland lumen|Bile in a pseudogland/,lumens=[];
  for(let y=579400;y<580400;y+=6)for(let x=-95000;x<-94000;x+=6)if(inside.test(at(x,y).part)&&!lumens.some(q=>Math.hypot(q[0]-x,q[1]-y)<34))lumens.push([x,y]);
  assert.ok(lumens.length>40,'pseudoglands '+lumens.length);let thin=0,rays=0;
  for(const [x,y] of lumens)for(let k=0;k<16;k++){const c=Math.cos(k*Math.PI/8),s=Math.sin(k*Math.PI/8);let l=0;while(l<60&&inside.test(at(x+l*c,y+l*s).part))l+=1;
    rays++;for(let m=1;m<8;m++)if(/Hepatic sinusoid|Red cell/.test(at(x+(l+m)*c,y+(l+m)*s).part)){thin++;break}}
  assert.ok(thin<0.01*rays,'lumens that reach a sinusoid '+thin+' of '+rays)
}
// The bands of the hyperplasia and of the inflammatory adenoma taper before they reach the edge. A walk just inside it crosses no scar.
for(const id of ['fnh','iha']){
  use(id);const scar=/scar|septum|ductule|artery|band|focus/i,n=3000;let cut=0;
  for(let k=0;k<n;k++){
    const t=k*2*Math.PI/n,c=Math.cos(t),s=Math.sin(t);let a=6500,b=12500;while(b-a>3){const m=(a+b)/2;if(own[id].test(at(X0+m*c,Y0+m*s,65).part))a=m;else b=m}
    if(scar.test(at(X0+(a-6)*c,Y0+(a-6)*s,1).part))cut++}
  assert.ok(cut<=3,id+': scar at '+cut+' of '+n+' places along the edge')
}
// Cholangiocarcinoma: glands express keratin 7 and no arginase. Trapped hepatocytes do the opposite. The middle has fewer of them.
{
  const Q=[];for(let k=0;k<3000;k++){const t=k*2.399963,a=ev(`hmDepth(0,0)`);void a;const s=0.86+0.13*((k*0.618034)%1);Q.push([X0+9400*s*Math.cos(t),Y0+8300*s*Math.sin(t)])}
  const gland=/ · glands$/,trapped=/trapped hepatocytes/;
  assert.ok(reaction('icca','ck7',gland)>0.6&&reaction('icca','arginase-1',gland)<0.02);
  assert.ok(reaction('icca','arginase-1',trapped,Q)>0.5&&reaction('icca','ck7',trapped,Q)<0.05);
  assert.ok(reaction('icca','albumin-ish',gland)>0.08);
  // Most of the epithelium forms glands with a lumen. The lobules that grow in cords are the smaller part.
  use('icca');{const parts=P.map(([x,y])=>[x,y,at(x,y).part]),cells=parts.filter(q=>gland.test(q[2])),lumens=parts.filter(q=>/ · lumen$/.test(q[2])).length,cords=cells.filter(([x,y])=>ev(`(()=>{iccLobule(${x},${y});return h2(icI,icJ,9506)<0.13})()`)).length;
    assert.ok(cells.length>300&&cords<0.3*cells.length&&lumens>0.05*cells.length,'glands '+[cells.length,cords,lumens])}
  const part=(lo,hi)=>{const L=P.filter(([x,y])=>{const d=ev(`hmDepth(${x},${y})`);return d>lo&&d<hi});return L.filter(([x,y])=>gland.test(at(x,y).part)).length/L.length};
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
{use('hcc','cd34');let n=0,on=0;for(let x=-101100;x<-100200;x+=1.5){if(at(x,585480,0.3).part==='Portal vein · endothelium'){n++;if(ev('oMarker')>0.6)on++}}assert.ok(n>1&&on===n,'endothelium of the vein '+[n,on])}
console.log('Liver masses passed: one site for five, plates '+normal.depth.toFixed(0)+' um deep in Normal, '+shape.hca.depth.toFixed(0)+' and '+shape.iha.depth.toFixed(0)+' in the adenomas, '+shape.fnh.depth.toFixed(0)+' in FNH, '+shape.hcc.depth.toFixed(0)+' in HCC; '+[normal,shape.hca,shape.iha,shape.fnh,shape.hcc].map(s=>s.density.toFixed(0)).join(', ')+' nuclei per mm2; stricture, wide ducts and nerve of the perihilar carcinoma.');
