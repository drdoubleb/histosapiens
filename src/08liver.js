// ===== medical liver disease =====
// Each case keeps the lobules, tracts, sinusoids and hepatocytes of 04e_tissues_liver.js, so the same tract can be compared with Normal and between
// cases. A rule changes them:
//   grow, rag, fray   um by which a tract is larger than normal, how unevenly, and how ragged its edge is where hepatocytes are lost
//   spur, reach       half the width and the length (um) of the fibrous septa that leave it along the borders of the lobules
//   vein              um of scar around the central vein
//   fat               the share of places that hold a fat droplet, from the zone (0 at the central vein, 1 at the tract)
//   body              which special cells or foci stand in the lobule, and how many
//   load, kind        the share of places that hold an inflammatory cell, and which
//   duct              what becomes of the bile duct
//   ductules          how many small ductules line the edge of the tract
//   tint              the stain of the inflammatory cells of a tract where they are too small to draw, per share of places taken
//   far               eosin and hematoxylin of a tract from far off
// Everything is decided once, at the middle of the cell, droplet or focus. The normal liver runs through the same drawing for the special stains.
const LIV_RULES={
  'mash':{grow:5,rag:4,fray:2,vein:9},
  'hepatitis-b':{grow:14,rag:9,fray:5,far:[0.69,0.18]},
  'hemochromatosis':{grow:12,rag:8,fray:2,spur:9,reach:170},
  'a1at':{grow:10,rag:7,fray:3,spur:7,reach:130},
  'acetaminophen':{grow:0,rag:0,fray:0},
  'hepatitis-c':{grow:30,rag:15,fray:9,spur:12,reach:300,tint:0.45,far:[0.50,0.33]},
  'aih':{grow:42,rag:24,fray:19,spur:9,reach:130,tint:0.34,far:[0.51,0.28]},
  'pbc':{grow:40,rag:13,fray:8,spur:6,reach:100,tint:0.34,far:[0.51,0.24]},
  'psc':{grow:38,rag:11,fray:4,spur:9,reach:200,far:[0.69,0.14]},
  'ecca':{grow:20,rag:8,fray:3,far:[0.48,0.13]}
};
const HEPTR=[0.68,0.049];                         // a normal tract from far off
let hepRule=null,hepKind='',hepScar=false,hepByCell=false;   // (hepScar: the whole liver is cirrhotic)
// The liver keeps its own drawing while one of these stains is on.
const HEPS=['masson','reticulin','iron','pasd','rhodanine','ck7','hbsag','glutamine-synthetase','cd34','glypican-3','arginase-1','lfabp','albumin-ish','crp','saa','beta-catenin'];
let hepStain=0;
function livSelect(){
  hepRule=null;hepKind='';hepScar=pathOn('cirrhosis')||pathOn('hcc');
  hepWide=pathOn('ecca')?1:0;
  for(const id in LIV_RULES)if(pathOn(id)){hepRule=LIV_RULES[id];hepKind=id}
  // (these change the hepatocytes themselves)
  hepByCell=['mash','hepatitis-b','hemochromatosis','a1at','acetaminophen','ecca'].includes(hepKind);
}
// ----- the outline of a tract in disease -----
// voro3 has just looked at the same place. sgT: um outside the normal tract. sgV: whether the nearest collagen is the scar around the central vein.
let sgT=0,sgV=0;
function sickGap(x,y){
  const q=vF3-vF,R=hepRule;
  sgT=q>470?299:tractFrom(x,y,vF,vF2,vF3);sgV=0;
  if(!R)return sgT;
  let g=sgT-R.grow;
  if(g<140)g-=R.rag*2*(vnoise(x/83,y/79,8501)-0.5)+R.fray*(1.3*vnoise(x/27,y/25,8502)+0.7*vnoise(x/12,y/12,8503)-1);
  if(R.spur&&sgT<R.reach){
    // Distance to the border between the two nearest lobules, with a sign, so that the septum can wander from one side of it to the other
    const s=vDx-wDx||vDy-wDy,m=(s<0?-1:1)*(vF2*vF2-vF*vF)/(2*hyp(vDx-wDx,vDy-wDy));
    if(abs(m)<95){
      const b=abs(m+sstep(0,60,sgT)*(52*(vnoise(x/170,y/160,8508)-0.5)+17*(vnoise(x/52,y/55,8509)-0.5))),l=R.reach*(0.35+0.85*vnoise(x/610,y/570,8504)),w=R.spur*(1.25-1.15*mx(0,sgT)/l)*(0.6+0.8*vnoise(x/64,y/61,8505));
      if(w>0.6)g=sMin(g,b-w+7*(vnoise(x/31,y/34,8506)-0.5),15)}
  }
  if(R.vein){
    let v=vF-36.2-26*h2(vI,vJ,64);if(v<140)v-=R.vein*(0.1+1.5*vnoise(x/47,y/43,8507)+1.1*(vnoise(x/15,y/16,8510)-0.5));
    if(v<g){g=v;sgV=1}
  }
  if(hepKind==='hepatitis-c')g=sMin(g,-aggAt(x,y),18);
  if(hepKind==='pbc')g=sMin(g,-7-floridAt(x,y),18);
  if(hepKind==='psc')g=sMin(g,-9-onionAt(x,y),18);
  return g
}
// 0 around the central vein, 1 beside the tracts, from the registers that voro3 and sickGap have left
function sickZone(){return c01(0.5+0.5*(sstep(300,20,sgT)-sstep(290,40,vF-47)))}
// ----- places that hold one thing each -----
// Rows of m numbers kept for each place of a lattice: i, j, cellAge and what was found there. A tile is drawn row by row, so a table is n places wide,
// as many as a tile can show, and only eight deep. n is a power of two. Where two rules may meet in one picture, each adds its own multiple of HEPOWN to i,
// or a place at the border would belong to the one that was asked first.
const HEPOWN=1048576;
function hepTable(n,m){return {n,m,a:new Float64Array(n*8*m).fill(1e9)}}
function hepAt(T,i,j,find){
  const n=T.n,m=T.m,a=T.a,k=((i&n-1)+n*(j&7))*m;
  if(a[k]!==i||a[k+1]!==j||a[k+2]!==cellAge){a[k]=i;a[k+1]=j;a[k+2]=cellAge;for(let p=3;p<m;p++)a[k+p]=0;regKeep();askFinest(find,i,j,a,k);regBack()}
  return k
}
// At which of the nine places at and around (i, j) is anything found? One bit for each, row by row. Kept in slot s of its row, with 1 added.
function hepRound(T,i,j,find,s){
  const k=hepAt(T,i,j,find),a=T.a;let v=a[k+s];
  if(!v){v=1;for(let q=-1,b=1;q<=1;q++)for(let p=-1;p<=1;p++,b*=2)if(a[hepAt(T,i+p,j+q,find)+3])v+=b;a[hepAt(T,i,j,find)+s]=v}
  return v-1
}
function hepAny(T,i,j,find,s){return hepRound(T,i,j,find,s)>0}
let hepBodies=null,hepFats=null,hepCells=null;
function hepTables(){hepBodies=hepTable(64,9);hepFats=hepTable(128,8);hepCells=hepTable(256,9)}
function hepSeed(i,j,size,jit,seed){const h=hi(i,j,seed);hepX=(i+0.5+((h&65535)/65536-0.5)*jit)*size;hepY=(j+0.5+((h>>>16)/65536-0.5)*jit)*size}
let hepX=0,hepY=0;
// ----- bodies: ballooned cells (1), dying cells (2), foci of inflammation (3), rosettes (4) -----
// Slots: 3 kind, 4 radius, 5 and 6 the middle, 7 a random number.
const BDS=50,BDJ=0.72;
function bodyFind(i,j,a,k){
  hepSeed(i,j,BDS,BDJ,8511);
  const X=hepX,Y=hepY,z=h2(i,j,8512),s=h2(i,j,8513),inr=cellInr(i,j,BDS,BDJ,8511)-1;let kind=0,r=0;
  voro3(X,Y,1150,0.55,63);
  const g=sickGap(X,Y),T=sgT,v=vF-36.2-26*h2(vI,vJ,64),zone=sickZone(),patch=vnoise(X/190,Y/170,8514);
  if(hepKind==='mash'){
    if(z<1.15*sstep(0.60,0.12,zone)*sstep(0.25,0.56,patch)){kind=1;r=13+7.5*s}
    else if(z>0.96)kind=3,r=12+8*s}
  else if(hepKind==='hepatitis-b'){if(z<0.02)kind=2,r=6+1.8*s;else if(z>0.955)kind=3,r=10+8*s}
  else if(hepKind==='hepatitis-c'){if(z<0.035)kind=2,r=6+1.8*s;else if(z>0.94)kind=3,r=11+9*s}
  else if(hepKind==='aih'){
    if(g<80&&z<0.80*sstep(80,30,g))kind=4,r=17+5*s;
    else if(z<0.03)kind=2,r=6+1.8*s;
    else if(z>0.90-0.2*sstep(120,20,v))kind=3,r=13+13*s}
  else if(hepKind==='acetaminophen'){if(z<0.75&&abs(necAt(X,Y,T,v))<26)kind=1,r=10.5+4*s}
  if(!kind)return;
  r=mn(r,inr);
  // Clear of the collagen, the vein and the capsule
  if(livEdge(X,Y,hepO)<r+(kind===4?1:3)||v<r+4||r<(kind===2?5.2:9))return;
  a[k+3]=kind;a[k+4]=r;a[k+5]=X;a[k+6]=Y;a[k+7]=s
}
let boK=0,boG=0,boU=0,boV=0,boR=0,boZ=0,boN=0,boM=0;
// um inside the nearest body (boG, negative outside), its kind and the offset from its middle
function bodyAt(x,y){
  boK=0;boG=-99;
  if(!hepRule)return;
  const i=floor(x/BDS),j=floor(y/BDS);
  if(!hepAny(hepBodies,i,j,bodyFind,8))return;
  // A body reaches 25 um from its middle, and nothing asks for one more than 12 um away.
  const X=x-i*BDS,Y=y-j*BDS,p0=X<30?-1:0,p1=X>BDS-30?1:0,q1=Y>BDS-30?1:0;
  for(let q=Y<30?-1:0;q<=q1;q++)for(let p=p0;p<=p1;p++){
    const k=hepAt(hepBodies,i+p,j+q,bodyFind),a=hepBodies.a;
    if(!a[k+3])continue;
    const u=x-a[k+5],v=y-a[k+6],r=hyp(u,v);if(r>37)continue;
    const c=u/(r+0.1),s=v/(r+0.1),f=a[k+7];
    // A ballooned cell has blunt corners where its neighbors press on it.
    let e=1+0.17*(vnoise(1.7*c+i+p,1.7*s+j+q,8515)-0.5);
    if(a[k+3]===1){const n=4+Math.round(2.6*f*7%2.6),w=TAU/n,t=((atan2(v,u)+9*f)%w+w)%w-w/2;e=(0.30+0.72*cos(w/2)/cos(t))*(1+0.26*(vnoise(1.9*c+i+p,1.9*s+j+q,8516)-0.5))}
    const g=a[k+4]*e-r;
    if(g>boG&&g>-12){boG=g;boK=a[k+3];boU=u;boV=v;boR=a[k+4];boZ=a[k+7];boN=i+p;boM=j+q}}
}
// ----- fat -----
// Slots: 3 radius, 4 and 5 the middle, 6 the angle of the flattened nucleus beside it (9: none).
const FTS=28,FTJ=0.8,FTR=8.4;   // (FTR: how large they get where nothing is asked about the room)
function fatShare(zone,X,Y){
  const p=vnoise(X/150,Y/135,8521);
  return hepKind==='mash'?0.90*sstep(0.95,0.30,zone+0.55*(p-0.5)):
    hepKind==='hepatitis-c'?0.42*sstep(0.60,0.86,p):
    hepKind==='acetaminophen'?0.10:0.012
}
function fatFind(i,j,a,k){
  if(!hepRule)return;
  hepSeed(i,j,FTS,FTJ,8520);
  const X=hepX,Y=hepY,z=h2(i,j,8522);
  voro3(X,Y,1150,0.55,63);sickGap(X,Y);
  if(h2(i,j,8523)>=fatShare(sickZone(),X,Y))return;
  const v=vF-36.2-26*h2(vI,vJ,64);
  let r=mn(cellInr(i,j,FTS,FTJ,8520)-0.45,2.8+15*z*z);
  if(hepKind==='acetaminophen'&&necAt(X,Y,sgT,v)>-12)return;
  bodyAt(X,Y);
  r=mn(r,mn(mn(livEdge(X,Y,hepO)-2.6,v-3),-boG-1.4));
  if(r<2.6)return;
  a[k+3]=r;a[k+4]=X;a[k+5]=Y;a[k+6]=9
}
// The share of a pixel that they take from farther off, without a look at what is around them
function sickFatFar(x,y,px,zone){
  const i=floor(x/FTS-0.5),j=floor(y/FTS-0.5),f=fatShare(zone,x,y);let c=0;
  if(f>0)for(let n=0;n<4;n++){
    const p=i+(n&1),q=j+(n>>1);if(h2(p,q,8523)>=f)continue;
    hepSeed(p,q,FTS,FTJ,8520);const z=h2(p,q,8522);c+=discShare(hyp(x-hepX,y-hepY),mn(FTR,2.8+15*z*z),px)}
  return mn(1,c)
}
let fdG=0,fdR=0,fdU=0,fdV=0,fdI=0,fdJ=0;
// um outside the nearest droplet (negative inside), its radius and the offset from its middle
function fatAt(x,y){
  fdG=99;fdR=0;
  if(!hepRule)return;
  const i=floor(x/FTS),j=floor(y/FTS),a=hepFats.a;
  if(!hepAny(hepFats,i,j,fatFind,7))return;
  // Nothing asks for a droplet more than 9 um away.
  const X=x-i*FTS,Y=y-j*FTS,p0=X<21?-1:0,p1=X>FTS-21?1:0,q1=Y>FTS-21?1:0;
  for(let q=Y<21?-1:0;q<=q1;q++)for(let p=p0;p<=p1;p++){
    const k=hepAt(hepFats,i+p,j+q,fatFind);
    if(!a[k+3])continue;
    const u=x-a[k+4],v=y-a[k+5],g=hyp(u,v)-a[k+3];
    if(g<fdG&&g<9){fdG=g;fdR=a[k+3];fdU=u;fdV=v;fdI=i+p;fdJ=j+q}}
}
// The nucleus of a cell that a large droplet fills is pushed to its rim and flattened. The angle leaves the most room to the droplets around it.
function fatNucleus(i,j){
  const k=hepAt(hepFats,i,j,fatFind),a=hepFats.a;
  if(a[k+6]!==9)return a[k+6];
  const r=a[k+3],X=a[k+4],Y=a[k+5],t0=TAU*h2(i,j,8525);let best=2.1,at=-1;
  regKeep();
  if(r>6.2&&h2(i,j,8526)<0.86)for(let n=0;n<8;n++){
    const t=(t0+n*TAU/8)%TAU,nx=X+(r+1.85)*cos(t),ny=Y+(r+1.85)*sin(t);let m=9;
    for(let q=-1;q<=1;q++)for(let p=-1;p<=1;p++)if(p||q){
      const l=hepAt(hepFats,i+p,j+q,fatFind);if(a[l+3])m=mn(m,hyp(nx-a[l+4],ny-a[l+5])-a[l+3])}
    bodyAt(nx,ny);m=mn(mn(m,-boG),livEdge(nx,ny,hepO)-1);
    if(m>best){best=m;at=t}
    if(m>5)break}
  regBack();
  return a[k+6]=at
}
// ----- necrosis of zone 3 -----
// um inside the necrotic zone. It surrounds the central vein and leaves a sleeve of living cells around each tract. T: um outside the tract,
// v: um from the wall of the vein.
function necAt(x,y,T,v){
  const n=vnoise(x/130,y/120,8531)-0.5,m=vnoise(x/38,y/41,8532)-0.5;
  return mn(T-168-120*n-34*m,300+150*n-v+26*m)
}
// ----- the depth of the plates in disease -----
// Droplets, bodies and the flat nuclei beside droplets close the sinusoids that would cross them.
function sickDepth(d,x,y){
  bodyAt(x,y);
  if(boG> -6&&boK!==3)d=sMax(d,boG+1.3,3);
  fatAt(x,y);
  if(fdG<7){
    d=sMax(d,1.6-fdG,2.5);
    if(fdR>6.2){const t=fatNucleus(fdI,fdJ);if(t>=0){const r=fdR+1.85;d=sMax(d,5-hyp(fdU-r*cos(t),fdV-r*sin(t)),2)}}}
  return d
}
// Is there room for the nucleus of an ordinary hepatocyte?
function sickFree(x,y,need){
  bodyAt(x,y);if(boG>-need-0.6)return false;
  fatAt(x,y);if(fdG<need-1.6)return false;
  if(fdR>6.2&&fdG<9){const t=fatNucleus(fdI,fdJ),r=fdR+1.85;if(t>=0&&hyp(fdU-r*cos(t),fdV-r*sin(t))<need+3.6)return false}
  return true
}
// ----- inflammatory cells -----
// One lattice for all of them. Slots: 3 kind (1 lymphocyte, 2 plasma cell, 3 neutrophil, 4 eosinophil, 5 macrophage, 6 large lymphoid cell,
// 7 lymphocyte inside a hepatocyte), 4 room, 5 and 6 the middle.
const IMS=6.1,IMJ=0.70,IMR=[0,2.8,4.2,4.5,4.4,5.6,4.0,2.9];
function hepLoad(X,Y,i,j){
  // Leaves the kind in hepW.
  hepW=1;
  voro3(X,Y,1150,0.55,63);
  const g=sickGap(X,Y),T=sgT,scar=sgV,v=vF-36.2-26*h2(vI,vJ,64),z=h2(i,j,8543),
    crowd=0.62*vnoise(X/42,Y/38,8544)+0.38*vnoise(X/17,Y/18,8545),clump=sstep(0.25,0.62,crowd);
  if(v<3)return 0;
  let p=0;
  if(hepKind==='mash'){
    if(g<0)p=scar?0.04:0.03+0.10*clump;
    else{
      bodyAt(X,Y);
      if(boK===3)p=0.86*sstep(-7,3,boG);
      else if(boK===1&&boG<-2.5)p=0.42*sstep(-11,-4,boG);
      else p=0.004;
      hepW=boK===1?(z<0.72?3:1):z<0.3?3:z<0.42?5:1}}
  else if(hepKind==='hepatitis-b'){
    if(g<0)p=0.10+0.52*clump;else{bodyAt(X,Y);p=boK===3?0.84*sstep(-7,3,boG):0.30*sstep(16,2,g)*clump+0.010}
    hepW=z<0.05?2:z<0.09?5:1}
  else if(hepKind==='hepatitis-c'){
    const a=aggAt(X,Y);
    if(g<0)p=mx(0.42+0.56*clump,0.99*sstep(-3,5,a));
    else{bodyAt(X,Y);p=boK===3?0.86*sstep(-7,3,boG):0.62*sstep(26,2,g)*clump+0.016}
    hepW=a>26?6:z<0.05&&a<0?2:z<0.07&&a<0?4:1}
  else if(hepKind==='aih'){
    const nest=vnoise(X/47,Y/44,8546);
    if(g<0)p=0.66+0.33*clump;
    else{bodyAt(X,Y);p=boK===3?0.88*sstep(-7,3,boG):boK===4&&boG>-1.5?0:0.95*sstep(62,2,g)*sstep(0.30,0.56,crowd)+0.02+0.3*sstep(60,5,v)*clump}
    hepW=z<0.22+0.62*sstep(0.40,0.62,nest)?2:z>0.955?4:1;
    if(g>5&&g<60&&h2(i,j,8547)<0.10)hepW=7}
  else if(hepKind==='pbc'){
    // Lymphocytes crowd around the duct and its granuloma. Farther out there are fewer cells, with more plasma cells and eosinophils among them.
    floridAt(X,Y);const a=lvdG,near=sstep(-10,6,lvdL);
    if(g<0)p=a>-1.5?(a>7?0.06:0.30):mx(0.24+0.50*clump,0.95*near);else p=0.40*sstep(18,2,g)*clump+0.006;
    hepW=near>0.5?(z<0.08?2:z<0.12?4:1):z<0.24?2:z<0.34?4:z<0.38?5:1}
  else if(hepKind==='psc'){
    const a=onionAt(X,Y);
    if(g<0)p=a>-3?0.025:0.12+0.36*clump*sstep(-34,-6,g);else p=0.14*sstep(14,2,g)*clump+0.004;
    hepW=z<0.10?2:z<0.24?3:1}
  else if(hepKind==='ecca'){
    if(g<0)p=0.05+0.30*sstep(-30,-6,g)*clump;else p=0.008;
    hepW=z<0.62?3:1}
  else if(hepKind==='acetaminophen'){
    const n=necAt(X,Y,T,v);
    if(g<0)p=0.07;else p=n>0?0.045+0.13*sstep(46,6,n):0.006;
    hepW=n>0?(z<0.45?5:z<0.75?3:1):1}
  else{p=g<0?0.05:0.002;hepW=1}
  return p
}
let hepW=0;
// First each place is asked on its own, then its neighbors. Slot 7: its number, 8: 1 it stands, 2 it does not.
function cellFind(i,j,a,k){
  hepSeed(i,j,IMS,IMJ,8541);const X=hepX,Y=hepY,own=h2(i,j,8542);
  if(own>0.99||own>=hepLoad(X,Y,i,j))return;
  a[k+3]=hepW;a[k+4]=IMR[hepW];a[k+5]=X;a[k+6]=Y;a[k+7]=own
}
function imStands(i,j){
  const k=hepAt(hepCells,i,j,cellFind),a=hepCells.a;if(!a[k+3])return -1;
  if(!a[k+8]){regKeep();a[k+8]=imRoom(i,j,a,k)?1:2;regBack()}
  return a[k+8]===1?k:-1
}
function imRoom(i,j,a,k){
  const r=a[k+4],X=a[k+5],Y=a[k+6],own=a[k+7];
  // Of two cells that would cover each other one stands: the larger kind, then the one with the smaller number.
  for(let q=-2;q<=2;q++)for(let p=-2;p<=2;p++)if(p||q){
    const l=hepAt(hepCells,i+p,j+q,cellFind);if(!a[l+3])continue;
    const s=a[l+4],o=a[l+7];
    if(hyp(a[l+5]-X,a[l+6]-Y)<0.80*(r+s)&&(s>r||s===r&&o<own))return false}
  // Clear of the vessels and ducts, and of the ductules
  voro3(X,Y,1150,0.55,63);
  const gap=sickGap(X,Y);
  if(gap<12){
    triadAt(X,Y,1e3,1e3,hepO);if(tpG<r+0.4)return false;
    if(ductuleShare())for(let n=0;n<7;n++){const t=n*TAU/6,l=n<6?r+0.3:0;if(ductCordAt(X+l*cos(t),Y+l*sin(t))>-0.2)return false}}
  if(gap>0&&hepKind!=='acetaminophen'){ // not over the nucleus of a hepatocyte. One that has entered the cell lies wholly inside it.
    hepCell(X,Y);const k7=a[k+3]===7,C=livPlates,h=hepK;
    if(k7){if(h<0||livDepth(X,Y)<4.4)return false;hepOwn(X,Y,3);if(hepB<2.4)return false}
    if(h>=0){const u=X-C[h+3],v=Y-C[h+4];if(mn(hyp(u-C[h+5],v-C[h+6]),hyp(u+C[h+5],v+C[h+6]))<C[h+2]+(k7?4.7:0.8*r))return false}}
  if(-1000*sdf(hepO.sh,X/1000,Y/1000)-40<r+0.5||hepO.sheath&&hepO.sheath(X,Y)<r)return false;
  bodyAt(X,Y);if(boK&&boK!==3&&boG>-r+0.6)return false;
  fatAt(X,Y);return fdG>=r-0.4
}
// Draws the cells over what is there. Returns the share of the pixel that they cover. The fades of cells end below 4 um per pixel, one of the levels
// at which the viewer draws, because a cell costs as much at a tenth of its strength as at full strength.
// Where cells have faded into a tint, their nuclei still stipple it: a factor around 1.
function stipple(x,y,px){return px>1.4&&px<13?1+1.9*(vnoise(x/4.6,y/4.8,8580)-0.5)*sstep(1.4,3.2,px)*det(px,4.5,13):1}
function sickCells(x,y,px){
  const w=det(px,1.4,3.9);if(!w)return 0;
  const i=floor(x/IMS),j=floor(y/IMS),a=hepCells.a;let n=0;
  for(let q=-1;q<=1;q++)for(let p=-1;p<=1;p++){
    const k=hepAt(hepCells,i+p,j+q,cellFind);if(!a[k+3]||hyp(x-a[k+5],y-a[k+6])>a[k+4]+1.5+px||imStands(i+p,j+q)<0)continue;
    imK[n]=k;imP[n]=i+p;imQ[n++]=j+q}
  return n?imDraw(x,y,n,px,w):0
}
// The first n cells of the list: their bodies first and then their nuclei, so that no nucleus disappears under the cytoplasm of a neighbor
const imK=new Int32Array(9),imP=new Int32Array(9),imQ=new Int32Array(9);
function imDraw(x,y,n,px,w){
  const a=hepCells.a;let cover=0;
  for(let l=0;l<n;l++){const k=imK[l],dx=x-a[k+5],dy=y-a[k+6];cover=mx(cover,sickCell(dx,dy,hyp(dx,dy),a[k+4],a[k+3],imP[l],imQ[l],px,w))}
  if(cover)for(let l=0;l<n;l++){const k=imK[l];if(a[k+3]!==3)imNucleus(x-a[k+5],y-a[k+6],a[k+3],imP[l],imQ[l],px,w)}
  return cover
}
function imNucleus(dx,dy,kind,i,j,px,w){
  const z=h2(i,j,8551),t=TAU*h2(i,j,8552),f=cos(t),g=sin(t),u=dx*f+dy*g,v=dy*f-dx*g;let n=0,m=0,e=0.42;
  if(kind===1||kind===7){const q=2.40+0.42*z;n=nucl(u,v,q,q*(0.82+0.17*z),1,0,px,2.35,0.13);m=mn(1,nM);if(m>0.4&&kind===1)gLab='Lymphocyte'}
  else if(kind===2){n=nucl(u+1.45,v,2.25,2.15,1,0,px,2.05,0.36);m=mn(1,nM);n+=m*(0.05+0.42*det(px,0.35,1.1)*sstep(0.9,1.9,hyp(u+1.45,v))*cos(6*atan2(v,u+1.45)+5*z))}
  else if(kind===4){n=nucl(abs(u)-1.75,(v-0.6)*0.94,1.7,1.75,1,0,px,2.15,0.2);m=mn(1,nM)}
  else if(kind===5){n=nucl(u-1.4,v+0.10*u*u,2.9,1.9,1,0,px,1.45,0.6)+0.05*mn(1,nM);m=mn(1,nM);e=0.36}
  else{const q=3.2+0.7*z;n=nucl(u,v,q,q*(0.84+0.14*z),1,0,px,1.35,0.72)+0.07*mn(1,nM);m=mn(1,nM);e=0.30;if(m>0.4)gLab='Germinal center cell'}
  if(m>0){m*=w;oH=oH*(1-m)+n*w;oE=mix(oE,e,m);oR*=1-m;oY*=1-m;if(hepStain)oMarker*=1-m}
}
function sickCell(dx,dy,d,r,kind,i,j,px,w){ // all but the nucleus. (A neutrophil is drawn whole.)
  const z=h2(i,j,8551);
  if(kind===1||kind===7){
    if(kind===7){const c=aa(4.5-d,px+0.3)*w;oE=mix(oE,0.12,c);oH=mix(oH,0.02,c);if(c>0.5)gLab='Emperipolesis'}
    const c=aa(2.62+0.42*z-d,px+0.3)*w;
    if(c>0){oE=mix(oE,0.45,c);oH=mix(oH,0.03,c);oR*=1-c;oY*=1-c;if(hepStain)oMarker*=1-c}
    return c}
  if(kind===2){
    const t=TAU*h2(i,j,8552),f=cos(t),g=sin(t),u=dx*f+dy*g,v=dy*f-dx*g,c=aa(4.25-hyp(u*0.86,v*1.04),px+0.2)*w;
    if(c<=0)return 0;
    const hof=0.7*sstep(1.7,0.5,hyp(u-0.35,v))*det(px,0.5,1.8);
    oE=mix(oE,0.60-0.30*hof,c);oH=mix(oH,0.37-0.26*hof,c);oR*=1-c;oY*=1-c;if(hepStain)oMarker*=1-c;
    if(c>0.5)gLab='Plasma cell';return c}
  if(kind===4){
    // Two lobes among bright red granules
    const c=aa(4.3-d+0.3*speck(dx+i,dy),px+0.2)*w;if(c<=0)return 0;
    const k=0.5+0.5*speck(gX*1.6,gY*1.6)*secFibre;
    oE=mix(oE,0.95+0.40*k,c);oR=mix(oR,0.22+0.22*k,c);oH=mix(oH,0.05,c);oY*=1-c;if(hepStain)oMarker*=1-c;
    if(c>0.5)gLab='Eosinophil';return c}
  if(kind===3){
    const h=oH,e=oE,s=1.38,m=leuko(dx*s,dy*s,d*s,px*s,0.59*z),c=m*w;
    if(c<=0)return 0;
    const H=oH-h,E=oE-e;oH=mix(h,H/mx(m,0.05)*1,c);oE=mix(e,E/mx(m,0.05),c);oR*=1-c;oY*=1-c;if(hepStain)oMarker*=1-c;
    if(m>0.5)gLab='Neutrophil';return c}
  if(kind===5){
    const c=aa(5.4+0.7*speck(dx+i,dy+j)-d,px+0.4)*w;if(c<=0)return 0;
    oE=mix(oE,0.36+0.10*speck(gX/1.3,gY/1.3)*secFibre,c);oH=mix(oH,0.05,c);oY=mix(oY,0.10*mx(0,speck(gX*0.9,gY*0.9)),c);oR*=1-c;if(hepStain)oMarker*=1-c;
    if(c>0.5)gLab='Macrophage';return c}
  // Centroblasts and other large lymphoid cells
  const c=aa(4.1-d,px+0.2)*w;
  if(c>0){oE=mix(oE,0.30,c);oH=mix(oH,0.07,c);oR*=1-c;if(hepStain)oMarker*=1-c}
  return c
}
// ----- lesions of the portal tract, one for each tract that has them -----
// um inside a lymphoid aggregate. It leans on the duct.
function triadPlace(t,a,b){ // a place given along and across the axis of the triad, the duct on the positive side
  const s=t.h&256?1:-1;hepX=t.x+t.c*a-t.s*b*s;hepY=t.y+t.s*a+t.c*b*s
}
function aggAt(x,y){
  let g=-99;
  for(const t of tractGroups()){
    if(hyp(x-t.x,y-t.y)>190||h2(t.h,3,8807)>0.70)continue;
    const R=40+15*h2(t.h,4,8807);triadPlace(t,46+0.28*R,24+0.5*R);
    const u=x-hepX,v=y-hepY;
    g=mx(g,R+9*(vnoise(u/21+t.h%53,v/23,8562)-0.5)*2-hyp(u,v*1.06))}
  return g
}
// In primary biliary and sclerosing cholangitis the duct lies farther from the vessels than normal, in the middle of what happens around it. h: the
// number of the tract. DSU, DSV: um along and across the axis of the triad.
const DSU=44,DSV=30;
function ductShift(h){return hepKind==='psc'?1:hepKind==='pbc'?(h2(h,5,8563)<FLFULL?1:0.45):0}
function ductPlace(t){const k=ductShift(t.h);triadPlace(t,24+3*h2(t.h,0,67)+DSU*k,15.5+3*h2(t.h,1,67)+DSV*k)}
// How far the rings of sclerosing cholangitis reach: as far as the arteriole of the same triad allows
function onionSize(h){return mn(48+12*h2(h,7,8565),hyp(DSU,31+6*h2(h,1,67)+DSV)-24)}
// um around the middle of a duct that its lesion takes
function ductReach(h){return hepKind==='psc'?onionSize(h)+5:h2(h,5,8563)<FLFULL?76:24}
// Some tracts hold two triads. Is there room for this duct and its lesion beside the vessels of the others, and beside those of their ducts that come
// first by number? If not, the duct is gone. Decided once for each tract, from all four sides, so that the answer does not depend on who asks.
let ductRooms=null;
function ductRoom(t){
  if(t.room!==undefined&&t.kind===hepKind)return t.room;
  if(!ductRooms||ductRooms.size>5000){ductRooms=new Map();retainGeometry('psc',()=>{ductRooms=null});retainGeometry('pbc',()=>{ductRooms=null})}
  const key=t.h+(hepKind==='psc'?0:4294967296);let ok=ductRooms.get(key);
  if(ok===undefined){
    const i=siteI,j=siteJ,seed=siteSeed,jit=siteJit,near=[],A=ductReach(t.h);regKeep();
    for(const a of [-170,170])for(const b of [-170,170]){voro3(t.x+a,t.y+b,1150,0.55,63);for(const n of tractGroups())if(n.h!==t.h&&hyp(n.x-t.x,n.y-t.y)<330&&!near.some(m=>m.h===n.h))near.push(n)}
    ductPlace(t);const X=hepX,Y=hepY;ok=true;
    for(const n of near){
      triadPlace(n,-16,0);if(hyp(hepX-X,hepY-Y)<A+34)ok=false;
      triadPlace(n,24+3*h2(n.h,0,67),-15.5-3*h2(n.h,1,67));if(hyp(hepX-X,hepY-Y)<A+18)ok=false;
      if(ok&&n.h<t.h&&ductRoom(n)){ductPlace(n);if(hyp(hepX-X,hepY-Y)<A+ductReach(n.h)+3)ok=false}}
    // (the sites of the lobules around the point that asked come back)
    voro3(i+0.5,j+0.5,1,jit,seed);regBack();ductRooms.set(key,ok)}
  t.kind=hepKind;return t.room=ok
}
// ----- the florid duct lesion of primary biliary cholangitis -----
// Some of the tracts show it in full: a swollen duct whose lining is layered, crooked and breached on one side, epithelioid cells against the breach and
// lymphocytes that circle the whole. In others lymphocytes surround a duct without a granuloma. The rest have lost their duct (ductLost).
//   lvdC, lvdT: the distance from the middle of the duct and the direction     lvdO, lvdI: the outer and inner edge of its lining in that direction
//   lvdG: um inside the granuloma     lvdL: um inside the cuff of lymphocytes     lvdH: the number of the tract     lvdA: the direction of the breach
const FLFULL=0.36;
let lvdC=0,lvdT=0,lvdO=0,lvdI=0,lvdG=0,lvdL=0,lvdH=0,lvdA=0,lvdX=NaN,lvdY=NaN;   // (lvdX, lvdY: the last place asked)
function floridSize(h){return h2(h,5,8563)<FLFULL?24+5*h2(h,6,8563):17+3*h2(h,6,8563)}
function floridEdge(t,h){ // the lining in a direction: thick where it is layered, low where it is worn
  const c=cos(t),s=sin(t),R=floridSize(h),e=0.5*PI*h2(h,7,8563),l=1+0.10*cos(2*(t-e));lvdX=NaN;
  lvdO=R*l*(0.90+0.20*vnoise(1.5*c+h%31,1.5*s+4,8591));
  lvdI=mx(3.5,lvdO-(0.27+0.38*vnoise(1.9*c+h%23,1.9*s+9,8592))*R-3.5)
}
function floridAt(x,y){
  if(x===lvdX&&y===lvdY)return lvdL;
  lvdG=lvdL=-99;lvdC=1e3;
  for(const t of tractGroups()){
    if(h2(t.h,5,8563)>0.58||hyp(x-t.x,y-t.y)>290||!ductRoom(t))continue;
    ductPlace(t);const u=x-hepX,v=y-hepY,r=hyp(u,v);if(r>=lvdC)continue;
    const full=h2(t.h,5,8563)<FLFULL;lvdC=r;lvdT=atan2(v,u);lvdH=t.h;
    // The breach and the granuloma lie on the side away from the vessels.
    triadPlace(t,24+3*h2(t.h,0,67)+DSU*ductShift(t.h)+16,15.5+3*h2(t.h,1,67)+DSV*ductShift(t.h)+9);
    lvdA=atan2(hepY-(y-v),hepX-(x-u))+1.1*(h2(t.h,8,8563)-0.5);
    floridEdge(lvdT,t.h);
    const n=vnoise(u/17+t.h%47,v/19,8564)-0.5,T=full?mx(0,56*cos(0.62*wrapA(lvdT-lvdA))-15+13*n):0;
    lvdG=T>2?lvdO+T-r:-99;
    lvdL=lvdO+T+(full?37:22)+10*(vnoise(u/26+t.h%41,v/24,8565)-0.5)*2-r}
  lvdX=x;lvdY=y;return lvdL
}
// um inside an epithelioid granuloma beside the injured duct
function granAt(x,y){floridAt(x,y);return lvdC<lvdO?-99:lvdG}
// A lymphocyte in some of the nine sectors of the lining. Leaves its middle in hepX, hepY, measured from that of the duct.
function floridGuest(k,h){
  if(h2(k,h,8593)>0.56)return false;
  const t=((k+0.5+0.5*(h2(k,h,8594)-0.5))/9-0.5)*TAU;floridEdge(t,h);
  const r=mix(lvdI+3.4,lvdO-2.4,h2(h,k,8594));hepX=r*cos(t);hepY=r*sin(t);return lvdO-lvdI>7
}
let flNuclei=null;
function floridDuct(x,y,px){
  const w=det(px,1.4,5),r=lvdC,O=lvdO,t=lvdT,h=lvdH,X0=x-r*cos(t),Y0=y-r*sin(t),lum=aa(lvdI-r,px),torn=h2(h,5,8563)<FLFULL?sstep(0.75,0.25,abs(wrapA(t-lvdA))+0.5*(vnoise(x/6,y/6.4,8590)-0.5)):0;
  gLab='Damaged bile duct';
  let E=0.68+0.13*speck(x/2.2,y/2.4)*secFibre-0.14*torn+0.12*line(O-r,0.45,px)*w*(1-torn),H=0.13;
  if(w){
    if(!flNuclei){flNuclei=hepTable(64,11);retainGeometry('pbc',()=>{flNuclei=null})}
    const n=epiNuclei(x,y,px,flNuclei,6.5,(i,j,A,p)=>{
      hepSeed(i,j,6.5,0.66,8586);const X=hepX,Y=hepY,q=atan2(Y-Y0,X-X0),d=hyp(X-X0,Y-Y0);floridEdge(q,h);
      if(d>lvdO-2.2||d<lvdI+2.4||h2(i,j,8587)>0.93)return;
      for(let k=0;k<9;k++)if(floridGuest(k,h)&&hyp(X-X0-hepX,Y-Y0-hepY)<5.4)return;
      const a=q+1.5*(h2(i,j,8588)-0.5),g=2.9+0.8*h2(j,i,8588),l=0.70+0.26*h2(i,j,8589);
      fitInside(X,Y,g,l,cos(a),sin(a),(P,Q)=>{const f=atan2(Q-Y0,P-X0),e=hyp(P-X0,Q-Y0);floridEdge(f,h);return e<lvdO-0.7&&e>lvdI+0.9},3,2.1);if(!fitR)return;
      A[p+3]=fitR;A[p+4]=X+fitX;A[p+5]=Y+fitY;A[p+6]=cos(a);A[p+7]=sin(a);A[p+8]=l;A[p+9]=h2(j,i,8589)},1.6,0.55,0.35);
    H+=mix(0.27,n*(1-0.35*torn),w);
    for(let k=0;k<9;k++)if(floridGuest(k,h)){
      const d=hyp(x-X0-hepX,y-Y0-hepY);if(d>4.5)continue;
      const e=aa(3.2-d,px+0.2)*w;E=mix(E,0.13,e);H=mix(H,0.03,e);H+=w*nucl(x-X0-hepX,y-Y0-hepY,2.15,2.05,1,0,px,2.35,0.12);if(d<2)gLab='Lymphocyte in the bile duct'}
  }else H+=0.27;
  oE+=mix(E,0.045+0.05*sstep(0.55,0.8,vnoise(x/7,y/8,8590)),lum);oH+=mix(H,0.01,lum);
  if(hepStain)hepBiliary((1-lum)*(0.94-0.45*torn))
}
// um inside the onion-skin scar around a duct. onC: the distance from the middle of the duct.
let onC=0;
function onionAt(x,y){
  let g=-99;onC=1e3;
  for(const t of tractGroups()){
    if(hyp(x-t.x,y-t.y)>260||!ductRoom(t))continue;
    ductPlace(t);
    const R=onionSize(t.h),u=x-hepX,v=y-hepY,d=hyp(u,v),e=R+5*(vnoise(u/26+t.h%43,v/28,8566)-0.5)*2-d;
    if(e>g){g=e;onC=d}}
  return g
}
// ----- ductular reaction -----
// Winding cords of small ductules along the edge of the tract. The middle of a cord is the line where the distance from the edge equals a wandering
// depth. A second field breaks it into pieces with rounded ends. gap: um outside the tract, near: um outside the nearest vessel or duct. The result is
// about the distance from the outline of the cord, also beside it and beyond its ends.
function cordShape(m,half,cut,room){return sMin(mn(half,3*room-6.8)-m,52*cut,5)}
function ductuleShare(){return hepKind==='pbc'?0.46:hepKind==='psc'?0.52:hepKind==='ecca'?0.58:0}
let drG=0,drM=0,drL=0;   // (drL: half the width of its lumen here)
function ductCord(x,y,gap,near){
  const p=ductuleShare();drG=-99;
  if(!p||gap>-1.5||gap<-48)return drG;
  bnX=bnY=0;
  const deep=30*bsN(x/20,y/19,8571,1)-3,sx=bnX*30/20,sy=bnY*30/19,cut=vnoise(x/27,y/25,8572)-1+p;
  if(cut<-0.25)return drG;
  drM=abs(-gap-deep)/sqrt(1+sx*sx+sy*sy);
  // Room beside the vessels and the lesions of the tract
  const c=mn(near-5,-gap-1);
  if(c<-3)return drG;
  drL=mn(1.7,11*(vnoise(x/14,y/13,8575)-0.60));
  drG=mn(cordShape(drM,4.3+1.2*vnoise(x/23,y/22,8574)+mx(0,drL),cut,c),c);return drG
}
function ductCordAt(x,y){
  const g=tractGap(x,y);if(sgV||g>-1.5||g<-48)return -99;
  let c=99;if(hepKind==='pbc')c=-floridAt(x,y);else if(hepKind==='psc')c=-onionAt(x,y);
  if(c<7)return -99;
  triadAt(x,y,1e3,1e3,hepO);
  return ductCord(x,y,g,tpG)
}
// Draws such a cord. at(X,Y): um inside one at another place, with drM and drL.
let hepDucts=null;
function cordDraw(x,y,px,g,at,seed){
  const w=det(px,1.4,3.9),lumen=aa(mn(drL-drM,g-2.9),px+0.2);gLab='Bile ductule';let h=0;
  if(w){
    if(!hepDucts)hepDucts=hepTable(256,11);
    h=epiNuclei(x,y,px,hepDucts,5.4,(i,j,A,p)=>{
      hepSeed(i,j,5.4,0.62,seed);const X=hepX,Y=hepY,q=at(X,Y);if(q<0.3)return;
      const r=2.15+0.5*h2(i,j,seed+1),k=0.78+0.18*h2(j,i,seed+1),t=PI*h2(i,j,seed+2);
      fitInside(X,Y,r,k,cos(t),sin(t),(P,Q)=>{const f=at(P,Q);return f>0.45&&(drM>drL+0.35||f<2.6)},3,1.7);if(!fitR)return;
      A[p+3]=fitR;A[p+4]=X+fitX;A[p+5]=Y+fitY;A[p+6]=cos(t);A[p+7]=sin(t);A[p+8]=k;A[p+9]=h2(j,i,seed+2)},1.7,0.45,0)}
  oE+=mix(0.50,0.05,lumen)+0.18*line(g,0.4,px)*w;oH+=mix(0.15,0.01,lumen)+mix(0.42*stipple(x,y,px),h,w)
}
// ----- a portal tract in disease -----
function sickPortal(x,y,px,dep,sh,o,gap,raw){ // raw: the gap before the hepatocytes along the edge have scalloped it
  const kind=hepKind;
  gLab=sgV?'Perivenular fibrosis':'Portal tract';
  if(px<CELL_PX)cellEdge=true;
  if(sgV){
    fibroF(x,y,px,0.70,1.4*vF+9*vnoise(x/33,y/31,8581),(X,Y)=>{voro3(X,Y,1150,0.55,63);return 1.4*vF+9*vnoise(X/33,Y/31,8581)},0.6);
    hepCollagen(0.92);if(hepRule)sickCells(x,y,px);return}
  triadAt(x,y,dep,sh,o);
  const lost=tpK===2&&(ductLost(tpH)||kind==='pbc'),K=tpK,G=tpG,D=tpH,R=tpR,U=tpU,V=tpV;
  if(G<0&&!lost){
    if(K===1){portalVenule(U,V,px,G+R,R,D);if(hepStain)hepVenous(G);return}
    if(K===2)return sickDuct(x,y,px,U,V,G+R,R,D);
    hepaticArteriole(x,y,px,D);if(hepStain)hepMuscle(G+R);return
  }
  let les=99;
  if(kind==='psc'||kind==='pbc'||kind==='hepatitis-c'){voro3(x,y,1150,0.55,63);les=kind==='psc'?-onionAt(x,y):kind==='pbc'?-floridAt(x,y):-aggAt(x,y)}
  if(kind==='pbc'&&lvdC<lvdO){floridDuct(x,y,px);return}
  const dr=les<7?-99:ductCord(x,y,raw,G);
  if(dr>0){cordDraw(x,y,px,dr,ductCordAt,8576);if(hepStain)hepBiliary(0.94);return}
  let amt=0.74;
  if(kind==='psc'&&les<0){
    // Rings of collagen around the duct, with pale gaps between them and thin nuclei along them
    const at=(X,Y)=>{voro3(X,Y,1150,0.55,63);onionAt(X,Y);return onC+7*vnoise(X/21,Y/22,8583)+2*vnoise(X/8,Y/9,8584)},c=at(x,y),
      ring=sin(c*TAU/(5.7+0.05*onC)),t=det(px,1.4,5)*(0.35+0.85*vnoise(x/19,y/18,8582));
    gLab='Periductal fibrosis';
    // (thin clefts part some of the layers)
    fibroF(x,y,px,(0.80+0.19*ring*t)*(1-0.62*t*sstep(-0.72,-0.98,ring)*sstep(0.36,0.62,vnoise(x/27,y/25,8587))),1.7*c,at,1);
    if(px<5){
      voro(x,y,14,0.85,8585);let h=0;
      if(h2(vI,vJ,8586)<0.85&&vF<7.5){const dx=vDx,dy=vDy,i=vI,j=vJ,X=x-dx,Y=y-dy,u=at(X+2,Y)-at(X-2,Y),v=at(X,Y+2)-at(X,Y-2),l=hyp(u,v)||1;
        h=nucl(dx,dy,5.8,1.05,-v/l,u/l,px,1.95,0.15);if(px<CELL_PX&&(h>0||cellTry)&&!cellAsk(i,j,8585,dx,dy,5.8,1.05,-v/l,u/l))h=0}
      oH+=h*det(px,1.6,5)}
    hepCollagen(0.97+0.12*ring*t);sickCells(x,y,px);return
  }
  if(kind==='pbc'&&les<4){
    if(lvdG>0){granuloma(x,y,px,lvdG);sickCells(x,y,px);return}
    // The collagen of the cuff runs around the duct, and so do the cells in it.
    const at=(X,Y)=>{voro3(X,Y,1150,0.55,63);floridAt(X,Y);return 1.5*lvdC+9*vnoise(X/25,Y/27,8583)};
    fibroF(x,y,px,0.58,at(x,y),at,1.1,1);hepCollagen(0.9);tractCells(x,y,px);return}
  if(kind==='aih'||kind==='hepatitis-c'||kind==='pbc')amt=0.62;
  if(kind==='ecca')amt=0.50;
  voro3(x,y,1150,0.55,63);
  fibroF(x,y,px,amt,tractStrand(x,y,gap,G),strandAt,kind?0.8:1);
  hepCollagen(1);
  if(kind)tractCells(x,y,px);
  else if(px<5&&voro(x,y,11,0.75,70)<3&&h2(vI,vJ,71)<0.12){
    const m=nucl(vDx,vDy,2.3,2.15,1,0,px,2.1,0.05);if((m>0||cellTry)&&(px>=CELL_PX||cellAsk(vI,vJ,70,vDx,vDy,2.3,2.15,1,0)))oH+=det(px,1.4,5)*m}
}
// The cells of a tract. From far off they are a tint.
function tractCells(x,y,px){
  sickCells(x,y,px);const w=det(px,1.4,3.9);
  if(w<1){voro3(x,y,1150,0.55,63);const p=mn(1,hepLoad(x,y,floor(x/IMS),floor(y/IMS)));oH+=(1-w)*(hepRule.tint||0.50)*p*stipple(x,y,px);oE-=(1-w)*0.10*p}
}
// Which tracts have lost their duct
function ductLost(h){return hepKind==='pbc'?h2(h,5,8563)>0.58:hepKind==='psc'?h2(h,8,8567)<0.30:false}
function sickDuct(x,y,px,a,b,s,R,h){
  const kind=hepKind,w=det(px,1.4,5);
  if(kind==='psc'){
    // A shrunken duct with a low lining in the middle of the scar
    const q=s*1.32;
    if(q>R){fibroF(x,y,px,0.92,2.1*s,(X,Y)=>{voro3(X,Y,1150,0.55,63);onionAt(X,Y);return 2.1*onC},1);hepCollagen(1);gLab='Periductal fibrosis';return}
    const t=atan2(b,a),c=aa(q-7.2,px);gLab='Atrophic bile duct';
    oE+=0.035+c*0.52;oH+=c*(0.10+mix(0.24,ringN(t,q,q,10,8,1.75,2.7,px,1.8,0.35,h+3),w));
    if(hepStain)hepBiliary(0.94*c);return
  }
  ductRing(a,b,s,R,px,h);
  if(kind==='hemochromatosis')hepIron(x,y,px,0.42*aa(s-5.5,px),0);
  if(hepStain)hepBiliary(0.94*aa(s-5,px))
}
// Epithelioid cells in loose whorls, with a rim of lymphocytes from sickCells. One or two large cells hold several nuclei.
function granuloma(x,y,px,g){
  const w=det(px,1.4,5.6),n=vnoise(x/9,y/8,8595);
  gLab='Epithelioid granuloma';
  let E=0.56+0.12*(n-0.5)+0.05*speck(x/1.9,y/1.9)*secFibre,H=0.075;
  if(w){
    voro2(x,y,10.2,0.8,8596);let h=0;
    for(let k=0;k<2;k++){
      const i=k?wI:vI,j=k?wJ:vJ,dx=k?wDx:vDx,dy=k?wDy:vDy,X=x-dx,Y=y-dy;
      if(dx*dx+dy*dy>40||h2(i,j,8597)>0.9)continue;
      const t=5*vnoise(X/38,Y/36,8598)+1.4*(h2(i,j,8599)-0.5),c=cos(t),s=sin(t),u=dx*c+dy*s,v=dy*c-dx*s+0.05*(dx*dx-9)*(h2(j,i,8599)-0.5);
      if(px<CELL_PX&&!cellAsk(i,j,8596,dx,dy,5.2,2.2,c,s))continue;
      h=mx(h,nucl(u,v,4.9,2.05,1,0,px,1.25,0.78))}
    H+=mix(0.17,h,w)}else H+=0.17;
  oE+=E;oH+=H;hepCollagen(0.12)
}
// ----- the parenchyma -----
function sickLiver(x,y,px,dep,sh,o){
  const R=hepRule,kind=hepKind;
  hepMesh=0;
  if(!hepBodies)hepTables();
  if(dep<40&&(dep<30||px>=3||dep-40+plateScallop(x,y,px)<0)){gLab="Glisson's capsule";upperCapsule(x,y,px,0.75,o,dep);hepCollagen(1);return}
  gLab='Hepatic parenchyma';
  let E=0.8,H=0.18;
  if(px>=500){
    if(sh<0){portalSheath(x,y,px);hepCollagen(0.9);return}
    oE+=E*(0.96+0.08*vnoise(x/9000,y/9000,61));oH+=H;sickFar(x,y,px,0.5,1);return
  }
  voro3(x,y,1150,0.55,63);
  const r=vF||1e-3,lx=vDx,ly=vDy,cv=34+26*h2(vI,vJ,64),sd=hi(vI,vJ,65),z=2*r/(r+vF2),sep=vF2-r,wx=wDx,wy=wDy;
  const raw=sickGap(x,y),T=sgT,zone=sickZone(),scar=sgV,v=r-cv-2.2;let gap=raw;
  if(sh<90){const g=sMin(gap,sh,30);if(sh<gap&&(g<0&&(g< -9||px>=3||g+plateScallop(x,y,px)<0))){portalSheath(x,y,px);hepCollagen(0.95);return}gap=g}
  if(px<3&&gap<9&&gap> -9)gap+=plateScallop(x,y,px)*mix(1,0.35,sstep(8,45,T));   // (less along a septum)
  if(px<60){
    if(r<cv+2.2){
      if(sh<170&&o.sheath(x-lx,y-ly)<cv+5){portalSheath(x,y,px);hepCollagen(0.95);return}
      if(dep>=190||sdf(o.sh,(x-lx)/1000,(y-ly)/1000)< -(cv+44)/1000){
        const mouth=centralVein(x,y,px,lx,ly,r,cv,sd);
        if(hepStain){hepCollagen(r>cv-1.3?0.8*(1-mouth):0);if(hepStain===9)oMarker=0.95*bandC(r-cv,-1.6,1.1,px+0.3)*(1-mouth)}return}
    }
    if(gap<0){voro3(x,y,1150,0.55,63);sgT=T;sgV=scar;sickPortal(x,y,px,dep,sh,o,gap,raw);return}
  }else{
    const f=det(px,60,500),b=1+px-60,cm=aa(cv+2.2-r,b)*f,pm=aa(-gap,b)*f;
    const far=R&&R.far||HEPTR;
    E=mix(mix(E,0.119,cm),far[0],pm);H=mix(mix(H,0.03,cm),far[1],pm);
    oY+=0.028*cm+0.011*pm
  }
  E*=(0.95+0.09*z)*(1-0.06*det(px,32,160));
  if(px>4&&px<230){
    const width=px>=24&&px<32?0.43*(sinusWide(x,y)-2.25)*det(px,14,32):0;
    E+=(0.14*lowGrain(x,y)-0.09*width)*sstep(4,14,px)*det(px,60,230)+0.7*farGrain(x,y,px)}
  const w=px<12?det(px,3,12):0;
  if(!w){
    let open=0;
    if(px<24){
      const c=sinusDepth(x,y,lx,ly,r,sep,wx,wy);let d=hepMass?massJoin(c,mn(gap,dep-40),x,y):livClose(c,mn(gap,dep-40),x,y);if(R)d=sickDepth(d,x,y);
      open=sinusFar(x,y,px,c,d,E,H);E=hepE;H=hepH}
    oE+=E;oH+=H;const fat=px<24&&kind==='mash';
    if(fat){const c=sickFatFar(x,y,px,zone);lightMix(oE,oH,0.012,0.004,c);oE=hepE;oH=hepH;open=1-(1-open)*(1-c)}else sickFar(x,y,px,zone,1,T,v);
    if(hepStain&&hepStain!==3)oMarker=px<60&&gap<0?oMarker:hepMean(hepStain,zone,v,gap)*stainGrain(x,y,px);
    if(px<24&&hepStain!==3&&!(px<60&&gap<0)&&hepLumen(hepStain))oMarker=stainOpen(1.36*oMarker,open);return}
  const course=sinusDepth(x,y,lx,ly,r,sep,wx,wy);let depth=hepMass?massJoin(course,mn(gap,dep-40),x,y):livClose(course,mn(gap,dep-40),x,y);
  if(R)depth=sickDepth(depth,x,y);
  const nec=kind==='acetaminophen'?necAt(x,y,T,v):-99,
    body=boK,bg=R?boG:-99,bu=boU,bv=boV,br=boR,bz=boZ,bi=boN,bj=boM,fg=R?fdG:99,fr=fdR,fu=fdU,fv=fdV,fi=fdI,fj=fdJ,
    wide=nec>0?2.4*sstep(0,40,nec):0;   // dead plates have shrunk
  depth=livSharp(x,y,px,depth,course,lx,ly,wx,wy,wide);
  // (from farther off sinusFar gives a sinusoid its share, with the light)
  const open=px>2.9?line(course+sinusWide(x,y),mx(0,course+sinusWide(x,y)-depth+wide),px):aa(-(depth-wide)*(1+1.3*det(px,1,3)),px+1.32),lining=line(abs(depth-0.59),0.44,px+0.84),cells=det(px,1.8,3.6);
  let hn=0,clear=10,tone=1,edge=0,duct=0,cell=-1,hb=99,hm=99,hd=99,dead=nec>0?1:0;
  if((cells||hepStain>5&&px<9)&&depth>-2){
    const C=livPlates,k=plateAt(floor((0.8*x+0.6*y)/20),floor((0.8*y-0.6*x)/20)),rr=C[k+2],fine=det(px,0.6,1);
    if(rr&&cells){
      const i=C[k],j=C[k+1],hx=x-C[k+3],hy=y-C[k+4],ox=C[k+5],oy=C[k+6];
      clear=(ox?mn(hyp(hx-ox,hy-oy),hyp(hx+ox,hy+oy)):hyp(hx,hy))-rr;
      if(clear<px+1){
        const c=nec>-60?hepOnce(i,j,8601,C[k+3],C[k+4],sickNecrosis):0,ask=cellEdge&&x===gX;
        if(!c){
          if(!ask||cellAsk(i,j,71,hx-ox,hy-oy,rr,rr,1,0))hn=sickNucleus(i,j,hx-ox,hy-oy,rr,px);
          if(ox&&(!ask||cellAsk(i,j,72,hx+ox,hy+oy,rr,rr,1,0)))hn=mx(hn,sickNucleus(i,j,hx+ox,hy+oy,rr,px))
        }else{ // shrunken, faded or gone
          const q=h2(i,j,8602);if(q<0.24)hn=nucl(hx,hy,1.9,1.7,1,0,px,2.6,0.02);else if(q<0.5)hn=0.30*nucl(hx,hy,rr*0.92,rr*0.86,1,0,px,1.5,0.6);clear=6}
      }}
    if((hepByCell||fine||hepStain)&&open<1){   // (there is no cell in an open sinusoid)
      if(px<1.4){
        // The last answer holds around the point where it was given, as in liver(). An inclusion follows the whole outline of its cell.
        const u=x-sameX,v=y-sameY;
        if(sameAge===cellAge&&u*u+v*v<sameR){hepK=sameT;hepB=hepM=99;hepPlain=samePlain?hepK:plainCell(x,y)}
        else{
          const last=sameAge===cellAge?sameT:-1,glass=px<0.7?9:6,far=kind==='hepatitis-b'&&last>=0&&hepGlass(last)?glass:kind==='hemochromatosis'||kind==='ecca'?4.5:1.65;   // (no border is drawn wider)
          hepOwn(x,y,far,mn(depth,course));sameX=x;sameY=y;sameR=hepQ*hepQ;sameAge=cellAge;sameT=hepK;samePlain=hepPlain===hepK;
          if(kind==='hepatitis-b'&&hepK>=0&&hepGlass(hepK)){sameR=0;if(far<glass)hepOwn(x,y,glass)}
          if(hepB<0.5+px/2&&depth<2.2*hepB+2&&hepAcross(x,y,lx,ly,wx,wy,course>0?mx(1,depth/course):1))hepB=hepM=99}   // (the cells do not touch)
      }else hepCell(x,y);
      cell=hepK;
      if(cell>=0){
        hb=hepB;hm=hepM;hd=hepD;
        tone=1+0.10*fine*(h2(C[cell],C[cell+1],77)-0.5);
        if(nec>-60&&cell!==hepNone)dead=hepOnce(C[cell],C[cell+1],8601,C[cell+3],C[cell+4],sickNecrosis);
        edge=fine*mx(line(hb,0.40,px+0.3)*sstep(0.4,2.2,depth),line(mn(gap,dep-40)-0.3,0.38,px+0.3));
        if(px<0.9&&hm<2.2&&depth>3.4)duct=det(px,0.35,0.9)*aa(0.62-hyp(hm*0.8,hb*0.7),px+0.12)}}
  }
  let ec=((1.032-0.042*sstep(0.8,2.9,px)+0.093*speck(x/20,y/20))*(0.95+0.09*z)-0.135*sstep(1.8,-1.6,clear)*cells)*tone+0.27*edge,
    hc=0.112+mix(0.11,hn,cells)+0.1*lining+0.09*edge,yc=0;
  if(dead){ // coagulated cytoplasm, smudged borders, red cells between
    ec=mix(ec,0.74+0.22*vnoise(x/7,y/8,8603)+0.10*speck(x/1.7,y/1.7)*secFibre,0.9)-0.17*edge;hc=mix(hc,0.045+0.75*hn,0.85)}
  if(duct){ec=mix(ec,0.30,duct);hc=mix(hc,0.05,duct);if(duct>0.5)gLab='Bile canaliculus'}
  if(open>0.5)gLab='Hepatic sinusoid';else if(dead)gLab='Necrotic hepatocytes';
  hepE=ec;hepH=hc;hepP=yc;
  if(kind==='hemochromatosis'&&cell<0)hepIron(x,y,px,ironLoad(zone,0.5,x,y),0.16);
  if(R&&!dead&&body!==1&&body!==4)sickCytoplasm(x,y,px,cell,hb,hm,hd,depth,zone,clear,hn,cells);
  ec=hepE;hc=hepH;yc=hepP;
  if(px<=2.9){ec=mix(ec,0.135,open);hc=mix(hc,0.024,open)}yc*=1-open;
  const m0=oMarker;oMarker=m0*(1-open);
  if(px<4&&depth<7){
    if(nec>0&&open>0.02&&px<3.6){ // packed red cells where the sinusoids have lost their lining
      const q=rbcM(x,y,px,8604,0.62);oR+=1.1*q*open;hc+=0.25*sinusCells(x,y,px,open,null)}
    else hc+=sinusCells(x,y,px,open,null)}
  // Collagen between the plates and the lining
  if(kind==='mash'){
    const c=sickMesh(x,y,px,depth,v);
    if(c>0.02){ec=mix(ec,0.66,c);hc=mix(hc,mx(0.06,hc*0.5),c);oMarker=mix(oMarker,0,c);hepMesh=c;if(c>0.55)gLab='Perisinusoidal fibrosis'}}
  if(px>2.9){sinusFar(x,y,px,course,depth-wide,E,H,ec,hc,w,nec>0);oE+=hepE;oH+=hepH;if(nec>0)oR+=(px<6?1.1*rbcM(x,y,px,8604,0.62):0.5)*open*w}else{oE+=mix(E,ec,w);oH+=mix(H,hc,w)}oY+=yc*w;
  if(hepStain)sickStain(x,y,px,depth,open,z,zone,v,T,gap,w,cell,hb,px>2.9?hepNuc:hn,cells,dead);
  if(R){
    if(bg>-2)sickBody(x,y,px,body,bg,bu,bv,br,bz,bi,bj,w);
    if(fg<px+0.6||fr>6.2&&fg<4.5)sickFat(x,y,px,fg,fr,fu,fv,fi,fj,w);
    if(px<3.9)sickCells(x,y,px);
    const k=kind==='mash'&&px>2.9?0:1-w*(kind==='hepatitis-b'?cells:1);if(k)sickFar(x,y,px,zone,k,T,v)
  }
}
let hepE=0,hepH=0,hepP=0,hepMesh=0;
function hepLumen(s){return s!==1&&s!==2&&s!==9}   // does the stain spare the sinusoids?
function sickNecrosis(x,y){voro3(x,y,1150,0.55,63);const v=vF-36.2-26*h2(vI,vJ,64);sickGap(x,y);return necAt(x,y,sgT,v)>0?1:0}
// Some nuclei of zone 1 are swollen with glycogen: a clear middle and a thin rim.
function sickNucleus(i,j,dx,dy,r,px){
  if(hepKind==='mash'&&h2(i,j,8605)<0.09){const n=nucl(dx,dy,r*1.16,r*1.1,1,0,px,1.35,0.5);return n*mix(0.5,sstep(0.72,0.95,hyp(dx,dy)/(r*1.13)),det(px,0.6,2))+0.05}
  return nucl(dx,dy,r,r*0.94,1,0,px,1.55,0.85)
}
// Share of a pixel taken by collagen in the space of Disse around the central vein
function sickMesh(x,y,px,depth,v){
  const load=sstep(215,25,v)*sstep(0.22,0.60,0.6*vnoise(x/88,y/81,8611)+0.4*vnoise(x/31,y/29,8612));
  if(load<0.02)return 0;
  const th=load*(0.5+2.1*vnoise(x/17,y/15,8613));
  return mix(0.26*load,bandC(depth,-0.1,th,px+0.25),det(px,1.5,7))
}
// ----- what the disease does inside a hepatocyte -----
function sickCytoplasm(x,y,px,k,hb,hm,hd,depth,zone,clear,hn,cells){
  if(k<0)return;
  const C=livPlates,i=C[k],j=C[k+1],X=C[k+3],Y=C[k+4],z=h2(i,j,8621),kind=hepKind,nuc=mn(1,hn);
  if(kind==='mash'){
    // Small droplets in some of the cells. They belong to the nearest nucleus, whatever lies between, and cover the borders that they touch.
    const n=px<1.4?hepPlain:k;
    if(px<4&&h2(C[n],C[n+1],8622)<0.34){
      voro(x,y,6.4,0.7,8623);const r=mn(0.7+1.7*h2(vI,vJ,8624),cellInr(vI,vJ,6.4,0.7,8623)-0.2),c=aa(r-vF,px)*det(px,1.2,4);
      if(c>0&&hepOnce(vI,vJ,8623,x-vDx,y-vDy,(a,b)=>smallFat(a,b,r))){hepE=mix(hepE,0.03,c);hepH=mix(hepH,0.01,c)}}
    hepE*=1-0.10*sstep(0.6,0.2,zone)}
  else if(kind==='hepatitis-b'){
    const g=hepGlass(k);
    if(g){
      // An even, pale gray-pink inclusion fills the cell and leaves a clear rim. The nucleus is pushed aside.
      const m=glassBody(x,y,px,hb,depth)*(1-nuc)*cells*g,rim=(1-m)*sstep(0.35,1.1,mn(hb,depth-0.3))*cells*(1-nuc)*g;
      hepE=mix(hepE,0.63+0.015*speck(x,y)*secFibre,m);hepH=mix(hepH,0.135,m);hepE-=0.46*rim;
      if(m>0.5)gLab='Ground-glass hepatocyte'}}
  else if(kind==='hemochromatosis')hepIron(x,y,px,ironLoad(zone,z,X,Y)*(1-nuc)*sstep(0.2,1.6,depth),sstep(4.4,0.5,hb)*sstep(13,3,hm),true);
  else if(kind==='a1at'){
    const n=px<1.4?hepPlain:k,p=globuleShare(zone,h2(C[n],C[n+1],8621),C[n+3],C[n+4]);   // (as the droplets)
    if(p>0&&px<5){
      const c=globule(x,y,px,p,depth,hb,clear);
      if(c>0){
        const q=sstep(0.25,0.75,c);hepE=mix(hepE,mix(0.52,1.62,q),mn(1,c*1.3));hepH=mix(hepH,0.0,c);hepP+=0.10*q;
        if(hepStain===4)oMarker=mx(oMarker,q);if(c>0.5)gLab='Alpha-1 antitrypsin globule'}}}
  else if(kind==='ecca'||kind==='pbc'||kind==='psc'){
    // Bile: plugs in widened canaliculi and fine pigment in the cytoplasm
    const q=kind==='ecca'?sstep(0.75,0.15,zone):0;
    if(q>0){
      const u=h2(i+j,j-i,8625)<0.62*q;
      if(px<3&&hm<7&&u&&depth>2.2){
        const r=mn(depth-0.6,1.5+2.5*h2(i+j,i*j,8626)),c=aa(r-hyp(hm*0.70,hb*1.1),px+0.2);
        if(c>0){hepE=mix(hepE,0.30,c);hepH=mix(hepH,0.10,c);hepP=mix(hepP,1.55+0.25*speck(x,y),c);if(c>0.5)gLab='Bile plug'}}
      hepP+=0.16*q*(0.4+0.9*z)*(1-nuc)*(0.6+0.8*mx(0,speck(x*0.9,y*0.9)))}
    // Pale, feathery cells beside the tract
    if(kind==='ecca'&&zone>0.7&&z<0.4){const f=0.45*cells*(1-nuc);hepE*=1-f*(0.6+0.5*speck(x/2.2,y/2.6))}}
}
let samePlain=false;   // whether the cell of the last answer (sameT) also has the nearest nucleus
function plainCell(x,y){const k=hepK;hepCell(x,y);const n=hepK;hepK=k;hepB=hepM=99;return n}
// A small droplet has to lie in one such cell, clear of its nucleus and of the large ones.
function smallFat(a,b,r){
  if(livDepth(a,b)<r+0.6)return 0;
  hepCell(a,b);if(hepK<0||hepB<r+0.3)return 0;
  const C=livPlates,q=hepK,u=C[q+5],v=C[q+6],e=a-C[q+3],f=b-C[q+4];if(h2(C[q],C[q+1],8622)>=0.34||mn(hyp(e-u,f-v),hyp(e+u,f+v))<C[q+2]+r+0.3)return 0;
  fatAt(a,b);if(fdG<r+0.8)return 0;bodyAt(a,b);return boK&&boG>-r-0.6?0:1
}
// The inclusion follows the outline of its cell, with rounded corners.
function glassBody(x,y,px,hb,depth){return aa(sMin(hb,depth-0.3,7)-2.3+0.7*wave(x*0.21,y*0.21),px+0.9)}
function glassShare(x,y){return 0.05+0.62*cloud(x,y,205,0.02)}
// Is the cell in slot k full of surface antigen? Kept with the cell.
function hepGlass(k){const C=livPlates;if(!C[k+9])C[k+9]=h2(C[k],C[k+1],8631)<glassShare(C[k+3],C[k+4])?1:2;return C[k+9]===1?1:0}
function ironLoad(zone,z,X,Y){return c01((0.06+1.05*sstep(0.10,1.0,zone)**1.5)*(0.50+0.8*z)*(0.7+0.6*vnoise(X/140,Y/130,8633)))}
// Coarse brown granules, most of them along the canaliculi. near: 1 there, 0 far away.
// Close up a granule is there or not as a whole (whole): its middle decides.
// The share of the cytoplasm that they cover
function ironMean(load,near){return (1-exp(-2.8*load))*(0.11+0.43*near)}
function ironClump(x,y,near){return (0.75+5.2*near)*(0.35+1.3*vnoise(x/3.7,y/3.5,8637))}
function ironAt(X,Y){
  if(livDepth(X,Y)<1.1)return 0;
  hepOwn(X,Y,5);if(hepK<0)return 0;
  const C=livPlates,k=hepK,b=hepB,m=hepM,u=C[k+5],v=C[k+6],p=X-C[k+3],q=Y-C[k+4],z=h2(C[k],C[k+1],8621);
  if(mn(hyp(p-u,q-v),hyp(p+u,q+v))<C[k+2]+1.1)return 0;
  voro3(X,Y,1150,0.55,63);sickGap(X,Y);
  return ironLoad(sickZone(),z,C[k+3],C[k+4])*ironClump(X,Y,sstep(4.4,0.5,b)*sstep(13,3,m))
}
function hepIron(x,y,px,load,near,whole){
  if(whole&&px<0.7){
    voro(x,y,1.7,0.8,8634);const i=vI,j=vJ,d=vF,z=h2(i,j,8636);
    if(d<1.1+px&&h2(i,j,8635)<hepOnce(i,j,8635,x-vDx,y-vDy,ironAt))ironDraw(px,aa(mn(0.42+0.72*z*z,cellInr(i,j,1.7,0.8,8634)+0.05)-d,px+0.1));
    return}
  if(load<0.02)return;
  const mean=ironMean(load,near),w=det(px,0.6,2.6);let m=mean;
  if(w){voro(x,y,1.7,0.8,8634);const z=h2(vI,vJ,8636);m=mix(mean,vF<1.1+px&&h2(vI,vJ,8635)<load*ironClump(x,y,near)?aa(mn(0.42+0.72*z*z,cellInr(vI,vJ,1.7,0.8,8634)+0.05)-vF,px+0.1):0,w)}
  ironDraw(px,m)
}
function ironDraw(px,m){
  if(hepStain===3)oMarker=mx(oMarker,mn(1,1.3*m));
  else{hepE=mix(hepE,0.50,m);hepH=mix(hepH,0.30,m);hepP=mix(hepP,1.35,m)}
  if(px<1.6&&m>0.5)gLab='Iron granules'
}
function globuleShare(zone,z,X,Y){return z<0.18+0.75*sstep(0.55,0.95,zone)?0.75*sstep(0.40,0.95,zone):0}
// A round globule in a clear halo: 1 inside, about a half in the halo
function globule(x,y,px,p,depth,hb,clear){
  voro(x,y,6.9,0.62,8641);
  if(h2(vI,vJ,8642)>=p)return 0;
  const r=mn(0.8+2.9*h2(vI,vJ,8643)**1.5,cellInr(vI,vJ,6.9,0.62,8641)-0.5),X=x-vDx,Y=y-vDy,ok=hepOnce(vI,vJ,8644,X,Y,(a,b)=>{
    // whole, inside one cell and clear of its nucleus
    if(livDepth(a,b)<r+0.7)return 0;hepCell(a,b);if(hepK<0||hepB<r+0.4)return 0;
    const C=livPlates,q=hepK,u=C[q+5],v=C[q+6],e=a-C[q+3],f=b-C[q+4];return mn(hyp(e-u,f-v),hyp(e+u,f+v))>C[q+2]+r+0.3?1:0});
  if(!ok)return 0;
  const d=r-vF;return d>0?0.75+0.25*aa(d,px)*1:0.25*aa(d+0.8,px+0.3)*det(px,0.6,2)
}
// ----- special cells and foci of the lobule -----
function sickBody(x,y,px,kind,g,u,v,R,z,i,j,w){
  const c=aa(g,px+0.2)*w;if(c<=0)return;
  if(kind===1){
    // A ballooned cell: rarefied cytoplasm in wisps, a dark nucleus and, in many, a ropy Mallory–Denk body
    const t=TAU*h2(i,j,8651),a=u*cos(t)+v*sin(t),b=v*cos(t)-u*sin(t),n=1-abs(2*vnoise(x/3.1+9,y/3.3,8652)-1),m=vnoise(x/7.2,y/6.7,8653),f=det(px,0.9,3.6);
    let E=0.22+f*(0.42*n*n*m-0.10)+0.42*line(g,0.55,px+0.2),H=0.045+0.05*n*m*f,lab='Ballooned hepatocyte';
    if(hepKind==='mash'&&h2(i,j,8654)<0.60){
      const q=1-hyp((a-0.30*R)/(0.40*R),(b+0.05*R)/(0.27*R))-0.8*(vnoise(x/2.3,y/2.5,8655)-0.5)-0.5*(vnoise(x/5.1,y/4.4,8656)-0.5),d=aa(q*0.25*R,px+0.35);
      if(d>0){E=mix(E,1.30+0.16*speck(x/1.2,y/1.2)*secFibre,d);H=mix(H,0.13,d);if(d>0.5)lab='Mallory–Denk body'}}
    const nr=3.7+0.8*z,k=nucl(a+0.26*R,b-0.08*R,nr,nr*0.9,1,0,px,1.95,0.45);
    const dot=px>2.9&&px<6?c*discShare(hyp(a+0.26*R,b-0.08*R),nr,px):-1;
    oE=mix(oE,E,c);oH=mix(oH,H+(dot<0?mix(0.10,k,det(px,1.8,3.6)):0),c);if(dot>0){lightMix(oE,oH,0.42,1.55,dot);oE=hepE;oH=hepH}
    oR*=1-c;oY*=1-c;if(hepStain)oMarker*=1-c;if(hepStain===1)oMarker=mx(oMarker,0.85*line(g,0.9,px+0.3)*w);
    if(c>0.5)gLab=lab;return}
  if(kind===2){
    // A shrunken, bright pink cell in a clear space
    const r=hyp(u,v),q=aa(R-1.6-r+0.5*speck(x*0.5,y*0.5),px);
    let E=mix(0.10,1.42,q),H=mix(0.015,0.10,q);
    H+=q*mix(0.08,nucl(u-0.8,v+0.6,1.7+0.6*z,1.4+0.5*z,1,0,px,2.7,0.0),det(px,1.2,3));
    oE=mix(oE,E,c);oH=mix(oH,H,c);oR*=1-c;if(hepStain)oMarker*=1-c;if(q>0.5)gLab='Acidophil body';return}
  if(kind===3){ // hepatocytes have dropped out. The cells that take their place come with sickCells.
    const k=sstep(-1,5,g)*w,l=px<3.9?0:0.46+0.24*speck(x/6,y/6);oE=mix(oE,0.30+0.10*vnoise(x/5,y/5,8657)+0.3*l,k);oH=mix(oH,0.05+l,k);oR*=1-k;if(hepStain)oMarker*=1-0.6*k;if(k>0.5)gLab='Focal necrosis';return}
  // A rosette: five to seven hepatocytes around a small lumen
  const r=hyp(u,v),n=5+Math.round(2*z),t=(atan2(v,u)/TAU+0.5+h2(i,j,8658))*n,k=floor(t),a=(t-k-0.5)*TAU/n*r,q=h2(k%n,i*31+j,8659),lumen=aa(1.5+0.9*z-r,px+0.3),
    side=line((0.5-abs(t-k-0.5))*TAU/n*r,0.40,px+0.3)*sstep(1.5,4,r),f=det(px,0.7,2.4);
  let E=0.93+0.10*(q-0.5)+0.06*speck(x/1.6,y/1.6)*secFibre+0.27*f*(side+line(g,0.5,px+0.2)),H=0.115+0.09*f*side;
  const s=mix(0.09,nucl(r-0.60*R-1.2*(q-0.5),a,3.5+0.5*q,3.4,1,0,px,1.55,0.8),det(px,1.8,3.6));
  E=mix(E-0.1*mn(1,s),0.10,lumen);H=mix(H+s,0.02,lumen);
  oE=mix(oE,E,c);oH=mix(oH,H,c);oR*=1-c;if(hepStain)oMarker*=1-c;if(hepStain===2)oMarker=mx(oMarker,0.9*line(g,0.45,px+0.2)*w);
  if(c>0.5)gLab=lumen>0.5?'Rosette · lumen':'Hepatocyte rosette'
}
function sickFat(x,y,px,g,R,u,v,i,j,w){
  const c=px>2.9?discShare(g+R,R,px):aa(-g,px)*w;   // (its share of the pixel, as in fatCover)
  if(c>0){if(px>2.9){lightMix(oE,oH,0.012,0.004,c);oE=hepE;oH=hepH}else{oE=mix(oE,0.012,c);oH=mix(oH,0.004,c)}oR*=1-c;oY*=1-c;if(hepStain)oMarker*=1-c;if(c>0.5){gLab='Fat droplet';return}}
  if(R>6.2&&px<3.6){
    const t=fatNucleus(i,j);if(t<0)return;
    let d=atan2(v,u)-t;d-=TAU*Math.round(d/TAU);
    const n=nucl(d*(R+1.85),g-1.85,3.9,1.75,1,0,px,1.75,0.42);
    if(n>0){oH=mx(oH,n*w*(1-c));oE=mix(oE,0.55,0.5*nM*w)}
  }
}
// ----- from far off -----
// The mean change of tone where the detail is too small to draw. k: how much of it is wanted.
function sickFar(x,y,px,zone,k,T,v){
  if(!hepRule)return;
  const kind=hepKind;
  if(kind==='mash'){lightMix(oE,oH,0.012,0.004,0.19*k*fatShare(zone,x,y));oE=hepE;oH=hepH}
  else if(kind==='hepatitis-c')oE-=k*0.02;
  else if(kind==='hemochromatosis'){const m=ironMean(ironLoad(zone,0.5,x,y),0.2);if(hepStain===3)oMarker=mix(oMarker,m,k);else{oY+=k*1.0*m;oH+=k*0.04*m;oE-=k*0.2*m}}
  else if(kind==='acetaminophen'&&T!==undefined){const n=sstep(-20,20,necAt(x,y,T,v));oE-=k*n*0.40*oE;oH-=k*n*0.55*oH;oR+=k*n*0.14}
  else if(kind==='hepatitis-b')oE-=k*0.18*glassShare(x,y);
  else if(kind==='ecca')oY+=k*0.05*sstep(0.75,0.15,zone);
  else if(kind==='aih')oH+=k*0.03
}
