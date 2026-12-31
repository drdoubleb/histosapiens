// ===== masses of the liver =====
// Hepatocellular carcinoma, hepatocellular adenoma, focal nodular hyperplasia and intrahepatic cholangiocarcinoma lie at one site in the right lobe
// and share an outline, so that their edges, plates and stains can be compared at the same places. The liver around them is pushed aside: a point
// outside the mass shows the tissue that lay up to HVMP um nearer to its middle before. Every measure of the edge is taken in that older place, so the
// plates close against the mass as they do against a portal tract.
const HVMX=-93500,HVMY=578500,HVMA=9400,HVMB=8300,HVMC=cos(-0.3),HVMS=sin(-0.3),HVMP=230,HVMR=1500;
let hepMass='';                 // the mass whose surroundings are being drawn
let hmNX=0,hmNY=0;
// um inside the smooth outline, negative outside. hmNX, hmNY: the outward normal.
function hmDepth(x,y){
  const p=x-HVMX,q=y-HVMY,u=p*HVMC+q*HVMS,v=q*HVMC-p*HVMS,r=hyp(u/HVMA,v/HVMB)+1e-6,a=u/(HVMA*HVMA*r),b=v/(HVMB*HVMB*r),g=hyp(a,b);
  hmNX=(a*HVMC-b*HVMS)/g;hmNY=(a*HVMS+b*HVMC)/g;return (1-r)/g
}
// The edge of each mass strays from it: gently for a pushing tumor, in broad lobules for adenoma and hyperplasia, unevenly for cholangiocarcinoma.
function hmWobble(x,y,path){
  const a=vnoise(x/2600,y/2400,9001)-0.5,b=vnoise(x/900,y/840,9002)-0.5,c=vnoise(x/310,y/290,9003)-0.5;
  return path==='hcc'?760*a+210*b+40*c:path==='icca'?900*a+760*b+330*c:760*a+480*b+90*c
}
// um of liver left between a place and the mass, both where they lay before the mass grew
function massGap(x,y){return HVMP-hmDepth(x,y)-hmWobble(x,y,hepMass)}
let hmLiver=null;
function hepaticMasses(sh){
  // The outline only tells which tiles can meet a mass.
  for(const path of ['hcc','hca','fnh','icca'])NEW(add('Liver',EL(HVMX/1000,HVMY/1000,HVMA/1000,HVMB/1000,-0.3,2.6),2.45,hepaticMass,{path,cap:sh}))
}
function hepaticMass(x,y,px,d,o){
  const depth=hmDepth(x,y);
  if(depth<-HVMR-850)return false;
  const nx=hmNX,ny=hmNY,s=HVMP*sstep(-HVMR,0,depth)*(1-sstep(0,4200,depth)),u=x-s*nx,v=y-s*ny;
  hepMass=o.path;
  const g=depth>1300?-1e3:massGap(u,v);
  if(g>0){
    if(depth<-HVMR){hepMass='';return false}
    const D=sdf(hmLiver.sh,u/1000,v/1000);
    liver(u,v,px,D,hmLiver);hepMass='';return}
  const D=depth>2600?depth:depth>1300?depth+hmWobble(u,v,o.path):-g;
  gOrg='Liver';
  if(o.path==='hcc')hccTumor(u,v,px,D);
  else if(o.path==='icca')iccTumor(u,v,px,D);
  else hbTumor(u,v,px,D,o.path);
  hepMass=''
}
// um inside the mass for a cell at (u,v), a place as the drawing functions of the masses know it
// Far inside it, where nothing depends on the edge, the smooth outline will do.
function massIn(u,v,path){const d=hmDepth(u,v);return d>2600?d:d+hmWobble(u,v,path)-HVMP}
// ----- the nuclei of a carcinoma of bile ducts -----
// Each place of a lattice (S um, table T) offers one nucleus. find(i,j,A,p) moves it to where it fits and leaves its half axis (slot 3), its middle (4, 5),
// its direction (6, 7) and the ratio of its axes (8). Of two that would cover more than a little of each other the one with the larger number (9) is left
// out. Slot 10: 1 it stands, 2 it does not. The others are drawn whole, one over the other.
function epiReach(A,k,c,s){const u=A[k+6]*c+A[k+7]*s,v=A[k+6]*s-A[k+7]*c,q=A[k+8];return A[k+3]*q/sqrt(q*q*u*u+v*v+1e-6)}
function epiStands(T,i,j,find){
  const k=hepAt(T,i,j,find),A=T.a;if(!A[k+3])return -1;
  if(!A[k+10]){
    let ok=1;
    for(let q=-2;q<=2&&ok===1;q++)for(let p=-2;p<=2;p++)if(p||q){
      const l=hepAt(T,i+p,j+q,find);if(!A[l+3]||A[l+9]>=A[k+9])continue;
      const u=A[l+4]-A[k+4],v=A[l+5]-A[k+5],d=hyp(u,v)+1e-6;
      if(d<0.84*(epiReach(A,k,u/d,v/d)+epiReach(A,l,u/d,v/d))){ok=2;break}}
    A[k+10]=ok}
  return A[k+10]===1?k:-1
}
// Returns the stain. hepNuc: how much of the pixel they cover.
function epiNuclei(x,y,px,T,S,find,dens,ves,spot){
  const i0=floor(x/S),j0=floor(y/S),A=T.a;let h=0,c=0,top=9;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const k=epiStands(T,i0+a,j0+b,find);if(k<0)continue;
    const dx=x-A[k+4],dy=y-A[k+5],r=A[k+3];if(dx*dx+dy*dy>(r+px)*(r+px))continue;
    const z=A[k+9],u=dx*A[k+6]+dy*A[k+7],v=dy*A[k+6]-dx*A[k+7];let n=nucl(u,v,r,r*A[k+8],1,0,px,dens+0.5*z,ves);const m=mn(1,nM);
    if(m<=0)continue;
    if(z<spot&&px<1.3)n+=1.15*m*aa(0.85-hyp(u-0.6,v+0.35),px)*det(px,0.5,1.3);
    if(z<top){h=h*(1-m)+n;top=z}else h+=n*(1-c);
    c=1-(1-c)*(1-m)}
  hepNuc=c;return h
}
// Thick- or thin-walled vessels scattered through a mass, without a portal tract around them. unK 0: none near. unG: um outside the wall.
let unK=0,unG=0,unU=0,unV=0,unR=0,unH=0;
function unpaired(x,y,size,seed,share,small,large,art){
  unK=0;unG=99;
  const i0=floor(x/size),j0=floor(y/size);
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const i=i0+a,j=j0+b,z=h2(i,j,seed+1);if(z>=share)continue;
    hepSeed(i,j,size,0.7,seed);
    const u=x-hepX,v=y-hepY;if(u*u+v*v>40000)continue;
    const q=h2(i,j,seed+2),R=small+(large-small)*q*q,k=h2(j,i,seed+3)<art?1:2,t=PI*h2(i,j,seed+4),c=cos(t),s=sin(t),e=k>1?1.22:1.06,
      U=(u*c+v*s)/e,V=(v*c-u*s)*e,g=hyp(U,V)-R;
    if(g<unG){unG=g;unK=k;unU=U;unV=V;unR=R;unH=(i*7919+j*104729)&0xffff}}
}
function unpairedDraw(x,y,px){
  if(unK===1){septalArtery(x,y,px,unU,unV,unG+unR,unR,unH);gLab='Unpaired artery'}
  else{portalVenule(unU,unV,px,unG+unR,unR,unH);gLab='Thin-walled vein';if(hepStain)hepVenous(unG)}
}
// ----- small vessels in the collagen of a carcinoma -----
// One to a place of a lattice, whole or absent: capillaries (stK 1) cut across or along, and a few venules (stK 2) where there is space. many(X,Y): the
// share of places that may hold one, free(X,Y): um of clear collagen. Slots: 3 kind, 4 radius, 5 and 6 the middle, 7 half the length, 8 the
// direction, 9 the bend. The result is how far outside the nearest one a point lies. The rest is left in the registers of spDraw (08brain_injury.js).
const STS=88;
let stVessels=null,stK=0;
function stromaVessel(x,y,seed,many,free){
  if(!stVessels)stVessels=hepTable(32,10);
  const i0=floor(x/STS),j0=floor(y/STS);let g=99;stK=0;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const i=i0+a,j=j0+b,k=hepAt(stVessels,i,j,(p,q,A,m)=>{
      hepSeed(i,j,STS,0.7,seed);const X=hepX,Y=hepY,z=h2(i,j,seed+2),r=4.5+3.6*z*z,t=PI*h2(i,j,seed+3),c=cos(t),s=sin(t);
      if(h2(i,j,seed+1)>=many(X,Y))return;
      const f=free(X,Y);if(f<r+2.4)return;
      if(f>19&&h2(i,j,seed+4)<0.36){A[m+3]=2;A[m+4]=mn(11+10*z,mn(f,cellInr(i,j,STS,0.7,seed))/1.2-2);A[m+5]=X;A[m+6]=Y;A[m+8]=t;return}
      // As long as the clear collagen around it allows
      let l=mx(0,26*h2(j,i,seed+2)-7);while(l&&[-1,-0.5,0.5,1].some(q=>free(X+q*l*c,Y+q*l*s)<r+2.4))l=l>4?l-3:0;
      A[m+3]=1;A[m+4]=r;A[m+5]=X;A[m+6]=Y;A[m+7]=l;A[m+8]=t;A[m+9]=0.42*(h2(j,i,seed+3)-0.5)}),A=stVessels.a;
    if(!A[k+3])continue;
    const dx=x-A[k+5],dy=y-A[k+6];if(dx*dx+dy*dy>3600)continue;
    const venule=A[k+3]===2,c=cos(A[k+8]),s=sin(A[k+8]),l=A[k+7],t=(dx*c+dy*s)/(venule?1.2:1),e=mn(abs(t),l),u=(dy*c-dx*s)*(venule?1.2:1)-(l?A[k+9]*(e*e/l-0.4*l):0),d=hyp(abs(t)-e,u)-A[k+4];
    if(d<g){g=d;stK=A[k+3];spI=i;spJ=j;spT=t;spU=u;spR=A[k+4];spL=l}}
  return g
}
// Draws a venule and says so. It takes the place of the collagen.
function stromaVenule(px,g,lab){
  if(stK!==2||g>=0)return false;
  portalVenule(spT,spU,px,g+spR,spR,(spI*7919+spJ*104729)&0xffff);gLab=lab+'vein';if(hepStain)hepVenous(g);return true
}
// Draws a capillary over the collagen.
function stromaCapillary(px,g,seed,lab){
  if(stK!==1)return;
  const c=spDraw(px,g,seed,lab+'capillary');
  if(hepStain)oMarker=mix(oMarker,hepStain===9?0.95*bandC(g,-2.1,0,px+0.3):hepStain===1&&g>-2?0.15:0,c)
}
