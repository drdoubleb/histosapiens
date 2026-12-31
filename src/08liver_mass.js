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
  return path==='hcc'?760*a+210*b+40*c:path==='icca'?900*a+760*b+330*c:760*a+480*b+90*c+15*(vnoise(x/24,y/22,9004)-0.5)+7*(vnoise(x/9.5,y/10,9005)-0.5)
}
// Adenoma and focal nodular hyperplasia have no capsule.
function hmOpen(path){return path!=='hcc'&&path!=='icca'}
// um of liver left between a place and the mass, both where they lay before the mass grew. The edge curves around a central vein that it would cut, and
// around the hepatocytes beside it, so that the vein and its ring of glutamine synthetase stay whole. A vein deeper inside is lost.
let hmX=NaN,hmY=NaN,hmP='',hmV=0;      // the last place asked, and the answer
function hmGap(x,y,path){
  if(x!==hmX||y!==hmY||path!==hmP){hmV=hmGapFind(x,y,path);hmX=x;hmY=y;hmP=path}
  return hmV
}
function hmGapFind(x,y,path){
  const g=HVMP-hmDepth(x,y)-hmWobble(x,y,path);
  if(path==='hcc'||g>250||g<-420)return g;
  // Only the vein of the same square of the lattice can be that near.
  const i=floor(x/1150),j=floor(y/1150),h=hi(i,j,63),X=(i+0.5+((h&65535)/65536-0.5)*0.55)*1150,Y=(j+0.5+((h>>>16)/65536-0.5)*0.55)*1150,R=36.2+26*h2(i,j,64),v=hyp(x-X,y-Y)-R,open=hmOpen(path);
  if(v>200||HVMP-hmDepth(X,Y)-hmWobble(X,Y,path)<-R-(open?60:6))return g;
  return sMax(g,(open?76:11)-v-3*mx(0,v-60),50)
}
function massGap(x,y){return hmGap(x,y,hepMass)}
// Where one net of sinusoids gives way to another, the channels of each narrow and end, those of a at t=1 and those of b at t=0. (An average of the two
// depths would leave a channel of one open only where it crosses one of the other, as a shard with straight sides.)
function netJoin(a,b,t){return sMin(a+7*sstep(0.35,0.80,t),b+7*sstep(0.65,0.20,t),3)}
// Without a capsule the sinusoids of the mass run on into those of the liver. Both sides draw the same join of the two fields over HMJ um each way.
// depth: that of the liver at (x,y) before anything closes it, rim: um to the nearest tract or to the capsule
const HMJ=34;
function massJoin(depth,rim,x,y){
  const g=massGap(x,y);
  if(!hmOpen(hepMass))return livClose(depth,mn(rim,g),x,y);
  const d=livClose(depth,rim,x,y);if(g>HMJ)return d;
  if(!hepBodies)hepTables();if(hepMass==='iha')ihTables();   // (this tile may be the first to be drawn)
  return netJoin(hbPlate(x,y,hepMass),d,sstep(-HMJ,HMJ,g))
}
// The same from inside: D um from the edge, p: the depth in the plates of the mass
function hmJoined(p,x,y,D){
  if(D>HMJ)return p;
  const t=mn(tractGap(x,y),-1000*sdf(hepO.sh,x/1000,y/1000)-40),d=livClose(sinusDepth(x,y,vDx,vDy,vF,vF2-vF,wDx,wDy),hepO.sheath?mn(t,hepO.sheath(x,y)):t,x,y);
  return netJoin(p,d,sstep(HMJ,-HMJ,D))
}
let hmLiver=null;
function hepaticMasses(sh){
  // The outline only tells which tiles can meet a mass.
  for(const path of ['hcc','hca','iha','bhca','fnh','icca'])NEW(add('Liver',EL(HVMX/1000,HVMY/1000,HVMA/1000,HVMB/1000,-0.3,2.6),2.45,hepaticMass,{path,cap:sh}))
}
function hepaticMass(x,y,px,d,o){
  const depth=hmDepth(x,y);
  if(depth<-HVMR-850)return false;
  const nx=hmNX,ny=hmNY,s=HVMP*sstep(-HVMR,0,depth)*(1-sstep(0,4200,depth)),u=x-s*nx,v=y-s*ny;
  hepMass=o.path;
  const g=depth>1300?-1e3:massGap(u,v);hepO=hmLiver;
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
function massIn(u,v,path){const d=hmDepth(u,v);return d>2600?d:-hmGap(u,v,path)}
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
  // (one of the next square reaches into this one only near their border)
  const i0=floor(x/STS),j0=floor(y/STS),p=x/STS-i0,q=y/STS-j0;let g=99;stK=0;
  for(let b=q<0.54?-1:0;b<=(q>0.46?1:0);b++)for(let a=p<0.54?-1:0;a<=(p>0.46?1:0);a++){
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
