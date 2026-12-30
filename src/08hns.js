// ===== hypertensive nephrosclerosis =====
// Small arteries and afferent arterioles narrow, and the cortex that they supply shrinks into scars. Each is a wedge with its base at the capsule, which
// dips over it. In a scar most glomeruli are solid or wrinkled, the tubules are small, and collagen lies between them. The nephrons in between are
// spared. tubMode is 4 here: 08tub.js draws the tubules and the cells between them, 04d_tissues_renal_vessels.js the arteries.
// All lengths are in um.
let hnKid=null;   // the kidney on view
const HNG=6000;   // side of a square of the index of the scars
// Walk once round a kidney and put down its scars: where each lies on the outline, the directions along and into the cortex, half its width at the capsule,
// its depth, how far the capsule dips, how much its axis leans, and how severe it is.
function hnScars(o){
  if(o.scars)return o.scars;
  const n=1600,P=new Float64Array(2*n+2),L=[],side=o.cx>0?7:3;
  for(let k=0;k<=n;k++){
    const t=TAU*(k%n)/n,c=cos(t),s=sin(t);let a=0,b=90;
    for(let z=0;z<18;z++){const r=(a+b)/2;if(sdf(o.sh,o.cx+r*c,o.cy+r*s)<0)a=r;else b=r}
    P[2*k]=o.cx+a*c;P[2*k+1]=o.cy+a*s}
  let sum=0,next=900;
  for(let k=1;k<=n;k++){
    sum+=1000*hyp(P[2*k]-P[2*k-2],P[2*k+1]-P[2*k-1]);
    if(sum<next)continue;
    const i=L.length,x=P[2*k],y=P[2*k+1],e=0.05,gx=sdf(o.sh,x-e,y)-sdf(o.sh,x+e,y),gy=sdf(o.sh,x,y-e)-sdf(o.sh,x,y+e),l=hyp(gx,gy)||1,ix=gx/l,iy=gy/l,
      a=h2(k,side,2621),b=h2(k,side,2622),c=h2(k,side,2623),w=360+560*a*sqrt(a);
    next=sum+w+500+2500*b*b;
    // Beside the hilum the cortex turns in and ends.
    if(sdf(o.sin,x,y)<4.9||sdf(o.sin,x+4*ix,y+4*iy)<4.9||sdf(o.pel,x+4*ix,y+4*iy)<3.8)continue;
    L.push({i,x:1000*x,y:1000*y,ix,iy,tx:-iy,ty:ix,w,D:1100+1500*a+1500*c,dip:(110+230*h2(k,side,2624))*(0.55+0.45*a),lean:0.5*(h2(k,side,2625)-0.5),q:0.80+0.20*h2(k,side,2626)})}
  const x0=1000*o.sh.x0,y0=1000*o.sh.y0,nx=32,ny=32,at=new Array(nx*ny).fill(null);
  for(const q of L){
    const r=q.w+q.D+500,cx=q.x+0.5*q.ix*q.D,cy=q.y+0.5*q.iy*q.D;
    for(let b=mx(0,floor((cy-r-y0)/HNG));b<=mn(ny-1,floor((cy+r-y0)/HNG));b++)for(let a=mx(0,floor((cx-r-x0)/HNG));a<=mn(nx-1,floor((cx+r-x0)/HNG));a++)
      (at[b*nx+a]||(at[b*nx+a]=[])).push(q)}
  return o.scars={L,x0,y0,nx,ny,at}
}
// hnE: um inside the nearest scar; hnSev: how severe it is; hnDip: how far the capsule has sunk here. The dip fades out below the scar.
let hnE=-1e4,hnSev=0,hnDip=0;
function hnAt(o,x,y){
  hnE=-1e4;hnSev=hnDip=0;
  const H=hnScars(o),a=floor((x-H.x0)/HNG),b=floor((y-H.y0)/HNG),G=a<0||b<0||a>=H.nx||b>=H.ny?null:H.at[b*H.nx+a];
  if(!G)return;
  for(let k=0;k<G.length;k++){
    const q=G[k],dx=x-q.x,dy=y-q.y,d=dx*q.ix+dy*q.iy,u=abs(dx*q.tx+dy*q.ty-q.lean*mx(0,d));
    if(d>q.D+500||d<-1500||u>1.5*q.w+400)continue;
    const z=u/(1.35*q.w);
    if(z<1){const f=1-z*z;hnDip=mx(hnDip,q.dip*f*f*sstep(q.D+500,600,d))}
    const f=1-mx(0,d)/q.D,e=f>0?q.w*sqrt(f)*(0.55+0.45*f)-u:-hyp(u,d-q.D);
    if(e>hnE){hnE=e;hnSev=q.q}}
}
function hnDepth(o,x,y){hnAt(o,x,y);return -1000*sdf(o.sh,x/1000,y/1000)-hnDip}
// How scarred the cortex is at a place, 0 to 1. The borders of a scar are ragged, and small patches of the cortex between them have suffered too.
function hnLoad(x,y){
  hnAt(hnKid,x,y);
  const e=hnE+300*(vnoise(x/260,y/240,2627)-0.5)+170*(vnoise(x/95,y/90,2628)-0.5);
  return mx(hnE>-900?hnSev*sstep(-130,150,e):0,0.62*sstep(0.71,0.80,vnoise(x/290,y/260,2629)))
}
// ----- the glomeruli -----
// What has become of a corpuscle, settled where its place is given out (renalSeat): 0 spared, 1 wrinkled, its tuft shrunken for lack of blood, 2 solid.
function hnFate(x,y,i,j){
  const q=hnLoad(x,y),z=h2(i,j,2630),a=0.05+0.86*q;
  return z<a?2:z<a+0.10+0.45*q?1:0
}
function hnKind(i,j){return RA[renalSeat(hnKid,i,j,h2(i,j,81))+19]}
// Small solid glomeruli lie close together in a scar. They stand on a lattice of their own, where the large corpuscles and the arteries leave room.
const HNS=300;
let hnsR=0,hnsX=0,hnsY=0,hnsI=0,hnsJ=0;   // the nearest: its radius, 0 if none stands here, the point from its middle, and its place in the lattice
function hnSmall(x,y){
  voro(x,y,HNS,0.8,2640);
  const i=hnsI=vI,j=hnsJ=vJ;hnsX=vDx;hnsY=vDy;
  return hnsR=unitOnce(i,j,2641,x-hnsX,y-hnsY,hnStands)
}
function hnSmallGap(){return hyp(hnsX,hnsY)*(1+0.05*cos(2*atan2(hnsY,hnsX)+hnsI)+0.03*cos(3*atan2(hnsY,hnsX)+hnsJ))-hnsR}   // um outside its capsule
function hnStands(x,y,i,j){
  const q=hnLoad(x,y);
  if(q<0.55||h2(i,j,2642)>0.92*q)return 0;
  const r=mn(33+21*h2(i,j,2643),cellInr(i,j,HNS,0.8,2640)-9);
  return r<29||hnDepth(hnKid,x,y)<r+82||!hnClear(x,y,r+14)?0:r
}
// Whether a round of radius r about (x,y) is clear of the corpuscles, their poles and the arteries.
function hnClear(x,y,r){
  const I=floor(x/650),J=floor(y/650);
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const u=I+a,v=J+b,n=renalSeat(hnKid,u,v,h2(u,v,81)),R=RA[n+4];
    if(RA[n+6]){if(raFind(n,x,y)<r+6)return false;continue}
    if(!R)continue;
    const h=hi(u,v,80),z=h2(u,v,84),X=(u+0.5+((h&65535)/65536-0.5)*0.85)*650,Y=(v+0.5+((h>>>16)/65536-0.5)*0.85)*650;
    if(hyp(X-x,Y-y)<R+r+(RA[n+19]<2&&(z<0.22||z>0.79)?86:9))return false}
  return true
}
// A solid glomerulus. The tuft has shrunk to a knot of folded membranes, and pale collagen fills the space between it and the thickened capsule.
// (u,v): the point from its middle, u towards the vascular pole; r: the same as a radius; R: its own radius; sd: a number of its own; (fc,fs): the
// direction of u on the section.
function hnSolid(x,y,px,u,v,r,R,sd,fc,fs){
  const stain=renalStain&&renalStain<3,black=renalStain===2;
  if(px>=9){
    const c=aa(R-r,px),t=aa(0.62*R-r,px);
    oE+=RCE*0.66*(1-c)+c*mix(0.40,0.66,t);oH+=0.07*(1-c)+c*mix(0.045,0.10,t);
    if(stain)oMarker=RCM[renalStain-1]*1.8*(1-c)+c*(black?mix(0.07,0.25,t):mix(0.17,0.50,t));
    gLab='Globally sclerosed glomerulus';return}
  const w=det(px,1.4,6),f=det(px,0.5,2.2),th=atan2(v,u),a=u-0.17*R,b=v,t0=atan2(b,a),
    // The outline of the knot is lobed.
    knot=R*(0.60+0.075*cos(3*t0+sd)+0.055*cos(5*t0+2.3*sd)+0.04*speck(x*0.13,y*0.13))-hyp(a,b),
    ax=x+3.0*(vnoise(x/7.5,y/7.5,2644)-0.5)*w+5*(vnoise(x/19,y/19,2645)-0.5),ay=y+3.0*(vnoise(x/7.5+31,y/7.5,2644)-0.5)*w+5*(vnoise(x/19+47,y/19,2645)-0.5);
  let e=0,h=0.03,m=0,n=0;
  const inside=aa(knot,px+0.5),cap=mx(0,r-R+4.5);   // cap: um into the capsule from its inner face
  // the collagen
  const ring=raLoop((r+2.2*raLoop(sd,th*R,TAU*R,R/4,2646))/2.1,th*R,TAU*R,27,2647),mes=speck(x*0.31,y*0.31);
  e=0.34+0.18*(ring-0.5)*w+0.05*mes;m=black?0.05+0.06*ring:0.10+0.09*(ring-0.5)*w;
  if(px<5&&knot<-4&&cap<=0){ // a few flat nuclei
    const g=R-4.5-r,l=mx(0,floor((g-2)/9)),q=ringLoose(th,r,mx(3,Math.round(TAU*r/44)),g-2-(l+0.5)*9,5.4,1.05,px,1.7,0.25,sd+7*l,0.42);n=q*w}
  gLab="Collagen within Bowman's capsule";
  if(inside>0){
    // folds of membrane, side by side
    const lev=hnFold(ax,ay),gx=(hnFold(ax+0.25,ay)-lev)*4,gy=(hnFold(ax,ay+0.25)-lev)*4,near=abs(lev-Math.round(lev))/(hyp(gx,gy)+0.02);
    const fold=line(near,0.40+0.16*mes,px+0.25)*sstep(0.02,0.07,hyp(gx,gy)),slit=aa(2.6*(vnoise(ax/4.1,ay/4.1,2649)-0.80)*4,px+0.4)*aa(near-0.7,px+0.3),k=mix(0.34,fold,f);
    let E=0.70+0.10*mes+0.18*(k-0.34)-0.52*slit*f,M=black?0.17+0.66*(k-0.1):0.38+0.40*(k-0.1);M*=1-0.8*slit*f;
    const glass=aa(R*0.17-hyp(a-0.2*R*cos(sd*2.1),b-0.2*R*sin(sd*2.1))+1.4*mes,px+0.4)*(h2(sd,1,2651)<0.45?1:0);   // a droplet of hyaline
    if(glass>0){E=mix(E,1.03,glass);M=mix(M,black?0.10:0.80,glass)}
    e=mix(e,E,inside);m=mix(m,M,inside);
    if(inside>0.5)gLab=glass>0.5?'Hyalinosis':'Globally sclerosed glomerulus';
    if(px<5){ // few nuclei are left, small and dark
      voro(x,y,13.5,0.8,2651);
      const dx=vDx,dy=vDy,i=vI,j=vJ,t=TAU*h2(i,j,2653);
      if(h2(i,j,2652)<0.34){
        const X=u-(dx*fc+dy*fs),Y=v-(dy*fc-dx*fs),A=X-0.17*R,T=atan2(Y,A);
        if(R*(0.60+0.075*cos(3*T+sd)+0.055*cos(5*T+2.3*sd))-hyp(A,Y)>3.6){
          const q=nucl(dx,dy,2.3+0.8*h2(i,j,2654),1.5+0.6*h2(i,j,2655),cos(t),sin(t),px,2.15,0.12);n=mx(n,q*w);m*=1-0.9*nM*w;e=mix(e,0.34,nM*w)}}}
    h+=0.05*inside*(1-w)}
  if(cap>0){ // the capsule, in layers
    const c=aa(cap,px+0.3),ply=0.5+0.5*sin(cap*1.35+2.6*raLoop(sd,th*R,TAU*R,R/7,2656)+1.2*mes);
    e=mix(e,0.52+0.16*ply*w,c);m=mix(m,black?0.30+0.42*ply*w:0.42+0.32*ply*w,c);if(c>0.5)gLab="Thickened Bowman's capsule"}
  oE+=e;oH+=h*(1-n)+n;
  if(stain)oMarker=m
}
function hnFold(a,b){return 5.2*vnoise(a/15,b/15,2648)+2.3*vnoise(a/6.1,b/6.1,2650)}
// The thickened capsule of a wrinkled glomerulus. g: um from its inner face; th: the angle round it; R: its radius.
function hnCapsule(x,y,px,g,th,R,sd){
  const w=det(px,1.4,6),ply=0.5+0.5*sin(g*1.7+2.4*raLoop(sd,th*R,TAU*R,22,2676)),n=w*ringLoose(th,R,14,g-3.8,5.2,0.95,px,1.75,0.2,sd,0.45);
  gLab="Thickened Bowman's capsule";
  oE+=0.50+0.18*ply*w;oH+=mix(0.10,0.03+n,w);
  if(renalStain&&renalStain<3)oMarker=(renalStain===2?0.24+0.46*ply*w:0.36+0.36*ply*w)*(1-rlM*w);
}
// ----- the tubules -----
// 0 spared, 1 atrophic, 2 atrophic and filled with a cast like colloid, 3 an arteriole in its place
function hnTubule(x,y,i,j){
  const q=hnLoad(x,y),z=h2(i,j,2664);
  if(q<0.10)return 0;
  if(z<0.02+0.05*q){ // an arteriole needs a round of its own
    const r=28*hnRound(i,j)+3;let ok=r>15.5&&hnDepth(hnKid,x,y)>r+66&&hnClear(x,y,r);
    for(let k=0;k<6&&ok;k++)if(hnSmall(x+r*cos(k*PI/3),y+r*sin(k*PI/3))&&hnSmallGap()<4)ok=false;
    if(ok)return 3}
  if(h2(i,j,2665)>0.06+1.02*q)return 0;
  return vnoise(x/170,y/150,2666)+0.35*(h2(i,j,2667)-0.5)>0.60?2:1
}
function hnRound(i,j){return mn(13.5+6.5*h2(i,j,2505),cellInr(i,j,56,0.8,90)-2)/28}
function hnScale(x,y,i,j){
  const k=hnTubule(x,y,i,j),z=h2(i,j,2505);
  return k===0?0.985-0.03*z:k===1?0.52+0.22*z:k===2?0.56+0.28*z:hnRound(i,j)
}
function hnHere(i,j){const k=(90&15)*80;return unitOnce(i,j,2690,sides[k+78],sides[k+79],hnTubule)}   // the same for the profile last looked up
// An arteriole whose wall has turned to glass. (dx,dy): the point from its middle; r: its radius.
function hnArteriole(x,y,px,dx,dy,r,i,j){
  const sd=(i*31+j*7)|0,z=h2(i,j,2668),t=TAU*h2(i,j,2669),w=det(px,1.3,5),rl=r*(0.20+0.20*z),a=dx-0.13*r*cos(t),b=dy-0.13*r*sin(t),d=hyp(a,b),th=atan2(dy,dx),R=hyp(dx,dy),
    lum=rl*(1+0.14*cos(2*atan2(b,a)+sd))-d,mus=0.70*r+0.16*r*sin(th-t+PI)+0.5*speck(x*0.3,y*0.3)-R,open=aa(lum,px),glass=aa(mus,px+0.3)*(1-open);
  let e=mix(0.44,0.62+0.08*speck(x*0.5,y*0.5)*w,sstep(0.2,2.6,r-R)),h=0.04,n=0;
  if(w)n=w*ringLoose(th,R,mx(3,Math.round(TAU*0.86*r/19)),R-0.86*r,5.2,mn(1.25,0.08*r),px,1.8,0.25,sd,0.62);
  e=mix(e,1.05+0.03*speck(x*0.2,y*0.2),glass);h*=1-0.6*glass;n*=1-glass;
  if(w){const q=nucl(a-(rl+0.3)*cos(t+2),b-(rl+0.3)*sin(t+2),0.95,2.6,cos(t+2),sin(t+2),px,1.95,0.2)*w;if(q>0){n=mx(n,q);e=mix(e,0.35,nM*w)}}
  let red=0;if(rl>4&&z>0.45)red=1.4*w*redCut(a,b,px,3.1,hi(i,j,2670),0.9);
  oE+=e*(1-open)+0.02*open;oH+=mix(h*(1-open)+0.07*(1-w)*(1-open),n+h*(1-open),w);oR+=red*open;
  gLab=open>0.5?'Arteriole \u00b7 lumen':glass>0.5?'Hyaline arteriolosclerosis':'Arteriole';
  if(renalStain&&renalStain<3)oMarker=(1-open)*(renalStain===1?mix(0.30,0.84,glass):mix(0.22,0.10,glass))*(1-c01(n));
  if(stainMode==='sma')oMarker=(1-open)*(1-glass)*0.85*(1-c01(n))
}
