// ===== tissue that streams =====
// Fibers and spindle cells of the piloid, xanthomatous and giant cell astrocytomas (08pilocytic.js, 08pxa.js, 08sega.js). The direction turns slowly from
// place to place (streamWay). The strands are drawn in small overlapping patches, each straight along the direction at its own middle and bent as the
// direction bends there, so that one patch goes on where the next one ends and no weave along fixed axes appears.
//   o.flow: seed, wide (um over which the direction turns) and turn (how far)
// Below that are two things that these tumors share, granular bodies and glassy vessels. They ask the tumor at hand for
//   edge(x,y)      um inside the solid tissue        tuft(x,y)  um outside the nearest vessel of another kind
//   clear(x,y,r)   is there room for a body of radius r?
//   gran(x,y)      the share of the places that hold a granular body     glass  the share of the places that hold a glassy vessel     lab
const SMP=62;
let smT=null,smG=null,smO=null,smAge=-1,smU=0,smV=0,smK=0,smP=0,smQ=0,smJ=0,smM=1;
function streamOpen(o){
  if(!smT){smT=new Float64Array(2048*9);smG=new Float64Array(512*6);for(const id of ['pilocytic','pxa','sega'])retainGeometry(id,()=>{smT=smG=null;smAge=-1})}
  if(smAge!==cellAge||smO!==o){smAge=cellAge;smO=o;smT.fill(NaN);smG.fill(NaN)}
}
function streamWay(x,y){
  const f=smO.flow,w=f.wide,s=f.seed;
  return f.turn*(vnoise((0.8*x+0.6*y)/w,(0.8*y-0.6*x)/w,s)-0.5)+0.45*f.turn*(vnoise((0.6*x-0.8*y)/(0.37*w),(0.6*y+0.8*x)/(0.37*w),s+1)-0.5)
}
function streamPatch(i,j){
  const k=((i&63)+64*(j&31))*9,T=smT;
  if(T[k]===i&&T[k+1]===j)return k;
  const s=smO.flow.seed,h=hi(i,j,s+2),x=(i+0.5+((h&65535)/65536-0.5)*0.86)*SMP,y=(j+0.5+((h>>>16)/65536-0.5)*0.86)*SMP,a=streamWay(x,y),c=cos(a),e=sin(a),d=24;
  T[k]=i;T[k+1]=j;T[k+2]=x;T[k+3]=y;T[k+4]=c;T[k+5]=e;
  T[k+6]=(streamWay(x+d*c,y+d*e)-streamWay(x-d*c,y-d*e))/(4*d);   // half the curve along the fibers
  T[k+7]=5000*h2(i,j,s+3);T[k+8]=(streamWay(x-d*e,y+d*c)-streamWay(x+d*e,y-d*c))/(2*d);return k   // (an offset, and how the fibers spread)
}
// The two patches nearest to a point: along and across in the first (smU, smV, number smK) and in the second (smP, smQ, smJ). smM: the weight of the first.
function streamAt(x,y){
  voro2(x,y,SMP,0.86,smO.flow.seed+2);
  const a=vI,b=vJ,c=wI,d=wJ,m=0.5+0.5*sstep(0,20,vF2-vF),T=smT;
  let k=streamPatch(a,b),X=x-T[k+2],Y=y-T[k+3],u=X*T[k+4]+Y*T[k+5];
  smU=u+T[k+7];smV=(Y*T[k+4]-X*T[k+5]-T[k+6]*u*u)*(1-T[k+8]*u);smK=k/9;smM=m;
  if(m<0.999){k=streamPatch(c,d);X=x-T[k+2];Y=y-T[k+3];u=X*T[k+4]+Y*T[k+5];smP=u+T[k+7];smQ=(Y*T[k+4]-X*T[k+5]-T[k+6]*u*u)*(1-T[k+8]*u);smJ=k/9}
}
// Fine fibers at the point that streamAt was last asked about: 0 to 1, mean 0.5. fine: um across one of them, long: along it, other: for a second set.
function streamHair(fine,long,other=0){
  const one=(u,v,k)=>vnoise(u/long+k,(v+1.3*sin(u/17+k))/fine,17501+other);
  return smM>0.999?one(smU,smV,smK):0.5+(smM*(one(smU,smV,smK)-0.5)+(1-smM)*(one(smP,smQ,smJ)-0.5))/sqrt(smM*smM+(1-smM)*(1-smM))
}
// Broad streaks for the stains of the cytoplasm: noise averaged along the way that the stream takes through the point, so that no patch has a border. 0 to 1,
// mean 0.5. wide: um across a streak.
function streamStreak(x,y,wide,seed){
  const a=streamWay(x,y),c=cos(a),s=sin(a),b=(streamWay(x+12*c,y+12*s)-streamWay(x-12*c,y-12*s))/48;let n=0;
  for(let k=-4;k<=4;k++){const t=0.8*wide*k,g=a+b*t;n+=(1-0.16*abs(k))*vnoise((x+t*cos(g))/wide,(y+t*sin(g))/wide,seed)}
  return 0.5+2.2*(n/5.8-0.5)
}
// ----- thick-walled, glassy vessels -----
let gzR=0,gzL=0,gzK=0,gzT=0,gzA=0,gzB=0;   // (outer radius and lumen here, its number, the angle, and the mean of both radii)
function glassVessel(x,y){ // um outside the nearest, 1e3 if none is near
  voro(x,y,370,0.7,17530);
  const i=vI,j=vJ,z=h2(i,j,17531),dx=vDx,dy=vDy;
  if(z>smO.glass||vF>58)return 1e3;
  if(!cellOnce(i,j,17530,x-dx,y-dy,(X,Y)=>smO.edge(X,Y)>70&&smO.tuft(X,Y)>46))return 1e3;
  const a=PI*h2(i,j,17532),c=cos(a),s=sin(a),q=1+0.55*h2(i,j,17533),u=(dx*c+dy*s)/q,v=dy*c-dx*s,t=atan2(v,u);
  gzA=13+19*z/smO.glass;gzB=gzA*(0.24+0.34*h2(i,j,17534));gzR=gzA*(1+0.05*cos(2*t+a)+0.04*cos(3*t-2*a));gzL=gzR*gzB/gzA;gzK=hi(i,j,17535);gzT=t;
  return hyp(u,v)-gzR
}
// Is there room in the lumen for a whole red cell with its middle here?
function glassRed(x,y,i,j){
  const g=glassVessel(x,y),a=PI*h2(i,j,17538);
  redC=cos(a);redS=sin(a);return g<0&&gzL-gzR-g>3.6&&h2(i,j,17537)<0.84?3.3:0
}
function glassDraw(px,g){
  glassVessel(gX,gY);   // (cells that were settled meanwhile may have asked about another vessel)
  const R=gzR,L=gzL,T=gzT,sd=gzK&1023,na=mx(4,Math.round(TAU*gzB/13)),nb=mx(4,Math.round(TAU*gzA/30)),c=aa(-g,px),r=g+R,f=det(px,1.2,5),open=aa(L-r,px);
  const e=f?wallRow(T,L,na,r-L-1.5,0.3,4.2,1,px,1.9,0.2,sd,0.7):0,n=f?wallRow(T,R*0.8,nb,r-R*0.8,R*0.12,4.6,1.1,px,1.8,0.3,sd+7,0.5):0,
    E=mix(0.80+0.07*secDetail*speck(gX/5,gY/5)+0.05*sin(r/1.3)*det(px,0.6,2),0.08,open),h=mx(e,n)*(1-open),red=open&&f?1.25*redRow(gX,gY,px,7.3,0.62,17536,3.3,glassRed):0;
  oE=mix(oE,h>0?mix(E,0.4,c01(h)):E,c);oH=mix(oH,mix(mix(0.13,0.03,f)+h*f,0,open),c);oR=mix(oR,open*mix(0.42,red,f),c);oMarker*=1-c;
  if(c>0.5)gLab=smO.lab+(open>0.5?'hyalinized vessel, lumen':'hyalinized vessel');
  glassVessel(gX,gY)
}
// ----- granular bodies -----
function granBody(i,j){
  const k=((i&63)+64*(j&7))*6,T=smG;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17550),x=(i+0.5+((h&65535)/65536-0.5)*0.8)*92,y=(j+0.5+((h>>>16)/65536-0.5)*0.8)*92,r=4.5+6.5*h2(i,j,17551);
  T[k]=i;T[k+1]=j;T[k+2]=x;T[k+3]=y;T[k+4]=0;T[k+5]=TAU*h2(i,j,17553);
  if(h2(i,j,17552)<smO.gran(x,y)&&smO.edge(x,y)>r+6&&smO.tuft(x,y)>r+4&&glassVessel(x,y)>r+4&&smO.clear(x,y,r))T[k+4]=r;
  return k
}
let gnK=0;
function granIn(x,y){ // um inside the nearest (gnK: its place in the table), -99 if none is within some 15 um
  const I=floor((x+27)/92),J=floor((y+27)/92),T=smG;let d=-99;
  for(let b=floor((y-27)/92);b<=J;b++)for(let a=floor((x-27)/92);a<=I;a++){
    const k=granBody(a,b),r=T[k+4];if(!r)continue;
    const u=x-T[k+2],v=y-T[k+3],e=r*(1+0.09*cos(3*atan2(v,u)+k))-hyp(u,v);if(e>d){d=e;gnK=k}}
  return d
}
// A cluster of bright, glassy droplets of different size. Each is whole, touches its neighbors at the most, and may stand out from the outline a little.
function granDraw(x,y,px){
  const g=px<20?granIn(x,y):-99;
  if(g<=-px-0.6)return;
  const fine=det(px,0.5,1.9);let q=0;
  if(fine){
    // (they lie in rows that are far from straight, turned another way in each cluster)
    const T=smG,k=gnK,a=cos(T[k+5]),b=sin(T[k+5]),u=x-T[k+2],v=y-T[k+3];
    voro(u*a+v*b+97*T[k+5],v*a-u*b,2.55,0.60,17585);
    const i=vI,j=vJ,f=vF,X=x-vDx*a+vDy*b,Y=y-vDy*a-vDx*b,r=mn(0.85+0.75*h2(i,j,17586),cellInr(i,j,2.55,0.60,17585)+0.07);
    if(f<r+px&&granIn(X,Y)>0.3*r)q=aa(r-f,px)*(1-0.20*sstep(0.55,0,f/r)*det(px,0.15,0.5))}
  const c=mx(aa(g,px),q*fine);
  oE=mix(oE,mix(0.80,0.42+0.86*q,fine),c);oH=mix(oH,0.045,c);oR*=1-c;oMarker*=1-c;if(c>0.5)gLab=smO.lab+'eosinophilic granular body'
}
