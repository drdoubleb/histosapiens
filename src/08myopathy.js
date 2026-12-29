// ===== disorders of skeletal muscle in the cross-cut vastus lateralis =====
// Six cases change the list of fibers of a fascicle that 05z_tissues_myofibers.js lays out: which are lost, small or large, and the state of each.
// The rest follows from the list: the space between the fibers, the capillaries, the cells that fill what room there is, and every stain.
const MYCASE=['','polymyositis','dermatomyositis','ibm','mitochondrial-myopathy','dmd','neurogenic-atrophy'],
  MYPM=1,MYDM=2,MYIBM=3,MYMITO=4,MYDMD=5,MYNEU=6;
// The states of a fiber: early necrosis, necrosis with macrophages, regenerating, invaded by T cells, ragged red, without COX, with rimmed vacuoles,
// hypercontracted, angular, target, replaced by a fat cell, a clump of nuclei, small beside a septum, with punched-out vacuoles, revertant.
const MYNEC=1,MYPHA=2,MYREG=3,MYINV=4,MYRRF=5,MYCOX=6,MYVAC=7,MYHYP=8,MYANG=9,MYTGT=10,MYFAT=11,MYCLU=12,MYPFA=13,MYHOLE=14,MYREV=15;
let myKept=[];
function myoSelect(){
  myMode=0;
  if(activeDisease)for(let k=1;k<MYCASE.length;k++)if(pathOn(MYCASE[k]))myMode=k;
  alsOn=myMode===MYNEU
}
// Keep the lists of the two cases looked at last, as for other large geometry.
function myRemember(){
  if(!myMode||myKept[myMode])return;
  const k=myMode;myKept[k]=true;retainGeometry(MYCASE[k],()=>{myKept[k]=false;for(const c of myAll)c.fib[k]=null})
}
// Numbers of a fiber's own, 0 to 1.
function myOwn(p,k){return h2(p.h&65535,p.h>>>16,1900+k)}

// ----- where the inflammation lies -----
// Polymyositis and inclusion body myositis share their foci within the fascicles. In dermatomyositis the cells gather round vessels between them.
let mySpots=[];
function mySpotsOf(){
  const k=myMode===MYDM?1:0;return mySpots[k]||(mySpots[k]=myAside(()=>mySettleSpots(k)))
}
function mySettleSpots(k){
  const S=k?[]:[{x:84500,y:71470,R:128}];   // (the first: in the fascicle that the guided views of all six cases share)
  if(!k)for(const c of myAll){if(!c.keep)continue;
    for(let m=0;m<2;m++){
      if(h2(c.id,m,1851)>(m?0.20:0.58))continue;
      for(let n=0;n<8;n++){
        const a=h2(c.id*8+n,m,1852)*TAU,r=0.62*c.far*sqrt(h2(c.id*8+n,m,1853)),x=c.mx+r*cos(a),y=c.my+r*sin(a);
        if(myInside(x,y)>75&&myC===c){S.push({x,y,R:92+72*h2(c.id,m,1854)});break}}}}
  else{const seen=new Set();for(const c of myAll)for(const w of c.obj){
    const key=w.x+w.y;if(w.kind!==1&&w.kind!==4||seen.has(key))continue;seen.add(key);
    if(h2(w.id,w.kind,1855)<0.55)S.push({x:w.x,y:w.y,R:w.R+46+92*h2(w.id,w.kind,1856)})}}
  return S
}
// The foci that may reach each square of the section, so that a point asks only about those.
const MYLG=350;
let myReach=[];
function myReachOf(){
  const k=myMode===MYDM?1:0;if(myReach[k])return myReach[k];
  const S=mySpotsOf(),G=myReach[k]=new Map();
  for(const s of S){const e=3.0*s.R+2;for(let j=floor((s.y-e)/MYLG);j<=floor((s.y+e)/MYLG);j++)for(let i=floor((s.x-e)/MYLG);i<=floor((s.x+e)/MYLG);i++){const q=i*4096+j;if(!G.has(q))G.set(q,[]);G.get(q).push(s)}}
  return G
}
let myNearI=1e9,myNearJ=1e9,myNearK=-1,myNear=null;
function myLoad(x,y){
  if(myMode===0||myMode>MYIBM)return 0;
  const i=floor(x/MYLG),j=floor(y/MYLG);
  if(i!==myNearI||j!==myNearJ||myMode!==myNearK){myNearI=i;myNearJ=j;myNearK=myMode;myNear=myReachOf().get(i*4096+j)||null}
  if(myNear===null)return 0;
  let q=0,z=-1;
  for(let k=0;k<myNear.length;k++){const s=myNear[k],d=hyp(x-s.x,y-s.y);if(0.76*d>2.25*s.R)continue;
    if(z<0)z=0.76+0.50*vnoise(x/52,y/52,1857);
    // A dense core, and strays that follow the endomysium for some way beyond it.
    const e=d*z;if(e<2.25*s.R)q=mx(q,mx(sstep(1.25*s.R,0.45*s.R,e),0.34*sstep(2.25*s.R,s.R,e)))}
  return q
}
// Scar between the fibers: patchy in inclusion body myositis, widespread in Duchenne dystrophy.
function myFibrosis(x,y){
  if(myMode===MYIBM)return sstep(0.42,0.78,vnoise(x/330,y/330,1858));
  if(myMode===MYDMD)return 0.22+0.78*sstep(0.30,0.80,0.7*vnoise(x/420,y/420,1859)+0.3*vnoise(x/120,y/120,1860));
  return 0
}
// Half the width that the endomysium gains at one side of a fiber, um, by the middle of that side.
function myGap(c,x,y){
  if(!myMode)return 0;
  const l=myMode===MYPM||myMode===MYIBM?myLoad(x,y):0,q=l?2.2*l+9.6*l*l*vnoise(x/38,y/38,1920)+(l>0.05&&h2(floor(x/9),floor(y/9),1921)<0.42?2.6*(1-l):0):0;
  return q+(myMode===MYIBM?0.5+3.2*myFibrosis(x,y):myMode===MYDMD?0.6+6.2*myFibrosis(x,y):myMode===MYNEU?0.35:0)
}
// How deep (um) the band of small fibers reaches at the edge of a fascicle in dermatomyositis. Stretches of the edge are spared.
function myBand(c,x,y){
  const a=sstep(0.34,0.52,vnoise(x/470,y/470,1861)+0.22*(h2(c.id,3,1862)-0.35));
  return a<0.12?0:a*(52+74*vnoise(x/210,y/210,1863))
}
// A wedge of dying fibers where a small vessel has closed.
const MYINFARCT=[86.62,72.92,190];
function myInfarct(x,y){return myMode===MYDM&&hyp(x/1000-MYINFARCT[0],y/1000-MYINFARCT[1])*1000<MYINFARCT[2]*(0.8+0.4*vnoise(x/70,y/70,1864))}

// Where fat takes the place of fibers: how far a point lies inside such a patch, as a share of the noise that shapes it. g: um inside the fascicle.
function myFatty(x,y,g){return myMode===MYIBM?0.72*vnoise(x/430,y/430,1868)+0.28*sstep(150,20,g)-0.70:0.62*vnoise(x/520,y/520,1873)+0.24*vnoise(x/150,y/150,1922)+0.16*sstep(150,10,g)-0.605}
// The patch of muscle that one motor neuron has taken over: the type of its fibers, and whether that neuron died in turn and left them to waste.
let myUnitT=0,myUnitL=false;
function myUnit(x,y){
  voro(x+60*vnoise(x/90,y/90,1876),y+60*vnoise(x/90+9,y/90,1876),540,0.85,1877);
  const own=h2(vI,vJ,1878);myUnitT=own<0.5?0:own<0.78?1:2;
  myUnitL=h2(vI,vJ,1879)<0.30&&vF<190+130*h2(vI,vJ,1880)
}

// ----- the list of fibers -----
function myPlan(c,L){
  if(!myMode)return L;
  myRemember();
  if(myMode===MYPM)for(const p of L){
    const q=myLoad(p.x,p.y),k=myOwn(p,1);
    p.st=k<0.46?q>0.45?MYINV:0:k<0.53?q>0.40?MYPHA:0:k<0.61?q>0.15?MYREG:0:k>0.991?MYNEC:k>0.982?MYPHA:k>0.965?MYREG:0;
    if(p.st===MYREG){p.r*=0.72;p.pale=1}else if(!p.st&&myOwn(p,2)<0.13)p.r*=0.62+0.22*myOwn(p,3)}
  else if(myMode===MYDM)L=myRimmed(c,L);
  else if(myMode===MYIBM)L=myWasted(c,L);
  else if(myMode===MYMITO)for(const p of L){
    const k=myOwn(p,1);
    if(p.t===0?k<0.19:k<0.022)p.st=MYRRF;else if(k<(p.t===0?0.32:0.105))p.st=MYCOX}
  else if(myMode===MYDMD)L=myDystrophic(c,L);
  else L=myDenervated(c,L);
  return L
}
// A new fiber beside those of the list.
function mySmall(x,y,h,r){return {x,y,r,h,t:0,st:0,v:((h>>>20)&1023)/1024,soft:7,lim:1e9,tone:0,edge:null}}
function myRimmed(c,L){
  const K=L.filter(p=>{const g=myInside(p.x,p.y),b=myBand(c,p.x,p.y);return !b||g>b+0.55*p.r}),P=37,a=h2(c.id,5,1865)*PI/3,ca=cos(a),sa=sin(a),n=Math.ceil((c.far+60)/(0.866*P)),N=[];
  for(let j=-n;j<=n;j++)for(let i=-n;i<=n;i++){
    const h=hi(i+97*c.id,j,1866),u=(i+0.5*(j&1)+0.5*((h&65535)/65536-0.5))*P,v=(0.866*j+0.5*((h>>>16)/65536-0.5))*P,x=c.mx+u*ca-v*sa,y=c.my+u*sa+v*ca;
    if(hyp(u,v)>c.far+60)continue;
    const g=myInside(x,y);if(g<11||myC!==c)continue;
    const b=myBand(c,x,y);if(!b||g>b)continue;
    const z=hi(i+97*c.id,j,1867),r=14.5+7.5*(z&255)/255;
    if(K.some(p=>hyp(p.x-x,p.y-y)<0.80*(p.r+r)))continue;
    const p=mySmall(x,y,z,r);p.st=MYPFA;p.t=myType(x,y,0);p.pale=0.35;p.soft=5.5;N.push(p)}
  const M=K.concat(N);if(N.length)myRelax(c,M,3);
  for(const p of M){
    const g=myInside(p.x,p.y),k=myOwn(p,1);p.tone=sstep(myBand(c,p.x,p.y)+62,8,g)*(myBand(c,p.x,p.y)?1:0);   // how strongly it answers to interferon
    if(myInfarct(p.x,p.y))p.st=k<0.42?MYNEC:k<0.62?MYPHA:k<0.80?MYHOLE:p.st;
    else if(k>0.985){p.st=MYREG;p.pale=1}else if(p.st===0&&p.tone>0.2&&k<0.05)p.st=MYHOLE}
  return M
}
function myWasted(c,L){
  const M=[];
  for(const p of L){
    const k=myOwn(p,1),q=myLoad(p.x,p.y);
    if(k<0.62&&q<0.1&&myFatty(p.x,p.y,myInside(p.x,p.y))>0){p.st=MYFAT;p.r*=0.92+0.22*myOwn(p,5);p.soft=34;M.push(p);continue}
    if(k<0.21){                                                      // small angular fibers take the place of a large one
      const m=2+(p.h&1),a=myOwn(p,2)*TAU;
      for(let j=0;j<m;j++){const z=hi(p.h&65535,j,1869),s=mySmall(p.x+15*cos(a+j*TAU/m),p.y+15*sin(a+j*TAU/m),z,9+7*(z&255)/255);
        s.t=p.t;s.st=(z>>>8&255)<30?MYCLU:MYANG;s.soft=3.5;if(s.st===MYCLU){s.r=13;s.lim=6.4;s.pale=-0.35}M.push(s)}
      continue}
    if(k<0.40)p.r*=1.20+0.16*myOwn(p,3);
    const j=myOwn(p,4);p.soft=14;
    p.st=j<0.44?q>0.45?MYINV:0:j<0.50?q>0.40?MYPHA:0:j>0.935?MYVAC:j>0.918?MYRRF:j>0.875?MYCOX:j>0.862?MYREG:0;
    if(p.st===MYREG){p.r*=0.74;p.pale=1}
    M.push(p)}
  myRelax(c,M,3);return M
}
// Groups of fibers at one stage, some dying together and some regenerating together.
function myCrop(c,x,y){voro(x,y,330,0.8,1870);const h=h2(vI,vJ,1871),R=46+52*h2(vI,vJ,1872);return vF<R&&h<0.34?h<0.17?MYPHA:MYREG:0}
function myDystrophic(c,L){
  const M=[];
  for(const p of L){
    const k=myOwn(p,1),f=myFatty(p.x,p.y,myInside(p.x,p.y)),crop=myCrop(c,p.x,p.y);
    p.soft=30;
    if(f>0&&k<0.84){p.st=MYFAT;p.r*=0.94+0.24*myOwn(p,5);p.soft=18;M.push(p);continue}
    if(crop){
      const m=crop===MYREG?2:1,a=myOwn(p,2)*TAU;
      for(let j=0;j<m;j++){const z=hi(p.h&65535,j,1874),s=mySmall(p.x+(m-1)*17*cos(a+j*PI),p.y+(m-1)*17*sin(a+j*PI),z,m>1?15+7*(z&255)/255:p.r*0.86);
        s.t=1;s.st=crop===MYPHA&&(z>>>8&255)<70?MYNEC:crop;s.soft=m>1?11:20;s.pale=m>1?1:0;M.push(s)}
      continue}
    if(k<0.26){const m=2,a=myOwn(p,2)*TAU;
      for(let j=0;j<m;j++){const z=hi(p.h&65535,j,1875),s=mySmall(p.x+17*cos(a+j*PI),p.y+17*sin(a+j*PI),z,12+10*(z&255)/255);s.t=p.t;s.soft=16;M.push(s)}
      continue}
    if(k<0.50)p.r*=1.22+0.26*myOwn(p,3);else if(k<0.68)p.r*=0.74;
    if(myOwn(p,4)>0.952){p.st=MYHYP;p.r*=1.06;p.soft=44}
    M.push(p)}
  myRelax(c,M,3);
  for(const p of M)if(p.st!==MYFAT)p.lim=p.r*1.02;
  return M
}
// Each patch of the muscle has been taken over by one motor neuron, so its fibers are of one type. Where the new neuron died in turn, they waste
// together.
function myDenervated(c,L){
  const M=[];
  for(const p of L){
    myUnit(p.x,p.y);const lost=myUnitL,k=myOwn(p,1);
    p.t=myUnitT;if(myOwn(p,6)<0.05)p.t=p.t?0:1;
    if(lost?k<0.94:k<0.045){
      const m=5+(p.h%2),a=myOwn(p,2)*TAU;
      for(let j=0;j<m;j++){const z=hi(p.h&65535,j,1881),s=mySmall(p.x+20*cos(a+j*TAU/m),p.y+20*sin(a+j*TAU/m),z,7+7*(z&255)/255);
        s.t=p.t;s.st=(z>>>8&255)<26?MYCLU:MYANG;s.soft=3.5;if(s.st===MYCLU){s.r=13;s.lim=6.4;s.pale=-0.35}M.push(s)}
      continue}
    p.r*=1.10+0.20*myOwn(p,3);
    if(p.t===0&&myOwn(p,4)<0.16)p.st=MYTGT;
    M.push(p)}
  myRelax(c,M,3);return M
}
// In Duchenne dystrophy a few fibers, often neighbors, have regained some dystrophin.
const MYREGAIN=[[85.62,70.42,74],[83.45,72.76,58]];
// What a fiber's surroundings add once the list is settled.
function myMarkOut(c,F){
  for(let i=0;i<F.n;i++){
    const x=F.x[i],y=F.y[i],st=F.st[i];
    if(myMode===MYDMD&&!st&&F.v[i]<0.82)for(const r of MYREGAIN)if(hyp(x/1000-r[0],y/1000-r[1])*1000<r[2])F.st[i]=MYREV;
    if(st===MYINV){                                                  // the side that faces the focus gives way
      const S=mySpotsOf();let d=1e9,a=0;for(const s of S){const e=hyp(s.x-x,s.y-y);if(e<d){d=e;a=atan2(s.y-y,s.x-x)}}
      a+=1.6*(F.v[i]-0.5);const r=F.r[i];
      F.bx1[i]=0.92*r*cos(a);F.by1[i]=0.92*r*sin(a);F.br[i]=r*(0.46+0.26*h2(i,c.id,1882))}
  }
}
// Radius of the capillary at a corner between three fibers, 0 for none. h, z: numbers of its own, 0 to 1.
function myCapillary(c,x,y,h,z){
  if(myMode===MYDM){const b=myBand(c,x,y),near=b&&myInside(x,y)<b+45;return h<(near?0.15:0.42)?(near?4.1+2.3*z:2.8+1.0*z*z):0}   // few, and dilated
  if(myMode===MYNEU){myUnit(x,y);if(myUnitL)return h<0.34?2.6+0.7*z:0}
  return h<0.76?2.7+0.9*z:0
}
// How many nuclei a fiber shows, and how far from its middle (share of its radius) one lies that is not at the edge; 0 at the edge. In normal muscle
// fewer than three fibers in a hundred have such a nucleus.
function myNucleiOf(F,i,z){
  const st=F.st[i],r=F.r[i],n=(z>>>10)%3;
  if(st===MYNEC||st===MYPHA||st===MYFAT)return st===MYFAT?(z>>>10)%4===0?1:0:0;
  if(st===MYCLU)return 4+n;
  if(st===MYANG)return 1+(n>0?1:0);
  if(st===MYREG)return 3+n;
  if(st===MYPFA)return 1+n;
  return r<22?1+(n>1?1:0):2+n
}
function myInner(F,i,h){
  const u=(h>>>16)%100,st=F.st[i],v=((h>>>23)&127)/127;
  if(st===MYREG)return u<48?0.15+0.4*v:0;
  return u<(myMode===MYDMD?9:myMode===MYIBM?10:myMode===MYPM?6:myMode===MYNEU?4:1)?0.12+0.42*v:0
}

// ----- how a changed fiber looks -----
let myRimT=0;                    // the mitochondria of the last ragged red fiber looked at: 1 in the rim, less in the network within
function myAngle(F,n,x,y){return atan2(y-F.y[n],x-F.x[n])}
// The mitochondria pile up beneath the membrane in uneven crescents and in strands between the myofibrils.
function myRagged(x,y,px,F,n,s){
  const a=myAngle(F,n,x,y)/TAU+0.5,q=vn1p(a*7,7,1883+n*7),z=vn1p(a*19,19,1884+n*5),d=det(px,0.9,4),thick=0.5+11.5*sstep(0.36,0.92,q)+3.2*(z-0.3),
    rim=aa(thick-s+(2.0*speck(x*0.31+y*0.12,y*0.31-x*0.12)+0.9*speck(x*0.9,y*0.9))*secDetail,px+0.8);
  let net=0.30;
  if(d>0){
    // Strands of uneven width that break off, rather than a closed net.
    voroB(x+3.4*(vnoise(x/3.1,y/3.1,1888)-0.5),y+3.4*(vnoise(x/3.1+9,y/3.1,1888)-0.5),4.7,0.95,1885);
    const f=vnoise(x/4.3,y/4.3,1886),k=vnoise(x/1.1,y/1.1,1889);net=mix(net,0.10+0.92*sstep(0.25+1.5*f,0,vB)*sstep(0.18,0.62,f+0.35*(k-0.3)),d)}
  return myRimT=mx(rim*(1-0.42*d*sstep(0.035,0.005,abs(vn1p(a*13,13,1887+n)-0.5))),mn(0.60,net))
}
// Rimmed vacuoles. Returns 1 inside a vacuole; myRimV is the granular rim round it, and myClot a dense inclusion beside one.
let myRimV=0,myClot=0;
function myVacuole(x,y,px,F,n){
  const m=1+((F.v[n]*97)|0)%3,r0=mn(F.r[n],38);let open=0;myRimV=0;myClot=0;
  for(let k=0;k<m;k++){
    const h=hi(n*4+k,(F.v[n]*1e4)|0,1887),a=(h&255)/255*TAU,d=r0*(0.12+0.46*((h>>>8)&255)/255),u=x-F.x[n]-d*cos(a),v=y-F.y[n]-d*sin(a),q=atan2(v,u),
      R=r0*(0.13+0.12*((h>>>16)&255)/255)*(1+0.30*sin(2*q+(h>>>24)/20)+0.16*sin(5*q+k)),e=R-hyp(u,v*(1.25-0.4*(h>>>24)/255));
    if(e<-5)continue;
    open=mx(open,aa(e,px+0.4));
    const g=0.45+0.95*sstep(0.36,0.70,vnoise(x/1.5,y/1.5,1888));
    myRimV=mx(myRimV,aa(2.1-abs(e+0.9)+0.9*speck(x*0.9,y*0.9)*secDetail,px+0.5)*mix(0.8,g,det(px,0.5,2.2)));
    const du=u-1.55*R*cos(a+2.1),dv=v-1.55*R*sin(a+2.1);
    if(k===0)myClot=aa(2.7+1.4*F.v[n]-hyp(du,dv*1.2),px+0.4)
  }
  return open
}
// A target fiber has a pale core, a dense ring round it, and normal sarcoplasm outside. Returns -1 to 0 in the core and up to 1 in the ring.
function myTarget(x,y,px,F,n){
  const q=hyp(x-F.x[n]-3*F.v[n],y-F.y[n]+2)/F.r[n]*(1+0.10*sin(3*myAngle(F,n,x,y)+9*F.v[n]));
  return q<0.27?-sstep(0.29,0.23,q):sstep(0.56,0.42,q)*sstep(0.25,0.33,q)
}
function myChanged(x,y,px,F,n,s){
  const st=F.st[n],d=det(px,1,6),v=F.v[n];
  if(st===MYNEC){
    // Early necrosis: glassy and dense in some fibers, pale and smudged in others.
    const m=vnoise(x/13,y/13,1889)-0.5,cr=sstep(0.055,0.015,abs(vnoise(x/17,y/17,1890)-0.5));
    if(v<0.45){myE=1.15+0.24*m-0.30*cr*d*sstep(0.45,0.60,vnoise(x/31,y/31,1923));myH=0.02}else{myE=0.50+0.42*m*d+0.10*speck(x*0.2,y*0.2)*secDetail;myH=0.035}
    gLab='Necrotic muscle fiber'}
  else if(st===MYPHA){myE=0.33+0.30*(vnoise(x/6,y/6,1891)-0.5)*d;myH=0.045;gLab='Necrotic fiber with macrophages'}
  else if(st===MYREG){myE=0.63+0.20*(vnoise(x/2.4,y/2.4,1892)-0.5)*d;myH=0.135+0.12*(vnoise(x/3.1,y/3.1,1893)-0.5)*d;gLab='Regenerating muscle fiber'}
  else if(st===MYINV)gLab='Invaded muscle fiber';
  else if(st===MYRRF){
    const r=myRagged(x,y,px,F,n,s);myE=0.88-0.12*r;myH+=0.03+0.50*r*r+0.10*r;
    gLab=r>0.75&&px<2?'Subsarcolemmal mitochondria':'Ragged red fiber'}
  else if(st===MYVAC){
    const o=myVacuole(x,y,px,F,n);myE=mix(myE+0.45*myClot,0.06,o);myH=mix(myH+0.02,0.01,o)+0.80*myRimV*(1-0.5*o);
    gLab=o>0.5&&px<3?'Rimmed vacuole':'Fiber with rimmed vacuoles'}
  else if(st===MYCOX)gLab='COX-deficient fiber';
  else if(st===MYREV)gLab='Revertant fiber';
  else if(st===MYHYP){myE=1.27+0.03*speck(x*0.1,y*0.1)*secDetail;myH=0.018;gLab='Hypercontracted fiber'}
  else if(st===MYANG){myE=1.0;myH=0.055;gLab='Angular atrophic fiber'}
  else if(st===MYCLU){myE=0.62;myH=0.09;gLab='Nuclear clump'}
  else if(st===MYTGT){const t=myTarget(x,y,px,F,n);myE+=t<0?0.20*t:0.09*t;gLab=t<-0.5?'Core of a target fiber':'Target fiber'}
  else if(st===MYPFA){myE=0.81+0.14*(vnoise(x/2.6,y/2.6,1894)-0.5)*d;myH=0.075+0.05*v;gLab='Perifascicular atrophic fiber'}
  else if(st===MYHOLE){
    const u=0.86*x+0.5*y,z=0.86*y-0.5*x,o=aa(26*(0.62*vnoise(u/14+n,z/14,1895)+0.38*vnoise(z/6.5,u/6.5,1924)-0.56),px+0.3)*sstep(1.5,4,s);myE=mix(myE,0.10,o);gLab=o>0.5?'Punched-out vacuole':'Muscle fiber'}
  else if(st===MYFAT){const c=line(s-0.45,0.45,px<12?px:12);myE=0.03+0.78*c;myH=0.006;gLab='Adipocyte'}
}
// Loose or scarred endomysium.
function myScar(x,y,px,F,n,s,g){
  const f=myFibrosis(x,y),w=0.30*sstep(0.01,0.12,myHere);myFib=f;if(!f&&!w)return;
  const d=det(px,2,14),q=d?fibTex(x,y)-0.5:0,cut=d?0.55*ftGap:0;
  myE=mix(0.17,0.50*(1+d*0.70*q)*(1-d*cut),mx(f,w));myH=mix(0.004,FIBH,f);
  if(px<5&&f>0.08){
    // Whether a fibroblast stands here is asked of its middle, so that none is cut.
    voro(x,y,21,0.9,1898);const dx=vDx,dy=vDy,k=vF<7.5?0.42*myFibrosis(x-dx,y-dy):0;
    if(k>0.063&&h2(vI,vJ,1899)<k&&cellInr(vI,vJ,21,0.9,1898)>5.6){
      const l=unitOnce(vI,vJ,1898,x-dx,y-dy,myLane);if(l>-9)myH+=nucl(dx,dy,5.4,1.15,cos(l),sin(l),px,1.85,0.2)*det(px,2,5)}}
}
// The direction of the space between fibers at the middle of a fibroblast, or -10 where it would touch one.
function myLane(x,y){
  const k=myC,w=myK,at=(X,Y)=>{const g=myInside(X,Y);if(g<0)return 1;const F=myFibers(myC),s=myAt(F,X,Y,g);if(myN<0)return 1;return myK>=0&&hyp(X-F.cap[myK],Y-F.cap[myK+1])<F.cap[myK+2]+1.3?1:s},p=at(x,y);
  const a=atan2(at(x+1.5,y)-p,p-at(x,y+1.5)),u=5.6*cos(a),v=5.6*sin(a),ok=p<-1.7&&at(x+u,y+v)<-0.5&&at(x-u,y-v)<-0.5&&at(x+u/2+0.2*v,y+v/2-0.2*u)<-0.3&&at(x+u/2-0.2*v,y+v/2+0.2*u)<-0.3&&at(x-u/2+0.2*v,y-v/2-0.2*u)<-0.3&&at(x-u/2-0.2*v,y-v/2+0.2*u)<-0.3;
  myC=k;myK=w;return ok?a:-10
}

// ----- cells of the infiltrate -----
// Sites of a lattice, each settled once: whether a cell comes there, what it is, and where it has room. One that lies too near a membrane moves off
// it. Of two that would overlap, one yields.
const MYQ=6.5,MYQN=4096,MYQW=10;
let myQ=null,myRoom=0,myPlace=0;     // what a point lies in: 1 the space between fibers, 2 a dying fiber, 3 perimysium
function mySpace(x,y){
  const g=myInside(x,y);let r;
  if(g<0){
    myPlace=3;r=mn(-g+2.6,myDeep-1);const O=myC.obj;
    for(let k=0;k<O.length;k++)r=mn(r,hyp(x-O[k].x,y-O[k].y)-O[k].R-0.4);
    return myRoom=r}
  const F=myFibers(myC),s=myAt(F,x,y,g),n=myN,K=F.cap;if(n<0){myPlace=1;return myRoom=-1}
  if(s>0){myPlace=2;return myRoom=F.st[n]===MYPHA?s+0.4:-1}
  myPlace=1;r=-s+0.5;
  for(let k=F.ca[n],e=F.ca[n+1];k<e;k+=4)r=mn(r,hyp(x-K[k],y-K[k+1])-K[k+2]-0.2);
  return myRoom=r
}
function myRaw(i,j){
  const k=((i*13+j*211)&(MYQN-1))*MYQW,T=myQ;
  if(T[k]===i&&T[k+1]===j&&T[k+2]===cellAge)return k;
  T[k]=i;T[k+1]=j;T[k+2]=cellAge;T[k+3]=0;T[k+8]=-1;
  const h=hi(i,j,1911);let x=(i+0.5+((h&65535)/65536-0.5)*0.75)*MYQ,y=(j+0.5+((h>>>16)/65536-0.5)*0.75)*MYQ;
  const c=myC,cp=myK,q=myLoad(x,y),z=h2(i,j,1912);
  let r=mySpace(x,y);
  if(r>-4&&(q>0.02||myPlace===2)){
    const big=myPlace===2||z>0.84,want=big?4.4+1.0*h2(i,j,1913):3.25+0.55*h2(i,j,1913),was=myPlace;
    for(let m=0;m<3&&r<want;m++){
      const a=(mySpace(x+0.8,y)-r)/0.8,b=(mySpace(x,y+0.8)-r)/0.8,l=hyp(a,b);if(l<0.2)break;
      const d=mn(3.2,want-r+0.15);x+=d*a/l;y+=d*b/l;r=mySpace(x,y)}
    // One in a dying fiber lies within its outline all round.
    for(let a=0;a<8&&was===2&&myPlace===2;a++)mySpace(x+0.95*mn(want,r)*cos(a*PI/4),y+0.95*mn(want,r)*sin(a*PI/4));
    const full=was===2?0.92:myCrowd(x,y,q);
    if(r>2.75&&myPlace===was&&h2(i,j,1914)<full&&(was===2||mn(mn(myLoad(x+4,y),myLoad(x-4,y)),mn(myLoad(x,y+4),myLoad(x,y-4)))>0.02)){T[k+3]=big&&r>4?2:1;T[k+4]=x;T[k+5]=y;T[k+6]=mn(want,r);T[k+7]=h2(i,j,1915);T[k+9]=myPlace}}
  myC=c;myK=cp;return k
}
// The share of the sites that hold a cell: nearly all where a fiber is being invaded, fewer towards the rim of a focus.
function myCrowd(x,y,q){return myMode===MYDM?0.95*q:0.25*q+0.75*q*q}
function mySeat(i,j){
  const k=myRaw(i,j),T=myQ;if(!T[k+3])return -1;
  if(T[k+8]<0){
    const x=T[k+4],y=T[k+5],r=T[k+6],me=hi(i,j,1916);let ok=1;
    for(let b=-2;b<=2&&ok;b++)for(let a=-2;a<=2;a++){
      if(!a&&!b||hi(i+a,j+b,1916)<me)continue;
      const m=myRaw(i+a,j+b);if(T[m+3]&&hyp(T[m+4]-x,T[m+5]-y)<0.80*(T[m+6]+r)){ok=0;break}}
    if(T[k]!==i||T[k+1]!==j)return -1;
    T[k+8]=ok}
  return T[k+8]?k:-1
}
let myKind=0;
function myGuests(x,y,px){
  const here=gLab,cp=myK;if(!myQ)myQ=new Float64Array(MYQN*MYQW).fill(-1e9);
  const ix=floor(x/MYQ),iy=floor(y/MYQ),w=det(px,4,12);let best=0,at=-1,bd=0;
  for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++){
    const k=mySeat(ix+a,iy+b);if(k<0)continue;
    const d=myQ[k+6]-hyp(x-myQ[k+4],y-myQ[k+5]),c=aa(d,px);if(c>best||at<0&&d>-2.2){best=mx(best,c);at=k;bd=d}}
  myK=cp;gLab=here;
  if(at<0)return;
  const T=myQ,dx=x-T[at+4],dy=y-T[at+5],r=T[at+6],h=T[at+7],big=T[at+3]===2,a=h*TAU,ca=cos(a),sa=sin(a);
  if(best>0){
    let e,z;
    if(big){
      // Macrophage: foamy cytoplasm, a pale oval or folded nucleus to one side.
      const u=dx*ca+dy*sa,v=dy*ca-dx*sa,f=vnoise(x/1.5,y/1.5,1917);
      z=nucl(u-0.20*r,v-0.05*u*u*(h>0.5?1:-1),0.62*r,0.44*r,cos(1.4),sin(1.4),px,1.65,0.45);e=0.27+0.26*(f-0.5)*det(px,0.8,3);
      myE=mix(myE,e*(1-0.5*c01(z)),best*w);myH=mix(myH,0.085+z,best*w)
    }else{
      z=nucl(dx-0.35*ca,dy-0.35*sa,r-0.72,(r-0.72)*(0.86+0.12*h),ca,sa,px,2.15,0.10);
      myE=mix(myE,0.24*(1-0.6*c01(z)),best*w);myH=mix(myH,0.03+z,best*w)}
    myZ*=1-best*w;myM*=1-best*w;
    if(best>0.5&&px<2.5)gLab=big?'Macrophage':T[at+9]===3?'Perivascular lymphocyte':'Endomysial lymphocyte'
  }
  if(myStain>4)myGuestStain(px,bd,big,h,w,T[at+9])
}

// ----- the perimysium -----
// Returns true if it has drawn the point.
function myLoose(x,y,px,g,top){
  const q=myLoad(x,y),dm=myMode===MYDM,fat=myMode===MYDMD||myMode===MYIBM;
  if(!dm&&!fat&&q<=0)return false;
  const amt=0.50+0.20*top+(dm?0:0.10*myFibrosis(x,y)),e=oE,h=oH;
  myOpen=dm?(1-top)*(0.35+0.65*sstep(0.30,0.65,vnoise(x/140,y/140,1918))):0;    // edema draws the collagen apart
  mySheath(x,y,px,amt*(1-0.16*myOpen),g);myOpen=0;myE=oE-e;myH=oH-h;myM=myZ=0;oE=e;oH=h;
  if(q>0.02&&px<12)myGuests(x,y,px);
  else if(q>0.02){myH+=0.42*q;myE*=1-0.4*q}
  mySettle(1);return true
}
