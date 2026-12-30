// ===== between the myofibrils, under the electron microscope =====
// Myofibrils cut across are the cells of a shaken lattice. Whatever lies between them belongs to a corner where three meet or to a border between two, and
// every cell that touches the corner or border reads the same numbers for it in the same frame. So mitochondria, tubules and granules are drawn whole, from
// whichever side a point looks at them. Lengths are in um.
const MNS=4096,MNX=10;             // cells kept, 128 by 32 (a tile is drawn row by row and needs few rows at a time), and the most sides of one
const MNSOFT=0.075;                // over this length the corners of a myofibril are rounded
const MNK=24;                      // how sharply two parts of a mitochondrion meet, per um
let mnT=null;                      // the store, made when a view first needs it
function mnStore(){
  const n=MNS*MNX,f=()=>new Float32Array(n);
  return mnT={I:new Int32Array(MNS).fill(1<<30),J:new Int32Array(MNS),n:new Uint8Array(MNS),px:new Float64Array(MNS),py:new Float64Array(MNS),
    // for each side: the corner where it begins, the cell across it, its length and direction, how far it bows inwards, and whether this cell comes first
    x:new Float64Array(n),y:new Float64Array(n),a:new Int32Array(n),b:new Int32Array(n),l:f(),u:f(),v:f(),arc:f(),lead:new Uint8Array(n),id:new Int32Array(n),
    age:new Int32Array(MNS).fill(-1),fine:new Uint8Array(MNS),any:new Uint8Array(MNS),
    // for each corner: the radius of the mitochondrion there (0: none), its middle, and a number of its own
    R:f(),X:new Float64Array(n),Y:new Float64Array(n),h:new Int32Array(n),
    // for each side: how far a mitochondrion reaches along it from either end and how thick it is there; one that stands alone (middle, half its length, thickness)
    r0:f(),w0:f(),r1:f(),w1:f(),oc:f(),oh:f(),ow:f(),
    // half the space between the myofibrils; a T tubule (1) or cistern (2) and where it begins and ends; which tubules of the reticulum fit
    half:f(),kind:new Uint8Array(n),t0:f(),t1:f(),cut:f(),tub:new Int32Array(n),knot:new Uint8Array(n)}
}
// The cell (i,j) as a polygon: a square cut back along the middle line to each neighbor. Returns its place in the store.
const MNQ=[1,0,-1,0,0,1,0,-1,1,1,-1,1,1,-1,-1,-1,2,0,-2,0,0,2,0,-2,2,1,2,-1,-2,1,-2,-1,1,2,-1,2,1,-2,-1,-2,2,2,-2,2,2,-2,-2,-2];
const mnP0=new Float64Array(48),mnP1=new Float64Array(48),mnO0=new Int32Array(48),mnO1=new Int32Array(48);
function mnCell(i,j){
  const T=mnT||mnStore(),k=(i&127)|(j&31)<<7;if(T.I[k]===i&&T.J[k]===j)return k;
  meMid(i,j,MEF,0.80,3093);const ax=meX,ay=meY;
  let P=mnP0,O=mnO0,Q=mnP1,N=mnO1,n=4,far=3.2;
  P[0]=P[6]=ax-2.2;P[2]=P[4]=ax+2.2;P[1]=P[3]=ay-2.2;P[5]=P[7]=ay+2.2;for(let c=0;c<8;c++)O[c]=c&1?j:i;
  for(let e=0;e<48;e+=2){
    const bi=i+MNQ[e],bj=j+MNQ[e+1];meMid(bi,bj,MEF,0.80,3093);
    const dx=meX-ax,dy=meY-ay,l=hyp(dx,dy),ux=dx/l,uy=dy/l,q=l/2;if(q>=far)continue;
    let m=0,f=0;
    for(let c=0;c<n;c++){
      const d=c+1<n?c+1:0,x0=P[2*c],y0=P[2*c+1],x1=P[2*d],y1=P[2*d+1],s=(x0-ax)*ux+(y0-ay)*uy-q,t=(x1-ax)*ux+(y1-ay)*uy-q;
      if(s<=0){Q[2*m]=x0;Q[2*m+1]=y0;N[2*m]=O[2*c];N[2*m+1]=O[2*c+1];m++;f=mx(f,hyp(x0-ax,y0-ay));if(t<=0)continue}
      else if(t>0)continue;
      const r=s/(s-t),x=x0+r*(x1-x0),y=y0+r*(y1-y0);Q[2*m]=x;Q[2*m+1]=y;f=mx(f,hyp(x-ax,y-ay));
      if(s<=0){N[2*m]=bi;N[2*m+1]=bj}else{N[2*m]=O[2*c];N[2*m+1]=O[2*c+1]}
      m++}
    let A=P;P=Q;Q=A;A=O;O=N;N=A;n=m;far=f}
  n=mn(n,MNX);T.I[k]=i;T.J[k]=j;T.n[k]=n;T.px[k]=ax;T.py[k]=ay;T.age[k]=-1;
  for(let c=0,p=k*MNX;c<n;c++,p++){
    const d=c+1<n?c+1:0,x=P[2*c],y=P[2*c+1],dx=P[2*d]-x,dy=P[2*d+1]-y,l=hyp(dx,dy)+1e-9,a=O[2*c],b=O[2*c+1],lead=i<a||i===a&&j<b,h=mnPair(i,j,a,b);
    T.x[p]=x;T.y[p]=y;T.a[p]=a;T.b[p]=b;T.l[p]=l;T.u[p]=dx/l;T.v[p]=dy/l;T.lead[p]=lead?1:0;T.id[p]=h;T.arc[p]=(lead?1:-1)*l*0.22*(h2(h,1,3110)-0.5)}
  return k
}
// A number for the border between two cells, and for a corner, the same from each of them
function mnPair(i,j,a,b){return (hi(i,j,3111)+hi(a,b,3111))|0}
// How far a point lies inside each side of the cell k (mnD), and how far along it from the corner where it begins (mnA)
const mnD=new Float64Array(MNX),mnA=new Float64Array(MNX);
let mnSide=0,mnB=0;                 // the nearest side, and how far inside it
function mnSides(k,x,y){
  const T=mnT,n=T.n[k];mnB=1e9;
  for(let c=0,p=k*MNX;c<n;c++,p++){
    const dx=x-T.x[p],dy=y-T.y[p],u=T.u[p],v=T.v[p],l=T.l[p],s=dx*u+dy*v;let d=dy*u-dx*v;
    if(s>0&&s<l)d-=T.arc[p]*4*s*(l-s)/(l*l);
    mnA[c]=s;mnD[c]=d;if(d<mnB){mnB=d;mnSide=c}}
}
// How far it is from there to the nearest cell that holds a myofibril of the fiber n
function mnNext(n,k){
  const T=mnT;let d=9;
  for(let c=0,m=T.n[k],p=k*MNX;c<m;c++){if(mnD[c]>=d||meHas(T.a[p+c],T.b[p+c])!==n+2)continue;const s=mnA[c],l=T.l[p+c];d=mn(d,s<0?hyp(s,mnD[c]):s>l?hyp(s-l,mnD[c]):mnD[c])}
  return d
}
// The cell to which a point belongs. The sides are bowed, so it can lie past the straight line that voro goes by.
function mnAt(x,y){
  voro(x,y,MEF,0.80,3093);let k=mnCell(vI,vJ);mnSides(k,x,y);
  for(let hop=0;hop<2&&mnB<0;hop++){const p=k*MNX+mnSide;k=mnCell(mnT.a[p],mnT.b[p]);mnSides(k,x,y)}
  return k
}
// um inside the outline of the myofibril, whose corners are round and which leaves half the space (mnHalf) to its neighbor
let mnHalf=0.03;
function mnInner(k){
  const T=mnT,n=T.n[k];let s=0,h=0;
  for(let c=0,p=k*MNX;c<n;c++,p++){const d=mnD[c]/MNSOFT;if(d<3){const w=exp(-d)-0.049787;s+=w;h+=w*T.half[p]}}
  mnHalf=s>0?h/s:0.03;return (s>0?mn(mnB,-Math.log(s*1.052396)*MNSOFT):mnB)-mnHalf
}
// ----- what stands at the corners and along the sides -----
// Whether there is room for something of radius r in the fiber n at (x,y): away from its membrane, its nuclei and any vacuole
function mnRoom(F,n,x,y,r){
  return myAside(()=>{
    const g=myInside(x,y);if(g<0)return false;
    if(myFibers(myC)!==F||myAt(F,x,y,g)<r+0.16||myN!==n||meNucleus(F,n,x,y)<r+0.13)return false;
    if(F.st[n]===MYVAC)for(let a=0;a<5;a++){const q=a?r+0.10:0,o=myVacuole(x+q*cos(a*1.5708),y+q*sin(a*1.5708),0.1,F,n);if(mx(o,mx(myRimV,myClot))>0.12)return false}
    return true})
}
function mnFind(k,a,b){const T=mnT,n=T.n[k],p=k*MNX;for(let c=0;c<n;c++)if(T.a[p+c]===a&&T.b[p+c]===b)return p+c;return -1}
function mnLen(i,j,a,b){const p=mnFind(mnCell(i,j),a,b);return p<0?9:mnT.l[p]}
// The corner c of the cell k. Two corners that nearly touch share what stands there. Leaves its middle, how much room it has and its number.
let mnCx=0,mnCy=0,mnCr=0,mnCh=0;
const mnG=new Int32Array(8);
function mnCorner(F,n,k,c){
  const T=mnT,m=T.n[k],p=k*MNX,q=p+c,o=p+(c?c-1:m-1),i=T.I[k],j=T.J[k],a=T.a[q],b=T.b[q],e=T.a[o],f=T.b[o],x=T.x[q],y=T.y[q];
  mnCr=0;if(meHas(a,b)!==n+2||meHas(e,f)!==n+2)return;
  mnCx=x;mnCy=y;let w=3;mnG[0]=i;mnG[1]=j;mnG[2]=a;mnG[3]=b;mnG[4]=e;mnG[5]=f;
  // the shortest of its three sides, between the cells (s,t) and (u,v)
  const l0=T.l[q],l1=T.l[o],l2=mnLen(a,b,e,f),l=mn(l0,mn(l1,l2));
  if(l<0.30){
    const s=l===l2?a:i,t=l===l2?b:j,u=l===l0?a:e,v=l===l0?b:f,z=mnFind(mnCell(s,t),u,v);
    if(z>=0){
      const K=mnCell(s,t),N=T.n[K],P=K*MNX,C=z-P,D=P+(C+1<N?C+1:0),near=hyp(T.x[z]-x,T.y[z]-y)<hyp(T.x[D]-x,T.y[D]-y),g=near?D:P+(C?C-1:N-1),d0=T.a[g],d1=T.b[g];   // (the cell at its other end)
      if(meHas(d0,d1)===n+2&&l<=mnLen(s,t,d0,d1)&&l<=mnLen(u,v,d0,d1)){mnCx=(T.x[z]+T.x[D])/2;mnCy=(T.y[z]+T.y[D])/2;mnG[6]=d0;mnG[7]=d1;w=4}}}
  let h=0;mnCr=9;
  for(let d=0;d<w;d++)h=(h+hi(mnG[2*d],mnG[2*d+1],3112))|0;
  mnCh=h;
  // It must stay clear of every side that does not lead to it.
  for(let d=0;d<w;d++){
    const K=mnCell(mnG[2*d],mnG[2*d+1]),N=T.n[K];
    for(let r=0,P=K*MNX;r<N;r++,P++){
      let own=false;for(let g=0;g<w;g++)own=own||T.a[P]===mnG[2*g]&&T.b[P]===mnG[2*g+1];
      if(!own)mnCr=mn(mnCr,(mnCy-T.y[P])*T.u[P]-(mnCx-T.x[P])*T.v[P]-abs(T.arc[P]))}}
}
// Mitochondria lie beside the Z disc, more of them in slow fibers. Where three myofibrils meet they are widest. Between two they narrow to a neck, or end.
const MNMANY=[0.80,0.66,0.42];
function mnShare(F,n,x,y,z){return (MNMANY[F.t[n]]+0.9*(vnoise(x/2.3,y/2.3,3096)-0.5))*sstep(0.50,0.36,z)}
// Which part of a triad runs along the side p: 1 the T tubule at the ends of the thick filaments, 2 a cistern on either side of it
function mnTriad(F,n,p){
  const T=mnT,x=T.x[p]+T.u[p]*T.l[p]/2,y=T.y[p]+T.v[p]*T.l[p]/2,d=abs(meLevel(F,n,x,y,0)-MEI);
  return d<0.026?1:d<0.095&&h2(T.id[p],3,3113)<0.90?2:0
}
function mnBuild(F,n,k){
  const T=mnT,m=T.n[k],p=k*MNX,i=T.I[k],j=T.J[k];let any=0;
  for(let c=0;c<m;c++){
    const q=p+c;T.R[q]=0;T.X[q]=T.x[q];T.Y[q]=T.y[q];T.h[q]=0;
    const z=meLevel(F,n,T.x[q],T.y[q],0);if(z>0.60)continue;
    mnCorner(F,n,k,c);if(!mnCr)continue;
    const x=mnCx,y=mnCy,h=mnCh,s=mnShare(F,n,x,y,meLevel(F,n,x,y,0)),r=mn((0.145+0.140*h2(h,2,3114))*(0.75+0.25*sstep(0.45,0.25,z)),mnCr-0.095);
    if(h2(h,1,3114)<s&&r>0.095&&mnRoom(F,n,x,y,r)){T.R[q]=r;T.X[q]=x;T.Y[q]=y;T.h[q]=h;any=1}}
  for(let c=0;c<m;c++){
    const q=p+c,o=p+(c+1<m?c+1:0),l=T.l[q],h=T.id[q],lead=T.lead[q]===1;
    const x=T.x[q]+T.u[q]*l/2,y=T.y[q]+T.v[q]*l/2,z=meLevel(F,n,x,y,0);
    T.r0[q]=T.w0[q]=T.r1[q]=T.w1[q]=T.ow[q]=0;T.kind[q]=0;T.half[q]=0.028+0.006*h2(h,9,3113)+(0.012+0.030*h2(h,11,3113))*sstep(0.62,0.40,z);   // (wider beside the I band)
    if(meHas(T.a[q],T.b[q])!==n+2)continue;
    const R0=T.R[q],R1=T.R[o],one=R0>0&&T.h[q]===T.h[o];
    if(!one&&z<0.60&&(R0||R1||l>0.45)){
      const s=mnShare(F,n,x,y,z),t=0.044+0.052*h2(h,4,3113)**2,way=h2(h,5,3113),free=(R0||R1||h2(h,1,3113)<0.16*s)&&mnRoom(F,n,x,y,0.08);
      if(R0&&R1&&way<0.62&&free){T.r0[q]=l;T.w0[q]=t}                                                             // a neck joins two of them
      else if(R0||R1){
        // from each end a tail, or only a blunt corner. e: 0 for the end that comes first by number
        for(let e=0;e<2;e++){
          const at0=lead===(e===0),R=at0?R0:R1;if(!R)continue;
          const g=h2(h,6+e,3113),tail=free&&way>=0.62-0.40*(R0&&R1?0:1)&&g<0.50,wide=tail?t*(1.05+0.6*g):R*(0.52+0.12*g),
            to=tail?R+(0.10+0.75*h2(h,8+e,3113))*mx(0,l-(R0&&R1?R0+R1+0.12:R+0.16)):R*(0.62+0.34*h2(h,8+e,3113));
          if(at0){T.r0[q]=to;T.w0[q]=wide}else{T.r1[q]=to;T.w1[q]=wide}}}
      else if(free){const g=h2(h,6,3113)-0.5,w=0.060+0.045*h2(h,7,3113);T.ow[q]=w;T.oh[q]=mn(0.03+0.16*h2(h,8,3113),l/2-w-0.12);T.oc[q]=l/2+(lead?1:-1)*g*0.3*(l-2*(w+T.oh[q]+0.08));any=1}}
    // the triads
    const v=mnTriad(F,n,q);if(!v)continue;
    let a=R0?R0+0.09:0.066,b=l-(R1?R1+0.09:0.066);
    if(v===1){if(!R0&&mnGoesOn(F,n,k,c,q))a=0;if(!R1&&mnGoesOn(F,n,k,c+1<m?c+1:0,q))b=l}
    if(b-a<0.05||T.ow[q]||T.w0[q]&&T.r0[q]>R0||T.w1[q]&&T.r1[q]>R1)continue;
    T.kind[q]=v;T.t0[q]=a;T.t1[q]=b;T.half[q]=mx(T.half[q],v===1?0.034:0.047);
    const g=0.40+0.20*h2(h,10,3113);T.cut[q]=v===2&&l>0.62?(lead?g:1-g)*l:0}
  T.any[k]=any;T.age[k]=cellAge;T.fine[k]=0
}
// Whether the T tubule of the side q runs on past the corner c of the cell k, into one of the two others there
function mnGoesOn(F,n,k,c,q){
  const T=mnT,m=T.n[k],p=k*MNX,s=p+c,o=p+(c?c-1:m-1),r=q===s?o:s;
  if(meHas(T.a[r],T.b[r])!==n+2)return false;
  if(T.l[r]>0.14&&mnTriad(F,n,r)===1)return true;
  const z=mnFind(mnCell(T.a[s],T.b[s]),T.a[o],T.b[o]);return z>=0&&T.l[z]>0.14&&mnTriad(F,n,z)===1
}
// um inside a mitochondrion between the myofibrils, for the point that mnSides has looked at. mnGx, mnGy: the way deeper into it.
let mnGx=0,mnGy=0;
function mnMito(k,x,y){
  const T=mnT;mnGx=mnGy=0;if(!T.any[k]||mnB>0.46)return -9;
  const n=T.n[k],p=k*MNX;let S=0,gx=0,gy=0,last=0;
  for(let c=0;c<n;c++){
    const q=p+c,R=T.R[q],u=T.u[q],v=T.v[q],s=mnA[c],d=mnD[c],l=T.l[q];
    if(R>0&&(T.h[q]!==last||T.h[q]!==T.h[p+(c?c-1:n-1)])&&!(c===n-1&&n>1&&T.R[p]>0&&T.h[p]===T.h[q])){
      const dx=x-T.X[q],dy=y-T.Y[q],r=hyp(dx,dy)+1e-9;if(r<R+0.25){const e=exp(MNK*(R-r));S+=e;gx-=e*dx/r;gy-=e*dy/r}}
    last=T.h[q];
    if(d>0.40)continue;
    for(let e=0;e<3;e++){
      const w=e===0?T.w0[q]:e===1?T.w1[q]:T.ow[q];if(!w)continue;
      const full=e===0&&T.r0[q]>=l,R1=T.R[p+(c+1<n?c+1:0)],a=e===0?0.5*R:e===1?l-T.r1[q]:T.oc[q]-T.oh[q],b=e===0?full?l-0.5*R1:T.r0[q]:e===1?l-0.5*R1:T.oc[q]+T.oh[q],
        t=s<a?s-a:s>b?s-b:0,r=hyp(t,d)+1e-9;if(r>w+0.25)continue;
      const z=exp(MNK*(w-r));S+=z;gx-=z*(t*u-d*v)/r;gy-=z*(t*v+d*u)/r}}
  if(S<=0)return -9;
  mnGx=gx/S;mnGy=gy/S;const g=mx(0.6,hyp(mnGx,mnGy));mnGx/=g;mnGy/=g;return Math.log(S)/MNK/g
}
// The tubule of the reticulum numbered e along the side q: its middle along the side and off it, half its length and its radius
const MNSTEP=0.150;
let mnTs=0,mnTo=0,mnTh=0,mnTr=0;
function mnTubule(q,e,long){
  const T=mnT,l=T.l[q]-0.09,m=mx(1,floor(l/(long?0.23:MNSTEP))),w=l/m,h=hi(T.id[q],e,3115),a=(h&255)/255,b=(h>>>8&255)/255,c=(h>>>16&255)/255,s=0.045+(e+0.5+0.16*(a-0.5))*w;
  mnTr=0.0145+0.0050*b;mnTh=mx(0,mn((0.004+0.050*c*c)*(long?1.7:1),0.42*w-mnTr-0.006));mnTo=(T.lead[q]?1:-1)*(a*7%1-0.5)*2*mx(0,T.half[q]-mnTr-0.007);mnTs=T.lead[q]?s:T.l[q]-s;return m
}
function mnFine(F,n,k){ // which of them have room
  const T=mnT,m=T.n[k],p=k*MNX;
  for(let c=0;c<m;c++){
    const q=p+c,o=p+(c?c-1:m-1);T.tub[q]=0;T.knot[q]=0;
    if(meHas(T.a[q],T.b[q])!==n+2)continue;
    const l=T.l[q],z=meLevel(F,n,T.x[q]+T.u[q]*l/2,T.y[q]+T.v[q]*l/2,0),long=z>MEH-0.05;
    if(meHas(T.a[o],T.b[o])===n+2&&!T.R[q]&&!(T.kind[q]===1&&T.t0[q]===0)&&!(T.kind[o]===1&&T.t1[o]===T.l[o])){
      // one at the corner itself, unless a T tubule passes there
      const h=(hi(T.I[k],T.J[k],3112)+hi(T.a[q],T.b[q],3112)+hi(T.a[o],T.b[o],3112))|0,z2=mnFind(mnCell(T.a[q],T.b[q]),T.a[o],T.b[o]);
      mnSides(k,T.x[q],T.y[q]);if(h2(h,3,3114)<0.62&&z2>=0&&!(T.kind[q]===0&&T.kind[o]===0&&mnTriad(F,n,z2)===1)&&mnMito(k,T.x[q],T.y[q])<-0.05)T.knot[q]=1+floor(254*h2(h,4,3114))}
    if(T.kind[q]||l<0.17)continue;
    const w=mnTubule(q,0,long);
    for(let e=0;e<w&&e<24;e++){
      mnTubule(q,e,long);if(h2(T.id[q],e,3116)>(z<MEI?0.62:0.88))continue;
      let ok=true;
      for(let g=-1;g<2&&ok;g++){const s=mnTs+g*(mnTh+mnTr),x=T.x[q]+T.u[q]*s,y=T.y[q]+T.v[q]*s;mnSides(k,x,y);ok=mnMito(k,x,y)<-0.018-abs(mnTo)}
      if(ok)T.tub[q]|=1<<e}
    if(long)T.tub[q]|=1<<30}
  T.fine[k]=1
}
// um inside a tubule: 1 T tubule, 2 terminal cistern, 3 reticulum (mnWhat)
let mnWhat=0;
function mnTube(k,x,y){
  const T=mnT,n=T.n[k],p=k*MNX;let best=-9;mnWhat=0;if(mnB>0.09)return best;
  for(let c=0;c<n;c++){
    const q=p+c,d=mnD[c],s=mnA[c],v=T.kind[q];
    if(T.knot[q]){const h=T.knot[q],r=0.0175+0.008*(h/255),e=r-hyp(x-T.x[q]-0.016*sin(h),y-T.y[q]-0.016*cos(h));if(e>best){best=e;mnWhat=3}}
    if(d>0.09)continue;
    if(v===1){const e=0.0145-hyp(d,s<T.t0[q]?T.t0[q]-s:s>T.t1[q]?s-T.t1[q]:0);if(e>best){best=e;mnWhat=1}}
    else if(v===2){
      let a=T.t0[q],b=T.t1[q];const z=T.cut[q];if(z){if(s<z)b=z-0.052;else a=z+0.052}
      const e=0.033-hyp(d,s<a?a-s:s>b?s-b:0);if(e>best){best=e;mnWhat=2}}
    else if(T.tub[q]&&s>0&&s<T.l[q]){
      const long=(T.tub[q]>>>30)===1,m=mnTubule(q,0,long),t=T.lead[q]?s:T.l[q]-s,g=mx(0,mn(m-1,floor((t-0.045)/(T.l[q]-0.09)*m)));
      if(T.tub[q]>>>g&1){mnTubule(q,g,long);const e=mnTr-hyp(d-mnTo,mx(0,abs(s-mnTs)-mnTh));if(e>best){best=e;mnWhat=3}}}}
  return best
}
// ----- the inside of these mitochondria -----
// Each has a stack of cristae of its own, flat folds that cross it or end within it. In a neck the stacks from both ends meet. d: um inside its outline.
function mnCristae(k,x,y,px,d,gx,gy){
  const T=mnT,n=T.n[k],p=k*MNX,c=mnSide,q=p+c,o=p+(c+1<n?c+1:0),l=T.l[q],s=mnA[c],R0=T.R[q],R1=T.R[o],w=det(px,0.012,0.05);
  let D=0.53+0.05*(vnoise(x*31,y*31,3020)-0.5)*det(px,0.01,0.04)+0.05*(vnoise(x*7,y*7,3021)-0.5);
  gLab='Intermyofibrillar mitochondrion';
  if(!w)return D+0.02;
  let X=0,Y=0,h=0,end=9,turn=1;
  if(!R0&&!R1){X=T.x[q]+T.u[q]*T.oc[q];Y=T.y[q]+T.v[q]*T.oc[q];h=T.id[q]}
  else{
    let first=R0>0;if(R0&&R1&&T.h[q]!==T.h[o]){const m=0.5*(R0+l-R1);first=s<m;end=abs(s-m);turn=first?-1:1}
    const e=first?q:o;X=T.X[e];Y=T.Y[e];h=T.h[e]}
  const a=h2(h,5,3114)*PI,ca=cos(a),sa=sin(a),dx=x-X,dy=y-Y,v=dy*ca-dx*sa,P=0.058+0.022*h2(h,6,3114),u=dx*ca+dy*sa+(h2(h,7,3114)-0.5)*0.55*v*v+0.006*sin(v*19+h%7),m=Math.round(u/P),e=u-m*P,z=hi(m,h,3117),f=(z&1023)/1023,
    at=((z>>>10&1023)/1023-0.5)*0.26,gu=gx*ca+gy*sa,gv=gy*ca-gx*sa,in1=d-e*gu,side=f<0.34?0:f<0.67?1:-1,su=T.u[q]*ca+T.v[q]*sa,sv=abs(T.v[q]*ca-T.u[q]*sa),out=end-e*turn*su,
    // it ends round: at its own tip, at the membrane, or short of the other stack
    stop=mx(side?(v-at)*side:-1,mx((0.0285-in1)/mx(0.25,abs(gv)),(0.024-out)/mx(0.25,sv))),r=0.0100-hyp(e,mx(0,stop)),
    // One whose tip would lie at the edge is left out, and one that runs along the edge or beside the other stack fades out of the plane.
    tip=in1+gv*(at-v),show=(side&&gv*side>0.05?sstep(0.030,0.042,tip):1)*mix(sstep(0.022,0.036,in1),1,c01(4*abs(gv)-0.8))*mix(sstep(0.024,0.050,out),1,c01(4*sv-0.8));
  if((z>>>20&15)>0&&r>-0.01)D+=w*show*(0.30*line(abs(r),0.0045,px)-0.22*aa(r-0.002,px));
  if(px<0.03){ // dense granules
    voro(x,y,0.30,0.8,3027);if(h2(vI,vJ,3028)<0.30&&d-vDx*gx-vDy*gy>0.040)D=mix(D,0.88,aa(0.0135-vF,px)*det(px,0.01,0.03))}
  D+=w*(0.34*line(abs(d-0.005),0.0045,px)-0.16*line(abs(d-0.0125),0.0035,px)+0.30*line(abs(d-0.020),0.0042,px));
  return D
}
