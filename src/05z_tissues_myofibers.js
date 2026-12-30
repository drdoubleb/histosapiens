// ===== skeletal muscle cut across, fiber by fiber: a block of vastus lateralis on the transverse slide =====
// Fascicles are the patches of a gently bent tessellation. Perimysium is what their rounded corners and the gaps between them leave free, and
// vessels, nerves and a spindle stand where three of them meet. Inside a fascicle the fibers are a list, built when a tile first needs it: middles
// spread evenly by pushing each other apart, then a cell for each, larger or smaller by its own radius. Everything else takes its place from
// these cells: capillaries at their corners and nuclei along their edge. A case changes the list (myPlan in 08myopathy.js) and shares the rest,
// so the same fascicles, vessels and, where the disease allows it, the same fibers can be compared.
const MYOX=84.7,MYOY=71.35;        // the middle of the section, mm
const MYFP=1190;                 // um from one fascicle to the next
const MYP=71;                    // um from one fiber to the next
const MYR=150;                   // um over which the corners of a fascicle are rounded
let myO=null;                    // the organ, for its outline
let myMode=0;                    // 0 normal; the cases are numbered in 08myopathy.js
// The bend of the tessellation: from the slide to its own plane, and back.
let myU=0,myV=0;
function myBend(x,y){myU=x+215*(vnoise(x/590,y/590,1801)-0.5);myV=y+215*(vnoise(x/590+7.3,y/590+2.1,1802)-0.5)}
function myUnbend(u,v){let x=u,y=v;for(let k=0;k<12;k++){myBend(x,y);x+=u-myU;y+=v-myV}return [x,y]}
// The cell of site p in a list of sites {x, y, r}. edge: [nx, ny, q] of one more border, or null. near: how far to look. Sites with a larger r
// get a larger cell. Returns its corners V, how far the last of them lies, and for each side the site across it, by its place in myQO (-2: the edge,
// -1: none). They stay there until the next call.
const myQQ=new Float64Array(900),myQX=new Float64Array(900),myQY=new Float64Array(900),myQK=new Int32Array(900),myQO=[];
function myPut(o,p,s,n){
  const x=o.x-p.x,y=o.y-p.y;if(o===p||n>=900||x>s||x<-s||y>s||y<-s)return n;
  const d=hyp(x,y)||0.01;myQQ[n]=(d*d+p.r*p.r-o.r*o.r)/(2*d);myQX[n]=x/d;myQY[n]=y/d;myQO[n]=o;return n+1
}
function myCellOf(L,p,near,edge){
  // In a long list sorted into squares, look first at those that a cell of this size can meet, and at all only if the cell came out larger.
  const G=L.grid,z=1.8*p.r+12,reach=0.62*near;let s=G?mn(near,z+sqrt(mx(0,z*z-p.r*p.r+G.R*G.R))):near;
  for(;;){
    let n=0;
    if(G)for(let j=floor((p.y-s)/MYG);j<=floor((p.y+s)/MYG);j++)for(let i=floor((p.x-s)/MYG);i<=floor((p.x+s)/MYG);i++){const Q=G.get(i*8192+j);if(Q)for(let k=0;k<Q.length;k++)n=myPut(Q[k],p,s,n)}
    else for(let k=0;k<L.length;k++)n=myPut(L[k],p,s,n);
    for(let a=0;a<n;a++){const q=myQQ[a];let b=a-1;while(b>=0&&myQQ[myQK[b]]>q){myQK[b+1]=myQK[b];b--}myQK[b+1]=a}
    // Cut a square back along each border in turn, the nearest first. Once one lies beyond every corner, so do the rest.
    let V=[-reach,-reach,reach,-reach,reach,reach,-reach,reach],E=[-1,-1,-1,-1],far=1.5*reach;
    for(let m=edge?-1:0;m<n&&E.length>2;m++){
      const o=m<0?-2:myQK[m],nx=m<0?edge[0]:myQX[o],ny=m<0?edge[1]:myQY[o],q=m<0?edge[2]:myQQ[o],c=E.length;if(m>=0&&q>far)break;
      let cut=false;for(let k=0;k<c&&!cut;k++)cut=V[2*k]*nx+V[2*k+1]*ny>q;
      if(!cut)continue;
      const W=[],H=[];far=0;
      for(let k=0;k<c;k++){
        const j=k+1<c?k+1:0,ax=V[2*k],ay=V[2*k+1],bx=V[2*j],by=V[2*j+1],s=ax*nx+ay*ny-q,t=bx*nx+by*ny-q,r=s/(s-t);
        if(s<=0){
          W.push(ax,ay);H.push(E[k]);far=mx(far,hyp(ax,ay));
          if(t<=0)continue}
        else if(t>0)continue;
        const x=ax+r*(bx-ax),y=ay+r*(by-ay);W.push(x,y);H.push(s<=0?o:E[k]);far=mx(far,hyp(x,y))
      }
      V=W;E=H
    }
    if(s<near&&far+sqrt(mx(0,far*far-p.r*p.r+G.R*G.R))>s){s=near;continue}
    return {V,E}}
}
const MYG=48;
function mySquares(L){
  const G=L.grid=new Map();G.R=0;
  for(const p of L){const k=floor(p.x/MYG)*8192+floor(p.y/MYG),Q=G.get(k);if(Q)Q.push(p);else G.set(k,[p]);G.R=mx(G.R,p.r)}
}
function myCentre(V){let A=0,x=0,y=0;const n=V.length/2;
  for(let k=0;k<n;k++){const j=(k+1)%n,z=V[2*k]*V[2*j+1]-V[2*j]*V[2*k+1];A+=z;x+=z*(V[2*k]+V[2*j]);y+=z*(V[2*k+1]+V[2*j+1])}
  return abs(A)<1e-6?[0,0]:[x/(3*A),y/(3*A)]}
// Lay the fascicles out once, in the plane of the tessellation. Those that lie well within the block are kept, and its outline goes round them, so
// that none is cut. They form bundles, with broader septa between one bundle and the next.
let myAll=null,myFirst=null;
function myLay(){
  const L=[],x0=MYOX*1000,y0=MYOY*1000;
  for(let j=-6;j<=6;j++)for(let i=-7;i<=7;i++){
    const h=hi(i,j,1803),z=hi(i,j,1804);
    L.push({x:x0+(i+0.5*(j&1)+0.60*((h&65535)/65536-0.5))*MYFP,y:y0+(0.866*j+0.60*((h>>>16)/65536-0.5))*MYFP,r:MYFP*(0.40+0.24*(z&1023)/1024),rim:abs(i)===7||abs(j)===6})}
  for(let m=0;m<2;m++){const C=L.map(p=>p.rim?[0,0]:myCentre(myCellOf(L,p,3400,null).V));L.forEach((p,k)=>{p.x+=0.7*C[k][0];p.y+=0.7*C[k][1]})}
  L.forEach((p,k)=>{
    voro(p.x,p.y,3150,0.8,1807);
    p.id=k;p.set=vI*64+vJ;p.keep=!p.rim&&(abs(p.x-x0)/4700)**2.5+(abs(p.y-y0)/3650)**2.5<1});
  for(const p of L){
    const {V,E}=myCellOf(L,p,3400,null),n=E.length,m=myUnbend(p.x,p.y);
    p.V=V;p.N=E.map(k=>k<0?null:myQO[k]);p.s=new Float64Array(4*n);p.mx=m[0];p.my=m[1];p.far=0;p.obj=[];p.fib=[];
    for(let k=0;k<n;k++){
      p.far=mx(p.far,hyp(V[2*k],V[2*k+1]));
      const e=E[k];if(e<0){p.s[4*k+2]=p.s[4*k+3]=1e6;continue}
      const o=myQO[e],h=h2(mn(p.id,o.id),mx(p.id,o.id),1805);
      p.s[4*k]=myQX[e];p.s[4*k+1]=myQY[e];p.s[4*k+2]=myQQ[e];p.s[4*k+3]=p.set!==o.set?27+30*h:7+7*h}
  }
  myAll=L;myFirst=L.find(p=>p.keep)
}
// The fascicle at (x,y): from the last one looked at, step across the side that the point lies beyond until it lies beyond none.
let myC=null,myWhat=null;
let myDeep=0;                    // um from the outline of the block at the point last asked for
function myStep(x,y){
  if(!myAll)myLay();
  myBend(x,y);let c=myC||myFirst;
  for(let m=0;m<40;m++){
    const S=c.s,u=myU-c.x,v=myV-c.y;let w=1e-9,to=-1;
    for(let k=0;k<S.length;k+=4){const q=S[k]*u+S[k+1]*v-S[k+2];if(q>w){w=q;to=k}}
    if(to<0||!c.N[to/4])break;
    c=c.N[to/4]}
  return myC=c
}
// How far (um) a point lies inside the group of fascicles that is kept.
function myUnion(x,y){
  const c=myStep(x,y),S=c.s,u=myU-c.x,v=myV-c.y;let b=1e9;
  for(let k=0;k<S.length;k+=4){const o=c.N[k/4];if(o&&o.keep!==c.keep)b=mn(b,S[k+2]-S[k]*u-S[k+1]*v)}
  return c.keep?b:-b
}
function myRim(y){return 46+165*sstep(-2700,-3450,y-MYOY*1000)}   // the sheath round the block, thickest where the fascia lay on it
function myOutline(){
  const f=(X,Y)=>-(myUnion(X*1000,Y*1000)+myRim(Y*1000)+8)/1000;
  let P=traceF(f,MYOX-6.4,MYOY-5.4,MYOX+6.4,MYOY+5.4,0.06);const n=P.length/2;
  for(let m=0;m<5;m++){const Q=[];for(let k=0;k<n;k++){let x=0,y=0;for(let a=-5;a<=5;a++){const j=(k+a+n)%n;x+=P[2*j];y+=P[2*j+1]}Q.push(x/11,y/11)}P=Q}
  return mkShape(thin(P,0.002),1.2,0.05)
}
// What stands where three fascicles meet. kind: 1 arteriole, 2 nerve, 3 muscle spindle, 4 venule. R: radius; wall: thickness of the wall.
const MYSP=[82.6,70.9];          // the corner nearest to this point (mm) holds the spindle
function myFurnish(){
  let best=1e9,sp=null;const T=new Map();
  for(const c of myAll)c.N.forEach((o,k)=>{
    const n=c.N.length,q=c.N[(k+n-1)%n];if(!o||!q||!(c.keep&&o.keep&&q.keep))return;
    const id=[c.id,o.id,q.id].sort((a,b)=>a-b),key=id[0]*40000+id[1]*200+id[2];
    if(!T.has(key))T.set(key,{p:myUnbend(c.x+c.V[2*k],c.y+c.V[2*k+1]),who:[c,o,q],w:hi(id[0]*200+id[1],id[2],1806),wide:(c.set!==o.set)+(c.set!==q.set)+(o.set!==q.set)})});
  for(const t of T.values()){const d=hyp(t.p[0]/1000-MYSP[0],t.p[1]/1000-MYSP[1]);if(d<best){best=d;sp=t}}
  for(const t of T.values()){
    const [x,y]=t.p,w=t.w,h=(w&1023)/1024,a=((w>>>10)&1023)/1024*TAU,z=((w>>>20)&1023)/1024;
    if(-1000*sdf(myO.sh,x/1000,y/1000)<260)continue;
    const put=(kind,d,g,R,wall)=>{const b={kind,x:x+d*cos(g),y:y+d*sin(g),R,wall,id:w&4095};for(const c of t.who)c.obj.push(b)};
    if(t===sp)put(3,0,0,80,8);
    else if(t.wide&&h<0.62){put(1,44,a,22+9*z,7.4+1.5*z);put(4,47,a+2.15,27+11*z,2.9);if(h<0.42)put(2,49,a+4.2,32+15*z,4.8)}
    else if(h<0.34){put(1,17,a,12+5*z,4.6);put(4,17,a+PI,14+7*z,2.4)}
    else if(h<0.68)put(4,2,a,12+7*z,2.3)
  }
}
// How far (um) a point lies inside its fascicle. dO: um inside the outline of the section. Leaves the fascicle in myC, and in myWhat a vessel, nerve
// or spindle that covers the point.
function myIn(x,y,dO){
  const c=myStep(x,y),S=c.s,u=myU-c.x,v=myV-c.y;let b=1e9,m=1e9;
  myWhat=null;myDeep=dO;
  if(!c.keep){for(let k=0;k<S.length;k+=4)if(c.N[k/4]&&c.N[k/4].keep)b=mn(b,S[k+2]+S[k+3]-S[k]*u-S[k+1]*v);return -b}
  for(let k=0;k<S.length;k+=4){const q=S[k+2]-S[k+3]-S[k]*u-S[k+1]*v;if(q<b){m=b;b=q}else if(q<m)m=q}
  const e=dO-myRim(y);if(e<m){m=e;if(m<b){m=b;b=e}}
  const t=MYR-(m-b);if(t>0)b-=0.25*t*t/MYR;
  // The border wanders, more beside a broad septum, so that no septum has straight or parallel edges.
  if(b<230)b-=15*(vnoise(x/210,y/210,1808)-0.42)+8*(vnoise(x/83,y/83,1809)-0.5);
  for(let k=0;k<c.obj.length;k++){
    const w=c.obj[k],r=hyp(x-w.x,y-w.y)-w.R,q=r-7;
    if(r<0)myWhat=w;
    if(q-b<24){const z=24-abs(b-q);b=mn(b,q)-(z>0?0.25*z*z/24:0)}
  }
  return b
}
function myInside(x,y){return myIn(x,y,-1000*sdf(myO.sh,x/1000,y/1000))}
// Build something that asks about other places, and come back to the point being drawn.
function myAside(build){const c=myC,w=myWhat,d=myDeep,r=build();myC=c;myWhat=w;myDeep=d;return r}
// ----- the fibers of a fascicle -----
// x, y, r: middle and radius. t: type (0 slow, 1 fast and oxidative, 2 fast). st: state, 0 for a healthy fiber. v: a number of its own. soft: how
// far its corners are rounded. lim: the farthest that its outline reaches, 0 for one that is gone. tone: how strongly it answers to interferon.
// pale: how large and pale its nuclei are. bx1, by1, br: the bay that lymphocytes have made in its side. deep: whether a nucleus lies inside it.
// a, ca and na: where its sides (s), capillaries (cap) and nuclei (nuc) begin.
function myFibers(c){return c.fib[myMode]||myBuild(c)}
function myBuild(c){return myAside(()=>myList(c))}
function myList(c){
  let F;const L=myPlan(c,mySpread(c)),n=L.length;
  F=c.fib[myMode]={n,x:new Float64Array(n),y:new Float64Array(n),r:new Float32Array(n),t:new Uint8Array(n),st:new Uint8Array(n),v:new Float32Array(n),
    soft:new Float32Array(n),lim:new Float32Array(n),tone:new Float32Array(n),L,s:null,a:new Int32Array(n+1),cap:null,ca:new Int32Array(n+1),nuc:null,na:new Int32Array(n+1),
    ex:new Float32Array(n),ey:new Float32Array(n),pale:new Float32Array(n),bx1:new Float32Array(n),by1:new Float32Array(n),br:new Float32Array(n),deep:new Uint8Array(n),B:null,Ba:null,bx:0,by:0,bn:0};
  for(let k=0;k<n;k++){const p=L[k];F.x[k]=p.x;F.y[k]=p.y;F.r[k]=p.r;F.t[k]=p.t;F.st[k]=p.st;F.v[k]=p.v;F.soft[k]=p.soft;F.lim[k]=p.lim;F.tone[k]=p.tone;F.pale[k]=p.pale||0}
  if(myMode)myMarkOut(c,F);
  myIndex(c,F);mySides(c,F);myNuclei(c,F);F.L=null;
  return F
}
// Even spacing: a staggered lattice, shaken, in which each fiber then moves to the middle of its own cell.
function mySpread(c){
  const a=h2(c.id,1,1810)*PI/3,ca=cos(a),sa=sin(a),n=Math.ceil((c.far+90)/(0.866*MYP)),L=[];
  for(let j=-n;j<=n;j++)for(let i=-n;i<=n;i++){
    const h=hi(i+97*c.id,j,1811),u=(i+0.5*(j&1)+0.46*((h&65535)/65536-0.5))*MYP,v=(0.866*j+0.46*((h>>>16)/65536-0.5))*MYP,x=c.mx+u*ca-v*sa,y=c.my+u*sa+v*ca;
    if(hyp(u,v)>c.far+90||myInside(x,y)<0.33*MYP||myC!==c)continue;
    const z=hi(i+97*c.id,j,1812),g=(z&1023)/1024+((z>>>10)&1023)/1024-1;      // (-1 to 1, most near 0)
    L.push({x,y,r:0.5*MYP*(1+0.21*g),h:z,t:0,st:0,v:((z>>>20)&1023)/1024,soft:8.5,lim:1e9,tone:0,edge:null})
  }
  myRelax(c,L,4);
  for(const p of L)p.t=myType(p.x,p.y,p.v);
  return L
}
// The straight line that stands for the edge of the fascicle as seen from p.
function myEdge(p){
  const g=myInside(p.x,p.y);if(g>105)return null;
  const gx=myInside(p.x+2,p.y)-g,gy=myInside(p.x,p.y+2)-g,l=hyp(gx,gy)||1;return [-gx/l,-gy/l,g]
}
function myRelax(c,L,rounds){
  for(let m=0;m<rounds;m++){
    mySquares(L);const C=L.map(p=>myCentre(myCellOf(L,p,2.7*MYP,myEdge(p)).V));
    L.forEach((p,k)=>{p.x+=C[k][0];p.y+=C[k][1]})}
  for(let k=L.length-1;k>=0;k--)if(myInside(L[k].x,L[k].y)<0.3*L[k].r||myC!==c)L.splice(k,1)
}
// Slow and fast fibers lie mixed at random. About 45% are slow.
function myType(x,y,v){const h=h2(floor(x*3),floor(y*3),1813);return h<0.45?0:h<0.78?1:2}
const MYS=7;     // numbers kept for a side: normal x and y, distance, bend, the place along it where the bend is centred, half the gap, the fiber across it
const MYGAP=0.95;
function mySides(c,F){
  const n=F.n,S=[],C=[],own=[],L=F.L;
  L.forEach((p,i)=>{p.i=i});mySquares(L);
  for(let i=0;i<n;i++){
    const p=L[i],rim=myEdge(p),{V,E:O}=myCellOf(L,p,2.7*MYP,rim),m=O.length;F.a[i]=S.length;
    if(O.includes(-2)){F.ex[i]=rim[0];F.ey[i]=rim[1]}
    for(let k=0;k<m;k++){
      const w=O[k];if(w<0)continue;
      const q=myQQ[w],nx=myQX[w],ny=myQY[w],o=myQO[w],j=o.i,e=(k+1)%m,ax=V[2*k],ay=V[2*k+1],bx=V[2*e],by=V[2*e+1],l=hyp(bx-ax,by-ay);if(l<0.5)continue;
      const z=hi(mn(i,j),mx(i,j),1815+c.id),bend=0.0050*((z&1023)/1024-0.5)*(i<j?1:-1)+0.021*(p.r-o.r)/(p.r+o.r);
      const half=MYGAP+myGap(c,p.x+(ax+bx)/2,p.y+(ay+by)/2);S.push(nx,ny,q+bend*l*l/12-half,bend,0.5*((ay+by)*nx-(ax+bx)*ny),half,j)
    }
    // A corner belongs to three fibers, or to two at the edge of the fascicle. The first of them, by number, decides what stands there.
    for(let k=0;k<m;k++){
      const f=(k+m-1)%m,A=O[k]>=0?myQO[O[k]].i:O[k]===-2?1e6:-1,B=O[f]>=0?myQO[O[f]].i:O[f]===-2?1e6:-1;
      if(i<A&&i<B&&mn(A,B)<1e6)own.push([p.x+V[2*k],p.y+V[2*k+1],i,mn(A,B),mx(A,B)])}
  }
  F.a[n]=S.length;F.s=Float64Array.from(S);
  // A small fiber that its neighbors leave no room for is gone.
  for(let i=0;i<n;i++)if(myCramped(F,i,3.6))F.lim[i]=0;
  for(let i=0;i<n;i++)C.push([]);
  const Z=[];
  for(let [x,y,i,j,l] of own){
    const h=hi(i*911+j,l,1816+c.id),r=myCapillary(c,x,y,(h&4095)/4096+(l<1e6?0:0.35),((h>>>12)&255)/255);
    if(!r)continue;
    // One at the edge of the fascicle moves in between the fibers until all of it lies there.
    let g=myInside(x,y);
    for(let k=0;k<6&&g<r+2.5;k++){const gx=myInside(x+1,y)-g,gy=myInside(x,y+1)-g,q=hyp(gx,gy)||1,z=r+3.2-g;x+=z*gx/q;y+=z*gy/q;g=myInside(x,y)}
    if(myC!==c||g<r+2||Z.some(q=>hyp(q[0]-x,q[1]-y)<q[2]+r+7))continue;
    Z.push([x,y,r]);
    // It can reach the cell of a fourth fiber. Each of them draws its own part, and leaves room for it.
    const W=new Set([i,j]);if(l<1e6)W.add(l);
    for(let k=0;k<20;k++){const a=k*TAU/20,u=x+(r+4.6)*cos(a),v=y+(r+4.6)*sin(a),q=myFind(F,u,v);if(q<0)continue;W.add(q);myDepth(F,q,u,v,99);if(myOver>=0)W.add(myOver)}
    for(const k of W)C[k].push(x,y,r,h>>>20)
  }
  const K=[];for(let i=0;i<n;i++){F.ca[i]=K.length;for(const v of C[i])K.push(v)}F.ca[n]=K.length;F.cap=Float64Array.from(K)
}
// Whether no point of a small fiber lies as deep as d.
function myCramped(F,i,d){
  if(F.r[i]>=20)return false;
  for(let k=0;k<17;k++){const a=k*TAU/8,r=k<8?0.3*F.r[i]:k<16?0.6*F.r[i]:0,x=F.x[i]+r*cos(a),y=F.y[i]+r*sin(a);if(myDepth(F,i,x,y,myInside(x,y))>d)return false}
  return true
}
// For each square of a grid, the fibers that a point in it may belong to.
const MYB=40;
function myIndex(c,F){
  let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;const n=F.n;
  for(let i=0;i<n;i++){x0=mn(x0,F.x[i]);y0=mn(y0,F.y[i]);x1=mx(x1,F.x[i]);y1=mx(y1,F.y[i])}
  if(!n)x0=y0=x1=y1=0;
  const w=Math.ceil((x1-x0+260)/MYB),h=Math.ceil((y1-y0+260)/MYB),Q=[],A=new Int32Array(w*h+1);F.bx=x0-130;F.by=y0-130;F.bn=w;
  for(let j=0,k=0;j<h;j++)for(let i=0;i<w;i++,k++){
    A[k]=Q.length;
    const cx=F.bx+(i+0.5)*MYB,cy=F.by+(j+0.5)*MYB;let best=1e9;const D=[];
    for(let m=0;m<n;m++){const dx=cx-F.x[m],dy=cy-F.y[m];if(dx>160||dx<-160||dy>160||dy<-160)continue;const d=hyp(dx,dy),p=d*d-F.r[m]*F.r[m];D.push([p,m,d]);if(p<best)best=p}
    // Within the square, the difference between two power distances changes by at most twice the distance moved times that between the middles.
    let own=-1,bd=0;for(const [p,m,d] of D)if(p===best){own=m;bd=d}
    for(const [p,m,d] of D)if(m===own||p-best<=2*0.7072*MYB*hyp(F.x[m]-F.x[own],F.y[m]-F.y[own]))Q.push(m)
  }
  A[w*h]=Q.length;F.B=Uint16Array.from(Q);F.Ba=A
}
function myFind(F,x,y){
  const k=floor((y-F.by)/MYB)*F.bn+floor((x-F.bx)/MYB),A=F.Ba;let b=1e9,n=-1;
  if(k<0||k>=A.length-1)return -1;
  for(let m=A[k],e=A[k+1];m<e;m++){const i=F.B[m],dx=x-F.x[i],dy=y-F.y[i],d=dx*dx+dy*dy-F.r[i]*F.r[i];if(d<b){b=d;n=i}}
  return n
}
// How far (um) the point lies inside the membrane of fiber n, below zero in the endomysium. g: um inside the fascicle.
let myK=-1,myKd=9;               // the capillary nearest to the point, by its place in F.cap, if it stands close, and how far off it is
let myHalf=0;                    // half the gap to the next fiber on that side
let myOver=-1;                   // the fiber on that side, if the point lies beyond the middle of the gap
function myDepth(F,n,x,y,g){
  const S=F.s,dx=x-F.x[n],dy=y-F.y[n],et=dy*F.ex[n]-dx*F.ey[n];let b=g-0.0075*et*et,m=1e9,h=MYGAP,o=-1;
  for(let k=F.a[n],e=F.a[n+1];k<e;k+=MYS){
    const nx=S[k],ny=S[k+1],t=dy*nx-dx*ny-S[k+4],q=S[k+2]-dx*nx-dy*ny-S[k+3]*t*t;
    if(q<b){m=b;b=q;h=S[k+5];o=k}else if(q<m)m=q}
  myOver=o>=0&&b<-h-0.05?S[o+6]:-1;
  if(F.lim[n]<1e8){const q=F.lim[n]-hyp(dx,dy);if(q<b){h+=b-q;m=b;b=q}else if(q<m)m=q}
  const w=F.soft[n],z=w-(m-b);if(z>0)b-=0.25*z*z/w;
  myHalf=h;
  if(F.br[n]){const q=hyp(dx-F.bx1[n],dy-F.by1[n])-F.br[n]*(1+0.16*sin(3*atan2(dy-F.by1[n],dx-F.bx1[n])+n));if(q-b<5){const u=5-abs(b-q);b=mn(b,q)-(u>0?u*u/20:0)}}
  myK=-1;const K=F.cap;let near=9;
  for(let k=F.ca[n],e=F.ca[n+1];k<e;k+=4){
    const q=hyp(x-K[k],y-K[k+1])-K[k+2]-0.7;
    if(q<near){near=myKd=q;myK=k;if(q-b<4){const u=4-abs(b-q);b=mn(b,q)-(u>0?u*u/16:0)}}}
  return b
}
// The same for the fiber that the point belongs to, which is left in myN (-1: none). A side bends, so past a straight line between the two middles the
// point can still lie in the larger fiber.
let myN=-1;
function myAt(F,x,y,g){
  const n=myN=myFind(F,x,y);if(n<0)return -1e9;
  const s=myDepth(F,n,x,y,g),o=myOver;if(o<0)return s;
  const h=myHalf,k=myK,e=myKd,t=myDepth(F,o,x,y,g);if(t>s){myN=o;if(k>=0&&(myK<0||e<myKd))myK=k;return t}
  myHalf=h;myK=k;return s
}
function myFiberAt(F,x,y){return myAt(F,x,y,myInside(x,y))}
// Two to four nuclei lie flat against the inside of the membrane. Each is walked out from the middle of the fiber to its place and laid along the
// edge there. One that would touch a corner is moved away from it, or drawn smaller.
function myNuclei(c,F){
  const N=[];
  for(let i=0;i<F.n;i++){
    F.na[i]=N.length;const z=hi(i,c.id,1820),D=(x,y)=>{const g=myInside(x,y);return myC===c?myDepth(F,i,x,y,g):-1};let m=myNucleiOf(F,i,z),fit=1;
    if(myCramped(F,i,3.2)){F.lim[i]=0;m=0}
    if(F.st[i]===MYCLU){                                               // one that has too little room is left out
      fit=F.lim[i]?mn(1,D(F.x[i],F.y[i])/F.lim[i]):0;if(fit<0.6){F.lim[i]=0;m=0}else F.lim[i]*=fit}
    for(let k=0;k<m;k++){
      const h=hi(i*17+k,c.id,1821),in0=myInner(F,i,h);
      if(F.st[i]===MYCLU){                                             // what is left of a wasted fiber: its nuclei, crowded together
        const a=(k+0.8*((h&255)/255-0.5))*TAU/(m-1)+(z&255)/40,u=((h>>>8)&255)/255,v=((h>>>16)&255)/255,q=fit*(1.95+0.65*v),r=k?fit*mn(2.5+1.5*u,6.1-q/fit):0.8*u,b=(h>>>24)/20;
        N.push(r*cos(a),r*sin(a),cos(b),sin(b),q,q*(0.70+0.26*u));continue}
      if(in0){const t=((h>>>8)&255)/255*TAU,q=mn((3.0+0.9*(h&255)/255)*(1+0.22*F.pale[i]),D(F.x[i],F.y[i])-0.8);let r=in0*F.r[i];if(q<2.2)continue;
        for(let tries=0;tries<6&&D(F.x[i]+r*cos(t),F.y[i]+r*sin(t))<q+0.6;tries++)r*=0.6;
        if(myApart(N,F.na[i],r*cos(t),r*sin(t))){N.push(r*cos(t),r*sin(t),cos(2*t),sin(2*t),q,q*0.84);F.deep[i]=1}continue}
      let ang=((k+0.72*((h&1023)/1024-0.5))/m+(z&1023)/1024)*TAU,A=(3.5+1.5*((h>>>10)&255)/255)*(1+0.22*F.pale[i]);const B=(1.32+0.42*((h>>>18)&255)/255)*(1+0.95*F.pale[i]);
      for(let tries=0;tries<7;tries++){
        const ux=cos(ang),uy=sin(ang),at=r=>D(F.x[i]+r*ux,F.y[i]+r*uy);
        let lo=0,hi1=95;if(at(2)<3)break;
        while(hi1-lo>0.1){const r=(lo+hi1)/2;if(at(r)>B+0.75)lo=r;else hi1=r}
        const px0=F.x[i]+lo*ux,py0=F.y[i]+lo*uy,d0=D(px0,py0),gx=D(px0+0.8,py0)-d0,gy=D(px0,py0+0.8)-d0,l=hyp(gx,gy)||1,tx=-gy/l,ty=gx/l;
        const e0=D(px0+A*tx,py0+A*ty),e1=D(px0-A*tx,py0-A*ty),nx=0.8*B*gx/l,ny=0.8*B*gy/l,k0=0.62*A,flat=mn(D(px0+k0*tx-nx,py0+k0*ty-ny),D(px0-k0*tx-nx,py0-k0*ty-ny));
        if(mn(mn(e0,e1),flat)>0.4&&myApart(N,F.na[i],lo*ux,lo*uy)){N.push(lo*ux,lo*uy,tx,ty,A,B);break}
        // Turn towards the freer end and try a little shorter.
        const s=e0>e1?1:-1;ang=atan2(lo*uy+s*3*ty,lo*ux+s*3*tx);A*=0.94
      }
    }
  }
  F.na[F.n]=N.length;F.nuc=Float32Array.from(N)
}
function myApart(N,a,x,y){for(let k=a;k<N.length;k+=6)if(hyp(N[k]-x,N[k+1]-y)<9)return false;return true}
// ----- drawing -----
// The sarcoplasm, the space between fibers and any cells in it are laid down as eosin and haematoxylin (myE, myH) and, for the special stains, as
// the share of the marker (myM) and of blue formazan (myZ).
const MYFAR=26;                  // um per pixel from which only the tone of a fascicle is drawn
let myE=0,myH=0,myM=0,myZ=0,myRed=0;
let myFib=0;                     // how dense the scar between the fibers is there
let myHere=0;                    // how dense the infiltrate is there, 0 to 1
let oMyo=0;                      // for the trichrome, the share of the point that is muscle fiber; for COX-SDH, the blue formazan
function myoSection(x,y,px,d,o){
  const g=myIn(x,y,-1000*d);oMyo=0;myHere=0;
  if(g<0){myPerimysium(x,y,px,g);return}
  if(stainMode==='em'){myoEm(x,y,px,g);return}
  if(myMode===MYDM&&px<12)myHere=myLoad(x,y);
  myFarTone(x,y,px,g);
  if(px>=MYFAR){gLab='Muscle fascicle';mySettle(1);return}
  const c=myC,F=myFibers(c),s=myAt(F,x,y,g),n=myN;
  if(n<0){gLab='Muscle fascicle';mySettle(1);return}
  const e=myE,h=myH,m=myM,z=myZ,w=det(px,7,MYFAR);
  myFiber(x,y,px,F,n,s,g);
  if(w<1){myE=mix(e,myE,w);myH=mix(h,myH,w);myM=mix(m,myM,w);myZ=mix(z,myZ,w);myRed*=w}
  mySettle(1)
}
function mySettle(k){oE+=myE*k;oH+=myH*k;oR+=myRed*k;if(myStain){oMarker+=myM*k;oMyo+=myZ*k}myRed=0}
// The tone of a fascicle from far off, where single fibers cannot be made out.
function myFarTone(x,y,px,g){
  const T=myToneOf(myMode);myE=T[0];myH=T[1];myM=T[2];myZ=T[3];myRed=0;
  if(myMode===MYDM){const b=myBand(myC,x,y);if(b)myMixTone(7,sstep(b+22,b-18,g))}
  else if(myMode===MYNEU){myUnit(x,y);myMixTone(myUnitL?14:11+myUnitT,1)}
  else if(myMode){
    if(myMode===MYIBM||myMode===MYDMD)myMixTone(10,(myMode===MYIBM?0.62:0.84)*sstep(-0.035,0.035,myFatty(x,y,g)));
    if(myMode===MYPM||myMode===MYIBM){const q=myHere=myLoad(x,y);if(q)myMixTone(myMode===MYPM?8:9,sstep(0.05,0.85,q))}}
  if(px>8&&px<390){const q=lowGrain(x,y);if(myStain<1||myStain>4)myE+=0.095*q;else{myM*=1+0.12*q;myZ*=1+0.12*q}}
}
function myFiber(x,y,px,F,n,s,g){
  const gap=2*myHalf,cap=myK;
  // The share of the pixel that lies between fibers: a thin line, seen from either side of it.
  let cov=px<1?aa(-s,px):mn(1,c01(0.5-s/px)-c01(0.5-(s+gap)/px)+(s<-gap?1:0));
  gLab='Muscle fiber';
  if(cov<1)mySarcoplasm(x,y,px,F,n,s);else{myE=myH=myM=myZ=0}
  if(cov>0){
    const e=myE,h=myH,m=myM,z=myZ;
    myEndomysium(x,y,px,F,n,s,g);
    myE=mix(e,myE,cov);myH=mix(h,myH,cov);myM=mix(m,myM,cov);myZ=mix(z,myZ,cov);
    if(cov>0.5)gLab=myFib>0.35?'Endomysial fibrosis':'Endomysium'
  }
  if(myStain>4)myMembrane(px,F,n,s,gap);
  if(px<12&&(myHere>0.01||F.st[n]===MYPHA))myGuests(x,y,px);
  if(cap>=0&&px<6&&s<2)myCapDraw(x,y,px,F.cap,cap)
}
function mySarcoplasm(x,y,px,F,n,s){
  const slow=F.t[n]===0?1:0,v=F.v[n];
  myE=0.93*(1+(0.05*(v-0.5)-0.02*slow)*det(px,5,MYFAR));myH=0.012+0.010*slow;myM=0;myZ=0;
  if(px<1.5)myE*=1+0.10*secFibre*(vnoise(x/1.25,y/1.25,1830)-0.5)*det(px,0.35,1.5);
  if(F.st[n])myChanged(x,y,px,F,n,s);
  if(px<6){
    const z=det(px,2.5,6),dx=x-F.x[n],dy=y-F.y[n],N=F.nuc;let h=0,at=0;
    if(s<9||F.deep[n]||F.st[n])for(let q=F.na[n],e=F.na[n+1];q<e;q+=6){const u=dx-N[q],t=dy-N[q+1];if(u*u+t*t<52){const k=nucl(u,t,N[q+4],N[q+5],N[q+2],N[q+3],px,1.95-0.55*F.pale[n],0.2+0.55*F.pale[n]);if(k>h){h=k;at=N[q+5]}}}
    myH=mix(myH+0.016,myH+h,z);
    if(h>0.8&&px<1.5)gLab=at>2.2?'Internal myonucleus':'Peripheral myonucleus'
  }else myH+=0.016;
  if(myStain)myFiberStain(x,y,px,F,n,s)
}
function myEndomysium(x,y,px,F,n,s,g){
  myE=0.17;myH=0.004;myM=0;myZ=0;myFib=0;
  if(myMode)myScar(x,y,px,F,n,s,g);
  if(g<20){
    // Between the outermost fibers the collagen of the perimysium thins out into the endomysium.
    const e=oE,h=oH,z=sstep(20,1,g);mySheath(x,y,px,0.50,g);const e1=oE-e,h1=oH-h;oE=e;oH=h;
    myE=mix(myE,e1,z);myH=mix(myH,h1,z)}
}
// A capillary at a corner: endothelium, sometimes its nucleus, and a red cell in some.
function myCapDraw(x,y,px,K,k){
  const dx=x-K[k],dy=y-K[k+1],r=K[k+2],h=K[k+3],q=hyp(dx,dy),w=det(px,3,6),in1=aa(r-q,px)*w;
  if(in1<=0)return;
  const a=(h&63)/64*TAU,c=cos(a),s=sin(a),u=dx*c+dy*s,t=dy*c-dx*s,wall=in1-aa(r-0.85-q,px)*w,nuc=(h&256)?nucl(u-r+0.95,t,1.05,2.3,1,0,px,1.95,0.2)*in1:0,
    red=(h>>9)<4?redCut(dx,dy,px,mn(3.4,r-1.05),h*7919,0.9)*w:0;
  if(in1>0.5)gLab='Endomysial capillary';
  myE=mix(myE,0.05,in1)+0.60*wall;myH=mix(myH,0,in1)+0.10*wall+nuc;myRed+=1.25*red*(1-c01(nuc));
  myM*=1-in1;myZ*=1-in1;if(myStain)myCapStain(x,y,px,wall,r,h)
}
// Collagen of the perimysium and epimysium runs along the fascicles, and near the surface of the block along that: level lines of myLie, gently
// waved. g: um inside the nearest fascicle, from myIn.
function myLie(y,g){const r=myRim(y),w=sstep(1.5*r,0.6*r,myDeep);return w?mix(-g,r-myDeep,w):-g}
let myOpen=0;                    // how far edema has drawn the collagen apart
function mySheath(x,y,px,amt,g){
  let E=px>4?fibFar(px,amt,0.0112,0.0023,0.0083):amt,H=FIBH;
  if(px>8&&px<390)E*=1+0.135*sstep(8,20,px)*lowGrain(x,y);
  if(px<20){
    const d=det(px,4,20),p=myLie(y,g)+fibPw(x,y),wv=3*vnoise(x/70,y/70,904),n=0.6*vnoise(p/5,wv,905)+0.4*vnoise(p/3.1+17.3,9.1-wv,906);
    E*=1+d*((n-0.5)*0.62+(vnoise(x/11,y/11,908)-0.5)*0.25);const cut=0.30+0.19*myOpen;if(n<cut)E*=1-d*(0.72+0.2*myOpen)*sstep(cut,cut-0.13,n);
    if(px<5){
      const w=det(px,2,5);let h=0;voro(x,y,29,0.9,1833);
      if(vF<8.5&&h2(vI,vJ,1834)<0.62&&cellInr(vI,vJ,29,0.9,1833)>6.2){
        const dx=vDx,dy=vDy,i=vI,j=vJ,l=unitOnce(i,j,1835,x-dx,y-dy,myAlong);
        if(l>-9)h=nucl(dx,dy,6,1.2,cos(l),sin(l),px,1.9,0.15)}
      H=mix(H,h,w)}
  }
  oE+=E;oH+=H
}
// The direction of the sheath at the middle of a fibroblast, or -10 where it would not fit.
function myAlong(x,y){
  const c=myC,at=(X,Y)=>myLie(Y,myInside(X,Y)),p=at(x,y),gx=at(x+2,y)-p,gy=at(x,y+2)-p,a=atan2(gx,-gy),u=6.4*cos(a),v=6.4*sin(a);
  const free=(X,Y)=>myInside(X,Y)<-0.6&&myWhat===null&&myDeep>0.5,ok=free(x,y)&&myInside(x,y)<-1.7&&free(x+u,y+v)&&free(x-u,y-v);myC=c;
  return ok?a:-10
}
function myPerimysium(x,y,px,g){
  const w=myWhat,r=myRim(y),top=sstep(120,190,r)*sstep(1.25*r,0.7*r,myDeep);
  if(w&&px<40){
    const dx=x-w.x,dy=y-w.y,q=hyp(dx,dy);
    if(w.kind===3){mySpindle(x,y,px,dx,dy,q,w);return}
    if(w.kind===2){myTwig(x,y,px,dx,dy,q,w);return}
    gLab=w.kind===1?'Perimysial arteriole':'Perimysial venule';vesselRing(x,y,px,dx,dy,q,w.R,w.wall,w.id);
    if(myStain>4)myVesselStain(px,q,w);
    return}
  gLab=top>0.5?'Epimysium':'Perimysium';
  if(myMode&&myLoose(x,y,px,g,top))return;
  mySheath(x,y,px,0.50+0.20*top,g)
}
// A small nerve in the perimysium: perineurium round a few dozen axons.
function myTwig(x,y,px,dx,dy,r,w){
  const b=w.R-r;
  if(b<w.wall){perineurium(px,b,w.wall,atan2(dy,dx),w.R,0);gLab='Intramuscular nerve';return}
  gLab='Intramuscular nerve';peripheralSeed(x,y,px);
  peripheralX(px,px<7?w.R-w.wall-hyp(dx-vDx,dy-vDy):24)
}
// A muscle spindle cut across near its middle. Two bag fibers and six chain fibers lie together in a thin inner sheath, within the fluid that
// the capsule holds. A few nerve fibers run beside them.
const MYIF=[[-17,-9,14.5,1],[13,-14,13.2,1],[-7,12,7.6,0],[10,9,7.0,0],[-24,14,6.6,0],[27,4,6.8,0],[4,26,6.4,0],[21,20,6.1,0]],MYAX=[[-33,-3],[-31,-13],[31,-14],[-12,29],[30,-6]];
function mySpindle(x,y,px,dx,dy,r,w){
  const b=w.R-r,z=det(px,2,9);
  if(b<w.wall){perineurium(px,b,w.wall,atan2(dy,dx),w.R,1);gLab='Spindle capsule';return}
  gLab='Periaxial space';
  const a=atan2(dy-3,dx),rim=40.5+2.6*sin(3*a+1)+1.9*sin(5*a)-hyp(dx,dy-3),wisp=0.06*(vnoise(x/8,y/8,1840)-0.5)*z;
  let E=(rim>0?0.19:0.075)+wisp,H=0.012;
  if(abs(rim)<2+px){E=mx(E,0.50*line(rim,0.6,px));if(px<5)H+=wallRow(a,40,11,rim,0.1,4.3,0.95,px,1.8,0.25,1841,0.75)*z}
  for(let k=0;k<MYIF.length;k++){
    const f=MYIF[k],u=dx-f[0],v=dy-f[1]-3,s=f[2]*(1+0.06*sin(3*atan2(v,u)+k))-hyp(u,v);
    if(s<-1.6-px)continue;
    const c=aa(s,px);let h=0;
    if(f[3])for(let j=0;j<4;j++){const t=j*TAU/4+k+0.9*h2(j,k,1842),e=4.6+1.9*h2(j,k,1843);h=mx(h,nucl(u-e*cos(t),v-e*sin(t),3.5,3.0,cos(3*t),sin(3*t),px,1.65,0.45))}
    else h=nucl(u,v,3.2,2.9,1,0,px,1.7,0.4);
    E=mix(mx(E,0.34*aa(s+1.2,px)),f[3]?0.60:0.72,c);H=mix(H,0.03+h*z,c);
    if(c>0.5)gLab=(f[3]?'Nuclear bag fiber':'Nuclear chain fiber')+(h>0.6&&px<1.5?' nucleus':'');break
  }
  for(let k=0;k<MYAX.length;k++){const q=hyp(dx-MYAX[k][0],dy-MYAX[k][1]-3),R=3.4+0.5*(k%2);
    if(q<R+px){const c=aa(R-q,px);E=mix(E,0.24+0.42*aa(1.15-q,px)+0.30*line(R-q-0.3,0.35,px),c);if(c>0.5&&px<1.5)gLab='Myelinated axon'}}
  oE+=E;oH+=H
}
