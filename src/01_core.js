// ===== core: math, hashing, noise, Voronoi, stain accumulators =====
const PI=Math.PI,TAU=PI*2,abs=Math.abs,sqrt=Math.sqrt,floor=Math.floor,sin=Math.sin,cos=Math.cos,atan2=Math.atan2,exp=Math.exp;
function mn(a,b){return a<b?a:b}
function mx(a,b){return a>b?a:b}
function hyp(a,b){return sqrt(a*a+b*b)}
function c01(v){return v<0?0:v>1?1:v}
function sstep(a,b,v){v=(v-a)/(b-a);v=v<0?0:v>1?1:v;return v*v*(3-2*v)}
function mix(a,b,t){return a+(b-a)*t}
// detail weight: 1 while px<=a (detail fully drawn), 0 once px>=b (replace by mean)
function det(px,a,b){return px<=a?1:px>=b?0:1-(px-a)/(b-a)}
function detL(px,a,b){return px<=a?1:px>=b?0:Math.log(b/px)/Math.log(b/a)}   // the same, even per doubling of magnification rather than per micrometre
// antialiased half-space: v = signed distance inside (um)
function aa(v,px){v=v/px+0.5;return v<0?0:v>1?1:v}
// coverage of a line of half-width w at unsigned distance d
function line(d,w,px){let a=(w-d)/px+0.5,b=(-w-d)/px+0.5;a=a<0?0:a>1?1:a;b=b<0?0:b>1?1:b;return a-b}
// coverage of band [a,b] along a depth axis
function bandC(dep,a,b,px){let u=(b-dep)/px+0.5,v=(a-dep)/px+0.5;u=u<0?0:u>1?1:u;v=v<0?0:v>1?1:v;return u-v}
function wrapA(a){return a-TAU*floor((a+PI)/TAU)}

function hi(ix,iy,s){let h=Math.imul(ix,0x27d4eb2d)^Math.imul(iy,0x165667b1)^Math.imul(s,0x9e3779b1);h=Math.imul(h^(h>>>15),0x85ebca6b);h=Math.imul(h^(h>>>13),0xc2b2ae35);return (h^(h>>>16))>>>0}
function h2(ix,iy,s){return hi(ix,iy,s)/4294967296}
function vnoise(x,y,s){const ix=floor(x),iy=floor(y);let fx=x-ix,fy=y-iy;fx=fx*fx*(3-2*fx);fy=fy*fy*(3-2*fy);
  const a=h2(ix,iy,s),b=h2(ix+1,iy,s),c=h2(ix,iy+1,s),d=h2(ix+1,iy+1,s);return a+(b-a)*fx+(c-a)*fy+(a-b-c+d)*fx*fy}
// The same number for a broad field that is asked for point after point. The corners of the last lattice cell are kept, in slot k (0 to 63).
const nsK=new Float64Array(64*7).fill(NaN);
function vnoiseK(k,x,y,s){
  const ix=floor(x),iy=floor(y),K=nsK;let fx=x-ix,fy=y-iy;fx=fx*fx*(3-2*fx);fy=fy*fy*(3-2*fy);k*=7;
  if(K[k]!==ix||K[k+1]!==iy||K[k+2]!==s){
    const a=h2(ix,iy,s),b=h2(ix+1,iy,s),c=h2(ix,iy+1,s),d=h2(ix+1,iy+1,s);K[k]=ix;K[k+1]=iy;K[k+2]=s;K[k+3]=a;K[k+4]=b-a;K[k+5]=c-a;K[k+6]=a-b-c+d}
  return K[k+3]+K[k+4]*fx+K[k+5]*fy+K[k+6]*fx*fy
}
// periodic 1D value noise (period n lattice cells)
function vn1p(t,n,s){const i=floor(t);let f=t-i;f=f*f*(3-2*f);const a=h2(((i%n)+n)%n,0,s),b=h2((((i+1)%n)+n)%n,0,s);return a+(b-a)*f}
let vnD=0;   // the same, also leaving its slope in vnD
function vn1pd(t,n,s){const i=floor(t),f=t-i,a=h2(((i%n)+n)%n,0,s),b=h2((((i+1)%n)+n)%n,0,s);vnD=(b-a)*6*f*(1-f);return a+(b-a)*f*f*(3-2*f)}

// current sample position (um) and pixel size; stain accumulators; labels
let gX=0,gY=0,gP=1;
let oH=0,oE=0,oR=0,oK=0,oY=0;
let gLab='',gOrg='';
let gSex=0; // 0 female, 1 male

// ----- Voronoi (jittered grid). Results in v* globals -----
let vF=0,vDx=0,vDy=0,vI=0,vJ=0,vB=0,vNx=0,vNy=0,vNI=0,vNJ=0,vBS=0,vF2=0,vF3=0;
function voro(x,y,size,jit,seed){
  const qx=x/size,qy=y/size,ix=floor(qx),iy=floor(qy),fx=qx-ix,fy=qy-iy;
  let best=1e9,bx=0,by=0,bi=0,bj=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const h=hi(ix+i,iy+j,seed);
    const cx=i+0.5+((h&65535)/65536-0.5)*jit-fx,cy=j+0.5+((h>>>16)/65536-0.5)*jit-fy;
    const d=cx*cx+cy*cy;if(d<best){best=d;bx=cx;by=cy;bi=ix+i;bj=iy+j}
  }
  vF=sqrt(best)*size;vDx=-bx*size;vDy=-by*size;vI=bi;vJ=bj;return vF;
}
// with exact-ish border distance vB, border normal (vNx,vNy), and which cell lies across that border (vNI,vNJ).
// With soft (um) given, vBS as well: how far inside the cell this point is, with the cell's corners rounded. It is a smooth minimum of the distances
// to the borders, -soft*ln(sum of exp(-b/soft)): zero on a border that is alone, and below zero where two or more are near, so the outline
// curves across each corner (the sharper the corner, the further back) and leaves a little space where three cells meet. A border counts for
// nothing from 3 soft away (each term has exp(-3) taken off it, and the sum is scaled so a lone border still gives zero); true to a few per cent
// near the outline, where it is used, and never more than vB.
function voroB(x,y,size,jit,seed,soft){
  const qx=x/size,qy=y/size,ix=floor(qx),iy=floor(qy),fx=qx-ix,fy=qy-iy;
  let best=1e9,bx=0,by=0,bi=0,bj=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const h=hi(ix+i,iy+j,seed);
    const cx=i+0.5+((h&65535)/65536-0.5)*jit-fx,cy=j+0.5+((h>>>16)/65536-0.5)*jit-fy;
    const d=cx*cx+cy*cy;if(d<best){best=d;bx=cx;by=cy;bi=ix+i;bj=iy+j}
  }
  let md=1e9,nx=1,ny=0,ni=0,nj=0,se=0;const ox=bi-ix-fx,oy=bj-iy-fy,kk=soft?size/soft:0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){ // the eight cells around the nearest one
    if(i===0&&j===0)continue;
    const h=hi(bi+i,bj+j,seed);
    const rx=ox+i+0.5+((h&65535)/65536-0.5)*jit-bx,ry=oy+j+0.5+((h>>>16)/65536-0.5)*jit-by;
    const l=sqrt(rx*rx+ry*ry);const d=((bx+bx+rx)*0.5*rx+(by+by+ry)*0.5*ry)/l;
    if(d<md){md=d;nx=rx/l;ny=ry/l;ni=bi+i;nj=bj+j}
    if(d*kk<3&&kk)se+=exp(-d*kk)-0.049787;
  }
  // The outer ring of sixteen rarely matters. A border with a seed at distance r is at least r/2 - |b| away, so a cell whose seed cannot be
  // within 2(md+|b|) of the nearest seed is skipped without hashing it. The result is exactly the same. (For vBS, every border within 3 soft counts.)
  const sx=bx-ox,sy=by-oy,hj=jit*0.5,bl=sqrt(best),fr=kk?3/kk:0;
  for(let j=-2;j<=2;j++)for(let i=-2;i<=2;i++){
    if(i>-2&&i<2&&j>-2&&j<2)continue;
    const ax=abs(i+0.5-sx)-hj,ay=abs(j+0.5-sy)-hj,lx=ax>0?ax:0,ly=ay>0?ay:0,t=2*((md>fr?md:fr)+bl);
    if(lx*lx+ly*ly>t*t)continue;
    const h=hi(bi+i,bj+j,seed);
    const rx=ox+i+0.5+((h&65535)/65536-0.5)*jit-bx,ry=oy+j+0.5+((h>>>16)/65536-0.5)*jit-by;
    const l=sqrt(rx*rx+ry*ry);const d=((bx+bx+rx)*0.5*rx+(by+by+ry)*0.5*ry)/l;
    if(d<md){md=d;nx=rx/l;ny=ry/l;ni=bi+i;nj=bj+j}
    if(d*kk<3&&kk)se+=exp(-d*kk)-0.049787;
  }
  vF=sqrt(best)*size;vDx=-bx*size;vDy=-by*size;vI=bi;vJ=bj;vB=md*size;vNx=nx;vNy=ny;vNI=ni;vNJ=nj;vBS=vB;if(se>0){const d=-Math.log(se*1.052396)*soft;if(d<vB)vBS=d}return vB;
}
// Three nearest distances for lobule vertices. Keep the second offset too where two lobules meet.
// Successive pixels usually share the same nine candidates. Cache their
// offsets within the grid square, preserving arithmetic and tie order.
const lobSites=new Float64Array(18);
let siteI=1e9,siteJ=1e9,siteSeed=0,siteJit=0;
function voro3(x,y,size,jit,seed){
  const qx=x/size,qy=y/size,ix=floor(qx),iy=floor(qy),fx=qx-ix,fy=qy-iy;
  if(ix!==siteI||iy!==siteJ||seed!==siteSeed||jit!==siteJit){
    siteI=ix;siteJ=iy;siteSeed=seed;siteJit=jit;siteB=-1;
    for(let j=-1,p=0;j<=1;j++)for(let i=-1;i<=1;i++){
      const h=hi(ix+i,iy+j,seed);
      lobSites[p++]=i+0.5+((h&65535)/65536-0.5)*jit;
      lobSites[p++]=j+0.5+((h>>>16)/65536-0.5)*jit}}
  let a=1e9,b=1e9,c=1e9,bx=0,by=0,bi=0,bj=0,sx=0,sy=0;
  if(size>500){
    // In a wide lattice many points share a sixteenth of a square. Only a few sites can be among the nearest three there.
    const q=floor(fx*16)+16*floor(fy*16);if(q!==siteB)siteNear(q);
    for(let n=0;n<siteN;n++){
      const p=siteK[n],cx=lobSites[2*p]-fx,cy=lobSites[2*p+1]-fy,d=cx*cx+cy*cy;
      if(d<a){c=b;b=a;sx=bx;sy=by;a=d;bx=cx;by=cy;bi=p}else if(d<b){c=b;b=d;sx=cx;sy=cy}else if(d<c)c=d}
    bj=iy+(bi/3|0)-1;bi=ix+bi%3-1
  }else for(let j=-1,p=0;j<=1;j++)for(let i=-1;i<=1;i++){
    const cx=lobSites[p++]-fx,cy=lobSites[p++]-fy;
    const d=cx*cx+cy*cy;
    if(d<a){c=b;b=a;sx=bx;sy=by;a=d;bx=cx;by=cy;bi=ix+i;bj=iy+j}else if(d<b){c=b;b=d;sx=cx;sy=cy}else if(d<c)c=d;
  }
  vF=sqrt(a)*size;vF2=sqrt(b)*size;vF3=sqrt(c)*size;vDx=-bx*size;vDy=-by*size;vI=bi;vJ=bj;wDx=-sx*size;wDy=-sy*size;return vF;
}
let siteB=-1,siteN=0;const siteK=new Uint8Array(9),siteD=new Float64Array(9);
function siteNear(q){
  const x=((q&15)+0.5)/16,y=((q>>4)+0.5)/16;let a=1e9,b=1e9,c=1e9;siteB=q;siteN=0;
  for(let p=0;p<9;p++){const d=siteD[p]=hyp(lobSites[2*p]-x,lobSites[2*p+1]-y);if(d<a){c=b;b=a;a=d}else if(d<b){c=b;b=d}else if(d<c)c=d}
  for(let p=0;p<9;p++)if(siteD[p]<c+0.0885)siteK[siteN++]=p;   // (twice the way from the middle to a corner)
}
// The cells across every border that comes within r um of the point voro3 has just looked at. Leaves their places in the lattice in nearI, nearJ.
const nearI=new Int32Array(8),nearJ=new Int32Array(8);
function voroNear(x,y,size,r){
  const qx=x/size,qy=y/size,ix=floor(qx),iy=floor(qy),bx=-vDx/size,by=-vDy/size;let n=0;
  for(let p=0;p<9;p++){
    const cx=lobSites[2*p]-qx+ix,cy=lobSites[2*p+1]-qy+iy,u=cx-bx,v=cy-by,l=u*u+v*v;
    if(l>1e-9&&((bx+cx)*u+(by+cy)*v)*size<2*r*sqrt(l)){nearI[n]=ix+p%3-1;nearJ[n++]=iy+floor(p/3)-1}
  }
  return n
}
// inradius of a Voronoi cell (distance from its seed to the nearest border), memoised
const ciI=new Float64Array(8).fill(1e9),ciJ=new Float64Array(8),ciS=new Float64Array(8).fill(-1),ciZ=new Float64Array(8),ciV=new Float64Array(8);
function cellInr(i,j,size,jit,seed){ // inradius of a Voronoi cell (distance from its seed to the nearest border); small cache, one slot per lattice
  const k=(seed^(seed>>2))&7;
  if(ciI[k]===i&&ciJ[k]===j&&ciS[k]===seed&&ciZ[k]===size)return ciV[k];
  const h0=hi(i,j,seed),sx=((h0&65535)/65536-0.5)*jit,sy=((h0>>>16)/65536-0.5)*jit;let m=1e9;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){if(a===0&&b===0)continue;const h=hi(i+a,j+b,seed);
    const dx=a+((h&65535)/65536-0.5)*jit-sx,dy=b+((h>>>16)/65536-0.5)*jit-sy,d=dx*dx+dy*dy;if(d<m)m=d}
  ciI[k]=i;ciJ[k]=j;ciS[k]=seed;ciZ[k]=size;return ciV[k]=0.5*sqrt(m)*size;
}
// ----- nuclei -----
// (dx,dy) offset from centre, semi-axes a,b with a-axis along (ca,sa); dens = haematoxylin, ves 0 dense..1 vesicular
let nM=0;
function nucl(dx,dy,a,b,ca,sa,px,dens,ves){
  const u=(dx*ca+dy*sa)/a,v=(dy*ca-dx*sa)/b,q=sqrt(u*u+v*v);
  const m=aa((1-q)*(a<b?a:b),px);nM=m;if(m<=0)return 0;
  const base=dens*(1-0.42*ves);
  if(px>1.3)return m>=1?base:-Math.log(1-m*(1-exp(-0.66*base)))/0.66;   // a nucleus smaller than a pixel dims it by the light it blocks, which is less than its stain spread over the pixel would
  // Small irregularities within the existing envelope, so a nucleus that fits still fits.
  const q1=q*(1.045+0.105*speck(gX*0.35,gY*0.35));
  nM=mn(m,aa((1-q1)*(a<b?a:b),px));
  return nM*chromatin(u,v,q1,dens,ves,base,px);
}
// nuclei arranged around the wall of a rounded unit (angle th about centre, radius r, border depth b)
function ringN(th,r,b,bm,n,a,bb,px,dens,ves,seed){
  const t=(th/TAU+0.5)*n,k=floor(t),f=t-k-0.5;
  const arc=(f-(h2(k,seed,91)-0.5)*0.3)*TAU/n*r,rad=b-bm-(h2(k,seed,92)-0.5)*a*0.5;
  if(px<4){
    const h=h2(k,seed,93),w=secFibre*(h-0.5);
    return nucl(rad+0.56*w*a,arc+0.4*w*rad,a*(1+0.26*w),bb*(1+0.19*w),1,0,px,dens*(1-0.24*w),ves);
  }
  return nucl(rad,arc,a,bb,1,0,px,dens,ves);
}
// Nuclei in the wall of a vessel cut across: a row of n shares round it. Each nucleus keeps to the circle and to its own share. Its length, its place there and
// its depth (by up to `play` um) vary, some shares are empty, and every row begins somewhere else, so that the nuclei neither march in step nor stack.
// rad: the radius of the row; g: um outside its middle; a, b: half the length and half the thickness of a nucleus; occ: how many shares have one, and in a coat
// of many rows, where the nuclei lie closer in some places than in others, how deep the row lies there (deep).
function wallRow(th,rad,n,g,play,a,b,px,dens,ves,sd,occ,deep){return wallShare((th/TAU+1+h2(sd,n,17661))*n,n,TAU*rad/n,g,play,a,b,px,dens,ves,sd,occ,deep)}
// The same along any closed wall. t: the place along it, counted in shares; s: the length of one.
function wallShare(t,n,s,g,play,a,b,px,dens,ves,sd,occ,deep){
  const k=floor(t),z=hi(k%n,sd,17662);
  if((z&255)/256>=(deep===undefined?occ:occ*(0.52+0.96*vnoise((k%n)*s/47+(sd&31),deep/21,17667))))return 0;
  const l=mn(a*(0.60+0.68*(z>>>24)/256),0.46*s),f=(t-k-0.5)*s-(((z>>>8)&255)/255-0.5)*mx(0,0.95*s-2*l),y=hi(sd,k%n,17663);
  return nucl(f,g-(((z>>>16)&255)/255-0.5)*2*play+0.09*((y&255)/255-0.5)*f,l,b*(0.86+0.28*((y>>>8)&255)/255),1,0,px,dens*(0.90+0.18*((y>>>16)&255)/255),ves)
}
// Field of scattered round nuclei on a jittered grid. Return coverage of
// the better resolved nucleus for labels, including a possible second site.
function cellsN(x,y,px,size,occ,r,dens,ves,seed){
  // Seen from far off, dark nuclei on a pale ground look paler than their stain spread evenly would: the mean is taken of the light that passes, not of the stain.
  const mean=-Math.log(1-mn(0.95,occ*PI*r*r/(size*size))*(1-exp(-0.66*dens*(1-0.5*ves)*0.9)))/0.66,w=det(px,r*0.6,r*2.4);
  if(w<=0){oH+=mean;return 0}
  voro2(x,y,size,0.9,seed);let h=0,coverage=0;
  const ask=cellEdge&&x===gX;   // (only on the slide itself, not along a lining or a wall)
  if(h2(vI,vJ,seed+1)<occ){
    const rr=r*(0.85+0.3*h2(vI,vJ,seed+2)),k=nucl(vDx,vDy,rr,rr*0.88,1,0,px,dens,ves);
    if(!ask||k<=0&&!cellTry||cellAsk(vI,vJ,seed,vDx,vDy,rr,rr*0.88,1,0)){h=k;coverage=nM}}
  if(vF2<r*1.2+px&&h2(wI,wJ,seed+1)<occ){
    const rr=r*(0.85+0.3*h2(wI,wJ,seed+2)),k=nucl(wDx,wDy,rr,rr*0.88,1,0,px,dens,ves);
    if(!ask||k<=0&&!cellTry||cellAsk(wI,wJ,seed,wDx,wDy,rr,rr*0.88,1,0)){h=mx(h,k);coverage=mx(coverage,nM)}}
  oH+=mix(mean,h,w);return coverage;
}
// ----- whole or absent -----
// Where a tissue ends, whatever is drawn over it would slice the cells that lie across the border. A tissue close to one of its ends sets cellEdge,
// up to CELL_PX um per pixel. For each cell that covers the point its scatter then asks (cellAsk) whether that cell may stand. The answer is found
// once: with the point drawn, a ring of places just inside the outline of the cell is drawn too (settleCell), at one and the same fine scale, and if
// one of them does not show the cell, it is left out everywhere. This has to wait for the point, because the drawing functions share their registers.
// A cell is known by its place in its lattice (i, j, seed) and by where it lies, as two lattices may share a seed. All points of a cell must ask: a
// tissue has to set cellEdge at least as far from its end as its cells are wide.
const CELL_PX=1.6,CELL_N=4096,cellI=new Int32Array(CELL_N),cellJ=new Int32Array(CELL_N),cellS=new Int32Array(CELL_N),
  cellX=new Float64Array(CELL_N),cellY=new Float64Array(CELL_N),cellOK=new Int8Array(CELL_N).fill(-1),
  cellQ={k:0,i:0,j:0,s:0,x:0,y:0,a:0,b:0,c:1,n:0,bent:false,u:0,v:0,o:1,p:0};
let cellEdge=false,cellTry=false,cellSeen=false,cellWait=false,cellDeep=0;
// The cells settled for the point now drawn, by where they seemed to lie from there: around a sharp bend that can be further off than their own width.
const doneI=new Int32Array(8),doneJ=new Int32Array(8),doneS=new Int32Array(8),doneX=new Float64Array(8),doneY=new Float64Array(8),doneOK=new Int8Array(8);
// (dx,dy): from the middle of the cell to the point. a, b: its half axes, the first along (c,n). bent: these are measured along a wall that bends or
// moves, so that they differ a little from point to point.
function cellAsk(i,j,s,dx,dy,a,b,c,n,bent){
  const q=cellQ,x=gX-dx,y=gY-dy;
  if(cellTry){if(q.i===i&&q.j===j&&q.s===s&&abs(q.x-x)<a&&abs(q.y-y)<a){cellSeen=true;q.u=x;q.v=y;q.o=c;q.p=n}return true}
  const k=(i*59+j*1013+s*331)&(CELL_N-1);
  if(cellOK[k]>=0&&cellI[k]===i&&cellJ[k]===j&&cellS[k]===s&&abs(cellX[k]-x)<a&&abs(cellY[k]-y)<a)return cellOK[k]===1;
  for(let m=0;m<cellDeep;m++)if(doneI[m]===i&&doneJ[m]===j&&doneS[m]===s&&doneX[m]===x&&doneY[m]===y)return doneOK[m]===1;
  if(!cellWait&&cellDeep<8){cellWait=true;q.k=k;q.i=i;q.j=j;q.s=s;q.x=x;q.y=y;q.a=a;q.b=b;q.c=c;q.n=n;q.bent=bent===true}
  return true
}
// How far round a tile the organs have to be known, um: half a pixel, and a cell that reaches into the tile is asked at its middle. An astrocyte on GFAP
// reaches farthest.
function cellMargin(px){return px*0.5+(gliStain===1&&px<5?42:px<CELL_PX?26:0)}
// draw: the function that draws one point (sample or sampleS), which is now at (x,y).
function settleCell(draw,x,y,px){
  const q=cellQ,k=q.k,h=cellDeep;let ok=1,A=1,B=0,C=0,D=1;
  doneI[h]=q.i;doneJ[h]=q.j;doneS[h]=q.s;doneX[h]=q.x;doneY[h]=q.y;
  cellWait=false;cellTry=true;sectionLevel(0.5);
  if(q.bent){
    // Such a cell is asked at its own middle, or its points would not all get the same answer. Go there step by step (Broyden's method): (u,v) is how
    // far the last place lay from it in the measure of the tissue, which a mass may have pushed together, and A to D turn that into a way on the slide.
    // One that does not show there is covered by something else, and is left out.
    let X=q.x,Y=q.y,u=x-X,v=y-Y,s=-u,t=-v,off=1;ok=0;
    for(let m=0;m<12&&off>2e-5;m++){
      cellSeen=false;draw(X,Y,0.5);
      if(!cellSeen){ok=0;s/=2;t/=2;X-=s;Y-=t;continue}   // (beside the cell: only half as far)
      const U=X-q.u,V=Y-q.v,e=A*(U-u)+B*(V-v),f=C*(U-u)+D*(V-v),g=s*e+t*f;
      if(abs(g)>1e-9){const i=(s*A+t*C)/g,j=(s*B+t*D)/g;A+=(s-e)*i;B+=(s-e)*j;C+=(t-f)*i;D+=(t-f)*j}
      u=U;v=V;X+=s=-A*U-B*V;Y+=t=-C*U-D*V;
      off=abs(U)+abs(V);ok=off<0.001?1:0}
    q.x=X;q.y=Y;q.c=q.o;q.n=q.p;
    // The same measure once more, from there.
    cellSeen=false;draw(X+0.4,Y,0.5);const a=(X+0.4-q.u)/0.4,c=(Y-q.v)/0.4,one=cellSeen;
    cellSeen=false;draw(X,Y+0.4,0.5);const b=(X-q.u)/0.4,d=(Y+0.4-q.v)/0.4,g=a*d-b*c;
    A=D=1;B=C=0;if(one&&cellSeen&&g>0.1){A=d/g;B=-b/g;C=-c/g;D=a/g}}
  const n=q.a>4?12:8;
  for(let m=0;m<n&&ok;m++){
    const t=m*TAU/n,u=0.93*q.a*cos(t),v=0.93*q.b*sin(t),U=u*q.c-v*q.n,V=u*q.n+v*q.c;
    cellSeen=false;draw(q.x+A*U+B*V,q.y+C*U+D*V,0.5);
    if(!cellSeen)ok=0}
  cellTry=false;sectionLevel(px);
  cellI[k]=q.i;cellJ[k]=q.j;cellS[k]=q.s;cellX[k]=q.x;cellY[k]=q.y;cellOK[k]=doneOK[h]=ok;
  cellDeep++;draw(x,y,px);cellDeep--
}
// Where a rule on the middle (x,y) of a cell tells at once whether it stands. The answers are kept in the same place. All points of a cell must ask.
function cellOnce(i,j,s,x,y,rule){
  const k=(i*59+j*1013+s*331)&(CELL_N-1);
  if(cellOK[k]>=0&&cellI[k]===i&&cellJ[k]===j&&cellS[k]===s&&abs(cellX[k]-x)<0.01&&abs(cellY[k]-y)<0.01)return cellOK[k]===1;
  const ok=askFinest(rule,x,y,i,j);
  cellI[k]=i;cellJ[k]=j;cellS[k]=s;cellX[k]=x;cellY[k]=y;cellOK[k]=ok?1:0;
  return ok
}
// Such answers are kept from one magnification to the next, so they always go by the finest outlines.
function askFinest(find,x,y,i,j){
  const d=secDetail,f=secFibre,g=secGrain,b=secFade;
  secDetail=secFibre=secGrain=secFade=1;const v=find(x,y,i,j);
  secDetail=d;secFibre=f;secGrain=g;secFade=b;return v
}
// Scattered round nuclei as in cellsN, each kept or left out by such a rule. occ: how many stand here on average, for the tone from far off. gain: their stain
// is multiplied by it (where a tissue is mixed in by a share, 1/share keeps its nuclei as dark as any).
function cellsBy(x,y,px,size,occ,r,dens,ves,seed,rule,gain){
  const mean=-Math.log(1-mn(0.95,occ*PI*r*r/(size*size))*(1-exp(-0.66*dens*(1-0.5*ves)*0.9)))/0.66,w=det(px,r*0.6,r*2.4);
  if(w<=0){oH+=mean;return 0}
  voro2(x,y,size,0.9,seed);let h=0,m=0;const reach=1.2*r+px;
  if(vF<reach&&cellOnce(vI,vJ,seed,x-vDx,y-vDy,rule)){const rr=r*(0.85+0.3*h2(vI,vJ,seed+2));h=nucl(vDx,vDy,rr,rr*0.88,1,0,px,dens,ves);m=nM}
  if(vF2<reach&&cellOnce(wI,wJ,seed,x-wDx,y-wDy,rule)){const rr=r*(0.85+0.3*h2(wI,wJ,seed+2));h=mx(h,nucl(wDx,wDy,rr,rr*0.88,1,0,px,dens,ves));m=mx(m,nM)}
  oH+=mix(mean,h*gain,w);return m
}
// Fit a nucleus into its own tissue: an ellipse about (x,y), half axes r and r*q, the first along (c,s). inside(X,Y) tells where the tissue is.
// Where its outline crosses the edge the nucleus moves off it, by up to reach um, and then draws in. Pushed to and fro between two edges it draws in
// as well. fitR: its half axis, 0 if there is no room for one of at least `least`; (fitX,fitY): how far it has moved.
let fitR=0,fitX=0,fitY=0;
function fitInside(x,y,r,q,c,s,inside,reach,least){
  let a=0,b=0,g=0,h=0;fitR=fitX=fitY=0;
  for(let n=0;n<24&&r>=least;n++){
    let p=0,t=0,out=0;
    for(let m=0;m<8;m++){
      const u=1.04*r*cos(m*PI/4),v=1.04*r*q*sin(m*PI/4),X=u*c-v*s,Y=u*s+v*c;
      if(!inside(x+a+X,y+b+Y)){const l=hyp(X,Y);p-=X/l;t-=Y/l;out++}}
    if(!out){fitR=r;fitX=a;fitY=b;return}
    const l=hyp(p,t),i=a+0.6*p/(l||1),j=b+0.6*t/(l||1);
    if(l>0.4&&hyp(i,j)<reach+0.1&&p*g+t*h>-0.3){a=i;b=j;g=p;h=t}else{r*=0.88;g=h=0}   // (limits that no usual push or sum of steps meets exactly)
  }
}
// A number that belongs to a whole cell, or to a larger unit, found once at its middle (x,y).
const unitI=new Int32Array(1024),unitJ=new Int32Array(1024),unitS=new Int32Array(1024).fill(-1),unitV=new Float64Array(1024);
let cellAge=0;
function unitOnce(i,j,s,x,y,find){
  const k=(i*59+j*1013+s*331)&1023;
  if(unitS[k]===s&&unitI[k]===i&&unitJ[k]===j)return unitV[k];
  const v=askFinest(find,x,y,i,j);unitI[k]=i;unitJ[k]=j;unitS[k]=s;return unitV[k]=v
}
function cellForget(){cellOK.fill(-1);unitS.fill(-1);mwSI.fill(-1e9);mwFront=mwEdge=null;cellAge++}   // (another plane, sex, case or stain)
// red cell coverage at a point (biconcave shading folded in)
function rbcM(x,y,px,seed,occ){return rbcU(x,y,px,seed,occ,3.45,0.8,false,0,0,0,0)}
function rbcOn(x,y,px,b,nx,ny,w,seed,occ,rad){return rbcU(x,y,px,seed,occ,rad||3.3,0.95,true,b,nx,ny,w)}
// ----- keeping cells whole at the edge of a tissue -----
// A boundary drawn per pixel slices through whatever cell lies on it. These helpers decide per cell instead, by where its own centre is.
// A gate for a texture laid out in layer coordinates (s along, g depth) that gives way to another along a line: while cgOn, a nucleus (or bundle,
// or small vessel) is drawn only if its own centre lies on this texture's side, where cgR - cgA*ds - cgB*dg >= 0, (ds, dg) being how far the
// point lies from that centre in the texture's coordinates (vDx, vDy as the cell gives them): cgR is how far the point itself lies inside the
// texture's side, and cgA, cgB how that changes along s and g. The texture across the line is drawn the same way, with its own gate.
let cgOn=0,cgR=0,cgA=0,cgB=0;
// The same for a coat drawn in layer coordinates that ends at two depths: how far (um) the point lies below its upper and above its lower border.
// A nucleus that would cross either is left out. Whoever sets them sets them back.
let cgUp=1e9,cgLow=1e9;
let fcX=0,fcY=0,fcPX=NaN,fcPY=NaN,fcS=0,fcB=0,fcF=0,fcDx=0,fcDy=0,fcI=0,fcJ=0,fcD=0;
// The fat cell at (x,y): its centre (fcX,fcY) and the pixel's place in it. fcD: um inside the cell's outline, which is its patch of the tessellation
// with the corners rounded; below zero in the space the corners leave where three cells meet. (soft: how far the rounding reaches, um. 5 where fat
// cells are packed together; more where they lie singly or a few together in another tissue, and are rounder.)
function fatSeed(x,y,soft){fcS=soft||5;voroB(x,y,84,0.9,11,fcS);fcPX=x;fcPY=y;fcB=vB;fcF=vF;fcDx=vDx;fcDy=vDy;fcI=vI;fcJ=vJ;fcX=x-vDx;fcY=y-vDy;fcD=vBS}
// scattered nuclei whose density follows a field v with gradient (gx,gy): each nucleus is kept or dropped whole, from the field value at its own centre
// scattered nuclei in layer coordinates (t along, g depth): a nucleus is drawn only if its own centre lies in [g0,g1]; density tapers over `fade` um towards g1
function cellsBand(t,g,px,size,occ,r,dens,ves,seed,g0,g1,fade){ // scattered nuclei in layer coordinates (t along, g depth): one is drawn only if it fits whole between g0 and g1; density tapers over `fade` um towards g1
  const w=det(px,r*0.6,r*2.4),mean=g>g0&&g<g1?occ*(fade?1-sstep(g1-fade,g1,g):1)*PI*r*r/(size*size)*dens*(1-0.5*ves)*0.95:0;
  if(w<=0){oH+=mean;return}
  voro2(t,g,size,0.9,seed);const in0=g0+r*1.12,in1=g1-r*1.12;let h=0,gs=g-vDy;
  if(gs>in0&&gs<in1&&h2(vI,vJ,seed+1)<occ*(fade?1-sstep(g1-fade,g1,gs):1)){const rr=r*(0.85+0.3*h2(vI,vJ,seed+2));h=nucl(vDx,vDy,rr,rr*0.88,1,0,px,dens,ves)}
  gs=g-wDy;
  if(vF2<r*1.2+px&&gs>in0&&gs<in1&&h2(wI,wJ,seed+1)<occ*(fade?1-sstep(g1-fade,g1,gs):1)){const rr=r*(0.85+0.3*h2(wI,wJ,seed+2));h=mx(h,nucl(wDx,wDy,rr,rr*0.88,1,0,px,dens,ves))}
  oH+=mix(mean,h,w);
}
// nearest two seeds: (vDx,vDy,vI,vJ,vF) and (wDx,wDy,wI,wJ,vF2). Lets a nucleus that pokes over its own cell border be completed from the far side.
let wDx=0,wDy=0,wI=0,wJ=0;
function voro2(x,y,size,jit,seed){
  const qx=x/size,qy=y/size,ix=floor(qx),iy=floor(qy),fx=qx-ix,fy=qy-iy;
  let a=1e9,b=1e9,ax=0,ay=0,ai=0,aj=0,bx=0,by=0,bi=0,bj=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const h=hi(ix+i,iy+j,seed);
    const cx=i+0.5+((h&65535)/65536-0.5)*jit-fx,cy=j+0.5+((h>>>16)/65536-0.5)*jit-fy;
    const d=cx*cx+cy*cy;
    if(d<a){b=a;bx=ax;by=ay;bi=ai;bj=aj;a=d;ax=cx;ay=cy;ai=ix+i;aj=iy+j}else if(d<b){b=d;bx=cx;by=cy;bi=ix+i;bj=iy+j}
  }
  vF=sqrt(a)*size;vF2=sqrt(b)*size;vDx=-ax*size;vDy=-ay*size;vI=ai;vJ=aj;wDx=-bx*size;wDy=-by*size;wI=bi;wJ=bj;return vF;
}
// a round nucleus of nominal radius r for cell (i,j) of a lattice, shrunk a little where the neighbouring cell is very close
function nucFit(i,j,size,jit,seed,r){const q=cellInr(i,j,size,jit,seed)/(r*0.9);return r*(q<0.72?0.72:q>1?1:q)}
function cellsG(x,y,px,size,occ,r,dens,ves,seed,v,a0,a1,at){
  const mean=occ*sstep(a0,a1,v)*PI*r*r/(size*size)*dens*(1-0.5*ves)*0.95,w=det(px,r*0.6,r*2.4);
  if(w<=0){oH+=mean;return}
  voro2(x,y,size,0.9,seed);let h=0;
  const ask=cellEdge&&x===gX;
  if(vF<r*1.2+px&&h2(vI,vJ,seed+1)<occ*sstep(a0,a1,at(x-vDx,y-vDy))){
    const rr=r*(0.85+0.3*h2(vI,vJ,seed+2)),n=nucl(vDx,vDy,rr,rr*0.88,1,0,px,dens,ves);
    if(!ask||n<=0&&!cellTry||cellAsk(vI,vJ,seed,vDx,vDy,rr,rr*0.88,1,0))h=n}
  if(vF2<r*1.2+px&&h2(wI,wJ,seed+1)<occ*sstep(a0,a1,at(x-wDx,y-wDy))){
    const rr=r*(0.85+0.3*h2(wI,wJ,seed+2)),n=nucl(wDx,wDy,rr,rr*0.88,1,0,px,dens,ves);
    if(!ask||n<=0&&!cellTry||cellAsk(wI,wJ,seed,wDx,wDy,rr,rr*0.88,1,0))h=mx(h,n)}
  oH+=mix(mean,h,w);
}
// The same red cell in a free pool, along a capillary or lodged in a narrow sinusoid.
// u,v are distances along and across its cut. Obliquity flattens the profile and moves the
// central pallor off axis. A nearly edge-on section has a waist between the thicker ends.
// Keep the footprint separate from its stain so pale centres still displace the background.
const redSection={mask:0,edge:0};
const redAngles=new Float64Array(96);
for(let i=0;i<96;i++)redAngles[i]=sin(i*PI/64);
function redCut(u,v,px,rad,h,aspect){
  const tilt=(h&255)/255,t=tilt*tilt,cut=((h>>>8)&255)/255-0.5;
  const a=rad*(1.014+0.18*cut),b=a*aspect*(0.985-0.51*t);
  const x=u/a,cross=v/b;
  if(px>=1){
    // At six or fewer pixels across, keep the same tilt and size. Average the
    // variations in the rim and central pallor that are smaller than a pixel.
    const q=sqrt(x*x+cross*cross);
    redSection.edge=(1-q)*b;
    redSection.mask=aa(redSection.edge,px+0.22);
    return redSection.mask*(0.833+0.203*(h>>>24)/255-0.43*(1-0.86*t)*sstep(0.74,0.14,q));
  }
  const y=cross+(((h>>>16)&15)-7.5)*(0.027+0.039*t)*(x*x-0.27);
  const z=y*(1+0.68*t*t*sstep(0.7,0,abs(x))+0.1*x*cut);
  const q=sqrt(x*x+z*z);
  redSection.edge=(1-q)*b;
  if(redSection.edge < -0.5*px-0.4){redSection.mask=0;return 0}
  const fine=det(px,0.32,0.97),grain=fine?speck(u*0.79+(h&31),v*0.79+(h>>>27))*fine:0;
  redSection.edge+=0.147*grain;
  redSection.mask=aa(redSection.edge,px+0.214);
  if(!redSection.mask)return 0;
  const shade=(h>>>24)/255,offset=((h>>>20)&15)/15-0.5;
  const dx=x+0.28*offset,dy=y+(0.13+0.46*tilt)*cut;
  const hollow=(0.22+0.48*(offset+0.5))*(1-0.86*t)*sstep(0.47+0.14*cut,0.026,dx*dx+dy*dy+0.062*grain);
  const density=0.87+0.226*shade+0.106*grain-0.093*sstep(0.77,1,q);
  return redSection.mask*density*(1-hollow);
}
function redFree(dx,dy,px,rad,h){
  const a=(h>>>16)&63,c=redAngles[a+32],s=redAngles[a];
  return redCut(dx*c+dy*s,dy*c-dx*s,px,rad,Math.imul(h,0x9e3779b1),1);
}
// For a capillary, orient the long axis along its wall. Evaluate whole cells from either side.
function rbcU(x,y,px,seed,occ,rad,jit,ub,b,nx,ny,w){
  const size=7.6,qx=x/size,qy=y/size;
  const ix=floor(qx),iy=floor(qy),fx=qx-ix,fy=qy-iy,lim=rad*1.15+0.5*px+0.5;
  // The same wall has opposite normals when approached from neighbouring cells.
  const side=nx<0||nx===0&&ny<0?-1:1;
  let m=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const h=hi(ix+i,iy+j,seed),cx=(i+0.5+((h&65535)/65536-0.5)*jit-fx)*size,cy=(j+0.5+((h>>>16)/65536-0.5)*jit-fy)*size,d2=cx*cx+cy*cy;
    if(d2>=lim*lim||h2(ix+i,iy+j,seed+1)>occ)continue;
    if(ub&&abs(b-cx*nx-cy*ny)>w)continue;
    const k=hi(ix+i,iy+j,seed+2);
    const a=ub?redCut((cy*nx-cx*ny)*side,(cx*nx+cy*ny)*side,px,rad,k,0.92):redFree(cx,cy,px,rad,k);
    if(a>m)m=a;
  }
  return m;
}
// Red cells in a narrow channel that winds between nests of cells: sites of a lattice, each judged once at its own middle, so that all of a cell follows
// one wall. find(x,y,i,j): half the width of the cell that has room there, 0 for none. It sets (redC, redS), the direction along the wall, and may move
// the site (redX, redY). redO: the organ at hand. Of two sites that lie too close one yields, and one that something else would cut is left out.
const redT=new Float64Array(512*9).fill(-1e9);
let redX=0,redY=0,redC=1,redS=0,redO=null;
function redSite(i,j,size,jit,seed,rad,k,find){
  const h=hi(i,j,seed)>>>0,x=(i+0.5+((h&65535)/65536-0.5)*jit)*size,y=(j+0.5+((h>>>16)/65536-0.5)*jit)*size,T=redT;
  T[k]=i;T[k+1]=j;T[k+2]=seed;T[k+3]=cellAge;T[k+4]=0;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const g=hi(i+a,j+b,seed)>>>0;
    if(g>h&&hyp((i+a+0.5+((g&65535)/65536-0.5)*jit)*size-x,(j+b+0.5+((g>>>16)/65536-0.5)*jit)*size-y)<1.3*rad)return}
  redX=x;redY=y;
  T[k+4]=find(x,y,i,j);T[k+5]=redX;T[k+6]=redY;T[k+7]=redC;T[k+8]=redS
}
function redRow(x,y,px,size,jit,seed,rad,find){
  const ix=floor(x/size),iy=floor(y/size),reach=1.13*rad+px,T=redT;let m=0;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const i=ix+a,j=iy+b,k=((i*7+j*89+seed)&511)*9;
    if(T[k]!==i||T[k+1]!==j||T[k+2]!==seed||T[k+3]!==cellAge)redSite(i,j,size,jit,seed,rad,k,find);
    const w=T[k+4],u=x-T[k+5],v=y-T[k+6],c=T[k+7],s=T[k+8];
    if(!w||u*u+v*v>reach*reach)continue;
    const h=hi(i,j,seed+1),q=redCut(u*c+v*s,v*c-u*s,px,rad,h,w/rad),t=(h&255)/255;
    if(px<CELL_PX&&(q>0||cellTry)&&!cellAsk(i,j,seed,u,v,0.92*rad,0.92*w*(0.985-0.51*t*t),c,s,x!==gX||y!==gY))continue;
    m=mx(m,q)
  }
  return m
}
// Put such a site on the middle of its channel or, where that is wide, no nearer to the wall than `spare` um. way(x,y) passes 0 at the middle and reaches
// wayOut at the wall, in any measure. Sites move from one side only, or cells of both sides would come to lie there two abreast. Returns the room to
// the wall in um, 0 for a site out of reach.
let wayOut=0;
function redMid(x,y,way,spare){
  for(let n=0;n<4;n++){
    const c=way(x,y),out=wayOut,a=2.5*(way(x+0.4,y)-c),b=2.5*(way(x,y+0.4)-c),g=hyp(a,b)+1e-9,d=c/g,half=out/g,to=mx(0,half-spare);
    if(abs(d)<to+0.25){redX=x;redY=y;redC=-b/g;redS=a/g;return half-abs(d)}
    if(d>half+2.6||d<0)return 0;
    x-=(d-to)*a/g;y-=(d-to)*b/g
  }
  return 0
}
// The same in single file along the side that two units share, as unitBorder leaves it in vB, vNx, vNy: in slots of `pitch` um, occ of 256 of them filled.
// Where the channel narrows or meets another, a cell is whole or absent.
function redFile(x,y,px,pitch,occ,rad,slim,seed){
  const q=x*vNy-y*vNx,g=q<0?-1:1,s=vNx<0||vNx===0&&vNy<0?-1:1,t=g*q/pitch,k=floor(t),z=hi(k,0,seed);
  if((z&255)>=occ)return 0;
  const u=pitch*(t-k-0.5)+((z>>>8&255)/255-0.5)*mx(0,pitch-2.2*rad),m=redCut(u,s*vB,px,rad,z,slim);
  if(px<CELL_PX&&(m>0||cellTry)&&!cellAsk(k,0,seed,u*g*vNy-vB*vNx,-u*g*vNx-vB*vNy,rad,0.8*rad*slim,g*vNy,-g*vNx,true))return 0;
  return m
}
