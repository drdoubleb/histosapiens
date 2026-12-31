// ===== which hepatocyte? =====
// The nuclei of normal and medical liver stand where the plates have room for them (plateFit). Each place goes to the nearest one, unless a sinusoid lies
// between them. The tumors have sheets of their own: see sheetHome.
let hepK=0,hepD=0,hepB=0,hepM=0,hepQ=0,hepPlain=0;   // hepPlain: the cell with the nearest nucleus, where hepOwn has been asked
// The cells in and around a square, kept for 16 squares. Of each: the square, cellAge and plateGen, how many cells with a nucleus there are, how many
// with those without one (see hepOwn), -1 if they have not been asked for, and 1 if all know how far they reach. hepN: their slots in livPlates,
// hepF: where their lines begin in seeF, hepXY: their middles, hepGap: twice the distances between them
const hepSq=new Int32Array(16*7).fill(-1),hepN=new Int32Array(16*18),hepF=new Int32Array(16*18),hepXY=new Float64Array(16*36),hepGap=new Float64Array(16*324);
function hepPut(n,k){hepN[n]=k;hepF[n]=k/HEPN*SEE*5;hepXY[2*n]=livPlates[k+3];hepXY[2*n+1]=livPlates[k+4]}
function hepNear(i,j){
  const h=(i&3)+4*(j&3),H=7*h,Q=hepSq;
  if(Q[H]!==i||Q[H+1]!==j||Q[H+2]!==cellAge||Q[H+3]!==plateGen){
    let n=18*h;
    for(let t=-1;t<=1;t++)for(let s=-1;s<=1;s++){const k=plateAt(i+s,j+t);if(livPlates[k+2])hepPut(n++,k)}
    Q[H]=i;Q[H+1]=j;Q[H+2]=cellAge;Q[H+3]=plateGen;Q[H+4]=n-18*h;Q[H+5]=-1;Q[H+6]=0}
  return h
}
// The hepatocyte whose middle is nearest: its slot (hepK, -1 for none), the distance to that middle (hepD), to the border with the next cell (hepB)
// and to the middle of that border (hepM).
function hepCell(x,y){
  // The borders bend a little.
  const X=x+1.7*waveX(6,x*0.079+11,y*0.079),Y=y+1.7*waveY(7,y*0.079+57,x*0.079),C=hepXY,h=hepNear(floor((0.8*X+0.6*Y)/20),floor((0.8*Y-0.6*X)/20)),z=18*h+hepSq[7*h+4];
  let d=1e9,e=1e9,m=-1,n=-1;
  for(let k=18*h;k<z;k++){
    const u=X-C[2*k],v=Y-C[2*k+1],c=u*u+v*v;
    if(c<d){e=d;n=m;d=c;m=k}else if(c<e){e=c;n=k}}
  hepK=m<0?-1:hepN[m];hepD=sqrt(d);hepB=hepM=99;
  if(n>=0){
    const u=C[2*m]-C[2*n],v=C[2*m+1]-C[2*n+1];
    hepB=0.5*(e-d)/sqrt(u*u+v*v);
    if(hepB<2)hepM=hyp(X-0.5*(C[2*m]+C[2*n]),Y-0.5*(C[2*m+1]+C[2*n+1]))}
}
// ----- how far a cell reaches -----
// No sinusoid runs through a hepatocyte. From its middle SEE looks go out, evenly spaced in |x|+|y|, and each stops in the middle of the first sinusoid.
// Lines from stop to stop enclose what belongs to the cell. A place beyond them costs the cell something, in um2 as the square of a distance. Behind a
// sinusoid the cost rises steeply, by SEC2 for each time that the place is farther off than the stop. Beside the end of a sinusoid it rises slowly at
// first, by SEC1 for the first um and then faster (seeBend), so that a cell may bend around that a little.
// seeF holds five numbers for each direction between two looks: the slope of the cost and minus the cost in the middle of the cell, and where the numbers
// for the nearest end of this sinusoid on either side stand, -1 if it has none there, -2 if the end is here.
// seeE: how many of the lines cross a plate instead of following a sinusoid, and for each (twelve at most) where it begins, its direction, how fast the
// cost rises beyond it, for each um, and its distance from the middle, by which they are sorted
const SEE=32,SEER=23,SEC1=45,SEC2=7200,seeF=new Float32Array(1024*SEE*5),seeE=new Float32Array(1024*73);
const seeX=[],seeY=[];for(let n=0;n<SEE;n++){const w=(n&7)/8,q=n>>3;seeX.push([1-w,-w,w-1,w][q]);seeY.push([w,1-w,-w,w-1][q])}
// The depth around a place, for many looks. Where no tract, capsule, mass or fourth lobule is in reach, only the course of the sinusoids counts. (Droplets
// and swollen cells can only close one.)
function seeBend(r){return r+0.0123*r*r}   // r: SEC1 times the way around, in um
function seeRoot(c){return (sqrt(1+0.0492*mx(0,c))-1)/(0.0246*SEC1)}   // the way around, in um, that costs c
function seeDepth(x,y){
  if(livEdge(x,y,hepO)<26+SEER+9)return livDepth;
  voro3(x,y,1150,0.55,63);if(vF3-vF2<2*SEER+18)return livDepth;
  const a=x-vDx,b=y-vDy,c=x-wDx,d=y-wDy;
  return (X,Y)=>{const p=X-a,q=Y-b,s=X-c,t=Y-d,e=hyp(p,q),f=hyp(s,t);return e<f?sinusDepth(X,Y,p,q,e,f-e,s,t):sinusDepth(X,Y,s,t,f,e-f,p,q)}
}
function seeFit(k){
  const x=livPlates[k+3],y=livPlates[k+4],o=k/HEPN*SEE*5,F=seeF,E=k/HEPN*73,at=seeDepth(x,y),d0=mx(1.2,0.65*at(x,y)),L=[],end=[],edges=[];
  // L: 1/(|x|+|y|) of each stop, 0 where nothing stops the look within SEER um
  for(let n=0;n<SEE;n++){
    const l=hyp(seeX[n],seeY[n]),u=seeX[n]/l,v=seeY[n]/l;let t=d0,f=0;
    while(t<SEER){
      let d=at(x+t*u,y+t*v);
      if(d<0.6){
        for(let m=0;m<4;m++){const e=at(x+(t+0.8)*u,y+(t+0.8)*v);if(e>=d)break;d=e;t+=0.8}
        f=l/t;break}
      t+=mx(0.7,0.65*d)}
    L.push(f)}
  // A thin sinusoid is broken here and there. Between two looks that it stops, up to three others do not pass, unless the plate is open there.
  for(let n=0;n<SEE;n++){
    const p=L[n];if(!p)continue;let m=1;while(m<5&&L[n+m&31]<0.62*p)m++;
    const q=L[n+m&31];if(m<2||m>4||q>1.6*p)continue;
    for(let i=1;i<m;i++){
      const g=n+i&31,f=p+(q-p)*i/m,u=seeX[g]/f,v=seeY[g]/f,l=hyp(u,v);let d=99;
      for(let t=-1.6;t<2;t+=0.8)d=mn(d,at(x+u*(1+t/l),y+v*(1+t/l)));
      if(d<1.7)L[g]=f}}
  for(let n=0;n<SEE;n++){
    const g=n+1&31,p=L[n],q=L[g],c=o+5*n;end.push(false);
    F[c]=F[c+1]=0;F[c+2]=1e6;if(!p&&!q)continue;
    // (A, B): the slope of (|x|+|y|)/that of the line
    const i=p-(n&7)*(q-p),j=i+8*(q-p),A=[i,-j,-i,j][n>>3],B=[j,i,-j,-i][n>>3];F[c]=SEC2*A;F[c+1]=SEC2*B;F[c+2]=SEC2;
    // From the nearer stop (u, v) the line goes on in the direction (U, V). Its hidden side is h.
    const a=p>q?n:g,b=p>q?g:n,f=mx(p,q),r=mn(p,q),u=seeX[a]/f,v=seeY[a]/f,s=r?seeX[b]/r-u:seeX[b],t=r?seeY[b]/r-v:seeY[b],l=hyp(s,t),U=s/l,V=t/l,h=U*v>V*u?1:-1,
      tissue=(i,j)=>at(x+u+i*U-j*h*V,y+v+i*V+j*h*U)>=0.6;
    // Does the sinusoid end here? Then a way through the plate leads around it, from the look that passes to the side that is out of sight.
    for(let i=3.5;i<8&&!end[n]&&!(r&&i>0.85*l);i+=3.5){
      const w=abs(((u+i*U)*seeY[b]-(v+i*V)*seeX[b])/(V*seeY[b]+U*seeX[b]));
      end[n]=w<9;for(let j=-0.8*w;j<4.6&&end[n];j+=1.1)end[n]=tissue(i,j)}
    if(end[n]){const m=SEC1/hyp(A,B);F[c]=m*A;F[c+1]=m*B;F[c+2]=m}else if(!tissue(r?l/2:3.5,0)&&(r||!tissue(7,0)))continue;
    const w=mx(0,-u*U-v*V);edges.push([u,v,U,V,end[n]?SEC1:hyp(F[c],F[c+1]),hyp(u+w*U,v+w*V)])}
  edges.sort((a,b)=>a[5]-b[5]);seeE[E]=mn(12,edges.length);edges.slice(0,12).forEach((e,n)=>seeE.set(e,E+1+6*n));
  for(let n=0;n<SEE;n++)for(let s=0;s<2;s++){
    // (from look to look along one sinusoid, whose distance changes little)
    let a=end[n]?-2:-1,z=L[s?n+1&31:n];
    for(let m=1;m<9&&a===-1&&z;m++){const g=n+(s?m:-m)&31,p=L[s?g+1&31:g];if(end[g]&&p<z)a=o+5*g;else if(p<z/1.6||p>1.6*z)break;z=p}
    F[o+5*n+3+s]=a}
  livPlates[k+8]=1
}
// What the place (u,v) from the middle of a cell costs it. (seU, seV): the slope of the cost. o: where the numbers of the cell begin
let seU=0,seV=0;
function seeCost(o,u,v){
  const F=seeF,l=abs(u)+abs(v),n=o+5*((l>0?8*(v>=0?u>=0?v/l:1-u/l:u<0?2-v/l:3+u/l):0)&31);let e=F[n]*u+F[n+1]*v-F[n+2],w=n;
  seU=seV=0;if(e<=0)return 0;
  let k=1;
  if(F[n+3]===-2){k=1+0.0246*e;e=seeBend(e)}
  else for(let i=n+3;i<n+5;i++){const a=F[i];if(a>=0){const r=mx(0,F[a]*u+F[a+1]*v-F[a+2]),c=seeBend(r);if(c<e){e=c;w=a;k=1+0.0246*r}}}
  seU=k*F[w];seV=k*F[w+1];return e
}
// ----- whole cells -----
// A square without a nucleus has a cell as well, cut beside its nucleus. It counts only where no other cell is near or none can reach (HEPF, in um2), and
// it has to be clearly nearer to its own middle than any cell with a nucleus (BAREM), or it would be a splinter. livPlates+8: 1 it stands, 2 it does not
const HEPF=520,BAREM=280;
function bareFit(k){
  const C=livPlates,i=C[k],j=C[k+1],a=(i+0.5)*20,b=(j+0.5)*20,x=0.8*a-0.6*b,y=0.6*a+0.8*b;let e=2.2,on=false;
  for(let p=0;p<9;p++){
    const u=6.4*(p%3-1),v=6.4*(floor(p/3)-1),X=x+0.8*u-0.6*v,Y=y+0.6*u+0.8*v,d=mn(8,livDepth(X,Y));if(d<=e+0.1||!bareRoom(i,j,X,Y))continue;
    e=d;C[k+3]=X;C[k+4]=Y;on=true}
  if(on)seeFit(k);else C[k+8]=2
}
function bareRoom(i,j,X,Y){
  const C=livPlates,p=X+1.7*waveX(6,X*0.079+11,Y*0.079),q=Y+1.7*waveY(7,Y*0.079+57,X*0.079);
  for(let t=-1;t<=1;t++)for(let s=-1;s<=1;s++){
    const l=plateAt(i+s,j+t);if(!C[l+2])continue;if(!C[l+8])seeFit(l);
    const u=p-C[l+3],v=q-C[l+4],d=u*u+v*v;if(d<HEPF+BAREM&&d+seeCost(l/HEPN*SEE*5,X-C[l+3],Y-C[l+4])<HEPF+BAREM)return false}
  return true
}
function hepPairs(h,a,n){
  const o=36*h,C=hepXY;
  for(let c=a;c<n;c++)for(let m=0;m<=c;m++)hepGap[324*h+18*m+c]=hepGap[324*h+18*c+m]=2*hyp(C[o+2*c]-C[o+2*m],C[o+2*c+1]-C[o+2*m+1])
}
function hepReady(h){
  const n=hepSq[7*h+4];
  for(let c=18*h;c<18*h+n;c++)if(!livPlates[hepN[c]+8]){regKeep();seeFit(hepN[c]);regBack()}
  hepPairs(h,0,n);hepSq[7*h+6]=1
}
function bareNear(h){
  const i=hepSq[7*h],j=hepSq[7*h+1],a=hepSq[7*h+4];let n=a;
  for(let t=-1;t<=1;t++)for(let s=-1;s<=1;s++){
    const k=plateAt(i+s,j+t);if(livPlates[k+2])continue;
    if(!livPlates[k+8]){regKeep();bareFit(k);regBack()}
    if(livPlates[k+8]===1)hepPut(18*h+n++,k)}
  hepPairs(h,a,n);return hepSq[7*h+5]=n
}
// As hepCell, for whole cells. The distance to the next cell is right up to far um.
// reach: the depth in the plate, to find as well how far around the point the same cell is nearest and no border comes within far um (hepQ). The bend of
// the borders stretches a step by up to 1.81, that of the sinusoids by 2.2.
const hepDs=new Float64Array(18),hepU=new Float64Array(18),hepV=new Float64Array(18);
function hepAsk(c,o,u,v){const t=seeCost(o,u,v);hepU[c]=seU;hepV[c]=seV;hepDs[c]+=t;return t}
// The owner of a place, as its number among the cells around the square h, -1 for none. Leaves for hepOwn what each cell offers (hepDs), the best offer
// (skE), how many cells were compared (skN), whether those without a nucleus are among them, and which have been asked, a bit for each.
let skE=0,skN=0,skAll=false,skKnown=0;
function hepSeek(h,x,y,X,Y){
  const D=hepDs,C=hepXY,N=18*h,o=36*h;let n=hepSq[7*h+4],m=-1,e=1e9,all=false,known=0;
  for(let c=0;c<n;c++){const u=X-C[o+2*c],v=Y-C[o+2*c+1],f=D[c]=u*u+v*v;if(f<e){e=f;m=c}}
  hepPlain=m<0?-1:hepN[N+m];
  // The nearest cell that reaches this place. None of the others can come before it.
  for(;;){
    if(e>HEPF-80&&!all){
      const t=hepSq[7*h+5]<0?bareNear(h):hepSq[7*h+5];
      for(let c=n;c<t;c++){const u=X-C[o+2*c],v=Y-C[o+2*c+1],f=D[c]=u*u+v*v+HEPF;if(f<e){e=f;m=c}}
      n=t;all=true}
    if(m<0||known>>m&1)break;
    known|=1<<m;if(!hepAsk(m,hepF[N+m],x-C[o+2*m],y-C[o+2*m+1]))break;
    e=1e9;for(let c=0;c<n;c++)if(D[c]<e){e=D[c];m=c}}
  skE=e;skN=n;skAll=all;skKnown=known;return m
}
function hepBeyond(h,x,y,X,Y,d,u,v){d+=0.7;return hepSeek(h,x+d*u,y+d*v,X+d*u,Y+d*v)}   // the owner a little farther than d um away
function hepOwn(x,y,far=2.2,reach=0){
  const X=x+1.7*waveX(6,x*0.079+11,y*0.079),Y=y+1.7*waveY(7,y*0.079+57,x*0.079),C=hepXY,D=hepDs,p=(0.8*X+0.6*Y)/20,q=(0.8*Y-0.6*X)/20,
    i=floor(p),j=floor(q),h=hepNear(i,j),N=18*h,o=36*h;
  if(!hepSq[7*h+6])hepReady(h);
  const m=hepSeek(h,x,y,X,Y),e=skE,n=skN,all=skAll;let known=skKnown;
  hepB=hepM=99;hepQ=0;if(m<0){hepK=-1;return}
  hepK=hepN[N+m];
  const U=hepU[m],V=hepV[m],P=C[o+2*m],Q=C[o+2*m+1],mine=!U&&!V,W=324*h+18*m;let s=99,g=9,G=SEC1,gu=0,gv=0;
  for(let c=0;c<n;c++)if(c!==m){const w=hepGap[W+c],f=D[c]-e;if(f<w*s)s=f/w}
  if(mine){ // the nearest line that ends the cell in the plate: g um away, in the direction (gu, gv), and the cost rises by G beyond it
    const L=seeE,E=hepK/HEPN*73,u=x-P,v=y-Q,r=sqrt(u*u+v*v);if(far<4)g=5;   // (no farther does it matter)
    for(let e=E+1,z=e+6*L[E];e<z&&L[e+5]-r<g;e+=6){
      const p=L[e+2],q=L[e+3];let a=L[e]-u,b=L[e+1]-v;const t=-a*p-b*q;if(t>0){a+=t*p;b+=t*q}
      const f=a*a+b*b;if(f<g*g){g=sqrt(f);G=L[e+4];gu=a;gv=b}}}
  if(s<far||g<far||!mine||known!==1<<m){
    // b: to the next cell z, in the direction (bu, bv), b2: to the second. l: to the place where one takes over beyond the line
    const steep=mine?0:hyp(U,V);let b=99,z=-1,bu=0,bv=0,b2=99,l=99;
    for(let c=0;c<n;c++)if(c!==m){
      let f=D[c]-e,r=0;
      if(!(known>>c&1)){
        // A cell that a sinusoid hides begins no nearer than halfway to its middle.
        r=f/(hepGap[W+c]+steep);if(r>=(b2<far?b2:far)&&(g>=far||g+(G===SEC1?seeRoot(f):f/G)>=(l<far?l:far)))continue;
        known|=1<<c;hepAsk(c,hepF[N+c],x-C[o+2*c],y-C[o+2*c+1]);f=D[c]-e}
      const u=2*(P-C[o+2*c])+hepU[c]-U,v=2*(Q-C[o+2*c+1])+hepV[c]-V,w=hyp(u,v);r=mx(r,f/w);
      if(r<b){b2=b;b=r;z=c;bu=-u/w;bv=-v/w}else if(r<b2)b2=r;
      if(g<far){const t=g+(G===SEC1?seeRoot(f):f/G);if(t<l)l=t}}
    s=mn(s,mn(b,l));
    // Where a sinusoid has a say, look across: is there another cell, or does this one go on?
    const plain=z>=0&&mine&&!hepU[z]&&!hepV[z];
    if(!plain&&b<2.3&&hepBeyond(h,x,y,X,Y,b,bu,bv)===m)b=b2;
    if(plain&&z<hepSq[7*h+4]&&b<2&&b<=l)hepM=hyp(X-0.5*(P+C[o+2*z]),Y-0.5*(Q+C[o+2*z+1]));
    if(l<b&&(l>=2.3||hepBeyond(h,x,y,X,Y,l,gu/mx(1e-6,g),gv/mx(1e-6,g))!==m))b=l;
    hepB=b}
  const dx=X-P,dy=Y-Q;hepD=sqrt(dx*dx+dy*dy);
  if(reach>1&&s>far&&g>=far&&mine){
    // Beyond this square, and farther from the nucleus than that, other cells count.
    s=mn(s-far,20*mn(mn(p-i,1-p+i),mn(q-j,1-q+j)));if(!all)s=mn(s,20.9-hepD);
    hepQ=mx(0,mn(mn(s/1.85,(reach-0.6)/2.2),g-far))}
}
