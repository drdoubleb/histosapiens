// ===== which hepatocyte? =====
// The nuclei of normal and medical liver stand where the plates have room for them (plateFit). Each place goes to the nearest one, unless a sinusoid lies
// between them. The tumors have sheets of their own: see sheetHome.
let hepK=0,hepD=0,hepB=0,hepM=0,hepQ=0,hepPlain=0;   // hepPlain: the cell with the nearest nucleus, where hepOwn has been asked
// The cells in and around a square, kept for 16 squares. Of each: the square, cellAge and plateGen, how many cells with a nucleus there are, how many
// with those without one (see hepOwn), -1 if they have not been asked for, and 1 if all know how far they reach. hepN: their slots in livPlates,
// hepF: where their lines begin in seeF, hepXY: their middles, hepGap: twice the distances between them
const hepSq=new Int32Array(16*7).fill(-1),hepN=new Int32Array(16*18),hepF=new Int32Array(16*18),hepXY=new Float64Array(16*36),hepGap=new Float64Array(16*324);
function hepPut(n,k){hepN[n]=k;hepF[n]=k/HEPN*SEE*SEEN;hepXY[2*n]=livPlates[k+3];hepXY[2*n+1]=livPlates[k+4]}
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
// The first sixteen are always taken, the others only where the line between the stops of their neighbors runs through tissue, as in a corner of the plate.
// Lines from stop to stop enclose what belongs to the cell. A place beyond them costs the cell something, in um2 as the square of a distance. Behind a
// sinusoid the cost rises steeply, by SEC2 for each time that the place is farther off than the stop. Where the sinusoid ends, a way leads around it. Then
// the cost is that of the longer way, and the more it turns back the more is added: SEC1 for each um, or SEC0 around a sinusoid that is open nowhere. So the
// border between two cells starts at the end of a sinusoid, but a wall that only bulges does not bend it.
// A wall that bulges hides a pocket behind it. That is reached in the same way, up to the wall there.
// seeF holds SEEN numbers for each direction between two looks: the slope of the cost and minus the cost in the middle of the cell, and where the numbers
// for the nearest end of this sinusoid on either side stand, or -1. If a sinusoid ends in this direction, the next three are the place of its last stop and
// what is added for each um, and the last three say how steeply the cost rises beyond the pocket.
// seeE: how many of the lines cross a plate instead of following a sinusoid, and for each (twelve at most) where it begins, its direction, how fast the
// cost rises beyond it, for each um, and its distance from the middle, by which they are sorted
// seeR: within this many um2, as the square of a distance, every place is free
const SEE=64,SEEN=11,SEER=23,SEC0=15,SEC1=120,SEC2=7200,seeF=new Float32Array(1024*SEE*SEEN),seeE=new Float32Array(1024*73),seeR=new Float32Array(1024);
const seeX=[],seeY=[];for(let n=0;n<SEE;n++){const w=(n&15)/16,q=n>>4;seeX.push([1-w,-w,w-1,w][q]);seeY.push([w,1-w,-w,w-1][q])}
// The depth around a place, for many looks. Where no tract, capsule, mass or fourth lobule is in reach, only the course of the sinusoids counts. (Droplets
// and swollen cells can only close one.)
function seeDepth(x,y){
  if(livEdge(x,y,hepO)<26+SEER+9)return livDepth;
  voro3(x,y,1150,0.55,63);if(vF3-vF2<2*SEER+18)return livDepth;
  const a=x-vDx,b=y-vDy,c=x-wDx,d=y-wDy;
  return (X,Y)=>{const p=X-a,q=Y-b,s=X-c,t=Y-d,e=hyp(p,q),f=hyp(s,t);return e<f?sinusDepth(X,Y,p,q,e,f-e,s,t):sinusDepth(X,Y,s,t,f,e-f,p,q)}
}
// How far it is from (x,y) in the direction (u,v) to the first place with less than 0.6 um of plate, -1 if there is none within s um. p, q: the depth at both
// ends. It changes by up to 2.2 for each um, so only between shallow places can a sinusoid hide that is open over a fraction of a um.
function seeThin(at,x,y,u,v,s,p,q){
  if(s<0.1||p+q-2.2*s>=1.2)return -1;
  const h=s/2,X=x+h*u,Y=y+h*v,m=at(X,Y);if(m<0.6)return h;
  let t=seeThin(at,x,y,u,v,h,p,m);if(t>=0)return t;
  t=seeThin(at,X,Y,u,v,h,m,q);return t<0?t:h+t
}
// One look: 1/(|x|+|y|) of its stop, 0 if nothing stops it within SEER um. seeD: the depth there. D: the depth at the start
let seeD=9;
function seeLook(at,x,y,n,D){
  const l=hyp(seeX[n],seeY[n]),u=seeX[n]/l,v=seeY[n]/l;let t=mx(1.2,0.65*D),s=0,p=D;seeD=9;
  while(t<SEER){
    let d=at(x+t*u,y+t*v);
    if(d>=0.6){
      const g=seeThin(at,x+s*u,y+s*v,u,v,t-s,p,d);if(g<0){s=t;p=d;t+=mx(0.7,0.65*d);continue}
      t=s+g;d=at(x+t*u,y+t*v)}
    for(let m=0;m<4;m++){const e=at(x+(t+0.8)*u,y+(t+0.8)*v);if(e>=d)break;d=e;t+=0.8}
    // Where the bends stretch a plate its depth can stay low without a sinusoid (see sheetSharp).
    if(d>0.1){const X=x+t*u,Y=y+t*v,g=hyp(at(X+0.5,Y)-d,at(X,Y+0.5)-d)/0.5;if(g<0.8&&d>mx(0.16,g)){s=t;p=d;t+=0.8;continue}}
    seeD=d;return l/t}
  return 0
}
function seeFit(k){
  const x=livPlates[k+3],y=livPlates[k+4],o=k/HEPN*SEE*SEEN,F=seeF,E=k/HEPN*73,at=seeDepth(x,y),D=at(x,y),L=[],M=[],far=[],edges=[];
  // L: the stops, M: the depth there, wall: whether the line to the next stop is known to follow a sinusoid
  const wall=new Uint8Array(SEE);let near=SEER*SEER;
  for(let n=0;n<SEE;n+=4){L[n]=seeLook(at,x,y,n,D);M[n]=seeD}
  for(let i=2;i;i>>=1)for(let n=i;n<SEE;n+=2*i){
    const a=n-i,b=n+i&63,p=L[a],q=L[b],f=(p+q)/2;L[n]=f;M[n]=mn(M[a],M[b]);if(!f)continue;
    if(p&&q&&(wall[a]||at(x+seeX[n]/f,y+seeY[n]/f)<0.6))wall[a]=wall[n]=1;else{L[n]=seeLook(at,x,y,n,D);M[n]=seeD}}
  // A thin sinusoid is broken here and there. Between two looks that it stops, up to seven others do not pass, unless the plate is open for one of them.
  for(let n=0;n<SEE;n++){
    const p=L[n];if(!p)continue;let m=1;while(m<9&&L[n+m&63]<0.62*p)m++;
    const q=L[n+m&63];if(m<2||m>8||q>1.6*p)continue;
    let w=0;for(let i=1;i<m&&w<1;i++){
      const g=n+i&63,f=p+(q-p)*i/m,u=seeX[g]/f,v=seeY[g]/f,l=hyp(u,v);let d=99;
      for(let t=-1.6;t<2;t+=0.8)d=mn(d,at(x+u*(1+t/l),y+v*(1+t/l)));
      w=mx(w,d)}
    if(w<1)for(let i=0;i<m;i++){wall[n+i&63]=0;if(i){L[n+i&63]=p+(q-p)*i/m;M[n+i&63]=w}}}
  for(let n=0;n<SEE;n++){
    const g=n+1&63,p=L[n],q=L[g],c=o+SEEN*n;far.push(0);
    F[c]=F[c+1]=0;F[c+2]=1e6;F[c+3]=F[c+4]=-1;if(!p&&!q)continue;
    // From the nearer stop (u, v) the line goes on in the direction (U, V). Its hidden side is h.
    const a=p>q?n:g,b=p>q?g:n,f=mx(p,q),r=mn(p,q),u=seeX[a]/f,v=seeY[a]/f,s=r?seeX[b]/r-u:seeX[b],t=r?seeY[b]/r-v:seeY[b],l=hyp(s,t),U=s/l,V=t/l,h=U*v>V*u?1:-1,
      depth=(i,j)=>at(x+u+i*U-j*h*V,y+v+i*V+j*h*U);
    // Does the sinusoid end here? Then a way through the plate leads around it, from the look that passes to the side that is out of sight.
    const open=!wall[n]&&(depth(r?l/2:3.5,0)>=0.6||!r&&depth(7,0)>=0.6);
    for(let i=3.5;open&&i<8&&!far[n]&&!(r&&i>0.85*l);i+=3.5){
      const w=abs(((u+i*U)*seeY[b]-(v+i*V)*seeX[b])/(V*seeY[b]+U*seeX[b]));
      let e=9,on=w<9;
      for(let j=-0.8*w;j<4.6&&on;j+=1.1){
        const d=depth(i,j),J=j-1.1;on=d>=0.6&&(e===9||seeThin(at,x+u+i*U-J*h*V,y+v+i*V+J*h*U,-h*V,h*U,1.1,e,d)<0);e=d}
      if(on)far[n]=a===n?1:-1}
    // Or is there a pocket between this line and the wall?
    let W=0;if(open&&!far[n])for(const i of r?[l/2]:[3.5,7]){let j=0;while(j<4.6&&depth(i,j)>=0.6)j+=0.7;if(j<4.6)W=mx(W,j)}
    F[c+8]=F[c+9]=F[c+10]=0;if(W>0.6){far[n]=a===n?1:-1;W+=0.3;F[c+8]=-400*h*V;F[c+9]=400*h*U;F[c+10]=400*(h*(U*v-V*u)+W)}
    if(far[n]){
      // Is it open anywhere along the next looks?
      let z=f,G=SEC0;for(let m=0,w=a;m<16&&z;m++,w=w+(a===n?63:1)&63){if(L[w]<z/1.6||L[w]>1.6*z)break;if(M[w]<0.1){G=SEC1;break}z=L[w]}
      F[c+5]=u;F[c+6]=v;F[c+7]=G;
      // In this narrow direction the farther stop limits the cell, if there is one.
      if(r){F[c]=SEC2*r*[1,-1,-1,1][n>>4];F[c+1]=SEC2*r*[1,1,-1,-1][n>>4];F[c+2]=SEC2;near=mn(near,0.5/(r*r))}
      continue}
    // (A, B): the slope of (|x|+|y|)/that of the line
    const i=p-(n&15)*(q-p),j=i+16*(q-p),A=[i,-j,-i,j][n>>4],B=[j,i,-j,-i][n>>4];F[c]=SEC2*A;F[c+1]=SEC2*B;F[c+2]=SEC2;near=mn(near,1/(A*A+B*B));
    if(!open)continue;
    const w=mx(0,-u*U-v*V);edges.push([u,v,U,V,hyp(F[c],F[c+1]),hyp(u+w*U,v+w*V)])}
  edges.sort((a,b)=>a[5]-b[5]);seeE[E]=mn(12,edges.length);edges.slice(0,12).forEach((e,n)=>seeE.set(e,E+1+6*n));
  for(let n=0;n<SEE;n++){
    // (from look to look along one sinusoid, whose distance changes little)
    if(!far[n])for(let s=0;s<2;s++){
      let z=L[s?n+1&63:n];
      for(let m=1;m<17&&z;m++){const g=n+(s?m:-m)&63,q=L[s?g+1&63:g];if(far[g]===(s?1:-1)){F[o+SEEN*n+3+s]=o+SEEN*g;break}if(q<z/1.6||q>1.6*z)break;z=q}}}
  livPlates[k+8]=1;seeR[k/HEPN]=near
}
// What the place (u,v) from the middle of a cell costs it. (seU, seV): the slope of the cost. o: where the numbers of the cell begin
let seU=0,seV=0;
function seeCost(o,u,v){
  const F=seeF,l=abs(u)+abs(v),n=o+SEEN*((l>0?16*(v>=0?u>=0?v/l:1-u/l:u<0?2-v/l:3+u/l):0)&63);let e=F[n]*u+F[n+1]*v-F[n+2];
  seU=seV=0;if(e<=0)return 0;
  seU=F[n];seV=F[n+1];
  for(let i=n+3;i<n+5;i++){
    const a=F[i];if(a<0)continue;
    // to the end (p, q), t um away, and r um on from there, s of them in the same direction
    const p=F[a+5],q=F[a+6],G=F[a+7],x=u-p,y=v-q,t=sqrt(p*p+q*q),r=sqrt(x*x+y*y)+1e-6,s=(x*p+y*q)/t,w=t+r,c=w*w-u*u-v*v+G*(r-s);
    const z=mx(0,F[a+8]*u+F[a+9]*v-F[a+10]);
    if(c+z<e){e=c+z;seU=2*(w*x/r-u)+G*(x/r-p/t);seV=2*(w*y/r-v)+G*(y/r-q/t);if(z){seU+=F[a+8];seV+=F[a+9]}}}
  return e
}
// ----- whole cells -----
// A square without a nucleus has a cell as well, cut beside its nucleus. It counts only where no other cell is near or none can reach (HEPF, in um2), and
// it has to be clearly nearer to its own middle than any cell with a nucleus (BAREM), or it would be a splinter. livPlates+8: 1 it stands, 2 it does not
const HEPF=300,BAREM=220;
// What no cell reaches for less than HEPX um2 is a sliver between sinusoids, or their dead end. It belongs to a cell cut far from its nucleus, hepNone.
const HEPX=850,hepNone=1024*HEPN;livPlates.set([-1301,-23,0,0,0,99,99,0,1,2],hepNone);   // (a pair of numbers that makes it average in every respect)
function bareFit(k){
  const C=livPlates,i=C[k],j=C[k+1],a=(i+0.5)*20,b=(j+0.5)*20,x=0.8*a-0.6*b,y=0.6*a+0.8*b,at=seeDepth(x,y);let e=2.2,on=false;
  for(let p=0;p<9;p++){
    const u=6.4*(p%3-1),v=6.4*(floor(p/3)-1),X=x+0.8*u-0.6*v,Y=y+0.6*u+0.8*v,d=mn(8,at(X,Y));if(d<=e+0.1||!bareRoom(i,j,X,Y))continue;
    e=d;C[k+3]=X;C[k+4]=Y;on=true}
  if(on)seeFit(k);else C[k+8]=2
}
function bareRoom(i,j,X,Y){
  const C=livPlates,p=X+1.7*waveX(6,X*0.079+11,Y*0.079),q=Y+1.7*waveY(7,Y*0.079+57,X*0.079);
  for(let t=-1;t<=1;t++)for(let s=-1;s<=1;s++){
    const l=plateAt(i+s,j+t);if(!C[l+2])continue;if(!C[l+8])seeFit(l);
    const u=p-C[l+3],v=q-C[l+4],d=u*u+v*v;if(d<HEPF+BAREM&&d+seeCost(l/HEPN*SEE*SEEN,X-C[l+3],Y-C[l+4])<HEPF+BAREM)return false}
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
// The owner of a place, as its number among the cells around the square h, -1 for hepNone. Leaves for hepOwn what each cell offers (hepDs), the best offer
// (skE), how many cells were compared (skN), whether those without a nucleus are among them, and which have been asked, a bit for each.
// skA: from which offer on those without a nucleus have to be known
let skE=0,skN=0,skAll=false,skKnown=0,skA=0;
function hepSeek(h,x,y,X,Y){
  const D=hepDs,C=hepXY,N=18*h,o=36*h;let n=hepSq[7*h+4],m=-1,e=1e9,all=false,known=0;
  for(let c=0;c<n;c++){const u=X-C[o+2*c],v=Y-C[o+2*c+1],f=D[c]=u*u+v*v;if(f<e){e=f;m=c}}
  hepPlain=m<0?-1:hepN[N+m];
  // The nearest cell that reaches this place. None of the others can come before it.
  for(;;){
    if(e>skA&&!all){
      const t=hepSq[7*h+5]<0?bareNear(h):hepSq[7*h+5];
      for(let c=n;c<t;c++){const u=X-C[o+2*c],v=Y-C[o+2*c+1],f=D[c]=u*u+v*v+HEPF;if(f<e){e=f;m=c}}
      n=t;all=true}
    if(e>HEPX){m=-1;e=HEPX;break}
    if(known>>m&1)break;
    known|=1<<m;if(e<seeR[hepN[N+m]/HEPN]){hepU[m]=hepV[m]=0;break}   // (e is the square of the distance, or that and HEPF)
    if(!hepAsk(m,hepF[N+m],x-C[o+2*m],y-C[o+2*m+1]))break;
    e=1e9;for(let c=0;c<n;c++)if(D[c]<e){e=D[c];m=c}}
  skE=e;skN=n;skAll=all;skKnown=known;return m
}
function hepBeyond(h,x,y,X,Y,d,u,v){d+=0.7;return hepSeek(h,x+d*u,y+d*v,X+d*u,Y+d*v)}   // the owner a little farther than d um away
// Does the border that hepOwn has found, hepB um away in the direction (hepTx, hepTy), run in an open sinusoid or right beside one? There the cells do not
// touch. lx...: as in sinusDepth. k: how much livSharp has raised the depth here
let hepTx=0,hepTy=0;
function hepAcross(x,y,lx,ly,wx,wy,k){
  const at=t=>{const u=hepB+t,a=u*hepTx,b=u*hepTy,p=lx+a,q=ly+b,s=wx+a,v=wy+b,e=hyp(p,q),f=hyp(s,v);return k*(e<f?sinusDepth(x+a,y+b,p,q,e,f-e,s,v,8):sinusDepth(x+a,y+b,s,v,f,e-f,p,q,8))},c=at(0);
  if(c<0.3||c>2.1)return c<0.3;   // (it changes by up to 2.2 for each um)
  for(let n=-1;n<2;n+=2){const e=at(0.8*n);if(e<0.3||c+e<2.36&&at(0.4*n)<0.3)return true}
  return false
}
function hepOwn(x,y,far=2.2,reach=0){
  const X=x+1.7*waveX(6,x*0.079+11,y*0.079),Y=y+1.7*waveY(7,y*0.079+57,x*0.079),C=hepXY,D=hepDs,p=(0.8*X+0.6*Y)/20,q=(0.8*Y-0.6*X)/20,
    i=floor(p),j=floor(q),h=hepNear(i,j),N=18*h,o=36*h;
  if(!hepSq[7*h+6])hepReady(h);
  const from=mx(0,sqrt(HEPF)-far);skA=from*from;
  const m=hepSeek(h,x,y,X,Y),e=skE,n=skN,all=skAll,none=m<0;let known=skKnown;
  hepB=hepM=99;hepQ=0;if(none){livPlates[hepNone+3]=x;livPlates[hepNone+4]=y}
  hepK=none?hepNone:hepN[N+m];
  // (hepNone has its middle everywhere)
  const U=none?0:hepU[m],V=none?0:hepV[m],P=none?X:C[o+2*m],Q=none?Y:C[o+2*m+1],mine=!U&&!V,dx=X-P,dy=Y-Q,W=324*h+18*m;
  hepD=none?99:sqrt(dx*dx+dy*dy);let s=none?99:sqrt(hepD*hepD+HEPX-e)-hepD,g=9,G=SEC1,gu=0,gv=0;
  for(let c=0;c<n;c++)if(c!==m){const w=none?2*hyp(X-C[o+2*c],Y-C[o+2*c+1]):hepGap[W+c],f=D[c]-e;if(f<w*s)s=f/w}
  if(mine&&!none){ // the nearest line that ends the cell in the plate: g um away, in the direction (gu, gv), and the cost rises by G beyond it
    const L=seeE,E=hepK/HEPN*73,u=x-P,v=y-Q,r=sqrt(u*u+v*v);if(far<4)g=5;   // (no farther does it matter)
    for(let e=E+1,z=e+6*L[E];e<z&&L[e+5]-r<g;e+=6){
      const p=L[e+2],q=L[e+3];let a=L[e]-u,b=L[e+1]-v;const t=-a*p-b*q;if(t>0){a+=t*p;b+=t*q}
      const f=a*a+b*b;if(f<g*g){g=sqrt(f);G=L[e+4];gu=a;gv=b}}}
  if(s<far||g<far||!mine||known!==1<<m){
    // b: to the next cell z, in the direction (bu, bv), b2: to the second (cu, cv). l: to the place where one takes over beyond the line
    const steep=mine?0:hyp(U,V);let b=99,z=-1,bu=0,bv=0,b2=99,cu=0,cv=0,l=99;
    if(!none){const f=HEPX-e,u=2*dx+U,v=2*dy+V,w=hyp(u,v)+1e-9;b=mine?sqrt(hepD*hepD+f)-hepD:f/w;bu=u/w;bv=v/w;if(g<far)l=g+f/G}
    for(let c=0;c<n;c++)if(c!==m){
      let f=D[c]-e,r=0;
      if(!(known>>c&1)){
        // A cell that a sinusoid hides begins no nearer than halfway to its middle.
        r=f/((none?2*hyp(X-C[o+2*c],Y-C[o+2*c+1]):hepGap[W+c])+steep);if(r>=(b2<far?b2:far)&&(g>=far||g+f/G>=(l<far?l:far)))continue;
        known|=1<<c;hepAsk(c,hepF[N+c],x-C[o+2*c],y-C[o+2*c+1]);f=D[c]-e}
      const u=2*(P-C[o+2*c])+hepU[c]-U,v=2*(Q-C[o+2*c+1])+hepV[c]-V,w=hyp(u,v);r=mx(r,f/w);
      if(r<b){b2=b;cu=bu;cv=bv;b=r;z=c;bu=-u/w;bv=-v/w}else if(r<b2){b2=r;cu=-u/w;cv=-v/w}
      if(g<far){const t=g+f/G;if(t<l)l=t}}
    s=mn(s,mn(b,l));
    // Where a sinusoid has a say, look across: is there another cell, or does this one go on?
    const plain=z>=0&&mine&&!hepU[z]&&!hepV[z];
    if(!plain&&b<2.3&&hepBeyond(h,x,y,X,Y,b,bu,bv)===m){b=b2;bu=cu;bv=cv;if(b<2.3&&hepBeyond(h,x,y,X,Y,b,bu,bv)===m)b=99}
    if(plain&&!none&&z<hepSq[7*h+4]&&b<2&&b<=l)hepM=hyp(X-0.5*(P+C[o+2*z]),Y-0.5*(Q+C[o+2*z+1]));
    if(l<b){const u=gu/mx(1e-6,g),v=gv/mx(1e-6,g);if(l>=2.3||hepBeyond(h,x,y,X,Y,l,u,v)!==m){b=l;bu=u;bv=v}}
    hepB=b;hepTx=bu;hepTy=bv}
  if(reach>1&&s>far&&g>=far&&mine&&!none){
    // Beyond this square, and farther from the nucleus than that, other cells count.
    s=mn(s-far,20*mn(mn(p-i,1-p+i),mn(q-j,1-q+j)));if(!all)s=mn(s,from-hepD);
    hepQ=mx(0,mn(mn(s/1.85,(reach-0.6)/2.2),g-far))}
}
