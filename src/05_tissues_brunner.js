// ===== Brunner's glands: lobules of mucous acini and tubules in the submucosa of the duodenum =====
// The acini are the cells of a lattice. Each stands or not by its own middle, so none is cut. Septa divide them into lobules. They run, a little bowed and of uneven
// width, from each vessel of the submucosa (its lattice: see subClear) to the next, and some are missing, so the lobules differ in size. Beside the muscle a layer of
// loose tissue stays free, thicker in one place than in another. Here and there a duct lies in a septum.
const BRUS=520,BRUE=0.19,BRUH=0.12;   // (the lattice of the vessels, um; the tone of a lobule from far off: measured)
let bruThin=null,bruMx=0,bruMy=0,bruOff=false;   // (bruOff: a lesion has taken the acinus that stood here)
function bruDuctR(i,j){const h=h2(i,j,159);return h<0.45||h>0.66?0:13+15*h2(i,j,542)}   // the radius of the duct at a crossing of septa, where no vessel stands
// The nine crossings around a cell of that lattice (each with the radius of its duct or vessel) and the septa between them (one end, direction, length, bow and half
// width). Kept until a point of another cell is asked about.
const bruN=new Float64Array(36),bruE=new Float64Array(84);
let bruIx=1e9,bruIy=1e9,bruEn=0,bruVes=0;
function bruGrid(ix,iy){
  const N=bruN,E=bruE;let m=0;
  for(let n=0;n<9;n++){
    const i=ix+n%3,j=iy+(n/3|0),h=hi(i,j,158),k=4*n;
    N[k]=(i+0.5+((h&65535)/65536-0.5)*0.9)*BRUS;N[k+1]=(j+0.5+((h>>>16)/65536-0.5)*0.9)*BRUS;N[k+2]=bruDuctR(i,j);N[k+3]=h2(i,j,159)<0.45?22+50*h2(i,j,160):0}
  for(let n=0;n<9;n++)for(let e=0;e<2;e++){
    if(e?n>5:n%3===2)continue;
    const h=hi(2*(ix+n%3)+e,iy+(n/3|0),535);
    if((h&255)<56)continue;
    const k=4*n,q=e?k+12:k+4,u=N[q]-N[k],v=N[q+1]-N[k+1],l=hyp(u,v);
    E[m]=N[k];E[m+1]=N[k+1];E[m+2]=u/l;E[m+3]=v/l;E[m+4]=l;E[m+5]=((h>>>8&255)/255-0.5)*0.36*l;E[m+6]=1+10*(h>>>16&255)/255;m+=7}
  bruEn=m;bruIx=ix;bruIy=iy
}
// How far (um) a place lies from the nearest septum or duct, below 0 within it, and 130 if it is further. In bruVes: how far outside the nearest vessel.
function bruRoom(x,y){
  const ix=floor(x/BRUS)-1,iy=floor(y/BRUS)-1,N=bruN,E=bruE;
  if(ix!==bruIx||iy!==bruIy)bruGrid(ix,iy);
  let m=130,p=1e9;
  for(let k=0;k<36;k+=4){
    const a=x-N[k],b=y-N[k+1],d=a*a+b*b;
    if(d<12000){if(N[k+2])m=mn(m,sqrt(d)-N[k+2]-12);else if(N[k+3])p=mn(p,sqrt(d)-N[k+3])}}
  for(let k=0;k<bruEn;k+=7){
    const a=x-E[k],b=y-E[k+1],u=E[k+2],v=E[k+3],l=E[k+4],w=a*v-b*u,s=a*u+b*v;
    if(w>250||w< -250||s< -150||s>l+150)continue;
    const c=c01(s/l),q=4*c*(1-c),d=hyp(w+E[k+5]*q,s-c*l)-E[k+6]-9*(1-q);
    if(d<m)m=d}
  bruVes=p;return m
}
function bruFree(x,y,t){return 24+t*(0.03+0.34*vnoiseK(57,x/640,y/640,536)**2)}   // how much of a submucosa t um thick stays free beside the muscle
function bruStands(x,y){   // whether an acinus stands at (x,y), its own centre
  if(bruThin){const k=bruThin(x,y);if(k<1&&0.6*vnoise(x/420,y/420,533)+0.4*vnoise(x/150,y/150,534)>k*1.1-0.05)return false}   // (a lobule, or part of one, left out)
  tubeDepth(tbO,x,y,tbFA);
  if(tdGm-tdR<tbTm+24||tdG>tbEnd-bruFree(x,y,tbEnd-tbTm)||tdO<24)return false;   // (it belongs to the submucosa only if its centre does, and lies clear of a duct that runs through it: tdO)
  return bruRoom(x,y)>11&&subClear(x,y,27)   // (it makes room for the vessels of the submucosa too)
}
function bruK(k){return k>=1?1:k<=0?0:sstep(0.18,0.82,k)}   // (the share of the layer the kept lobules fill, for a given k: measured)
// Some acini run on into a neighbour, as a tubule cut lengthwise does. Partners are sought within blocks of two by two, and the passage between them has to be wide.
// Returns 0, or 1 + the place (0 to 8) of the partner among the cells around this one, whose middle is then at (bruMx,bruMy).
const bruPK=new Float64Array(256).fill(NaN),bruPV=new Int8Array(256);
function bruMate(i,j){
  const q=hi(i>>1,j>>1,541),e=q&1,n=e?j&1:i&1,k=(i+j*37)&255,key=i*65536+j;
  if((q>>>(n?16:8)&255)>140)return 0;
  const u=e?i&1?-1:1:0,v=e?0:j&1?-1:1,h=hi(i+u,j+v,531);
  bruMx=(i+u+0.5+((h&65535)/65536-0.5)*0.8)*38;bruMy=(j+v+0.5+((h>>>16)/65536-0.5)*0.8)*38;
  if(bruPK[k]!==key){
    const a=bruSides(i,j,v*3+u+4),f=bruW[a+25],b=bruSides(i+u,j+v,4-v*3-u);
    bruPK[k]=key;bruPV[k]=mn(f,bruW[b+25])>9?v*3+u+5:0}
  return bruPV[k]
}
// The outline of such an acinus: its sides towards the other seven cells around it (each a direction and how far off it lies), then the direction of the partner,
// how far off the line between the two is, the radius of the tubule, and how wide the passage is.
const bruQK=new Float64Array(128).fill(NaN),bruW=new Float64Array(128*26);
function bruSides(i,j,n){
  const k=(i*5+j*11)&127,at=k*26,key=(i*65536+j)*16+n,W=bruW;
  if(bruQK[k]===key)return at;
  bruQK[k]=key;
  const h0=hi(i,j,531),sx=((h0&65535)/65536-0.5)*0.8,sy=((h0>>>16)/65536-0.5)*0.8;let m=at,r=1e9,p=1e9;
  for(let q=0;q<9;q++)if(q!==4){
    const u=q%3-1,v=(q/3|0)-1,h=hi(i+u,j+v,531),dx=u+((h&65535)/65536-0.5)*0.8-sx,dy=v+((h>>>16)/65536-0.5)*0.8-sy,l=hyp(dx,dy);
    if(q===n){W[at+21]=dx/l;W[at+22]=dy/l;W[at+23]=l*19}
    else{W[m++]=dx/l;W[m++]=dy/l;W[m++]=l*19;if(l*19<r)r=l*19}}
  const l=W[at+23];
  for(let q=at;q<at+21;q+=3)p=mn(p,W[q+2]-l*(W[q]*W[at+21]+W[q+1]*W[at+22]));
  W[at+24]=r;W[at+25]=p;return at
}
function bruRim(x,y,at){   // depth of a point inside that outline
  const W=bruW,u=W[at+21],v=W[at+22];let b=1e9;
  for(let q=at;q<at+21;q+=3){const d=W[q+2]-W[q]*x-W[q+1]*y;if(d<b)b=d}
  const r=W[at+24],o=mx(0,(x*u+y*v>0?abs(x*v-y*u):hyp(x,y))-r);return b-0.6*o*o/r
}
// Its nuclei (kept where acinusN keeps them): at even steps along the wall, none where the lumen runs on into the partner.
function tubuleSet(at,i,j,K){
  const W=bruW,u=W[K+21],v=W[K+22],l=W[K+23],X=[],Y=[],r=[0],N=48;let len=0;
  for(let k=1;k<N;k++){   // (rays from the middle, from one side of the passage round to the other)
    const t=TAU*k/N,c=u*cos(t)-v*sin(t),s=v*cos(t)+u*sin(t),p=u*c+v*s,far=p>0.01?mn(60,l/p):60;
    if(bruRim(c*far,s*far,K)>2.6)continue;
    let a=0,b=far;for(let q=0;q<9;q++){const z=(a+b)/2;if(bruRim(c*z,s*z,K)>2.6)a=z;else b=z}
    const n=X.length;if(n){len+=hyp(c*a-X[n-1],s*a-Y[n-1]);r.push(len)}X.push(c*a);Y.push(s*a)}
  const n=mn(ACN,Math.max(3,Math.round(len/13.4))),sd=i*5+j;
  for(let k=0,e=1;k<ACN;k++){
    const p=at+6*k;
    if(k>=n){acVal[p]=acVal[p+1]=1e6;continue}
    const to=len*(k+0.5+0.4*(h2(k,sd,91)-0.5))/n;while(e<r.length-1&&r[e]<to)e++;
    const f=(to-r[e-1])/mx(1e-6,r[e]-r[e-1]),E=1.2;let x=mix(X[e-1],X[e],f),y=mix(Y[e-1],Y[e],f),z=0.9+0.2*h2(k,sd,93);
    let gx=bruRim(x+E,y,K)-bruRim(x-E,y,K),gy=bruRim(x,y+E,K)-bruRim(x,y-E,K);const g=hyp(gx,gy)||1;gx/=g;gy/=g;
    const w=(h2(k,sd,92)-0.5)*0.65;x+=gx*w;y+=gy*w;
    for(let q=0;q<14;q++){   // (it keeps clear of the wall, and on this side of the line between the two)
      let low=1e9,past=-1e9;
      for(let m=0;m<8;m++){const c=1.3*z*cos(m*PI/4),s=3.2*z*sin(m*PI/4),a=x+gx*c-gy*s,b=y+gy*c+gx*s;low=mn(low,bruRim(a,b,K));past=mx(past,a*u+b*v-l)}
      if(low>=1.45&&past<=-0.3)break;
      if(past>-0.3){x-=u*(past+0.4);y-=v*(past+0.4)}
      if(low<1.45){const c=mn(0.7,1.5-low);x+=gx*c;y+=gy*c}
      if(q>6)z*=0.93}
    acVal[p]=x;acVal[p+1]=y;acVal[p+2]=gx;acVal[p+3]=gy;acVal[p+4]=1.3*z;acVal[p+5]=3.2*z}
}
function bruWhat(x,y,i,j){   // what stands at an acinus: 0 nothing, -1 perhaps a duct, 1 an acinus by itself, more for one that runs on into a neighbour (1 + bruMate)
  if(!bruStands(x,y)){voro(x,y,BRUS,0.9,158);return vF<bruDuctR(vI,vJ)+36?-1:0}
  const m=bruMate(i,j);
  return m&&bruStands(bruMx,bruMy)?1+m:1
}
function bruDuctStands(x,y,i,j){   // a duct lies in the bed of the glands, and among them
  const R=bruDuctR(i,j);
  if(bruThin&&bruThin(x,y)<0.75)return false;
  return subStands(x,y,R)&&tdG<tbEnd-bruFree(x,y,tbEnd-tbTm)
}
function bruDuct(x,y,px){
  voro(x,y,BRUS,0.9,158);
  const i=vI,j=vJ,r=vF,dx=vDx,dy=vDy,R=bruDuctR(i,j),b=R-r,h=mn(9.6,0.6*R);
  if(b<=-8||!R||!unitOnce(i,j,543,x-dx,y-dy,bruDuctStands))return false;
  if(px<CELL_PX&&b<9)cellEdge=true;
  if(b<=0)return false;
  gLab='Brunner gland duct';
  if(b>h){oE+=0.05;return true}
  oE+=0.34;oH+=0.09+mix(0.2,ringN(atan2(dy,dx),r,b,0.44*h,Math.max(6,Math.round(TAU*(R-0.44*h)/7.8)),2.7,2.3,px,1.9,0.35,i*31+j),det(px,1.5,5));
  return true
}
// The lumen of an acinus (z: a number of its own, 0 to 1): closed in some, wide in a few. inr: how far its wall is off.
function bruLumen(z,inr){return z<0.28?0:z<0.84?1.3+3.4*(z-0.28):mn(8.5,inr-9.5)*(0.55+2.8*(z-0.84))}
// That of a tubule is a slit, widest about the middle of its length, which wavers a little. Both halves count along it from the line between them.
function bruSlit(dx,dy,i,j,n,K){
  const a=n%3-1,b=(n/3|0)-1,z=h2(2*i+a,2*j+b,548),u=bruW[K+21],v=bruW[K+22],l=bruW[K+23],q=l-dx*u-dy*v,g=a+b>0?-1:1,e=g*(dx*v-dy*u),s=q/(l*(0.85+0.5*z));
  if(z<0.2||s>=1||abs(e)>9)return false;
  const c=g*q,w=(z>0.85?5.6:3.6)*(0.35+0.65*z)*sqrt(1-s*s)*(0.6+0.8*vnoise(c/6+z*977,0.5,549));
  return abs(e-5*(vnoise(c/13+z*531,2.5,549)-0.5))<w
}
function bruTint(x,y){return 1+0.3*(vnoiseK(58,x/260,y/260,545)-0.5)}   // (mucus is paler in some lobules than in others)
// g, t: how deep the place lies in the submucosa, and how thick that is. k(x, y): where the glands thin out along the duodenum, how much of the submucosa they
// fill (1 to 0). They thin by lobules, in a slowly varying field. From far off the layer is the mix of the two, in the share of each.
function brunner(x,y,px,g,t,k){
  bruThin=k;
  if(px>=20){
    const q=k?bruK(k(x,y)):1;if(q<=0)return false;
    // The edge of a lobule is ragged, by the width of an acinus. Whole acini and the gaps between them still show as a grain.
    const e0=oE,h0=oH,w=sstep(160,50,px);let f=0.81,bare=true;
    if(w){
      const u=hyp(px,44),rag=60*(vnoise(x/46,y/46,551)-0.5),v=c01(0.5+(bruRoom(x,y)-15+rag)/u)*c01(0.5+(t-g-bruFree(x,y,t)+rag)/u);
      bare=v<1||bruVes<px;f=bare?mix(0.81,v*0.92+0.05,w):mix(0.81,1,w)}
    f*=q;
    if(bare||f<0.99){submucosa(x,y,px);if(gLab!=='Submucosa')return true}   // (a vessel lies in a septum, or makes room for itself)
    const a=f*(1+0.56*mn(1,36/px)*(vnoise(x/31,y/31,552)-0.5));
    oE=e0+(oE-e0)*(1-f)+BRUE*a*bruTint(x,y);oH=h0+(oH-h0)*(1-f)+BRUH*a;if(stainMode==='beta-catenin')oMarker=0.075*f;
    gLab=f>0.5?'Brunner glands':'Submucosa';return true}   // (the layer from far off, glands and the tissue between them: measured)
  voroB(x,y,38,0.8,531);
  const i=vI,j=vJ,dx=vDx,dy=vDy,r=vF,next=vNI-i+3*(vNJ-j)+4;let b=vB,inr=0,K=-1;   // (all before the next question, which overwrites them)
  if(bruOff)return false;
  const what=unitOnce(i,j,531,x-dx,y-dy,bruWhat);
  if(what<1)return what<0&&bruDuct(x,y,px);
  if(what>1){
    K=bruSides(i,j,what-2);inr=bruW[K+24];
    if(next===what-2)b=1e9;
    b=mn(b,bruRim(dx,dy,K))}
  else{inr=cellInr(i,j,38,0.8,531);const o=mx(0,r-inr);b-=0.6*o*o/inr}
  if(b<9&&px<CELL_PX)cellEdge=true;
  if(b<1.2)return false;
  gLab='Brunner glands';const tint=bruTint(x,y);
  if(b>6.6&&(K>=0?bruSlit(dx,dy,i,j,what-2,K):r<10&&r*(0.82+0.36*vnoise(dx/5+i*3.1,dy/5+j*2.3,550))<bruLumen(h2(i,j,546),inr))){const w=det(px,3,9);oE+=mix(0.135*tint,0.05,w);oH+=0.17*(1-w);return true}   // (too small to show from further off)
  oE+=0.14*tint*(0.9+0.2*h2(i,j,547))*(1+0.5*(vnoise(x/2.2,y/2.2,532)-0.5));
  bruOpen=K;oH+=0.08+mix(0.09,px<5?acinusN(dx,dy,i,j,38,0.8,531,2.6,1.3,3.2,px,1.9,0.2):0,det(px,1.5,5));bruOpen=-1;
  if(stainMode==='beta-catenin')bcAcinus(dx,dy,((i+37*j)&255)*6*ACN,px);
  return true;
}
