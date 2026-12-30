// ===== desmoid fibromatosis of the mesentery =====
// The tumor of familial adenomatous polyposis, in the mesentery of the ileum below the root. It has pushed two loops apart and down, surrounds the
// vessels that led to them, runs out between the fat cells at its edge and grows into the muscle coat of the nearer loop. Only the female section
// has it. In the male two more loops of ileum lie where the mass has pushed these.
// The nearer loop goes just so far that its invaded wall lies where its opposite wall was, and Normal shows the same coats in that field.
const DML=[[7,-11,18.5],[8,7.4,16.5]],DMN=[24.5,5];   // the loops it moves (their place in the list) and the node, and how far each goes, mm
let dmO=null,dmLp=null,dmFr=null,dmVe=null;    // the mass, the outline of the lumen of the loop it grows into, those of the other loops nearby, and the vessels it surrounds
function addMesentericDesmoid(){
  const o=NEW(add('Mesentery',SP([[-53.2,783.4],[-50.6,785.6],[-48.2,787.6],[-44,789.4],[-38,790],[-33,789.6],[-29.6,793.6],[-28.1,799.6],[-27.6,805.4],[-27.7,810],[-29.4,812.2],[-32,812.6],
    [-34.5,813.7],[-36.6,815.5],[-37.9,817.3],[-40.8,820.8],[-45.6,822.7],[-50.5,821.8],[-55,818.6],[-59.5,814.4],[-64,809.8],[-67.8,805.6],[-69.9,800],[-69.2,793],[-65.8,788.6],[-60.5,786.9],[-56,785.6]],2.6,true,0.4),1.75,dmMass,{path:'desmoid-mesentery',sex:0}));
  ORG.pop();ORG.splice(ORG.indexOf(S.loops[0]),0,o);dmO=o;
  const [i,dx,dy]=DML[1];dmLp=shiftS(S.loops[i].sh,dx,dy);
  dmFr=[S.loops[4].sh,S.loops[5].sh,shiftS(S.loops[7].sh,DML[0][1],DML[0][2])];
  dmVe=ORG.filter(v=>v.fn===vessel&&(v.name==='Ileal artery'||v.name==='Ileal vein')&&v.sh.bx0>-70&&v.sh.bx1<-28&&v.sh.by0>786&&v.sh.by1<796&&!v.sex)
}
function dmShift(o,dx,dy,more){return Object.assign({},o,{sh:shiftS(o.sh,dx,dy),x0:o.x0+dx,x1:o.x1+dx,y0:o.y0+dy,y1:o.y1+dy},more)}
// The loops, their mesenteric border and the slit round each, and the node. In the male they stay where they were.
function dmMoved(){
  const L=S.loops,to=new Map(DML.map(([i,dx,dy])=>[L[i],[dx,dy]])),v=[];
  const n=S.loopNode;v.push([n,[dmShift(n,DMN[0],DMN[1],{sex:0,hil:[n.hil[0]+DMN[0],n.hil[1]+DMN[1],n.hil[2],n.hil[3]]}),Object.assign({},n,{sex:1})]]);
  const os=S.folds.os.map(c=>{
    const t=c.loop&&to.get(c.loop);
    if(!t)return c;
    const [dx,dy]=t,b=c.bx,sh=shiftS(c.sh,dx,dy),
      // Where the mass has grown onto the loop no slit is left.
      m=c.loop===L[DML[1][0]]?(X,Y)=>c.m(X-dx,Y-dy)*sstep(-900,-1900,-1000*sdf(dmO.sh,X,Y)):(X,Y)=>c.m(X-dx,Y-dy);
    return Object.assign({},c,{sh,sex:0,m,bx:[b[0]+dx,b[1]+dy,b[2]+dx,b[3]+dy]})}),
    old=S.folds.os.filter(c=>c.loop&&to.has(c.loop)).map(c=>Object.assign({},c,{sex:1}));
  for(const [o,[dx,dy]] of to)v.push([o,[dmShift(o,dx,dy,{sex:0,seroAt:os.find(c=>c.loop===o).m}),Object.assign({},o,{sex:1})]]);
  for(const o of S.folds.R){
    const b=[o.sh.bx0-1,o.sh.by0-1,o.sh.bx1+1,o.sh.by1+1],c=os.concat(old).filter(c=>c.bx[0]<b[2]&&c.bx[2]>b[0]&&c.bx[1]<b[3]&&c.bx[3]>b[1]);
    v.push([o,Object.assign({},o,{pcO:c,pcSt:null,pcOt:null})])}
  return v
}
// ----- the edge in the fat -----
// How far (um) the tumor has passed a place (negative ahead of it). It runs along the septa of the fat and leaves cells behind, singly and in groups.
const DME=2600;                             // deeper than this in the mass no fat is left
function dmFront(x,y){
  const X=x/1000,Y=y/1000,e=-1000*sdf(dmO.sh,X,Y);
  if(e>DME)return e;
  let L=e+2100*(vnoise(x/2500,y/2500,43201)-0.5)+2000*(vnoise(x/400,y/400,43202)-0.5)-3500*sstep(-900,-1650,e);
  // It stops short of the surface of the other loops.
  for(let i=0;i<3;i++){const q=1000*sdf(dmFr[i],X,Y)-1810;if(q<L)L=q}
  const q=1000*sdf(dmLp,X,Y)-1550;
  if(q>-60&&q<900)L=mn(L,q-260+3500*sstep(-90,40,dmInto(dmAlong(X,Y))));
  return L
}
// The fat cells, as fatLob draws them. For each seed: i, j, middle, lobule (NaN if it lies in a septum), how far the tumor has passed it, and whether
// it borders on tumor (1), on fat only (0) or has not been asked (-1).
let dmSe=null;
const DMS=64*64;
function dmSeed(i,j){
  const k=((i&63)+64*(j&63))*7,T=dmSe;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,11),u=(i+0.5+((h&65535)/65536-0.5)*0.9)*84,v=(j+0.5+((h>>>16)/65536-0.5)*0.9)*84,own=fatLobule(u,v),b=vBS;
  T[k]=i;T[k+1]=j;T[k+2]=u;T[k+3]=v;T[k+4]=b>20?own:NaN;T[k+6]=-1;
  T[k+5]=dmFront(u,v)+470*exp(-b*b/22000)+70-560*h2(i,j,43203)**2;return k
}
function dmOpen(){
  if(dmSe)return;
  dmSe=new Float64Array(DMS*7).fill(NaN);dmBu=new Float64Array(1024*6).fill(NaN);
  retainGeometry('desmoid-mesentery',()=>{dmSe=dmBu=null;if(PL[1]&&PL[1].indexedCase&&PL[1].indexedCase.id==='desmoid-mesentery')PL[1].indexedCase=PL[1].caseIndex=null})
}
// What the fat is at a point. 0: tumor. 1: as in Normal. 2: a fat cell with tumor beside it. dmRm: for tumor, um to the nearest fat that is left, and
// (dmGx,dmGy) the way along it.
let dmRm=0,dmGx=0,dmGy=1,dmCk=0,dmCb=0;
const dmLs=new Int32Array(25);
function dmFat(x,y,room){
  const own=fatLobuleAt(x,y),b=vBS,nx=vNx,ny=vNy,I=floor(x/84),J=floor(y/84),T=dmSe,septum=b<13.5;let n=0,best=1e9,m=-1,other=1e9;
  dmRm=120;dmGx=-ny;dmGy=nx;
  const L=septum||room&&b<150?dmFront(x,y)+470:1e4;
  if(septum&&L<=0)return 1;
  for(let j=J-2;j<=J+2;j++)for(let i=I-2;i<=I+2;i++){
    const k=dmSeed(i,j);
    if(T[k+4]!==own){if(T[k+5]<0&&T[k+4]===T[k+4]&&hyp(x-T[k+2],y-T[k+3])<130)other=b+13.5;continue}
    dmLs[n++]=k;const u=x-T[k+2],v=y-T[k+3],d=u*u+v*v;if(d<best){best=d;m=k}}
  if(m<0){dmRm=mn(other,L/1.6);return 0}
  dmCk=m;dmCb=best;
  if(!septum&&T[m+5]<0)return dmBeside(m)?2:1;
  if(!room)return 0;
  if(septum&&T[m+5]<0)dmRm=13.5-b;
  else for(let q=0;q<n;q++){
    const k=dmLs[q];if(T[k+5]>=0)continue;
    const u=T[k+2]-T[m+2],v=T[k+3]-T[m+3],l=hyp(u,v),r=((x-T[k+2])**2+(y-T[k+3])**2-best)/(2*l);
    if(r<dmRm){dmRm=r;dmGx=-v/l;dmGy=u/l}}
  dmRm=mn(dmRm,mn(other,L/1.6));return 0
}
// Does this fat cell touch tumor, across from another cell or in the septum beside it?
function dmBeside(m){
  const T=dmSe;
  if(T[m+6]<0){
    const i=T[m],j=T[m+1],own=T[m+4];let r=0;
    for(let b=-1;b<=1&&!r;b++)for(let a=-1;a<=1;a++){
      const k=dmSeed(i+a,j+b);
      if(T[k+4]===own&&T[k+5]>=0){r=1;break}}
    if(!r){const x=T[m+2],y=T[m+3];fatLobule(x,y);const b=vBS;if(b<130&&dmFront(x+vNx*b,y+vNy*b)+470>0)r=1}
    T[m+6]=r}
  return T[m+6]
}
// A fat cell among tumor: rounder, with collagen in the corners. (After dmFat, which leaves its seed in dmCk.)
function dmFatCell(x,y,px){
  const T=dmSe,m=dmCk,own=T[m+4],I=floor(x/84),J=floor(y/84),dx=x-T[m+2],dy=y-T[m+3],best=dmCb;
  fatLobuleAt(x,y);
  let d=vBS-13.5,sum=d<30?exp(-d/10)-0.049787:0;
  for(let j=J-2;j<=J+2;j++)for(let i=I-2;i<=I+2;i++){
    const k=dmSeed(i,j);if(k===m||T[k+4]!==own)continue;
    const u=x-T[k+2],v=y-T[k+3],r=(u*u+v*v-best)/(2*hyp(u-dx,v-dy));
    if(r<d)d=r;if(r<30)sum+=exp(-r/10)-0.049787}
  fcPX=x;fcPY=y;fcS=10;fcI=T[m];fcJ=T[m+1];fcX=T[m+2];fcY=T[m+3];fcDx=dx;fcDy=dy;fcF=sqrt(best);fcB=d;fcD=sum>0?mn(d,-10*Math.log(sum*1.052396)):d;
  fatIn(x,y,px,DSM+'trapped fat cell',(x,y,px)=>desmoidTissue(x,y,px,dmSite));fcS=0
}
// ----- the wall of the loop -----
// The mass has grown into the coat of the loop beside its mesenteric border. dmAlong: mm along the wall from the middle of that part; dmInto: how deep
// it goes there, um from the outer surface. The lining and the submucosa are spared.
const DMA=-2.15;                            // (the direction of that part from the middle of the loop)
function dmAlong(X,Y){const c=dmLp;return 10.4*wrapA(atan2(Y-(c.by0+c.by1)/2,X-(c.bx0+c.bx1)/2)-DMA)}
function dmInto(a){const t=abs(a);return t>6.6?-300:-130+880*bump(a,0,6.6)*(0.8+0.4*vnoise(a/1.7,0.5,43210))+170*(vnoise(a/0.42,0.5,43211)-0.5)}
// The muscle is parted into bundles, which grow smaller and fewer behind the front. s: um along the wall, g: um from the lumen's outline, a: as above.
// The result is how far (um) a place lies inside a bundle that is left, below zero in the tumor.
let dmBu=null;                              // recent bundles: i, j, layer, middle, and whether it is left
function dmPart(P,s,g){return mx(0,2+37*sstep(0,430,P)+22*(vnoise(s/90,g/60,43214)-0.5))*sstep(0,90,P)}
function dmPiece(i,j,inner){
  const k=((i&31)+32*(j&15)+(inner?512:0))*6,T=dmBu;
  if(T[k]===i&&T[k+1]===j)return k;
  const sd=inner?43220:43230,h=hi(i,j,sd),x=i+0.5+((h&65535)/65536-0.5)*0.84,y=j+0.5+((h>>>16)/65536-0.5)*0.84;
  T[k]=i;T[k+1]=j;T[k+2]=x;T[k+3]=y;T[k+4]=-1;return k
}
// Is the bundle still there? One that would be a mere remnant is gone.
function dmLeft(k,inner){
  const T=dmBu;
  if(T[k+4]<0){
    const i=T[k],j=T[k+1],x=T[k+2],y=T[k+3],Z=inner?64:98,K=inner?3.1:1.3,g=y*Z,s=x*Z*K,e=0.7*Z*K,at=s=>dmInto(dmArc(s))-(1550-g),P=at(s),
      low=mn(P,mn(at(s-e),at(s+e)))-0.8*Z;   // (the front may lie well inside one end of a long bundle)
    let r=1e3;
    for(let n=-1;n<=1;n++)for(let m=-1;m<=1;m++){
      if(!m&&!n)continue;
      const q=dmPiece(i+m,j+n,inner),u=T[q+2]-x,v=T[q+3]-y,l=hyp(u,v);r=mn(r,l/2*Z/hyp(u/l/K,v/l))}
    T[k+4]=low<=0||h2(i,j,inner?43221:43231)>=0.9*sstep(20,480,low)&&r-dmPart(P,s,g)>13?1:0}
  return T[k+4]===1
}
function dmBundle(s,g,a){
  const w=1550-g,P=dmInto(a)-w;
  if(w<150)return P>0?-1e3:1e3;
  if(P<=0)return 1e3;
  const G=g-700,inner=G<385,K=inner?3.1:1.3,Z=inner?64:98,T=dmBu,u=(s+34*(vnoise(s/210,g/120,43212)-0.5))/K/Z,v=(g+26*(vnoise(s/150,g/80,43213)-0.5))/Z,
    I=floor(u),J=floor(v),part=dmPart(P,s,g);
  let best=1e9,m=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){const k=dmPiece(I+i,J+j,inner),d=(u-T[k+2])**2+(v-T[k+3])**2;if(d<best){best=d;m=k}}
  const mine=dmLeft(m,inner),i0=T[m],j0=T[m+1],bu=T[m+2],bv=T[m+3];
  let q=1e3,sum=0;
  for(let j=-2;j<=2;j++)for(let i=-2;i<=2;i++){
    if(!i&&!j)continue;
    const k=dmPiece(i0+i,j0+j,inner);
    if(!mine&&!dmLeft(k,inner))continue;
    // (distance in the drawn-out measure of the coat, taken back to um)
    const x=T[k+2],y=T[k+3],du=x-bu,dv=y-bv,l=hyp(du,dv),r=((u-x)*(u-x)+(v-y)*(v-y)-best)/(2*l)*Z/hyp(du/l/K,dv/l);
    if(r<q)q=r;if(mine&&r<45)sum+=exp(-r/15)-0.049787}
  if(!mine)return mx(-P,-mn(q+part,w+250));
  if(sum>0)q=mix(q,mn(q,-15*Math.log(sum*1.052396)),sstep(0,12,part));   // (bundles that touch leave no gaps at their corners)
  return sMin(q-part,mn(abs(G-385),w-150)-0.7*part,mn(14,1+0.6*part))
}
function dmWall(x,y,px,w){
  const X=x/1000,Y=y/1000,a=dmAlong(X,Y);
  if(abs(a)>7||w>880)return false;
  const P=dmInto(a)-w;
  if(P<-40)return false;
  gOrg='Small intestine';
  if(w<150){
    if(P>0){desmoidTissue(x,y,px,dmSite);return}
    // The outer coat goes on here, and the tumor slices none of its fibroblasts.
    if(px<CELL_PX){cellEdge=true;dmTangent(X,Y);const t=dmTurn();fibAlong(t,t*dmGx,t*dmGy)}
    return false}
  const g=1550-w,s=sarc(dmLp,X,Y)*1000,inner=g-700<385,q=dmBundle(s,g,a);
  let c=aa(q,px);
  if(c<1)desmoidTissue(x,y,px,dmSite);
  if(c<=0)return;
  const E=oE,H=oH,R=oR,M=oMarker,L=gLab;
  oE=oH=oR=oMarker=0;
  if(px<CELL_PX)cellEdge=true;
  if(inner){smusOk=dmStands;smusCoat(s,g,px,g-700,1085-g);smusOk=null}else smusX(x,y,px);
  gLab=P>60&&q<200?DSM+'trapped smooth muscle':'Muscularis propria';
  if(c<1){oE=mix(E,oE,c);oH=mix(H,oH,c);oR=mix(R,oR,c);oMarker=mix(M,oMarker,c);if(c<0.5)gLab=L}
}
// May a nucleus of the inner coat stand whose middle is at (s,g)?
function dmStands(s,g){
  for(let e=-1;e<=1;e++)if(dmBundle(s+7.5*e,g,dmArc(s+7.5*e))<2)return false;
  return true
}
// 1 if the place on the outline of that loop grows along dmTangent, -1 if it falls.
let dmTu=0;
function dmTurn(){
  if(!dmTu){const c=dmLp,x=(c.bx0+c.bx1)/2,y=(c.by0+c.by1)/2,at=a=>sarc(c,x+7*cos(a),y+7*sin(a)),gx=dmGx,gy=dmGy;
    dmTangent(x+7*cos(DMA),y+7*sin(DMA));const d=at(DMA+0.01)-at(DMA);dmTu=(d>0)===(-sin(DMA)*dmGx+cos(DMA)*dmGy>0)?1:-1;dmGx=gx;dmGy=gy}
  return dmTu
}
// mm along the wall from the middle of the invaded part, from the place on the outline (um). The two measures agree closely over that stretch.
let dmS0=NaN;
function dmArc(s){
  if(dmS0!==dmS0){const c=dmLp;dmS0=1000*sarc(c,(c.bx0+c.bx1)/2+7*cos(DMA),(c.by0+c.by1)/2+7*sin(DMA))}
  return (s-dmS0)/1000
}
// ----- the mass -----
function dmRoom(x,y){
  const X=x/1000,Y=y/1000,e=-1000*sdf(dmO.sh,X,Y);let r=120;
  if(e<-1700)return -1;
  for(let i=0;i<dmVe.length;i++){const v=dmVe[i],q=1000*sdf(v.sh,X,Y)-v.w-3;if(q<r){r=q;dmGx=0;dmGy=1}}
  const w=1550-1000*sdf(dmLp,X,Y);
  if(w>0){
    const a=dmAlong(X,Y),P=dmInto(a)-w;
    if(P<=0)return -1;
    r=mn(r,P/1.3);
    if(w>150){const q=-dmBundle(sarc(dmLp,X,Y)*1000,1550-w,a);if(q<r){r=q;dmTangent(X,Y)}}
    else if(P<300)dmTangent(X,Y);
    return r}
  if(w>-20&&dmInto(dmAlong(X,Y))<20)r=mn(r,-w);
  if(e>DME)return r;
  return dmFat(x,y,true)?-1:mn(r,dmRm)
}
function dmTangent(X,Y){
  const e=0.05,u=sdf(dmLp,X+e,Y)-sdf(dmLp,X-e,Y),v=sdf(dmLp,X,Y+e)-sdf(dmLp,X,Y-e),l=hyp(u,v)||1;dmGx=-v/l;dmGy=u/l
}
const dmSite={seed:43000,stained:0.8,vessels:0.8,staghorn:0.6,room:dmRoom,
  grain(x,y){dmRoom(x,y);return [dmGx,dmGy]},
  aim(x,y){return TAU*vnoise(x/4200,y/4200,43101)},
  rim(x,y){return -1000*sdf(dmO.sh,x/1000,y/1000)},
  mix(x,y){
    x+=420*(vnoise(x/500,y/480,43102)-0.5);y+=420*(vnoise(x/470,y/520,43103)-0.5);
    const a=vnoise(x/1500,y/1500,43104),b=vnoise((0.8*x+0.6*y)/620,(0.8*y-0.6*x)/620,43105);
    dsC=0.2+0.7*a+0.25*(b-0.5);dsX=sstep(0.6,0.8,0.6*b+0.4*vnoise(x/1300,y/1300,43106));dsK=sstep(0.55,0.68,vnoise(x/1100,y/1100,43107))*(1-dsX);dsN=0.3+0.4*(1-a)
  }};
function dmMass(x,y,px,d){
  const X=x/1000,Y=y/1000,e=-1000*d;
  for(let i=0;i<dmVe.length;i++){const v=dmVe[i];if(X>v.x0&&X<v.x1&&Y>v.y0&&Y<v.y1&&1000*sdf(v.sh,X,Y)<=v.w)return false}
  dmOpen();
  const w=1550-1000*sdf(dmLp,X,Y);
  if(w>0)return dmWall(x,y,px,w);
  if(e<DME){
    if(px>=30){
      // From far off: the share of the ground that the tumor has taken.
      const own=fatLobuleAt(x,y),b=vBS,L=dmFront(x,y)+470*exp(-b*b/22000),r=mx(325,0.6*px),t=c01(0.5+0.5*L/r);
      if(t<=0)return false;
      desmoidTissue(x,y,px,dmSite);
      if(t<1){
        const E=oE,H=oH,l=gLab;
        oE=oH=0;fatLob(x,y,px);oE=mix(oE,E,t);oH=mix(oH,H,t);if(t>=0.5)gLab=l}
      return}
    const k=dmFat(x,y,false);
    if(k===1){if(px<CELL_PX)cellEdge=true;return false}
    if(k===2){
      if(w>-70)return false;
      dmFatCell(x,y,px);return}
  }
  desmoidTissue(x,y,px,dmSite)
}
