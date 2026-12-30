// ===== desmoid fibromatosis of the abdominal wall =====
// The tumor lies in the rectus abdominis between the umbilicus and the arcuate line. It grows between the fibers, spreads them apart, thins and breaks
// them up and finally takes their place. The sheath bows forward and backward round it, the fat in front is squeezed and the skin rises.
// Every fiber keeps its number from the normal muscle, so Normal shows the same fibers at the same level. The tumor is that of a woman, and the male
// section is left as it is.
const DWY=764;                              // mm: the level of its middle
let dwCav=null,dwA=null,dwP=null;           // the cavity pushed back by the mass, and x (um) of the front and the back of what is left between the two layers of the sheath
function dwFront(Y){return 5500*bump(Y,DWY-0.4,30)*(0.9+0.2*vnoise(Y/8.7,0.5,42201))}   // um the sheath moves forward,
function dwBack(Y){return 4700*bump(Y,DWY+0.4,29)*(0.9+0.2*vnoise(Y/9.3,0.5,42202))}     // the peritoneum backward,
function dwSkin(Y){return 2700*bump(Y,DWY-0.4,32.5)}                                       // and the skin outward
function dwThin(Y){return 1-0.5*bump(Y,DWY,27)}   // the sheath is stretched thin over the mass
function dwOpen(){
  if(dwA)return;
  const cav=abwCav,P=cav.poly,Q=[];
  for(let i=0;i<P.length;i+=2)Q.push(P[i]<-70?P[i]+dwBack(P[i+1])/1000:P[i],P[i+1]);
  dwCav=mkShape(Q,2,cav.h,true,[cav.x0,cav.y0]);
  dwA=new Float64Array(ABWN);dwP=new Float64Array(ABWN);
  for(let i=0;i<ABWN;i++){
    const Y=ABW0+i/2,k=dwThin(Y),f=abwFront(Y),b=abwPre(Y)+abwPost(Y);
    dwA[i]=abwA[i]-f-dwFront(Y)+f*k;dwP[i]=abwP[i]+b+dwBack(Y)-abwPre(Y)*(2*k-1)-abwPost(Y)*k}
  dwBundles();dwEd=new Float64Array(2048*4).fill(NaN);dwPc=new Float64Array(8192*6).fill(NaN);
  retainGeometry('desmoid',()=>{
    dwCav=dwA=dwP=dwH=dwK=dwEd=dwPc=null;
    if(PL[1]&&PL[1].indexedCase&&PL[1].indexedCase.id==='desmoid')PL[1].indexedCase=PL[1].caseIndex=null
  })
}
// The folds of peritoneum that face the wall there meet it where the mass has pushed it.
function dwMoved(all){
  dwOpen();
  return all.filter(o=>o.pc&&(o.name==='Greater omentum'||o.name==='Mesentery')).map(o=>[o,[Object.assign({},o,{sex:0,pc:{cav:dwCav},pcSt:null,pcOt:null}),Object.assign({},o,{sex:1})]])
}
function desmoidMoved(all){return {desmoid:()=>dwMoved(all),'desmoid-mesentery':dmMoved}}
// The mass spreads the fibers apart, mostly between bundles and little within them. dwH: how much of the added width lies in front of a place t in the
// muscle (0 at the front, 1 at the back), and dwK whether a bundle ends at the near edge of a fiber.
const DWN=4096,DWS=3;                       // (entries of the table, and the stretch of muscle between two bands that holds the tumor)
let dwH=null,dwK=null,dwEd=null,dwPc=null;   // (dwEd, dwPc: recent borders between fibers and recent pieces of fibers, see dwEdge and dwPiece)
function dwBundles(){
  const n=ABWM[DWS],K=ABWK[DWS],v0=muscleEdge(K),l=muscleEdge(K+n)-v0,at=[];
  dwK=new Uint8Array(n+2);dwH=new Float64Array(DWN+1);
  for(let k=3;k<n-2;k+=4+floor(8*h2(k,1,42230))){at.push([(muscleEdge(K+k)-v0)/l,0.5+h2(k,2,42230)]);dwK[k]=1}
  let sum=0;
  for(let i=0;i<=DWN;i++){
    const t=i/DWN,u=c01((t-0.03)/0.94);let m=0.2;
    for(const [c,g] of at){const d=(t-c)*n/0.36;if(abs(d)<4)m+=g*5.2*exp(-d*d)}
    dwH[i]=sum;sum+=m*(u*(1-u)*(1-u*(1-u)))
  }
  for(let i=0;i<=DWN;i++)dwH[i]/=sum
}
// Where a point of the mass lay in the normal muscle (abwT, from front to back), and for its level the normal width of the muscle and what the mass adds.
let dwT=1,dwE=0,dwV=0,dwAsk=false;          // (dwV: the place across the fibers. dwAsk: beside the sheath, which would slice their nuclei)
function dwWave(x,y,t){
  const u=(y/1000-DWY)/23,v=(2*t-1)/0.95,r=u*u+v*v;
  return r<1?100*sstep(1,0.3,r)*(vnoise(x/290,y/370,42218)-0.5):0
}
function dwPos(t){const p=mx(0,mn(0.999999,t))*DWN,i=p|0;return dwT*t+dwE*(dwH[i]+(dwH[i+1]-dwH[i])*(p-i))}
function dwPlace(x,y){
  const Y=y/1000,q=(Y-ABW0)*2,k=q|0,f=q-k,a=dwA[k]+(dwA[k+1]-dwA[k])*f,W=dwP[k]+(dwP[k+1]-dwP[k])*f-a,
    T=abwP[k]-abwA[k]+(abwP[k+1]-abwA[k+1]-abwP[k]+abwA[k])*f,E=mx(0,W-T);
  let w=x-a;dwAsk=mn(w,W-w)<30;w+=dwWave(x,y,w/W);
  let t=w/W;dwT=T;dwE=E;
  if(E>1&&t>0&&t<1){
    let lo=0,hi=DWN;
    while(hi-lo>1){const m=(lo+hi)>>1;if(T*m/DWN+E*dwH[m]<w)lo=m;else hi=m}
    const p=T*lo/DWN+E*dwH[lo];t=(lo+(w-p)/(T/DWN+E*(dwH[lo+1]-dwH[lo])))/DWN}
  // Here the fibers run straight from end to end, so that the bundles keep their borders.
  abwLane(t,y,T,sstep(30,25.5,abs(Y-DWY)));
  dwV=abwV+44*(muscleBend(0,y/700,abwV/260,23)-0.5)+260*(muscleBend(1,y/4400,abwV/3300,1435)-0.5)   // (as in muscleRow)
}
// How deep in the tumor a place lies: below zero outside, 1 at the center.
function dwDeepIn(t,y){
  const u=(y/1000-DWY)/23,s=2*t-1,p=u*u,q=s*s;
  return 1-1.05*sqrt(p*(0.55+0.45*p)+q*(0.4+0.6*q))+0.2*bump(y/1000,DWY-5,10)*sstep(0.34,0.06,t)
}
// The same for the fiber i. The front runs ahead between some fibers.
function dwDepth(i,t,y){return dwDeepIn(t,y)+0.32*(vnoise(i/7.3,y/4300,42203)-0.5)+0.1*(h2(i,3,42204)-0.5)}
// The share of its width that a fiber still has there. It narrows to a point at both ends of every piece that is left.
let dwQ=0;
function dwLeft(i,t,y){
  const q=dwQ=dwDepth(i,t,y);
  if(q<=-0.03)return 1;
  const a=0.6*vnoise(y/1500+61*h2(i,5,42205),0.77*i+0.5,42206)+0.4*vnoise(y/390+37*h2(i,9,42205),0.77*i+0.5,42220)-0.78*sstep(0.01,0.46,q)-0.3*sstep(0.42,0.8,q);
  return a<=0?0:(1-(0.28+0.34*h2(i,6,42207))*sstep(-0.03,0.36,q))*sqrt(mn(1,a/0.1))*(0.84+0.32*vnoise(y/170,1.3*i+0.5,42221))
}
// Half the width of a fiber (dwPw), how deep it lies (dwPq) and its cleft (dwPl), all in um of the slide, from a table with an entry every 16 um along it
// (64 seen from farther off). Outside the tumor it fills its place, a little stretched with the rest of its bundle.
let dwPw=0,dwPq=0,dwPl=0;
function dwEntry(i,j,d){
  const k=((i&63)+64*(j&127))*6,P=dwPc;
  if(P[k]===i&&P[k+1]===j&&P[k+2]===d)return k;
  const K=ABWK[DWS],n=ABWM[DWS]*MSW,a=muscleEdge(i),b=muscleEdge(i+1),t=((a+b)/2-muscleEdge(K))/n,y=j*d;
  P[k]=i;P[k+1]=j;P[k+2]=d;
  // (its own level sets how far its bundle is stretched)
  const Y=y/1000,T=abwAt(abwP,Y)-abwAt(abwA,Y),E=mx(0,abwAt(dwP,Y)-abwAt(dwA,Y)-T),u=c01((t-0.03)/0.94),s=dwLeft(i,t,y),q=dwQ,
    w=s*(b-a)/2*T/n*mix(mn(1.5,1+E/T*1.25*u*(1-u)),1,sstep(-0.03,0.12,q));
  P[k+3]=w;P[k+4]=q;P[k+5]=dwCleft(i,y,q,w);return k
}
function dwPiece(i,y,d){
  const v=y/d,j=floor(v),f=v-j,a=dwEntry(i,j,d),b=dwEntry(i,j+1,d),P=dwPc;
  dwPw=P[a+3]+(P[b+3]-P[a+3])*f;dwPq=P[a+4]+(P[b+4]-P[a+4])*f;dwPl=P[a+5]+(P[b+5]-P[a+5])*f
}
// The border e between two fibers: its place (dwEc) and half the width of the septum that lies on it (dwEb), in units of v. As in muscleRow, a septum
// pushes its neighbors apart.
let dwEc=0,dwEb=0;
function dwSeptum(e,u){
  let b=0;
  for(let z=0;z<2;z++){
    const N=z?19:43,L=z?8700:16000,a=floor(e/N),q=u/L+h2(a,z,1431),s=floor(q),h=hi(a,s,1432+z);
    if(a*N+3+(h&1023)%(N-6)!==e)continue;
    const t=2*(q-s)-1,o=(z?3.5+10*((h>>>10)&255)/255:13+25*((h>>>10)&255)/255)*sstep(0,z?0.62:0.8,1-t*t);
    if(o>0.25)b=mx(b,o*(0.55+0.7*muscleWave(u/760,e,1434)+0.24*muscleWave(u/170,e,1436)))}
  return b
}
function dwEdge(e,y){
  const v=y/40,j=floor(v),f=v-j,a=dwEdgeAt(e,j),b=dwEdgeAt(e,j+1),T=dwEd;
  dwEc=T[a+2]+(T[b+2]-T[a+2])*f;dwEb=T[a+3]+(T[b+3]-T[a+3])*f
}
function dwEdgeAt(e,j){
  const k=((e&31)+32*(j&63))*4,T=dwEd;
  if(T[k]===e&&T[k+1]===j)return k;
  const V=muscleEdge(e),u=j*40;let c=V;
  for(let m=-8;m<=8;m++)if(m){
    const b=dwSeptum(e+m,u);
    if(b>0){const g=V-muscleEdge(e+m),w=1-abs(g)/MSD;if(w>0)c+=(g>0?1:-1)*b*w*w}}
  T[k]=e;T[k+1]=j;T[k+2]=c;T[k+3]=dwSeptum(e,u);return k
}
// A clear cleft beside many of the trapped fibers, um wide.
function dwCleft(i,y,q,w){return w>0.5&&h2(i,7,42208)<0.62?mn(1,w/5)*sstep(0,0.16,q)*(1+5.4*sstep(0.35,0.8,vnoise(y/240,1.7*i+0.5,42209))):0}
// The gap at a point: um to the nearest fiber (dwD, negative within it) and to the one across the gap (dwD2). Of the nearest: its number dwI, half its
// width dwWd, its cleft dwCl, how deep it lies dwDe, and um from its axis to the point dwO. dwG: how deep the gap itself lies. Tumor runs ahead between
// two bundles. dwU: place across the gap from the border dwN of the two. dwIn: um from the point to the edge that its fiber really has, where a septum or
// a fiber that it touches takes over from it.
let dwD=0,dwD2=0,dwU=0,dwN=0,dwI=0,dwG=0,dwWd=0,dwDe=0,dwCl=0,dwO=0,dwIn=0;
function dwOne(j,o,y,d){   // the fiber j, whose axis lies o um from the point
  dwPiece(j,y,d);
  const w=dwPw,c=dwPl,q=dwPq,e=w>0.02?abs(o)-w:1e3;
  if(q>dwG)dwG=q;
  if(e-c<dwD-(dwD<1e3?dwCl:0)){dwD2=dwD;dwD=e;dwI=j;dwO=o;dwWd=w;dwDe=q;dwCl=c}else if(e<dwD2)dwD2=e
}
// (from 12 um per pixel a septum no longer pushes the fibers beside it)
function dwBorder(e,y,px){if(px<12)dwEdge(e,y);else{dwEc=muscleEdge(e);dwEb=dwSeptum(e,y)}}
let dwGp=0,dwGt=0,dwGv=0,dwGn=1;            // the point that dwGap asks about: its place in the mass and in the muscle
function dwAxis(u){return dwGp-dwPos(dwGt+(u-dwGv)/dwGn)}
// The fiber j whose far border is k. c: the near border, with its septum.
function dwNext(j,k,c,y,px){dwBorder(k,y,px);const f=dwEc;dwOne(j,dwAxis(j<k?(c+f-dwEb)/2:(c+f+dwEb)/2),y,px<6?16:64);return f}
function dwGap(y,px,more){   // (after dwPlace)
  const n=dwGn=ABWM[abwS]*MSW,t=dwGt=abwT,v=dwGv=dwV;
  dwGp=dwPos(t);
  let i=floor(v/MSW),a=0,b=0,A=0,B=0;
  dwBorder(i,y,px);a=dwEc;A=dwEb;
  if(v<a){i--;b=a;B=A;dwBorder(i,y,px);a=dwEc;A=dwEb}
  else{dwBorder(i+1,y,px);b=dwEc;B=dwEb;if(v>b){i++;a=b;A=B;dwBorder(i+1,y,px);b=dwEc;B=dwEb}}
  const axis=(a+A+b-B)/2,s=v<axis?-1:1,e=s<0?i:i+1,E=s<0?a:b,S=s<0?A:B;
  dwD=dwD2=1e3;dwG=-1e3;
  dwOne(i,dwAxis(axis),y,px<6?16:64);
  const f=dwNext(i+s,s<0?i-1:i+2,E+s*S,y,px);
  if(more){
    dwNext(i+2*s,s<0?i-2:i+3,f,y,px);
    const g=dwNext(i-s,s<0?i+2:i-1,s<0?b+B:a-A,y,px);dwNext(i-2*s,s<0?i+3:i-2,g,y,px)}
  const c=e-ABWK[DWS],sep=S>0.3?(S-abs(v-E))/abwW:-1e3;
  if(abwS===DWS&&c>=0&&dwK[c]||sep>0)dwG+=0.27;
  dwIn=mn(mn(-dwD,(dwD2-dwD)/2),-sep);
  if(sep>0){if(dwD<sep)dwD=sep;if(dwD2<sep)dwD2=sep}
  dwN=e;dwU=dwAxis(E)
}
// Um from a point to the nearest fiber or to the sheath, for a cell of the tumor. Negative where there is no tumor. Beyond 120 um it is only a lower bound.
function dwRoom(x,y){
  const Y=y/1000,e=mn(x-abwAt(dwA,Y),abwAt(dwP,Y)-x)-3;
  if(e<=0||abs(Y-DWY)>30)return -1;
  dwPlace(x,y);
  if(dwDeepIn(abwT,y)>1.02)return mn(e,120);
  dwGap(y,1,true);
  return dwG<0?-1:mn(mn(e,120),dwD-dwCl-0.6)
}
const dwSite={seed:42300,stained:0.8,vessels:0.82,staghorn:0,room:dwRoom,
  grain(x,y){const e=400,a=(abwAt(dwA,(y+e)/1000)+abwAt(dwP,(y+e)/1000)-abwAt(dwA,(y-e)/1000)-abwAt(dwP,(y-e)/1000))/(4*e),l=hyp(1,a);return [a/l,1/l]},
  // The fascicles follow the muscle near the edge of the tumor and turn more freely within it.
  aim(x,y){dwPlace(x,y);const q=dwDeepIn(abwT,y);dsSw=0.2+0.8*sstep(0.08,0.5,q);return PI/2+2.1*sstep(0.02,0.62,q)*(vnoise(x/4100,y/4100,42210)-0.5)},
  // Um to the edge of the tumor, roughly.
  rim(x,y){dwPlace(x,y);return 9000*dwDeepIn(abwT,y)},
  mix(x,y){
    x+=430*(vnoise(x/520,y/470,42211)-0.5);y+=430*(vnoise(x/490,y/530,42212)-0.5);
    const a=vnoise(x/1650,y/1650,42213),b=vnoise((0.8*x+0.6*y)/640,(0.8*y-0.6*x)/640,42214);
    dsC=0.3+0.62*a+0.24*(b-0.5);dsX=0.85*sstep(0.62,0.9,0.55*b+0.45*vnoise(x/1400,y/1400,42215));dsK=0;dsN=0.5+0.42*(0.5-a)+0.24*(b-0.5)
  }};
// One fiber, as muscle() draws it, but across the width it has here. p: um from its axis, c: um to its edge. Its usual nuclei go by whether their own
// middle lies ahead of the tumor.
function dwMuscle(k,y,p,c,px){
  const right=p>=0,e=right?k+1:k,d=det(px,5,25),tint=h2(k,1,25)-0.5;let E=0.89+0.09*det(px,2,13),H=0.007;
  if(px>8)E+=0.095*sstep(8,24,px)*lowGrain(y*0.16,p+k*MSW);
  E=mix(E,0.18,line(c,0.9,px)*d)*(1+0.07*tint*d);
  if(px<6){
    const q=y/95+h2(e,right?3:2,26),j=floor(q);let h=0;
    if(h2(j,2*e+(right?1:0),27)<0.62){const u=(q-j-0.5-(h2(j,e,28)-0.5)*0.5)*95;if(abs(u)<9+px){dwPiece(k,y-u,16);if(dwPq<=0)h=nucl(u,c-2.6,7.5,1.5,1,0,px,1.8,0.25);
      if(dwAsk&&px<CELL_PX&&(h>0||cellTry&&dwPq<=0)&&!cellAsk(e,2*j+(right?1:0),42222,right?2.6-c:c-2.6,u,7.5,1.5,0,1,true))h=0}}
    H=mix(H,h,det(px,2.5,6))}
  if(px<0.9)E*=1+0.102*sin(y*TAU/2.3*(1+0.045*tint))*det(px,0.35,0.9)*aa(c-2,px);
  oE+=E;oH+=H
}
// A few dark nuclei under the surface of a trapped fiber, and rows of them where little else is left of it. o: um across it from its axis. m: um by which
// its edge falls short there.
function dwNuclei(i,y,o,px,m){
  let h=0;
  dwPiece(i,y,16);
  const thin=dwPw<8,p=thin?10.5:25,k0=floor(y/p);
  for(let k=k0-1;k<=k0+1;k++){
    const z=hi(i,k,42216),v=(k+0.5+0.5*((z&255)/255-0.5))*p,r=((z>>>8)&255)/255;
    if(r>(thin?0.8:0.62))continue;
    const a=thin?3.9:5.6+1.6*((z>>>16)&255)/255,b=thin?1.75:1.35;
    dwPiece(i,v,16);if(dwPq<=0||dwPw<8!==thin)continue;
    dwPiece(i,v-a,16);let w=dwPw;dwPiece(i,v+a,16);w=mn(w,dwPw)-m;
    if(w<b+0.9)continue;
    const s=thin?(w-b-0.7)*(((z>>>24)&255)/127.5-1):((z>>>24)&1?1:-1)*(w-b-1);
    const n=nucl(y-v,o-s,a,b,1,0,px,thin?2:1.8,0.2);
    if(!dwAsk||px>=CELL_PX||n<=0&&!cellTry||cellAsk(i,k,42223,o-s,y-v,a,b,0,1,true))h=mx(h,n)}
  return h
}
// The muscle and the tumor between the two layers of the sheath.
function dwTissue(x,y,px){
  dwPlace(x,y);
  if(dwE<2){abwDraw(x,y,px);return}
  gOrg='Rectus abdominis';
  const t=abwT,v=abwV,n=ABWM[abwS]*MSW,W=abwW,Q=dwDeepIn(t,y);   // (the tumor asks about other places, which changes the registers)
  if(Q>1.02){desmoidTissue(x,y,px,dwSite);return}
  if(px>=25){
    // From far off: the share of the ground that the fibers still cover, over three of them.
    let m=0,q=-1;const i=floor(dwV/MSW),p=dwPos(t-1.5*MSW/n),r=dwPos(t+1.5*MSW/n);
    for(let k=-1;k<2;k++){dwPiece(i+k,y,64);m+=2*dwPw;q=mx(q,dwPq)}
    m=mn(1,m/(r-p));
    if(m>0.97&&q<=-0.03){abwT=t;muscle(-v,y,px,0,1);return}
    if(m<0.995){
      if(q>-0.3)desmoidTissue(x,y,px,dwSite);else{oE=0.5;oH=FIBH;gLab='Perimysium'}
      if(m<0.005)return}
    const E=oE,H=oH,l=gLab;
    oE=oH=0;muscle(-v,y,px,0,1);oE=mix(E,oE,m);oH=mix(H,oH,m);if(m<0.5)gLab=l;
    return}
  dwGap(y,px,false);
  const d=dwD,k=dwI,o=dwO,w=dwWd,q=dwDe,cl=dwCl,g=dwG,u=dwU,b=dwN,c=dwIn,
    // The share of the pixel that lies in the gap. Fibers that touch leave none.
    cover=1-(d+dwD2<=0.05?0:c01((mn(dwD2,px/2)+mn(d,px/2))/px));
  if(cover<1){
    if(g>-0.03){
      desmoidTissue(x,y,px,dwSite);
      if(cl>0.3){const c=aa(cl-d,px);if(c>0){oE=mix(oE,0.045,c);oH=mix(oH,0.008,c);oR*=1-c;oMarker*=1-c;if(c>0.5)gLab=DSM+'cleft'}}
    }else{
      // Ahead of the tumor the connective tissue between the fibers is only a little wider than elsewhere.
      gLab='Perimysium';fibAlong(1,0,1);fibroL(y,u+977*b,px,0.5,0.8);fibN=0}
    if(cover<=0)return}
  const E=oE,A=oH,R=oR,M=oMarker,L=gLab,trap=sstep(0,0.12,q);
  oE=oH=oR=oMarker=0;
  dwMuscle(k,y,o,c,px);
  if(px<5&&q>-0.02)oH+=det(px,1.8,5)*dwNuclei(k,y,o,px,mx(0,w-abs(o)-c));
  if(trap>0){
    oE=mix(oE,0.97+0.1*(h2(k,8,42217)-0.5),trap*0.8);oH+=0.03*trap*mn(1,1.5-w*W/27);
    gLab=DSM+'trapped muscle fiber'}else gLab='Skeletal muscle';
  if(cover<1){oE=mix(E,oE,cover);oH=mix(A,oH,cover);oR=mix(R,oR,cover);oMarker=mix(M,oMarker,cover);if(cover<0.5)gLab=L}
}
// The wall of the abdomen over the mass. Skin and fat rise as one, and the fat is squeezed between them and the sheath.
const DW_SKIN={x0:-106,x1:-76,y0:731,y1:797,
  relief(X,Y,dB){
    if(gSex||dB>3||dB<-26)return null;
    const k=dwSkin(Y);
    return k?sdf(PL[1].body,X+k/1000,Y):null
  },
  wall(x,y,px){
    dwOpen();gWs=null;
    const Y=y/1000;
    if(x>abwAt(dwA,Y)&&x<abwAt(dwP,Y)-70){dwTissue(x,y,px);return}
    const k=dwSkin(Y),X=(x+k)/1000,dep=-1000*sdf(PL[1].body,X,Y),ft=mx(1300,abwFat(X,Y)-dwFront(Y)+k);
    wallLayers(X*1000,y,px,dep,X,Y,false,PL[1].body,2300,ft,(u,v,p)=>{abwG=dep-2300-ft;dwDeep(u-k,v,p)},-400)
  }};
function dwDeep(x,y,px){
  const Y=y/1000,k=dwThin(Y),fa=abwFront(Y)*k;
  if(abwG<fa){gOrg='Rectus sheath';gLab='Anterior layer';fibAlong(1,0,1);fibroL(y,abwG,px,0.85);fibN=0;return}
  if(x>-93000&&abwBack(x,y,px,dwCav,1000*sdf(dwCav,x/1000,Y),abwPre(Y)*(2*k-1),abwPost(Y)*k))return;
  dwTissue(x,y,px)
}
