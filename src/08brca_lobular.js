// Invasive lobular carcinoma of classic type, with lobular carcinoma in situ.
// The tumor clears no space for itself. The breast keeps its ducts, lobules and
// fat, and small cells spread through its collagen, which goes on turning this way
// and that. Most follow the fibers in single file. Others lie scattered or form
// small cords. Round a duct or lobule the files bend like the rings of a target.
// The wall of the breast is drawn as ever, but with ilcOn set, and breast() hands
// its stroma, its fat and the involved lobules to the functions here.
let ilcOn=false;
const ILC='Invasive lobular carcinoma',LCIS='Lobular carcinoma in situ';
function ilcRegister(){
  NEW(add('Breast',EL(-98.1,408.7,19,17.1,0,1.2),0,ilcBreast,{path:'ilc',sex:0,app:1}))
}
function ilcBreast(x,y,px){
  if(!ilT)ilcTables();
  ilcOn=true;breastWall(x,y,px,gDb,PL[1].apps[0]);ilcOn=false
}
// How heavily the tumor infiltrates a place, 0 to 1. It fades out without an edge.
function ilcLoad(x,y){
  const q=hyp((x+98100)/12300,(y-408700)/11100);
  if(q>1.5)return 0;
  return sstep(1.06,0.34,q+0.66*(vnoise(x/2900,y/2900,41001)-0.5)+0.3*(vnoise(x/860,y/860,41002)-0.5))
}
// How many of the possible files are there, 0 to 1. They crowd together in places. Bands of
// collagen that run along the fibers hold hardly any.
function ilcCrowd(x,y,L,px){
  if(L<=0)return 0;
  const a=0.56*vnoise(x/1750,y/1600,41200)+0.44*vnoise(x/520,y/470,41201)-0.5,w=det(px,18,46);
  return sstep(0,0.14,L)*(0.16+0.84*L)*mx(0.02,mn(1,0.5+1.5*a+(w?w*2.6*(ilcBand(x,y)-0.5):0)))
}
// Noise that is drawn out along the fibers, 0 to 1: its mean over a stretch of the course through
// a point. It is found for points ILW um apart, and blended between them.
const ILW=52;
function ilcBand(x,y){
  const i=floor(x/ILW),j=floor(y/ILW),u=x/ILW-i,v=y/ILW-j,p=u*u*(3-2*u),q=v*v*(3-2*v),
    a=ilcBandAt(i,j),b=ilcBandAt(i+1,j),c=ilcBandAt(i,j+1),d=ilcBandAt(i+1,j+1),e=a+(b-a)*p;
  return e+(c+(d-c)*p-e)*q
}
function ilcBandAt(i,j){
  const k=((i&255)+256*(j&15))*3,T=ilW;
  if(T[k]===i&&T[k+1]===j)return T[k+2];
  const X=i*ILW,Y=j*ILW;let t=vnoise(X/92,Y/92,41202);
  for(let way=-72;way<100;way+=144){
    let x=X,y=Y;
    for(let n=0;n<3;n++){
      const a=4.7*vnoise(x/1500+0.31,y/1500+0.77,901)+1.6*vnoise(x/420,y/420,902);   // (the direction of the fibers, as in fibFrames)
      x+=way*cos(a);y+=way*sin(a);t+=vnoise(x/92,y/92,41202)}}
  T[k]=i;T[k+1]=j;return T[k+2]=t/7
}
// The rings round a duct or lobule reach this far from its outline (um).
function ilcHalo(i,j){return 75+165*h2(i,j,41013)}
// Is there plain stroma at this point, outside the rings (i undefined) or round the
// unit (i,j)?
function ilcFree(x,y,i,j){
  buUnit(x,y);
  const k=buK,R=buR,out=k===1?-buL:k===2?buF-R-14:1e9,own=buI===i&&buJ===j;
  if(i===undefined?out<ilcHalo(buI,buJ)+4:!own||out<9)return false;
  const X=buX,Y=buY,depth=-1000*sdf(npO.sh,x/1000,y/1000);
  if(depth<brDermis(x,y)+260||nipDuctD(x,y,3)<44)return false;
  if(k===1&&out<190&&lcisHere(buI,buJ)&&lcisDepth(x,y)>-1&&lcisIn(R,x-X,y-Y))return false;   // (an involved acinus bulges beyond the lobule)
  fatPatch(x,y);
  return !brFat(fcX,fcY,k,R,X-x+fcX,Y-y+fcY)
}
// One cell of a ring. Row k lies at a fixed distance from the outline of a unit, and m
// counts along it. The middle of the cell is found from these numbers alone, so every
// point of the cell agrees on it. A cell stands only where stroma lies all round it.
// ilT holds what is known of a cell: three numbers of its own, whether it stands (2: it
// lies alone, -1: it gave way to another), its middle, its direction and three random numbers.
const ILN=2048,ILQ=12;
let ilT=null,ilF=null,ilW=null,ilBI=null,ilBJ=null,ilBN=null;
let ilUX=0,ilUY=0,ilUR=0,ilUK=0,ilUI=0,ilUJ=0;
function ilcSpot(f,k,m){
  const p=((k*97+m*13+f*31)&(ILN-1))*ILQ,T=ilT;
  if(T[p]===f&&T[p+1]===k&&T[p+2]===m)return p;
  T[p]=f;T[p+1]=k;T[p+2]=m;T[p+3]=0;T[p+11]=0;
  const h=hi(k,m,41006+f),a=(h&255)/255-0.5,b=((h>>>8)&255)/255-0.5,
    n=ilcRound(k),t=(m+0.5+0.5*a)/n*TAU,q=floor(m/9+2*h2(k,3,41014+f)),v=mx(5,Math.round(n/9)),
    g=ILC_R0+ILC_RD*k+3.4*b+7.5*(vn1p(t/TAU*v,v,41061+f+k)-0.5)+9*(vn1p(t/TAU*3,3,41062+f)-0.5),c=cos(t),s=sin(t);
  if(g>ilcHalo(ilUI,ilUJ)+2)return p;
  let r=ilUR+14+g;
  if(ilUK===1){
    // Go out along this ray to where the uneven outline of the lobule is g away.
    const at=v=>v-ilUR*lobO(ilUX+v*c,ilUY+v*s)-g;
    let v=ilUR+g,e=at(v),w=v-e;
    for(let n=0;n<14;n++){
      const q=at(w);if(abs(q)<0.05)break;
      const t=mx(-60,mn(60,q===e?q:q*(w-v)/(q-e)));v=w;e=q;w-=t}
    if(abs(at(w))>0.5)return p;
    r=w}
  const x=ilUX+r*c,y=ilUY+r*s,L=ilcLoad(x,y);
  if(h2(k,q,41014+f)>=sstep(0.02,0.25,L)*(0.26+0.36*L)*sstep(1.2,0.5,g/ilcHalo(ilUI,ilUJ))*(0.3+1.5*vn1p(t/TAU*4,4,41063+f))||h2(k,m,41015)<0.07)return p;
  if(!ilcWhole(x,y,ilUI,ilUJ))return p;
  T[p+4]=x;T[p+5]=y;T[p+6]=-s;T[p+7]=c;T[p+8]=(h>>>16)/65536;T[p+9]=h2(k,m,41016);T[p+10]=h2(k,m,41017);
  T[p+3]=1;return p
}
// The rows crowd where the outline of a lobule turns sharply. There a cell stands only if it is
// clear of every cell that ranks above it (as the files do, see ilcSettle).
function ilcCell(f,k,m){
  let p=ilcSpot(f,k,m);const T=ilT;
  if(!T[p+3]||T[p+11])return p;
  let ok=true;
  if(ilUK===1){
    const x=T[p+4],y=T[p+5],c=T[p+6],s=T[p+7],n=ilcRound(k),rank=h2(k,m,41018+f);
    for(let a=mx(0,k-2);a<=k+2&&ok;a++){
      const o=ilcRound(a),near=floor((m+0.5)/n*o);
      for(let b=near-1;b<=near+1;b++){
        const e=(b%o+o)%o;if(a===k&&e===m||h2(a,e,41018+f)<rank)continue;
        const q=ilcSpot(f,a,e);if(!T[q+3])continue;
        const u0=T[q+4]-x,v0=T[q+5]-y,u=u0*c+v0*s,v=v0*c-u0*s;
        if(u*u/67+v*v/67<1){ok=false;break}}}
    p=ilcSpot(f,k,m)}
  T[p+3]=ok?1:-1;T[p+11]=1;return p
}
function ilcWhole(x,y,i,j){
  for(let n=0;n<7;n++)if(!ilcFree(n?x+6.2*cos(n*PI/3):x,n?y+6.2*sin(n*PI/3):y,i,j))return false;
  return true
}
// The number of cells in a ring, and the ring at this point.
const ILC_R0=17,ILC_RD=15.2;
function ilcRound(k){return mx(8,Math.round(TAU*(ilUR+(ilUK===2?14:0)+ILC_R0+ILC_RD*k)/9.6))}

// ----- files -----
// A file starts at a place of its own and follows the fibers both ways. Which files are
// there, how long they get and how straight they run changes from region to region.
// (ilDC,ilDS): the direction of the collagen at a point, blended from the four nodes round
// it as the fibers themselves are (fibTex).
let ilDC=1,ilDS=0;
function ilcCourse(x,y){
  fibFrames(x,y);
  const fx=x/FBL-ftI,fy=y/FBL-ftJ,sx=fx*fx*(3-2*fx),sy=fy*fy*(3-2*fy),q=5*vnoise(x/260,y/260,903),A=7+13*vnoise(x/330,y/330,907);let c=0,s=0;
  for(let k=0;k<4;k++){
    const w=((k&1)?sx:1-sx)*((k>>1)?sy:1-sy);if(w<0.03)continue;
    const a=ftC[k],b=ftS[k],u=x*a+y*b,m=-(A/43*cos(u/43+q)+4/15.3*cos(u/15.3+2.1*q)),l=w/hyp(1,m);
    c+=l*(a-b*m);s+=l*(b+a*m)}
  const l=hyp(c,s)||1;ilDC=c/l;ilDS=s/l
}
// ILS: the spacing of the starting places (um). A file has up to ILF_N cells, and none is
// farther than ILF_R from its start. ilF holds for each file its two numbers, the count of
// cells, its rank, its reach, whether it is settled and its start, then for each cell the
// middle, the direction and whether it stands.
const ILS=31,ILF_N=16,ILF_R=96,ILF_LEN=8+ILF_N*5;
// The tables hold a tile of the viewer (256 pixels) at up to 4 um per pixel.
function ilcTables(){
  ilT=new Float32Array((ILN+256*ILB_N)*ILQ).fill(NaN);ilF=new Float32Array(2048*ILF_LEN).fill(NaN);ilW=new Float64Array(12288).fill(NaN);
  ilBI=new Float64Array(256).fill(NaN);ilBJ=new Float64Array(256);ilBN=new Int32Array(256);
  retainGeometry('ilc',()=>{ilT=ilF=ilW=ilBI=ilBJ=ilBN=null})
}
function ilcFile(i,j){
  const k=((i&63)+64*(j&31))*ILF_LEN,F=ilF;
  if(F[k]===i&&F[k+1]===j)return k;
  F[k]=i;F[k+1]=j;F[k+2]=0;F[k+5]=0;
  const h=hi(i,j,41180),x0=(i+0.5+((h&65535)/65536-0.5)*0.9)*ILS,y0=(j+0.5+((h>>>16)/65536-0.5)*0.9)*ILS,L=ilcLoad(x0,y0);
  if(L<=0||h2(i,j,41181)>=ilcCrowd(x0,y0,L,0))return k;
  // Scattered cells in one region, long files in another, and in a third files that keep doubling up.
  const kind=vnoise(x0/790,y0/720,41182)+0.3*(h2(i,j,41183)-0.5),loose=kind<0.4,cord=sstep(0.52,0.76,kind),r=h2(i,j,41184),
    n=loose?1+floor(2.7*r*r):mn(ILF_N,2+floor((13+2*cord)*r*sqrt(r)+3*cord)),first=-floor(n*h2(i,j,41185)),
    tilt=(loose?1.9:0.34)*(h2(i,j,41186)-0.5),ct=cos(tilt),st=sin(tilt);let far=0;
  for(const way of [1,-1]){
    let x=x0,y=y0;
    for(let m=way>0?0:-1;way>0?m<first+n:m>=first;m+=way){
      // side: how far the cells stand to either side. The farther apart, the closer they follow each other.
      const e=hi(i*41+m,j,41187),side=4.3*cord*sstep(0.18,0.62,vnoise(m/4.3+i*7.7,j+0.5,41191)),
        d=mx(4.7,sqrt(83-4*side*side))*(0.94+0.2*(e&255)/255);
      ilcCourse(x,y);const c=ilDC*ct-ilDS*st,s=ilDS*ct+ilDC*st;
      if(m){x+=way*d*c;y+=way*d*s}
      const off=(m&1?side:-side)+2.1*(((e>>>8)&255)/255-0.5),a=k+8+(m-first)*5;
      F[a]=x-off*s;F[a+1]=y+off*c;F[a+2]=c;F[a+3]=s;
      const l=hyp(F[a]-x0,F[a+1]-y0);
      F[a+4]=((e>>>16)&255)<16||l>ILF_R?0:1;
      if(F[a+4])far=mx(far,l)}
  }
  F[k+2]=n;F[k+3]=h2(i,j,41188)+0.02*n;F[k+4]=far;F[k+6]=x0;F[k+7]=y0;return k
}
// Settle a file: a cell stands where it is clear of every file that ranks above its own
// and where plain collagen lies all round it. One that gives way (-1) still keeps its place
// from the files below, so that it does not matter which file is settled first.
function ilcSettle(i,j){
  const k=ilcFile(i,j),F=ilF,n=F[k+2];
  if(!n||F[k+5])return k;
  F[k+5]=1;
  const x0=F[k+6],y0=F[k+7],R=F[k+4],rank=F[k+3],w=Math.ceil((R+ILF_R+11)/ILS);
  for(let b=-w;b<=w;b++)for(let a=-w;a<=w;a++){
    if(!a&&!b)continue;
    const q=ilcFile(i+a,j+b),N=F[q+2];
    if(!N||F[q+3]<rank)continue;
    const dx=F[q+6]-x0,dy=F[q+7]-y0,far=R+F[q+4]+11;if(dx*dx+dy*dy>far*far)continue;
    for(let m=0,e=k+8;m<n;m++,e+=5)if(F[e+4]>0)for(let o=0,g=q+8;o<N;o++,g+=5){
      if(!F[g+4])continue;
      const u0=F[g]-F[e],v0=F[g+1]-F[e+1];if(u0*u0+v0*v0>121)continue;
      const u=u0*F[e+2]+v0*F[e+3],v=v0*F[e+2]-u0*F[e+3];
      if(u*u/114+v*v/79<1){F[e+4]=-1;break}}
  }
  if(!ilcOpen(x0,y0,R+8))for(let m=0,e=k+8;m<n;m++,e+=5)if(F[e+4]>0&&!ilcWhole(F[e],F[e+1]))F[e+4]=-1;
  return k
}
// Is there plain collagen outside the rings everywhere within r um? No means only that each cell has to ask.
function ilcOpen(x,y,r){
  voro2(x,y,4200,0.9,492);if(vF2-vF<2*r)return false;
  buUnit(x,y);if(buK&&buF<1.32*buR+14+mx(190,ilcHalo(buI,buJ)+4)+r)return false;
  if(-1000*sdf(npO.sh,x/1000,y/1000)<2850+r||nipDuctD(x,y,3)<44+r)return false;
  for(let n=0;n<7;n++)if(brSheetBy(n?x+(r+62)*cos(n*PI/3):x,n?y+(r+62)*sin(n*PI/3):y)<0.02)return false;
  return true
}
// The files as a list for each square of the slide: every cell whose middle lies in it or
// within a cell's reach of it.
const ILB=48,ILB_N=52;
function ilcSquare(a,b){
  const q=(a&31)+32*(b&7);
  if(ilBI[q]===a&&ilBJ[q]===b)return q;
  ilBI[q]=a;ilBJ[q]=b;
  const T=ilT,F=ilF,X=(a+0.5)*ILB,Y=(b+0.5)*ILB,H=ILB/2+10.5,W=H+ILF_R;let n=0;
  for(let j=floor((Y-W)/ILS);j<=(Y+W)/ILS;j++)for(let i=floor((X-W)/ILS);i<=(X+W)/ILS;i++){
    const e=ilcFile(i,j),N=F[e+2];
    if(!N||abs(F[e+6]-X)>H+F[e+4]||abs(F[e+7]-Y)>H+F[e+4])continue;
    ilcSettle(i,j);
    for(let m=0,g=e+8;m<N&&n<ILB_N;m++,g+=5){
      if(F[g+4]<=0||abs(F[g]-X)>H||abs(F[g+1]-Y)>H)continue;
      const p=(ILN+q*ILB_N+n++)*ILQ,z=hi(i*41+m,j,41189);
      T[p]=-1;T[p+1]=i*64+m;T[p+2]=j;T[p+3]=N<3?2:1;T[p+4]=F[g];T[p+5]=F[g+1];T[p+6]=F[g+2];T[p+7]=F[g+3];
      T[p+8]=(z&65535)/65536;T[p+9]=(z>>>16)/65536;T[p+10]=h2(i*41+m,j,41190)}
  }
  ilBN[q]=n;return q
}

// The cells near a point. best: how far inside the nearest cell it lies (um), ilNext the
// same for the next. The nuclei leave their stain in ilN and a lumen its share in ilVac.
// ilP is the cell whose nucleus or body is here.
let ilN=0,ilP=0,ilVac=0,ilNext=0;
function ilcRings(x,y,px,f,k0,m0,best){
  for(let k=mx(0,k0-1);k<=k0+1;k++){
    const n=ilcRound(k),mk=floor(m0*n);
    for(let m=mk-1;m<=mk+1;m++)best=ilcBody(ilcCell(f,k,(m%n+n)%n),x,y,px,best)
  }
  return best
}
function ilcFiles(x,y,px,best){
  const q=ilcSquare(floor(x/ILB),floor(y/ILB)),n=ilBN[q];
  for(let e=0,p=(ILN+q*ILB_N)*ILQ;e<n;e++,p+=ILQ)best=ilcBody(p,x,y,px,best);
  return best
}
function ilcBody(p,x,y,px,best){
  const T=ilT,is=T[p+3];if(is<=0)return best;
  const dx=x-T[p+4],dy=y-T[p+5];if(dx*dx+dy*dy>110)return best;
  const c=T[p+6],s=T[p+7],u=dx*c+dy*s,v=dy*c-dx*s,z=T[p+8],z2=T[p+9],w=T[p+10],ring=z2<0.085;let d=0,n=0;
  if(is===2&&!ring){
    // A cell on its own is rounder or drawn out along the fibers, with its nucleus toward one end.
    const r=3.1+0.8*w,lean=(z<0.5?-1:1)*(0.4+1.1*z2);
    d=(1-hyp(u/(r+2.9+1.3*z),v/(r+0.85)))*(r+0.85);
    if(d>-1.5)n=nucl(u-lean,v,r+0.25,r*(0.7+0.24*z),1,0,px,1.6+0.45*z,0.46)
  }else{
    const hw=ring?5.4:4.1+0.95*z,hl=ring?5.8:5.5+0.6*z2,a4=u/hl,b4=v/hw;
    // Neighbors press against each other, so a cell is nearly square along the file.
    d=(1-sqrt(sqrt(a4*a4*a4*a4+b4*b4*b4*b4+0.5*a4*a4*b4*b4)))*hw;
    if(d>-1.5){
      const t=1.7*(w-0.5),a=ring?1.75:3.05+1.15*z2,b=ring?3.7:mn(a,2.62+0.95*w),
        U=u-(ring?(z<0.5?-3.5:3.5):0.7*(z-0.5)),V=v-0.5*(z2-0.5);
      n=nucl(U,V,a,b,ring?1:cos(t),ring?0:sin(t),px,1.55+0.5*w,0.4+0.25*z);
      if(ring){const r=hyp(u-(z<0.5?0.9:-0.9),v),o=aa(2.75-r,px);if(o>ilVac)ilVac=o*(1-0.8*aa(0.85-r,px))}}
  }
  if(n>ilN){ilN=n;ilP=p}
  if(d>best){ilNext=best;if(n>=ilN||ilN<=0)ilP=p;return d}
  if(d>ilNext)ilNext=d;
  return best
}
// Collagen in bundles along a ring, with narrow clefts. s along, g across (um).
function ilcFibers(x,y,s,g,px,amt){
  let E=px>4?fibFar(px,amt,0.185,0.0023,0.0083):amt;
  if(px>8&&px<390)E*=1+0.135*sstep(8,20,px)*lowGrain(s*0.22,g);
  if(px<20){
    const d=det(px,4,20),p=fibLp(s,g),wv=3*vnoise(s/70,g/70,904),
      n=0.6*vnoise(p/5,wv,905)+0.4*vnoise(p/3.1+17.3,9.1-wv,906),
      band=vnoise(p/17+0.004*s,s/260,41018),cleft=vnoise(p/6.5,s/115,41073);
    E*=1+d*((n-0.5)*0.52+(band-0.5)*0.42+(vnoise(x/11,y/11,908)-0.5)*0.2);
    if(cleft<0.23)E*=1-d*0.72*sstep(0.23,0.12,cleft)
  }
  return E
}
// A fibroblast lies along the collagen that runs through its own middle, round the unit at (X,Y) within its rings.
function ilcFibroblast(x,y,px,few,X,Y,rings){
  if(px>=5)return FIBH;
  const w=det(px,2,5);voro(x,y,36,0.9,909);let h=0;
  if(vF<8.5&&h2(vI,vJ,910)<few){
    const dx=vDx,dy=vDy,i=vI,j=vJ,a=x-dx,b=y-dy,q=hyp(a-X,b-Y)||1;
    let c=(Y-b)/q,s=(a-X)/q;
    if(q>rings){fibDir(a,b);c=fbC;s=fbS}
    h=nucl(dx,dy,6.5,1.2,c,s,px,1.85,0.15);
    if(px<CELL_PX&&(h>0||cellTry)&&x===gX&&!cellAsk(i,j,909,dx,dy,6.5,1.2,c,s))h=0
  }
  return mix(FIBH,h,w)
}
// The collagen gives way gradually to the loose tissue of an open seam. Does one lie beyond the nearest border?
function ilcFray(x,y,k,R,X,Y){
  if(ilcSeam(x,y)<1.5)return false;
  voroB(x,y,84,0.9,11,5);
  const h=hi(vNI,vNJ,11),u=(vNI+0.5+((h&65535)/65536-0.5)*0.9)*84,v=(vNJ+0.5+((h>>>16)/65536-0.5)*0.9)*84;
  return brFat(u,v,k,R,u-X,v-Y)
}
// (X,Y): the middle of the unit (ui,uj) of kind k and radius R, and out the
// distance to its outline.
function ilcStroma(x,y,px,amt,k,R,ui,uj,X,Y,out){
  const L=ilcLoad(x,y),lab=gLab,wl=sstep(0.03,0.34,L),near=det(px,4.5,8),crowd=ilcCrowd(x,y,L,px),
    halo=k?ilcHalo(ui,uj):0,ring=out<halo+10,wr=k?wl*sstep(halo+95,halo-25,out):0;
  // The collagen is the breast's own. It is denser where few cells have entered it, and
  // bends round a duct or lobule.
  let e=oE;const h=oH;
  fibFew=0;fibro(x,y,px,amt+wl*(0.1-0.1*crowd),500);fibFew=1;let E=oE-e;oE=e;oH=h;
  if(wr>0)E=mix(E,ilcFibers(x,y,abs(atan2(y-Y,x-X))*(R+60),out+26*(vnoise(x/74,y/74,41067)-0.5),px,amt+0.05),wr);
  if(near&&fcB<13&&fcPX===x&&fcPY===y&&fcS===5)E=mix(ilcFray(x,y,k,R,X,Y)?mn(E,0.4):E,E,mx(1-near,sstep(1,13,fcB)));
  let H=ilcFibroblast(x,y,px,0.45-0.14*wl,X,Y,k&&L>0.1?R+halo:0);gLab=lab;
  if(near){
    let best=-99;ilN=0;ilVac=0;ilP=0;ilNext=-99;   // (nothing near: too far off for a cleft at any pixel size)
    if(ring){
      ilUX=X;ilUY=Y;ilUR=R;ilUK=k;ilUI=ui;ilUJ=uj;
      best=ilcRings(x,y,px,1+((ui&127)<<7|(uj&127)),floor((out-ILC_R0)/ILC_RD+0.5),atan2(y-Y,x-X)/TAU,best)}
    if(out>halo-6)best=ilcFiles(x,y,px,best);
    const cover=aa(best,px),
      // The files lie in clefts between the bundles.
      slit=aa(best+6.4*sstep(0.42,0.95,vnoise(x/37,y/37,41019))*vnoise(x/7.5,y/7.5,41020)-0.5,px+0.6)*(1-cover)*det(px,2,7);
    if(cover>0||slit>0){
      if(cellTry&&cover>0.2)cellSeen=false;   // (a fibroblast gives way to them)
      const w=det(px,1.3,6),z=ilT[ilP+10],n=ilN,cy=0.29+0.09*(z-0.5)+0.07*secFibre*speck(x/2.1,y/2.1),
        seam=ilNext>0?0.1*w*line(best-ilNext,0.75,px):0;
      if(cover>0.5)gLab=ILC+(ilVac>0.5?' \u00b7 intracytoplasmic lumen':ilT[ilP]>0?' \u00b7 targetoid ring':ilT[ilP+3]===2?' \u00b7 scattered cells':' \u00b7 single file');
      E=mix(E*(1-0.7*slit*near),mix(0.245,cy*(1-0.75*ilVac)-0.05*c01(n)-seam,w),cover*near);
      H=mix(H*(1-slit*near),mix(0.468,0.105*(1-0.8*ilVac)+n,w),cover*near);
      if(brsMode)ilcMark(cover*near,n,best,px,w)
    }
  }
  if(near<1){   // the mean of what the cells cover (measured)
    const c=(1-near)*ilcCover(crowd);
    E=mix(E,0.245,c);H=mix(H,0.468,c);oY+=0.02*c;
    if(c>0.05)gLab=ILC;
    if(brsMode)ilcMarkFar(c)}
  oE+=E;oH+=H
}
function ilcCover(crowd){return 0.5*(1-exp(-1.05*crowd))}

// Between fat cells. The seam between two of them opens to hold a cell or two,
// and the fat cells stay whole, only smaller.
function ilcSeam(x,y){
  const L=ilcLoad(x,y);
  return L<=0?-1:mn(11.2,sstep(0.02,0.5,L)*(7*sstep(0.22,0.6,vnoise(x/190,y/175,41021))+8.5*sstep(0.62,0.95,vnoise(x/410,y/390,41022))-0.6))
}
// How far inside its fat cell a point lies once the seam has opened (um). The smaller
// the cell gets, the rounder it is.
function ilcFatDepth(w){
  if(ilcFatGone())return -14;
  const d=mn(fcD,32)-w;
  return w<=0?fcD:mix(d,sMin(d,ifR+3-w-fcF,13),sstep(0,5,w))
}
// One that would be left as a mere remnant is gone, and gone as a whole, even where the seam has closed again.
let ifX=NaN,ifY=NaN,ifR=0,ifGone=false;   // the last fat cell, its radius and its fate
function ilcFatGone(){
  if(fcX!==ifX||fcY!==ifY){
    ifX=fcX;ifY=fcY;ifR=1.5*cellInr(fcI,fcJ,84,0.9,11);
    const w=ilcSeam(fcX,fcY);ifGone=w>0.3&&ifR-1.3*w<19}
  return ifGone
}
function ilcFatSeat(x,y,p,q){
  // Of two that would overlap, one stays.
  if(cellInr(p,q,9.3,0.72,41023)<3.2)for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    if(!a&&!b||h2(p+a,q+b,41026)<h2(p,q,41026))continue;
    const h=hi(p+a,q+b,41023);
    if(hyp((p+a+0.5+((h&65535)/65536-0.5)*0.72)*9.3-x,(q+b+0.5+((h>>>16)/65536-0.5)*0.72)*9.3-y)<6.4)return 0}
  const w=ilcSeam(x,y);if(w<=0)return 0;
  buUnit(x,y);const k=buK,R=buR,X=buX,Y=buY;
  fatPatch(x,y);
  if(!brFat(fcX,fcY,k,R,X-x+fcX,Y-y+fcY)||w<3.6&&!ilcFatGone())return 0;
  const room=-ilcFatDepth(w);
  if(room<=3.2||h2(floor(x*3),floor(y*3),41079)>0.3+0.62*vnoise(x/120,y/110,41080))return 0;
  const r=mn(2.9+0.9*h2(floor(x*5),floor(y*5),41074),room-0.2);
  // The fat may end here, and the collagen beyond it has cells of its own.
  for(let n=0;n<12;n++){
    const a=x+(r+0.5)*cos(n*PI/6),b=y+(r+0.5)*sin(n*PI/6);
    buUnit(a,b);const q=buK,S=buR,u=buX,v=buY,e=q===1?buL:-99;fatPatch(a,b);
    if(flPB<13.5||e>-6||!brFat(fcX,fcY,q,S,u-a+fcX,v-b+fcY)||ilcFatDepth(ilcSeam(a,b))>0.7)return 0}
  return r
}
function ilcFat(x,y,px){
  const w=ilcSeam(x,y);
  // A septum keeps its collagen, and the cells lie beside it. A closed seam still has corners,
  // into which a cell beside them may reach.
  if(px>=30||flPB<13.5||w<=0&&(w<=-1||fcD>px&&!ilcFatGone())){
    fatLob(x,y,px);
    if(w>0&&px>=30){   // the share of the fat that open seams take, and how many cells they hold (measured)
      const c=mn(0.115*w+0.028*sstep(0,0.5,w),0.318+0.0327*w),held=sstep(0,6.5,w);
      lobMix(c,0.325,mix(FATSH,0.17,held),0,0);if(c>0.4)gLab=ILC;if(brsMode)ilcMarkFar(0.55*c*held)}
    return}
  // (breast() has just found the fat cell here and the septum beside it)
  const d=ilcFatDepth(w),e0=oE,h0=oH,wall=flPB,
    // How far the seam has opened: from the corners that any fat cells leave between them to loose
    // stroma, and to stroma with cells in it. A cell that is gone leaves both, up to the septum.
    all=ilcFatGone()?sstep(0,6,fcB+6*sstep(19.5,13.5,flPB)):0,open=mix(sstep(0,3.6,w),1,all),held=mix(sstep(0,6.5,w),1,all);
  let fE=0,fH=0,cover=aa(-d,px);
  if(cover<1){
    fcPX=x;fcPY=y;fcS=5;fat(x,y,px,mx(0,d));fcS=0;fE=oE-e0;fH=oH-h0;oE=e0;oH=h0;gLab='Adipose tissue'}
  if(cover>0){
    const dt=det(px,1.3,6);let n=0,body=0,pi=0,pj=0,U=0,V=0,A=1,B=1;
    if(dt){
      // Every cell that could reach this point is asked, as three may lie close together.
      const ix=floor(x/9.3),iy=floor(y/9.3),far=(5.5+px)*(5.5+px);
      for(let j=iy-1;j<=iy+1;j++)for(let i=ix-1;i<=ix+1;i++){
        const q=hi(i,j,41023),X=(i+0.5+((q&65535)/65536-0.5)*0.72)*9.3,Y=(j+0.5+((q>>>16)/65536-0.5)*0.72)*9.3,a=x-X,b=y-Y,f=a*a+b*b;
        if(f>=far)continue;
        const r=unitOnce(i,j,41024,X,Y,ilcFatSeat);if(!r)continue;
        const t=PI*h2(i,j,41025),c=cos(t),s=sin(t),u=a*c+b*s,v=b*c-a*s,o=r*(0.76+0.2*h2(i,j,41026)),
          m=nucl(u,v,r,o,1,0,px,1.6+0.4*h2(i,j,41078),0.46),k=aa(r+1.6-sqrt(f),px);
        if(m>n||!n&&k>body){pi=i;pj=j;U=u;V=v;A=r;B=o}
        if(m>n)n=m;
        if(k>body)body=k}
    }
    // The collagen of a septum frays out into it.
    const fray=(1-body)*open*sstep(26,13.5,wall+9*(vnoise(x/14,y/14,41028)-0.5)),
      E=mix(mix(FATSE,0.37,open),0.66,fray)+0.16*open*(vnoise(x/9,y/9,41027)-0.5)-0.05*body,H=mix(FATSH,0.03,open)+0.07*body,
      e=mix(mix(FATSE,0.325,held),E-0.05*n,dt),h=mix(mix(FATSH,0.17,held),H+n,dt);
    if(cover>0.5)gLab=n>0.5||body>0.5||!dt&&held>0.5?ILC+' \u00b7 cells between adipocytes':'Fibrous stroma';
    oE=e0+fE*(1-cover)+e*cover;oH=h0+fH*(1-cover)+h*cover;
    if(brsMode)ilcFatMark(pi,pj,n,body,cover,held,px,dt,U,V,A,B)
  }else{oE=e0+fE;oH=h0+fH}
}

// Lobular carcinoma in situ fills and distends the acini of a lobule. These lie
// closer together than the acini of the normal lobule at the same place.
const lcisSite=new Map();
function lcisHere(i,j){
  const key=i*4096+j;let v=lcisSite.get(key);
  if(v===undefined){
    const h=hi(i,j,492),x=(i+0.5+((h&65535)/65536-0.5)*0.9)*4200,y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*4200;
    v=i===-24&&j===95||ilcLoad(x,y)>0.24&&h2(i,j,41030)<0.46;lcisSite.set(key,v)}
  return v
}
function lcisDepth(x,y){
  unitBorder(x+22*(vnoise(x/88,y/88,41075)-0.5),y+22*(vnoise(x/88,y/88,41076)-0.5),97,0.96,41031,26,1);
  return sMin(vBS-2.6-6*h2(vI,vJ,41032),34+32*h2(vI,vJ,41033)-vF,16)
}
// About the radius of the acinus just found, one number for all of it.
function lcisRadius(k){let m=1e9;for(let p=k+8;p<k+32;p+=3)m=mn(m,sides[p]);return mn(m+5,34+32*h2(vI,vJ,41033))}
// The remaining lumen of an acinus (middle at cx, cy) that is only partly filled. Its row of luminal cells needs room on every side.
function lcisHole(i,j,cx,cy){return h2(i,j,41034)<0.2?unitOnce(i,j,41034,cx,cy,lcisLumen):0}
function lcisLumen(cx,cy,i,j){
  const r=8+7*h2(i,j,41035),t=r+11.5;
  for(let n=0;n<16;n++){
    unitBorder(cx+t*cos(TAU*n/16),cy+t*sin(TAU*n/16),97,0.96,41031,26,1);
    if(vI!==i||vJ!==j||sMin(vBS-2.6-6*h2(i,j,41032),34+32*h2(i,j,41033)-t,16)<5)return 0}
  return r
}
// Does the acinus just found belong to the lobule of radius R round (X,Y)?
function lcisIn(R,X,Y){
  const k=(41031&15)*80,x=sides[k+78],y=sides[k+79];
  return R*lobO(x,y)-hyp(x-X,y-Y)>=36&&nipDuctD(x,y,3)>=70
}
function lcisAcini(x,y,px,R,X,Y){
  const e=lcisDepth(x,y),k=(41031&15)*80,cx=sides[k+78],cy=sides[k+79],i=vI,j=vJ,r=vF,dx=vDx,dy=vDy,size=lcisRadius(k);
  if(e<=-px)return false;
  if(!lcisIn(R,X,Y))return false;
  if(e<=0){oE+=0;return false}
  const w=det(px,1.2,5),hole=lcisHole(i,j,cx,cy);
  if(hole&&r<hole+11.5){
    // The luminal cells that are left keep their own nuclei and their adhesion.
    if(r<hole){gLab='Acinar lumen';oE+=0.07;return true}
    const t=atan2(dy,dx),n=Math.round(TAU*(hole+5.5)/8.6),h=ringN(t,r,r,hole+5.6,n,2.6,2.45,px,1.9,0.35,i*7+j);
    gLab=LCIS+' \u00b7 residual luminal cells';oE+=mix(0.427,0.47,w);oH+=mix(0.26,0.08+h,w);
    if(brsMode)lcisLuminalMark(t,r-hole,n,h,px,w,i*7+j);
    return true}
  if(e<0.9){gLab=LCIS+' \u00b7 basement membrane';oE+=0.52;oH+=0.05;return true}
  if(e<4.6){
    // Flattened myoepithelial cells, now far apart.
    const t=atan2(dy,dx),n=mx(4,Math.round(TAU*size/20)),h=ringN(t,r,e,2.75,n,0.9,3.7,px,2.1,0.2,i*3+j*5);
    gLab=LCIS+' \u00b7 myoepithelial layer';oE+=0.4;oH+=0.09+mix(0.16,h,w);
    if(brsMode)lcisMyoMark(t,n,h,px,w,i*3+j*5);
    return true}
  gLab=LCIS;lcisCells(x,y,px,w,e,hole?r-hole-11.5:99);return true
}
function lcisSeat(x,y,i,j){
  let e=lcisDepth(x,y);const k=(41031&15)*80,f=vF,g=lcisHole(vI,vJ,sides[k+78],sides[k+79]);
  if(e<4.6)return 0;
  if(e<12)e=4.6+(e-4.6)/mx(1,1.05*hyp(lcisDepth(x+1,y)-e,lcisDepth(x,y+1)-e));   // (the acinus narrows faster than a true distance would)
  const room=mn(e-4.7,g?f-g-11.5:99),r=mn(room,1.04*cellInr(i,j,9.5,0.56,41036));
  // A few cells hold a vacuole that pushes the nucleus to the side (10 more), where there is room for it.
  return r<1.9?0:mn(3.2+0.6*h2(i,j,41037),r)+(room>4.5&&h2(i,j,41038)<0.06?10:0)
}
function lcisCells(x,y,px,w,e,far){
  let n=0,side=9,i=0,j=0,vac=0,U=0,V=0,A=1,B=1;   // (U,V): the offset from the middle of the nucleus along its axes A and B
  if(w){
    voro2(x,y,9.5,0.56,41036);
    const a=vDx,b=vDy,f=vF,a2=wDx,b2=wDy,g=vF2,i2=wI,j2=wJ;i=vI;j=vJ;
    side=(g*g-f*f)/(2*hyp(a-a2,b-b2));
    const z=h2(i,j,41038),seat=unitOnce(i,j,41037,x-a,y-b,lcisSeat),sig=seat>9,r=sig?seat-10:seat;
    if(r){
      const t=PI*h2(i,j,41039),u=a*cos(t)+b*sin(t),v=b*cos(t)-a*sin(t);
      U=u-(sig?2.6:0);V=v;A=sig?1.6:r;B=sig?3.2:r*(0.88+0.1*z);
      n=nucl(U,V,A,B,1,0,px,1.55+0.4*z,0.45);
      if(sig)vac=aa(2.3-hyp(u+1.1,v),px)}
    if(g<3.9+px){const q=unitOnce(i2,j2,41037,x-a2,y-b2,lcisSeat),z2=h2(i2,j2,41038);
      if(q&&q<9){
        const t=PI*h2(i2,j2,41039),c=cos(t),s=sin(t),o=q*(0.88+0.1*z2),m=nucl(a2,b2,q,o,c,s,px,1.55+0.4*z2,0.45);
        if(m>n){n=m;i=i2;j=j2;U=a2*c+b2*s;V=b2*c-a2*s;A=q;B=o}}}
  }
  // The cells hang together loosely, with a pale line between them.
  const gap=line(side,0.45,px)*w;
  oE+=mix(0.24,0.31+0.08*secFibre*speck(x/2,y/2)-0.13*gap-0.06*c01(n)-0.2*vac,w);
  oH+=mix(0.356,0.095+n-0.05*gap,w);
  if(brsMode)lcisMark(i,j,n,side,px,w,U,V,A,B)
}
function lcisFar(x,y,px){
  // From far off an involved lobule is one tone, as a normal one is.
  const w=det(px,16,40),e=oE,h=oH;let E=0.254,H=0.186;
  if(w>0){brD=1;breast(x,y,px);brD=0;E=mix(0.254,oE-e,w);H=mix(0.186,oH-h,w)}
  const m=oMarker;oE=e+E;oH=h+H;gOrg='Breast';if(w<0.5)gLab=LCIS;
  if(brsMode){lcisMarkFar();oMarker=mix(oMarker,m,w)}
}

// ----- the axillary node -----
// Small tumor cells fill the sinus and spread between the lymphocytes one by one, with
// little change in the look of the node at low power. They are paler and larger than
// lymphocytes, with more cytoplasm. Toward the front ever fewer of them stand among the
// native cells.
function ilcNodeShare(x,y,o){
  const e=idcRim(x,y,idcDepth(x,y,o));
  return e<4?0:sstep(0,210,e+120*(vnoise(x/130,y/120,41081)-0.5))*(0.5+0.62*vnoise(x/260,y/210,41082))
}
function ilcNodeSeat(x,y){return ilcNodeShare(x,y,ilHost)}
let ilHost=null;
function ilcNode(x,y,px,d,o){
  const depth=idcDepth(x,y,o),rim=idcRim(x,y,depth);
  if(rim<0){if(px<CELL_PX&&rim> -38)cellEdge=true;return false}
  const share=ilcNodeShare(x,y,o),w=det(px,1.2,5),strand=vnoise(x/180,y/64,41083)-0.5,
    band=sstep(0.052,0.02,abs(strand))*sstep(60,190,rim)*sstep(0.42,0.62,vnoise(x/420,y/380,41084));
  gLab=IDC_NODE+' \u00b7 single lobular cells';
  let E=0.24+0.05*lowGrain(x,y),H=0.045,n=0;
  if(band){   // thin strands of collagen
    const e=oE,h=oH;fibFew=0;fibro(x,y,px,0.5,2333);fibFew=1;E=mix(E,oE-e,band);oE=e;oH=h}
  if(w){
    if(px<CELL_PX&&rim<22)cellEdge=true;
    voro2(x,y,8.7,0.7,41085);
    const i=vI,j=vJ,a=vDx,b=vDy,f=vF,i2=wI,j2=wJ,a2=wDx,b2=wDy,g=vF2;ilHost=o;
    const one=ilcNodeCell(x,y,px,i,j,a,b,f,w),E1=ilNE,c1=ilNB;
    n=one;E+=E1;
    if(g<5+px){const v=oMarker,z=ilcNodeCell(x,y,px,i2,j2,a2,b2,g,w);if(z>n||ilNB>c1){n=mx(n,z);E+=ilNE-E1}else oMarker=v}
  }
  // Mean of the lymphocytes and the tumor cells (measured).
  oE+=mix(0.246,E,w);oH+=mix(0.343,H+n,w);oY+=0.027*(1-w);
  if(brsMode&&brsMode<6&&w<1)oMarker=mix((brsMode<4?1.3:0.5)*share*BRS_EPI[brsMode][3],oMarker,w)
}
let ilNE=0,ilNB=0;
// Either a tumor cell or a lymphocyte stands at each place.
function ilcNodeCell(x,y,px,i,j,a,b,f,w){
  const tumor=h2(i,j,41086)<unitOnce(i,j,41085,x-a,y-b,ilcNodeSeat),z=h2(i,j,41087),t=PI*h2(i,j,41088),inr=cellInr(i,j,8.7,0.7,41085),
    r=mn(inr*1.02,tumor?3.15+0.95*z:2.55+0.35*z),q=tumor?0.76+0.2*h2(i,j,41089):0.93;
  let n=nucl(a,b,r,r*q,cos(t),sin(t),px,tumor?1.5+0.4*z:2.3,tumor?0.48:0.1);const m=nM;ilNE=ilNB=0;
  if(cellEdge&&(n>0||cellTry)&&!cellAsk(i,j,41085,a,b,r+0.3,r*q+0.3,cos(t),sin(t)))n=0;
  if(tumor){
    const d=mn(r+1.7,inr*1.25)-f;ilNB=aa(d,px);ilNE=ilNB*(0.09-0.05*c01(n));
    if(brsMode&&w){
      if(brsMode===6){if(n>0)herProbe(3,i,j,a*cos(t)+b*sin(t),b*cos(t)-a*sin(t),r,r*q,m,px,w)}
      else{const v=oMarker;brsCell(3,i,j,i,j,n>0?m:0,0,mx(0,d),mx(0,d),px,w,0);oMarker=mx(v,oMarker*(brsMode<4?1:ilNB))}}
  }else{
    if(n>0&&m*w>0.5)gLab='Lymphocyte';
    if(brsMode===3&&n>0&&h2(i,j,41090)<0.05)oMarker=mx(oMarker,0.8*m*w)}
  return n
}
