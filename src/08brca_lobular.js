// Invasive lobular carcinoma of classic type, with lobular carcinoma in situ.
// The tumor clears no space for itself. The breast keeps its ducts, lobules and
// fat, and small cells spread through the collagen in single file. Round a duct
// or lobule the files bend like the rings of a target. The wall of the breast is
// drawn as ever, but with ilcOn set, and breast() hands its stroma, its fat and
// the involved lobules to the functions here.
let ilcOn=false;
const ILC='Invasive lobular carcinoma',LCIS='Lobular carcinoma in situ',ILC_C=cos(-0.41),ILC_S=sin(-0.41);
function ilcRegister(){
  NEW(add('Breast',EL(-98.1,408.7,19,17.1,0,1.2),0,ilcBreast,{path:'ilc',sex:0,app:1}))
}
function ilcBreast(x,y,px){
  ilcOn=true;breastWall(x,y,px,gDb,PL[1].apps[0]);ilcOn=false
}
// How heavily the tumor infiltrates a place, 0 to 1. It fades out without an edge.
function ilcLoad(x,y){
  const q=hyp((x+98100)/12300,(y-408700)/11100);
  if(q>1.5)return 0;
  return sstep(1.06,0.34,q+0.66*(vnoise(x/2900,y/2900,41001)-0.5)+0.3*(vnoise(x/860,y/860,41002)-0.5))
}
// The share of the possible files that are there. They come in groups.
function ilcShare(x,y,L){
  return L<=0?0:sstep(0,0.14,L)*(0.10+0.70*L)*(0.34+1.24*vnoise(x/330,y/255,41010))
}
// The collagen runs along the level lines of this function, in um across the
// fibers, and so do the files. It bends over several millimeters and again over
// a few hundred um, always gently enough to keep one line from meeting the next.
function ilcAcross(x,y){
  return y*ILC_C-x*ILC_S+ilcBend(x,y)
}
function ilcBend(x,y){
  return 1750*(vnoise(x/5300,y/5300,41003)-0.5)+640*(vnoise(x/1550,y/1550,41004)-0.5)+128*(vnoise(x/410,y/410,41005)-0.5)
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
// One cell of a file. Row k follows a level line, and m counts along it. Near a
// unit (f>0) the row is a ring at a fixed distance. The middle of the cell is
// found from these numbers alone, so every point of the cell agrees on it. A
// cell stands only where stroma lies all round it.
const ILN=4096,ilT=new Float64Array(ILN*11).fill(NaN);
let ilUX=0,ilUY=0,ilUR=0,ilUK=0,ilUI=0,ilUJ=0;
function ilcCell(f,k,m){
  const p=((k*97+m*13+f*31)&(ILN-1))*11,T=ilT;
  if(T[p]===f&&T[p+1]===k&&T[p+2]===m)return p;
  T[p]=f;T[p+1]=k;T[p+2]=m;T[p+3]=0;
  const h=hi(k,m,41006+f),a=(h&255)/255-0.5,b=((h>>>8)&255)/255-0.5;
  let x=0,y=0,c=1,s=0,here=0;
  if(f){
    const n=ilcRound(k),t=(m+0.5+0.5*a)/n*TAU,q=floor(m/9+2*h2(k,3,41014+f)),v=mx(5,Math.round(n/9)),
      g=ILC_R0+ILC_RD*k+3.4*b+7.5*(vn1p(t/TAU*v,v,41061+f+k)-0.5)+9*(vn1p(t/TAU*3,3,41062+f)-0.5);
    c=cos(t);s=sin(t);
    let r=ilUR+14+g;
    if(g>ilcHalo(ilUI,ilUJ)+2)return p;
    if(ilUK===1){
      // Go out along this ray to where the uneven outline of the lobule is g away.
      const at=v=>v-ilUR*lobO(ilUX+v*c,ilUY+v*s)-g;
      let v=ilUR+g,e=at(v),w=v-e;
      for(let n=0;n<14;n++){
        const q=at(w);if(abs(q)<0.05)break;
        const t=mx(-60,mn(60,q===e?q:q*(w-v)/(q-e)));v=w;e=q;w-=t}
      if(abs(at(w))>0.5)return p;
      r=w}
    x=ilUX+r*c;y=ilUY+r*s;
    const z=c;c=-s;s=z;
    const L=ilcLoad(x,y);
    here=h2(k,q,41014+f)<sstep(0.02,0.25,L)*(0.26+0.36*L)*sstep(1.2,0.5,g/ilcHalo(ilUI,ilUJ))*(0.3+1.5*vn1p(t/TAU*4,4,41063+f));
  }else{
    const len=h2(k>>2,1,41007)<0.4?46:21,q=floor(m/len+h2(k,0,41007)),d=m/len+h2(k,0,41007)-q,from=0.45*h2(k,q,41011);
    if(d<from||d>from+0.16+0.8*h2(k,q,41012))return p;
    // Each file has bends of its own. In some, two rows of cells interlock.
    // Follow the line across the files to the level of this one.
    const twin=h2(k,q,41060)<0.17?(m&1?3.9:-3.9):0,
      u=(8.9*(m+0.5)+9*(vnoise(m/2.6,k*0.71,41064)-0.5)+1.7*a)*1,
      to=15.4*(k+0.5)+4*(h2(k,q,41009)-0.5)+2.2*b+twin+7.6*(vnoise(m/10.5,k*0.63,41065)-0.5)+4*(vnoise(m/3.7,k*0.57,41066)-0.5);
    const at=v=>v-to+ilcBend(u*ILC_C-v*ILC_S,u*ILC_S+v*ILC_C);
    let v=to,e=at(v),w=v-e;
    for(let n=0;n<14;n++){
      const g=at(w);if(abs(g)<0.01)break;
      let t=g===e?g:g*(w-v)/(g-e);t=mx(-300,mn(300,t));
      v=w;e=g;w-=t}
    if(abs(at(w))>0.05)return p;
    x=u*ILC_C-w*ILC_S;y=u*ILC_S+w*ILC_C;
    here=h2(k,q,41008)<ilcShare(x,y,ilcLoad(x,y));
    if(here){
      const gx=ilcAcross(x+1.5,y)-ilcAcross(x-1.5,y),gy=ilcAcross(x,y+1.5)-ilcAcross(x,y-1.5),g=hyp(gx,gy);
      c=gy/g;s=-gx/g}
  }
  if(!here||h2(k,m,41015)<0.07)return p;
  const i=f?ilUI:undefined,j=f?ilUJ:undefined;
  for(let n=0;n<7;n++)if(!ilcFree(n?x+6.2*cos(n*PI/3):x,n?y+6.2*sin(n*PI/3):y,i,j))return p;
  T[p+4]=x;T[p+5]=y;T[p+6]=c;T[p+7]=s;T[p+8]=(h>>>16)/65536;T[p+9]=h2(k,m,41016);T[p+10]=h2(k,m,41017);
  T[p+3]=1;return p
}
// The number of cells in a ring, and the ring at this point.
const ILC_R0=17,ILC_RD=15.2;
function ilcRound(k){return mx(8,Math.round(TAU*(ilUR+(ilUK===2?14:0)+ILC_R0+ILC_RD*k)/9.6))}

// The cells near a point. body: how far inside the nearest cell it lies (um). The
// nuclei leave their stain in ilN, and ilC, ilS and ilU, ilV are the direction of
// that cell and the offset from its middle.
let ilN=0,ilU=0,ilV=0,ilZ=0,ilP=0,ilVac=0,ilNext=0;
function ilcNear(x,y,px,f,k0,m0,best){
  for(let k=k0-1;k<=k0+1;k++){
    if(f&&k<0)continue;
    const n=f?ilcRound(k):0,mk=f?floor(m0*n):m0;
    for(let m=mk-1;m<=mk+1;m++){
      const p=ilcCell(f,k,f?(m%n+n)%n:m),T=ilT;
      if(!T[p+3])continue;   // (the offsets above keep a cell within one place of its own)
      const dx=x-T[p+4],dy=y-T[p+5];
      if(dx*dx+dy*dy>110)continue;
      const c=T[p+6],s=T[p+7],u=dx*c+dy*s,v=dy*c-dx*s,z=T[p+8],z2=T[p+9],ring=z2<0.085,
        hw=ring?5.4:4.1+0.95*z,hl=ring?5.8:5.5+0.6*z2,a4=u/hl,b4=v/hw,
        // Neighbors press against each other, so a cell is nearly square along the file.
        d=(1-sqrt(sqrt(a4*a4*a4*a4+b4*b4*b4*b4+0.5*a4*a4*b4*b4)))*hw;
      if(d>best){ilNext=best;best=d;ilU=u;ilV=v;ilZ=z;ilP=p}else if(d>ilNext)ilNext=d;
      if(d>-1.5){
        const t=1.7*(T[p+10]-0.5),a=ring?1.75:3.05+1.15*z2,b=ring?3.7:mn(a,2.62+0.95*T[p+10]),
          U=u-(ring?(z<0.5?-3.5:3.5):0.7*(z-0.5)),V=v-0.5*(z2-0.5),n=nucl(U,V,a,b,ring?1:cos(t),ring?0:sin(t),px,1.55+0.5*T[p+10],0.4+0.25*z);
        if(n>ilN){ilN=n;ilP=p}
        if(ring){const r=hyp(u-(z<0.5?0.9:-0.9),v),o=aa(2.75-r,px);if(o>ilVac)ilVac=o*(1-0.8*aa(0.85-r,px))}
      }
    }
  }
  return best
}
// Between the files single cells lie scattered.
function ilcSingleAt(x,y,p,q){
  const L=ilcLoad(x,y);
  if(cellInr(p,q,25,0.7,41070)<8.6)return 0;   // (it has to end within its own place)
  if(L<=0.01||h2(floor(x*7),floor(y*7),41068)>0.5*sstep(0,0.2,L)*(0.25+0.6*L))return 0;
  buUnit(x,y);
  const k=buK,R=buR,i=buI,j=buJ,X=x-buX,Y=y-buY,out=k===1?-buL:k===2?buF-R-14:1e9,near=out<ilcHalo(i,j)+22;
  for(let n=0;n<7;n++)if(!ilcFree(n?x+6.2*cos(n*PI/3):x,n?y+6.2*sin(n*PI/3):y,near?i:undefined,near?j:undefined))return 0;
  const N=ilN,P=ilP,U=ilU,V=ilV,Z=ilZ,W=ilVac,T=ilNext,a0=ilUX,b0=ilUY,r0=ilUR,k0=ilUK,i0=ilUI,j0=ilUJ;let b=-99;
  // Clear of every file: nothing may come within a cell of its middle.
  for(let n=0;n<7&&b<-1.4;n++){
    const a=n?x+5.5*cos(n*PI/3):x,c=n?y+5.5*sin(n*PI/3):y;
    if(near){ilUX=X;ilUY=Y;ilUR=R;ilUK=k;ilUI=i;ilUJ=j;buUnit(a,c);
      b=mx(b,ilcNear(a,c,1,1+((i&127)<<7|(j&127)),floor(((k===1?-buL:buF-R-14)-ILC_R0)/ILC_RD+0.5),atan2(c-Y,a-X)/TAU,-9))}
    b=mx(b,ilcNear(a,c,1,0,floor(ilcAcross(a,c)/15.4),floor((a*ILC_C+c*ILC_S)/8.9),-9))}
  ilN=N;ilP=P;ilU=U;ilV=V;ilZ=Z;ilVac=W;ilNext=T;ilUX=a0;ilUY=b0;ilUR=r0;ilUK=k0;ilUI=i0;ilUJ=j0;   // (the point that asks still needs them)
  return b<-1.4?3.1+0.8*h2(floor(x*5),floor(y*5),41069):0
}
function ilcSingle(x,y,px,best){
  voro(x,y,25,0.7,41070);
  const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF;
  if(f>8.6+px)return best;
  const r=unitOnce(i,j,41070,x-dx,y-dy,ilcSingleAt);
  if(!r)return best;
  // It lies along the fibers, as the files do.
  const a=x-dx,b=y-dy,gx=ilcAcross(a+2,b)-ilcAcross(a-2,b),gy=ilcAcross(a,b+2)-ilcAcross(a,b-2),g=hyp(gx,gy),t=atan2(-gx,gy)+1.1*(h2(i,j,41071)-0.5),
    c=cos(t),e=sin(t),u=dx*c+dy*e,v=dy*c-dx*e,z=h2(i,j,41072),lean=(z<0.5?-1:1)*(0.4+1.1*h2(i,j,41077)),
    n=g?nucl(u-lean,v,r+0.25,r*(0.7+0.24*z),1,0,px,1.6+0.45*z,0.46):0,d=(1-hyp(u/(r+2.9+1.3*z),v/(r+0.85)))*(r+0.85);
  if(d>best){best=d;ilP=-2;ilU=dx;ilV=dy}
  if(n>ilN){ilN=n;ilP=-2}
  ilSI=i;ilSJ=j;return best
}
let ilSI=0,ilSJ=0;
// Collagen in bundles along the files, with narrow clefts. s along, g across (um).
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
// A fibroblast lies along the collagen that runs through its own middle.
function ilcFibroblast(x,y,px){
  if(px>=5)return FIBH;
  const w=det(px,2,5);voro(x,y,36,0.9,909);let h=0;
  if(vF<8.5&&h2(vI,vJ,910)<0.31){
    const dx=vDx,dy=vDy,i=vI,j=vJ,a=x-dx,b=y-dy;
    let c=1,s=0;
    if(ilcLoad(a,b)>0.1){
      const gx=ilcAcross(a+2,b)-ilcAcross(a-2,b),gy=ilcAcross(a,b+2)-ilcAcross(a,b-2),g=hyp(gx,gy);
      c=gy/g;s=-gx/g
    }else{fibDir(a,b);c=fbC;s=fbS}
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
  const L=ilcLoad(x,y),lab=gLab,wl=sstep(0.03,0.34,L),near=det(px,4.5,9),
    halo=k?ilcHalo(ui,uj):0,ring=out<halo+10,wr=k?sstep(halo+95,halo-25,out):0;
  // The fibers of the breast's own stroma turn into those between the files.
  let E=0;
  if(wl<1){const e=oE,h=oH;fibFew=0;fibro(x,y,px,amt,500);fibFew=1;E=oE-e;oE=e;oH=h}
  if(wl>0){
    let e=0;
    if(wr<1)e=ilcFibers(x,y,x*ILC_C+y*ILC_S,ilcAcross(x,y),px,amt+0.03);
    if(wr>0)e=mix(e,ilcFibers(x,y,abs(atan2(y-Y,x-X))*(R+60),out+26*(vnoise(x/74,y/74,41067)-0.5),px,amt+0.05),wr);
    E=mix(E,e,wl)}
  if(near&&fcB<13&&fcPX===x&&fcPY===y&&fcS===5)E=mix(ilcFray(x,y,k,R,X,Y)?mn(E,0.4):E,E,mx(1-near,sstep(1,13,fcB)));
  let H=ilcFibroblast(x,y,px);gLab=lab;
  if(near){
    let best=-9;ilN=0;ilVac=0;ilP=-1;ilNext=-9;
    if(ring){
      ilUX=X;ilUY=Y;ilUR=R;ilUK=k;ilUI=ui;ilUJ=uj;
      best=ilcNear(x,y,px,1+((ui&127)<<7|(uj&127)),floor((out-ILC_R0)/ILC_RD+0.5),atan2(y-Y,x-X)/TAU,best)}
    if(out>halo-6)best=ilcNear(x,y,px,0,floor(ilcAcross(x,y)/15.4),floor((x*ILC_C+y*ILC_S)/8.9),best);
    best=ilcSingle(x,y,px,best);
    const cover=aa(best,px),
      // The files lie in clefts between the bundles.
      slit=aa(best+4.6*sstep(0.46,0.86,vnoise(x/37,y/37,41019))-0.5,px+0.6)*(1-cover)*det(px,2,7);
    if(cover>0||slit>0){
      if(cellTry&&cover>0.2)cellSeen=false;   // (a fibroblast gives way to them)
      const w=det(px,1.3,6),z=ilP<0?0.5:ilT[ilP+10],n=ilN,cy=0.29+0.09*(z-0.5)+0.07*secFibre*speck(x/2.1,y/2.1),
        seam=ilNext>0?0.1*w*line(best-ilNext,0.75,px):0;
      if(cover>0.5)gLab=ILC+(ilVac>0.5?' \u00b7 intracytoplasmic lumen':ring&&out<halo?' \u00b7 targetoid ring':' \u00b7 single file');
      E=mix(E*(1-0.7*slit*near),mix(0.245,cy*(1-0.75*ilVac)-0.05*c01(n)-seam,w),cover*near);
      H=mix(H*(1-slit*near),mix(0.468,0.105*(1-0.8*ilVac)+n,w),cover*near);
      if(brsMode)ilcMark(cover*near,n,best,px,w)
    }
  }
  if(near<1){   // the mean of what the files cover (measured)
    const c=(1-near)*ilcCover(x,y,L);
    E=mix(E,0.245,c);H=mix(H,0.468,c);oY+=0.02*c;
    if(c>0.05)gLab=ILC;
    if(brsMode)ilcMarkFar(c)}
  oE+=E;oH+=H
}
function ilcCover(x,y,L){return 0.29*mn(1.4,ilcShare(x,y,L))+0.012*sstep(0,0.2,L)}

// Between fat cells. The seam between two of them opens to hold a cell or two,
// and the fat cells stay whole, only smaller. (Their depth is exact to 15 um, enough
// for a seam of 11 with the membrane and nucleus beyond it.)
function ilcSeam(x,y){
  const L=ilcLoad(x,y);
  return L<=0?-1:mn(11.2,sstep(0.02,0.5,L)*(7*sstep(0.22,0.6,vnoise(x/190,y/175,41021))+8.5*sstep(0.62,0.95,vnoise(x/410,y/390,41022))-0.6))
}
// How far inside its fat cell a point lies once the seam has opened (um). The smaller
// the cell gets, the rounder it is.
let ifX=NaN,ifY=NaN,ifR=0,ifW=0;   // the last fat cell, its radius and the seam at its middle
function ilcFatDepth(w){
  if(w<=0)return fcD;
  if(fcX!==ifX||fcY!==ifY){ifX=fcX;ifY=fcY;ifR=1.5*cellInr(fcI,fcJ,84,0.9,11);ifW=ilcSeam(fcX,fcY)}
  // One that would be left as a mere remnant is gone.
  return ifR-1.3*ifW<19?-14:mix(fcD-w,sMin(fcD-w,ifR+3-w-fcF,13),sstep(0,5,w))
}
function ilcFatSeat(x,y){
  const w=ilcSeam(x,y);if(w<3.6)return 0;
  buUnit(x,y);const k=buK,R=buR,X=buX,Y=buY;
  fatPatch(x,y);
  if(!brFat(fcX,fcY,k,R,X-x+fcX,Y-y+fcY))return 0;
  const room=-ilcFatDepth(w);
  if(room<=3.2||h2(floor(x*3),floor(y*3),41079)>0.3+0.62*vnoise(x/120,y/110,41080))return 0;
  const r=mn(2.9+0.9*h2(floor(x*5),floor(y*5),41074),room-0.2);
  // The fat may end here, and the collagen beyond it has cells of its own.
  for(let n=0;n<12;n++){
    const a=x+(r+0.5)*cos(n*PI/6),b=y+(r+0.5)*sin(n*PI/6);
    buUnit(a,b);const q=buK,S=buR,u=buX,v=buY;fatPatch(a,b);
    if(flPB<13.5||!brFat(fcX,fcY,q,S,u-a+fcX,v-b+fcY)||ilcFatDepth(ilcSeam(a,b))>0.7)return 0}
  return r
}
function ilcFat(x,y,px){
  const w=ilcSeam(x,y);
  if(w<=0.3||px>=30||flPB<13.5){   // (a septum keeps its collagen, and the cells lie beside it)
    fatLob(x,y,px);
    if(w>0.3&&px>=30){const c=mn(0.86,1.06-(1-w/41)*(1-w/41));lobMix(c,0.325,0.205,0,0);gLab=c>0.4?ILC:gLab;if(brsMode)ilcMarkFar(0.8*c)}
    return}
  // (breast() has just found the fat cell here and the septum beside it)
  const d=ilcFatDepth(w),e0=oE,h0=oH;
  let fE=0,fH=0,cover=aa(-d,px);
  if(cover<1){
    fcPX=x;fcPY=y;fcS=5;fat(x,y,px,mx(0,d));fcS=0;fE=oE-e0;fH=oH-h0;oE=e0;oH=h0;gLab='Adipose tissue'}
  if(cover>0){
    const dt=det(px,1.3,6);let n=0,body=0,pi=0,pj=0;ilN=0;ilVac=0;ilP=-1;
    if(px<9){
      voro2(x,y,9.3,0.72,41023);
      const i=vI,j=vJ,a=vDx,b=vDy,f=vF,i2=wI,j2=wJ,a2=wDx,b2=wDy,g=vF2;
      const r=unitOnce(i,j,41024,x-a,y-b,ilcFatSeat);
      if(r){const t=PI*h2(i,j,41025);n=nucl(a,b,r,r*(0.76+0.2*h2(i,j,41026)),cos(t),sin(t),px,1.6+0.4*h2(i,j,41078),0.46);body=aa(r+1.6-f,px);pi=i;pj=j}
      if(g<5.4+px){const r2=unitOnce(i2,j2,41024,x-a2,y-b2,ilcFatSeat);
        if(r2){const t=PI*h2(i2,j2,41025),m=nucl(a2,b2,r2,r2*(0.76+0.2*h2(i2,j2,41026)),cos(t),sin(t),px,1.6+0.4*h2(i2,j2,41078),0.46);if(m>n){n=m;pi=i2;pj=j2}body=mx(body,aa(r2+1.6-g,px))}}
    }
    const E=0.37+0.16*(vnoise(x/9,y/9,41027)-0.5)-0.05*body,H=0.03+0.07*body;
    const e=mix(0.325,E-0.05*n,dt),h=mix(0.205,H+n,dt);
    if(cover>0.5){gLab=n>0.5||body>0.5?ILC+' \u00b7 cells between adipocytes':'Fibrous stroma'}
    oE=e0+fE*(1-cover)+e*cover;oH=h0+fH*(1-cover)+h*cover;
    if(brsMode)ilcFatMark(pi,pj,n,body,cover,px,dt)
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
  let n=0,side=9,i=0,j=0,vac=0;
  if(w){
    voro2(x,y,9.5,0.56,41036);
    const a=vDx,b=vDy,f=vF,a2=wDx,b2=wDy,g=vF2,i2=wI,j2=wJ;i=vI;j=vJ;
    side=(g*g-f*f)/(2*hyp(a-a2,b-b2));
    const z=h2(i,j,41038),seat=unitOnce(i,j,41037,x-a,y-b,lcisSeat),sig=seat>9,r=sig?seat-10:seat;
    if(r){
      const t=PI*h2(i,j,41039),u=a*cos(t)+b*sin(t),v=b*cos(t)-a*sin(t);
      n=nucl(u-(sig?2.6:0),v,sig?1.6:r,sig?3.2:r*(0.88+0.1*z),1,0,px,1.55+0.4*z,0.45);
      if(sig)vac=aa(2.3-hyp(u+1.1,v),px)}
    if(g<3.9+px){const q=unitOnce(i2,j2,41037,x-a2,y-b2,lcisSeat),z2=h2(i2,j2,41038);
      if(q&&q<9){const t=PI*h2(i2,j2,41039),m=nucl(a2,b2,q,q*(0.88+0.1*z2),cos(t),sin(t),px,1.55+0.4*z2,0.45);if(m>n){n=m;i=i2;j=j2}}}
  }
  // The cells hang together loosely, with a pale line between them.
  const gap=line(side,0.45,px)*w;
  oE+=mix(0.24,0.31+0.08*secFibre*speck(x/2,y/2)-0.13*gap-0.06*c01(n)-0.2*vac,w);
  oH+=mix(0.356,0.095+n-0.05*gap,w);
  if(brsMode)lcisMark(i,j,n,side,px,w)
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
