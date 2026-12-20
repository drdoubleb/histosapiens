// Superficial myxofibrosarcoma over the left iliotibial tract. Distances
// within the lesion are measured outwards from the fascia in micrometres.
function mfsThigh(){
  NEW(add('Subcutis',ST([[165.3,1051],[164,1070],[162.5,1091]],5.7,1),0,mfsTumor,{path:'mfs'}))
}
const mfsLabel='Myxofibrosarcoma · ';
// Center above fascia, level below the dominant nodule, radius, aspect
// and relative cellularity. The smaller nodules extend along fibrous septa.
const mfsNodules=[
  [3180,0,2670,0.62,0.31],[3770,-5310,2090,0.73,0.76],
  [1975,-4160,1180,0.51,0.41],[1540,-7130,1030,0.68,0.25],
  [4770,-8150,965,0.86,0.45],[3370,-9190,795,0.49,0.26],
  [1580,-11330,580,0.59,0.38],[4950,3540,1080,0.69,0.16],
  [2250,4830,1750,0.64,0.64],[4040,6140,1420,0.93,0.47],
  [1730,8150,1155,0.54,0.27],[3600,9290,510,0.64,0.73],
  [980,11420,544,0.46,0.57],[2240,12150,592,0.72,0.23]
];
let mfDense=0,mfSeam=0;
function mfsMargin(u,v){
  const q=u+336*(vnoise(u/660,v/1040,7100)-0.5),
    t=v+468*(vnoise(u/980,v/868,7101)-0.5),
    tail=0.91*sstep(18700,5700,abs(v))+0.09;
  let first=tail*(437+207*vnoise(0,v/1030,7102))-
      abs(u-390-tail*(555+455*(vnoise(0,v/1520,7103)-0.5))),
    next=-1e4,solid=0.4,other=0.4;
  first=mn(first,18400-abs(v));
  for(const f of mfsNodules){
    const b=(t-f[1])*f[3],r=f[2];
    if(abs(b)>r+780)continue;
    const d=r-hyp(q-f[0],b);
    if(d>first){next=first;first=d;other=solid;solid=f[4]}
    else if(d>next){next=d;other=f[4]}
  }
  mfSeam=first-next;
  mfDense=mix(solid,other,0.5*sstep(490,0,mfSeam));
  return sMax(first,next,516)+96*(vnoise(u/107,v/153,7104)-0.5)+
    212*(vnoise(u/370,v/576,7105)-0.5)
}
// Nodule geometry varies over hundreds of microns. Reuse the four
// surrounding samples of this field across adjacent cells. Keep the
// exact fat-cell decision, vessels and nuclei independent of this cache.
const mfsGrid=Array.from({length:128},()=>({i:-999}));
function mfsNode(i,j){
  const p=mfsGrid[(i&31)+32*(j&3)];
  if(p.i!==i||p.j!==j){
    p.i=i;p.j=j;p.d=mfsMargin(i*16,j*16);
    p.dense=mfDense;p.seam=mfSeam
  }
  return p
}
function mfsOutline(u,v){
  const x=u/16,y=v/16,i=floor(x),j=floor(y),a=x-i,b=y-j,
    p=mfsNode(i,j),q=mfsNode(i+1,j),r=mfsNode(i,j+1),s=mfsNode(i+1,j+1);
  mfDense=mix(mix(p.dense,q.dense,a),mix(r.dense,s.dense,a),b);
  mfSeam=mix(mix(p.seam,q.seam,a),mix(r.seam,s.seam,a),b);
  return mix(mix(p.d,q.d,a),mix(r.d,s.d,a),b)
}
// Decide whether the fat profile survives by testing its own center.
// Use the normal septal banks so trapped adipocytes retain their outlines.
function mfsFat(x,y){
  const own=fatLobule(x,y),bank=vBS>13.5&&vBS<155;
  if(bank)fatBank(x,y,own,vBS-13.5);
  if(!bank||!flN)fatSeed(x,y);
  if(bank)fcS=0;
  const X=fcX/1000,Y=fcY/1000;
  wallAt(fcX,fcY,X,Y);
  const u=wSk+wFt+1000*sdf(S.body,X,Y);
  if(u<190||u>wFt-240)return true;
  const m=mfsMargin(u,fcY-1070000);
  return m<12+305*(vnoise(fcX/136,fcY/119,7106)-0.5)+
    206*(h2(fcI,fcJ,7107)-0.5)
}

// Thin curvilinear vessels. The section follows a winding channel for a
// variable distance, narrowing to a slit as it leaves the plane.
// Analytic noise gradients give a vessel tangent and convert the
// contour level into a local distance in one pass.
let mfNx=0,mfNy=0;
function mfsNoise(x,y,seed){
  const i=floor(x),j=floor(y),u=x-i,v=y-j,
    f=u*u*(3-2*u),g=v*v*(3-2*v),a=h2(i,j,seed),
    b=h2(i+1,j,seed)-a,c=h2(i,j+1,seed)-a,d=h2(i+1,j+1,seed)-a-b-c;
  mfNx=6*u*(1-u)*(b+g*d);mfNy=6*v*(1-v)*(c+f*d);
  return a-0.5+b*f+c*g+d*f*g
}
function mfsVessel(x,y,edge){
  const a=367*mfsNoise((0.82*x+0.57*y)/323,(0.82*y-0.57*x)/251,7110),
    dx=367*(mfNx*0.82/323-mfNy*0.57/251),dy=367*(mfNx*0.57/323+mfNy*0.82/251),
    h=a+73*mfsNoise((0.94*x-0.34*y)/104,(0.94*y+0.34*x)/142,7111),
    b=dx+73*(mfNx*0.94/104+mfNy*0.34/142),c=dy+73*(mfNy*0.94/142-mfNx*0.34/104),
    n=mx(0.295,hyp(b,c)),width=vnoise(x/147,y/160,7112),r=4.7+15.1*width*width,
    cut=sstep(0.16,0.47,vnoise(x/191,y/203,7113))*sstep(118,337,edge);
  mfNx=b/n;mfNy=c/n;
  return abs(h/n)-r*cut+22*(1-cut)*(1-cut)
}
// Sample the channel at each red cell's center so its profile stays
// whole even where a vessel bends or narrows abruptly.
function mfsRbc(x,y,px,dx,dy,i,j,edge){
  const u=x-dx,v=y-dy;
  if(h2(i,j,7117)>0.22+0.67*vnoise(u/77,v/64,7115)||mfsVessel(u,v,edge>360?400:mfsEdge(u,v))> -3.13)return 0;
  return redFree(dx,dy,px,3.16,hi(i,j,7118))
}
function mfsBlood(x,y,px,d,edge){
  const w=detL(px,6,64),lumen=aa(-d,px+0.27),wall=aa(2.8-d,px+0.62),
    endo=det(px,1.13,5.7)*sstep(0.58,0.85,vnoise(x/9,y/9,7114)),
    nuc=endo*aa(1.43-abs(d-0.93),px+0.35),
    fill=vnoise(x/77,y/64,7115),occ=0.22+0.67*fill;
  let red=0;
  if(lumen){
    const resolved=det(px,1.46,4.63);
    if(resolved){
      voro2(x,y,7.43,0.68,7116);
      if(vF<5.5)red=mfsRbc(x,y,px,vDx,vDy,vI,vJ,edge);
      if(vF2<5.5)red=mx(red,mfsRbc(x,y,px,wDx,wDy,wI,wJ,edge))
    }
    red=mix(0.34*occ,red,resolved)
  }
  oE=mix(oE,0.58,wall*w);
  oH=mix(oH,0.072,wall*w);
  oE=mix(oE,0.059,lumen*w);
  oH=mix(oH,0.012,lumen*w)+1.86*nuc;
  oR=1.48*red*lumen*w;
  if(wall*w>0.4)gLab=mfsLabel+(nuc>0.43?'endothelial nucleus':'curvilinear vessel')
}
// A large pleomorphic cell with a folded hyperchromatic nucleus, or
// a pseudolipoblast with a crescent of displaced chromatin.
function mfsLarge(x,y,px,i,j,w){
  const a=TAU*h2(i,j,7121),u=x*cos(a)+y*sin(a),v=y*cos(a)-x*sin(a),
    k=h2(i,j,7122),vac=k<0.48,
    s=h2(i,j,7124),
    edge=(vac?10.6:12.7)+2.7*(vnoise(gX/4,gY/4,7123)-0.5)-hyp(u*(0.73+0.17*k),v),
    cell=aa(edge,px+0.62);
  if(!cell)return;
  let h=0,e=0.24+0.26*s+0.14*speck(gX/4,gY/4);
  if(vac){
    const z=(u+2.44)*0.81,b=v+0.57*z,
      body=mx(4.87+0.89*k-hyp(u-0.83,v-0.19),
        mx(2.12+s-hyp(z,b-3.7),2.85-1.2*s-hyp(u-6.12,v+3.65))),
      cleft=aa(body,px+0.54);
    h=nucl(v,u+6.76-0.052*v*v,7.1,2.98,1,0,px,2.54,0.31);
    h=h*(1-cleft)+0.089*cleft;
    e=mix(e,0.056,cleft)
  }else{
    const fold=h2(i,j,7125),
      q=v+(0.011+0.049*fold)*u*u-1.26+0.48*speck(gX/4,gY/4),
      f=u+1.44*sin(q/(1.82+fold)+5*k),l=q-2.29*sin(u/(1.79+s)+5*s);
    h=nucl(f,l,9.4+1.2*s,7.02-0.92*s,1,0,px,2.18+0.67*k,0.36+0.3*s)+
      1.5*aa(1.41-hyp(f-3.25,l-0.66),px)*det(px,0.62,2)
  }
  oE=mix(oE,e,w*cell);oH=mix(oH,0.085+h,w*cell);
  if(cell*w>0.5)gLab=mfsLabel+(vac?'pseudolipoblast':'pleomorphic cell')
}
function mfsEdge(x,y){
  const X=x/1000,Y=y/1000;
  wallAt(x,y,X,Y);
  return mfsMargin(wSk+wFt+1000*sdf(S.body,X,Y),y-1070000)
}
function mfsDensity(x,y,base,septum){
  return c01(base+0.87*(vnoise(x/643,y/829,7140)-0.5)+
    0.32*(vnoise(x/256,y/175,7141)-0.5)+0.13*septum)
}
// Vessel proximity controls both recruitment and the axis of the nucleus.
// Decide at the site center once. Adjacent pixels share a bounded cache.
const mfsSites=Array.from({length:256},()=>({i:-1}));
function mfsSite(i,j){
  const s=mfsSites[(i&31)+32*(j&7)];
  if(s.i===i&&s.j===j&&s.sex===gSex)return s;
  s.i=i;s.j=j;s.sex=gSex;s.on=false;
  const h=hi(i,j,7130),x=(i+0.5+((h&65535)/65536-0.5)*0.61)*13.9,
    y=(j+0.5+((h>>>16)/65536-0.5)*0.61)*13.9,
    edge=mfsEdge(x,y),v=mfsVessel(x,y,edge);
  if(v<7.6)return s;
  const septum=sstep(185,11,mfSeam)*sstep(0,226,edge),
    dense=mfsDensity(x,y,mfDense,septum),
    cuff=sstep(61,13,v),occ=0.053+0.79*dense*dense+0.59*cuff;
  if(h2(i,j,7131)>occ)return s;
  const a=5.49*vnoise(x/149,y/131,7132)+2.38*(h2(i,j,7133)-0.5),
    b=0.87*cuff,turn=b?wrapA(atan2(mfNx,-mfNy)-a):0,
    angle=a+b*(turn>PI/2?turn-PI:turn< -PI/2?turn+PI:turn);
  s.on=true;s.ca=cos(angle);s.sa=sin(angle);s.z=h2(i,j,7134);s.k=h2(i,j,7135);
  // At the infiltrating edge, stay clear of the retained fat cells.
  if(edge<235&&(mfsFat(x,y)||fcD<6.6))s.on=false;
  return s
}
function mfsSpindle(dx,dy,i,j,px,large,lx,ly,weight){
  if(large&&hyp(lx-dx,ly-dy)<19)return 0;
  const s=mfsSite(i,j);
  if(!s.on)return 0;
  const u=dx*s.ca+dy*s.sa,q=dy*s.ca-dx*s.sa,k=s.k,z=s.z,
    l=q+(k-0.5)*0.093*(u*u-8),
    r=3.92+3.47*z,short=1.38+1.77*k+0.31*z,
    u1=u+0.46*sin(l*1.83+3*z),
    n=nucl(u1,l+0.58*sin(u*0.92)*k,r,short,1,0,px,2.12+0.89*k,0.17+0.46*z);
  const cyt=aa(short+1.69-hyp(u*0.34,l*(1+0.095*abs(u))),px+1.56);
  oE+=0.165*weight*cyt;
  if(n>0.71&&weight>0.5)gLab=mfsLabel+'atypical spindle cell';
  return n
}
function mfsTumor(x,y,px){
  wallAt(x,y,x/1000,y/1000);
  const u=wSk+wFt+gDb*1000,v=y-1070000;
  if(u<5||u>wFt-55)return false;
  const edge=px<9?mfsOutline(u,v):mfsMargin(u,v),dense0=mfDense,seam=mfSeam;
  if(edge< -535||edge<570&&mfsFat(x,y))return false;
  const septum=sstep(185,11,seam)*sstep(0,226,edge),
    dense=mfsDensity(x,y,dense0,septum),
    d=mfsVessel(x,y,edge),
    cuff=sstep(58,14,d)*sstep(1,9,d),
    w=det(px,1.51,6.65),f=det(px,4,20),
    n=vnoise(x/53,y/49,7142)-0.5,g=lowGrain(x,y),
    fibers=f?(fibTex(x,y)-0.5)*f:0;
  gLab=mfsLabel+(abs(v)>13700?'fascial extension':edge<160?'infiltrating margin':
    septum>0.6?'fibrous septum':cuff>0.54?'perivascular cuff':dense>0.61?'cellular nodule':'myxoid matrix');
  oE=0.056+0.259*dense+0.19*septum+0.052*cuff+0.076*n+
    fibers*(0.12+0.26*dense+0.11*septum)+0.073*g;
  oH=0.134-0.063*dense+0.059*n+0.047*g;
  let cell=0;
  const largeW=det(px,2,13);
  let large=false,lx=0,ly=0,i=0,j=0;
  if(largeW&&edge>222){
    voro(x,y,66,0.46,7120);
    if(vF<33&&h2(vI,vJ,7129)<0.232){
      lx=vDx;ly=vDy;i=vI;j=vJ;
      const X=x-lx,Y=y-ly,inside=mfsEdge(X,Y);
      large=inside>281&&mfsVessel(X,Y,inside)>19&&
        h2(i,j,7129)<0.128+0.104*mfsDensity(X,Y,mfDense,0)
    }
  }
  if(w){
    voro2(x,y,13.9,0.61,7130);
    // mfsSite may consult the fat tessellation. Save both sites first.
    const a=wDx,b=wDy,p=wI,q=wJ,r=vF2;
    if(vF<=12)cell=mfsSpindle(vDx,vDy,vI,vJ,px,large,lx,ly,w);
    if(r<=12)cell=mx(cell,mfsSpindle(a,b,p,q,px,large,lx,ly,w))
  }
  // Preserve transmitted light as nuclei and vessels shrink below a pixel.
  const mean=0.015+0.181*dense*dense+0.098*cuff;
  oH+=mix(mean,cell*(0.81+0.19*det(px,0.27,2.7)),w);
  oE+=(1-w)*(0.005+0.029*dense*dense+0.019*cuff);
  if(large)mfsLarge(lx,ly,px,i,j,largeW);
  if(d<3.8+0.52*px&&px<64)mfsBlood(x,y,px,d,edge)
}
