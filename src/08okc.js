// A sagittal section of the symphysis. The primary cyst lies in cancellous
// bone below the lower incisor, clear of its socket and of both cortices.
// The outline marks the basement membrane, with lining on the inside and
// a fibrous wall containing a microscopic daughter cyst on the outside.
function addOKC(){
  const outline=crSpline([[-85.6,198.68],[-84.3,198.18],[-82.93,198.52],[-82.52,199.37],
    [-82.55,200.88],[-81.48,202.12],[-81.26,203.87],[-81.52,205.24],[-80.45,206.48],
    [-80.12,207.67],[-80.63,209.4],[-80.47,210.85],[-81.03,212.18],[-82.49,212.94],
    [-83.92,212.52],[-84.55,211.41],[-85.91,210.76],[-86.71,209.33],[-86.56,207.76],
    [-87.21,206.9],[-87.77,205.16],[-87.36,203.3],[-88.22,201.66],[-88.13,200.08],
    [-87.14,199.08]],true,0.089);
  NEW(add('Mandible',mkShape(outline,1,0.063,true),0.86,okc,{path:'okc',red:0.5}))
}
const OKC='Odontogenic keratocyst · ',OKCX=-82490,OKCY=213231,OKCR=176;
// Advance around whole patches of marrow, tapering trabeculae as they
// approach the cyst. The wider cuff at the lower pole holds a satellite.
function okcFront(x,y,d){
  return 420-1000*d+173*bump(y,213200,1000)+138*(vnoise(x/490,y/560,9700)-0.5)
}
function okcPlate(z){
  const cut=mx(0,(z-82)/157);
  return 0.07*sqrt(mx(0,1-cut*cut))
}
function okcWall(x,y,px,d,o){
  mwClose(okcFront,o,30);
  const z=okcFront(x,y,d);
  if(z< -160)return false;
  if(z<239){
    const a=okcPlate(z),n=trabN(x,y);
    if(n<a){
      if(z<62)return false;
      // Size the remaining plate at the centre of each lacuna so a
      // thinned tip does not truncate an osteocyte. Those that the
      // front has not reached go by the native bone.
      let limit=a;
      if(px<5){
        voro(x,y,24,0.76,1113);
        const sx=x-vDx,sy=y-vDy,e=okcFront(sx,sy,sdf(o.sh,sx/1000,sy/1000));
        limit=e<82?0.07:okcPlate(e+13)
      }
      ocNear=0;gLab='Trabecular bone';trabMatrix(x,y,px,n,limit);return
    }
    if(z<160){
      const mk=mkSide(x,y,o,okcFront);
      voroB(x,y,78,0.9,36);
      const u=x-vDx,v=y-vDy,keep=mk?mk<0:okcFront(u,v,sdf(o.sh,u/1000,v/1000))>0;
      if(!(vB<6&&!mk?marrowCordSide(x,y,o,keep,okcFront,true):keep))return obLeave(n,px)
    }
  }
  gLab=OKC+'fibrous wall';
  // Small vessels lie in the wall clear of both epithelial surfaces.
  if(px<14&&d<0.11){
    voro(x,y,104,0.67,9702);
    const r=5.7+7.3*h2(vI,vJ,9703);
    if(vF<r&&h2(vI,vJ,9716)<0.44){
      const sx=x-vDx,sy=y-vDy,u=sdf(o.sh,sx/1000,sy/1000)*1000;
      if(u>44&&u<95&&hyp(sx-OKCX,sy-OKCY)>OKCR+32){
        vesselRing(x,y,px,vDx,vDy,vF,r,2.05,hi(vI,vJ,9717));return
      }
    }
  }
  const collagen=0.33+0.34*vnoise(x/166,y/192,9701);
  fibroP(x,y,px,collagen,o.sh,-1000*d);
  oE*=0.95+0.05*det(px,0.5,4);
  // At these scales fibroP leaves its own fibroblast centre in the
  // Voronoi offsets. Leave room for a whole spindle by the bone tips.
  if(px<5&&oH>0){
    const sx=x-vDx,sy=y-vDy,u=sdf(o.sh,sx/1000,sy/1000),e=okcFront(sx,sy,u);
    if(u<0.036||e<22||hyp(sx-OKCX,sy-OKCY)<OKCR+20||
        e<252&&trabN(sx,sy)<okcPlate(e-13)+0.024)oH=0
  }
}
// Five staggered rows of squamous cells above the palisade. Their
// cytoplasm flattens towards the surface. Close every row on itself
// so that cells stay whole where the count around the cyst restarts.
function okcSquamous(t,L,f,px,w){
  const v=5*f*(0.66+0.34*f),sup=sstep(0.34,1,f),bas=sstep(0.63,0,f);
  const H=0.226+0.21*bas-0.046*sup,E=0.391+0.12*sup;
  gLab=OKC+'squamous lining';
  if(!w){oH=H;oE=E;return}
  let best=1e5,next=1e5,dx=0,dy=0,seed=0;
  for(let j=mx(0,floor(v)-1);j<=mn(4,floor(v)+1);j++){
    const num=Math.round(L/(8.7+1.24*j)),q=t*num/L,k=floor(q);
    for(let i=k-1;i<=k+1;i++){
      const h=hi((i+num)%num,j,9704),a=q-i-0.273-0.454*(h&65535)/65536,
        b=v-j-0.293-0.414*(h>>>16)/65536,e=a*a+b*b;
      if(e<best){next=best;best=e;dx=a;dy=b;seed=h}
      else if(e<next)next=e
    }
  }
  const edge=5*(sqrt(next)-sqrt(best)),r=(seed&511)/511,
    u=dx*10,vv=dy*10,n=nucl(u,vv,2.52+0.67*r,2.71-0.74*sup,1,0,px,1.64+0.45*r,0.5-0.26*sup);
  oH=mix(H,0.058+0.071*bas+n,w)-w*(0.043*sstep(0.43,1.36,px)+0.059*(1-w));
  oE=mix(E,0.46+0.16*sup+0.12*(r-0.5)-0.19*line(edge,0.4,px)-0.21*nM,w)
}
// Flattened dark nuclei persist in the folds of parakeratin. The folds
// run along the lumen. The basal edge remains smooth and lacks rete ridges.
function okcLining(x,y,px,t,L,b,daughter){
  const w=det(px,1,5);
  if(b<10.4){
    gLab=OKC+'palisaded basal cells';
    oH=0.658;oE=0.353;oY=0.047;
    if(!w)return;
    const q=t*Math.round(L/6.32)/L,k=floor(q),j=h2(k,1,9705),
      u=(q-k-0.5)*6.32+0.92*(j-0.5),v=b-4.43-1.52*h2(k,2,9705),
      n=nucl(u+0.37*(j-0.5)*v,v,2.23+0.31*j,3.37+0.64*h2(k,3,9705),1,0,px,2.3,0.15);
    // At intermediate scales softened dark nuclei lose less light than
    // their mean stain would imply. Match the measured transmission.
    oH=mix(oH,0.158+n,w)-w*(0.111*sstep(0.43,1.36,px)+0.084*(1-w));oY*=1-w;
    oE=mix(oE,0.49-0.21*nM-0.15*line(3.16-abs(u),0.38,px),w);return
  }
  // A relatively uniform lining about six cells thick. Only the last
  // few layers follow the short waves of keratin along the free edge.
  const broad=Math.round(L/156),narrow=Math.round(L/37),a=TAU*t/L,
    c=sin(a*Math.round(L/94)+3.3*vn1p(t/L*broad,broad,9706)),
    q=vn1p(t/L*narrow,narrow,9707)-0.5,
    top=(daughter?49:57)+3.8*c+6*q,
    thick=13.6+2.7*c+6.1*q;
  if(b<top)return okcSquamous(t,L,(b-10.4)/(top-10.4),px,w);
  const z=(b-top)/thick;
  if(z>=1)return okcDebris(x,y,px,b-top-thick,daughter);
  gLab=OKC+'corrugated parakeratin';
  if(!w){oH=0.15;oE=0.756;return}
  const j=floor(z*3),v=(z*3-j-0.5)*4.6,num=Math.round(L/14.6),u=t*num/L+j*1.31,k=floor(u)%num,
    n=h2(k,j,9708)<0.58?nucl((u-floor(u)-0.5)*14.6+4*(h2(k,j,9709)-0.5),v,3.8,0.98,1,0,px,1.92,0.16):0;
  oH=mix(0.15,0.049+n,w)-w*(0.022*sstep(0.43,1.36,px)+0.048*(1-w));
  oE=mix(0.756,0.815+0.17*sin(z*21+3.1*q)+0.083*speck(x/3,y/3),w)
}
// Loose folded sheets of shed keratin with gaps between the layers.
// The flow of each sheet is independent of the contour of the cyst.
function okcDebris(x,y,px,depth,daughter){
  const fold=1500*vnoise(x/1490,y/1808,9720)+359*vnoise(x/550,y/499,9710)+86*vnoise(x/166,y/124,9711),
    u=0.94*x-0.34*y,v=0.34*x+0.94*y+fold,
    raft=vnoise(u/485,v/148,9712)+0.37*(vnoise(x/125,y/100,9718)-0.5),
    load=daughter?0.94:sstep(0.31,0.51,raft),
    gap=sstep(daughter?2:14,daughter?14:78,depth),
    f=load*gap;
  gLab=f>0.15?OKC+'keratin debris':OKC+'lumen';
  if(!f)return;
  const wave=v+19*vnoise(u/62,v/48,9713),l=det(px,5,32),
    band=mix(0.477,vnoise(u/181,wave/13,9714),l),
    m=det(px,0.84,5),lam=m?vnoise(u/27,wave/3.4,9715):0.5;
  oE=f*(0.95+0.05*m)*(0.044+0.64*band+m*(0.62*(lam-0.5)+0.076*sin(2*wave)));
  oH=f*(0.017+0.051*band)
}
function okc(x,y,px,d,o){
  // The daughter cyst has its own complete basal row.
  const dx=x-OKCX,dy=y-OKCY;
  if(abs(dx)<OKCR+11&&abs(dy)<OKCR+11){
    const b=OKCR-hyp(dx,dy)+21*(vnoise(x/170,y/178,9723)-0.5);
    if(b>=0){
      okcLining(x,y,px,(atan2(dy,dx)+PI)*OKCR,TAU*OKCR,b,true);
      gLab=OKC+'daughter cyst';return
    }
  }
  if(d< -0.2)return okcDebris(x,y,px,100,false);
  const b=-1000*d+43*(vnoise(x/227,y/188,9721)-0.5)+8*(vnoise(x/66,y/59,9722)-0.5);
  if(b<0)return okcWall(x,y,px,d,o);
  return okcLining(x,y,px,sarc(o.sh,x/1000,y/1000)*1000,o.sh.L*1000,b,false)
}
