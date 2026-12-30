// ===== the tubules and the interstitium in disease =====
// All keep the tubules of the normal cortex, their glomeruli and their seeds. Each tubule is drawn a little smaller about its own seed, so that
// the space between them opens for edema or for inflammatory cells and no wall is cut. All lengths are in um.
// 1 acute tubular injury, 2 acute interstitial nephritis, 3 the tubules in crescentic glomerulonephritis, 4 nephrosclerosis (08hns.js), 5 malignant
// hypertension (08mht.js)
let tubMode=0;
let tubLy='',tubPl='';   // what lymphocytes and plasma cells are called
function tubSelect(){
  tubMode=pathOn('ati')?1:pathOn('ain')?2:pathOn('crescentic')?3:pathOn('nephrosclerosis')?4:pathOn('malignant-hypertension')?5:0;
  tubLy=tubMode===2?TINL+'lymphocyte':'Lymphocyte';tubPl=tubMode===2?TINL+'plasma cell':'Plasma cell'}
// How severe the change is at a place, 0 to 1. Both are patchy.
function tubLoad(x,y){
  if(tubMode===4)return hnLoad(x,y);
  if(tubMode===5)return 0.20+0.42*sstep(0.36,0.70,0.7*vnoise(x/520,y/480,2753)+0.3*vnoise(x/150,y/140,2754));
  if(tubMode===3)return 0.42*sstep(0.42,0.70,0.66*vnoise(x/430,y/390,2512)+0.34*vnoise(x/140,y/130,2504));
  return tubMode===1?sstep(0.20,0.58,0.72*vnoise(x/760,y/690,2501)+0.28*vnoise(x/210,y/230,2502)+0.05):
    sstep(0.33,0.60,0.74*vnoise(x/640,y/560,2512)+0.26*vnoise(x/170,y/150,2504))
}
// The scale at which the tubule (i,j) is drawn. x and y are its seed.
function tubScale(x,y,i,j){
  if(tubMode===4)return hnScale(x,y,i,j);
  if(tubMode===5&&mhStands(x,y,i,j))return hnRound(i,j);
  const q=tubLoad(x,y),h=h2(i,j,2505);
  return tubMode===1?0.955-0.055*q-0.03*h:tubMode===3?0.985-0.20*q-0.02*h:tubMode===5?0.975-0.085*q-0.02*h:0.96-0.29*q-0.06*h
}
// Bring the cortex from far off to the mean of the near view, which follows the severity.
function tubFar(x,y){
  const q=tubLoad(x,y);
  if(tubMode===3){oE*=1-0.25*q;oR+=0.015;return}
  if(tubMode===5){const b=mhBlood(x,y);oE*=(0.655-0.36*q-0.24*q*q)*(1-0.30*b)/RCE;oH+=0.016;oR+=0.46*b;return}
  if(tubMode===4){oE*=1-0.36*q;oH+=0.02*q;if(renalStain&&renalStain<3)oMarker*=1+(renalStain===1?1.6:3)*q;return}
  if(tubMode===1){oE*=(0.62-0.335*sstep(0,0.85,q))/RCE;oH+=0.018}else{oE*=(0.595-0.26*q)/RCE;oH+=0.012+0.098*q}
}
// um inside the outline of the current profile at an offset (X,Y) from its seed, with rounded corners as in unitBorder.
function tubEdge(X,Y){
  let best=1e9,next=1e9;const k=(90&15)*80;
  for(let p=k+6;p<k+78;p+=3){const q=sides[p+2]-sides[p]*X-sides[p+1]*Y;if(q<best){next=best;best=q}else if(q<next)next=q}
  const t=mx(0,17-(next-best));return best-0.25*t*t/17
}
// The corpuscle beside the point: its center, radius and axes. o: the kidney, near its medulla only.
// art: the slot of an artery in its place (renalSeat), or -1. cap: the kidney, near its capsule only.
const tubG={x:0,y:0,r:0,c:1,s:0,f:1,pole:false,urinary:false,seed:0,o:null,art:-1,cap:null};
// um from the corpuscle and the vessels and tubules at its poles, or from an artery
function tubAway(x,y){
  let g=tubG.art<0?1e6:raFind(tubG.art,x,y)-5;
  if(tubMode===4){if(hnSmall(x,y))g=mn(g,hnSmallGap()-1.6);if(tubG.cap)g=mn(g,hnDepth(tubG.cap,x,y)-64)}
  if(!tubG.r)return g;
  const a=x-tubG.x,b=y-tubG.y,u=a*tubG.c+b*tubG.s,v=b*tubG.c-a*tubG.s,m=abs(u)-tubG.r;g=mn(g,hyp(u,v*tubG.f)-tubG.r-10);
  // The same outlines as in urinaryPole and glomPole
  if(tubG.urinary&&u<0)g=mn(g,hyp(mx(m-46-7*h2(tubG.seed,7,131),0),v-(h2(tubG.seed,3,130)-0.5)*30*sstep(0,61,m))-20-5*sstep(1,19,m)-1.6);
  if(tubG.pole&&u>0){
    const dx=m+12,dy=abs(v)-13,t=0.96*dx+0.28*dy;
    g=mn(g,mn(hyp(m-42,v+1)-24,hyp((m-5)*0.48,v)-11));
    g=mn(g,hyp(dy*0.96-dx*0.28,t<0?t:t>24?t-24:0)-(v>0?12.6:9.8))}
  return g
}
// um inside the nearest tubule, negative in the interstitium. The tubule is left in vI and vJ.
function tubDeep(x,y){
  profileUnit(x,y,90);
  // (a rule that is asked for the first time may leave other values in the registers of the lattice)
  const k=(90&15)*80,i=vI,j=vJ,dx=vDx,dy=vDy,s=unitOnce(i,j,2506+tubMode,sides[k+78],sides[k+79],tubScale),fate=tubMode===4?hnHere(i,j):tubMode===5?mhHere(i,j):0;
  vI=i;vJ=j;vDx=dx;vDy=dy;
  return fate===3?28*s-hyp(x-sides[k+78],y-sides[k+79]):tubEdge(dx/s,dy/s)*s
}
// um between a point of the interstitium and the nearest tubule, capsule or vessel at the poles of a corpuscle, negative inside one of them.
function tubGap(x,y){
  const g=mn(-tubDeep(x,y),tubAway(x,y)),k=(90&15)*80;
  // Beyond the last tubules of the cortex lie the limbs of the medulla.
  return tubG.o&&kjQ(tubG.o,sides[k+78],sides[k+79])<0?mn(g,-1):g
}
// The radius, up to most, of a round cell or vessel with this middle that clears them all. The outlines are bent, so look around it.
function tubRoom(x,y,most){
  const g=tubGap(x,y);let r=mn(g,most);
  if(r<=0||g>1.5*most)return mx(r,0);
  for(let n=0;n<2;n++){
    let q=1e9;for(let k=0;k<8;k++)q=mn(q,tubGap(x+r*cos(TAU*k/8),y+r*sin(TAU*k/8)));
    if(q>=0)break;
    r=mx(0,r+q)}
  return r
}
const TUBL='Acute tubular injury · ',TINL='Interstitial nephritis · ';
// Called by renalCortex below 16 um per pixel for whatever is not glomerulus. R, r: the corpuscle and the distance from its middle, r0 its radius
// before the texture of the section, pb: the distance from the structures at its poles.
function sickCortex(x,y,px,o,dep,jz,R,r,r0,pole,urinary,pb,gDx,gDy,seed,art){
  tubG.r=R>0&&hyp(gDx,gDy)<r0+110?r0:0;tubG.x=x-gDx;tubG.y=y-gDy;tubG.c=glC;tubG.s=glS;tubG.f=glFlat;tubG.pole=pole;tubG.urinary=urinary;tubG.seed=seed;tubG.o=jz?o:null;tubG.art=art;tubG.cap=dep<400?o:null;
  let small=1e6;if(tubMode===4&&hnSmall(x,y))small=hnSmallGap();
  profileUnit(x,y,90);
  const k=(90&15)*80,i=vI,j=vJ,ux=vDx,uy=vDy,sx=sides[k+78],sy=sides[k+79];
  if(jz&&kjQ(o,sx,sy)<0)return false;
  const s=unitOnce(i,j,2506+tubMode,sx,sy,tubScale),load=unitOnce(i,j,2508+tubMode,sx,sy,(X,Y)=>tubLoad(X,Y)),
    tt=h2(i,j,93),f=h2(i,j,94),prox=tt<0.66,X=ux/s,Y=uy/s,w=det(px,1.5,5);
  const fate=tubMode===4?hnHere(i,j):tubMode===5?mhHere(i,j):0;
  vI=i;vJ=j;
  if(fate===3){const g=28*s-hyp(x-sx,y-sy);if(g>-0.5*px){if(tubMode===5){mhArteriole(x,y,px,x-sx,y-sy,28*s,i,j);return}hnArteriole(x,y,px,x-sx,y-sy,28*s,i,j);if(g<0.5*px){const c=aa(g,px);oE*=c;oH*=c;oR*=c;oMarker*=c;oE+=0.40*(1-c)}return}
    tubSpace(x,y,px,-g,dep,w);return}
  let b=tubEdge(X,Y)*s;
  b=mn(b,small-1.5);
  if(R>0&&r<R+110)b=mn(b,r-R-9.5);
  b=mn(b,pb-1);if(dep<140)b=mn(b,dep-62);
  if(b<=0.82){tubSpace(x,y,px,-b,dep,w);return}
  // ----- a tubule -----
  const cast3=tubMode===3||tubMode===5?unitOnce(i,j,2468,sx,sy,castKind):0;   // (a cast stretches the tubule and flattens its lining)
  vI=i;vJ=j;
  vDx=X;vDy=Y;
  const kind=prox?0:1,flat=tubMode===1||tubMode===5&&!cast3?prox?sstep(0.12,0.7,load+0.35*(f-0.5)):0.35*load:tubMode===4?fate===2?0.62+0.2*f:fate?0.10+0.35*f:0:cast3?(cast3>=2?0.70:0.58)+0.22*f:0.3*load*f;
  tbS=s;tbFlat=flat;tbLoad=tubMode===2?load:0;profileN(90,8+2*tubMode+kind,9);
  let hn=0;if(px<5)hn=tubCells(x-sx,y-sy,px);else{tbFar=1e9;tbM=0}
  if(R&&(r<r0+23||pb<12)){ // none that the capsule or a vessel would cover
    if(tbM&&!besideGlom(gDx-profDx,gDy-profDy,r0,pole,urinary,seed,1.9))hn=tbM=0;
    if(tbFar<4&&!besideGlom(gDx-tbDx,gDy-tbDy,r0,pole,urinary,seed,1.9))tbFar=1e9}
  else if(art>=0&&pb<12){if(tbM&&!raClear(art,x-profDx,y-profDy))hn=tbM=0;if(tbFar<4&&!raClear(art,x-tbDx,y-tbDy))tbFar=1e9}
  if(small<12&&tbM&&(!hnSmall(x-profDx,y-profDy)||hnSmallGap()<6.2))hn=tbM=0;
  const turn=atan2(profY,profX),wob=0.62*cos(2*turn+7*f)+0.38*cos(5*turn+19*f),grain=secFibre?0.15*speck(x*0.31+i,y*0.31+j)+0.084*speck(x*0.47,y*0.47):0,
    normal=(prox?0.188+0.268*f:0.403+0.195*f)*profMean+(profWall-profMean)*(prox?0.641:0.762),
    // The basement membrane of an atrophic tubule is thick and folded.
    skin=fate?0.85+0.75*f:0.49,basal=fate?line(abs(b-1-skin+0.55*speck(x*0.42,y*0.42)*w),skin,px+0.4):line(abs(b-1.46),0.49,px+0.7);
  gLab=fate===2?'Thyroidized tubule':fate?'Atrophic tubule':prox?'Proximal tubule':tt<0.9?'Distal tubule':'Collecting duct';
  // Height of the lining: normal, or flattened over a dilated lumen
  const high=mix((profWall-normal)*s,3.1+1.5*wob+1.6*f,flat),
    cellD=mn(high-(profWall-profR)*s+(prox?2.4*(1-flat)+0.7:1.5)*speck(x*0.139,y*0.139),mx(high,prox?9*(1-flat):0)+2),
    rim=flat>0.25?high-b+0.8*speck(x*0.21,y*0.21):cellD,brushy=prox&&!fate?(1-flat)*(tubMode===1?1-0.55*load:1):0,
    ap=mx(aa(rim+brushy*1.72*speck(x*0.68,y*0.68)*secFibre,px+0.9+1.6*brushy),tbM*w),tint=speck(x*0.08+41,y*0.08);
  let e=0.055+ap*((fate===2?0.60:fate?0.70:prox?mix(1.102,0.70,flat):0.727)+0.22*tint+0.137*(f-0.5)+grain)+0.28*basal,h=0.012+ap*(0.025+0.057*basal),n=0,cell=0,brown=0,cast=0;
  if(brushy>0.05)e+=0.24*brushy*line(abs(rim-0.91),1.65,px+1.44)*secFibre;
  // Vacuoles in the cells that remain
  if(flat>0.25&&secFibre&&tubMode===1){voro(x,y,3.1,0.8,2511);const v=0.55+0.7*h2(vI,vJ,2513)-vF;if(h2(vI,vJ,2514)<0.42*load&&hn<0.05)e=mix(e,0.16,ap*aa(v,px)*0.75)}
  n=mix(0.072*(tubMode===1?1+1.4*flat:1+0.9*load)*ap,hn,w)*sstep(0.92,2.04,b);
  if(tubMode===1){
    const inside=1-ap;
    if(!prox&&f<0.42*mx(0.35,load)+0.12&&inside>0){
      // Coarse granular cast of shed cells
      const d=(profWall-profR)*s-high-1.6+1.2*speck(x*0.17,y*0.17),c=aa(d,px+0.5)*inside,g=0.5+0.6*speck(x*0.55,y*0.55)+0.45*speck(x*1.15+9,y*1.15)*secFibre;
      e=mix(e,0.40+0.40*g*secDetail,c);h=mix(h,0.13+0.13*g,c);brown=c*(0.42+0.42*c01(g));
      if(c>0.5)gLab=TUBL+'granular cast'
    }else if(prox&&flat>0.25&&inside>0){ // shed cells and debris
      const d=(profWall-profR)*s-high;
      e+=inside*0.10*load*c01(0.5+speck(x*0.42,y*0.42)+0.7*speck(x*0.13,y*0.13));
      voro(x,y,10.6,0.7,2515);
      // Some tubules hold many, others none. Each has room to stay whole.
      const z=h2(vI,vJ,2517),dx=vDx,dy=vDy,far=vF,many=h2(i,j,2519),share=load*(0.04+1.1*many*many),
        a=z<share&&far<6?mn(3.3+1.5*h2(vI,vJ,2516),cellInr(vI,vJ,10.6,0.7,2515)-0.35):0;
      if(a>2.7&&far<a+1.2&&cellOnce(vI,vJ,2518,x-dx,y-dy,shedStands)){
        const c=aa(a-far+0.8*speck(x*0.33,y*0.33),px+0.3)*inside,t=z<0.35*share?nucl(dx-0.6,dy,1.55,1.5,1,0,px,2.5,0.05):nucl(dx-0.7,dy+0.4,2.4,2.1,1,0,px,z<0.7*share?0.75:1.6,0.4);
        e=mix(e,0.62+0.15*tint+grain,c);h=mix(h,0.05,c);n=mx(n,t*c);if(c>0.5)gLab=TUBL+'sloughed cell'}}
    if(ap>0.5&&prox&&flat>0.25&&gLab==='Proximal tubule')gLab=TUBL+'flattened epithelium'
  }else if(fate===2){ // material like colloid, drawn back a little from the lining
    const d=(profWall-profR)*s-high-0.9+0.5*speck(x*0.21,y*0.21),c=aa(d,px+0.3)*(1-ap);
    e=mix(e,0.98+0.05*speck(x*0.09,y*0.09)+0.14*(f-0.5),c);h=mix(h,0.03,c);cast=c;if(c>0.5)gLab='Thyroidized tubule \u00b7 cast'
  }else if(cast3&&ap<1)redCast(x,y,px,1-ap,(profWall-profR)*s-high,w,cast3,i,j);
  else if(tbFar<tbA+1.2){ // a lymphocyte in the lining, in a clear halo
    const c=aa(tbA+0.85-tbFar,px+0.3),v=nucl(tbDx,tbDy,tbA,tbA*0.9,1,0,px,2.35,0.1);
    e=mix(e,0.24,c*w);n=mix(n,mx(n*(1-c),v),w);cell=nM*w;if(c>0.5)gLab=TINL+'tubulitis'
  }
  if(renalStain&&renalStain<3)oMarker=mx(mx(basal,cast*(renalStain===1?0.52:0.07)),brushy&&renalStain===1?0.62*brushy*line(abs(rim-0.3),1.25,px+0.8)*mix(0.7,1,secFibre):0)*(1-cell);
  oE+=e;oH+=h+n;oY+=brown
}
// The cells of a tubule, for profileN: kind 10 or 12 (by tubMode) in place of 0, 11 or 13 in place of 1. Its nuclei keep their size however
// small it is drawn. They are flat and few in a low lining, and lymphocytes take the place of some. tbS, tbFlat, tbLoad: the scale of this
// tubule, how flat and how inflamed it is. Here the entries are um on the section from the seed, so that no long nucleus is bent with the outline.
let tbS=1,tbFlat=0,tbLoad=0;
function tubFit(m,seed,kind){
  fitProfile(m,seed,kind&1);
  const p=profiles,c=profDir,t=profTmp,k=(seed&15)*80,x=p[m+4],y=p[m+5],s=tbS,prox=!(kind&1),id=hi(vI,vJ,2510),X=sides[k+78],Y=sides[k+79],
    depth=mix((prox?9.43:7.48)-6*(1-s),3.1,tbFlat)/s,detail=secDetail,spots=[];
  p[m+3]=kind;secDetail=1;
  let len=0,end=m+24,j=0;
  for(let i=0;i<16;i++){const d=mx(1.5,p[m+8+i]-depth);t[16+i]=c[i]*d;t[32+i]=c[(i+12)&15]*d}
  for(let i=0;i<16;i++){const q=(i+1)&15;len+=hyp(t[16+i]-t[16+q],t[32+i]-t[32+q]);t[48+i]=len}
  const n=mn(18,mx(3,Math.round(len*s/mix(mix(prox?16.9:12.4,15.5,tbFlat),prox?9.8:9,tbLoad)*(tubMode===4&&s<0.8?1.45:1)*(0.82+0.36*h2(id,0,703))))),phase=h2(id,0,704),
    many=tbLoad*mix(0.12,0.62,h2(id,1,703));   // the share of lymphocytes. Some tubules are nearly spared.
  for(let i=0;i<n;i++){
    const at=mn(0.999,(i+0.18+0.64*phase+mix(0.34,0.62,tbFlat)*(h2(id,i,705)-0.5))/n)*len;
    while(j<15&&t[48+j]<at)j++;
    const prev=j?t[47+j]:0,f=(at-prev)/(t[48+j]-prev),q=(j+1)&15,dx=t[16+q]-t[16+j],dy=t[32+q]-t[32+j],turn=atan2(-dx,dy),
      lymph=h2(id,i,711)<many,off=(lymph?2.2*h2(id,i,706):(h2(id,i,706)-0.5)*mix(prox?4.6:3.2,0.8,tbFlat))/s,
      big=tbFlat>0.25&&h2(id,i,712)>0.84,sz=(0.79+0.37*h2(id,i,708))*(big?1.4:1),ang=turn+mix(1.5,0.24,tbFlat)*(h2(id,i,707)-0.5),
      a=(lymph?2.1+0.35*h2(id,i,708):mix(prox?2.98:2.59,1.36,tbFlat)*sz)/s,b=lymph?a:mix(prox?3.21:2.94,3.75,tbFlat)*(0.89+0.21*h2(id,i,709))/s;
    let nx=x+t[16+j]+f*dx+off*cos(turn),ny=y+t[32+j]+f*dy+off*sin(turn),near=1e9,second=1e9,face=k+6;
    // As in fitProfile: move the middle in by the clearance it lacks
    for(let z=k+6;z<k+78;z+=3){
      const d=sides[z+2]-nx*sides[z]-ny*sides[z+1];
      if(d<near){second=near;near=d;face=z}else if(d<second)second=d}
    const bend=mx(0,17+near-second),inset=(lymph?1.9/s+a:1.1/s+mix(mx(a,b),a+1.1/s,tbFlat))-near+0.25*bend*bend/17;
    if(inset>0){nx-=inset*sides[face];ny-=inset*sides[face+1]}
    let keep=inset<5/s;
    for(let u=0;u<spots.length;u+=2)if((nx-spots[u])*(nx-spots[u])+(ny-spots[u+1])*(ny-spots[u+1])<mix(40,68,tbFlat)/(s*s))keep=false;
    if(!keep)continue;
    spots.push(nx,ny);
    // Its middle on the section, and its long axis from a point on either side
    const u=X+nx*s,v=Y+ny*s,ex=-2.2*sin(ang),ey=2.2*cos(ang);
    unbend(u-ex,v-ey);const px=profU,py=profV;unbend(u+ex,v+ey);const l=hyp(profU-px,profV-py),lx=(profU-px)/l,ly=(profV-py)/l;
    unbend(u,v);p[end++]=profU-X;p[end++]=profV-Y;p[end++]=a*s;p[end++]=b*s;p[end++]=ly;p[end++]=-lx;
    p[end++]=lymph?-1:big?0.95:(1.25+0.62*h2(id,i,710))/(0.79+0.37*h2(id,i,708))*mix(1,1.15,tbFlat)
  }
  p[m+7]=end;secDetail=detail
}
// The nucleus at (x,y) from the seed, as in profileN. tbM: whether the point lies in the thin cytoplasm that covers it where it bulges into the
// lumen. The nearest lymphocyte: its radius and um from its middle.
let tbFar=1e9,tbA=0,tbDx=0,tbDy=0,tbM=0;
function tubCells(x,y,px){
  const p=profiles,m=((vI+vJ*17)&127)*PRLEN,end=p[m+7];let stain=0,best=-0.3;tbFar=1e9;tbM=0;
  for(let u=m+24;u<end;u+=7){
    const dx=x-p[u],dy=y-p[u+1],d=hyp(dx,dy);
    if(d>6.2)continue;
    if(p[u+6]<0){if(d<tbFar){tbFar=d;tbA=p[u+2];tbDx=dx;tbDy=dy}continue}
    const a=p[u+2],b=p[u+3],c=p[u+4],s=p[u+5],in1=1-hyp((dx*c+dy*s)/(a+0.7),(dy*c-dx*s)/(b+1.7));
    if(in1<best)continue;
    best=in1;profDx=dx;profDy=dy;tbM=aa(in1*(a+0.7),px+0.35);stain=nucl(dx,dy,a,b,c,s,px,p[u+6],p[u+6]<1?0.78:0.5)}
  return stain
}
// Red cell casts. They come in groups, because one nephron shows many cuts. Most are solid plugs in which the cells are pressed together and their
// borders hardly show. Others are packed in the middle and loose at the edge, and a few tubules hold loose cells alone.
// How a tubule is filled: 0 not at all, otherwise 1 (loose) to 2 (solid). x and y are its seed.
function castKind(x,y,i,j){
  if(tubMode===5){const b=mhBlood(x,y);return h2(i,j,2452)>=0.02+0.95*b?0:h2(i,j,2457)<0.38+0.30*b?2:1+0.85*h2(i,j,2458)}
  const near=sstep(0.50,0.72,0.7*vnoise(x/205,y/190,2455)+0.3*vnoise(x/62,y/58,2456));
  return h2(i,j,2452)>=(h2(i,j,93)<0.66?0.10:0.34)*(0.25+2.1*near)?0:h2(i,j,2457)<0.60?2:1+0.85*h2(i,j,2458)
}
// Red cells that are not in a solid plug stand on a lattice of their own, each whole in the lumen. castSeed gives the middle of one in castX and castY.
let castX=0,castY=0;
function castSeed(i,j){const h=hi(i,j,2453);castX=(i+0.5+((h&65535)/65536-0.5)*0.74)*5.5;castY=(j+0.5+((h>>>16)/65536-0.5)*0.74)*5.5}
// 0 if there is no cell, 1 for a loose one, up to 2 for one pressed against its neighbors
function castStands(x,y,a,b){
  const g=tubDeep(x,y),i=vI,j=vJ,k=(90&15)*80,kind=unitOnce(i,j,2468,sides[k+78],sides[k+79],castKind),far=h2(i,j,93)<0.66?8.7:7.2;
  if(!kind||kind>=2||g<far+2.7||tubAway(x,y)<5)return 0;
  const c=(kind-1)*1.5-0.50+0.080*(g-far)+1.05*(vnoise(x/14,y/12,2459)-0.5);
  return c>0.22+0.40*h2(a,b,2461)?1+c01(0.35+c):h2(a,b,2462)<0.30?1:0
}
// inside: how much of the point is lumen; d: um from the lining.
function redCast(x,y,px,inside,d,w,kind,i,j){
  const solid=kind>=2,tone=0.84+0.30*h2(i,j,2460);let red=0,m=0;
  if(w&&solid){
    // A plug, drawn back from the lining here and there and cracked near its edge
    voro3(x,y,5.6,0.8,2454);
    const side=0.5*(vF2-vF),own=h2(vI,vJ,2465)-0.5,show=sstep(0.34,0.66,vnoise(x/17,y/15,2464)),
      back=2.6*sstep(0.56,0.74,vnoise(x/16,y/18,2466)),crack=aa(1.25*sstep(11,1,d-back)*sstep(0.50,0.72,vnoise(x/27,y/25,2470))-0.35-15*abs(vnoise(x/12+0.5*vnoise(x/4,y/4,2467),y/11,2469)-0.5),px+0.25);
    m=aa(d-0.3-back+0.6*speck(x*0.21,y*0.21),px+0.5)*(1-0.9*crack);
    red=m*(1.42+(0.05+0.10*show)*own+(0.10*speck(x*0.42,y*0.42)+0.09*speck(x*0.19,y*0.19))*secDetail-(0.05+0.27*show)*line(side,0.40,px+0.5))
  }else if(w){
    const i0=floor(x/5.5),j0=floor(y/5.5);let u=-9,v=-9,p=0,far=9,id=0;
    for(let e=0;e<9;e++){
      const a=i0+e%3-1,b=j0+floor(e/3)-1;castSeed(a,b);
      const X=x-castX,Y=y-castY;
      if(X*X+Y*Y>42)continue;
      const q=unitOnce(a,b,2453,castX,castY,castStands);
      if(!q)continue;
      const h=hi(a,b,2463),t=(h&63)*TAU/64,c=cos(t),f=sin(t),r=2.95+0.65*(q-1)+0.35*(h>>>24)/255,D=hyp(X*c+Y*f,(Y*c-X*f)*(1.04+0.22*((h>>>8)&255)/255)),g=r-D;
      if(g>u){v=u;u=g;p=q-1;far=D/r;id=h}else if(g>v)v=g}
    // Neighbors run together. Where they press on each other a faint border remains.
    const join=mx(0,1.3-(u-v));m=aa(u+0.19*join*join+0.25*speck(x*0.3,y*0.3),px+0.25);
    red=m*(1.40+0.16*((id>>>16&255)/255-0.5)-(v>-0.2?0.20*line(0.5*(u-v),0.28,px+0.3):0)-0.46*(1-0.85*p)*sstep(0.62,0.05,far)*((id>>>12&15)/15)+0.08*speck(x*0.42,y*0.42)*secDetail)}
  oR+=inside*mix(solid?1.36:mix(0.35,1.05,c01((kind-1)*1.1)),red,w)*tone;oE+=inside*mix(solid?0.17:0.10,0.035+0.14*m,w);
  if(inside>0.5)gLab=kind>1.14?'Red cell cast':'Red cells in the lumen'
}
function shedStands(x,y){
  // whole, in the lumen of one tubule
  const d=tubDeep(x,y);
  return h2(vI,vJ,93)<0.66&&d>10.5
}
// The strands of collagen in a scar are the contour lines of this field. They bend around tubules, vessels and glomeruli and swirl where there is room.
// g: um from the nearest of these.
function hnStrand(x,y,g){return 12*g/(g+12)+15*vnoise(x/34,y/31,2672)+4.4*vnoise(x/10,y/11,2682)+1.1*vnoise(x/3.1,y/3.3,2686)}
// The direction of the strands at a place, as an angle above 0
function hnAlong(x,y){
  const f=(X,Y)=>hnStrand(X,Y,mn(24,tubGap(X,Y))),t=atan2(f(x,y+1.5)-f(x,y-1.5),f(x+1.5,y)-f(x-1.5,y))+PI/2;
  return t<=0?t+PI:t
}
// The interstitium. g: um from the nearest tubule.
function tubSpace(x,y,px,g,dep,w){
  const load=tubLoad(x,y),f=hnStrand(x,y,g),wisp=1.1*(vnoise(0.52*f,0.031*x+0.022*y,2673)+vnoise(1.5*f,0.055*y-0.043*x,2674)-1);
  gLab='Interstitium';
  // edema: pale, with loose strands
  if(tubMode===4){ // collagen instead, in strands, and denser in some places than in others
    const s=(0.46*vnoise(0.60*f,0.024*x+0.017*y,2673)+0.54*vnoise(1.7*f,0.049*y-0.041*x,2674)-0.5)*secDetail,much=vnoise(x/74,y/67,2683)-0.5;
    oE+=mix(0.36+0.11*wisp*secDetail,0.44+0.22*much+0.56*s,load);oH+=0.045;if(renalStain&&renalStain<3)oMarker=mix(0.042+(renalStain===1?0.034:0.022)*wisp,(renalStain===1?0.13+0.16*s:0.055+0.09*s),load)
  }else{
    oE+=mix(0.36,0.15,load*sstep(0.6,3,g))+0.11*wisp*secDetail;oH+=0.045;
    if(renalStain&&renalStain<3)oMarker=mx(0,0.042+(renalStain===1?0.034:0.022)*wisp)}
  // Capillaries stand where three tubules meet.
  voro(x,y,31,0.7,2531);
  // (tubGap leaves other values in the registers of the lattice, so keep these)
  const ci=vI,cj=vJ,ex=vDx,ey=vDy,ca=unitOnce(ci,cj,2532+tubMode,x-ex,y-ey,tubCapillary);
  if(ca&&hyp(ex,ey)<ca+0.3){
    const d=ca-hyp(ex,ey),lumen=aa(d-0.85,px),c=aa(d,px+0.2),z=hi(ci,cj,2534);
    oE=mix(oE,mix(0.58,0.03,lumen),c*w);
    const red=ca>3.3&&(z&255)<150?redCut(ex,ey,px,mn(3.2,ca-1.1),z,0.9):0;oR+=1.4*red*lumen*w;
    const en=w*nucl(ex-(ca-0.9)*cos(z),ey-(ca-0.9)*sin(z),1.0,mn(2.8,0.6*ca),cos(z),sin(z),px,1.9,0.25);
    if(en>0){oH+=en;oE=mix(oE,0.3,nM*w)}
    if(c>0.5)gLab='Peritubular capillary';
    if(renalStain&&renalStain<3)oMarker=mx(oMarker*(1-c),0.5*line(abs(d-0.3),0.3,px+0.2));
    return}
  const spill=tubMode===5&&w?mhSpill(x,y,px):0;   // blood in the tissue
  if(tubMode===5&&w<1)oR+=(1-w)*0.62*mhBlood(x,y)*sstep(0.5,3,g);
  if(tubMode===1||tubMode>3){
    voro(x,y,15,0.85,2535);
    const i=vI,j=vJ,dx=vDx,dy=vDy;
    if(h2(i,j,2536)<(tubMode===1?0.5:0.80)&&cellOnce(i,j,2537,x-dx,y-dy,(X,Y)=>tubRoom(X,Y,3.2)>1.5&&tubFree(X,Y,2.6)&&(tubMode===1||tubMode===5&&h2(i,j,2675)<0.62-1.2*mhBlood(X,Y)||tubMode===4&&h2(i,j,2675)<(0.15+tubLoad(X,Y))*(0.25+1.2*vnoise(X/47,Y/43,2684))))){
      // In a scar the fibroblasts lie along the collagen
      const t=tubMode===1?TAU*h2(i,j,2538):unitOnce(i,j,2538,x-dx,y-dy,hnAlong)+0.5*(h2(i,j,2536)-0.4),long=tubMode!==4?3.1:2.6+1.5*h2(i,j,2685);
      oH+=w*nucl(dx,dy,long,1.05,cos(t),sin(t),px,1.7,0.3)}
    if(tubMode===1)return}
  // ----- inflammatory cells -----
  if(w<1)oH+=(1-w)*(tubMode===4?0.09:tubMode===5?0.03:0.34)*load*sstep(0.5,3,g);
  if(!w)return;
  const i0=floor(x/TCS),j0=floor(y/TCS);
  for(let e=0;e<9;e++){
    const a=i0+e%3-1,b=j0+floor(e/3)-1;tubSeed(a,b);
    const dx=x-tubX,dy=y-tubY;
    if(hyp(dx,dy)>4.9)continue;
    const r=unitOnce(a,b,2542,x-dx,y-dy,cellRoom);
    if(!r)continue;
    const z=h2(a,b,2543);let c=0;   // how much of the pixel the cell covers
    if(z<0.075&&r>=4.2&&tubMode===2)c=tubEosinophil(dx,dy,a,b,px,w);
    else if(z<TCB&&r>=3.7){ // plasma cell
      const t=TAU*h2(a,b,2544),f=cos(t),g=sin(t),u=dx*f+dy*g,v=dy*f-dx*g,m=c=aa(4.1-hyp(u*0.86,v),px+0.2)*w;
      oE=mix(oE,0.52,m);oH=mix(oH,0.24,m);oH+=w*nucl(u+1.35,v,2.15,2.1,1,0,px,2.1,0.55);if(m>0.5)gLab=tubPl
    }else{
      const q=mn(r-0.25,2.45+0.55*h2(a,b,2545)),m=nucl(dx,dy,q,q*(0.84+0.15*z),1,0,px,2.25,0.14);
      if(m>0){c=nM*w;oE=mix(oE,0.26,c);oH=oH*(1-c)+m*w;if(nM>0.4)gLab=tubLy}}
    if(renalStain&&renalStain<3)oMarker*=1-0.6*c
  }
}
// The radius of the capillary with this middle, 0 if there is no room for one.
function tubCapillary(x,y,i,j){if(tubMode===4&&h2(i,j,2678)<0.55*tubLoad(x,y))return 0;const t=tubRoom(x,y,5.3);return t<2.4?0:t-0.4}
// Whether a cell of radius r with this middle stays clear of the capillaries.
function tubFree(x,y,r){
  voro2(x,y,31,0.7,2531);
  const i=wI,j=wJ,dx=wDx,dy=wDy,a=vF,b=vF2,p=unitOnce(vI,vJ,2532+tubMode,x-vDx,y-vDy,tubCapillary);
  if(p&&a<p+r+0.4)return false;
  const q=b<r+5.4?unitOnce(i,j,2532+tubMode,x-dx,y-dy,tubCapillary):0;
  return !(q&&b<q+r+0.4)
}
// The inflammatory cells stand on a lattice of their own. tubSeed gives the middle of one in tubX and tubY.
const TCS=6.5,TCB=0.16;   // its spacing, and the share of plasma cells and eosinophils, which need more room
let tubX=0,tubY=0;
function tubSeed(i,j){const h=hi(i,j,2541);tubX=(i+0.5+((h&65535)/65536-0.5)*0.84)*TCS;tubY=(j+0.5+((h>>>16)/65536-0.5)*0.84)*TCS}
// The share of these places that hold a cell. They gather in clusters.
function tubCrowd(x,y){return (tubMode===5?0.10*(1-mhBlood(x,y)):tubMode===4?0.015+0.62*tubLoad(x,y)*sstep(0.44,0.66,vnoise(x/115,y/105,2677)):0.10+1.35*tubLoad(x,y))*sstep(0.20,0.64,0.66*vnoise(x/40,y/36,2549)+0.34*vnoise(x/16,y/17,2550))}
// How much room a cell with this middle has, 0 if it does not stand.
function cellRoom(x,y,i,j){
  if(h2(i,j,2546)>tubCrowd(x,y))return 0;
  // Of two cells that would cover each other only one stands, the larger kind before the smaller.
  const big=h2(i,j,2543)<TCB,own=h2(i,j,2548)+(big?1:0);
  for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++)if(a||b){
    tubSeed(i+a,j+b);const d=hyp(tubX-x,tubY-y);
    if(d>8.4)continue;
    const z=h2(i+a,j+b,2543)<TCB;
    if(d<(big?4.2:2.5)+(z?4.2:2.5)&&h2(i+a,j+b,2548)+(z?1:0)>own&&h2(i+a,j+b,2546)<=tubCrowd(tubX,tubY))return 0}
  const g=tubRoom(x,y,4.95);return g<2.5||!tubFree(x,y,big?4.2:2.7)?0:g-0.15
}
function tubEosinophil(dx,dy,i,j,px,w){
  const t=TAU*h2(i,j,2547),c=cos(t),s=sin(t),u=dx*c+dy*s,v=dy*c-dx*s,m=aa(4.35-hyp(u,v)+0.4*speck(dx,dy+i),px+0.2)*w,g=0.5+0.5*speck(gX*1.5,gY*1.5)*secFibre;
  oE=mix(oE,0.92+0.42*g,m);oR=mix(oR,0.30+0.25*g,m);oH=mix(oH,0.05,m);
  const d=1.62-hyp(abs(u)-1.75,(v-0.7)*0.94),q=aa(d,px+0.1)*w;
  if(q>0){oE=mix(oE,0.4,q);oR*=1-q;oH=mix(oH,2.15,q)}
  if(m>0.5)gLab=TINL+'eosinophil';
  return m
}
