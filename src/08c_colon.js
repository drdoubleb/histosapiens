// Cross section of the transverse colon in the sagittal plane. The projecting
// shoulders surround an ulcer. Irregular tongues extend through the taenia
// into fat towards two nodes on the middle colic vessels.
function colicTumour(){
  const margin=[[-61.8,669.8],[-60.1,669],[-58.6,669.2],[-56.8,669.7],
    [-55.6,669.2],[-54.5,669.7],[-53.4,668.2],[-52.8,668.6],[-52.9,669.6],[-51.6,668.6],
    [-51,669.2],[-51.4,670.5],[-50.1,670.1],[-49.6,670.6],[-50.8,671.8],
    [-49.9,672.1],[-49.6,673.3],[-51.4,673.7],[-50.9,675.7],[-52.5,675.3],[-53.1,677.6],[-54.4,677.9],[-55.3,679.3],
    [-57.7,679.7],[-59,680.5],[-61,679.5],[-61.6,677.5],[-60.9,676.3],
    [-59.6,676],[-58.3,675.2],[-58.2,674.1],[-59.1,673.6],[-61.5,673.9],
    [-63.2,673],[-63.7,671.7]];
  // FAP shares the primary, without the deposits of the metastatic case.
  const mass=mkShape(crSpline(margin,true,0.25),1.1,0.06,true);
  const primaries=['colon','fap'].map(path=>NEW(add('Transverse colon',mass,0.86,crcMass,
    {path,primary:true,rough:430})));
  // Hilum towards the mesenteric root, afferent lymphatics from the bowel.
  function node(x,y,a,b,ang,tx,ty,u,v,pattern){
    const name='Middle colic lymph node',s=sin(ang),c=cos(ang),
      mass=NEW(add(name,EL(tx,ty,u,v,ang,0.65),0.42,crcMass,{path:'colon',pattern,room:crcSpare,share:crcShare}));
    mass.host=NEW(add(name,EL(x,y,a,b,ang,1.7),0,lymphNode,{hil:[x+b*s,y-b*c,-s,c],guest:mass}))}
  node(-52,664.2,3.12,2.42,0.67,-52.47,664.87,2.28,1.30,0.51);
  node(-43.8,655.9,2.48,1.91,0.85,-44.5,656.47,1.32,0.73,0.37);
  return primaries
}
// Two rounded deposits in the right hepatic lobe and a less common one
// straddling the grey–white junction in a cerebral gyrus.
function colicSpread(){
  NEW(add('Liver',EL(-93,578,7,6.2,-0.39,1.2),0.66,crcMass,{path:'colon',rough:490,centre:true,pattern:0.33}));
  NEW(add('Liver',EL(-118,637,5.63,4.85,0.34,1),0.52,crcMass,{path:'colon',rough:320,pattern:0.77}));
  NEW(add('Cerebrum',EL(40.2,43.6,2.85,2.55,0.4,0.8),0.38,crcMass,{path:'colon',rough:140,pattern:0.44}))
}

// A malignant sessile polyp opposite the same taenia. Work in the normal
// fold's coordinates, extending the distance grid only on the first visit.
// Both shoulders fall between native crypts and columnar cells.
function earlyColon(x,y,px,d,o){
  crcEnter(o);
  if(!o.fold){
    o.fold=widen(o.wall.lining,2.55,true);
    retainFields(o,'fold')
  }
  const sh=o.fold,X=x/1000,Y=y/1000,g=sdf(sh,X,Y)*1000;
  if(g< -2060||g>1450)return false;
  const u=sarc(sh,X,Y)*o.wall.cryptScale-49335,a=abs(u),v=earlyAxis(u,g,y),
    edge=2145-abs(v);
  if(edge<=0)return false;
  const h=earlyRise(v),depth=g+h;
  if(depth<0)return false;
  const floor=earlyFloor(v),label='Invasive adenocarcinoma';
  const q=v*(2136/2145),grade=sstep(773,322,abs(q));
  if(abs(q)<356&&depth<870&&crcBranchWall(x,y,px,o,earlyFork(x,y,depth),g>=floor))return;
  if(g<floor){
    const rim=earlyRim(v,h);
    if(depth<rim&&abs(q)>=356){
      const near=depth<(px<5?230:130)&&px<16,a=near?earlyRise(v+3):0,b=near?earlyRise(v-3):0;
      adenomaGlands(x,y,px,depth,q,rim,earlyWarp(q,v),v<0?-2136:2136,v,grade,
        depth<130?(a-b)/6:0,near&&px<5?(earlyRim(v+3,a)-earlyRim(v-3,b))/6:0)
    }else if(!earlyProfiles(x,y,px,o)){
      adenomaLamina(x,y,px,v,depth,rim,0,crcRoom,v)
    }
    if(gLab==='Tubular adenoma · lamina propria'&&a<1090&&g>floor-196)
      crcBasalStroma(x,y,px,g-floor,sstep(1090,665,a));
    gLab=grade>0.5?'Adenocarcinoma · high-grade dysplasia':'Adenocarcinoma · residual adenoma';return
  }
  if(a>=1210)return false;
  // The thin muscularis mucosae bends down, then thins to two ends on
  // either side of the breach. The proper muscle and taenia are untouched.
  const lip=sstep(665,994,a),mm=floor+42*lip;
  if(g<mm){
    if(a>=1110)return false;
    gLab='Muscularis mucosae';smusL(49335+u,g+478-floor,px);return
  }
  const front=earlyFront(u,g);
  if(g>=520&&front< -150)return false;
  const crowd=crcCrowd(x,y);
  // Admit each profile by its centre, keeping the whole gland beneath
  // the adenoma. Let single glands drop out towards the invasive front.
  if(front> -75){
    const basal=crcField(x,y,crowd);
    if(earlyAdmit(o)){
      crcTubule(x,y,px,basal,crowd,label,true,false);return
    }
  }
  const w=sstep(-150,42,front);
  crcStroma(x,y,px,crowd,label);
  if(w<1){
    const H=oH,E=oE,Y0=oY;oH=oE=oY=0;
    fibro(x,y,px,0.4,161);
    oH=mix(oH,H,w);oE=mix(oE,E,w);oY=mix(oY,Y0,w);
    if(w<0.34)gLab='Submucosa'
  }
}
// The normals of the native fold converge in the lumen. Space the
// glands across the dome by their distance in the section instead.
function earlyAxis(u,g,y){return mix(u,y-673180,0.76*sstep(0,-1560,g))}
function earlyRise(v){
  return sstep(2145,440,abs(v))*(1605+76*cos((v+275)/326)+65*sin(v/164)+26*sin(v/73))
}
// Count stromal cells from the original wall, including the spaces
// beneath the open tubules. Mapping their nuclei along a steeply rising
// crypt instead would stretch them and leave a seam under its base.
function earlyWarp(q,v){return sstep(356,580,abs(q))*sstep(0,245,2145-abs(v))}
function earlyRoom(v,g){
  const h=earlyRise(v),d=g+h,rim=earlyRim(v,h),q=v*(2136/2145);
  if(abs(v)>=2145)return cryptRoom(49335+v,g,520);
  const room=earlyFloor(v)-g;
  if(d>=rim||abs(q)<356)return room;
  const tube=adenomaTube(mix(q,adenomaQ(q,d),earlyWarp(q,v)),d,rim),lean=d<130?(earlyRise(v+3)-earlyRise(v-3))/6:0;
  return mn(room,sMin(tube,d/hyp(1,lean),24)-26)
}
function earlyRim(v,h){
  const cap=377+73*sin(v/157)+52*cos(v/92);
  return mix(478+h,cap,sstep(2145,1710,abs(v)))
}
function earlyFloor(v){
  const a=abs(v);
  return mix(478+53*bump(a,789,321),earlyRim(v,0)-earlyRise(v),sstep(811,235,a))
}
function earlyFront(t,g){
  const z=mx(0,g-320);
  return mx(575-hyp(t-85,z*0.66),mx(398-hyp(t+458,z*0.59),323-hyp(t-573,z*0.4)))
}
function earlyAdmit(o){
  crcCentre();
  const sh=o.fold,cy=crcCY,bx=crcCX,
    t=sarc(sh,bx/1000,cy/1000)*o.wall.cryptScale-49335,b=sdf(sh,bx/1000,cy/1000)*1000,
    s=earlyAxis(t,b,cy);
  return earlyFront(t,b)>94&&h2(vI,vJ,2121)>0.03+0.31*sstep(280,980,b)&&
    (abs(s)<170?b>earlyFloor(s)+73:b>mx(earlyFloor(s-75),earlyFloor(s+75))+84)
}
// High-grade focus at the breach. Branching and rejoining lumina,
// x, y and lumen radius in µm relative to the apex. Shorter profiles are
// cut obliquely beside the branches that enter the invasive field.
const earlyPaths=[
  [-75,-180,18,37,-187,12,99,-153,24,175,-181,15,239,-155,28,321,-131,11,423,-137,24,487,-178,13],
  [96,-155,14,159,-105,9,237,-153,16],
  [277,-214,8,321,-205,16,368,-180,7],
  [2,-62,23,96,-47,17,157,-59,12,223,-27,20,331,-71,15,410,-57,22,475,-40,11,540,-77,22,644,-29,11],
  [221,-93,9,260,-87,18,336,-68,10],
  [371,23,8,421,5,15,452,15,7],
  [-46,37,11,79,21,19,147,39,12,185,25,8],
  [-86,139,20,40,122,15,110,80,20,197,109,23,267,79,13,327,104,26,382,70,9,473,88,14],
  [183,108,16,224,156,12,298,157,17,341,100,19],
  [300,150,10,359,180,16,394,144,11,446,129,7],
  [491,132,9,583,181,29,644,149,14,732,142,21],
  [-27,231,12,85,241,19,156,215,10,213,226,11,255,278,15,302,279,9],
  [89,239,14,147,289,9,192,284,10],
  [322,222,11,376,246,16,444,209,9,490,232,20,536,270,8],
  [563,-140,11,636,-189,22,689,-192,9],
  [526,31,9,586,49,15,628,44,6],
  [567,222,8,636,264,21,683,267,9]
];
function earlyFork(x,y,d){
  const z=sstep(24,226,d),X=x+57000+z*7*sin(y/31+x/47),
    Y=y-673200+z*(9*sin(x/46+y/44)+4*cos(x/18-y/32));
  let best=65;
  for(let i=0;i<earlyPaths.length;i++){
    const p=earlyPaths[i],end=p.length-3;
    if(X<p[0]-53||X>p[end]+53)continue;
    let j=3;
    while(j<end&&X>p[j])j+=3;
    const span=p[j]-p[j-3],k=mn(1,mx(0,(X-p[j-3])/span)),t=k*k*(3-2*k),
      n=Y-mix(p[j-2],p[j+1],t),slope=6*k*(1-k)*(p[j+1]-p[j-2])/span,
      off=mx(0,mx(p[0]-X,X-p[end])),r=mix(p[j-1],p[j+2],t),
      dist=(hyp(n,off)-r)/sqrt(1+0.68*slope*slope);
    best=sMin(best,dist,15)
  }
  crcLipWidth=26-4*z+z*4*(vnoise(x/72,y/63,2143)-0.5);
  return sMin(best+z*9*(vnoise(x/33,y/34,2144)-0.5),d,21)
}
// Beneath the short open tubules the section cuts across lobules of
// adenoma. Fit the whole profiles between the cap and the invasive
// glands. Reverse the shears at the centre before measuring clearance.
function earlyProfiles(x,y,px,o){
  const v=y+57*sin(x/110)+15*sin(x/49),u=0.685*x+86*sin(v/130);
  unitBorder(u,v,116,0.56,2075,38,1);
  const cx=(u-vDx-86*sin((v-vDy)/130))/0.685,cy=v-vDy-57*sin(cx/110)-15*sin(cx/49),
    g=1000*sdf(o.fold,cx/1000,cy/1000),
    t=earlyAxis(sarc(o.fold,cx/1000,cy/1000)*o.wall.cryptScale-49335,g,cy),
    h=earlyRise(t);
  if(g+h>earlyRim(t,h)+98&&g<earlyFloor(t)-87&&g<earlyFloor(t-72)-75&&g<earlyFloor(t+72)-75&&
    earlyInside(o,cx-57,cy-65)&&earlyInside(o,cx-57,cy+65))
    return adenomaOblique(x,y,px,u,v);
  return false
}
// On the steep shoulders a centre can lie below the base of the
// surface tubules while a corner would still cut through them.
function earlyInside(o,x,y){
  const g=1000*sdf(o.fold,x/1000,y/1000),
    t=earlyAxis(sarc(o.fold,x/1000,y/1000)*o.wall.cryptScale-49335,g,y),
    h=earlyRise(t);
  return g+h>earlyRim(t,h)+22&&g<earlyFloor(t)
}
// At each outer shoulder a short curve turns from the last whole normal
// crypt onto the raised adenoma. Use the tangents to the two real surfaces,
// placing the endpoints between crypts (78 µm) and tube pairs (178 µm).
function crcTurn(o,side){
  const native=side>0?4290:39468,lip=178*(side>0?200:306),
    a=crcAnchor(o.wall.lining,native/o.wall.cryptScale,-side),
    b=crcAnchor(o.sh,lip/1000,side),h=side>0?0.55:0.307,p=[];
  // Space the glands halfway down the mucosa. Equal intervals at the
  // free edge alone would stretch the cells at the bases around a bend.
  const mid=0.164;
  for(let i=0;i<=96;i++){
    const t=i/96,u=1-t,k=t*t*(1+2*u);
    const dx=2*u*t*(b[0]-a[0])+h*(u*(u-2*t)*a[2]+t*(t-2*u)*b[2]),
      dy=2*u*t*(b[1]-a[1])+h*(u*(u-2*t)*a[3]+t*(t-2*u)*b[3]),
      r=side*mid/hyp(dx,dy);
    p.push(mix(a[0],b[0],k)+3*h*u*t*(u*a[2]-t*b[2])-r*dy,
      mix(a[1],b[1],k)+3*h*u*t*(u*a[3]-t*b[3])+r*dx)
  }
  const c=mkCurve(p,1.08,0.014);
  return {a,b,native,lip,c,mid,pairs:Math.round(c.L/0.178)}
}
function crcAnchor(sh,s,side){
  const r={pts:sh.poly,cum:sh.cum},u=curvePt(r,s-0.03,0),v=curvePt(r,s+0.03,0);
  return [...curvePt(r,s,0),side*(v[0]-u[0])/0.06,side*(v[1]-u[1])/0.06]
}
// Return a negative value on the normal side, a positive one in the
// new mucosa, and zero where the underlying tumor still draws the field.
function crcShoulder(x,y,px,o,t,depth){
  const side=t<40?1:-1,X=x/1000,Y=y/1000;
  if(!o.turns){
    o.turns=[crcTurn(o,1),crcTurn(o,-1)];
    retainFields(o,'turns')
  }
  const {a,b,c,lip,native,pairs,mid}=o.turns[side>0?0:1],
    enter=(X-a[0])*a[2]+(Y-a[1])*a[3],exit=(X-b[0])*b[2]+(Y-b[1])*b[3];
  if(!curveAt(c,X,Y))return 0;
  const sh=o.wall.lining,g=1000*sdf(sh,X,Y),s=cvS*1000,L=c.L*1000,
    first=sstep(0,L*0.23,s),last=sstep(0.81*L,L,s),
    D=mix(mix(g,1000*(mid-side*cvN),first),depth,last);
  if(D>555||abs(cvN)>0.95){
    if(depth<36&&g>=0&&g<520&&enter>0&&exit<0)
      return crcReaction(x,y,px,o,depth,true)?1:0;
    return 0
  }
  if(!first&&enter< -0.01||last===1&&exit>0.016)return 0;
  const n=first<1?side*(native-sarc(sh,X,Y)*o.wall.cryptScale):0,
    span=pairs*178,q=mix(mix(n,span*s/L,first),span+side*(1000*t-lip),last);
  if(q<0||q>span)return 0;
  if(D<0)return -1;
  const length=478-38*sstep(0,span,q)-92*sin(PI*q/span)**2,
    muscle=42*sstep(0.53*span,0,q);
  if(D<length){
    const edge=lip-side*span;
    adenomaGlands(x,y,px,D,edge+q*side,length,0.62*sstep(0,224,q)*sstep(span,span-178,q),edge);
    if(gLab==='Tubular adenoma · lamina propria'&&D>length-196)
      crcBasalStroma(x,y,px,D-length,sstep(0.2*span,0.56*span,q));
    gLab='Adenocarcinoma · residual adenoma'
  }else if(D<length+muscle){
    smusL(native-side*q,478+D-length,px);gLab='Muscularis mucosae'
  }else if(depth<36&&g<520){
    crcReaction(x,y,px,o,depth,true)
  }else return 0;
  return 1
}
// Reactive collagen extends different distances up between gland bases.
// Leave the epithelium and lumen intact, and spare the ends over muscle.
function crcBasalStroma(x,y,px,offset,strength){
  if(!strength)return;
  const w=strength*sstep(-196+85*vnoise(x/110,y/110,2125),-2,offset);
  if(!w)return;
  const H=oH,E=oE,Y=oY,R=oR;
  oH=oE=oY=oR=0;
  crcStroma(x,y,px,crcCrowd(x,y),'Invasive adenocarcinoma');
  oH=mix(H,oH,w);oE=mix(E,oE,w);oY=mix(Y,oY,w);oR=R*(1-w);oMarker*=1-w
}
// Recover the local collagen and muscle between the outermost glands.
// The reactive cell density builds up as the native bundles disappear.
function crcReaction(x,y,px,o,depth,under){
  const host=o.wall,X=x/1000,Y=y/1000,d=sdf(host.sh,X,Y);
  if(under){fibro(x,y,px,0.4,161);gLab='Submucosa'}
  else if(d>=host.ext||sdf(host.lining,X,Y)<0.52||host.fn(x,y,px,d,host)===false)return false;
  const H=oH,E=oE,Y0=oY,R=oR,label=gLab,w=sstep(-172,36,depth);
  oH=oE=oY=oR=0;
  crcStroma(x,y,px,crcCrowd(x,y),'Invasive adenocarcinoma');
  oH=mix(H,oH,w);oE=mix(E,oE,w);oY=mix(Y0,oY,w);oR=R*(1-w);oMarker*=1-w;
  if(w<0.5)gLab=label;
  return true
}
// Lengths along the mass, in mm from the first vertex above. The two
// raised lips face the lumen on either side of the ulcer. The surviving
// mucosa follows the surface and the glands open along it.
// End each lip between whole pairs of crypts (178 µm apart).
function crcLip(t){return (t>35.6&&t<42.542)||(t>50.196&&t<54.468)}
// The exudate follows the exposed wall, thinning at the last mouth
// on each side. Break up the fibrin where it meets the reactive bed.
function crcUlcer(x,y,px,depth,rim){
  const h=mix(49,139+127*(vnoise(x/113,y/113,2003)-0.5),sstep(0,-225,rim)),
    rag=20*(vnoise(x/15,y/15,2126)-0.5),
    w=sstep(24,1,rim+0.4*rag)*sstep(-18,12,h-depth+rag);
  if(!w)return false;
  if(rim<=0&&w<1)crcStroma(x,y,px,crcCrowd(x,y),'Invasive adenocarcinoma');
  const H=oH,E=oE,Y=oY;
  oH=oE=oY=0;
  crcDebris(x,y,px);
  oH=mix(H,oH,w);oE=mix(E,oE,w);oY=mix(Y,oY,w);oR*=1-w;oMarker*=1-w;
  if(w>0.5)gLab='Adenocarcinoma · ulcer slough';
  return true
}
function crcArc(x,y,d,o){return o.primary&&(x< -56800||y>678100)&&d> -0.9?sarc(o.sh,x/1000,y/1000):0}
function crcEdge(x,y,d,o,t){
  let rough=o.rough;
  if(t){
    const lip=mx(sstep(33.45,34.15,t)*sstep(43,42.542,t),sstep(49.8,50.196,t)*sstep(55.84,55.17,t));
    rough-=385*lip;
    rough*=1-mx(sstep(33.64,34.04,t)*sstep(36.3,35.6,t),sstep(54.17,54.47,t)*sstep(55.75,55.3,t))
  }
  return -d*1000+rough*(vnoise(x/550,y/550,2001)+0.46*vnoise(x/165,y/165,2002)-0.73)
}
// A few tubules on each lip are cut continuously into the invasive
// component. Surface tubule number, arc and depth (µm) of the patent
// lumen beneath it. Select the nearest open profiles to avoid drawing
// long channels from the mucosa across a broad swath of stroma.
const crcBranches=[
  [448,39922,514],[461,41039,584],[595,52959,506],
  [420,37460,610],[442,39424,562],[452,40314,554],[471,42046,522],[590,52554,562]
];
const crcOpen=new Set(crcBranches.map(p=>p[0]));
// Oblique cuts between the bases of the surface tubules and the
// next group of glands. Both ends are in the section (x,y in µm).
// Measure width across the actual axis so that the epithelium keeps
// its thickness even where the normals to a raised lip converge.
const crcOblique=[
  [-58898,679968,-58945,679879,-8],[-59029,680005,-59033,679887,0],
  [-59496,679878,-59435,679825,-1],[-59673,679810,-59636,679692,-4],
  [-59772,679710,-59656,679595,-2],[-60021,679603,-59969,679586,-4],
  [-60475,679315,-60410,679207,17],[-60614,679177,-60532,679087,19],
  [-60829,678885,-60753,678812,5],[-60954,678547,-60855,678573,-1],
  [-61076,678101,-60981,678061,11],[-61086,677872,-61028,677883,0],
  [-61112,677530,-61014,677560,-3],[-61089,677372,-61028,677366,6],
  [-61654,673381,-61624,673277,-7],[-61769,673321,-61714,673191,-5],
  [-61854,673308,-61803,673223,13],[-62186,673098,-62144,672950,16],
  [-62276,673070,-62244,673021,-1],[-62360,673051,-62328,672905,4],
  [-62580,672885,-62576,672810,4],[-62712,672747,-62625,672681,-8],
  [-63136,672353,-63096,672300,-3],[-63217,671811,-63168,671854,-12]
];
// A single lumen boundary runs from the surface through crowded, fused
// crypts into oblique invasive glands. Measure the distance to the nearest
// lumen *before* drawing its epithelium so joining walls cannot cap it.
// earlyFork and crcLipField also return the lining thickness. Read it
// before fitting the next cell, which samples the same fields again.
let crcLipWidth=0,crcLipQ=0;
function crcLipGrade(u,rim){
  return (u<45000?sstep(35850,37300,u):sstep(54250,53300,u))*sstep(6,227,rim)
}
function crcLipField(x,y,u,depth,rim,grade){
  let best=85,width=26;
  const length=440-86*sstep(325,15,rim);
  if(depth<length){
    const warp=sstep(0,295,rim),
      q=mix(u,adenomaQ(u,depth,1),warp)+grade*(11*sin(depth/49+u/135)+6*cos(depth/31-u/89))*sstep(319,170,depth);
    crcLipQ=q;
    // Irregular calibres, back-to-back epithelium and short transverse
    // lumina. Leave the mouths of the patent branches open.
    const crypt=adenomaTube(q,depth,length),k=adenomaIndex,
      z=grade*sstep(0,65,depth),r=vnoise(x/42,y/38,2146)-0.5;
    best=crypt-z*(2.4+15*r+3.6*sin(depth/24+q/89));
    width+=grade*(3+10*(vnoise(x/53,y/49,2147)-0.5));
    if(h2(k,9,2148)<0.48&&!crcOpen.has(k)){
      const across=q-(k+0.5)*89,v=depth-99-175*h2(k,8,2148)+0.68*across*cos(k)+6*sin(q/17),
        bridge=12-hyp(v,1.7*mx(0,abs(across)-14))-64*(1-z);
      best=sMax(best,bridge,9)
    }
    for(let j=k;j<=k+1;j++){
      if(h2(j,5,2148)>=0.39)continue;
      const across=q-j*89,v=depth-88-205*h2(j,1,2148)+0.54*across*sin(j)+11*sin(q/26),
        link=hyp(v,mx(0,abs(across)-33))-11-7*r+78*(1-z);
      best=sMin(best,link,17)
    }
    best=sMin(best,depth,24)
  }
  if(depth>200){
    for(let j=0;j<crcBranches.length;j++){
      const p=crcBranches[j],k=p[0],du=u-p[1];
      if(depth<284||abs(du)>245||depth>p[2]+56)continue;
      // Widen from inside the open parent, then turn the two flanks
      // toward the centre of the receiving gland.
      const centre=(k+0.5)*89,edge=adenomaTube(centre,310,440),end=adenomaEnd,
        w=sstep(mx(310,end-30),p[2]-16,depth),
        dx=mix(adenomaQ(u,depth,1)-centre+adenomaOffset,du,w)+52*w*(1-w)*sin(depth/38+k),
        radius=mix(abs(adenomaOffset)-edge,16+6*sin(depth/28+k)+13*(vnoise(x/38,y/38,2124)-0.5),w),
        wall=hyp(dx,mx(0,depth-p[2]))-radius+58*sstep(331,284,depth);
      if(wall<best)width=29-8*sstep(355,525,depth);
      best=sMin(best,wall,10)
    }
    for(let j=0;j<crcOblique.length;j++){
      const p=crcOblique[j],a=p[2]-p[0],b=p[3]-p[1],U=x-p[0],V=y-p[1];
      if(abs(U)>264||abs(V)>264)continue;
      const l=hyp(a,b),d=(U*a+V*b)/l,reach=grade*(102+85*h2(j,6,2149));
      if(d< -reach-69||d>l+65)continue;
      const t=c01(d/l),z=d/25+j*7,w=sstep(0,-93,d)*grade,
        dx=(U*b-V*a)/l-4*t*(1-t)*p[4]+4*sin(z)+w*17*sin(z*0.79),
        radius=15+5*sin(z*1.33)+12*(vnoise(x/31,y/26,2134)-0.5)+w*4,
        wall=hyp(dx,mx(0,mx(-reach-d,d-l)))-radius;
      if(wall<best)width=22+7*(vnoise(x/32,y/39,2135)-0.5)+5*w;
      best=sMin(best,wall,16)
    }
  }
  crcLipWidth=width;
  return best
}
// At an epithelial bridge there is no single valid axis for the row of
// cells. Fit the nuclei in section coordinates, as for the deeper glands.
function crcLipDistance(o,x,y){
  if(o.fold){
    const g=1000*sdf(o.fold,x/1000,y/1000),
      v=earlyAxis(sarc(o.fold,x/1000,y/1000)*o.wall.cryptScale-49335,g,y);
    return earlyFork(x,y,g+earlyRise(v))
  }
  const d=sdf(o.sh,x/1000,y/1000),t=crcArc(x,y,d,o),u=1000*t,rim=mx(42542-u,u-50196);
  return crcLipField(x,y,u,crcEdge(x,y,d,o,t),rim,crcLipGrade(u,rim))
}
function crcLipGlands(x,y,px,u,depth,o,rim){
  const lower=u<45000,edge=rim<300?(lower?42542:50196):(lower?35600:54468),
    length=440-86*sstep(325,15,rim),grade=crcLipGrade(u,rim),detail=detL(px,8,58);
  if(grade<0.1&&depth<length){
    const a=c01((325-rim)/310);
    adenomaGlands(x,y,px,depth,u,length,sstep(0,rim<300?295:173,abs(u-edge)),edge,undefined,grade,0,(lower?-1.66:1.66)*a*(1-a));
    if(gLab==='Tubular adenoma · lamina propria')crcBasalStroma(x,y,px,mx(depth-length,-1.55*rim),1)
  }else if(detail){
    const best=crcLipField(x,y,u,depth,rim,grade);
    if(!crcBranchWall(x,y,px,o,best,depth>=length)){
      if(depth>=length)return false;
      adenomaLamina(x,y,px,crcLipQ,depth,length,edge,crcRoom);
      crcBasalStroma(x,y,px,mx(depth-length,-1.55*rim),1)
    }
  }else if(depth>=length)return false;
  if(depth<length){
    if(grade<=0.5)gLab='Adenocarcinoma · residual adenoma';
    else if(!detail)gLab='Adenocarcinoma · high-grade dysplasia';
    else if(gLab==='Tubular adenoma · lamina propria')gLab='Adenocarcinoma · lamina propria';
    if(rim<29&&depth<80)crcUlcer(x,y,px,depth,rim);
    if(detail<1&&grade>=0.1){
      const cat=stainMode==='beta-catenin';
      oH=mix(cat?0.34+0.08*grade:0.311+0.075*grade,oH,detail);oE=mix(0.22,oE,detail);oY=mix(0.048,oY,detail);
      if(cat)oMarker=mix(0.18-0.025*grade,oMarker,detail)
    }
  }
  return true
}
function crcBranchWall(x,y,px,o,best,invasive){
  if(best>=crcLipWidth)return false;
  const set=o.fold?3:2;
  // Round the mouths into the existing gland, keeping its own nuclei
  // where the receiving wall is nearer. Match crcGland's centre test.
  if(invasive){
    const basal=crcField(x,y,crcCrowd(x,y));
    if(basal>0){
      let admit;
      if(o.fold)admit=earlyAdmit(o);
      else{
        crcCentre();
        const b=crcCY,c=crcCX,d=sdf(o.sh,c/1000,b/1000);
        admit=crcEdge(c,b,d,o,crcArc(c,b,d,o))>=535
      }
      if(admit){
        const early=!!o.fold||h2(vI,vJ,2100)<crcEarly(crcCX),edge=crcLining(x,y,early)-basal,lead=best-edge;
        if(edge<0)return false;
        best=sMin(best,edge,18);
        if(best>=0&&best+3>=edge){
          if(lead<20+px)crcJoin=set;
          return false
        }
        if(lead>-14-px)crcJoin=early?1:0
      }
    }
  }
  gLab=invasive?(best<0?'Invasive adenocarcinoma · gland lumen':'Invasive adenocarcinoma · well-formed glands'):
    (best<0?'Adenocarcinoma · gland lumen':'Adenocarcinoma · high-grade dysplasia');
  if(best<0){oH+=0.025;oE+=0.041;return true}
  if(crcAsk){crcSays=set;return true}
  const fine=det(px,1.1,4);
  const cat=stainMode==='beta-catenin';
  let h=cat?bcBlue(x,set):0.766,e=0.298;
  if(fine){
    const n=crcNuclei(x,y,px,set);
    h=mix(h,0.102+n*(1-0.11*sstep(0.5,1.5,px)),fine)-0.21*fine*(1-fine);
    e=mix(e,0.397+0.11*(vnoise(x/6,y/6,2027)-0.5)-0.11*mn(1,n),fine)
  }
  if(cat)bcStain(x,y,set,px,fine);
  oH+=cat?bcPale*h:h;oE+=e;oY+=0.052*(1-fine);
  return true
}
function crcMass(x,y,px,d,o){
  crcEnter(o);
  if(o.host)return crcNodal(x,y,px,o);
  const t=crcArc(x,y,d,o),depth=d< -0.8?800:crcEdge(x,y,d,o,t);
  if(o.primary&&depth<620&&(t>33.1&&t<36.2||t>53.92&&t<56.48)){
    const r=crcShoulder(x,y,px,o,t,depth);
    if(r)return r>0
  }
  if(o.primary&&depth> -172&&depth<36&&!crcLip(t)&&crcReaction(x,y,px,o,depth,false))return;
  if(depth> -26&&depth<9&&px<CELL_PX)cellEdge=true;   // (no cell of either side is cut)
  if(depth<0)return false;
  if(o.primary&&depth<770&&t>35.6&&t<54.468){
    const u=1000*t,rim=mx(42542-u,u-50196);
    if(rim>0){
      if(crcLipGlands(x,y,px,u,depth,o,rim))return
    }else if(depth<232&&crcUlcer(x,y,px,depth,rim))return
  }
  if(o.centre&&hyp(x+92700,y-578500)<1900+1450*(vnoise(x/1640,y/1640,2005)-0.5)+380*(vnoise(x/350,y/350,2006)-0.5)){
    crcDebris(x,y,px);
    gLab='Metastatic adenocarcinoma · central necrosis';return}
  crcGrowth(x,y,px,o,depth)
}
function crcGrowth(x,y,px,o,depth){
  const label=o.primary?'Invasive adenocarcinoma':'Metastatic adenocarcinoma';
  const crowd=crcCrowd(x,y);
  const detail=det(px,12,95);
  if(detail){
    crcGland(x,y,px,o,depth,label,crowd);
    if(detail===1)return
  }
  if(!detail)gLab=label;
  // Far stain fitted to the mean transmitted light of the glands and stroma.
  let H=0.306+0.15*(crowd-0.5),E=0.345-0.11*(crowd-0.5);
  if(o.primary){
    const early=crcEarly(x),central=crcCentral(x,y),deep=crcDeep(x);
    H=H-0.079*early+0.138*central-0.135*deep;
    E=E-0.01*early-0.047*central+0.071*deep
  }else{
    const p=crcPattern(x,y,o),glands=sstep(0.37,0.11,p),solid=sstep(0.62,0.88,p),
      fused=sstep(0.38,0.66,p)-solid;
    H=H-0.07*glands+0.107*fused+0.041*solid;
    E=E-0.026*(glands+fused)+0.021*solid
  }
  if(stainMode==='beta-catenin')H=bcGrowth(x,y,crowd-0.5,H,detail);
  oH=mix(H,oH,detail)-0.05*detail*(1-detail);
  oE=mix(E,oE,detail);
  oY=mix(0.022,oY,detail)
}
// ----- nodal deposits -----
// A deposit replaces lymphoid tissue along a lobulated front that wraps the
// outermost glands. Some lie right beside the lymphocytes. Collagen frays into
// the node, whose own lymphocytes thin out in the stroma. Each cell of either
// side is kept or left out at its center, so none ends at the front.
let crcUnion=1e3,crcMatrix=false,crcNative=false;
function crcLobes(x,y,o){
  const X=x/1000,Y=y/1000;
  return sMin(-1000*sdf(o.sh,X,Y)+330*(vnoise(x/690,y/690,2161)-0.5)+170*(vnoise(x/270,y/270,2162)-0.5)+
    52*(vnoise(x/96,y/96,2163)-0.5),-1000*sdf(o.host.sh,X,Y)-235,80)
}
// Does the gland of this cell of the lattice belong to the deposit? Its center decides.
function crcMember(i,j){
  const F=crcCache.members||(crcCache.members=new Float64Array(320).fill(NaN)),k=5*((i&7)+((j&7)<<3));
  if(F[k]!==i||F[k+1]!==j){
    const h=hi(i,j,2019),u=142*(i+0.5+0.93*((h&65535)/65536-0.5)),v=142*(j+0.5+0.93*((h>>>16)/65536-0.5)),
      y=v-crcShear(u,2018);
    F[k]=i;F[k+1]=j;F[k+2]=u;F[k+3]=v;F[k+4]=crcLobes(u-crcShear(y,2017),y,crcHost)>18?1:0
  }
  return k
}
function crcHolds(i,j){const k=crcMember(i,j);return crcCache.members[k+4]>0}
// Distance (µm) inside the front. crcUnion measures from the outer border of
// the cells that hold a gland, halfway to the nearest cell without one.
// It is smooth, so work it out every 4 µm and interpolate. Every cell asks in this
// way, and gets the same answer at any magnification. Coarse samples ask directly.
// The node and the stroma both ask about the same point: remember the last one.
let crcFX=NaN,crcFY=NaN,crcFO=null,crcFF=0,crcFU=0;
function crcFrontier(x,y,o,direct=false){
  if(x!==crcFX||y!==crcFY||o!==crcFO){
    crcFX=x;crcFY=y;crcFO=o;
    if(direct){crcFF=crcGauge(x,y,o);crcFU=crcUnion}
    else{
      const i=floor(x/4),j=floor(y/4),a=x/4-i,b=y/4-j,p=crcPost(i,j),q=crcPost(i+1,j),r=crcPost(i,j+1),s=crcPost(i+1,j+1),F=crcCache.posts,
        m=(1-a)*(1-b),n=a*(1-b),t=(1-a)*b,w=a*b;
      crcFF=m*F[p]+n*F[q]+t*F[r]+w*F[s];crcFU=m*F[p+1]+n*F[q+1]+t*F[r+1]+w*F[s+1]
    }
  }
  crcUnion=crcFU;return crcFF
}
function crcPost(i,j){
  const F=crcCache.posts||(crcCache.posts=new Float32Array(8192).fill(NaN)),k=4*((i&255)+((j&7)<<8));
  if(F[k+2]!==i||F[k+3]!==j){F[k]=crcGauge(4*i,4*j,crcHost);F[k+1]=crcUnion;F[k+2]=i;F[k+3]=j}
  return k
}
// Centers of the 25 cells about cell i,j, and whether each holds a gland. The nearest come first.
function crcRing(i,j){
  const R=crcCache.rings||(crcCache.rings=new Float64Array(64*77).fill(NaN)),k=77*((i&7)+((j&7)<<3));
  if(R[k]!==i||R[k+1]!==j){
    const all=[],far=q=>hyp(q[0]-142*(i+0.5),q[1]-142*(j+0.5));
    for(let n=0;n<25;n++){const m=crcMember(i-2+n%5,j-2+(n/5|0));all.push(crcCache.members.slice(m+2,m+5))}
    all.sort((p,q)=>far(p)-far(q)).forEach((q,n)=>R.set(q,k+2+3*n));
    R[k]=i;R[k+1]=j
  }
  return k
}
function crcGauge(x,y,o){
  const e=crcLobes(x,y,o);
  if(e< -150){crcUnion=-1e3;return e+80}
  if(e>330){crcUnion=1e3;return e-110}
  crcWarp(x,y);
  const a=crcWA,b=crcWB,k=crcRing(floor(a/142),floor(b/142)),R=crcCache.rings;
  let near=1e3,far=1e3,nearest=1040*1040,farthest=nearest;
  // Centers more than 40 µm beyond the nearest of their kind have no say.
  for(let n=k+2;n<k+77;n+=3){
    const u=a-R[n],v=b-R[n+1],q=u*u+v*v;
    if(R[n+2]){if(q<nearest){near=sMin(near,sqrt(q),40);nearest=(near+40)*(near+40)}}
    else if(q<farthest){far=sMin(far,sqrt(q),40);farthest=(far+40)*(far+40)}
  }
  crcUnion=0.5*(far-near);
  const n=vnoise(x/150,y/150,2164);
  return crcUnion+5+38*n*n+17*(vnoise(x/33,y/33,2167)-0.5)
}
// The share of the node's lymphocytes that remain, f µm inside the front. Past
// a varying distance the few that belong to the stroma take over.
// crcPast: how far the point lies past the last of them.
let crcPast=0;
function crcThin(x,y,f){
  const n=vnoise(x/270,y/270,2165),fall=15+60*n*n,z=f+24*(vnoise(x/17,y/17,2166)-0.5);
  crcPast=z-fall;
  return z>fall?0:mx(0.14,sstep(fall,-3-0.13*fall,z))
}
function crcSpare(o,x,y){crcEnter(o);return -crcFrontier(x,y,o,!secFibre)}   // (from 4 µm per pixel on every point asks for itself)
// Leave a lymphocyte out where it would overlap a gland or a nest.
let crcNat=null;
function crcShare(o,i,j,x,y){
  crcEnter(o);
  const F=crcNat||(crcNat=crcSlots('native',3)),k=crcKey(i,j)*3;
  if(F[k]!==i||F[k+1]!==j){
    const f=crcFrontier(x,y,o);
    F[k]=i;F[k+1]=j;F[k+2]=f< -60?1:crcThin(x,y,f);
    if(f> -4&&F[k+2])for(let n=0;n<7;n++){
      const r=n?3.1:0,s=crcAt(x+r*cos(n*PI/3),y+r*sin(n*PI/3));
      if(s!==5&&s!==8)F[k+2]=0
    }
  }
  return F[k+2]
}
function crcNodal(x,y,px,o){
  const f=crcFrontier(x,y,o,px>=4&&!crcAsk);
  if(crcAsk){
    if(f<0)crcSays=8;
    else crcGland(x,y,px,o,1e3,'',crcCrowd(x,y));
    return
  }
  if(f< -60)return false;
  // A lymphocyte that stands may reach a little past the last of the share.
  const share=crcThin(x,y,f)||(px<CELL_PX&&crcPast<16?0.14:0),
    k=f>32?1:f< -39?0:sstep(-21,14,f+21*(vnoise(x/8,y/8,2168)-0.5)+15*(vnoise(x/27,y/27,2169)-0.5));
  if(share===1&&!k)return false;
  let own=0,H=0,E=0,Y=0,R=0,label='';
  if(k||!share){
    crcMatrix=false;crcNative=share>0;
    crcGrowth(x,y,px,o,1e3);
    crcNative=false;
    if(!share)return;
    // Epithelium and lumens cover the node. Collagen mingles with it.
    own=crcMatrix?0:det(px,12,95);
    if(own===1&&f>=0)return;
    H=oH;E=oE;Y=oY;R=oR;label=gLab;
    oH=oE=oY=oR=0
  }
  LY.share=share;
  lymphNode(x,y,px,sdf(o.host.sh,x/1000,y/1000),o.host);
  LY.share=1;
  if(!k)return;
  const w=mix(k,1,own);
  oH=H*w+oH*(1-own);oE=mix(oE,E,w);oY=mix(oY,Y,w);oR=mix(oR,R,w);oMarker*=w;
  if(f>=0)gLab=label
}
// Dirty necrosis in dilated lumina. Fibrinous pink debris, clumps of
// karyorrhectic dust and occasional outlines of larger dying cells.
function crcDebris(x,y,px){
  if(crcAsk){crcSays=6;return}
  const z=sstep(0.5,2.9,px);
  let H=0.185-0.032*z,E=0.421-0.038*z;
  if(px<12){
    const w=det(px,1,12);
    voro(x,y,10,0.97,2010);
    E+=w*(0.27*(h2(vI,vJ,2011)-0.5)+0.38*(vnoise(x/3,y/3,2012)-0.5)+
      0.19*(vnoise(x/12,y/12,2040)-0.5));
    H+=w*0.18*(vnoise(x/8,y/8,2013)-0.5);
    if(px<3){
      let h=0;
      if(px<1.5)h=crcDots(x,y,px,1);
      else{
        voro(x,y,4.6,0.92,2014);
        const z=h2(vI,vJ,2015),r=0.65+1.83*z*z;
        if(h2(vI,vJ,2016)<0.51)h=nucl(vDx,vDy,r,r*0.72,1,0,px,1.87,0.2)
      }
      H+=det(px,0.5,3)*(h-0.123)
    }
  }
  oH+=H;oE+=E;oY+=0.011*z
}
// Two reversible shears bend and elongate neighbouring glands together.
// At the advancing edge keep a gland only where its own centre lies in
// the lesion. Leave a cuff of reactive stroma between it and the host.
function crcShear(z,k){return 48*sin(z/116+k)+24*(vnoise(z/89,1,k)-0.5)}
// Front and glands ask about the same point, and a row of samples has its first shear in common.
let crcWX=NaN,crcWY=NaN,crcWS=0,crcWA=0,crcWB=0;
function crcWarp(x,y){
  if(y!==crcWY){crcWY=y;crcWX=NaN;crcWS=crcShear(y,2017)}
  if(x!==crcWX){crcWX=x;crcWA=x+crcWS;crcWB=y+crcShear(crcWA,2018)}
}
function crcCrowd(x,y){return vnoise(x/460,y/460,2007)}
// Stretch the gland field across the primary, then bend neighbouring
// tubules along a common axis. Preserve the solid deep front, the nodes
// above the primary and the hepatic and cerebral deposits.
function crcBend(u){
  return sstep(-53700,-54400,u)*(53*sin(u/87)+21*sin(u/48)+18*(vnoise(u/35,1,2137)-0.5))
}
let crcCX=0,crcCY=0;
function crcCentre(){
  const k=(2019&15)*80,u=sides[k+78],v=sides[k+79],primary=gPl===1&&v>667450&&u< -53700,
    a=primary?-53700+(u+53700)/0.634:u;
  crcCY=v-crcShear(a,2018)-(primary?crcBend(u):0);
  crcCX=a-crcShear(crcCY,2017)
}
function crcField(x,y,crowd){
  crcWarp(x,y);
  const a=crcWA,b=crcWB,primary=gPl===1&&b>667450&&a< -53700,
    u=primary?-53700+(a+53700)*0.634:a,v=primary?b+crcBend(u):b;
  unitBorder(u,v,142,0.93,2019,primary?31:43,1);
  const gap=mx(0.5,3.2+14*h2(vI,vJ,2020)-36*(crowd-0.5));
  if(!primary)return mn(vBS,0.64*vBS+0.36*(68-vF))-gap;
  const pinch=17*(vnoise(x/39,y/35,2138)-0.5)+8*(vnoise(x/79,y/63,2139)-0.5);
  return mn(vBS,0.60*vBS+0.40*(64-vF))-mx(1.6,gap+pinch+1)
}
// Three overlapping zones. Their probabilities vary in the tissue, but
// each gland's centre decides its pattern for the entire profile.
function crcEarly(x){return sstep(-57900,-60600,x)}
function crcCentral(x,y){
  return sstep(-59700,-57000,x)*sstep(-52500,-55000,x)*
    (1-sstep(750,2800,abs(y-675500)))}
function crcDeep(x){return sstep(-55200,-51600,x)}
// Each deposit has its own balance of gland formation and solid growth.
// Vary it over patches several glands across, with the same field at
// low power. A higher value favors less differentiated areas.
function crcPattern(x,y,o){
  return o.pattern+0.94*(vnoise(x/880,y/880,2117)-0.5)+0.38*(vnoise(x/375,y/375,2118)-0.5)
}
function crcStroma(x,y,px,crowd,label){
  if(crcAsk){crcSays=5;return}
  crcMatrix=true;
  const z=1-det(px,0.7,3.8),H=oH;
  fibro(x,y,px,(0.41+0.17*(1-crowd))*(1-0.038*z),2021);
  if(px<1.5){
    // Leave out a fibroblast that fibro() has drawn across an edge.
    if(vF<8.5&&h2(vI,vJ,910)<0.45&&!crcSpindle(vI,vJ,x-vDx,y-vDy))oH=H;
    oH+=crcDots(x,y,px,0)
  }else if(!crcNative)cellsN(x,y,px,10.5,0.33,2.8,2.08,0.23,2022);
  oH*=1-0.23*z;oY+=0.008*z;
  gLab=label+' · desmoplasia'
}
function crcGland(x,y,px,o,depth,label,crowd){
  const basal=crcField(x,y,crowd),k=(2019&15)*80;
  let early=false;
  if(o.host){
    if(!crcHolds(vI,vJ))return crcStroma(x,y,px,crowd,label)
  }else if(o.primary||depth<410){
    crcCentre();
    const b=crcCY,c=crcCX;
    if(depth<410||o.primary&&(c< -56800||b>678100)&&depth<740){
      const d=sdf(o.sh,c/1000,b/1000),t=crcArc(c,b,d,o),e=crcEdge(c,b,d,o,t);
      // Allow room for whole tubules at both lips and for the layer
      // of necrotic debris between them.
      if(e<125||t>=34.4&&t<55.18&&e<(t>42.68&&t<50.06?390:535))
        return crcStroma(x,y,px,crowd,label)
    }
    if(o.primary){
      const q=h2(vI,vJ,2100);
      if(q<crcDeep(c))return crcFront(x,y,px,crowd,label,basal,c,b);
      if(q<crcCentral(c,b))return crcCribriform(x,y,px,crowd,label);
      early=q<crcEarly(c)
    }
  }
  if(!o.primary){
    // Choose once per whole profile in the sheared gland field. A
    // solid area still forms cohesive nests, without the primary's buds.
    const p=crcPattern(sides[k+78],sides[k+79],o)+0.26*(h2(vI,vJ,2100)-0.5);
    if(p>0.75){
      if(crcNest(x,y,basal,true)<=0||o.host&&crcUnion<4)return crcStroma(x,y,px,crowd,label);
      gLab=label+' · poorly differentiated nest';
      return crcAnaplasia(x,y,px,0,true)
    }
    if(p>0.53)return crcCribriform(x,y,px,crowd,label,true);
    early=p<0.24
  }
  crcTubule(x,y,px,basal,crowd,label,early,o.primary)
}
function crcTubule(x,y,px,basal,crowd,label,early,primary){
  if(basal<=0)return crcStroma(x,y,px,crowd,label);
  const thickness=crcLining(x,y,early);
  if(basal>thickness){
    if(h2(vI,vJ,2025)<(early?0.11:0.54)){
      gLab=label+' · dirty necrosis';crcDebris(x,y,px)
    }else{
      gLab=label+' · gland lumen';oE+=0.041;oH+=0.025}
    return}
  gLab=early?(primary?'Adenocarcinoma':label)+' · well-formed glands':label+' · malignant glands';
  if(crcAsk){crcSays=early?1:0;return}
  const cat=stainMode==='beta-catenin';
  let H=cat?bcBlue(x,early?1:0):early?0.711:0.772,E=0.274;
  if(px<4){
    const t=det(px,1.1,4),h=crcNuclei(x,y,px,early?1:0);
    H=H*(1-t)*(1-0.35*t)+(0.087+h*(1-0.11*sstep(0.5,1.5,px)))*t;
    E=mix(E,0.38+0.11*(vnoise(x/6,y/6,2027)-0.5)-0.12*mn(1,h),t)
  }
  if(cat)bcStain(x,y,early?1:0,px,det(px,1.1,4));
  oY+=0.052*(1-det(px,1,4));oH+=cat?bcPale*H:H;oE+=E
}

function crcLining(x,y,early){
  if(gPl===1&&y>667450&&x< -53700)
    return (early?18+7*h2(vI,vJ,2023):20+9*h2(vI,vJ,2023))+15*(vnoise(x/35,y/31,2024)-0.5);
  if(early)return 18+4*h2(vI,vJ,2023);
  return 19+13*h2(vI,vJ,2023)+7*(vnoise(x/32,y/32,2024)-0.5)
}
// ----- whole nuclei -----
// Each nucleus is fitted once, at its own centre. It asks there what the
// case draws around its outline, so it is whole in every tile or absent.
// The fits are kept for the lesion on view and released with the case.
let crcHost=null,crcCache=null,crcLists=null,crcAsk=false,crcSays=-1,crcJoin=-1;
function crcEnter(o){
  crcJoin=-1;
  if(crcHost===o)return;
  crcHost=o;
  if(!crcCache){
    crcCache={};
    retainGeometry(o.path,()=>{crcHost=crcCache=crcLists=crcNat=null})
  }
  for(const key in crcCache)crcCache[key].fill(NaN);
  crcLists=[[],[],[],[],[],[],[],[]]
}
function crcSlots(key,size){return crcCache[key]||(crcCache[key]=new Float64Array(1024*size).fill(NaN))}
function crcKey(i,j){return (i&127)+((j&7)<<7)}
// 0-3 a glandular lining (see crcCells), 4 a tumor bud, 5 reactive stroma,
// 6 dirty necrosis, 7 lamina propria, 8 lymphoid tissue, 10-13 solid or cribriform tumour,
// -1 other tissue or an empty lumen.
function crcAt(x,y){
  const H=oH,E=oE,Y=oY,R=oR,K=oK,lab=gLab,org=gOrg,join=crcJoin,rim=crcUnion,o=crcHost,d=sdf(o.sh,x/1000,y/1000),
    m=oMarker,n=bcN,q=bcQ,p=bcP,a=bcA,b=bcB,e=bcAx,f=bcAy,g=bcBx,h=bcBy;
  crcAsk=true;crcSays=-1;
  if(d<o.ext)o.fn(x,y,4,d,o);
  crcAsk=false;
  oMarker=m;bcN=n;bcQ=q;bcP=p;bcA=a;bcB=b;bcAx=e;bcAy=f;bcBx=g;bcBy=h;
  oH=H;oE=E;oY=Y;oR=R;oK=K;gLab=lab;gOrg=org;crcJoin=join;crcUnion=rim;
  return crcSays
}
function crcClear(x,y,r,kind){
  for(let i=0;i<6;i++){
    const s=crcAt(x+r*cos(i*PI/3),y+r*sin(i*PI/3));
    if(s!==kind&&!(kind===5&&s===7))return false
  }
  return true
}
function crcPitch(set){return set>1?6.17:set?5.83:6.48}
function crcDepth(x,y,set){return set>1?crcLipDistance(crcHost,x,y):crcField(x,y,crcCrowd(x,y))}
// Disordered pseudostratification. Keep a nucleus centred within the
// lining and aim its long axis approximately perpendicular to the basal
// surface. Where an end would leave the lining, draw that end in.
function crcFit(F,k,i,j,set){
  const h=hi(i,j,2026),pitch=crcPitch(set),lip=set>1,early=set===1;
  let a=pitch*(i+0.5+0.79*((h&65535)/65536-0.5)),b=pitch*(j+0.5+0.79*((h>>>16)/65536-0.5));
  F[k]=i;F[k+1]=j;F[k+4]=0;
  const d=crcDepth(a,b,set);
  if(d<3.6)return;
  const l=lip?crcLipWidth:crcLining(a,b,early);
  if(d>l-4)return;
  const gx=crcDepth(a+1,b,set)-d,gy=crcDepth(a,b+1,set)-d,
    angle=atan2(gy,gx)+(lip?0.81:early?0.38:0.82)*(h2(i,j,2030)-0.5),c=cos(angle),s=sin(angle);
  let r=mx(3.3,mn((early?5.7:5.2)+1.62*h2(i,j,2031),mn(d,l-d)/(hyp(gx,gy)+0.03))),own=false;
  for(;;){
    const q=r+0.4,u=crcAt(a+q*c,b+q*s),v=crcAt(a-q*c,b-q*s);
    // The centre needs a look of its own only if either end is elsewhere.
    if(!own&&(u!==set||v!==set)&&crcAt(a,b)!==set)return;
    own=true;
    const in0=u>=0&&u<4&&!(set===2&&d>l-r-4&&crcWedge(a,b,r*c,r*s)),in1=v>=0&&v<4;
    if(in0&&in1)break;
    const e=in0?0.35:in1?-0.35:0;
    a+=e*c;b+=e*s;r-=e?0.35:0.7;
    if(r<2.9)return
  }
  F[k+2]=a;F[k+3]=b;F[k+4]=r;F[k+5]=(lip?1.99:early?1.89:2.12)+0.76*h2(i,j,2032);
  F[k+6]=c;F[k+7]=s;F[k+8]=2.09+0.92*h2(i,j,2033);F[k+9]=0.27+0.54*h2(i,j,2034);
  F[k+10]=0.5*(h2(i,j,2035)-0.5);F[k+11]=0.036*(h2(i,j,2036)-0.5);F[k+12]=h2(i,j,2037);F[k+13]=-1
}
// Where two walls of the ulcer shoulders meet, a thin wedge of stroma can
// still cross a nucleus whose ends lie in either wall. Look along its basal half.
function crcWedge(x,y,dx,dy){
  for(let i=1;i<5;i++)for(let j=-1;j<2;j++){
    const u=0.22*i,v=0.27*j;
    if(crcDepth(x+u*dx-v*dy,y+u*dy+v*dx,2)>crcLipWidth)return true
  }
  return false
}
function crcSlot(F,i,j,set){
  const k=((i&127)+((j&(F.length>14336?15:7))<<7))*14;   // (more rows in the larger store of crcWide)
  if(F[k]!==i||F[k+1]!==j)crcFit(F,k,i,j,set);
  return k
}
// Crowded nuclei overlap. Where two would nearly coincide, one gives way.
function crcStands(F,k,i,j,set){
  F[k+13]=1;
  for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++){
    if(!a&&!b)continue;
    const n=crcSlot(F,i+a,j+b,set);
    if(!F[n+4]||F[n+12]<F[k+12])continue;
    const dx=F[n+2]-F[k+2],dy=F[n+3]-F[k+3],
      u=(dx*F[k+6]+dy*F[k+7])/(F[k+4]+F[n+4]),v=(dy*F[k+6]-dx*F[k+7])/(F[k+5]+F[n+5]);
    if(u*u+v*v<0.28)return F[k+13]=0
  }
  return 1
}
// The tips of the long nuclei reach past the neighbouring cells. Gather all
// nuclei that reach a patch one cell wide on the first visit (px < 4).
function crcNear(i,j,set){
  const all=crcLists[set],k=crcKey(i,j),old=all[k];
  if(old&&old[0]===i&&old[1]===j)return old;
  const F=crcSlots(set,14),p=crcPitch(set),list=old||[];
  let count=2;
  list[0]=i;list[1]=j;
  for(let b=j-2;b<=j+2;b++)for(let a=i-2;a<=i+2;a++){
    const n=crcSlot(F,a,b,set),l=F[n+4],x=F[n+2],y=F[n+3];
    if(!l||!F[n+13]||hyp(x-mx(p*i,mn(x,p*i+p)),y-mx(p*j,mn(y,p*j+p)))>l+2)continue;
    if(F[n+13]<0&&!crcStands(F,n,a,b,set))continue;
    for(let m=2;m<12;m++)list[count++]=F[n+m]
  }
  list.length=count;
  return all[k]=list
}
// Four sets, which can share coordinates: malignant glands (0), well-formed
// glands (1), the ulcer shoulders (2) and the early polyp (3). The ends of the
// nuclei are blunt. Some taper or bend.
function crcCells(x,y,px,set){
  const p=crcPitch(set),cat=stainMode==='beta-catenin',i=floor(x/p),j=floor(y/p),N=cat?crcWide(i,j,set):crcNear(i,j,set);
  let top=0,next=0;
  for(let k=2;k<N.length;k+=10){
    const l=N[k+2],dx=x-N[k],dy=y-N[k+1],c=N[k+4],s=N[k+5];
    if(cat)bcLong(dx,dy,l,c,s);
    if(dx*dx+dy*dy>(l+px)*(l+px))continue;
    const u=dx*c+dy*s,t=u/l,w=N[k+3],
      v=(dy*c-dx*s-N[k+9]*(u*u-0.4*l*l))/(1+N[k+8]*t);
    if(abs(v)>w+px||abs(t)>1+px)continue;
    const h=nucl(u*(1-0.16*mx(0,1-t*t)),v,l,w,1,0,px,N[k+6],N[k+7]);
    if(cat)bcSeen(bcTumor(N[k],N[k+1],set,(N[k+7]-0.27)/0.54,(N[k+6]-2.09)/0.92));
    if(h>top){next=top;top=h}else if(h>next)next=h
  }
  return top+0.2*next
}
// Where a branch opens into a gland, nuclei of either wall can cross the join.
function crcNuclei(x,y,px,set){
  bcReset();
  const other=crcJoin,h=crcCells(x,y,px,set);
  return other<0?h:mx(h,crcCells(x,y,px,other))
}
// Small round nuclei: lymphocytes of the reactive stroma (kind 0) and the
// dust of dirty necrosis (1). One that an edge would cut finds another
// place in its own patch.
function crcDots(x,y,px,kind){
  const F=crcSlots(kind?'dust':'lymphocytes',7),size=kind?4.6:10.5,jit=kind?0.92:0.9,m=0.5-0.5*jit,
    a=x/size,b=y/size,q=((kind?2.48:3.22)+0.5*px)/size;
  let top=0;
  for(let j=floor(b-q+m);j<=b+q-m;j++)for(let i=floor(a-q+m);i<=a+q-m;i++){
    const k=crcKey(i,j)*7;
    if(F[k]!==i||F[k+1]!==j){
      F[k]=i;F[k+1]=j;F[k+4]=0;
      if(kind?h2(i,j,2016)<0.51:h2(i,j,2023)<0.33){
        const z=h2(i,j,kind?2015:2024),r=kind?0.65+1.83*z*z:2.8*(0.85+0.3*z),t=TAU*h2(i,j,2154);
        F[k+5]=cos(t);F[k+6]=sin(t);
        for(let n=0;n<4&&!F[k+4];n++){
          const h=hi(i,j,n?2150+n:kind?2014:2022),u=size*(i+0.5+jit*((h&65535)/65536-0.5)),v=size*(j+0.5+jit*((h>>>16)/65536-0.5));
          if(crcClear(u,v,1.08*r,kind?6:5)&&(kind||!crcHost.host||!crcThin(u,v,crcFrontier(u,v,crcHost)-3))){F[k+2]=u;F[k+3]=v;F[k+4]=r}
        }
      }
    }
    const r=F[k+4];
    if(r)top=mx(top,nucl(x-F[k+2],y-F[k+3],r,(kind?0.72:0.88)*r,F[k+5],F[k+6],px,kind?1.87:2.08,kind?0.2:0.23))
  }
  return top
}
// A fibroblast is drawn if both its ends and its flanks lie in the stroma.
function crcSpindle(i,j,x,y){
  const F=crcSlots('spindles',3),k=crcKey(i,j)*3;
  if(F[k]!==i||F[k+1]!==j){
    const c=fbC,s=fbS;
    F[k]=i;F[k+1]=j;F[k+2]=1;
    for(const [u,v] of [[6.3,0],[-6.3,0],[3,1.3],[-3,1.3],[3,-1.3],[-3,-1.3]]){
      const z=crcAt(x+u*c-v*s,y+u*s+v*c);
      if(z!==5&&z!==7)F[k+2]=0
    }
  }
  return F[k+2]
}
// Free space (µm) round the cell of the lamina propria centred at q, d, the
// coordinates that adenomaLamina uses. Find that point in the section, then
// look round it for the remodelled glands.
let crcLayQ=0,crcLayD=0;
function crcLayer(x,y){
  const o=crcHost;
  if(o.fold){
    crcLayD=1000*sdf(o.fold,x/1000,y/1000);
    crcLayQ=49335+earlyAxis(sarc(o.fold,x/1000,y/1000)*o.wall.cryptScale-49335,crcLayD,y)
  }else{
    const d=sdf(o.sh,x/1000,y/1000);
    crcLipDistance(o,x,y);
    crcLayQ=crcLipQ;crcLayD=crcEdge(x,y,d,o,crcArc(x,y,d,o))
  }
}
function crcRoom(x,y,i,j,q,d){
  const F=crcSlots('lamina',3),k=crcKey(i,j)*3;
  if(F[k]!==i||F[k+1]!==j){
    for(let n=0;n<3;n++){
      crcLayer(x,y);
      const Q=crcLayQ,D=crcLayD;
      crcLayer(x+1,y);
      const a=crcLayQ-Q,b=crcLayD-D;
      crcLayer(x,y+1);
      const c=crcLayQ-Q,e=crcLayD-D,s=1/(a*e-b*c);
      x+=s*(e*(q-Q)-c*(d-D));y+=s*(a*(d-D)-b*(q-Q))
    }
    F[k]=i;F[k+1]=j;F[k+2]=[5.2,3.3,2.6,1.6].find(r=>crcClear(x,y,1.06*r,7))||0
  }
  return F[k+2]
}

// Loss of polarity. The deep solid nests and central epithelial bridges
// have rounded pleomorphic nuclei, some vesicular with a nucleolus.
// Fit at the centre of each candidate cell. Leave a rim of cytoplasm
// against the stroma and especially around punched-out gland lumina.
function crcSolidFit(F,k,i,j,form){
  const h=hi(i,j,2101),x=9.35*(i+0.5+0.84*((h&65535)/65536-0.5)),
    y=9.35*(j+0.5+0.84*((h>>>16)/65536-0.5)),b=crcField(x,y,crcCrowd(x,y));
  F[k]=i;F[k+1]=j;F[k+2]=form;F[k+3]=x;F[k+4]=y;F[k+5]=0;
  let deep;
  if(form&1){
    const e=crcBridge(x,y,form>1);
    if(e<=5.2)return;
    deep=mn(e-5.2,-7.8-crcLumen(x,y,e))
  }else deep=crcNest(x,y,b,form>1)-5.3;
  if(deep<=0)return;
  // Draw in the few whose outline would still reach over an edge. Look at both
  // ends and flanks and, except deep inside, between them.
  const a=h2(i,j,2103)*PI,c=cos(a),s=sin(a),z=h2(i,j,2104),looks=deep>3&&!crcHost.host?4:8;
  for(let q=1;q>0.76;q-=0.08){
    const l=q*(4.5+1.52*z),w=q*(3.25+0.98*z);
    let n=0;
    for(;n<looks;n++){
      const t=n*PI/2+(n>3?PI/4:0),u=l*cos(t),v=w*sin(t);
      if(crcAt(x+u*c-v*s,y+u*s+v*c)!==10+form)break
    }
    if(n===looks){F[k+5]=q;return}
  }
}
// Separate slots for solid and cribriform profiles at each site.
function crcSolidNuclei(x,y,px,sieve,met){
  const F=crcSlots('solid',6),form=sieve+2*met,a=x/9.35,b=y/9.35;
  const cat=stainMode==='beta-catenin';
  let top=0,next=0,r=(6.02+0.5*px)/9.35;
  if(cat){bcReset();r=1.9}   // (the cells that may border on that of the point as well)
  for(let j=floor(b-r+0.08);j<=b+r-0.08;j++)for(let i=floor(a-r+0.08);i<=a+r-0.08;i++){
    const k=crcKey(i,j)*6;
    if(F[k]!==i||F[k+1]!==j||F[k+2]!==form)crcSolidFit(F,k,i,j,form);
    const q=F[k+5],dx=x-F[k+3],dy=y-F[k+4];
    if(q&&cat)bcRound(dx,dy);
    if(!q||dx*dx+dy*dy>(6.02+px)*(6.02+px))continue;
    const h=crcAtypia(i,j,dx,dy,px,q);
    if(cat)bcSeen(bcTumor(F[k+3],F[k+4],4,h2(i,j,2172),h2(i,j,2173)));
    if(h>top){next=top;top=h}else if(h>next)next=h
  }
  return top+0.2*next
}
function crcAnaplasia(x,y,px,sieve,met=false){
  if(crcAsk){crcSays=10+sieve+2*met;return}
  const cat=stainMode==='beta-catenin';
  let H=cat?bcBlue(x,4):met&&!sieve?0.601:0.565,E=0.304;
  const w=det(px,1.1,4);
  if(w){
    const h=crcSolidNuclei(x,y,px,sieve,met);
    H=mix(H,0.102+h*(1-0.11*sstep(0.5,1.5,px)),w)-0.15*w*(1-w);
    E=mix(E,0.377+0.18*(vnoise(x/5,y/5,2102)-0.5)-0.082*mn(1,h),w)
  }
  if(cat)bcStain(x,y,4,px,w);
  oH+=cat?bcPale*H:H;oE+=E;oY+=0.03*(1-w)
}
function crcAtypia(i,j,dx,dy,px,q=1){
  const a=h2(i,j,2103)*PI,z=h2(i,j,2104);
  return nucl(dx,dy,q*(4.5+1.52*z),q*(3.25+0.98*z),cos(a),sin(a),px,1.9+0.68*h2(i,j,2105),0.32+0.62*z)
}
// Confluent glands. Where the intervening stroma disappears, epithelial
// bridges separate several punched-out lumina within a single contour.
function crcBridge(x,y,met){
  return vBS-6+(met?20:24*sstep(0.54,0.95,crcCentral(x,y)))*sstep(0.3,0.75,vnoise(x/160,y/160,2106))
}
function crcLumen(x,y,edge){
  voro(x+11*sin(y/21)+19*sin(x/58),y+11*sin(x/27)+20*sin(y/77),61,0.92,2107);
  const r=mn(cellInr(vI,vJ,61,0.92,2107)-3,
    6+17*h2(vI,vJ,2108)+10*(vnoise(x/16,y/16,2115)-0.5));
  return sMin(r-vF,edge-18,10)
}
function crcCribriform(x,y,px,crowd,label,met=false){
  let edge=crcBridge(x,y,met);
  if(crcHost.host)edge=mn(edge,crcUnion-4);
  if(edge<=0)return crcStroma(x,y,px,crowd,label);
  const lumen=crcLumen(x,y,edge);
  if(lumen>0){
    const t=h2(vI,vJ,2109);
    if(t<0.31){crcDebris(x,y,px);gLab=label+' · dirty necrosis'}
    else{
      oH+=0.026;
      oE+=t<0.75?0.146+0.179*vnoise(x/11,y/11,2116):0.039;
      gLab=label+' · cribriform lumen'
    }
    return
  }
  gLab=label+' · cribriform growth';
  crcAnaplasia(x,y,px,1,met)
}
// A bud is one cell or a cluster of up to four, separate from formed
// glands. Count individual cells, so even the smallest have cytoplasm.
function crcBud(x,y,px,cx,cy,id){
  const count=1+floor(4*h2(id,0,2110)),angle=TAU*h2(id,0,2111),
    r=count===1?0:count===2?5.3:count===3?6:7;
  const w=det(px,1,4);
  let best=1e3,h=0;
  bcReset();
  for(let i=0;i<count;i++){
    const a=angle+TAU*i/count,
      u=x-cx-r*cos(a),v=y-cy-r*sin(a),d=u*u+v*v;
    best=mn(best,d);bcRound(u,v);
    if(w&&!crcAsk&&d<54){h=mx(h,crcAtypia(id,i,u,v,px));bcSeen(0.86+0.14*h2(id,i,2172))}
  }
  if(best>54)return false;
  if(crcAsk){crcSays=4;return true}
  gLab='Invasive adenocarcinoma · tumor bud';
  const cat=stainMode==='beta-catenin';
  if(cat)bcStain(x,y,5,px,w);
  oH+=(cat?bcPale:1)*mix(cat?bcBlue(x,5):0.442,0.084+h,w);
  oE+=0.34;
  return true
}
function crcNest(x,y,basal,met=false){
  const z=vnoise(x/40,y/40,2114)-0.5;
  if(!met)return mn(vBS-8,basal-10+37*z);
  // Broader, cohesive islands. Vary the width of the septa and leave
  // narrow cords where stroma indents a cluster of solid nests.
  const growth=vnoise(x/210,y/210,2119)-0.5;
  return mn(vBS-5+9*z+12*growth,basal+2+46*z+17*growth+19*(h2(vI,vJ,2120)-0.5))
}
function crcFront(x,y,px,crowd,label,basal,cx,cy){
  if(h2(vI,vJ,2112)<0.42){
    if(crcBud(x,y,px,cx,cy,hi(vI,vJ,2113)))return
  }else if(crcNest(x,y,basal)>0){
    gLab=label+' · poorly differentiated nest';
    crcAnaplasia(x,y,px,0);return
  }
  crcStroma(x,y,px,crowd,label)
}
