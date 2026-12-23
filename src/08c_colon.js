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
    const name='Middle colic lymph node',s=sin(ang),c=cos(ang);
    NEW(add(name,EL(tx,ty,u,v,ang,0.65),0.31,crcMass,{path:'colon',rough:90,pattern}));
    NEW(add(name,EL(x,y,a,b,ang,1.7),0,lymphNode,{hil:[x+b*s,y-b*c,-s,c]}))}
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
  // Follow two mouths through the transition. Their irregular tips
  // project beyond the adenomatous rim into the reactive stroma.
  if(abs(v)<179&&depth<700&&earlyFork(x,y,v,depth,px,label))return;
  if(g<floor){
    const rim=earlyRim(v,h);
    if(depth<rim){
      const q=v*(2136/2145);
      adenomaGlands(x,y,px,depth,q,rim,earlyWarp(q,v),v<0?-2136:2136,v)
    }else if(!earlyProfiles(x,y,px,o)){
      adenomaLamina(x,y,px,v,depth,rim,0,null,v)
    }
    if(gLab==='Tubular adenoma · lamina propria'&&a<1090&&g>floor-196)
      crcBasalStroma(x,y,px,g-floor,sstep(1090,665,a));
    gLab='Adenocarcinoma · residual adenoma';return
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
    crcCentre();
    const cy=crcCY,bx=crcCX,
      t=sarc(sh,bx/1000,cy/1000)*o.wall.cryptScale-49335,b=sdf(sh,bx/1000,cy/1000)*1000,
      s=earlyAxis(t,b,cy);
    if(earlyFront(t,b)>94&&b>mx(earlyFloor(s-75),earlyFloor(s+75))+84&&
       (abs(s)>236||b+earlyRise(s)>earlyTip(s)+110)&&
       h2(vI,vJ,2121)>0.03+0.31*sstep(280,980,b)){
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
function earlyWarp(q,v){return sstep(178,306,abs(q))*sstep(0,245,2145-abs(v))}
function earlyRoom(v,g){
  const h=earlyRise(v),d=g+h,rim=earlyRim(v,h),q=v*(2136/2145);
  if(abs(v)>=2145)return cryptRoom(49335+v,g,520,true);
  const room=earlyFloor(v)-g;
  if(d>=rim)return room;
  const tube=adenomaTube(mix(q,adenomaQ(q,d),earlyWarp(q,v)),d,rim);
  return mn(room,sMin(tube,d,24)-26)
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
// Short, branching glands at the apex. Each branch has a blind end
// and its own curved basal row. Only their common neck opens on the
// surface. Keep the epithelium continuous through the fork.
function earlyTip(q){return q<0?522:614}
function earlyFork(x,y,v,d,px,label){
  const q=v*(2136/2145);
  if(abs(q)>=178)return false;
  const side=q<0?-1:1,end=earlyTip(q),t=d/end,
    split=sstep(0.29,0.61,t),axis=abs(q)-89+9*sin(d/64+side)-5*cos(d/47),
    b=axis>0?1:-1,stop=end-(b*side>0?81:0),
    u=axis-b*36*split+split*(9*sin(d/33+side)+5*cos(d/17+b)),
    r=15+5*sin(t*10+side)+4*sstep(0.45,0.98,t)+4*sin(d/27)*split,
    dist=hyp(u,mx(0,d-stop))-r,wall=sMin(d,dist,13),
    invasive=d>=earlyRim(v,0);
  if(wall<0){oH+=0.026;oE+=0.029}
  else if(wall<26){
    const arc=d<dist?q:cryptQ(d,u,side*2+b,stop,-6);
    adenomaCells(arc,wall,px,d<dist?509:side*7+b)
  }else{
    if(invasive)return false;
    oH+=0.027;oE+=0.34+0.11*secDetail*speck(x*0.18,y*0.27);
    cellsN(x,y,px,9.9,0.58,2.56,2.22,0.24,2124)
  }
  gLab=invasive?label+(wall<0?' · gland lumen':' · well-formed glands'):
    'Adenocarcinoma · residual adenoma';
  return true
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
  oH=mix(H,oH,w);oE=mix(E,oE,w);oY=mix(Y,oY,w);oR=R*(1-w)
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
  oH=mix(H,oH,w);oE=mix(E,oE,w);oY=mix(Y0,oY,w);oR=R*(1-w);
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
  oH=mix(H,oH,w);oE=mix(E,oE,w);oY=mix(Y,oY,w);oR*=1-w;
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
  [448,39922,514],[461,41039,584],[595,52959,506]
];
function crcBranch(x,y,px,u,depth,o){
  for(let j=0;j<crcBranches.length;j++){
    const p=crcBranches[j],k=p[0],du=u-p[1];
    if(abs(du)>245||depth>p[2]+50)continue;
    const q=adenomaQ(u,depth);
    // Start with the width, position and cell count of the actual
    // parent tube. Continue its flanks instead of closing the base.
    const centre=(k+0.5)*89,edge=adenomaTube(centre,310,440),
      end=adenomaEnd,w=sstep(mx(310,end-30),p[2]-16,depth),
      dx=mix(q-centre+adenomaOffset,du,w)+52*w*(1-w)*sin(depth/38+k),
      r=mix(abs(adenomaOffset)-edge,16+4*sin(depth/28+k)+9*(vnoise(x/38,y/38,2124)-0.5),w),
      d=hyp(dx,mx(0,depth-p[2]))-r;
    const arc=(dx>0?1:-1)*(end-depth+10*PI)+k*977.3;
    return crcBranchWall(x,y,px,u,depth,o,d,26-5*sstep(355,525,depth),arc,k)
  }
  return false
}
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
function crcObliqueGland(x,y,px){
  for(let j=0;j<crcOblique.length;j++){
    const p=crcOblique[j],u=x-p[0],v=y-p[1];
    if(abs(u)>212||abs(v)>250)continue;
    const a=p[2]-p[0],b=p[3]-p[1],l=hyp(a,b),d=(u*a+v*b)/l;
    if(d< -54||d>l+54)continue;
    const t=c01(d/l),z=d/25+j*7,dx=(u*b-v*a)/l-4*t*(1-t)*p[4]+4*sin(z),
      radius=15+5*sin(z*1.33)+12*(vnoise(x/31,y/26,2134)-0.5),
      wall=hyp(dx,mx(0,mx(-d,d-l)))-radius,
      width=22+7*(vnoise(x/32,y/39,2135)-0.5);
    if(wall>=width)continue;
    if(wall<0){
      oH+=0.025;oE+=0.041;gLab='Invasive adenocarcinoma · gland lumen'
    }else{
      adenomaLength=l;adenomaEnd=l;adenomaOffset=dx;
      adenomaCells(adenomaArc(d),26*wall/width,px,p[0]);
      gLab='Adenocarcinoma · well-formed glands'
    }
    return true
  }
  return false
}
function crcBranchWall(x,y,px,u,depth,o,best,width,arc,id){
  if(best>=width)return false;
  // Round the mouths into the existing gland, keeping its own nuclei
  // where the receiving wall is nearer. Match crcGland's centre test.
  if(depth>=440){
    const basal=crcField(x,y,crcCrowd(x,y));
    if(basal>0){
      crcCentre();
      const b=crcCY,c=crcCX,
        d=sdf(o.sh,c/1000,b/1000);
      if(crcEdge(c,b,d,o,crcArc(c,b,d,o))>=535){
        const edge=crcLining(x,y,h2(vI,vJ,2100)<crcEarly(c))-basal;
        if(edge<0)return false;
        best=sMin(best,edge,18);
        if(best>=0&&best+3>=edge)return false
      }
    }
  }
  if(best<0){
    oH+=0.025;oE+=0.041;gLab='Invasive adenocarcinoma · gland lumen';return true
  }
  arc+=sstep(320,470,depth)*(0.21*best*sin(depth/23+id)+2.5*speck(u/21,depth/20));
  adenomaCells(arc,26*best/width,px,id);
  gLab=depth<420?'Adenocarcinoma · residual adenoma':'Adenocarcinoma · well-formed glands';
  return true
}
function crcMass(x,y,px,d,o){
  const t=crcArc(x,y,d,o),depth=d< -0.8?800:crcEdge(x,y,d,o,t);
  if(o.primary&&depth<620&&(t>33.1&&t<36.2||t>53.92&&t<56.48)){
    const r=crcShoulder(x,y,px,o,t,depth);
    if(r)return r>0
  }
  if(o.primary&&depth> -172&&depth<36&&!crcLip(t)&&crcReaction(x,y,px,o,depth,false))return;
  if(depth<0)return false;
  if(depth>310&&depth<770&&px<32&&crcLip(t)){
    if(depth<640&&crcBranch(x,y,px,1000*t,depth,o))return;
    if(depth>=407&&crcObliqueGland(x,y,px))return
  }
  if(o.primary&&depth<440&&t>35.6&&t<54.468){
    const u=1000*t,rim=mx(42542-u,u-50196);
    if(rim>0){
      // Shorten the terminal crypts and let the reactive tissue rise
      // between them. Dampen lateral distortion at both ends of the lip.
      const border=rim<300?(t<45?42542:50196):(t<45?35600:54468),
        length=440-86*sstep(325,15,rim);
      if(depth<length){
        adenomaGlands(x,y,px,depth,u,length,sstep(0,rim<300?295:173,abs(u-border)),border);
        if(gLab==='Tubular adenoma · lamina propria')
          crcBasalStroma(x,y,px,mx(depth-length,-1.55*rim),1);
        gLab='Adenocarcinoma · residual adenoma';
        if(rim<29&&depth<80)crcUlcer(x,y,px,depth,rim);
        return
      }
    }else if(depth<232&&crcUlcer(x,y,px,depth,rim))return
  }
  if(o.centre&&hyp(x+92700,y-578500)<1900+1450*(vnoise(x/1640,y/1640,2005)-0.5)+380*(vnoise(x/350,y/350,2006)-0.5)){
    crcDebris(x,y,px);
    gLab='Metastatic adenocarcinoma · central necrosis';return}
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
  oH=mix(H,oH,detail)-0.05*detail*(1-detail);
  oE=mix(E,oE,detail);
  oY=mix(0.022,oY,detail)
}
// Dirty necrosis in dilated lumina. Fibrinous pink debris, clumps of
// karyorrhectic dust and occasional outlines of larger dying cells.
function crcDebris(x,y,px){
  const z=sstep(0.5,2.9,px);
  let H=0.185-0.032*z,E=0.421-0.038*z;
  if(px<12){
    const w=det(px,1,12);
    voro(x,y,10,0.97,2010);
    E+=w*(0.27*(h2(vI,vJ,2011)-0.5)+0.38*(vnoise(x/3,y/3,2012)-0.5)+
      0.19*(vnoise(x/12,y/12,2040)-0.5));
    H+=w*0.18*(vnoise(x/8,y/8,2013)-0.5);
    if(px<3){
      const t=det(px,0.5,3);
      voro(x,y,4.6,0.92,2014);
      const h=h2(vI,vJ,2015),r=0.65+1.83*h*h;
      H+=t*((h2(vI,vJ,2016)<0.51?nucl(vDx,vDy,r,r*0.72,1,0,px,1.87,0.2):0)-0.123)
    }
  }
  oH+=H;oE+=E;oY+=0.011*z
}
// Two reversible shears bend and elongate neighbouring glands together.
// At the advancing edge keep a gland only where its own centre lies in
// the lesion. Leave a cuff of reactive stroma between it and the host.
function crcShear(z,k){return 48*sin(z/116+k)+24*(vnoise(z/89,1,k)-0.5)}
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
  const a=x+crcShear(y,2017),b=y+crcShear(a,2018),
    primary=gPl===1&&b>667450&&a< -53700,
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
  const z=1-det(px,0.7,3.8);
  fibro(x,y,px,(0.41+0.17*(1-crowd))*(1-0.038*z),2021);
  cellsN(x,y,px,10.5,0.33,2.8,2.08,0.23,2022);
  oH*=1-0.23*z;oY+=0.008*z;
  gLab=label+' · desmoplasia'
}
function crcGland(x,y,px,o,depth,label,crowd){
  const basal=crcField(x,y,crowd),k=(2019&15)*80;
  let early=false;
  if(o.primary||depth<410){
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
      if(crcNest(x,y,basal,true)<=0)return crcStroma(x,y,px,crowd,label);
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
  let H=early?0.711:0.772,E=0.274;
  if(px<4){
    const t=det(px,1.1,4),h=crcCells(x,y,px,early);
    H=H*(1-t)*(1-0.35*t)+(0.087+h*(1-0.11*sstep(0.5,1.5,px)))*t;
    E=mix(E,0.38+0.11*(vnoise(x/6,y/6,2027)-0.5)-0.12*mn(1,h),t)
  }
  oY+=0.052*(1-det(px,1,4));oH+=H;oE+=E
}

function crcLining(x,y,early){
  if(gPl===1&&y>667450&&x< -53700)
    return (early?18+7*h2(vI,vJ,2023):20+9*h2(vI,vJ,2023))+15*(vnoise(x/35,y/31,2024)-0.5);
  if(early)return 18+4*h2(vI,vJ,2023);
  return 19+13*h2(vI,vJ,2023)+7*(vnoise(x/32,y/32,2024)-0.5)
}
// Disordered pseudostratification. Keep a nucleus centred within the
// lining and aim its long axis approximately perpendicular to the basal
// surface. Cache the fit at the cell's own centre (independent of zoom).
let crcFits=null;
function crcNucleus(px,i,j,dx,dy,early){
  const F=crcFits;
  const k=(((i+j*29)&255)+(early?256:0))*8;
  if(F[k]!==i||F[k+1]!==j){
    F[k]=i;F[k+1]=j;F[k+2]=0;
    const h=hi(i,j,2026),pitch=early?5.83:6.48,a=pitch*(i+0.5+0.79*((h&65535)/65536-0.5)),
      b=pitch*(j+0.5+0.79*((h>>>16)/65536-0.5)),c=crcCrowd(a,b),d=crcField(a,b,c);
    if(d<3.6)return 0;
    const l=crcLining(a,b,early);
    if(d>l-4)return 0;
    const gx=crcField(a+1,b,c)-d,gy=crcField(a,b+1,c)-d,
      angle=atan2(gy,gx)+(early?0.38:0.82)*(h2(i,j,2030)-0.5),
      length=mn((early?5.7:5.2)+1.62*h2(i,j,2031),mn(d,l-d)/(hyp(gx,gy)+0.03));
    F[k+2]=mx(3.3,length);F[k+3]=(early?1.89:2.12)+0.76*h2(i,j,2032);
    F[k+4]=cos(angle);F[k+5]=sin(angle);
    F[k+6]=2.09+0.92*h2(i,j,2033);F[k+7]=0.27+0.54*h2(i,j,2034)
  }
  return F[k+2]?nucl(dx,dy,F[k+2],F[k+3],F[k+4],F[k+5],px,F[k+6],F[k+7]):0
}
function crcCells(x,y,px,early){
  if(!crcFits)crcFits=new Float64Array(512*8).fill(NaN);
  voro2(x,y,early?5.83:6.48,0.79,2026);
  const h=crcNucleus(px,vI,vJ,vDx,vDy,early);
  return vF2<6.8+px?mx(h,crcNucleus(px,wI,wJ,wDx,wDy,early)):h
}

// Loss of polarity. The deep solid nests and central epithelial bridges
// have rounded pleomorphic nuclei, some vesicular with a nucleolus.
// Fit at the centre of each candidate cell. Leave a rim of cytoplasm
// against the stroma and especially around punched-out gland lumina.
let crcSolidFits=null;
function crcSolidNucleus(i,j,dx,dy,px,sieve,met){
  // Cache separately for solid and cribriform profiles at each site.
  const F=crcSolidFits,k=((i+29*j)&255)*4,form=sieve+2*met;
  if(F[k]!==i||F[k+1]!==j||F[k+2]!==form){
    const h=hi(i,j,2101),x=9.35*(i+0.5+0.84*((h&65535)/65536-0.5)),
      y=9.35*(j+0.5+0.84*((h>>>16)/65536-0.5)),b=crcField(x,y,crcCrowd(x,y));
    F[k]=i;F[k+1]=j;F[k+2]=form;
    if(sieve){
      const e=crcBridge(x,y,met);
      F[k+3]=e>5.2&&crcLumen(x,y,e)< -7.8
    }else F[k+3]=crcNest(x,y,b,met)>5.3
  }
  return F[k+3]?crcAtypia(i,j,dx,dy,px):0
}
function crcAnaplasia(x,y,px,sieve,met=false){
  let H=met&&!sieve?0.601:0.565,E=0.304;
  const w=det(px,1.1,4);
  if(w){
    if(!crcSolidFits)crcSolidFits=new Float64Array(256*4).fill(NaN);
    voro2(x,y,9.35,0.84,2101);
    const second=vF2<6+px,n=crcSolidNucleus(vI,vJ,vDx,vDy,px,sieve,met),
      h=second?mx(n,crcSolidNucleus(wI,wJ,wDx,wDy,px,sieve,met)):n;
    H=mix(H,0.102+h*(1-0.11*sstep(0.5,1.5,px)),w)-0.15*w*(1-w);
    E=mix(E,0.377+0.18*(vnoise(x/5,y/5,2102)-0.5)-0.082*mn(1,h),w)
  }
  oH+=H;oE+=E;oY+=0.03*(1-w)
}
function crcAtypia(i,j,dx,dy,px){
  const a=h2(i,j,2103)*PI,z=h2(i,j,2104);
  return nucl(dx,dy,4.5+1.52*z,3.25+0.98*z,cos(a),sin(a),px,1.9+0.68*h2(i,j,2105),0.32+0.62*z)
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
  const edge=crcBridge(x,y,met);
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
  let best=1e3,dx=0,dy=0,idx=0;
  for(let i=0;i<count;i++){
    const a=angle+TAU*i/count,
      u=x-cx-r*cos(a),v=y-cy-r*sin(a),d=u*u+v*v;
    if(d<best){dx=u;dy=v;idx=i;best=d}
  }
  if(best>54)return false;
  gLab='Invasive adenocarcinoma · tumour bud';
  const w=det(px,1,4);
  oH+=mix(0.442,w?0.084+crcAtypia(id,idx,dx,dy,px):0,w);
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
