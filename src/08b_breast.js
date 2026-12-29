// Invasive ductal carcinoma, that is, invasive breast carcinoma of no special
// type, in three versions at one site in the right breast:
//   kind 0  hormone receptor positive: angular tubules and small nests in dense
//           collagen, moderate nuclei, a spiculated outline
//   kind 1  HER2 positive: larger nests of big polygonal cells with abundant pink
//           cytoplasm and distinct borders, extensive high-grade in situ disease
//   kind 2  triple negative: solid sheets with a pushing border, map-like
//           necrosis, many mitoses and a dense lymphoid infiltrate
// Mean nuclear and cell areas follow the measurements of Atallah et al. (Cancer
// Medicine 2025). App 1 is the breast's sagittal outline. The in situ ducts take
// the place of a native lobule above the mass. All coordinates within each
// tissue are in um. The lobular carcinoma is in 08brca_lobular.js, the immunostains
// and the probes of all four tumors are in 08brca_stain.js.
const IDC_LABEL='Invasive ductal carcinoma',DCIS_LABEL='Ductal carcinoma in situ',IDC_NODE='Metastatic breast carcinoma';
function idcBreast(){
  // Index each primary by a box. Its outline is traced when a tile first needs it.
  const box=(a,b,c,d)=>mkShape([a,b,c,b,c,d,a,d],2,1),bed=EL(-97.964,399.472,1.62,1.46,0.3,0.6),
    main=box(-110.6,395.5,-83.6,421.5);
  for(const [path,kind] of [['idc',0],['idc-her2',1],['lfs',1],['idc-tnbc',2]]){
    const extra={path,kind,sex:0,app:1,node:false,tcl:idcPrepare};
    if(kind<2)NEW(add('Breast',bed,0,idcDucts,{path,kind,sex:0,app:1}));
    NEW(add('Breast',main,0,kind<2?idcMass:tnMass,extra))
  }
  ilcRegister()
}
function idcOutline(kind){
  // Dense scar at the center, tapering bands of collagen and small groups of tumor
  // at the tips.
  const P=kind===0?[[-103.7,409.4],[-105.8,408.7],[-102.8,408.3],[-102.2,407.5],
    [-103.4,405.8],[-105.7,404.3],[-102.2,405.2],[-101.3,406],[-100.8,404.6],[-102.5,401.1],[-99.5,404.2],
    [-98.8,403.4],[-98.7,402.8],[-97.95,403.1],[-96.7,404.2],[-95.9,403.4],
    [-95.5,401.2],[-96.2,399.1],[-94.6,400.9],[-94.1,403.3],[-93.7,404.7],[-92.9,404.4],[-92.1,404.9],
    [-91.9,406.4],[-90,406.72],[-88.6,405.93],[-89.3,407.64],[-89.66,408.71],
    [-88.6,409.13],[-85.5,408.8],[-88.7,410.11],[-90.1,410.8],[-89.3,412.5],
    [-88.5,414],[-89.1,416.5],[-90.4,413.2],[-91.2,413.7],[-91.3,414.9],[-92.4,414.8],
    [-94.4,415.8],[-93.3,416.4],[-95.2,416.9],[-96.8,417.2],[-98,417.75],
    [-98.1,419.5],[-99.2,416.7],[-99,414.9],[-100.9,415.9],[-104.9,420.3],
    [-102.5,415.2],[-102.7,413.5],[-104.3,413.8],[-106.9,413.8],[-108.3,415.4],[-106.1,412.8],[-104.4,412.5],
    [-104.3,411.1],[-109.5,410.8]]:
    // Angular, with short broad projections.
    kind===1?[[-104.7,409.3],[-105.7,407.4],[-104.2,405.9],[-105.1,403.9],[-102.6,403.6],
    [-101.2,402.2],[-99.7,403.1],[-98.5,401.7],[-96.4,402.3],[-95.1,400.7],[-93.7,402.6],[-91.6,402.8],
    [-91.3,404.9],[-89.2,405.7],[-90.3,408],[-88.4,409.7],[-89.9,411.6],[-89.2,413.8],[-91.9,414.4],
    [-92.8,416.7],[-94.4,416.2],[-95.4,418.1],[-97,416.7],[-98.8,416.4],[-101.4,417.6],[-102.1,415],[-104.7,414.6],
    [-104.2,412],[-106.2,410.9]]:
    // Rounded, with shallow bosses.
    [[-104.4,410],[-104.7,407.9],[-103.7,406],[-102.2,405.2],[-101.5,403.7],[-99.6,402.4],[-97.4,402.3],
    [-95.8,403.1],[-94.1,402.6],[-92.1,403.4],[-91.1,405.2],[-91,407.1],[-89.8,408.7],[-89.7,410.9],[-90.8,412.7],
    [-92.2,413.6],[-92.9,415.4],[-94.9,416.6],[-97.1,416.5],[-98.6,415.8],[-100.4,416.4],[-102.3,415.4],[-103.1,413.7],[-104,412]];
  return mkShape(crSpline(P,true,0.28),kind===2?4.2:2.2,0.082)
}
function idcPrepare(o){
  if(o.contour)return;
  retainFields(o,'contour');o.contour=idcOutline(o.kind)
}
function idcAxilla(){
  // Match the long axis of the right axillary node. Keep its capsule,
  // hilum and a rim of lymphoid tissue, including the far cortex.
  const P=[[-152.9,396.78],[-152.2,395.91],[-150.85,395.78],[-149.57,396.21],
    [-148.79,396.36],[-147.59,397.51],[-146.93,398.84],[-147.01,399.77],
    [-147.73,400.03],[-148.75,399.7],[-149.6,400.12],[-150.55,399.3],
    [-151.78,398.99],[-151.97,398.17],[-152.97,397.7]],sh=mkShape(crSpline(P,true,0.17),1.42,0.05);
  for(const [path,kind] of [['idc',0],['idc-her2',1],['idc-tnbc',2],['ilc',3]])
    NEW(add('Axillary lymph node',sh,0.26,kind===3?ilcNode:idcMass,{path,kind,sex:0,node:true,contour:sh}))
}
// How far inside the uneven front a point lies.
function idcDepth(x,y,o){
  const d=sdf(o.contour,x/1000,y/1000);
  if(o.node)return -1000*d+164*(vnoise(x/644,y/644,2311)-0.5)+87*(vnoise(x/158,y/158,2312)-0.5);
  if(o.kind===2)return -1000*d+250*(vnoise(x/1500,y/1500,2311)-0.5)+58*(vnoise(x/330,y/330,2312)-0.5);
  return -1000*d+528*(vnoise(x/644,y/644,2311)-0.5)+193*(vnoise(x/158,y/158,2312)-0.5)
}
// The spiculated tumor of this case, for a lobule that its front has reached.
let idcNow=null,idcNowAge=-1;
function idcFront(){
  if(idcNowAge!==cellAge){
    idcNowAge=cellAge;idcNow=null;
    if(!gSex)for(const id of ['idc','idc-her2','lfs'])if(pathOn(id)){idcNow=PL[1].lesions.get(id).find(l=>l.o.fn===idcMass).o;idcPrepare(idcNow)}
  }
  return idcNow
}
function idcOutside(x,y){return idcFront()?-idcDepth(x,y,idcNow):1e9}   // um outside it, very far where there is none
// Does the acinus (i,j) with its middle at a point stand clear of the front? If not it is gone.
function idcSpares(x,y,i,j){return !idcFront()||unitOnce(i,j,23974,x,y,idcSparesAt)>0}
function idcSparesAt(x,y,i,j){
  const r=brAcRadius(i,j)+9;
  for(let n=0;n<12;n++)if(idcDepth(x+r*cos(n*PI/6),y+r*sin(n*PI/6),idcNow)>0)return 0;
  return 1
}
// The same smooth field sets the front of invasion in the desmoplastic
// stroma and the positions of adipocytes trapped along its outer edge.
function idcMargin(x,y,depth){
  return mn(depth,depth-1210*(vnoise(x/300,y/300,2313)-0.51))
}
// A thin cuff of lymphoid tissue separates the deposit in a node from the sinus: um inside its uneven edge.
function idcRim(x,y,depth){return depth-25-38*vnoise(x/52,y/52,2315)}
function idcMass(x,y,px,d,o){
  const node=o.node,depth=idcDepth(x,y,o);
  if(depth< -231)return false;
  // Decide at the fat cell centre. Leave whole adipocytes caught inside
  // the spicules, both individually and in groups, where the breast had
  // fat. It is allowed right up to the outer margin.
  // Elsewhere the front is a smooth line.
  if(!node&&depth<1350){   // (no fat is trapped deeper than about 750 um)
    if(px<CELL_PX)cellEdge=true;
    fatSeed(x,y);buUnit(fcX,fcY);
    if(brFat(fcX,fcY,buK,buR,buX,buY)){
      const e=idcDepth(fcX,fcY,o);
      if(e<0)return false;
      if(idcMargin(fcX,fcY,e)<111*(h2(fcI,fcJ,2314)-0.42)){gLab='Adipose tissue';fat(x,y,px);return}
    }else if(depth<0)return false
  }else if(depth<0)return false;
  if(node){
    const rim=idcRim(x,y,depth);
    if(px<CELL_PX&&abs(rim)<(rim<0?38:22))cellEdge=true;
    if(rim<0)return false}
  idcTumor(x,y,px,o,depth)
}
// The invasive tumor itself, with a mean tone from far off. Fits to area means of
// transmitted light, binned by local cell density. A node has a more cellular
// stromal background.
const IDC_FAR=[[0.115,0.106,0.522,-0.214,0.071,0.013],[0.125,0.139,0.508,-0.098,0.02,0.013],[0.27,0.17,0.35,-0.03,0,0.02]];
function idcTumor(x,y,px,o,depth){
  const label=o.node?IDC_NODE:IDC_LABEL,den=idcCrowd(x,y,o),w=det(px,14,82);
  if(w){idcDetail(x,y,px,o,label,depth,den);if(w===1)return}else gLab=label;
  const F=IDC_FAR[o.kind],dead=o.kind===2?aa(tnNecrosis(x,y,depth,o),px):0;
  if(dead>0.5)gLab=label+' · geographic necrosis';
  oH=mix(mix(F[0]+F[1]*den+(o.node?0.02:0),IDC_DEAD[0],dead),oH,w)-0.034*w*(1-w)*(1-dead);
  oE=mix(mix(F[2]+F[3]*den+F[4]*den*den,IDC_DEAD[1],dead),oE,w);
  oY=mix(F[5]+0.006*den,oY,w);
  if(brsMode)idcMarkFar(o,den,1-dead,w)
}
function idcCrowd(x,y,o){
  const scar=o.node||o.kind===2?0:sstep(4490,680,hyp(x+97400,y-409400));
  return c01((o.node?0.71:o.kind?0.62:0.44)+1.11*(vnoise(x/1030,y/1030,2316)-0.5)+
    0.61*(vnoise(x/314,y/314,2317)-0.5)-(o.kind?0.42:0.61)*scar)
}

// ----- architecture -----
// um inside the epithelium. Shear twice so that neighbours bend together. The unit
// just found stays in vI, vJ, vDx, vDy and the slot of its sides. idcWall is the
// depth at which the lumen begins, idcTubule and idcCord tell the kind of unit.
let idcWall=0,idcTubule=0,idcCord=0,idcTop=0;
// What kind of unit it is, and how far from its neighbors, is one answer for all of it.
function idcUnitCrowd(x,y,o){idcUnitHost=o;return unitOnce(vI,vJ,o.node?23971:23970,x,y,idcCrowdAt)}
let idcUnitHost=null;
function idcCrowdAt(x,y){return idcCrowd(x,y,idcUnitHost)}
// Neighboring units bend together. (idcU,idcV): the place on the lattice of units that belongs to a point.
let idcU=0,idcV=0;
function idcShear(x,y,kind){
  if(kind){
    const u=x+64*sin(y/151)+46*(vnoise(x/131,y/146,2318)-0.5);
    idcU=0.95*u;idcV=1.09*(y+54*sin(u/127)+31*(vnoise(u/83,y/79,2319)-0.5))
  }else{
    const u=x+47*sin(y/97)+36*(vnoise(x/86,y/105,2318)-0.5);
    idcU=0.86*u;idcV=1.1*(y+42*sin(u/78)+23*(vnoise(u/64,y/60,2319)-0.5))}
}
// The other way: the point (idcMX,idcMY) that belongs to a place on the lattice.
let idcMX=0,idcMY=0;
function idcUnshear(U,V,kind){
  const p=kind?0.95:0.86,q=kind?1.09:1.1;let x=U/p,y=V/q;
  for(let n=0;n<14;n++){idcShear(x,y,kind);x-=0.8*(idcU-U)/p;y-=0.8*(idcV-V)/q}
  idcMX=x;idcMY=y
}
// How far the nests may reach at a point near the front, in the terms of idcField. A unit whose middle lies too far out has none.
function idcReach(x,y,depth,o){return 0.31*((o.node?depth-60:idcMargin(x,y,depth))-112)}
function idcFrontAt(U,V){idcUnshear(U,V,idcUnitHost.kind);return idcReach(idcMX,idcMY,idcDepth(idcMX,idcMY,idcUnitHost),idcUnitHost)}
function idcUnitRoom(){const k=(2320&15)*80;let m=1e9;for(let p=k+8;p<k+32;p+=3)m=mn(m,sides[p]);return m}   // the inradius of that unit
function idcField(x,y,o){
  idcCord=0;idcTubule=0;idcWall=1e5;idcTop=0;let e=0;   // idcTop: about how deep the unit is at its middle
  if(o.kind===2){
    e=tnField(x,y);
    // The sheets end at the smooth border of the mass, which runs more than 500 um outside this ellipse.
    if(!o.node&&tnOut(x,y)>0.8)e=mn(e,idcDepth(x,y,o))
  }else if(o.kind===1){
    // Nests of all sizes between thin septa, with a broader band here and there.
    idcShear(x,y,1);unitBorder(idcU,idcV,188,0.94,2320,43,1);
    const k=(2320&15)*80,cx=sides[k+78]/0.95,cy=sides[k+79]/1.09,den=idcUnitCrowd(cx,cy,o),
      gap=5+9*h2(vI,vJ,2323)+(o.node?9:26)*(1-den)+(o.node?10:33)*sstep(0.55,0.86,vnoise(cx/440,cy/440,2321)),
      turn=vnoise(x/53,y/53,2322)-0.5;
    e=vBS-gap+15*turn;idcTop=idcUnitRoom()-gap;
    e=idcTop<11?mn(e,-6):sMin(e,vBS-1,10);   // (no nest where there is no room for a cell, and a thin septum between any two)
    if(h2(vI,vJ,2324)<0.13&&idcTop>44){idcTubule=1;idcWall=26+13*h2(vI,vJ,2326)+7*turn}
  }else{
    idcShear(x,y,0);unitBorder(idcU,idcV,117,0.93,2320,24,1);
    const k=(2320&15)*80,cx=sides[k+78]/0.86,cy=sides[k+79]/1.1,den=idcUnitCrowd(cx,cy,o),
      patch=vnoise(cx/332,cy/332,2321),turn=vnoise(x/43,y/43,2322)-0.5,
      gap=19-17*den+15*h2(vI,vJ,2323),top=idcTop=0.82*idcUnitRoom()+10-gap,tubule=top>23&&h2(vI,vJ,2324)<0.46+0.64*patch-(o.node?0.12:0);
    e=0.82*vBS+0.18*(58-vF)-gap+(tubule?8:18)*turn;
    if(tubule){idcTubule=1;idcWall=15.2+3.2*h2(vI,vJ,2326)+2*turn}
    else{
      // A tongue of solid epithelium may taper to a cord a few cells across.
      const q=vnoise(cx/266,cy/266,2325);
      if(q<0.55){
        const c=13-abs(vDx*0.38+vDy-19*sin(vDx/27))+70*sstep(0.27,0.55,q);
        e=sMin(e,c,13);idcCord=c<27?1:0}
    }
    e=mn(e,vBS-3);if(top<8)e=mn(e,-6)
  }
  // Taper the advancing nests to solid strands between islands of fat.
  if(o.kind<2||o.node){
    const depth=idcDepth(x,y,o);
    if(depth<1400){
      const k=(2320&15)*80,lim=o.kind===2?depth-69:idcReach(x,y,depth,o);if(lim<e+16)idcTop=0;
      e=sMin(e,lim,21);
      if(o.kind<2&&e>-6&&unitOnce(vI,vJ,o.node?23973:23972,sides[k+78],sides[k+79],idcFrontAt)<8)e=mn(e,-6)}
  }
  return e
}
function idcDetail(x,y,px,o,label,depth,den){
  if(!o.node&&o.kind<2&&depth<108)return idcScar(x,y,px,o,label,den,depth,-99);
  const dead=o.kind===2?tnNecrosis(x,y,depth,o):-1;
  if(dead>0){idcHost=o;idcDebris(x,y,px,dead,label+' · geographic necrosis',tnDeadAt);return}
  const e=idcField(x,y,o);
  // Necrosis, or the tip of a septum too thin for a nucleus to notice, may cut one. All of a cell has to lie within this margin.
  if(o.kind===2&&px<CELL_PX&&(dead>-19||e<19))cellEdge=true;
  if(e<0){
    if(px<11&&e< -1&&o.kind<2){
      voro(x,y,83,0.87,2327);
      const a=vDx,b=vDy,t=vF,i=vI,j=vJ;
      if(t<14&&h2(i,j,2329)<0.46){
        const r=idcVessel(i,j,x-a,y-b,o);
        if(t<r){vesselRing(x,y,px,a,b,t,r,2.4,hi(i,j,2330));gLab=label+' · stromal vessel';return}
      }
    }
    return idcScar(x,y,px,o,label,den,depth,e)
  }
  if(o.kind===2){
    gLab=label+' · solid sheet';idcCells(x,y,px,o.node?5:2,label,o,e);return}
  if(e>idcWall){
    gLab=label+' · tubule lumen';const s=h2(vI,vJ,2331);
    oE+=0.05+(s>0.6?0.3*(s-0.5)*(0.7+0.6*vnoise(x/14,y/14,2358)):0);oH+=0.015;return}
  gLab=label+(idcTubule?(o.kind?' · nest with a lumen':' · angular tubule'):idcCord?' · cord':o.kind?' · nest of large cells':' · solid nest');
  if(o.kind===0&&idcTubule&&idcRing(x,y,px,label,o,e))return;
  idcCells(x,y,px,o.kind+(o.node?3:0),label,o,e)
}

// The radius of the vessel of this site, 0 where it would not fit between the nests or
// clear of trapped fat.
let idcHost=null;
function idcVesselFits(u,v,i,j){
  const r=6+8*h2(i,j,2328),o=idcHost,d=idcDepth(u,v,o);
  return (o.node?d>153:idcMargin(u,v,d)>336)&&idcField(u,v,o)< -1.67*r?r:0
}
function idcVessel(i,j,u,v,o){idcHost=o;return unitOnce(i,j,o.node?2382:2327,u,v,idcVesselFits)}
function idcVesselNear(x,y,o){   // um to the nearest vessel
  voro(x,y,83,0.87,2327);const t=vF,i=vI,j=vJ;
  return t<30&&h2(i,j,2329)<0.46?t-(idcVessel(i,j,x-vDx,y-vDy,o)||-99):99
}

// ----- stroma -----
// The share of the places for lymphocytes that are taken. Each cell asks at its own middle.
function idcLymphShare(x,y,o,depth){
  const f=sstep(0.46,0.86,vnoise(x/212,y/212,2332));
  return (o.kind===0?0.07+0.27*f:o.kind===1?0.15+0.42*f:0.34+0.42*f)+(o.node?0.18+0.27*sstep(213,78,depth===undefined?idcDepth(x,y,o):depth):0)
}
// Do not interrupt the collagen texture at a nest. Keep fibroblast
// and lymphocyte nuclei on the stromal side and out of one another.
function idcScar(x,y,px,o,label,den,depth,e){
  const node=o.node,tn=o.kind===2;
  gLab=label+(node?' · stroma':tn?' · fibrovascular septum':' · desmoplasia');
  const f=sstep(0.46,0.86,vnoise(x/212,y/212,2332)),cuff=node?sstep(213,78,depth):0;
  let dense=(tn?0.56:0.67)-0.15*den-0.13*f-0.115*cuff;
  // The collagen frays into the lymphoid tissue, here over a few um, there over several cells.
  if(node&&depth<130)dense=mix(0.3,dense,sstep(-4,14+52*vnoise(x/61,y/61,23041)+17*(vnoise(x/13,y/13,23042)-0.5),idcRim(x,y,depth)));
  // A nest often draws back a little from the collagen on one side.
  if(e> -19&&px<CELL_PX)cellEdge=true;
  const slit=o.kind<2&&px<12&&e> -9&&idcTop>24?det(px,3,12)*aa(e+6.4*sstep(0.55,0.84,vnoise(x/47,y/47,2359)),px+0.5):0;
  fibro(x,y,px,dense,2333);
  if(slit){oE*=1-0.86*slit;if(px<5)oH*=1-slit}
  if(px<5&&oH>0.018&&idcField(x-vDx,y-vDy,o)> -7)oH=0;
  if(tn&&!node&&depth<46){
    // At the border of the mass a septum opens into the compressed collagen round it.
    tnShape=o;tnBack(x,y,-depth);
    const E=oE,H=oH;fibFew=0;oE=0;fibroP(x,y,px,0.68-0.32*tnMany(tnU,tnV),o.contour,-depth);oE=mix(oE,E,sstep(4,46,depth));oH=H;fibFew=1}
  const w=det(px,1.2,5.4),occ=idcLymphShare(x,y,o,depth);
  let n=0;
  if(w){
    // Let the lymphoid background of a node continue into the stroma.
    voro(x,y,10.8,0.81,2334);
    if(vF<4.6+px/2&&h2(vI,vJ,2335)<idcLymphShare(x-vDx,y-vDy,o)){
      const a=vDx,b=vDy,u=x-a,v=y-b,i=vI,j=vJ,inr=cellInr(i,j,10.8,0.81,2334),plasma=o.kind&&inr>4.1&&h2(i,j,2360)<0.3,
        r=mn(inr,2.63*(0.85+0.3*h2(i,j,2336)));
      if((plasma||vF<3.2+px/2)&&idcField(u,v,o)<(plasma?-5.2:-3.4)&&(o.kind>1||idcVesselNear(u,v,o)>(plasma?5:3.2))){
        voro(u,v,36,0.9,909);
        if(vF>9.4||h2(vI,vJ,910)>=0.45){
          const m=oMarker,R=plasma?mn(inr,4.6):r;
          if(!cellEdge||hyp(a,b)>1.2*R+px&&!cellTry||cellAsk(i,j,2334,a,b,R,plasma?R:0.88*r,1,0)){
            n=plasma?plasmaCell(a,b,px,w,R,TAU*h2(i,j,2361),undefined,i,j):nucl(a,b,r,0.88*r,1,0,px,2.29,0.14);
            if(plasma)oMarker=m;
            if(stainMode==='ki67'&&h2(i,j,2362)<0.05)oMarker=mx(oMarker,0.8*w*nM)}}
      }
    }
  }
  oH+=mix(0.159*occ,n*(1-0.13*sstep(0.65,2,px)),w);
  const z=sstep(0.6,4.8,px);oE*=1-0.031*z;oY+=0.011*z
}

// ----- one row of cells round a lumen -----
// The tubules of the first kind have a single layer of cuboidal cells. Walk round the
// outline of the unit at the depth of its nuclei and space whole cells evenly along
// it. A fit depends only on the unit, so it is the same from any point or scale.
const RINGS=64,RING_RAYS=24,RING_MAX=26,RING_LEN=9+RING_RAYS+RING_MAX*7;
let idcRings=null;
function idcRingFit(m,o){
  const F=idcRings,i=vI,j=vJ,k=(2320&15)*80,U=sides[k+78],V=sides[k+79],kind=o.node?1:0;
  F[m]=i;F[m+1]=j;F[m+2]=kind;F[m+3]=0;
  // Undo the shear to find the middle of the unit.
  idcUnshear(U,V,0);const x=idcMX,y=idcMY;
  const at=(X,Y)=>{const e=idcField(X,Y,o);return vI===i&&vJ===j?e:-9};
  if(at(x,y)<idcWall+4)return;
  F[m+4]=x;F[m+5]=y;
  const R=[],D=7.5;
  for(let n=0;n<RING_RAYS;n++){
    const c=cos(TAU*n/RING_RAYS),s=sin(TAU*n/RING_RAYS);let a=0,b=0;
    while(b<150&&at(x+b*c,y+b*s)>D){a=b;b+=11}
    for(let q=0;q<6;q++){const t=(a+b)/2;if(at(x+t*c,y+t*s)>D)a=t;else b=t}
    R.push([x+a*c,y+a*s])}
  let L=0;
  for(let n=0;n<RING_RAYS;n++){F[m+9+n]=L;const p=R[n],q=R[(n+1)%RING_RAYS];L+=hyp(q[0]-p[0],q[1]-p[1])}
  const N=mx(6,Math.round(L/8.9));
  if(N>RING_MAX)return;
  F[m+6]=L;F[m+7]=N;
  for(let n=0;n<N;n++){
    const h=hi(i*31+n,j,2363),z=(h&255)/255,z2=((h>>>8)&255)/255,z3=((h>>>16)&255)/255,s=(n+0.5+0.36*(z-0.5))*L/N;
    let q=0;while(q<RING_RAYS-1&&F[m+10+q]<s)q++;
    const p=R[q],t=R[(q+1)%RING_RAYS],l=hyp(t[0]-p[0],t[1]-p[1])||1,f=(s-F[m+9+q])/l,nx=(t[1]-p[1])/l,ny=-(t[0]-p[0])/l,
      u=p[0]+(t[0]-p[0])*f,v=p[1]+(t[1]-p[1])*f,a=m+9+RING_RAYS+n*7,
      // Where the field is steep the wall is thin. The nucleus lies between its two sides, and is shorter if it must be.
      e=at(u,v),g=mx(1,(at(u-2*nx,v-2*ny)-at(u+2*nx,v+2*ny))/4),out=e/g,wall=idcWall/g,tall=mn(3.85+0.95*z,wall/2-0.7),
      off=mx(tall+0.7-out,mn(wall-out-tall-0.7,2.2*(z2-0.45)));
    F[a]=u-nx*off;F[a+1]=v-ny*off;
    const turn=atan2(ny,nx)+0.5*(z3-0.5);
    F[a+2]=cos(turn);F[a+3]=sin(turn);F[a+4]=tall;F[a+5]=mn(3.95,3.05+0.75*z2);F[a+6]=z3}
  F[m+3]=1
}
function idcRing(x,y,px,label,o,e){
  const w=det(px,1.2,5);
  if(!w)return false;
  if(!idcRings)idcRings=new Float64Array(RINGS*RING_LEN).fill(NaN);
  const i=vI,j=vJ,m=((i*7+j*19)&(RINGS-1))*RING_LEN,F=idcRings,wall=idcWall;
  if(F[m]!==i||F[m+1]!==j||F[m+2]!==(o.node?1:0))idcRingFit(m,o);
  if(!F[m+3])return false;
  const N=F[m+7],fat=cellEdge&&x===gX&&(fcB<16||cellTry);let n=0,at=0;   // (fat: a trapped fat cell may cover part of a nucleus, which then goes)
  if(px<5)for(let k=0,a=m+9+RING_RAYS;k<N;k++,a+=7){
    const dx=x-F[a],dy=y-F[a+1];
    if(dx*dx+dy*dy>40+4*px)continue;
    const z=F[a+6],q=nucl(dx,dy,F[a+4],F[a+5],F[a+2],F[a+3],px,1.72+0.5*z,0.42+0.3*z);
    if(fat&&(q>0||cellTry)&&!cellAsk(i*31+k,j,2397,dx,dy,F[a+4],F[a+5],F[a+2],F[a+3]))continue;
    if(q>n){n=q;at=k}}
  // The place along the row, for the borders between cells.
  const t=((atan2(y-F[m+5],x-F[m+4])/TAU+1)%1)*RING_RAYS,q=mn(RING_RAYS-1,floor(t)),
    s=mix(F[m+9+q],q===RING_RAYS-1?F[m+6]:F[m+10+q],t-q)/F[m+6]*N,side=abs(s-Math.round(s))*F[m+6]/N;
  const grain=secFibre*speck(x/2.1,y/2.1),apex=wall-e,edge=line(side,0.4,px)*w;
  oE+=mix(0.352,0.37+0.09*grain+0.08*(h2(i,j,2341)-0.5)-0.11*c01(n)-0.07*edge+0.13*line(apex,0.8,px),w);
  oH+=mix(0.36,0.105+n*(1-0.1*sstep(0.5,1.4,px))-0.02*edge,w);oY+=0.02*(1-w);
  if(brsMode)idcRingMark(o,floor(s),i*31+at,j,n,mn(side,e),side,e,apex,px,w);
  return true
}

// ----- cells in solid growth -----
// Forms 0 to 2 are the invasive tumors, 3 to 5 their deposits in the node and from 10
// on the in situ ducts: 10*(kind+1) and the number of the duct. Spacing of the cells
// and jitter of their lattice for each kind:
const IDC_PITCH=[9.9,13.1,10.7],IDC_JIT=[0.62,0.64,0.7];
function idcKindOf(form){return form<10?form%3:floor(form/10)-1}
// um from the border of the epithelium at a point.
function idcSpace(x,y,form,o){
  if(form>=10)return idcDuctRoom(x,y,form%10,idcKindOf(form));
  const e=idcField(x,y,o),r=mn(e,idcWall-e);
  return form%3===2?mn(r,-tnNecrosis(x,y,idcDepth(x,y,o),o)):r
}
// The largest circle about a point, from a up to b um, that lies within the epithelium.
function idcCircle(x,y,b,a,form,o){
  for(let r=b;r>a+0.3;r-=0.8){
    let ok=true;for(let n=0;n<12&&ok;n++)ok=idcSpace(x+r*cos(n*PI/6),y+r*sin(n*PI/6),form,o)>0.2;
    if(ok)return r}
  return a
}
// Each cell has one record: its nucleus is fitted once, at its own middle. Near an edge
// it moves inward before it shrinks. Independent of magnification and tile position.
let idcCache=null;
// In each invasive tumor the cell at one shared place divides, for the high-power field
// that compares them: an edge-on metaphase in the first two and a three-armed one in the
// third. The three lattices have a cell within 1.4 um of this place, which is why it was
// chosen. In the rest of the tumor a number decides.
const IDC_MIT=[-98282.6,407715.4],IDC_MITZ=[0.05124,0.06423,0.004],idcMitAt=[];
function idcShown(i,j,kind){
  if(!idcMitAt[kind]){voro(IDC_MIT[0],IDC_MIT[1],IDC_PITCH[kind],IDC_JIT[kind],2335);idcMitAt[kind]=[vI,vJ]}
  return idcMitAt[kind][0]===i&&idcMitAt[kind][1]===j
}
function idcSite(i,j,form,o){
  const F=idcCache,k=((i*5+17*j+form*3)&511)*13;
  if(F[k]===i&&F[k+1]===j&&F[k+2]===form)return k;
  const kind=idcKindOf(form),S=IDC_PITCH[kind],J=IDC_JIT[kind],h=hi(i,j,2335),z=h2(i,j,2336),v=h2(i,j,2339);
  let x=S*(i+0.5+J*((h&65535)/65536-0.5)),y=S*(j+0.5+J*((h>>>16)/65536-0.5)),dx=0,dy=0;
  F[k]=i;F[k+1]=j;F[k+2]=form;F[k+3]=0;
  const inr=cellInr(i,j,S,J,2335),low=form>=10&&kind===0;
  let r=kind===0?(low?3.3+0.75*z:3.55+1.35*z):kind===1?4.25+1.75*z:3.9+2.1*z+(v>0.965?2.1:0);
  if(kind===2)r*=0.86+0.3*vnoise(x/125,y/110,2386);   // (crowded, darker groups beside looser ones)
  r=mn(r,(kind===2?1.13:kind===1?0.93:1.0)*inr+(kind===1?0.2:0.35));
  let room=idcSpace(x,y,form,o);
  if(room< -1.5)return k;
  if(room<r+3){
    // Where the field is steeper than a true distance, the edge is nearer than it says.
    const gx=(idcSpace(x+0.8,y,form,o)-room)/0.8,gy=(idcSpace(x,y+0.8,form,o)-room)/0.8,g=hyp(gx,gy),steep=mx(1,g);
    if(g<0.7){
      // Where a nest tapers, its edge is farther than the field says. Go by the outline.
      room=idcCircle(x,y,r+0.8,room,form,o);
      if(room<r+0.4&&g>0.02){
        const s=mn(3.4,r+0.9-room)/g,q=idcCircle(x+gx*s,y+gy*s,r+0.8,room,form,o);
        if(q>room){dx=gx*s;dy=gy*s;x+=dx;y+=dy;room=q}}
    }else{
      room/=steep;
      if(room<r+0.8){const s=mn(3.4,r+0.9-room)/g;dx=gx*s;dy=gy*s;x+=dx;y+=dy;room=idcSpace(x,y,form,o)/steep}}
  }
  r=mn(r,room-0.6);
  if(r<(kind===0?2.7:3))return k;
  const a=PI*h2(i,j,2337);let c=cos(a),s=sin(a),q=(kind===2?0.6:0.72)+(kind===2?0.36:0.25)*h2(i,j,2338);
  if(low){
    // Cells of low-grade in situ disease turn their long axis toward the nearest space.
    voro(x+6*sin(y/27),y+7*sin(x/46),79,0.7,2344);const l=vF||1;if(vF<34){c=vDx/l;s=vDy/l;q=0.84}}
  F[k+4]=dx;F[k+5]=dy;F[k+6]=r;F[k+7]=q;F[k+8]=c;F[k+9]=s;F[k+10]=z;F[k+11]=v;
  // One number decides whether the cell divides or dies.
  const u=h2(i,j,33923),mit=form>=10?(kind?0.004:0):kind===0?0.0021:kind===1?0.0068:0.0185;
  F[k+12]=u<mit&&r>3.7?1:u>1-(kind===2?0.016:kind===1?0.004:0)&&r>3?2:0;
  if(F[k+12]===1)F[k+10]=h2(i,j,2364);
  if(form<2&&hyp(x-IDC_MIT[0],y-IDC_MIT[1])<140)F[k+12]=0;   // (it is the only one in that field where they are few)
  if(form<3&&idcShown(i,j,kind)){
    F[k+4]+=IDC_MIT[0]-x;F[k+5]+=IDC_MIT[1]-y;F[k+6]=mn(5.7,room-0.4);F[k+10]=IDC_MITZ[kind];F[k+11]=0.1;F[k+12]=1}
  F[k+3]=1;return k
}
// The stain of one nucleus. Coverage is left in nM, and idcMit tells the marker of a
// dividing cell.
let idcMit=0;
function idcNucleus(k,a,b,px,kind,label,room){
  const F=idcCache;idcMit=0;
  if(!F[k+3])return 0;
  const dx=a-F[k+4],dy=b-F[k+5],r=F[k+6],c=F[k+8],s=F[k+9],u=dx*c+dy*s,t=dy*c-dx*s,z=F[k+10],v=F[k+11],q=F[k+7];
  if(idcFat&&(cellTry||u*u+t*t<r*r+9)&&!cellAsk(F[k],F[k+1],2335,dx,dy,r,r*q,c,s))return 0;
  if(F[k+12]===1){
    const n=mitosis(u,t,mn(0.93*r,5.5),z,px,kind===2&&v<0.16?3:2,room);
    if(mitNear)gLab=label+' · mitotic figure';
    idcMit=1;return n}
  if(F[k+12]===2){
    // A shrunken cell with a few smooth, dense fragments.
    const n=mx(nucl(u+0.9,t-0.3,1.75,1.6,1,0,px,3,0),mx(nucl(u-1.7,t+0.8,0.95,0.9,1,0,px,3,0),nucl(u-0.6,t-1.9,0.7,0.7,1,0,px,3,0)));
    if(px<1.3&&u*u+t*t<9)gLab=label+' · apoptotic body';
    idcMit=2;return n}
  // Bend the outline of the larger nuclei. Many are vesicular, some with a prominent nucleolus.
  const U=u+0.063*t,V=t+(0.11*z-0.055)*(u*u-6)+(kind===2?0.35*sin(u*0.9+7*v):0),
    n=kind===0?nucl(U,V,r,r*q,1,0,px,1.72+0.44*z,0.4+0.28*v):
      nucl(U,V,r,r*q,1,0,px,(kind===1?1.66:1.78)+0.5*z,0.58+0.38*v);
  if(n>0&&px<1.35&&(kind?v>0.3:v>0.8)){
    const r0=(kind===1?0.95:0.78)+0.42*z,m=nM,d=hyp(u-0.24*r*(z<0.5?-1:1),t+0.22+0.44*z),e=kind===2&&v>0.75?hyp(u+0.36*r,t-0.2*r)+0.25:9;
    const g=n+(kind?1.25:0.6)*aa(r0-mn(d,e),px)*det(px,0.46,1.35);nM=m;return g
  }
  return n
}
// idcFat: a fat cell between the nests, necrosis or a septum may be close enough to cut a nucleus.
let idcFat=false;
const idcNear=new Float64Array(36);
function idcCells(x,y,px,form,label,o,e){
  const kind=idcKindOf(form),w=det(px,1.1,4.8),slim=form<2&&(idcCord||idcTubule);
  idcFat=cellEdge&&x===gX&&(form<2?fcB<16||cellTry:form%3===2&&form<10);
  let h=0,E=0.34;
  if(w){
    if(!idcCache)idcCache=new Float64Array(512*13).fill(NaN);
    const S=IDC_PITCH[kind],J=IDC_JIT[kind];
    // The two nearest middles give the border between cells. Any nucleus in reach may
    // cover the point, as those beside an edge have moved from their middle.
    voro3(x,y,S,J,2335);
    const X=siteI,Y=siteJ,reach=0.5*S+(kind?4.7:3.5)+px,N=idcNear;let r=1e9,f=1e9,i=0,j=0,i2=0,j2=0,a=0,b=0,a2=0,b2=0,c=0;
    for(let q=0;q<9;q++){
      const u=x-(X+lobSites[2*q])*S,v=y-(Y+lobSites[2*q+1])*S,d=u*u+v*v,p=X+q%3-1,t=Y+floor(q/3)-1;
      if(d<r){f=r;i2=i;j2=j;a2=a;b2=b;r=d;i=p;j=t;a=u;b=v}else if(d<f){f=d;i2=p;j2=t;a2=u;b2=v}
      if(d<reach*reach){N[c]=p;N[c+1]=t;N[c+2]=u;N[c+3]=v;c+=4}}
    mitClear=1;
    // The distance to the border between both cells.
    const side=(f-r)/(2*hyp(a-a2,b-b2)),z=h2(i,j,2341);
    let n=0,m=0,mit=0,p=i,q=j,own=0,ox=0,oy=0,pale=1;
    for(let t=0;t<c;t+=4){
      const l=idcSite(N[t],N[t+1],form,o),mine=N[t]===i&&N[t+1]===j,g=idcNucleus(l,N[t+2],N[t+3],px,kind,label,mine?side:-side);
      if(mine){pale=mitClear;if(idcMit&&!mit)mit=idcMit}
      if(g>n){n=g;m=nM;mit=idcMit;p=N[t];q=N[t+1];own=l;ox=N[t+2];oy=N[t+3]}}
    h=n;
    // The border wavers. The cell on its other side has to see the same bend.
    const bend=secFibre*(i-i2||j-j2)*0.7*speck(x/4.1+y/9,y/4.1-x/9),rim=side+(bend<-0.7?-0.7:bend>0.7?0.7:bend),
      grain=secFibre*speck(x/2,y/2.2),line1=line(rim,kind===1?0.5:0.42,px);
    // The plump cells of the second kind have dense pink cytoplasm and a distinct border.
    // Those of the third have little of it and seem to run together.
    E=(kind===1?0.5+0.17*(z-0.5)+0.1*grain-0.17*mn(1,h)+0.19*line1:
      kind===2?0.335+0.09*(z-0.5)+0.08*grain-0.09*mn(1,h)+0.16*(vnoise(x/125,y/110,2387)-0.5):
      0.4+0.11*(z-0.5)+0.07*grain-0.1*mn(1,h)-0.11*line1)*pale;
    if(mit===2)E+=0.25*aa(4.3-hyp(a,b),px);
    if(kind===1)oH+=0.05*line1*w;
    if(brsMode)idcCellMark(kind,i,j,p,q,m,mit,mn(rim,e),rim,px,w,own,ox,oy)
  }else if(brsMode){oMarker=BRS_EPI[brsMode%6][kind];oH+=BRS_EPH[brsMode][kind]}
  const F=IDC_MEAN[form<10?(slim?3:kind):kind===0?4:kind];
  oH+=mix(F[0],(kind===1?0.075:kind===2?0.17:0.1)+h*(1-0.123*sstep(0.53,1.41,px)),w)-F[2]*w*(1-w);
  oE+=mix(F[1],E,w);oY+=0.024*(1-w)
}
// Hematoxylin and eosin of the cells once they cannot be told apart, and a correction
// halfway (measured).
const IDC_MEAN=[[0.37,0.36,0.09],[0.31,0.455,0.08],[0.5,0.315,0.1],[0.33,0.365,0.08],[0.38,0.35,0.09]];

// ----- necrosis -----
const IDC_DEAD=[0.075,0.585];
// Pink debris with the shadows of cells. d: um inside its edge, where nuclear dust collects.
// at: the same distance for another point, asked once at the middle of each grain of dust.
function idcDust(d){return sstep(190,25,d)*0.62+0.1}
function idcDebris(x,y,px,d,label,at){
  const w=det(px,1,6),dust=idcDust(d);
  if(d<14&&px<CELL_PX)cellEdge=true;
  gLab=label;
  let H=0.055+0.1*dust-0.006*w,E=mix(IDC_DEAD[1],0.66,w);oY+=0.013*(1-w);
  if(w){
    voro(x,y,12.32,0.97,2349);
    E+=w*(0.22*(h2(vI,vJ,2350)-0.5)-0.15*line(vF-4.3,0.79,px)+0.21*speck(x/3,y/3));
    voro(x,y,5.2,0.95,2351);
    const i=vI,j=vJ,a=vDx,b=vDy,r=vF<2.1+px?mn(0.57+1.45*h2(i,j,2352),cellInr(i,j,5.2,0.95,2351)):0;let n=0;
    if(r>0.4&&(vF<r+px||cellTry)&&h2(i,j,2353)<0.62*idcDust(unitOnce(i,j,2351,x-a,y-b,at))){
      n=nucl(a,b,r,0.74*r,1,0,px,2.3,0.06);
      if(cellEdge&&(n>0||cellTry)&&!cellAsk(i,j,2351,a,b,r,0.74*r,1,0))n=0}
    H+=w*(n-0.02-0.07*dust)
  }
  oE+=E;oH+=H
}

// ----- triple negative: a mass that pushes -----
function tnField(x,y){
  // Broad lobules of tumor. The septa between them thin out and end.
  const u=x+190*(vnoise(x/420,y/420,2365)-0.5)+36*(vnoise(x/110,y/110,2383)-0.5),v=y+190*(vnoise(x/420,y/420,2366)-0.5)+36*(vnoise(x/110,y/110,2384)-0.5);
  unitBorder(u,v,470,0.95,2320,17,1);
  const w=15*sstep(0.3,0.78,vnoise(x/310,y/310,2367))-2.4+5*(vnoise(x/37,y/37,2368)-0.5);
  return w<=0?mx(6,vBS):vBS-w+(w<3?3-w:0)*2
}
const TN_DEAD=[[-97350,410650,2050],[-93500,407300,1080],[-100900,412500,1180],[-96100,414300,620],[-101500,407000,560]];
function tnDeadAt(x,y){return tnNecrosis(x,y,idcDepth(x,y,idcHost),idcHost)}
function tnNecrosis(x,y,depth,o){
  let d=-1e4;
  if(o.node){
    d=430-hyp(x+149700,(y-397900)*1.25)}
  else for(let i=0;i<TN_DEAD.length;i++){const p=TN_DEAD[i];d=mx(d,p[2]-hyp(x-p[0],(y-p[1])*(i&1?0.85:1.15)))}
  if(d< -700){
    // Small groups of dying cells far from the larger zones.
    voro(x,y,840,0.85,2388);const r=h2(vI,vJ,2389);
    return r<0.5?mn(26+62*r-vF+44*(vnoise(x/31,y/31,2390)-0.5),depth-160):-99}
  return mn(d+760*(vnoise(x/640,y/640,2369)-0.5)+230*(vnoise(x/170,y/170,2370)-0.5)+38*(vnoise(x/38,y/38,2371)-0.5),depth-320)
}
// The tissue round the mass was where the mass is now. It is pressed together most at
// the border, and nothing has moved beyond TN_REACH. tnFrom: how far outside the present
// border (um) the tissue now q um from it used to lie.
const TN_PUSH=1180,TN_REACH=3400;
function tnFrom(q){const t=1-q/TN_REACH;return t<=0?q:q-TN_PUSH*t*t}
// A band of compressed collagen, with lymphocytes, surrounds the tumor. It is thicker where they gather.
function tnBand(x,y){return 105+150*vnoise(x/720,y/720,2372)+430*tnFollicle(x,y)}
function tnFollicle(x,y){return sstep(0.66,0.86,vnoise(x/980,y/980,2373))}
let tnShape=null,tnU=0,tnV=0;
// The distance from the middle of the mass, 0.88 to 1.09 along its border.
function tnOut(x,y){return hyp((x+97150)/7500,(y-409500)/7100)}
// Where the tissue now at a point outside the mass used to lie (tnU, tnV). q: um from the border.
// It has moved straight away from the middle, not along the normal of the outline, which
// changes abruptly outside a notch.
function tnBack(x,y,q){
  const a=(x+97150)/7.5,b=(y-409500)/7.1,g=hyp(a/7.5,b/7.1),s=(q-tnFrom(q))/g;
  tnU=x-s*a/7.5;tnV=y-s*b/7.1
}
// The other way: um from the border to where the tissue that used to lie at a point is now.
function tnNow(u,v){
  let q=-idcDepth(u,v,tnShape),a=(u+97150)/56.25,b=(v-409500)/50.41;
  if(q>=TN_REACH)return q;
  q=TN_REACH*(1-(sqrt(TN_REACH*TN_REACH+4*TN_PUSH*(TN_REACH-q))-TN_REACH)/(2*TN_PUSH));
  for(let n=0;n<9;n++){
    const t=mx(0,1-q/TN_REACH),g=TN_PUSH*t*t/(hyp(a,b)||1),x=u+a*g,y=v+b*g,e=-idcDepth(x,y,tnShape)-q;
    a=(x+97150)/56.25;b=(y-409500)/50.41;q+=e/(1+2*TN_PUSH*t/TN_REACH);
    if(abs(e)<0.01)break}
  return q
}
function tnClear(x,y,r){   // does a lobule or duct of the breast lie clear of the mass, as a whole?
  tnShape=PL[1].lesions.get('idc-tnbc').find(l=>l.o.fn===tnMass).o;idcPrepare(tnShape);
  if(-idcDepth(x,y,tnShape)>TN_REACH+r)return true;
  for(let k=0;k<16;k++)if(tnNow(x+r*cos(TAU*k/16),y+r*sin(TAU*k/16))<150)return false;
  return true
}
// Fat cells stand outside the band. Asked once for each, at its middle.
function tnFat(x,y){return unitOnce(floor(2*x),floor(2*y),2395,x,y,tnBeyond)>0}
function tnBeyond(x,y){return tnNow(x,y)-tnBand(x,y)}
// A fibroblast at the border is whole or absent. tnQ: um from the border at the point being drawn.
let tnQ=0;
function tnWhole(x,y){return tnQ>14||tnNow(x,y)>4.2}
// What the tissue at a place, given by where it used to be, has become: 0 the band and the collagen round it,
// 1 fat that stands, 2 the collagen of a lobule or duct. beyond: whether this point lies outside the band.
function tnWall(x,y,px,beyond){
  buUnit(x,y);const k=buK,R=buR,a=buX-x,b=buY-y,near=k===1&&buL> -190||k===2&&buF<R+190;let u=x,v=y;
  if(px<30){fatPatch(x,y);u=fcX;v=fcY}
  return brFat(u,v,k,R,a+u,b+v)?(px<30?tnFat(u,v):beyond)?1:0:near?2:0
}
// The share of lymphocytes, 0 to 1, in the band and a little beyond, at a point given by its old place.
function tnMany(u,v){
  const q=-idcDepth(u,v,tnShape),b=tnBand(u,v),f=tnFollicle(u,v);
  return c01((0.16+0.72*vnoise(u/230,v/190,2374))*sstep(tnFrom(b*1.15+90),tnFrom(10),q)+0.8*f*sstep(tnFrom(b+130),tnFrom(mx(0,b-150)),q))
}
function tnClearOf(u,v){buUnit(u,v);return buK===1?buL< -25:buK!==2||buF>buR+22}   // outside every lobule and duct
function tnManyAt(x,y){const q=-idcDepth(x,y,tnShape);if(q<0)return 0;tnBack(x,y,q);return tnClearOf(tnU,tnV)?tnMany(tnU,tnV):0}
function tnFibroblast(x,y){return tnWhole(x,y)&&unitOnce(floor(x*3),floor(y*3),2396,x,y,tnFree)>0}
function tnFree(x,y,i,j){   // a fibroblast that the lymphocytes and the fat cells beside it leave room for
  if(h2(i,j,2385)<=0.8*tnMany(x,y))return 0;
  for(let n=0;n<6;n++){
    const t=n*PI/3,a=6.8*cos(t),b=1.7*sin(t);
    if(tnWall(x+a*fbC-b*fbS,y+a*fbS+b*fbC,1)===1)return 0}
  return 1
}
function tnMass(x,y,px,d,o){
  const depth=idcDepth(x,y,o);
  if(depth>0){if(depth<19&&px<CELL_PX)cellEdge=true;return idcTumor(x,y,px,o,depth)}
  const q=-depth;
  if(q>=TN_REACH)return false;
  tnShape=o;tnQ=q;tnBack(x,y,q);
  const u=tnU,v=tnV,band=tnBand(u,v);
  // Each fat cell stays whole, and so does each nucleus of the stroma.
  let wall=1;
  if(q<band+420){wall=tnWall(u,v,px,q>band);if(!wall)return tnBorder(x,y,px,q,u,v,band,o)}
  fibKeep=tnFibroblast;breastWall(u,v,px,sdf(npO.sh,u/1000,v/1000),PL[1].apps[0]);fibKeep=null;
  // The lymphocytes of the band reach as far as a lobule or duct that is close to it.
  if(wall===2){const many=tnMany(u,v);if(many>0.01&&tnClearOf(u,v)){if(px<CELL_PX)cellEdge=true;idcLymph(x,y,px,many*0.92)}}
}
function tnBorder(x,y,px,q,u,v,band,o){
  gOrg='Breast';gLab=q<band?IDC_LABEL+' · compressed stroma':'Fibrous stroma';
  const many=tnMany(u,v),along=sstep(band+300,band*0.5,q);
  if(px<CELL_PX)cellEdge=true;
  const e=oE;fibKeep=tnFibroblast;fibro(u,v,px,mix(0.56,0.66,along)-0.3*many,500);fibKeep=null;
  if(along){const a=oE,h=oH;fibFew=0;oE=e;fibroP(x,y,px,0.68-0.32*many,o.contour,q);oE=mix(a,oE,along);oH=h;fibFew=1}
  if(many>0.01)idcLymph(x,y,px,many*0.92)
}
// Closely packed lymphocytes with some plasma cells.
function idcLymph(x,y,px,occ){
  const w=det(px,1.2,5.4);let n=0;
  if(w){
    voro2(x,y,7.9,0.72,2375);
    const i=vI,j=vJ,a=vDx,b=vDy,f=vF;
    if(f<4.4+px&&h2(i,j,2376)<0.92*unitOnce(i,j,2375,x-a,y-b,tnManyAt)){
      const inr=cellInr(i,j,7.9,0.72,2375),plasma=inr>3.7&&h2(i,j,2378)<0.22,r=plasma?mn(inr,4.4):mn(inr,2.7+0.5*h2(i,j,2377)),m=oMarker;
      if(!cellEdge||f>1.2*r+px&&!cellTry||cellAsk(i,j,2375,a,b,r,plasma?r:0.93*r,1,0)){
        n=plasma?plasmaCell(a,b,px,w,r,TAU*h2(i,j,2379),undefined,i,j):nucl(a,b,r,0.93*r,1,0,px,2.32,0.13);
        if(plasma)oMarker=m;
        else if(nM*w>0.5)gLab='Lymphocyte';
        if(stainMode==='ki67'&&h2(i,j,2362)<0.06)oMarker=mx(oMarker,0.8*w*nM)}}
  }
  oH+=mix(0.5*occ,n,w);oE-=0.08*occ
}

// ----- ductal carcinoma in situ -----
// Expanded ducts in place of the native lobule. The first kind is low grade, with
// bridges round sharply punched-out spaces. The second is solid with comedo necrosis
// and calcification. x, y, long radius, compression, rotation.
const IDC_DUCTS=[
  [[-98020,399420,272,1.26,-0.4],[-98566,399190,226,1.3,-0.78],[-97478,398960,214,1.36,0.32],[-97600,399896,196,1.15,-0.17],
   [-98372,399935,172,1.38,0.96],[-97296,399420,139,1.2,0.73],[-98028,398846,150,1.24,0.2]],
  [[-98060,399440,352,1.24,-0.4],[-98722,399060,252,1.22,-0.78],[-97370,398912,268,1.3,0.32],[-97436,399938,244,1.14,-0.17],
   [-98560,399992,226,1.32,0.96],[-97010,399420,143,1.2,0.73],[-98106,398716,176,1.24,0.2]]];
function idcDuctEdge(x,y,i,kind){
  const p=IDC_DUCTS[kind][i],c=cos(p[4]),s=sin(p[4]),a=x-p[0],b=y-p[1],
    u=c*a+s*b,v=(c*b-s*a)*p[3],r=hyp(u,v),t=atan2(v,u);
  return p[2]-r+7*sin(3*t+i)+12*sin(5*t+2*i)+9*(vnoise(x/63,y/59,2342)-0.5)
}
function idcComedoDuct(i,kind){return kind===1&&i!==5}
function idcHole(x,y,i,e,kind){
  if(kind===1)return idcComedoDuct(i,kind)?e-(i?84:112)+29*(vnoise(x/51,y/51,2343)-0.5)+17*sin(y/38):-99;
  voro(x+6*sin(y/27),y+7*sin(x/46),79,0.7,2344);
  const radius=mn(15+16*h2(vI,vJ,2345),cellInr(vI,vJ,79,0.7,2344)-8.4);
  return sMin(radius-vF,e-30,18)
}
function idcComedoAt(x,y){   // um inside the necrosis of the nearest duct
  let e=-1e5,i=0;
  for(let k=0;k<7;k++){const a=idcDuctEdge(x,y,k,1);if(a>e){e=a;i=k}}
  return idcHole(x,y,i,e,1)
}
function idcDuctRoom(x,y,i,kind){
  const e=idcDuctEdge(x,y,i,kind);
  return mn(e-8,-idcHole(x,y,i,e,kind))
}
function idcMineral(x,y,px,i,kind){
  // Brittle fragments in a clump, dark blue.
  if(i!==0&&i!==2)return false;
  const p=IDC_DUCTS[kind][i],R=i?52:104,u=x-p[0],v=y-p[1]+(i?0:18);
  if(hyp(u,v)>R*1.25)return false;
  voro(x,y,25,0.74,2346);
  const a=u-vDx,b=v-vDy;
  if(hyp(a+b*0.34,b*1.5)>=R||h2(vI,vJ,2347)>=0.72||vF>=12+8*(vnoise(x/6,y/6,2348)-0.5))return false;
  const w=det(px,1,6);
  gLab=DCIS_LABEL+' · calcification';
  oH+=mix(1.57,1.67,w)+w*0.72*speck(x*0.71,y*0.71);oE+=mix(0.056,0.09,w);return true
}
function idcDucts(x,y,px,d,o){
  const kind=o.kind,D=IDC_DUCTS[kind];let best=-1e5,i=0;
  for(let k=0;k<D.length;k++){const a=idcDuctEdge(x,y,k,kind);if(a>best){best=a;i=k}}
  if(px<CELL_PX&&best<0&&best> -240)cellEdge=true;
  if(best<0){
    // The stroma of the lobule remains between the ducts. Outside them the breast is as it was.
    buUnit(x,y);
    if(best< -36&&!(buK===1&&buL> -30)){
      if(best< -231)return false;
      fatPatch(x,y);
      let e=-1e5;
      for(let k=0;k<D.length;k++)e=mx(e,idcDuctEdge(fcX,fcY,k,kind));
      if(e< -122)return false
    }
    gLab='Periductal stroma';
    const tight=sstep(-150,-12,best),many=kind?0.42:0.2;
    fibro(x,y,px,mix(0.47,0.63,tight),2354);
    cellsN(x,y,px,11.3,many,2.6,2.12,0.17,2355);return
  }
  const label=DCIS_LABEL;
  if(best<2.4){gLab=label+' · basement membrane';oE+=mix(0.72,0.8,det(px,1,5));oH+=0.08;return}
  if(best<8.2){
    // A continuous myoepithelial cuff distinguishes these ducts from
    // the small tubules invading the adjacent stroma.
    const p=D[i],r=p[2],th=atan2(y-p[1],x-p[0]),n=Math.round(TAU*r/15),w=det(px,1.1,4);
    const h=ringN(th,r,best,5.2,n,1.3,4,px,2.1,0.25,2357+i);
    gLab=label+' · myoepithelial layer';
    oH+=0.09+mix(0.24,h,w);oE+=mix(0.44,0.48,w);oY+=0.031*(1-w);
    if(brsMode)idcMyoMark(th,n,h,px,w,2357+i);
    return
  }
  const hole=idcHole(x,y,i,best,kind);
  if(hole>0){
    if(kind===1){if(idcMineral(x,y,px,i,kind))return;idcDebris(x,y,px,hole,label+' · comedo necrosis',idcComedoAt);return}
    const s=h2(vI,vJ,2380);
    gLab=label+' · cribriform lumen';oE+=0.06+(s<0.3?0.26*(0.7+0.6*vnoise(x/13,y/13,2381)):0);oH+=0.017;return
  }
  gLab=label+(kind===1?' · solid growth':' · cribriform growth');
  idcCordClear();idcCells(x,y,px,10*(kind+1)+i,label,o,best-8)
}
function idcCordClear(){idcCord=0;idcTubule=0}
