// ===== the knee: articular cartilage, menisci, cruciate ligaments, synovial membrane, capsule =====
// K carries the side (K.s: 1 or -1) and K.dF, K.dT: mm inside the femur and inside the tibia (negative outside). xl is mm from the midline of the
// body, so that the medial side is the smaller on both legs.
const KFT=2.3,KTT=2.4;   // mm of cartilage on the femur and on the tibia
const KCE=0.22,KCH=0.42;   // articular cartilage from far off
function kneeCart(K,X,Y,fem){ // how far the surface nearest a point is covered by articular cartilage (0 to 1): the under side of each condyle, the top of each half of the plateau
  const xl=K.s*X;
  if(fem){if(Y<1244)return 0;const med=xl<99.5,a=atan2((med?81:118)-xl,Y-1240)*(med?1:-1);   // the angle from straight down, positive towards the side of the knee
    return sstep(0.56,0.48,a)*sstep(-0.5,-0.41,a)}
  return Y>1273?0:xl<99.5?sstep(66.6,69.6,xl)*sstep(94,91.6,xl):sstep(105,107.4,xl)*sstep(132.6,129.6,xl);
}
// Articular cartilage. a: um along the surface; b: um below it; T: its thickness. No perichondrium: at the surface flat cells in a matrix that takes
// eosin; below them rounder cells, singly and in pairs; then columns of cells that stand square to the surface; a tidemark; and calcified cartilage on the bone.
function artMark(a){return 0.93+0.012*sin(a/70+6*vnoise(a/260,3,671))}
function artCart(a,b,T,px){
  const f=b/T,tm=artMark(a);gLab='Articular cartilage';
  let E=mix(0.36,0.2,sstep(0,0.22,f))+0.3*sstep(7,0,b),H=mix(0.16,0.46,sstep(0.02,0.55,f));
  if(f>tm){gLab='Calcified cartilage';E=0.34;H=0.56}
  if(px<1.4&&abs((f-tm)*T)<1.8)gLab='Tidemark';
  H+=0.45*line((f-tm)*T,1.8,px)*det(px,2,9);   // the tidemark
  if(px<30){const d=det(px,6,30);let dx=0,dy=0,ra=0,rb=0,on=false;
    if(f<0.1){voro(a/2.6,b,13,0.8,672);on=h2(vI,vJ,673)<0.7;dx=vDx*2.6;dy=vDy;ra=7.5;rb=2}                       // flat cells, parallel to the surface
    else if(f<0.38){voro(a,b,38,0.85,674);const h=h2(vI,vJ,675),an=h*17,ca=cos(an),sa=sin(an);on=h<0.85;        // rounder cells, singly and in pairs
      dx=vDx*ca+vDy*sa;dy=vDy*ca-vDx*sa;if(h<0.4)dx=abs(dx)-5.5;ra=5.6;rb=4.6}
    else if(f<tm){voro(a,b/3.4,40,0.8,676);const h=h2(vI,vJ,677),n=3+floor(3.99*h),yy=vDy*3.4,j=mx(-(n-1)/2,mn((n-1)/2,Math.round(yy/13-(n&1?0:0.5))+(n&1?0:0.5)));   // columns
      on=true;dx=vDx;dy=yy-j*13;ra=6.2;rb=4.8}
    else{voro(a,b,46,0.85,678);on=h2(vI,vJ,679)<0.45;dx=vDx;dy=vDy;ra=4.6;rb=4}
    // Keep lacunae within the layer and their own patch of matrix. Allow
    // for the tilt of the tidemark and the span of a pair in the middle
    // zone. In a short column omit only its crowded end cells.
    if(on&&abs(dx)<ra*2&&abs(dy)<rb*2){
      if(f<0.1){const z=b-vDy;on=z>2&&z<0.1*T-2&&cellInr(vI,vJ,13,0.8,672)>2.9}
      else if(f<0.38){const z=b-vDy,e=h2(vI,vJ,675)<0.4?11.2:5.6;on=z>0.1*T+e&&z<0.38*T-e&&cellInr(vI,vJ,38,0.85,674)>e}
      else{const z=b-dy,m=T*artMark(a-dx);on=f<tm?
        z>0.38*T+5&&z<m-9&&cellInr(vI,vJ,40,0.8,676)>hyp(6.2,(abs(vDy*3.4-dy)+4.8)/3.4):
        z>m+8&&z<T-4&&cellInr(vI,vJ,46,0.85,678)>4.6}
    }else on=false;
    if(on){const q=hyp(dx/ra,dy/rb);H+=0.26*sstep(2,1,q)*d*(f>tm?0.3:1);   // territorial matrix
      const lac=aa((1-q)*rb,px)*d;
      if(lac>0){E=mix(E,0.05,lac);H=mix(H,0.02,lac);
        {const cc=aa((1-hyp(dx/(ra*0.66),dy/(rb*0.66)))*rb*0.6,px);if(px<1.4&&cc*lac>0.5)gLab='Chondrocyte';E+=0.42*cc*lac;H+=nucl(dx,dy,mn(2.5,ra*0.4),mn(2.2,rb*0.45),1,0,px,2,0.3)*lac}}}}
  oE+=E;oH+=H;
}
// A meniscus: fibrocartilage. Most of its collagen runs round the joint, so here its bundles are cut across; sheets of fibres that run in from the rim tie
// them together. Round cells in lacunae lie between the bundles.
// rim is distance in from the vascular periphery. In a knee, depth is
// distance from the free surface, also in mm.
function meniscusT(x,y,px,rim,depth){
  // A fine superficial mesh follows both faces around the free edge.
  // Radial ties, deep lacunae and peripheral vessels fade into this layer.
  const surface=depth&&px<40?sstep(0.054,0.012,depth)*det(px,8,40):0,core=1-surface;
  if(surface){
    const p=depth*1000+fibPw(x,y);
    oE+=surface*(0.768+0.33*(vnoise(p/4.7,x/73+y/69,713)-0.5));oH+=0.018*surface;
    if(!core)return
  }
  if(px<8&&rim<2.8){
    voro(x,y,95,0.9,685);
    if(vF<5.8&&h2(vI,vJ,686)<0.3*sstep(2.8,1.2,rim)){
      if(core>0.5)gLab='Capillary';
      if(vF>4.2){oE+=0.3*core;oH+=0.5*core}
      else{oE+=0.07*core;oR+=rbcM(x,y,px,687,0.8)*1.4*core}
      return
    }
  }
  let E=0.8,H=0.05;
  if(px<40){const d=det(px,8,40);voroB(x,y,110,0.8,681);
    E*=1-0.3*line(vB,1.6,px)*d;E*=1+0.16*(vnoise(x/3.2,y/3.2,682)-0.5)*det(px,1,5);
    if(depth){
      // Wavy radial ties running between cross-cut circumferential bundles.
      const v=y+103*(vnoise(x/670,y/970,1427)-0.5)+9*sin(x/117+y/217),
        i=floor(v/228),b=v-(i+0.5)*228-112*(h2(i,0,1428)-0.5),
        w=line(b,6+9*h2(i,1,1428),px)*d;
      if(w>0){E=mix(E,0.57+0.11*sin(b*1.5)*det(px,1,4),w);
        if(w>0.7&&px<4&&surface<0.5)gLab='Radial tie fibres'}}
    if(px<8){voro(x,y,52,0.9,683);const w=det(px,2.5,8);
      if(h2(vI,vJ,684)<0.42){
        const outer=depth?sstep(3,1,rim):0,q=hyp(vDx/(5.2+2*outer),vDy/(4.4-2*outer));
        E=mix(E,0.12+0.33*outer,aa((1-q)*4.4,px)*w);
        H=mix(H,nucl(vDx,vDy,2.7+2.7*outer,2.4-1.1*outer,1,0,px,1.9,0.3),w);
        if(depth&&px<1.4&&nM*core>0.5)gLab=outer>0.5?'Fibroblast':'Fibrochondrocyte'
      }else H*=1-0.4*w}}
  oE+=E*core;oH+=H*core;
}
let plS=0,plX=0,plN=0;
function plDist(P,x,y){ // distance from a point to the open polyline P=[x0,y0,x1,y1,...]. Sets plS (distance along it to the nearest point), plX (that point's x) and plN (which side: the cross product's sign times the distance)
  let best=1e9,s0=0;
  for(let i=0;i+3<P.length;i+=2){const ax=P[i],ay=P[i+1],ex=P[i+2]-ax,ey=P[i+3]-ay,l=hyp(ex,ey),t=c01(((x-ax)*ex+(y-ay)*ey)/(l*l)),dx=x-ax-t*ex,dy=y-ay-t*ey,dd=hyp(dx,dy);
    if(dd<best){best=dd;plS=s0+t*l;plX=ax+t*ex;plN=ex*dy-ey*dx<0?-dd:dd}s0+=l}
  return best;
}
// A ligament: dense regular connective tissue, its fibres along s (um) and g (um) across them. Within a few tenths of a millimetre of the bone (db, mm) it
// turns to fibrocartilage, uncalcified and then, past a tidemark, calcified: the enthesis.
function ligamentT(s,g,px,db,name){
  gLab=name;fibroL(s,g,px,0.86);
  if(db<0.42)enthesisT(s,g,px,db)
}
// The same transition at the origin of the plantar aponeurosis, where the bundles are cut across.
function enthesisT(s,g,px,db){
  const w=sstep(0.42,0.3,db);gLab=db<0.14?'Enthesis · calcified fibrocartilage':'Enthesis · fibrocartilage';
  oH+=w*(db<0.14?0.2:0.07)+0.4*line((db-0.14)*1000,1.6,px)*det(px,2,9);
  if(px<8){voro(s/1.7,g,15,0.85,691);if(h2(vI,vJ,692)<0.5){const q=hyp(vDx*1.7/4.6,vDy/3.9),lac=aa((1-q)*3.9,px)*w*det(px,2.5,8);
    if(lac>0){oE=mix(oE,0.1,lac);oH=mix(oH,nucl(vDx*1.7,vDy,2.5,2.3,1,0,px,1.9,0.3),lac)}}}
}
// The capillary centres in the synovium are at least 3 µm inside their 60 µm grid squares.
// Only within 5.8 - 3 µm of a grid line can a neighbouring square contribute. Return the
// distance to the nearest centre, or a value outside the vessel if that centre is unoccupied.
// Its square and the way to it are left in vI, vJ, vDx, vDy.
function synCap(x,y){
  const X=x/60,Y=y/60,i=floor(X),j=floor(Y),u=X-i,v=Y-j;
  if(u<0.05||u>0.95||v<0.05||v>0.95){
    voro(x,y,60,0.9,694);return h2(vI,vJ,695)<0.4?vF:60}
  if(h2(i,j,695)>=0.4)return 60;
  const h=hi(i,j,694);
  vI=i;vJ=j;vDx=60*(u-0.5-((h&65535)/65536-0.5)*0.9);vDy=60*(v-0.5-((h>>>16)/65536-0.5)*0.9);
  return hyp(vDx,vDy)}
// Synovial tissue. sI: mm in from its free surface. An intima of plump cells a few deep, with no basement membrane under it; a loose, vascular
// subintima; and, deeper, fat.
let synFew=1;   // the share of its cells that are drawn, where another tissue takes over
function synovium(x,y,px,sI,localFat,rim){
  // Up close no nucleus is cut at the free surface, at the loose stroma or beside a fat cell. Further off the last ones are softened.
  const near=px<CELL_PX;if(near)cellEdge=true;
  if(sI<0.026){gLab='Synovial membrane';oE+=0.42;oH+=0.06;
    const h=oH,c=cellsN(x,y,px,6.6,0.85*synFew,2.5,1.9,0.3,693),w=near||sI<=0?1:sstep(0,0.003,mn(sI,0.026-sI));
    oH=mix(h,oH,w);if(px<1.4&&c>0.5)gLab='Synoviocyte';return}
  if(sI>0.16){if(px>=30&&!localFat){gLab='Subsynovial tissue';oE+=0.165;oH+=0.033;return}   // (from far off: the mean of its fat and of the tissue between)
    // In a broad fold, find the cell centre first. Only a fat cell seen close up needs the rounded outline.
    let cx,cy;
    if(localFat){voro(x,y,84,0.9,11);cx=x-vDx;cy=y-vDy}
    else{fatSeed(x,y);cx=fcX;cy=fcY}
    if(vnoise(cx/420,cy/420,697)>0.4&&(!rim||sdf(rim,cx/1000,cy/1000)>0.24)){gLab='Subsynovial fat';fat(x,y,px);return}}
  // Capillaries run in the tissue between the fat cells, each whole or absent.
  if(px<8&&sI>0.04){const r=synCap(x,y);if(r<5.8&&cellAsk(vI,vJ,694,vDx,vDy,5.6,5.6,1,0)){
    gLab='Capillary';if(r>4.2){oE+=0.3;oH+=0.5}else{oE+=0.07;oR+=rbcM(x,y,px,696,0.8)*1.4}return}}
  synStroma(x,y,px)
}
function synStroma(x,y,px){
  gLab='Subsynovial tissue';fibro(x,y,px,0.4,698);cellsN(x,y,px,15,0.35*synFew,2.3,1.9,0.2,699);
}
// The collateral ligaments span the joint. Run their centre lines into the bone at each end so the fibres reach the attachment.
const KMCL=[67.9,1237.1,64.9,1245,64.4,1254,64.2,1263,63.9,1272,63.9,1282,64.6,1292,65.9,1302,69.8,1313.5],KCAP=[133.7,1238.5,134.5,1245,134.5,1254,134.2,1262,135,1272,134.1,1279,132.3,1283.5],
  KLCL=[131.8,1237.2,135.6,1246,136.8,1257,136.6,1271,136,1280,135.9,1287];
function plLen(P){let l=0;for(let i=0;i+3<P.length;i+=2)l+=hyp(P[i+2]-P[i],P[i+3]-P[i+1]);return l}
const KMCLL=plLen(KMCL),KCAPL=plLen(KCAP),KLCLL=plLen(KLCL);
// Synovial villi turn into the recess between the capsule and the condyle.
// Each row follows a tapering fold from its root through a bend to its
// free end (x, y, radius in mm). Some share a stem. Index by height so
// a pixel tests only the few arcs that could reach it.
function kneeVilli(){
  const bands=[];
  for(const [x,y,r,m,n,b,u,v,t] of [
    [65.78,1248.7,.101,65.89,1248.63,.066,65.94,1248.43,.082],
    [65.72,1249.8,.134,65.95,1249.92,.088,65.96,1250.08,.063],
    [65.65,1250.3,.154,65.8,1250.32,.087,65.89,1250.29,.069],
    [65.61,1251.3,.153,65.88,1251.08,.086,66.06,1251.17,.11],
    [65.68,1251.76,.089,65.86,1251.65,.068,65.89,1251.57,.074],
    [65.62,1252.33,.164,65.89,1252.35,.12,66.1,1252.54,.084],
    [65.87,1252.35,.095,66.01,1252.29,.078,66.04,1252.16,.069],
    [65.55,1253.01,.143,65.79,1252.96,.093,65.91,1253.04,.106],
    [65.49,1253.58,.148,65.86,1253.69,.105,66.09,1253.61,.132],
    [65.52,1254.21,.174,65.71,1254.38,.108,65.82,1254.45,.119],
    [65.5,1255.15,.176,65.85,1254.99,.094,66.14,1255.07,.122],
    [65.86,1255.01,.1,66.01,1254.91,.07,66.06,1254.79,.074],
    [65.54,1255.8,.152,65.83,1255.65,.13,66.22,1255.77,.145],
    [65.77,1256.22,.19,66.04,1256.38,.114,66.37,1256.34,.087],
    [65.9,1257.18,.24,66.35,1256.93,.156,66.51,1256.7,.078],
    [66.21,1257.04,.124,66.61,1257.13,.11,66.89,1257.02,.155],
    [66.43,1257.73,.168,66.72,1257.72,.091,66.88,1257.59,.102],
    [66.65,1258.36,.25,67.18,1258.21,.158,67.4,1257.83,.127],
    [66.98,1258.85,.206,67.44,1258.74,.114,67.81,1258.89,.152],
    [67.48,1259.39,.235,67.82,1259.31,.114,68.16,1259.49,.106],
    [67.85,1259.93,.242,68.22,1260.03,.153,68.66,1259.8,.167],
    [68.47,1260.59,.18,68.65,1260.41,.108,68.76,1260.34,.081]
  ]){
    // Sample a quadratic centre line. Store the tangent and the rate
    // of taper for a signed distance to the sides and round caps.
    let a=x,c=y,h=r;
    for(let i=1;i<=4;i++){
      const f=i/4,g=1-f,X=g*g*x+2*g*f*m+f*f*u,Y=g*g*y+2*g*f*n+f*f*v,
        R=g*g*r+2*g*f*b+f*f*t,dx=X-a,dy=Y-c,L=hyp(dx,dy),
        seg=[a,c,h,dx/L,dy/L,L,(R-h)/L],pad=mx(h,R)+0.17;
      for(let j=floor((mn(c,Y)-pad)*4);j<=floor((mx(c,Y)+pad)*4);j++)
        (bands[j-4992]??=[]).push(seg);
      a=X;c=Y;h=R
    }
  }
  return bands
}
const kneeArcs=kneeVilli();
function kneeFold(X,Y,dF,back,med,gout){
  // Keep a vascular layer between the villi and the collateral ligament,
  // even where the femur comes very close to the capsule.
  const x=med?X:199-X,
    w=1.15*sstep(1244.5,1251,Y),
    turn=0.094*(vnoise(Y*2.3,med?5:9,700)-0.5)+0.035*(vnoise(Y*7,3,700)-0.5);
  let base=sMax(dF-0.03-w+turn,0.148-back+turn,0.13);
  // The recess narrows into the attachment at the meniscus. Let the
  // lining turn down beside the cartilage, leaving a film of fluid.
  if(Y>1259)base=sMin(base,68.78-x+turn,0.18);
  // The lateral capsule sits farther out. Carry the roots with it.
  const u=med?x:x+0.53*sstep(1255.7,1248.4,Y)+0.1*sstep(1256,1254,Y),
    v=med?Y:Y+0.125*sin(2.7*Y+1.7*x),
    a=kneeArcs[floor(v*4)-4992];
  if(a&&base<0.32){
    let fold=-1;
    for(let i=0;i<a.length;i++){
      const p=a[i],dx=u-p[0],dy=v-p[1],t=mx(0,mn(p[5],dx*p[3]+dy*p[4]));
      fold=mx(fold,p[2]+p[6]*t-hyp(dx-t*p[3],dy-t*p[4]))
    }
    base=sMax(base,fold,0.097)
  }
  if(abs(base)<0.29)base+=0.031*(vnoise(x*6,Y*5,707)-0.5)+0.011*(vnoise(x*22,Y*19,708)-0.5);
  if(gout){
    // As the tophus fills this recess, the villi are flattened against
    // the capsule. Leave a cleft around the exposed face of the mass.
    const d=-goutDepth(X*1000,Y*1000,true)/1000;
    base=sMax(0.053-back,sMin(base,d-0.062-0.095*sstep(0.15,0.58,d+back),0.19),0.06)
  }
  return base
}
// Loose vascular tissue in the recess grades into the collagen of the
// capsule. Follow the curve of the condyle and progressively admit fewer
// fat cells along that border and near the meniscal attachment.
function kneeLoose(x,y,dF){
  if(dF>3.81||y>1262430)return 0;
  return dF<1.73&&y<1260670?1:
    sstep(3.51,2.03,dF+0.59*(vnoise(x/455,y/330,710)-0.5))*sstep(1262430,1260670,y)
}
function kneeSide(x,y,px,K,dF,back,med,gout,depth){
  if(depth<0){gLab='Joint cavity';oE+=0.015;return}
  // Test each adipocyte at its centre against the same folded surface.
  if(depth>0.032&&back>0.012&&y>1248000&&y<1262540&&dF<3.94){
    fatSeed(x,y,10);
    const cx=fcX,cy=fcY,b=back+K.s*(med?1:-1)*(cx-x)/1000;
    if(b>0.078&&vnoise(cx/420,cy/420,697)>0.4){
      const df=-K.dF(cx/1000,cy/1000),u=med?K.s*cx/1000:199-K.s*cx/1000;
      if(h2(fcI,fcJ,711)<kneeLoose(cx,cy,df)&&
          (cy<1260500||kneeAttachment(cx,cy,u,cy/1000)<-1.08)&&
          kneeFold(K.s*cx/1000,cy/1000,df,b,med,gout)>0.103){
        // At low power include the stroma between rounded corners
        // in the mean tone of each patch of fat.
        if(px>=30){gLab='Subsynovial fat';fat(x,y,px);oE+=0.034;oH+=0.004}
        else fatIn(x,y,px,'Subsynovial fat',synStroma);
        return}}
  }
  const loose=kneeLoose(x,y,dF);
  if(loose===1){synovium(x,y,px,mn(depth,0.16));return}
  gLab='Joint capsule';fibro(x,y,px,0.74,701);
  if(loose){
    const e=oE,h=oH;
    oE=oH=0;synovium(x,y,px,mn(depth,0.16));
    oE=mix(e,oE,loose);oH=mix(h,oH,loose);oR*=loose;
    if(loose<0.5)gLab='Joint capsule'
  }
}
// Cross-cut bundles and their radial ties interleave with wavy capsular
// fibres over a broad vascular rim. The attachment curves away from the
// free faces and is narrower towards the upper synovial reflection.
function kneeAttachment(x,y,u,Y){
  return u-68.6-0.066*(Y-1264)*(Y-1264)
    +0.57*(vnoise(x/1210,y/680,704)-0.5)+0.39*(vnoise(x/770,y/154,712)-0.5)
}
function kneeRim(x,y,px,K,u,Y,dF,med,depth){
  const w=sstep(-0.74,0.92,kneeAttachment(x,y,u,Y)+0.31*(vnoise(x/230,y/71,714)-0.5))
    *sstep(1260.75,1261.8,Y);
  let e=0,h=0,r=0,lab='';
  if(w<1){
    kneeSide(x,y,px,K,dF,1.5,med,false,depth);
    if(!w)return;
    e=oE;h=oH;r=oR;lab=gLab;oE=oH=oR=0
  }
  gLab=med?'Medial meniscus':'Lateral meniscus';meniscusT(x,y,px,u-68.6,depth);
  if(w<1){
    oE=mix(e,oE,w);oH=mix(h,oH,w);oR=mix(r,oR,w);
    if(w<0.5)gLab=lab
  }
}
// The fluid probe follows the same faces as the section. Return the
// clearance in mm at a proposed cell centre, without drawing tissue.
function kneeJoint(x,y,px,d,o,fluidProbe){
  const K=o.K,X=x/1000,Y=y/1000,xl=K.s*X,dF=-K.dF(X,Y),dT=-K.dT(X,Y);   // mm outside each bone
  if(dF<=0||dT<=0)return false;
  const med=xl<99.5,wF=kneeCart(K,X,Y,true),wT=kneeCart(K,X,Y,false),tF=KFT*wF,tT=(med?KTT:KTT+0.25)*wT;
  if(fluidProbe&&(dF<=tF||dT<=tT))return 0;
  if(dF<tF&&(dT>=tT||dF*tT<dT*tF)){artCart((med?0:9e5)+atan2(xl-(med?81:118),Y-1240)*24000,(tF-dF)*1000,tF*1000,px);return}
  if(dT<tT){artCart(3e6+xl*1000,(tT-dT)*1000,tT*1000,px);return}
  const g1=dF-tF,g2=dT-tT;   // mm from the surface of each cartilage (or of the bone, beyond the cartilage's edge)
  const u=med?xl:199-xl;  // mm, increasing from the capsule towards the centre of the knee
  if(u>67&&u<79.3&&Y>1260.75&&Y<1274){
    // Follow both cartilages. At the inner edge turn the faces into a
    // rounded lip, measuring along the joint as well as across the gap.
    if(u>70.75){
      const gs=g1+g2,lip=mx(0,u-(med?75.48:76.8)),
        depth=0.5*gs-0.135-0.082*sstep(1.9,0.8,gs)-hyp(0.5*(g1-g2),0.72*lip);
      if(fluidProbe)return mn(-depth,mn(g1,g2));
      if(depth<=0){gLab='Joint cavity';oE+=0.015;return}
      gLab=med?'Medial meniscus':'Lateral meniscus';meniscusT(x,y,px,u-68.6,depth);return
    }
    // Bring the lining smoothly onto the upper rim. The lower fluid
    // cleft narrows where the capsule joins the tibial plateau.
    const upper=Y<1262.6?mix(kneeFold(xl,Y,dF,1.5,med,false),g1-0.135,sstep(1260.75,1262.6,Y)):g1-0.135,
      depth=mn(upper,g2-0.135*sstep(67,68.91,u));
    if(fluidProbe)return mn(-depth,mn(g1,g2));
    if(depth<=0){gLab='Joint cavity';oE+=0.015;return}
    kneeRim(x,y,px,K,u,Y,dF,med,depth);return
  }
  if(g1+g2<1.1||(g1<0.1&&wF>0.25)||(g2<0.1&&wT>0.25)){
    if(fluidProbe)return mn(g1,g2);
    // (from far off a cleft thinner than a pixel is left out, and its place goes to the cartilage beside it, instead of showing as a broken line)
    if(px>160&&(g1+g2>=1.1||(g1+g2)*1000<0.6*px)){gLab='Articular cartilage';oE+=KCE;oH+=KCH;return}
    gLab='Joint cavity';oE+=0.015;return}
  const cen=med?xl-83.2:116.8-xl;
  if(cen>0&&Y>1246&&Y<1271){ // between the condyles: the cruciate ligaments, crossing, in fat and synovial membrane
    const db=mn(dF,dT);
    // (each a band that bows a little and spreads where it meets the bone)
    let ex=100.6-93.6,ey=1266.8-1251,l=hyp(ex,ey),t=((xl-93.6)*ex+(Y-1251)*ey)/(l*l),n=(ex*(Y-1251)-ey*(xl-93.6))/l-0.7*sin(PI*t),e=2*c01(t)-1;
    if(abs(n)<1.95*(1+0.3*e*e*e*e)+0.12*vnoise(t*l/1.6,K.s,702)){if(fluidProbe)return 0;ligamentT(t*l*1000,n*1000+5000,px,db,'Posterior cruciate ligament');return}
    ex=97-105.4;ey=1266.4-1251.4;l=hyp(ex,ey);t=((xl-105.4)*ex+(Y-1251.4)*ey)/(l*l);n=(ex*(Y-1251.4)-ey*(xl-105.4))/l-0.55*sin(PI*t);e=2*c01(t)-1;
    if(abs(n)<1.6*(1+0.3*e*e*e*e)+0.12*vnoise(t*l/1.6,K.s,703)){if(fluidProbe)return 0;ligamentT(t*l*1000+40000,n*1000+5000,px,db,'Anterior cruciate ligament');return}
    // Round the intercondylar fat pad into the fluid, following both
    // articular faces. Near the tip the two gap gradients nearly cancel.
    // Measure the end in mm along its normal, not as half the total gap.
    const face=mn(wF>0.25?g1-0.1:9,wT>0.25?g2-0.1:9),
      end=med?0.98*(xl-88.373)-0.2*(Y-1265.2):0.997*(113.012-xl)-0.075*(Y-1265.75),
      r=0.48,depth=mn(face,end)<r?r-hyp(mx(0,r-face),mx(0,r-end)):mn(face,end);
    if(fluidProbe)return mn(-depth,mn(g1,g2));
    if(depth<0){gLab='Joint cavity';oE+=0.015;return}
    synovium(x,y,px,depth);return}
  if(fluidProbe)return 0;
  // the side of the joint: the fibrous capsule (on the medial side the collateral ligament is its outer layer; on the lateral side the ligament stands clear of it), and inside that the synovial membrane
  if(Y<1237||Y>1316)return false;
  // The upper attachment of the fibular collateral ligament lies against the epicondyle.
  // Give it precedence over the capsule here so no strip of capsule separates it from bone.
  let underLCL=false;
  if(!med&&xl>132&&Y<1288){
    const dl=plDist(KLCL,xl,Y),sl=plS;
    if(dl<1.1){ligamentT(sl*1000+2e5,plN*1000+5000,px,Y<1246?dF:Y>1278?sdf(K.head,X,Y):1,'Lateral collateral ligament');return}
    underLCL=xl<plX&&sl>0.5&&sl<KLCLL-0.5;
    // There is only a thin layer of connective tissue between the ligament and the deep fascia.
    if(xl>plX&&Y<1285.5&&dl<1.1+3*sstep(1248,1253,Y)){
      wallAt(x,y,X,Y);
      if(-gDb*1000<wSk+wFt+WFW+iliotibialWidth(Y))return false;
      gLab='Loose connective tissue';fibro(x,y,px,0.51,709);return}}
  const dc=plDist(med?KMCL:KCAP,xl,Y),sc=plS,Lc=med?KMCLL:KCAPL,hw=med?1.05:0.7*sstep(0,5,sc)*sstep(Lc,Lc-5,sc),inside=(med?xl>plX:xl<plX)&&sc>0.3&&sc<Lc-0.3;
  // The medial attachment broadens over the tibial cortex below the capsule.
  if(dc<hw||med&&inside&&dc<hw+sstep(1296,1299,Y)){
    if(med)ligamentT(sc*1000,plN*1000+5000,px,Y<1247?dF:Y>1299?dT:1,'Medial collateral ligament');
    else{gLab='Joint capsule';fibroL(sc*1000,plN*1000+5000,px,0.8)}
    return}
  if(!inside){
    if(underLCL){synovium(x,y,px,1);if(gLab==='Subsynovial tissue')gLab='Loose connective tissue';else if(gLab==='Subsynovial fat')gLab='Adipose tissue';return}
    return false}
  // On the sides of the joint the free lining follows the villi, then
  // reflects onto bare bone. It stops short of the articular cartilage.
  if(Y>1244.5&&Y<1263&&dF<3.95){
    if(dF<0.03&&wF===0){synovium(x,y,px,dF*0.86);return}
    const gout=med&&K.s>0&&px<390&&pathOn('gout')&&Y>1252&&Y<1259,
      sI=kneeFold(xl,Y,dF,dc-hw,med,gout);
    kneeSide(x,y,px,K,dF,dc-hw,med,gout,sI);return}
  gLab='Joint capsule';fibro(x,y,px,0.74,701);
}

// Proximal tibiofibular joint. The head meets the oblique facet of the lateral tibial condyle.
// The fibular collateral ligament attaches to the head, outside the small joint's capsule.
function upperFibula(){
  const head=SP([[125,1293.45],[128.5,1289.95],[132,1286.45],[134,1284.55],[136.1,1283.8],
    [138.1,1285.8],[138.6,1291.5],[137.3,1301],[136.3,1308],[133.6,1313],[127.4,1313],
    [125,1306],[123.9,1301],[123.6,1296.5]],4,false,0.16);
  const cap=SP([[121.1,1296.4],[121.9,1290.5],[128.6,1283.1],[133,1282.1],[134.8,1285.7],
    [129.4,1292.8],[124.6,1296.9]],2,false,0.14);
  return {head,cap}}
function tfCover(d){return sstep(-0.6,-1.8,d)}
function addUpperFibula(K,fib,tf){
  const head=K.head=K.s>0?tf.head:mirS(tf.head),shaft=fib.sh,old=fib.fn;
  const end=(x,y,px,d,o)=>{
    if(y>1318000)return old(x,y,px,d,o);
    const X=x/1000,Y=y/1000,dep=mx(-sdf(shaft,X,Y),-sdf(head,X,Y)),c=sdf(K.cap,X,Y);
    const bare=mx(sstep(0,-0.5,c),sstep(1286,1285,Y)*sstep(134,134.6,K.s*X)*sstep(137.8,137.2,K.s*X));
    bone(x,y,px,dep+0.07*bare,1,0,1,dep===-d?o.sh:null);
    if(tfCover(c)>0.5&&gLab==='Cortical bone')gLab='Subchondral bone'};
  fib.fn=end;
  NEW(add('Fibula',head,0,end));
  NEW(add('Proximal tibiofibular joint',K.cap,0,tfJoint,{K}))}
function tfJoint(x,y,px,d,o){
  const K=o.K,X=x/1000,Y=y/1000,dh=sdf(K.head,X,Y),dt=-K.dT(X,Y);
  const t=0.5*(mn(dh+dt,1.18)-0.085)*tfCover(d),g=mn(dh,dt)-t;
  if(g<0){artCart((dh<dt?5e5:0)+(K.s*X-Y)*707.107,-g*1000,t*1000,px);return}
  if(d>-0.5){gLab='Joint capsule';fibroP(x,y,px,0.8,o.sh,-d*1000);return}
  if(g>0.09){synovium(x,y,px,g-0.09);return}
  gLab='Joint cavity';oE+=0.015}
