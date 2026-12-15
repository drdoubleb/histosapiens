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
function artCart(a,b,T,px,whole){
  const f=b/T,tm=artMark(a);gLab='Articular cartilage';
  let E=mix(0.36,0.2,sstep(0,0.22,f))+0.3*sstep(7,0,b),H=mix(0.16,0.46,sstep(0.02,0.55,f));
  if(f>tm){gLab='Calcified cartilage';E=0.34;H=0.56}
  H+=0.45*line((f-tm)*T,1.8,px)*det(px,2,9);   // the tidemark
  if(px<30){const d=det(px,6,30);let dx=0,dy=0,ra=0,rb=0,on=false;
    if(f<0.1){voro(a/2.6,b,13,0.8,672);on=h2(vI,vJ,673)<0.7;dx=vDx*2.6;dy=vDy;ra=7.5;rb=2}                       // flat cells, parallel to the surface
    else if(f<0.38){voro(a,b,38,0.85,674);const h=h2(vI,vJ,675),an=h*17,ca=cos(an),sa=sin(an);on=h<0.85;        // rounder cells, singly and in pairs
      dx=vDx*ca+vDy*sa;dy=vDy*ca-vDx*sa;if(h<0.4)dx=abs(dx)-5.5;ra=5.6;rb=4.6}
    else if(f<tm){voro(a,b/3.4,40,0.8,676);const h=h2(vI,vJ,677),n=3+floor(3.99*h),yy=vDy*3.4,j=mx(-(n-1)/2,mn((n-1)/2,Math.round(yy/13-(n&1?0:0.5))+(n&1?0:0.5)));   // columns
      on=true;dx=vDx;dy=yy-j*13;ra=6.2;rb=4.8}
    else{voro(a,b,46,0.85,678);on=h2(vI,vJ,679)<0.45;dx=vDx;dy=vDy;ra=4.6;rb=4}
    // At the shoulder and hip keep a lacuna only where it fits within its zone. In the middle zone test
    // both members of a pair together. At the tidemark allow for its slope across the width of the cell.
    if(whole&&on){
      if(f<0.1){const z=b-vDy;on=z>2&&z<0.1*T-2}
      else if(f<0.38){const z=b-vDy,e=h2(vI,vJ,675)<0.4?11.2:5.6;on=z>0.1*T+e&&z<0.38*T-e}
      else{const z=b-dy,m=T*artMark(a-dx);on=f<tm?z>0.38*T+5&&z<m-9:z>m+8&&z<T-4}}
    if(on){const q=hyp(dx/ra,dy/rb);H+=0.26*sstep(2,1,q)*d*(f>tm?0.3:1);   // territorial matrix
      const lac=aa((1-q)*rb,px)*d;
      if(lac>0){E=mix(E,0.05,lac);H=mix(H,0.02,lac);
        {const cc=aa((1-hyp(dx/(ra*0.66),dy/(rb*0.66)))*rb*0.6,px);E+=0.42*cc*lac;H+=nucl(dx,dy,mn(2.5,ra*0.4),mn(2.2,rb*0.45),1,0,px,2,0.3)*lac}}}}
  oE+=E;oH+=H;
}
// A meniscus: fibrocartilage. Most of its collagen runs round the joint, so here its bundles are cut across; sheets of fibres that run in from the rim tie
// them together. Round cells in lacunae lie between the bundles.
function meniscusT(x,y,px,rim){ // rim: mm in from where it is bound to the capsule. Only that outer part has vessels
  if(px<8&&rim<2.8){voro(x,y,95,0.9,685);if(h2(vI,vJ,686)<0.3*sstep(2.8,1.2,rim)&&vF<5.8){const lab=gLab;gLab='Capillary';if(vF>4.2){oE+=0.3;oH+=0.5}else{oE+=0.07;oR+=rbcM(x,y,px,687,0.8)*1.4}return}}
  let E=0.8,H=0.05;
  if(px<40){const d=det(px,8,40);voroB(x,y,110,0.8,681);
    E*=1-0.3*line(vB,1.6,px)*d;E*=1+0.16*(vnoise(x/3.2,y/3.2,682)-0.5)*det(px,1,5);
    if(px<8){voro(x,y,52,0.9,683);const w=det(px,2.5,8);
      if(h2(vI,vJ,684)<0.42){const q=hyp(vDx/5.2,vDy/4.4);E=mix(E,0.12,aa((1-q)*4.4,px)*w);H=mix(H,nucl(vDx,vDy,2.7,2.4,1,0,px,1.9,0.3),w)}else H*=1-0.4*w}}
  oE+=E;oH+=H;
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
function synCap(x,y){
  const X=x/60,Y=y/60,i=floor(X),j=floor(Y),u=X-i,v=Y-j;
  if(u<0.05||u>0.95||v<0.05||v>0.95){
    voro(x,y,60,0.9,694);return h2(vI,vJ,695)<0.4?vF:60}
  if(h2(i,j,695)>=0.4)return 60;
  const h=hi(i,j,694);
  return 60*hyp(0.5+((h&65535)/65536-0.5)*0.9-u,0.5+((h>>>16)/65536-0.5)*0.9-v)}
// Synovial tissue. sI: mm in from its free surface. An intima of plump cells a few deep, with no basement membrane under it; a loose, vascular
// subintima; and, deeper, fat.
function synovium(x,y,px,sI,localFat,rim){
  if(sI<0.026){gLab='Synovial membrane';oE+=0.42;oH+=0.06;cellsN(x,y,px,6.6,0.85,2.5,1.9,0.3,693);return}
  if(px<8&&sI>0.04){const r=synCap(x,y);if(r<5.8){gLab='Capillary';if(r>4.2){oE+=0.3;oH+=0.5}else{oE+=0.07;oR+=rbcM(x,y,px,696,0.8)*1.4}return}}
  if(sI>0.16){if(px>=30&&!localFat){gLab='Subsynovial tissue';oE+=0.165;oH+=0.033;return}   // (from far off: the mean of its fat and of the tissue between)
    // In a broad fold, find the cell centre first. Only a fat cell seen close up needs the rounded outline.
    let cx,cy;
    if(localFat){voro(x,y,84,0.9,11);cx=x-vDx;cy=y-vDy}
    else{fatSeed(x,y);cx=fcX;cy=fcY}
    if(vnoise(cx/420,cy/420,697)>0.4&&(!rim||sdf(rim,cx/1000,cy/1000)>0.24)){gLab='Subsynovial fat';fat(x,y,px);return}}
  gLab='Subsynovial tissue';fibro(x,y,px,0.4,698);cellsN(x,y,px,15,0.35,2.3,1.9,0.2,699);
}
// Each runs from bone to bone and thins to nothing where it is attached.
const KMCL=[65.9,1238.5,64.9,1245,64.4,1254,64.2,1263,63.9,1272,63.9,1282,64.6,1292,65.9,1302,68,1312.5],KCAP=[133.7,1238.5,134.5,1245,134.5,1254,134.2,1262,135,1272,134.4,1280,131.8,1288,129.6,1294.5],
  KLCL=[133.9,1239,135.6,1246,136.8,1257,137.2,1272,136.2,1288,134.4,1301];
function plLen(P){let l=0;for(let i=0;i+3<P.length;i+=2)l+=hyp(P[i+2]-P[i],P[i+3]-P[i+1]);return l}
const KMCLL=plLen(KMCL),KCAPL=plLen(KCAP),KLCLL=plLen(KLCL);
function kneeVil(Yu){ // the recess beside a condyle: how far across it a villus of the synovial membrane reaches at this level (0 to 0.85)
  const q=Yu/430,k=floor(q),h=h2(k,3,700),ph=(q-k-0.5-0.25*(h2(k,4,700)-0.5))*2.9;return h<0.75?(0.25+0.6*h/0.75)*Math.pow(mx(0,1-ph*ph),0.4):0;
}
function kneeJoint(x,y,px,d,o){
  const K=o.K,X=x/1000,Y=y/1000,xl=K.s*X,dF=-K.dF(X,Y),dT=-K.dT(X,Y);   // mm outside each bone
  if(dF<=0||dT<=0)return false;
  const med=xl<99.5,wF=kneeCart(K,X,Y,true),wT=kneeCart(K,X,Y,false),tF=KFT*wF,tT=(med?KTT:KTT+0.25)*wT;
  if(dF<tF&&(dT>=tT||dF*tT<dT*tF)){artCart((med?0:9e5)+atan2(xl-(med?81:118),Y-1240)*24000,(tF-dF)*1000,tF*1000,px);return}
  if(dT<tT){artCart(3e6+xl*1000,(tT-dT)*1000,tT*1000,px);return}
  const g1=dF-tF,g2=dT-tT;   // mm from the surface of each cartilage (or of the bone, beyond the cartilage's edge)
  const per=med?79.3-xl:xl-119.7,rim=(med?xl-68.6:130.4-xl)-0.5*(vnoise(y/700,K.s,704)-0.5);   // mm outside the inner edge of a meniscus, and inside its rim (an uneven line, where it is bound to the capsule)
  if(per>0&&rim>0&&Y>1250&&Y<1274){
    const gs=g1+g2,dm=mn(sstep(0.7,1.8,gs)*(gs*0.5-0.1)-abs(g1-g2)*0.5-0.035,mn(mn(per*0.6,rim),5.4-g2));   // (towards its free edge it thins to nothing in the middle of the gap)
    if(dm>0){gLab=med?'Medial meniscus':'Lateral meniscus';meniscusT(x,y,px,rim);return}}
  if(g1+g2<1.1||(g1<0.1&&wF>0.25)||(g2<0.1&&wT>0.25)){
    // (from far off a cleft thinner than a pixel is left out, and its place goes to the cartilage beside it, instead of showing as a broken line)
    if(px>160&&(g1+g2>=1.1||(g1+g2)*1000<0.6*px)){gLab='Articular cartilage';oE+=KCE;oH+=KCH;return}
    gLab='Joint cavity';oE+=0.015;return}
  const cen=med?xl-83.2:116.8-xl;
  if(cen>0&&Y>1246&&Y<1271){ // between the condyles: the cruciate ligaments, crossing, in fat and synovial membrane
    const db=mn(dF,dT);
    // (each a band that bows a little and spreads where it meets the bone)
    let ex=100.6-93.6,ey=1266.8-1251,l=hyp(ex,ey),t=c01(((xl-93.6)*ex+(Y-1251)*ey)/(l*l)),n=(ex*(Y-1251)-ey*(xl-93.6))/l-0.7*sin(PI*t),e=2*t-1;
    if(abs(n)<1.95*(1+0.3*e*e*e*e)+0.12*vnoise(t*l/1.6,K.s,702)){ligamentT(t*l*1000,n*1000+5000,px,db,'Posterior cruciate ligament');return}
    ex=97-105.4;ey=1266.4-1251.4;l=hyp(ex,ey);t=c01(((xl-105.4)*ex+(Y-1251.4)*ey)/(l*l));n=(ex*(Y-1251.4)-ey*(xl-105.4))/l-0.55*sin(PI*t);e=2*t-1;
    if(abs(n)<1.6*(1+0.3*e*e*e*e)+0.12*vnoise(t*l/1.6,K.s,703)){ligamentT(t*l*1000+40000,n*1000+5000,px,db,'Anterior cruciate ligament');return}
    synovium(x,y,px,mn(mn(wF>0.25?g1-0.1:9,wT>0.25?g2-0.1:9),(g1+g2-1.1)*0.5));return}
  // the side of the joint: the fibrous capsule (on the medial side the collateral ligament is its outer layer; on the lateral side the ligament stands clear of it), and inside that the synovial membrane
  if(Y<1237||Y>1316)return false;
  const dc=plDist(med?KMCL:KCAP,xl,Y),sc=plS,Lc=med?KMCLL:KCAPL,hw=(med?1.05:0.7)*sstep(0,5,sc)*sstep(Lc,Lc-(med?9:5),sc),inside=(med?xl>plX:xl<plX)&&sc>0.3&&sc<Lc-0.3;
  if(dc<hw){if(med)ligamentT(sc*1000,plN*1000+5000,px,mn(dF,dT)+(sc>8&&sc<Lc-16?1:0),'Medial collateral ligament');else{gLab='Joint capsule';fibroL(sc*1000,plN*1000+5000,px,0.8)}return}
  if(!inside){
    if(med)return false;
    const dl=plDist(KLCL,xl,Y),sl=plS;if(dl<1.1*sstep(0,5,sl)*sstep(KLCLL,KLCLL-5,sl)){ligamentT(sl*1000+2e5,plN*1000+5000,px,mn(dF,dT)+(sl>6&&sl<KLCLL-6?1:0),'Lateral collateral ligament');return}
    if(xl<plX&&sl>0.5&&sl<KLCLL-0.5&&xl>133.5){synovium(x,y,px,1);if(gLab==='Subsynovial tissue')gLab='Loose connective tissue';else if(gLab==='Subsynovial fat')gLab='Adipose tissue';return}   // fat between the capsule and the ligament
    return false}
  if(Y>1300)return false;
  // inside the capsule. Beside each condyle, above the meniscus, a recess of the joint cavity: bone on one side, and on the other the synovial membrane, thrown into villi
  if(Y<1263&&dF<2.6){const w=1.15*sstep(1244.5,1251,Y);
    if(w>0.01){const Yu=y,B=0.03+w*(1-kneeVil(Yu)),sl=(w*(kneeVil(Yu-6)-kneeVil(Yu+6)))/0.012;
      if(dF<0.03){gLab='Synovial membrane';oE+=0.42;oH+=0.06;cellsN(x,y,px,6.6,0.85,2.5,1.9,0.3,693);return}
      if(dF<B){gLab='Joint cavity';oE+=0.015;return}
      const sI=(dF-B)/sqrt(1+sl*sl);if(sI<0.5||dc>hw+0.25){synovium(x,y,px,sI);return}}}
  gLab='Joint capsule';fibro(x,y,px,0.74,701);
}
