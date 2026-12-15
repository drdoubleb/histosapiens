// ===== the hand and wrist: small bones, synovial joints between them, tendons in their sheaths, the soft tissue of hand and fingers =====
// A bone of the hand. o.ax: for a tubular bone, its axis (base x, y, unit vector, length; mm), along which a shaft of thick cortex and fatty
// marrow (o.ct) gives way towards each end to a thin shell round spongy bone (o.ct0); a carpal bone is that thin shell throughout. Where it meets
// another bone at a joint (o.nb: the bones it meets) its surface has no periosteum: under the articular cartilage the subchondral plate, and
// beyond the cartilage, within the joint, synovial membrane over bare bone (that is drawn by the joint).
let hbS=0;   // across the surface nearest a point inside a bone: the width of the joint there, mm (large where there is none)
function hGap(nb,X,Y,dep){let e=1e9;for(let i=0;i<nb.length;i++){const q=nb[i];if(X<q.bx0-HBB||X>q.bx1+HBB||Y<q.by0-HBB||Y>q.by1+HBB)continue;const v=sdf(q,X,Y);if(v<e)e=v}hbS=e-dep;return hbS}
// A long bone of the arm (humerus, radius, ulna) is its shaft, as it always was, and at each end where it meets the bones of a joint, an end of its
// own (o.E: for each end {sh: its outline, fr: the frame it is laid out in, s: the side, sg: +1 if it lies towards +v in that frame, -1 if
// towards -v, vc: the level, v in the frame, where it takes over from the shaft}). Within 12 mm of that level the shaft and the end are drawn as
// one bone: the shaft (o.sh2) up to the level, the end beyond it, their outlines joined. The shaft's organ keeps its own function (limbShaft)
// for the rest of its length, so that a shaft costs nothing more away from its ends; each end is an organ of its own after it.
// (How near a point is to an end is a linear function of X and Y for each end, kept as three numbers in K. It is asked once for a tile, in
// cull() (o.tcl), and only a tile that reaches within 12.5 mm of an end asks it again for each point: a shaft costs nothing more away from its
// ends. Where that test and hBone's round differently, both draw the shaft alike, so no pixel depends on its tile.)
function limbShaft(o){const sh=o.sh,ct=o.ct,c0=mn(o.ct,1),red=o.red,l0=o.l0,l1=o.l1,E=o.E,K=new Float64Array(E.length*3);let near=true;
  for(let i=0;i<E.length;i++){const q=E[i],F=q.fr;K[i*3]=q.sg*q.s*F.n;K[i*3+1]=q.sg*F.c;K[i*3+2]=-q.sg*(F.x*F.n+F.y*F.c+q.vc)}
  o.tcl=(oo,cx,cy,R)=>{near=false;for(let i=0;i<K.length;i+=3)if(K[i]*cx+K[i+1]*cy+K[i+2]>=-12.5-R){near=true;break}};   // (the distance changes by 1 mm a mm)
  return (x,y,px,d,oo)=>{const X=x/1000,Y=y/1000;
    if(near)for(let i=0;i<K.length;i+=3)if(K[i]*X+K[i+1]*Y+K[i+2]>=-12.5)return hBone(x,y,px,d,oo);
    const u=(Y-l0)/(l1-l0),m=sstep(0.1,0.3,u)*sstep(0.9,0.7,u);bone(x,y,px,-d,mix(c0,ct,m),red,1-0.92*m,sh)}}
function hBone(x,y,px,d,o){
  const X=x/1000,Y=y/1000;let dep=-d,m,shp=o.sh,e=null;
  if(o.E){const u=(Y-o.l0)/(o.l1-o.l0),E=o.E;m=sstep(0.1,0.3,u)*sstep(0.9,0.7,u);
    let w=-1e9;e=E[0];for(let i=0;i<E.length;i++){const q=E[i];fLoc(q.fr,q.s,X,Y);const v=q.sg*(hV-q.vc);if(v>w){w=v;e=q}}
    if(w<-12){if(o.sh!==o.sh2)return false;bone(x,y,px,dep,mix(mn(o.ct,o.ct0),o.ct,m),o.red,1-0.92*m,shp);return}   // (the shaft, as it was)
    dep=w<0?mx(mn(-sdf(o.sh2,X,Y),-w),-sdf(e.sh,X,Y)):-sdf(e.sh,X,Y);shp=null;if(dep<=0)return false;
    // an end with hollows in it (e.hol: the fossae of the humerus): the bone ends at a hollow's wall, with its cortex round it, and what
    // lies in the hollow is an organ of its own. (A hollow's shape measures distance 3 mm out: beyond 2.5 the bone does not look at it.)
    if(e.hol)for(let i=0;i<e.hol.length;i++){const q=sdf(e.hol[i],X,Y);if(q<=0)return false;if(q<dep&&q<2.5)dep=q}}
  else{const A=o.ax,t=A?((X-A[0])*A[2]+(Y-A[1])*A[3])/A[4]:0.5;m=A?sstep(0.1,0.3,t)*sstep(0.86,0.68,t):0}
  let cw=0;
  if(dep<1.5){const g=hGap(o.E&&e.nb?e.nb:o.nb,X,Y,dep);cw=g<HJC?1:0}   // (an end that brings its own list of the bones it meets, e.nb, is asked about those alone: near the elbow the radius and ulna are no joint to each other's shafts)
  bone(x,y,px,dep+0.07*cw,mix(mn(o.ct,o.ct0),o.ct,m),o.E?o.red:0,1-0.92*m,cw?null:shp);
  if(cw&&hbS<HJ2&&gLab==='Cortical bone')gLab='Subchondral bone';
}
// ----- small synovial joints -----
// Between two bones A and B, take dA and dB, the distances from a point to each (mm, outside them). Their sum S is the width of the joint across
// the point: as wide as the gap between the bones where their surfaces face each other, wider towards the margins where they part. Articular
// cartilage covers each surface as far as the gap is narrow, each taking half of it but for a cleft of HJK; where the surfaces part it thins and
// ends (S from HJ1 to HJ2). The capsule is the line S = HJC: it leaves each bone where the other is that far off, a little beyond the edge of the
// cartilage, and its inner side, and any bare bone within it, is lined by synovial membrane; between lies the joint cavity, a cleft that opens
// into a small recess at each margin. A disc of fibrocartilage (fc: its name) takes its half as
// fibrocartilage, so that it runs on from the hyaline cartilage of the bone it is bound to.
const HJK=0.06,HJ1=2.2,HJ2=3.0,HJC=3.6;
const HJT=(S)=>S<HJ1?S-HJK:(HJ1-HJK)*sstep(HJ2,HJ1,S);   // how much of the width is cartilage
let hjA=-1,hjB=-1,hjC=-1,hjDA=0,hjDB=0,hjDC=0;
function hNear(L,X,Y,m){let dA=1e9,dB=1e9,dC=1e9,a=-1,b=-1,c=-1;   // the two nearest of a list of bones (and the third); m: how far out of its box a bone is asked
  for(let i=0;i<L.length;i++){const q=L[i].sh;if(X<q.bx0-m||X>q.bx1+m||Y<q.by0-m||Y>q.by1+m)continue;const v=sdf(q,X,Y);
    if(v<dA){dC=dB;c=b;dB=dA;b=a;dA=v;a=i}else if(v<dB){dC=dB;c=b;dB=v;b=i}else if(v<dC){dC=v;c=i}}
  hjA=a;hjB=b;hjC=c;hjDA=dA;hjDB=dB;hjDC=dC}
// A joint organ: o.L, the bones; o.cT, the thickness of the capsule; o.lig, the name of the capsule at the sides (collateral ligaments); o.fr and
// o.a: the frame it is laid out in, and the angle in it along which the capsule's fibres run;
// o.fill(X, Y): true where what lies between bones beyond their capsules is ligament (within the carpus). o.nm(A, B): the joint's name.
function hJoint(x,y,px,d,o){
  const X=x/1000,Y=y/1000;hNear(o.L,X,Y,o.bb);if(hjB<0)return false;
  let A=o.L[hjA],Bo=o.L[hjB],dA=hjDA,dB=hjDB;
  if(dA<=0)return false;
  // beside a thin member that hugs a bone (A.hug: the annular ligament round the radial head), a point on its far side is as near the two as one
  // between them. Between them the two distances differ by no more than the gap; beyond the member the bone is further than the member by the
  // gap and the member's thickness, more than A.tk. There the pair does not count, and the joint is between the member and the third (as at the
  // upper end of the annular ligament, between it and the capitulum; beside it, the third is far, and the joint draws nothing).
  // Above the member's end, where both are about as far, the joint is likewise between the member and the third if the third is the nearer of
  // the two outside their gap (there the capsule runs from the annular ligament up to the humerus); below it, where the third is far, the pair
  // stands (the capsule closing the recess round the neck of the radius).
  if(A.thin&&Bo.id===A.hug&&(dB-dA>A.tk||(dA+dB>HJC&&hjDC<dB))){if(hjC<0)return false;Bo=o.L[hjC];dB=hjDC;hjDC=1e9}
  const S=dA+dB;
  // where a third bone is about as near, as where three meet, the space between them is closed on every side: there is no margin for a
  // capsule to close, and the line where it would lie is moved out of reach (smoothly, so that it bends away rather than stops)
  const hc=HJC+6*sstep(1.2,0.4,hjDC-dB)*sstep(o.rc1,o.rc0,hjDC);   // (and only where the third is near: o.rc1 to o.rc0, within the reach of every bone's distance)
  if(S>hc+o.cT+(o.uni?0.5:0)){if(o.fill&&o.fill(X,Y)){gLab='Interosseous ligament';fibro(x,y,px,0.82,741);return}return false}
  // a capsule of one thickness (o.uni, the elbow): cT is then twice its thickness in mm, not its width in units of S, which grows with distance as
  // fast as the two bones' distances together (see the synovial membrane below): where they part slowly, as in the lateral recess of the elbow,
  // the capsule would otherwise swell into a block
  // (and its outer edge rounds the corner where the second-nearest bone changes: the width there is taken from a smooth minimum of the second
  // and third, as where the radial head gives way to the annular ligament round it in the lateral recess)
  if(o.uni&&S>hc){sdfD(A.sh,X,Y,dA);const gx=sgX,gy=sgY;sdfD(Bo.sh,X,Y,dB);if(dA+sMin(dB,hjDC,1.5)>hc+o.cT*0.5*mx(0.3,hyp(gx+sgX,gy+sgY)))return false}
  gOrg=o.nm(A,Bo,X,Y);
  if(o.tie&&o.tie(A,Bo)){ // two that are bound together (the triangular fibrocartilage to the radius): the angle where they meet is filled with it
    if(S<HJ1){gOrg=A.fc||Bo.fc;gLab='Fibrocartilage';meniscusT(x,y,px,9);return}
    if(S>HJC)return false;
    const sI=(HJC-S)*0.5;if(sI<0.45){synovium(x,y,px,(0.45-sI)*0.5);return}gLab='Joint cavity';oE+=0.015;return}
  const tt=HJT(S),tA=tt*0.5,tB=tA;
  // in the cartilage of one of them, or the cleft between them (from far off a line, by its share of the pixel). Where a third bone is about
  // as near, as where three meet, there is no one cleft between two surfaces: there the cavity widens and a synovial fold fills it (below).
  const cl=S-tA-tB;
  if(dA<tA||dB<tB||(cl<0.4&&S<HJ2&&hjDC>dB+0.8)){
    let C=A,dC=dA,tC=tA;if(dB<tB||(dA>=tA&&dB-tB<dA-tA)){C=Bo;dC=dB;tC=tB}
    const cov=line(((dA-tA)-(dB-tB))*500,cl*500,px);
    if(cov<1&&(dC<tC||cov>0)){const e0=oE,h0=oH;
      if(tC>0.02&&C.fc){gOrg=C.fc;gLab='Fibrocartilage';meniscusT(x,y,px,9)}
      else if(tC>0.02){
        // The ankle has a re-entrant corner at the medial malleolus. A ray from one centre
        // can cross that surface twice, so there the grid stores arc length itself.
        let along;
        if(o.arc)along=sarc(C.sh,X,Y);
        else{sdfD(C.sh,X,Y,dC);along=hArc(C,X-dC*sgX,Y-dC*sgY)}
        artCart((along+C.id*100)*1000,mx(0,tC-dC)*1000,tC*1000,px,o.arc)
      }else{gLab='Synovial membrane';oE+=0.42;oH+=0.06}
      if(cov>0){oE=e0+(oE-e0)*(1-cov)+0.015*cov;oH=h0+(oH-h0)*(1-cov);if(cov>0.5)gLab='Joint cavity'}
      return}}
  const sI=hc-S;   // in from the capsule, in units of S (at the sides of a joint about twice the distance)
  if(sI<0){ // the capsule, or a collateral ligament
    const db=mn(dA,dB),fq=o.fill?+o.fill(X,Y):0,side=fq>0?'Interosseous ligament':o.lig?o.lig(A,Bo):'',fw=fq>0?fq:1;
    fLoc(o.fr,o.s,X,Y);const sa=(hU*sin(o.a)+hV*cos(o.a))*1000;   // (along the digit, the hand or the limb, in the joint's frame)
    if(o.uni){gLab=side||'Joint capsule';fibro(x,y,px,0.82,752);return}   // (a capsule that runs every way round its joint, as at the elbow: dense collagen without one direction, and no step where the nearest pair of bones changes; its ligaments are organs of their own)
    if(side)ligamentT(sa,-sI*500,px,db+0.42*(1-fw),side);else{gLab='Joint capsule';fibroL(sa+A.id*3e4,-sI*500,px,0.8)}   // (fw: where the ligaments within the carpus begin, their fibrocartilage at the bone comes in by degrees: see o.fill)
    return}
  // the synovial membrane on the inner face of the capsule, and the loose tissue under it. sI is in units of S, which grows with distance as fast
  // as the two bones' distances together (about twice as fast at the margin of a joint, where both bones lie on the same side; much more slowly
  // in a recess between surfaces that run side by side): so the depth below the lining is sI over that rate, and the lining keeps its thickness
  if(sI<0.45){sdfD(A.sh,X,Y,dA);const gx=sgX,gy=sgY;sdfD(Bo.sh,X,Y,dB);synovium(x,y,px,(0.45-sI)/mx(0.3,hyp(gx+sgX,gy+sgY)));return}
  if((dA<0.025&&tA<0.03)||(dB<0.025&&tB<0.03)){gLab='Synovial membrane';oE+=0.42;oH+=0.06;cellsN(x,y,px,6.6,0.85,2.5,1.9,0.3,693);return}   // ... and over bare bone within the joint
  // where the cavity widens, at the margins of the joint and where three bones meet, a fold of synovial membrane fills it, leaving a cleft
  // along the cartilage
  const fw=mn(dA-tA,dB-tB)-0.18;if(fw>0){synovium(x,y,px,fw*0.7);return}
  gLab='Joint cavity';oE+=0.015;
}
// distance along the surface of bone C (mm) at the point of its surface (X, Y): from the table of the end it lies in (see hEnds)
function hArc(C,X,Y){const L=C.e;let e=L[0];if(L.length>1){const A=C.ax;if((X-A[0])*A[2]+(Y-A[1])*A[3]>A[4]*0.5)e=L[1]}
  const dx=X-e.x,dy=Y-e.y,f=(atan2(e.ux*dy-e.uy*dx,e.ux*dx+e.uy*dy)/PI+1)*HAN*0.5,i=mn(HAN-1,mx(0,floor(f))),T=e.t;return T[i]+(T[i+1]-T[i])*(f-i)+e.o}
// ----- tendons -----
// A tendon in its sheath. Bundles of collagen along its course with rows of flat tenocytes, fascicles
// parted by thin endotenon; outside it a cleft of synovial fluid, a lining of synovial cells, and the fibrous sheath (o.ext mm out).
function hTendon(x,y,px,d,o){
  if(d<0){gLab='Tendon';const s=sarc(o.sh,x/1000,y/1000)*1000,g=-d*1000;fibroL(s,g,px,0.9);
    if(px<40){const q=g+40*vnoise(s/900,g/400,745),k=Math.round(q/330),e=abs(q-k*330);if(k>0&&h2(k,7,746)<0.7){const c=line(e,2.5,px)*det(px,12,40);oE-=0.45*c;oH-=0.004*c;if(c>0.5)gLab='Endotenon'}}
    return}
  const g=d*1000;
  if(g<28){gLab='Tendon sheath';oE+=0.015;return}
  if(g<52){gLab='Synovial membrane';oE+=0.42;oH+=0.06;cellsN(x,y,px,6.6,0.85,2.5,1.9,0.3,747);return}
  // The wrist follows the length of the tendon. Around a closed cross section at the ankle
  // use signed depth only. Arc length jumps back to zero once round the circumference.
  gLab='Tendon sheath';fibroD(x,y,px,0.76,o,o.sh.cs?g:-g);
}
// ----- muscles of the hand -----
// A muscle with its own outline and direction of fibres (o.cx, o.sx), its epimysium round it where it lies free.
function hMuscle(x,y,px,d,o){if(d>-0.025){gLab='Epimysium';fibroP(x,y,px,0.78,o.sh,-d*1000);return}muscle(x,y,px,o.cx,o.sx)}
// ----- the soft tissue of the hand -----
// The hand's own outline (P.sub) draws the skin and the fat beneath it and, in the forearm, the deep fascia and the muscle under it, as the body
// wall does. The forearm's muscles end along the line hEnd, a little above the wrist; below them, under the fascia, is fat. The deep fascia thins
// out across the wrist (where it is the retinacula) and is gone from the hand: there each muscle has its own fascia, and in the fingers there is fat
// from the skin to the bones and joints.
// The muscle tapers off earlier near the fascia and the ulnar tendon.
function hEnd(u){return -33+5*vnoise(u/7,0.5,748)-11*sstep(12,18,u)-8*sstep(-20,-25,u)}
function handWall(x,y,px,dB,a){
  const X=x/1000,Y=y/1000;hLoc(a.s,X,Y);
  const acral=sstep(37,67,hV),ft=mix(regionFat(X,Y),1900,sstep(-30,-6,hV))*(0.8+0.4*vnoise(x/30000,y/30000,201));
  wallLayers(x,y,px,-dB*1000,X,Y,acral,a.sh,mix(2300,3300,acral),ft,handDeep,110*sstep(4,-8,hV));
}
function handDeep(x,y,px){
  const e=hEnd(hU);
  if(hV<e-0.15){
    // Start with the body wall's fibre coordinates. Over the next 20 mm turn the fibres onto the line of the shafts.
    const shift=gWs.s*forearmSlope*aRamp(y-(HYW[0]+10)*1000,10000);
    gOrg='Skeletal muscle';muscle(x-shift,y,px,0,1);return}
  if(hV<e){gOrg='Forearm';gLab='Aponeurosis';fibro(x,y,px,0.84,749);return}
  gOrg=hV>-6?'Hand':'Wrist';fatLob(x,y,px);
}
