// ===== the elbow (coronal section): the ends of the humerus, radius and ulna, the joint between them, its ligaments, and the muscles beside it =====
// The section passes through the middle of the joint, as through an arm hanging in the anatomical position: the trochlea and the capitulum of the
// humerus with both epicondyles, the trochlear notch of the ulna under the trochlea, and the head and neck of the radius under the capitulum, the
// head held against the radial notch of the ulna by the annular ligament. The arm is made wide enough for it (widenArms,
// below): about 54 mm across the epicondyles, the radial head 20 mm across.
// ----- the carrying angle -----
// An arm that hangs in the anatomical position is not straight: at the elbow the forearm angles away from the body, by 10 to 15 degrees. The
// angle belongs to the joint. The trochlea's medial lip reaches lower than its lateral one, so the joint line is oblique to the shaft of the
// humerus; and below the joint the shafts of ulna and radius lean laterally again, the ulna from its notch, the radius from its neck.
// The arm was first laid out straight, slanting away from the body from the shoulder to the hand. It is given its angle by moving every point
// of it towards the trunk by an amount that depends on its level alone (ALB, mm at y mm): nothing at the head of the humerus; more and more
// down the shaft, which is thereby turned about its head, and made straight (it had a slight bend above the elbow); the same ACS for
// everything between the supracondylar ridges and the necks of radius and ulna, so the joint with its ligaments is moved whole, without a turn;
// then the forearm leans outwards at a constant rate from just below the elbow, through the wrist. The shaft of the humerus lies
// 2.4 degrees off the vertical, the shafts of radius and ulna about 14, and the carrying angle is about 11 degrees.
// The shafts' strokes (leanSt in 06_world.js) and every outline of the elbow (eW) take that amount. The body's outline (ALO) begins
// below the armpit. The hand's own outline takes over on the forearm, where it still has a broad belly, and tapers to the wrist
// in the hand's frame (handOutline in 06b_hand.js). The rest of the body's mitten is hidden.
// Each list gives the levels where the rate changes (y, mm), by how much (mm a mm), and half the length over which it does.
const ALH=[356,12,548,28,575,20],ALS=0.088;
const ALOH=[495,25],ALOF=[720,20];
function aRamp(t,w){return t<=-w?0:t>=w?t:(t+w)*(t+w)/(4*w)}   // (0, then a parabola over 2w, then t: a corner of slope 1, rounded)
function aLn(K,y){let f=0;for(let i=0;i<K.length;i+=3)f+=K[i+1]*aRamp(y-K[i],K[i+2]);return f}
const ALB=(()=>{const a=(ACS-ALS*(ALH[4]-ALH[2]))/(ALH[4]-ALH[0]);
  return [ALH[0],-a,ALH[1],ALH[2],-ALS,ALH[3],ALH[4],a+ALS,ALH[5],ALF[0],forearmLean,ALF[1]]})();
const ALO=(()=>{const a=ACS/(ALH[4]-ALOH[0]),k=ACS/(ALOF[0]-ALF[0]);
  return [ALOH[0],-a,ALOH[1],ALH[4],a,ALH[5],ALF[0],k,ALF[1],ALOF[0],-k,ALOF[1]]})();
function armLean(y){return y<=ALH[0]-ALH[1]?0:aLn(ALB,y)}
const ALY0=ALOH[0]-ALOH[1],ALY1=ALOF[0]+ALOF[1];
function armLeanO(y){return y<=ALY0||y>=ALY1?0:aLn(ALO,y)}
// The body wall of the leaning arm. The wall asks at every point how deep the fat under the skin is by where the point lies (regionFat): on an
// arm, deeper on the side towards the trunk, out to 205 mm from the midline. An arm that has moved towards the trunk would have its fat deeper
// by that, and the muscles and bones under it were fitted to the fat as it was. So where its outline leans, the wall of that side of the arm
// is drawn by an organ of its own (armWall, the last in the coronal list: what no bone, ligament or muscle of the arm has drawn comes to it),
// which is the body wall (bodyWall), line for line, but asks for the fat where the point lay before the arm leaned (armAx: its distance from
// the midline then, from a table of the outline's lean for each millimetre from ALY0 to ALY1). The organ is a box: from level to level of the
// lean, where at both ends the lean is nothing and the two walls are one, and out to AWX, 205 mm from the midline, beyond which the fat is as
// deep wherever the point lay and the body's wall draws the arm as it always did.
// (An organ, and not a question in regionFat: that function is compiled into the drawing of every tile of the slide, and three comparisons
// added to it for the arm's sake made a tour stop that has no body wall in it 5% slower. An organ is looked at only by the tiles that reach
// it; the price is paid in the strip itself, whose tiles are 5 to 10% slower than they were at high power.)
const ALT=new Float32Array(ALY1-ALY0+2);for(let i=0;i<ALT.length;i++)ALT[i]=armLeanO(ALY0+i);
function armAx(ax,Y){const q=Y-ALY0,i=q|0;return ax-ALT[i]-(ALT[i+1]-ALT[i])*(q-i)}
function armWallAt(x,y,X,Y){wSk=2300;wFt=regionFat(armAx(abs(X),Y),Y)*(0.8+0.4*vnoise(x/30000,y/30000,201))}   // (wallAt, for a point of the arm: thin skin, and the fat of where it lay)
function armWall(x,y,px,d,o){
  if(gWs===RA_SKIN)return raNoduleWall(x,y,px,gDb);
  const X=x/1000,Y=y/1000;armWallAt(x,y,X,Y);wallLayers(x,y,px,-gDb*1000,X,Y,0,S.body,wSk,wFt)}
let AWS=null;   // that strip of the right arm, as a box (the left is the right read from the other side): half a millimetre short of ALY0 and ALY1, so that no point of it lies off the table
const AWX=205;   // (where the fat of the arms stops changing with the distance from the midline: the 205 in regionFat)
function addArmWall(s){const sh=s>0?(AWS=mkShape([166,ALY0+0.5,AWX,ALY0+0.5,AWX,ALY1-0.5,166,ALY1-0.5],3,2)):mirS(AWS);NEW(add('Arm',sh,0,armWall,{open:true}))}
// The elbow is laid out in a frame of its own (as the hand is): u mm laterally (towards the radius), v mm down the forearm, from the middle of
// the joint (EO), turned as the joint line lies (ERO). Its points are laid out in that frame as on a straight arm and then take the arm's
// lean at their level (eW): between the levels of the joint's block that is nothing, above it the humerus leans back from the frame, and
// below it the forearm leans on. Levels along a bone (where an end takes over from its shaft, fLoc) are counted in the frame itself.
const EO=[229-ACS,612],ERO=0.159,EF={x:EO[0],y:EO[1],c:Math.cos(ERO),n:Math.sin(ERO)};
function eW(s,u,v){const y=EF.y-u*EF.n+v*EF.c;return [s*(EF.x+u*EF.c+v*EF.n+ACS+armLean(y)),y]}
const ePts=(s,P)=>P.map(p=>eW(s,p[0],p[1]));
const eSp=(s,P)=>skPoly(crSpline(ePts(s,P),true,0.5));   // a sketch: a closed spline through P (u, v)
// The outlines, right arm (u, v). The humerus: the lower shaft (its top inside the shaft), the lateral supracondylar ridge and epicondyle, the
// capitulum, the trochlea (its lateral lip, its groove, its medial lip, which reaches lowest), the medial epicondyle and supracondylar ridge.
const EHU=[[5.8,-64],[6.1,-54],[8.6,-42],[12.4,-32],[16.2,-24],[18.8,-18],[20,-14.2],[20.2,-11.2],[19.8,-8.4],[19,-6],[18,-3.6],[15.8,-1.2],
  [11.5,0.2],[9,0.5],[6,0],[3.2,-1.8],[1,-2.8],[-1.2,0.8],[-4,1.6],[-8,0.2],[-12,1.8],[-15.5,3.4],[-18.6,2.3],[-20.4,-0.6],[-22.4,-3.4],[-24.6,-5.8],
  [-27.2,-7.4],[-30,-8.6],[-32.2,-10.8],[-32.6,-14],[-31.4,-17.4],[-28.4,-20.4],[-24.4,-24],[-20.6,-30],[-17.6,-40],[-15.8,-52],[-15.25,-64]];   // (the medial epicondyle a knob clear of the trochlea, the lateral a low rise beyond the capitulum; under each the bone falls away to the joint in a shallow hollow, which the collateral ligament bridges with no more than a thickness of capsule beneath it; the top meets the shaft's edges)
// The radius: the head (its top worked out against the capitulum, its medial rim against the groove between capitulum and trochlea), the neck, the tuberosity on its medial side, the shaft (its bottom inside the shaft).
const ERA=[[-0.6,1.8],[1.2,-1.4],[4.2,-0.8],[9.5,-0.2],[17.6,0.8],[19.6,3.4],[19.7,8.2],[17.8,10.4],[15.2,11.6],[14.2,16],[14.5,22],[15.6,30],[16,44],[2.6,44],[3,36],[1.4,31.5],
  [1.6,27],[3.8,22.5],[4,16],[3.2,11.8],[0.8,10.6],[-0.6,8.2]];
// The ulna: the floor of the trochlear notch (worked out against the trochlea) between the sublime tubercle medially and the coronoid process with
// the radial notch laterally (worked out against the head of the radius), then the shaft.
const EUL=[[-20.5,4.5],[-19.5,0.5],[-14,-1.5],[-6,-1.5],[-1.8,-0.6],[-0.6,2.5],[-0.8,8.5],[-2,12.5],[-4.2,15.8],[-4.6,24],[-4.4,36],[-19.5,36],[-19.6,26],[-19.9,17],[-20.6,10]];
// The annular ligament, lateral to the head of the radius (its inner face worked out against the head); the radial collateral ligament from the
// lateral epicondyle down to it, the ulnar collateral ligament from the medial epicondyle to the sublime tubercle, and the common extensor tendon
// from the front of the lateral epicondyle, the common flexor tendon from the front of the medial epicondyle: strokes (u, v) and their
// half-widths at each end.
const EAN=[[20,0.4],[22.3,1.4],[23.2,6],[23,11.5],[22,14.4],[20.2,15.4],[19.3,14.2],[20.4,11],[20.8,6],[20.3,2.5]];
const ELG=[['Radial collateral ligament',[[18.4,-11.4],[19.4,-7],[20.4,-2.5],[21.6,1.6],[22.3,4.6]],0.95,0.85],
  ['Ulnar collateral ligament',[[-27.6,-11.6],[-25.4,-7.6],[-23.6,-3],[-22.4,1.4],[-21.2,5],[-19.8,7.4]],1.15,1],
  ['Common extensor tendon',[[18.6,-13.6],[20.7,-9],[22.1,-2],[23.4,4],[23.25,10],[22.3,16],[21.4,22]],1.3,0.15],
  ['Common flexor tendon',[[-28.2,-12.6],[-28.1,-7.5],[-28.3,0],[-28.2,7],[-27.8,13],[-27,18]],1.5,0.15]];   // (each begins inside its bone, and the radial collateral ligament ends inside the annular ligament: those are drawn first; the extensor tendon lies on the radial collateral ligament and then on the annular ligament, its deep edge under theirs, with nothing between)
// The muscles beside the joint, each an outline (u, v) and the direction of its fibres (degrees towards u, from v): brachioradialis along the
// lateral supracondylar ridge, arising from it (its outline reaches into the bone) and tapering to a point up the ridge, its lower edge lying
// over the extensors' upper end, so that the two meet along one slanting line; the extensors lateral to the radial head and the supinator, which the common extensor tendon runs down into; the
// flexors and pronator teres medial to the ulna, from the medial epicondyle, which the common flexor tendon runs into; the supinator round the
// neck of the radius, against it laterally and between it and the ulna. Each gives way to the skin, fat and deep fascia over it (eMuscle).
const EMU=[['Brachioradialis',[[4.6,-100],[3.3,-60],[6.5,-42],[11.6,-32],[15.4,-24],[17.6,-20.5],[22.5,-18],[28.5,-15.5],[30,-40],[27,-66],[18,-86],[9,-97]],4],
  ['Extensor muscles',[[20.7,-9],[22.1,-2],[23.4,4],[23.25,10],[22.3,16],[21.4,22],[21.4,30],[22,45],[20,52],[15.2,60],[15,84],[23.5,114],[40,114],[40,30],[36,-2],[28.5,-18],[17,-22.4],[19.4,-12]],6],
  ['Flexor muscles',[[-24.2,-3],[-25.6,-7.2],[-27.4,-9.6],[-30.4,-9.8],[-33.2,-7.4],[-38,10],[-38,40],[-35,80],[-31,114],[-23,114],[-18,84],[-18.2,60],[-18.4,40],[-19,24],[-19.4,12],[-19.8,7.4],[-21.6,5],[-23,1.4]],-3],
  ['Supinator',[[20.6,10.5],[17.6,10.6],[15.4,10.2],[13.8,12.4],[13.4,17],[13.4,26],[14.6,40],[14.8,62],[24,62],[24,20],[22.9,13.5],[22.4,11.6]],-52],
  ['Supinator',[[4.4,11.2],[5,18],[4.8,23],[2.8,27],[2.6,32],[4,36],[3.8,43],[4.2,60],[3,60],[-6.2,36],[-5.8,30],[-5,20],[-3.4,13],[0.4,11.4]],-52]];   // (each reaches into the bones, ligaments and tendons beside it, as far as the middle of a tendon, and these are drawn first: no strip of the body wall's plain muscle is left between. None ends square: the extensors and flexors run down the forearm and taper out against the fascia, the supinator's two parts taper onto the radius, the outline of each crossing to the fascia or into the bone on a slant)
// Where a collateral ligament bridges the hollow of the bone under its epicondyle, the capsule fills the hollow: it is thick there and the
// ligament lies on it (in life the two are one sheet). Each is an outline (u, v) that reaches into the bone, the joint and the ligament round the
// hollow, all drawn before it, and is drawn as the joint draws its capsule, so that it is the same capsule, thicker.
const ECP=[['Humeroradial joint',[[18.9,-8.2],[19.6,-6],[20.2,-3],[20.8,-0.6],[19.4,-0.6],[16.6,-2.2],[15.6,-3.6],[16.6,-6],[17.8,-8]]],
  ['Humeroulnar joint',[[-24.6,-7],[-24,-4],[-23.2,-1],[-22.6,1.2],[-21,1.6],[-19.2,-0.6],[-19.4,-3],[-20.6,-5],[-22.2,-6.6]]]];
// The arms, made wide enough for the bones they hold. The body's outline had them about 57 mm across from the upper arm to the wrist, less than
// the elbow's bones and the muscles beside them need. Between the levels 440 and 740 mm each edge of each arm moves out (AWL laterally, AWM
// medially, mm, eased between the levels AWY): about 70 mm across the upper arm, 66 just above the elbow, 71 at the epicondyles (the medial
// epicondyle the more prominent) and 73 over the muscle bellies of the forearm just below them, narrowing to the wrist as it was. AWC: the middle of the arm before, which tells its two edges apart. The rest of the outline,
// and the grid it is measured on, stay exactly as they were, and so does distance along it beyond the arms (cnt, cst): the skin's pattern does
// not move anywhere else. Called on the body's outline before it is made into a grid.
const AWY=[440,470,500,540,570,600,630,660,690,720,740],AWL=[0,2,3.5,3.5,4,4.25,7,6.5,3.5,0.5,0],AWM=[0,1.5,3,4,6,10.5,8,6.5,3.5,0.5,0],
  AWC=[212.4,215.5,217.9,221,223.9,227.6,231.6,236.1,241.1,245.9,248.75];
function awAt(T,y){if(y<=AWY[0])return T[0];const m=AWY.length;if(y>=AWY[m-1])return T[m-1];let k=0;while(AWY[k+1]<y)k++;   // (Catmull-Rom between the levels)
  const t=(y-AWY[k])/(AWY[k+1]-AWY[k]),p0=T[mx(0,k-1)],p1=T[k],p2=T[k+1],p3=T[mn(m-1,k+2)];
  return 0.5*((2*p1)+(-p0+p2)*t+(2*p0-5*p1+4*p2-p3)*t*t+(-p0+3*p1-3*p2+p3)*t*t*t)}
// Distance along an outline of n points, counted as before (C0: the old counts) after some of its points have moved (mv) to their places in Q: along each run
// of moved segments, in proportion between the old counts at its ends. cst: the segments that count so.
function keepCount(C0,Q,mv){
  const n=mv.length,CN=new Float64Array(n+1),cst=new Uint8Array(n),cnt=C0.slice();
  for(let i=0;i<n;i++){const j=(i+1)%n;CN[i+1]=CN[i]+hyp(Q[j*2]-Q[i*2],Q[j*2+1]-Q[i*2+1]);if(mv[i]||mv[j])cst[i]=1}
  for(let i=0;i<n;){if(!cst[i]){i++;continue}let b=i;while(b+1<n&&cst[b+1])b++;
    const a0=C0[i],a1=C0[b+1],c0=CN[i],c1=CN[b+1];for(let k=i+1;k<=b;k++)cnt[k]=a0+(CN[k]-c0)*(a1-a0)/(c1-c0);i=b+1}
  return {cnt,cst}
}
function polyCount(P){const n=P.length/2,C=new Float64Array(n+1);for(let i=0;i<n;i++){const j=(i+1)%n;C[i+1]=C[i]+hyp(P[j*2]-P[i*2],P[j*2+1]-P[i*2+1])}return C}
function widenArms(P0,band,h){
  const n=P0.length/2,P1=P0.slice(),P=P0.slice(),m1=new Uint8Array(n),m2=new Uint8Array(n);
  for(let i=0;i<n;i++){const x=P0[i*2],y=P0[i*2+1],ax=abs(x);if(y<AWY[0]||y>AWY[AWY.length-1]||ax<168)continue;
    const d=ax>awAt(AWC,y)?awAt(AWL,y):-awAt(AWM,y),e=armLeanO(y);if(d!==0){P1[i*2]=x<0?x-d:x+d;m1[i]=1}if(d+e!==0){P[i*2]=x<0?x-d-e:x+d+e;m2[i]=e!==0?1:0}}
  // Distance along the outline is counted as before (keepCount). Twice: for the arms made wider, as they were before they leaned (P1), and then, within
  // those, for the stretch that leans (P): so the skin of the arm above the lean, where the armpit's glands and hairs are, counts exactly as it did, and
  // with it every place beyond the arms. The new stretch round each heel, the neck and the scalp count the same way. Their points do not move again in the
  // second pass.
  const CO=polyCount(P0);
  fitHeels(P1,P,m1);
  fitNeck(P1,P,m1);
  fitScalp(P1,P,m1);
  const w=keepCount(CO,P1,m1),cnt=keepCount(w.cnt,P,m2).cnt;
  const sh=mkShape(P,band,h,true,null,cnt,CO[n],w.cst);sh.cum=cnt;return sh}
// The coronoid fossa, on the front of the humerus above the trochlea. A section through the middle of the trochlea and the capitulum passes in
// front of the thin plate that parts this fossa from the olecranon fossa behind, and so through it as a hollow in the bone, closed all round,
// with its own thin cortex: a rounded triangle, its base towards the trochlea. (The radial fossa beside it, above the capitulum, is shallower
// and this plane does not reach it.) With the elbow straight nothing of the ulna lies in it: it holds the anterior fat pad, which lies inside the
// capsule but outside the synovial membrane, so in from the bone come a cleft of the joint cavity, the membrane, a little loose tissue and the fat.
const EFO=[['Coronoid fossa',[[-13.6,-12.2],[-12.6,-15.6],[-10.4,-19.2],[-7.6,-21.4],[-5.2,-19.6],[-3,-16],[-1.8,-12.6],[-4.4,-10.6],[-8.4,-10.2],[-11.8,-10.8]]]];
function eFossa(x,y,px,d,o){const g=-d;   // (mm in from the wall of the fossa)
  if(g<0.035){gLab='Joint cavity';oE+=0.015;return}
  if(g<0.2){synovium(x,y,px,g-0.035);return}
  fatLob(x,y,px,(g-0.2)*1000)}   // (the fat cells beside the loose tissue end at it, whole)
// One elbow, right arm (s = 1): its shapes. The left is the right read from the other side (mirE).
let EG=null;
const EBB=6.5;   // how far the elbow's bones measure distance, mm: past the capsule's outer edge (HJC + the capsule, about 5.6), so that edge follows them and not their grids' boxes
function buildElbow(s,oHu,oR,oU){
  const E={};
  const box=(P,e)=>{const q=ePts(s,P);let a=[1e9,1e9,-1e9,-1e9];for(const p of q){a=[mn(a[0],p[0]),mn(a[1],p[1]),mx(a[2],p[0]),mx(a[3],p[1])]}return {bx0:a[0]-e,by0:a[1]-e,bx1:a[2]+e,by1:a[3]+e}};
  // Cross-fade outlines where each shaft becomes a metaphysis. A smooth union of nearly
  // coincident outlines produces a false ridge of bone a millimetre high at either seam.
  const hk=eSp(s,EHU);
  E.H=boneOf((X,Y)=>{fLoc(EF,s,X,Y);return mx(-63-hV,mix(sdf(oHu.sh,X,Y),hk.f(X,Y),sstep(-59,-41,hV)))},
    box([[-26,-64],[22,-64],[-26,6],[22,6]],2),0.3,EBB);
  // The radius gives way to the capitulum and the ulna to the trochlea and radial head.
  const rk=eSp(s,ERA),uk=eSp(s,EUL);
  E.R=boneOf((X,Y)=>{fLoc(EF,s,X,Y);const f=mx(hV-51,mix(rk.f(X,Y),sdf(oR.sh,X,Y),sstep(31,38,hV)));
    return sMax(f,2.0-sdf(E.H,X,Y),HKR)},box([[-2,-2],[20,-2],[-2,50],[20,50]],2),0.3,EBB);
  E.U=boneOf((X,Y)=>{fLoc(EF,s,X,Y);const f=mx(hV-43,mix(uk.f(X,Y),sdf(oU.sh,X,Y),sstep(20,30,hV)));
    return sMax(sMax(f,2.0-sdf(E.H,X,Y),HKR),1.6-sdf(E.R,X,Y),HKR)},box([[-23,-4],[1,-4],[-23,42],[1,42]],2),0.3,EBB);
  const ak=eSp(s,EAN);E.A=boneOf((X,Y)=>sMax(ak.f(X,Y),1.5-sdf(E.R,X,Y),HKR),ak,0.15,EBB);
  // the ligaments and the tendon, each with distance along it; the muscles
  E.lg=ELG.map(g=>axisShape(ePts(s,g[1]),t=>mix(g[2],g[3],t),2,0.12));   // (a band wider than the widest of them is half-wide: within it, distance along its outline is known at every point)
  E.mu=EMU.map(m=>{const P=eSp(s,m[1]);return mkShape(thin(traceF(P.f,P.bx0,P.by0,P.bx1,P.by1,0.3,true),0.005),1.5,0.35)});
  // An oblique cut through the central band of the forearm interosseous membrane.
  // In body coordinates after the lean, with both ends buried inside the shafts.
  E.im=SP([[240,672],[237.5,676],[234.8,689.5],[232.5,700],[232,706],[238,732],[240,733],
    [242.3,720],[244.8,708],[247,700],[243,677]],1.2,false,0.4);
  E.cp=ECP.map(c=>mkShape(crSpline(ePts(s,c[1]),true,0.5),1,0.2));
  E.fo=EFO.map(f=>mkShape(crSpline(ePts(s,f[1]),true,0.4),3,0.15));
  // the joint: what lies round its bones out to the capsule, near the joint only (v from -26 to 20: below that the radial tuberosity brings the
  // radius near the ulna again, and the joint would draw a second capsule between them)
  const L=[E.H,E.U,E.R,E.A],b=box([[-27,-27],[25,-27],[-27,21],[25,21]],0);
  E.jS=mkShape(thin(traceF((X,Y)=>{let f=1e9;for(const q of L)f=mn(f,sdf(q,X,Y));fLoc(EF,s,X,Y);return mx(f-4,mx(-26-hV,hV-20))},b.bx0,b.by0,b.bx1,b.by1,0.25),0.004),HBB,0.25);
  return E}
function mirE(E){const r={};for(const k of ['H','R','U','A','jS','im'])r[k]=mirS(E[k]);r.lg=E.lg.map(mirS);r.mu=E.mu.map(mirS);r.cp=E.cp.map(mirS);r.fo=E.fo.map(mirS);return r}
// The annular ligament: a ring round the head of the radius, so a coronal cut crosses its collagen: bundles cut across, parted by thin septa,
// with the small round nuclei of fibroblasts among them.
function annularT(x,y,px){gLab='Annular ligament';let E=0.84,H=0.05;
  if(px<30){const d=det(px,6,30);voroB(x,y,70,0.8,753);E*=1-0.28*line(vB,1.4,px)*d;E*=1+0.12*(vnoise(x/4,y/4,754)-0.5)*det(px,1,5);
    if(px<8){voro(x,y,16,0.9,755);if(h2(vI,vJ,756)<0.35)H+=nucl(vDx,vDy,1.5,1.3,1,0,px,2,0.3)*det(px,2.5,8)}}
  oE+=E;oH+=H}
// A muscle beside the elbow: where the body wall would draw muscle, this one (it leaves the skin, fat and fascia over it to the wall)
function eMuscle(x,y,px,d,o){const X=x/1000,Y=y/1000,dep=-gDb*1000;armWallAt(x,y,X,Y);if(dep<wSk+wFt+WFW)return false;hMuscle(x,y,px,d,o)}   // (the wall's own depths, as the arm's wall has them: armWallAt)
// The elbow's organs, after the shafts of its humerus (oHu), radius (oR) and ulna (oU) and after the hand: the ends of the three bones, the
// ligaments and the tendon, the joint, the muscles. The shafts are drawn with their ends as one bone (hBone).
function addElbow(s,oHu,oR,oU){
  const E=s>0?(EG=buildElbow(s,oHu,oR,oU)):mirE(EG),nb=[E.H,E.U,E.R,E.A];
  const end=(o,sh,sg,vc,ct,red,hol)=>{const q={sh,fr:EF,s,sg,vc,nb:nb.filter(z=>z!==sh),hol:hol||null};o.E.push(q);o.sh2=o.sh;o.ct0=1;   // (q.nb: the bones this end meets, and no others; q.hol: the hollows in it)
    return NEW(add(o.name,sh,0,hBone,{sh2:o.sh,E:[q],ct,ct0:1,red,l0:o.l0,l1:o.l1,nb:q.nb}))};
  end(oHu,E.H,1,-50,oHu.ct,oHu.red,E.fo);end(oR,E.R,-1,38,oR.ct,0);end(oU,E.U,-1,30,oU.ct,0);
  // (the fossa stands in the list before the humerus's shaft: a point in it would else go twice through the bone's own work, shaft and end, to be
  // told each time that it lies in a hollow)
  EFO.forEach((f,i)=>{NEW(add(f[0],E.fo[i],0,eFossa,{}));ORG.splice(ORG.indexOf(oHu),0,ORG.pop())});
  const bones=[E.H,E.U,E.R];
  NEW(add('Annular ligament',E.A,0,(x,y,px,d,o)=>{annularT(x,y,px)},{}));
  ELG.forEach((g,i)=>{NEW(add(g[0],E.lg[i],0,(x,y,px,d,o)=>{const X=x/1000,Y=y/1000;let db=1e9;for(let k=0;k<3;k++)db=mn(db,sdf(bones[k],X,Y));
    ligamentT(sarc(o.sh,X,Y)*1000,-d*1000,px,db,o.name)},{}))});
  const J=[{sh:E.H,id:1,cen:eW(s,-1,-14),thin:false,hug:0,tk:0},{sh:E.U,id:2,cen:eW(s,-11,8),thin:false,hug:0,tk:0},{sh:E.R,id:3,cen:eW(s,9,6),thin:false,hug:0,tk:0},{sh:E.A,id:4,fc:'Annular ligament',thin:true,hug:3,tk:2}];
  hEnds(J);
  const nmP=(A,B)=>{const p=A.id<B.id?A.id*10+B.id:B.id*10+A.id;return p===12?'Humeroulnar joint':p===13?'Humeroradial joint':p===23||p===34?'Proximal radioulnar joint':'Elbow joint'};
  NEW(add('Elbow joint',E.jS,0,hJoint,{L:J,cT:2,s,fr:EF,bb:EBB,rc1:2.0,rc0:1.4,a:0,uni:true,
    lig:(A,B)=>{const p=A.id<B.id?A.id*10+B.id:B.id*10+A.id;return p===23?'Quadrate ligament':''},   // (the collateral ligaments are organs of their own; the capsule beside them is the capsule)
    nm:nmP}));
  ECP.forEach((c,i)=>{NEW(add(c[0],E.cp[i],0,(x,y,px)=>{gLab='Joint capsule';fibro(x,y,px,0.82,752)},{}))});   // (after the joint, whose capsule it thickens: the same collagen, by the same rule)
  // (a muscle's fibres lean as the arm does at its middle: the direction laid out in the frame, sheared by the rate of the lean there)
  EMU.forEach((m,i)=>{const a=m[2]*PI/180,sh=E.mu[i],ym=(sh.by0+sh.by1)/2,dy=-sin(a)*EF.n+cos(a)*EF.c,dx=sin(a)*EF.c+cos(a)*EF.n+(armLean(ym+1)-armLean(ym-1))/2*dy,l=hyp(dx,dy);
    NEW(add(m[0],sh,0,eMuscle,{cx:s*dx/l,sx:dy/l}))});
  // The main collagen bundles descend medially from the radius, at about 25 degrees
  // to the shafts. The rest of the thin sheet leaves this plane among the deep muscles.
  NEW(add('Interosseous membrane of forearm',E.im,0,(x,y,px)=>{
    gLab='Central band';const u=abs(x);fibroL(0.98*y-0.2*u,0.98*u+0.2*y,px,0.84)},{}));
  return E}

// Only the margins of the anterior and posterior compartments reach this plane.
// Above brachioradialis, the lateral head of triceps appears below deltoid. A slip
// of brachialis lies to either side of the lower humerus, its middle in front of it.
function upperArmProfiles(){
  const pair=(name,sh,ext,fn,extra)=>{for(const q of [sh,mirS(sh)])NEW(add(name,q,ext,fn,extra))};
  // The radial nerve passes forwards through the lateral intermuscular septum
  // with the radial collateral branch of the deep artery of the arm.
  for(const [u,v,a,b] of [[-0.48,-1.03,0.46,0.39],[0.5,-0.95,0.36,0.52],[-0.98,-0.12,0.33,0.48],
    [-0.05,-0.02,0.51,0.49],[0.97,-0.09,0.36,0.4],[-0.74,0.86,0.42,0.37],[0.21,1,0.45,0.55],[0.93,0.64,0.26,0.28]])
    pair('Radial nerve',mkShape(ellP(220.7+u,493+v,a,b,0),0.22,0.04),0,footNerve);
  pair('Radial nerve',EL(220.7,493,1.58,1.84,0,0.5),0,(x,y,px)=>{gLab='Epineurium';epiF(x,y,px)});
  pair('Radial collateral artery',EL(222.27,495.72,0.59,0.59,0,0.65,true),0.18,vessel,{art:true,w:180,xs:true});
  // The same oblique line sets both muscle borders. Follow its collagen from
  // periosteum to fascia, with room for the two profiles at the crossing.
  pair('Triceps brachii',SP([[211,424],[238,412],[249,445],[250,508],[244,556],[216,544],[211,489]],1.5,false,0.55),0,
    (x,y,px)=>{
      const X=x/1000,Y=y/1000;wallAt(x,y,X,Y);
      if(-gDb*1000<wSk+wFt+WFW)return false;
      const u=abs(X)-220.7,v=Y-493,t=0.5*u+0.866*v,n=0.866*u-0.5*v;
      if(abs(n)<0.29+1.68*sstep(-6,-1.4,t)*sstep(8,2,t)){
        gOrg='Lateral intermuscular septum';gLab='Dense connective tissue';fibroL(t*1000,n*1000,px,0.8);return}
      if(n<0){gOrg='Brachialis';muscle(x,y,px,X>0?-0.125:0.125,0.992);return}
      muscle(x,y,px,0,1)});
  const medial=SP([[197,472],[194,476],[189,493],[187,537],[186,590],[194,602],[201,559],[200,491]],1.5,false,0.55);
  for(const s of [1,-1])NEW(add('Brachialis',s>0?medial:mirS(medial),0,eMuscle,{cx:s*0.08,sx:0.997}))}
