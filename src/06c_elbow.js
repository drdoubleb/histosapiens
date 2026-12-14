// ===== the elbow (coronal section): the ends of the humerus, radius and ulna, the joint between them, its ligaments, and the muscles beside it =====
// The section passes through the middle of the joint, as through an arm hanging in the anatomical position: the trochlea and the capitulum of the
// humerus with both epicondyles, the trochlear notch of the ulna under the trochlea, and the head and neck of the radius under the capitulum, the
// head held against the radial notch of the ulna by the annular ligament. The arm is made wide enough for it (widenArms,
// below): about 54 mm across the epicondyles, the radial head 20 mm across.
// The elbow is laid out in a frame of its own (as the hand is): u mm laterally (towards the radius), v mm down the forearm, from the middle of
// the joint (EO), turned with the forearm (ERO).
const EO=[229,612],ERO=0.159,EF={x:EO[0],y:EO[1],c:Math.cos(ERO),n:Math.sin(ERO)};
function eW(s,u,v){return [s*(EF.x+u*EF.c+v*EF.n),EF.y-u*EF.n+v*EF.c]}
const ePts=(s,P)=>P.map(p=>eW(s,p[0],p[1]));
const eSp=(s,P)=>skPoly(crSpline(ePts(s,P),true,0.5));   // a sketch: a closed spline through P (u, v)
// The outlines, right arm (u, v). The humerus: the lower shaft (its top inside the shaft), the lateral supracondylar ridge and epicondyle, the
// capitulum, the trochlea (its lateral lip, its groove, its medial lip, which reaches lowest), the medial epicondyle and supracondylar ridge.
const EHU=[[6.2,-64],[6.8,-54],[9.2,-42],[12.8,-32],[17,-24],[21.4,-18],[24,-14.4],[24.6,-11.8],[23,-9],[20,-7.4],[17.6,-6.4],[16.4,-4],[14,-1],
  [11.5,0.2],[9,0.5],[6,0],[3.2,-1.8],[1,-2.8],[-1.2,0.8],[-4,1.6],[-8,0.2],[-12,1.8],[-15.5,3.4],[-18,2.4],[-19.3,-0.4],[-20.4,-3.8],[-22.6,-7.2],
  [-26.4,-9.8],[-29.2,-12.4],[-29.6,-15],[-27.6,-18.2],[-23.6,-23],[-19.8,-31],[-17.2,-43],[-15.9,-54],[-15.6,-64]];
// The radius: the head (its top worked out against the capitulum), the neck, the tuberosity on its medial side, the shaft (its bottom inside the shaft).
const ERA=[[-0.6,3.4],[1.4,0.8],[9.5,-0.2],[17.6,0.8],[19.6,3.4],[19.7,8.2],[17.8,10.4],[15.2,11.6],[14.2,16],[14.5,22],[15.6,30],[16,44],[2.6,44],[3,36],[1.4,31.5],
  [1.6,27],[3.8,22.5],[4,16],[3.2,11.8],[0.8,10.6],[-0.6,8.2]];
// The ulna: the floor of the trochlear notch (worked out against the trochlea) between the sublime tubercle medially and the coronoid process with
// the radial notch laterally (worked out against the head of the radius), then the shaft.
const EUL=[[-20.5,4.5],[-19.5,0.5],[-14,-1.5],[-6,-1.5],[-1.8,-0.6],[-0.6,2.5],[-0.8,8.5],[-2,12.5],[-4.2,15.8],[-4.6,24],[-4.4,36],[-19.5,36],[-19.6,26],[-19.9,17],[-20.6,10]];
// The annular ligament, lateral to the head of the radius (its inner face worked out against the head); the radial collateral ligament from the
// lateral epicondyle down to it, the ulnar collateral ligament from the medial epicondyle to the sublime tubercle, and the common extensor tendon
// from the front of the lateral epicondyle, the common flexor tendon from the front of the medial epicondyle: strokes (u, v) and their
// half-widths at each end.
const EAN=[[20,0.4],[22.3,1.4],[23.2,6],[23,11.5],[22,14.4],[20.2,15.4],[19.3,14.2],[20.4,11],[20.8,6],[20.3,2.5]];
const ELG=[['Radial collateral ligament',[[22.6,-10.4],[22.4,-6],[22,-2],[22.1,1.8],[22.3,4.6]],0.95,0.85],
  ['Ulnar collateral ligament',[[-25.6,-11.6],[-24.6,-7],[-23.8,-2.5],[-22.8,1.6],[-21.6,5],[-19.8,7.4]],1.4,1.1],
  ['Common extensor tendon',[[23.4,-13.8],[25.6,-8],[26.6,-1],[26.6,6],[25.8,12],[24.4,17],[23.4,22]],1.3,0.15],
  ['Common flexor tendon',[[-26.8,-14.4],[-28.2,-9],[-28.8,-2],[-28.4,5],[-27.4,12],[-26.2,17]],1.5,0.15]];   // (each begins inside its bone, and the radial collateral ligament ends inside the annular ligament: those are drawn first)
// The muscles beside the joint, each an outline (u, v) and the direction of its fibres (degrees towards u, from v): brachioradialis along the
// lateral supracondylar ridge; the extensors lateral to the radial head and the supinator, which the common extensor tendon runs down into; the
// flexors and pronator teres medial to the ulna, from the medial epicondyle, which the common flexor tendon runs into; the supinator round the
// neck of the radius, against it laterally and between it and the ulna. Each gives way to the skin, fat and deep fascia over it (eMuscle).
const EMU=[['Brachioradialis',[[9.4,-74],[13.6,-50],[18,-33],[22,-23],[27,-21],[30,-40],[28,-62],[22,-78]],4],
  ['Extensor muscles',[[24.6,-4],[27.4,2],[25.4,12],[24,20],[23.6,40],[25,62],[36,62],[37,30],[35,2],[30,-10]],6],
  ['Flexor muscles',[[-24.6,-4],[-28,-8],[-33,-6],[-35,10],[-33,40],[-30,70],[-21,70],[-19.6,40],[-20.2,20],[-22.6,9],[-23.6,2]],-3],
  ['Supinator',[[18.4,13],[16,16.5],[15.8,26],[17,38],[19.6,45],[21.6,38],[22,20],[21.2,13]],-52],
  ['Supinator',[[3.6,16.5],[1.8,24],[1.4,34],[2.2,41],[-3.8,41],[-4,30],[-3.2,20],[-1.6,15.5]],-52]];
// The arms, made wide enough for the bones they hold. The body's outline had them about 57 mm across from the upper arm to the wrist, less than
// the elbow's bones and the muscles beside them need. Between the levels 440 and 740 mm each edge of each arm moves out (AWL laterally, AWM
// medially, mm, eased between the levels AWY): about 70 mm across the upper arm, 69 at the epicondyles and 70 over the muscle bellies of the
// forearm below them, narrowing to the wrist as it was. AWC: the middle of the arm before, which tells its two edges apart. The rest of the outline,
// and the grid it is measured on, stay exactly as they were, and so does distance along it beyond the arms (cnt, cst): the skin's pattern does
// not move anywhere else. Called on the body's outline before it is made into a grid.
const AWY=[440,470,500,540,570,600,630,660,690,720,740],AWL=[0,2,4,6,6,5.5,6,5,3,0.5,0],AWM=[0,1.5,3,5.5,6.5,7,5.5,4,2,0.5,0],
  AWC=[212.4,215.5,217.9,221,223.9,227.6,231.6,236.1,241.1,245.9,248.75];
function awAt(T,y){if(y<=AWY[0])return T[0];const m=AWY.length;if(y>=AWY[m-1])return T[m-1];let k=0;while(AWY[k+1]<y)k++;   // (Catmull-Rom between the levels)
  const t=(y-AWY[k])/(AWY[k+1]-AWY[k]),p0=T[mx(0,k-1)],p1=T[k],p2=T[k+1],p3=T[mn(m-1,k+2)];
  return 0.5*((2*p1)+(-p0+p2)*t+(2*p0-5*p1+4*p2-p3)*t*t+(-p0+3*p1-3*p2+p3)*t*t*t)}
function widenArms(P0,band,h){
  const n=P0.length/2,P=P0.slice(),mv=new Uint8Array(n);
  for(let i=0;i<n;i++){const x=P0[i*2],y=P0[i*2+1],ax=abs(x);if(y<AWY[0]||y>AWY[AWY.length-1]||ax<168)continue;
    const d=ax>awAt(AWC,y)?awAt(AWL,y):-awAt(AWM,y);if(d!==0){P[i*2]=x<0?x-d:x+d;mv[i]=1}}
  const CO=new Float64Array(n+1),CN=new Float64Array(n+1),cst=new Uint8Array(n);
  for(let i=0;i<n;i++){const j=(i+1)%n;CO[i+1]=CO[i]+hyp(P0[j*2]-P0[i*2],P0[j*2+1]-P0[i*2+1]);CN[i+1]=CN[i]+hyp(P[j*2]-P[i*2],P[j*2+1]-P[i*2+1]);if(mv[i]||mv[(i+1)%n])cst[i]=1}
  const cnt=CO.slice();   // (counted as before; along each run of moved segments, in proportion between the old counts at its ends)
  for(let i=0;i<n;){if(!cst[i]){i++;continue}let b=i;while(b+1<n&&cst[b+1])b++;
    const a0=CO[i],a1=CO[b+1],c0=CN[i],c1=CN[b+1];for(let k=i+1;k<=b;k++)cnt[k]=a0+(CN[k]-c0)*(a1-a0)/(c1-c0);i=b+1}
  const sh=mkShape(P,band,h,true,null,cnt,CO[n],cst);sh.cum=cnt;return sh}
// One elbow, right arm (s = 1): its shapes. The left is the right read from the other side (mirE).
let EG=null;
function buildElbow(s,oHu,oR,oU){
  const E={},cut=(sh,v0,v1)=>(X,Y)=>{fLoc(EF,s,X,Y);return mx(sdf(sh,X,Y),mx(v0-hV,hV-v1))};   // (a stretch of a shaft, v from v0 to v1)
  const box=(P,e)=>{const q=ePts(s,P);let a=[1e9,1e9,-1e9,-1e9];for(const p of q){a=[mn(a[0],p[0]),mn(a[1],p[1]),mx(a[2],p[0]),mx(a[3],p[1])]}return {bx0:a[0]-e,by0:a[1]-e,bx1:a[2]+e,by1:a[3]+e}};
  // the humerus keeps its outline; where it begins it is held within the shaft (its smooth union with the shaft would swell a little there)
  const hS=cut(oHu.sh,-63,-46),hk=eSp(s,EHU);
  E.H=boneOf((X,Y)=>{let f=sMin(hS(X,Y),hk.f(X,Y),4);fLoc(EF,s,X,Y);return mx(f,sdf(oHu.sh,X,Y)-8*sstep(-61,-50,hV))},box([[-26,-64],[22,-64],[-26,6],[22,6]],2));
  // the radius gives way to the capitulum; the ulna to the trochlea and to the head of the radius (its radial notch)
  const rS=cut(oR.sh,32,48),rk=eSp(s,ERA),uS=cut(oU.sh,24,40),uk=eSp(s,EUL);
  E.R=boneOf((X,Y)=>{let f=sMin(rS(X,Y),rk.f(X,Y),4);fLoc(EF,s,X,Y);f=mx(f,sdf(oR.sh,X,Y)-8*sstep(49,38,hV));return sMax(f,2.0-sdf(E.H,X,Y),HKR)},box([[-2,-2],[20,-2],[-2,50],[20,50]],2));
  E.U=boneOf((X,Y)=>{let f=sMin(uS(X,Y),uk.f(X,Y),4);fLoc(EF,s,X,Y);f=mx(f,sdf(oU.sh,X,Y)-8*sstep(41,30,hV));f=sMax(f,2.0-sdf(E.H,X,Y),HKR);return sMax(f,1.6-sdf(E.R,X,Y),HKR)},box([[-23,-4],[1,-4],[-23,42],[1,42]],2));
  const ak=eSp(s,EAN);E.A=boneOf((X,Y)=>sMax(ak.f(X,Y),1.5-sdf(E.R,X,Y),HKR),ak,0.15);
  // the ligaments and the tendon, each with distance along it; the muscles
  E.lg=ELG.map(g=>axisShape(ePts(s,g[1]),t=>mix(g[2],g[3],t),2,0.12));   // (a band wider than the widest of them is half-wide: within it, distance along its outline is known at every point)
  E.mu=EMU.map(m=>{const P=eSp(s,m[1]);return mkShape(thin(traceF(P.f,P.bx0,P.by0,P.bx1,P.by1,0.3,true),0.005),1.5,0.35)});
  // the joint: what lies round its bones out to the capsule, near the joint only (v from -26 to 30)
  const L=[E.H,E.U,E.R,E.A],b=box([[-27,-27],[25,-27],[-27,31],[25,31]],0);
  E.jS=mkShape(thin(traceF((X,Y)=>{let f=1e9;for(const q of L)f=mn(f,sdf(q,X,Y));fLoc(EF,s,X,Y);return mx(f-4,mx(-26-hV,hV-30))},b.bx0,b.by0,b.bx1,b.by1,0.25),0.004),HBB,0.25);
  return E}
function mirE(E){const r={};for(const k of ['H','R','U','A','jS'])r[k]=mirS(E[k]);r.lg=E.lg.map(mirS);r.mu=E.mu.map(mirS);return r}
// A muscle beside the elbow: where the body wall would draw muscle, this one (it leaves the skin, fat and fascia over it to the wall)
function eMuscle(x,y,px,d,o){const X=x/1000,Y=y/1000,dep=-gDb*1000;if(dep<2300+regionFat(X,Y)*(0.8+0.4*vnoise(x/30000,y/30000,201))+110)return false;hMuscle(x,y,px,d,o)}
// The elbow's organs, after the shafts of its humerus (oHu), radius (oR) and ulna (oU) and after the hand: the ends of the three bones, the
// ligaments and the tendon, the joint, the muscles. The shafts are drawn with their ends as one bone (hBone).
function addElbow(s,oHu,oR,oU){
  const E=s>0?(EG=buildElbow(s,oHu,oR,oU)):mirE(EG),nb=[E.H,E.U,E.R,E.A];
  const end=(o,sh,sg,vc,ct,red)=>{const q={sh,fr:EF,s,sg,vc};o.E.push(q);o.sh2=o.sh;o.ct0=1;o.nb=(o.nb||[]).concat(nb.filter(z=>z!==sh));
    return NEW(add(o.name,sh,0,hBone,{sh2:o.sh,E:[q],ct,ct0:1,red,l0:o.l0,l1:o.l1,nb:nb.filter(z=>z!==sh)}))};
  end(oHu,E.H,1,-50,oHu.ct,oHu.red);end(oR,E.R,-1,38,oR.ct,0);end(oU,E.U,-1,30,oU.ct,0);
  const bones=[E.H,E.U,E.R];
  NEW(add('Annular ligament',E.A,0,(x,y,px,d,o)=>{gLab='Annular ligament';fibro(x,y,px,0.84,751)},{}));
  ELG.forEach((g,i)=>{NEW(add(g[0],E.lg[i],0,(x,y,px,d,o)=>{const X=x/1000,Y=y/1000;let db=1e9;for(let k=0;k<3;k++)db=mn(db,sdf(bones[k],X,Y));
    ligamentT(sarc(o.sh,X,Y)*1000,-d*1000,px,db,o.name)},{}))});
  const J=[{sh:E.H,id:1,cen:eW(s,-1,-14)},{sh:E.U,id:2,cen:eW(s,-11,8)},{sh:E.R,id:3,cen:eW(s,9,6)},{sh:E.A,id:4,fc:'Annular ligament'}];
  hEnds(J);
  const nmP=(A,B)=>{const p=A.id<B.id?A.id*10+B.id:B.id*10+A.id;return p===12?'Humeroulnar joint':p===13?'Humeroradial joint':p===23||p===34?'Proximal radioulnar joint':'Elbow joint'};
  NEW(add('Elbow joint',E.jS,0,hJoint,{L:J,cT:2,s,fr:EF,a:0,uni:true,
    lig:(A,B)=>{const p=A.id<B.id?A.id*10+B.id:B.id*10+A.id;return p===12?'Ulnar collateral ligament':p===13||p===14?'Radial collateral ligament':p===23?'Quadrate ligament':''},
    nm:nmP}));
  EMU.forEach((m,i)=>{const a=m[2]*PI/180;NEW(add(m[0],E.mu[i],0,eMuscle,{cx:s*(sin(a)*EF.c+cos(a)*EF.n),sx:-sin(a)*EF.n+cos(a)*EF.c}))});
  return E}
