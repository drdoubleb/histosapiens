// ===== the hand and wrist (coronal section): outline, bones, joints, muscles, tendons =====
// The section passes through the hand in the plane of the palm, as it does through a hand hanging in the anatomical position: it cuts the
// metacarpals and phalanges along their length, the carpus through all its bones but the pisiform, and the distal radius and ulna.
// The metacarpals, thumb first: base (u, v), head centre (u, v), and the radii of base, shaft and head.
const HMC=[[21.6,35.4,40,70.4,6.6,4.4,7.1],[10.4,36.2,23.4,96.2,5.8,3.8,6.5],[1.1,36.6,4.9,93.6,6.1,3.9,6.7],[-8.1,36.2,-12.4,87.2,4.9,3.3,6.1],[-15.4,35.2,-26.8,80.8,5.2,3.3,5.9]];
// The wrist lies on the continuation of the forearm, just radial to the midpoint between the two shafts. In neutral position
// the third metacarpal runs parallel to the forearm. Subtract its own angle in the palm when turning the entire hand.
// u is in mm towards the thumb, v towards the fingertips. s = 1 on the viewer's right (subject's left), -1 on the other side.
const HO=[265,799],HRT=Math.atan(forearmSlope)-Math.atan2(HMC[2][2]-HMC[2][0],HMC[2][3]-HMC[2][1]),HCS=Math.cos(HRT),HSN=Math.sin(HRT);
function hW(s,u,v){return [s*(HO[0]+u*HCS+v*HSN),HO[1]-u*HSN+v*HCS]}
let hU=0,hV=0;
function hLoc(s,X,Y){const dx=s*X-HO[0],dy=Y-HO[1];hU=dx*HCS-dy*HSN;hV=dx*HSN+dy*HCS}   // (the frame's u, v of a point, in hU, hV)
// A frame as an object, for what the hand shares with the other joints of the arm: its origin and the cosine and sine of its turn. fLoc(HF, ...)
// is hLoc(...), sum for sum.
const HF={x:HO[0],y:HO[1],c:HCS,n:HSN};
function fLoc(F,s,X,Y){const dx=s*X-F.x,dy=Y-F.y;hU=dx*F.c-dy*F.n;hV=dx*F.n+dy*F.c}
const hPts=(s,P)=>P.map(p=>hW(s,p[0],p[1]));
// The outline where a field f (mm, negative inside) crosses zero, traced on a grid of h mm over a box (mm): the longest one there is. Rows a
// a few millimetres apart are searched for a crossing to start from (one: the middle row alone, for a shape that is known to cross it).
function traceF(f,x0,y0,x1,y1,h,one){x0-=3*h;y0-=3*h;const nx=Math.ceil((x1-x0)/h)+7,ny=Math.ceil((y1-y0)/h)+7,st=mx(1,Math.round(2.5/h));let b=[];
  for(const p of contour(n=>f(x0+n%nx*h,y0+floor(n/nx)*h),nx,ny,x0,y0,h,(val,q)=>{for(let j=one?ny>>1:1;j<ny-1;j+=one?ny:st)for(let i=0;i<nx-1;i++)if(val(j*nx+i)<0!==val(j*nx+i+1)<0)q.push(j*nx+i)}))if(p.length>b.length)b=p;
  return b}
// Bones that meet at a joint are drawn as a pair: one keeps the outline it was sketched with, and the other gives way to it, its surface there
// becoming the first one's grown by the width of the joint (gap: bone to bone, cartilage and cleft together), so that the two surfaces run
// exactly parallel, convex against concave, and the corners where a joint surface meets the rest of the bone are rounded (HKR). A sketch is a
// sketch; P lists [bone, gap] for each bone it gives way to. A sketch is worked out where it is asked for, not kept on a grid: its function f
// gives the distance from its outline (mm, negative inside), and it carries its box. Only the bones it makes are grids.
const HKR=1.1,HBB=5.2;   // (HBB: how far a bone of the hand measures distance from its outline, mm: as far as a joint reaches)
function giveWay(sk,P,k){return (X,Y)=>{let f=sk.f(X,Y);for(let i=0;i<P.length;i++)f=sMax(f,P[i][1]-sdf(P[i][0],X,Y),k||HKR);return f}}
function boneOf(f,sk,h,band){return mkShape(thin(traceF(f,sk.bx0,sk.by0,sk.bx1,sk.by1,0.2,true),0.004),band||HBB,h||0.3)}   // (band: how far it measures distance, if not HBB)
function skLine(C,R){ // a stroke along the points C (a flat list), of radius R: a number, or a function of the share of the way along
  const n=C.length/2,cum=[0],Rf=typeof R==='number'?()=>R:R;for(let i=1;i<n;i++)cum.push(cum[i-1]+hyp(C[i*2]-C[i*2-2],C[i*2+1]-C[i*2-1]));const L=cum[n-1]||1;
  let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9,rm=0;for(let i=0;i<n;i++){rm=mx(rm,Rf(cum[i]/L));x0=mn(x0,C[i*2]);y0=mn(y0,C[i*2+1]);x1=mx(x1,C[i*2]);y1=mx(y1,C[i*2+1])}
  return {bx0:x0-rm,by0:y0-rm,bx1:x1+rm,by1:y1+rm,f:(X,Y)=>{let b=1e9;
    for(let i=0;i<n-1;i++){const ax=C[i*2],ay=C[i*2+1],ex=C[i*2+2]-ax,ey=C[i*2+3]-ay,l2=ex*ex+ey*ey||1e-12;let t=((X-ax)*ex+(Y-ay)*ey)/l2;t=t<0?0:t>1?1:t;
      const d=hyp(X-ax-t*ex,Y-ay-t*ey)-Rf((cum[i]+t*(cum[i+1]-cum[i]))/L);if(d<b)b=d}return b}}}
function skPoly(C){ // a closed outline through the points C
  const n=C.length/2;let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;for(let i=0;i<n;i++){x0=mn(x0,C[i*2]);y0=mn(y0,C[i*2+1]);x1=mx(x1,C[i*2]);y1=mx(y1,C[i*2+1])}
  return {bx0:x0,by0:y0,bx1:x1,by1:y1,f:(X,Y)=>{let b=1e9,ins=false;
    for(let i=0,j=n-1;i<n;j=i++){const ax=C[j*2],ay=C[j*2+1],bx=C[i*2],by=C[i*2+1],ex=bx-ax,ey=by-ay,l2=ex*ex+ey*ey||1e-12;if((ay>Y)!==(by>Y)&&X<ax+(Y-ay)/(by-ay)*ex)ins=!ins;
      let t=((X-ax)*ex+(Y-ay)*ey)/l2;t=t<0?0:t>1?1:t;const dx=X-ax-t*ex,dy=Y-ay-t*ey,d=dx*dx+dy*dy;if(d<b)b=d}return ins?-sqrt(b):sqrt(b)}}}
const skSt=(s,P,R)=>skLine(crSpline(hPts(s,P),false,0.4),R);   // a sketch: a stroke through P (u, v), of radius R
const skSp=(s,P)=>skPoly(crSpline(hPts(s,P),true,0.5));       // a closed spline through P
// A tubular bone (metacarpal or phalanx), from the middle of its base P0 along the angle a (radians from the axis of the hand, towards the thumb),
// L long: radii of base, shaft and head; its head is the round end. tuft: a distal phalanx, whose end is the tuft.
function skLong(s,P0,a,L,Rb,Rs,Rh,tuft){const du=sin(a),dv=cos(a),p=t=>[P0[0]+du*t,P0[1]+dv*t],e=L-Rh;
  return skLine(hPts(s,[p(0.8*Rb),p(e)]).flat(),t=>Rs+(Rb-Rs)*sstep(tuft?0.4:0.3,0,t)+(Rh-Rs)*sstep(tuft?0.6:0.68,1,t))}
// The digits: the angle of the phalanges (degrees towards the thumb); for each phalanx its length and the radii of base, shaft and head (or tuft);
// the width of each joint (MCP, then interphalangeal); the half-width of the digit's soft tissue over its bone at the proximal phalanx and at the tip.
const HDG=[[20,[[31,6.4,4.4,5.4],[22,5.4,3.4,4.6]],[1.9,1.4],[5.8,5.4]],
  [6.5,[[40,6,4,4.8],[24,5,3.4,4.1],[17,4.2,2.3,3.4]],[1.9,1.5,1.3],[5,4.9]],
  [1,[[43,6.2,4.1,5],[27,5.1,3.5,4.2],[18,4.3,2.4,3.5]],[1.9,1.5,1.3],[5,4.9]],
  [-5,[[41,5.8,3.9,4.8],[26,4.9,3.3,4],[18,4.1,2.3,3.4]],[1.9,1.5,1.3],[4.9,4.8]],
  [-11.5,[[33,5.2,3.5,4.4],[19,4.4,3,3.6],[16,3.8,2.1,3.1]],[1.8,1.4,1.2],[4.6,4.5]]];
const HPN=[['Thumb','Index finger','Middle finger','Ring finger','Little finger'],['Proximal phalanx','Middle phalanx','Distal phalanx']];
const HYT=680,HYS=710,HYP=720,HYW=[692,700];   // the outlines coincide through HYS, beyond the blend at HYW
// One hand: its bones, joints, tendons and muscles, added to the coronal list after the shafts of its radius (oR) and ulna (oU), and its outline.
function buildHand(s,oR,oU){
  const B={},pt=(u,v)=>hW(s,u,v),dir=a=>[sin(a),cos(a)],at=(P,a,t)=>[P[0]+sin(a)*t,P[1]+cos(a)*t];
  // -- the carpus, the distal radius and ulna, and the bases of the metacarpals --
  const sk={
    Ca:skSt(s,[[-0.4,12.6],[0.1,21],[0.7,28.4]],t=>mix(5.2,6.1,t)),
    Ha:skSp(s,[[-7.2,15.2],[-10.6,17.4],[-16.4,20.8],[-19.4,26.2],[-19,32.4],[-13,34.6],[-7,33.6],[-5.6,24]]),
    Td:skSp(s,[[6,20.6],[9.6,19],[13.6,21.4],[14.9,27.4],[13.9,33.6],[9.6,34.6],[6.1,33.2],[5.4,26.6]]),
    Sc:skSt(s,[[5.4,4.6],[10.6,12.2],[16.6,20.4]],t=>5.4-1.1*sin(PI*t)),
    Lu:skSp(s,[[-2.4,1],[2.4,2.4],[4,8],[2.8,15],[-2.2,16.4],[-7.2,15],[-8.2,8],[-7,2.4]]),
    Tq:skSp(s,[[-8,6.2],[-12,4.2],[-16.6,5],[-19.6,9.6],[-18.2,15.2],[-12.6,17.8],[-8,14.6]]),
    Tm:skSp(s,[[14.2,21.6],[18.6,20.2],[23.2,22.6],[26.2,27.6],[25.6,32.6],[21.6,35.2],[16,34.2],[14.4,28]])};
  B.Ca=boneOf(sk.Ca.f,sk.Ca);   // (the capitate keeps its outline as sketched; the bones round it give way to it)
  B.Ha=boneOf(giveWay(sk.Ha,[[B.Ca,1.5]]),sk.Ha);
  B.Td=boneOf(giveWay(sk.Td,[[B.Ca,1.5]]),sk.Td);
  B.Sc=boneOf(giveWay(sk.Sc,[[B.Ca,1.6]]),sk.Sc);
  B.Lu=boneOf(giveWay(sk.Lu,[[B.Ca,1.6],[B.Sc,1.4]]),sk.Lu);
  B.Tq=boneOf(giveWay(sk.Tq,[[B.Ha,1.5],[B.Lu,1.4]]),sk.Tq);
  B.Tm=boneOf(giveWay(sk.Tm,[[B.Sc,1.6],[B.Td,1.4]]),sk.Tm);
  // The ulna: its shaft as it always was, down to a level where the head takes over (UC), the head and the styloid process at its medial side.
  const cut=(sh,vc)=>(X,Y)=>{hLoc(s,X,Y);return mx(sdf(sh,X,Y),vc-hV)};   // a shaft from vc down
  const UC=-14,RC=-22,uHead=skSt(s,[[-13.4,-9],[-13.6,-7.6]],6.3),uSty=skSt(s,[[-19,-9],[-19.6,-1.2],[-19.8,1.6]],t=>mix(2.6,1.3,t)),uS=cut(oU.sh,UC-10);
  const box=(P,e)=>{const q=hPts(s,P);let a=[1e9,1e9,-1e9,-1e9];for(const p of q){a=[mn(a[0],p[0]),mn(a[1],p[1]),mx(a[2],p[0]),mx(a[3],p[1])]}return {bx0:a[0]-e,by0:a[1]-e,bx1:a[2]+e,by1:a[3]+e}};
  B.U=boneOf((X,Y)=>sMin(sMin(uS(X,Y),uHead.f(X,Y),4),uSty.f(X,Y),1.6),box([[-22,UC-10],[-5,UC-10],[-22,3],[-5,3]],2));
  // The radius: its shaft, and the end, wide, with the styloid process on its lateral side; it gives way to the scaphoid and lunate (its two
  // fossae) and, at its medial side, to the head of the ulna (the sigmoid notch).
  const rEnd=skSp(s,[[0.5,-39],[-0.9,-27],[-2.8,-19],[-6.6,-10],[-7.6,-1.2],[-3,1.6],[4.2,3.6],[11.4,6.2],[15.6,9.4],[17.6,8],[17.8,2],[16.9,-8],[15.3,-20],[13.7,-30],[12,-39]]);
  // Blend from the shaft to the flare over 11 mm. A smooth union of two nearly coincident edges leaves a ridge on the cortex.
  B.R=boneOf((X,Y)=>{hLoc(s,X,Y);
    let f=mx(RC-11-hV,mix(sdf(oR.sh,X,Y),rEnd.f(X,Y),sstep(RC-11,RC,hV)));
    f=sMax(f,1.7-sdf(B.Sc,X,Y),HKR);f=sMax(f,1.7-sdf(B.Lu,X,Y),HKR);return sMax(f,1.5-sdf(B.U,X,Y),HKR)},box([[-10,RC-11],[22,RC-11],[-10,11],[22,11]],2));
  // The triangular fibrocartilage: a disc from the medial edge of the radius, to which it is bound, across the head of the ulna to the base of
  // its styloid; the lunate and the triquetrum lie on it.
  const tSk=skSp(s,[[-7.6,-1.6],[-11,-1.2],[-15,-1.4],[-18.4,-2.2],[-19.2,0.6],[-17.4,3],[-13,3.2],[-9.6,2.6],[-6.4,1.6]]);
  B.T=boneOf((X,Y)=>{let f=tSk.f(X,Y);f=sMax(f,1.0-sdf(B.U,X,Y),HKR);f=sMax(f,1.4-sdf(B.Lu,X,Y),HKR);f=sMax(f,1.4-sdf(B.Tq,X,Y),HKR);return mx(f,-0.3-sdf(B.R,X,Y))},tSk,0.15);   // (it runs a little way into the radius, which is before it in the list: no crack between them)
  // The metacarpals: each base gives way to the carpal bones it sits on, and to the metacarpal beside it.
  const mc=HMC.map((m,i)=>{const a=atan2(m[2]-m[0],m[3]-m[1]),L=hyp(m[2]-m[0],m[3]-m[1])+m[6];return {a,L,sk:skLong(s,[m[0],m[1]],a,L,m[4],m[5],m[6]),H:[m[2],m[3]],Rh:m[6]}});
  const MCG=[[[B.Tm,1.5]],[[B.Td,1.5],[B.Ca,1.5],[B.Tm,1.4]],[[B.Ca,1.5]],[[B.Ha,1.5],[B.Ca,1.4]],[[B.Ha,1.5]]];
  for(let i=0;i<5;i++){const P=MCG[i].slice();if(i>1)P.push([mc[i-1].sh,1.2]);mc[i].sh=boneOf(giveWay(mc[i].sk,P),mc[i].sk);mc[i].sk=null}
  // -- the digits: each phalanx gives way, at its base, to the head before it --
  const dg=HDG.map((D,f)=>{const a=D[0]*PI/180,ph=[];let prev=mc[f],P0=at(prev.H,a,prev.Rh+D[2][0]);
    D[1].forEach((q,k)=>{const last=k===D[1].length-1,sk0=skLong(s,P0,a,q[0],q[1],q[2],q[3],last),o={sk:sk0,a,P0,L:q[0],Rh:q[3],H:at(P0,a,q[0]-q[3])};
      o.sh=boneOf(giveWay(sk0,[[prev.sh,D[2][k]]]),sk0,0.25);o.sk=null;ph.push(o);prev=o;if(!last)P0=at(o.H,a,q[3]+D[2][k+1])});
    return {a,ph,tip:at(ph[ph.length-1].P0,a,ph[ph.length-1].L)}});
  return {B,mc,dg,s,pt}
}
// The hand's outline. The body's outline has a mitten here; the hand has an outline of its own, which is the body's, point for point, down the
// forearm to the level HYS, so that between the levels HYW, where the hand's outline takes over, the two are the same. Below HYS it is the outline
// of the hand's own field: the distal forearm and palm (HPALM), and each digit a stroke over its
// bones, as wide as the bone and the soft tissue over it, joined to the palm with a fillet, which makes the web between each two digits.
// Distance along it is the body's down the forearm; round the hand it counts on from there at about its own length to the tip of a digit, and
// from there back down to the body's count at the other side of the wrist, each side of that point the mirror image of the other: so the skin of
// the forearm runs on into the hand's without a step.
// Taper around the shafts, allowing room medially for the tendon and sheath of extensor carpi ulnaris.
const HPALM=[[21.7,-64],[21.6,-46],[22,-30],[22.8,-15],[24.2,-3],[26.4,6],[29.6,17],[33.6,32],[36.6,49],[36.4,66],[34,82],[28,98],[14.5,107],[-4,105.5],[-23.5,99],[-33,92],[-37.5,78],[-38.5,58],[-36.5,38],[-33.8,20],[-31.4,6],[-30.1,-6],[-30,-21],[-30.5,-37],[-31.3,-53],[-32.6,-69]];
function handOutline(H){
  if(H.out)return H.out;
  if(H.s<0){const o=HG.out;return Object.assign({},o,{sh:mirS(o.sh),s:-1,x0:-o.x1,x1:-o.x0})}
  const s=H.s,B=S.body,P=B.poly,C=B.cum,V=i=>[P[i*2],P[i*2+1]];
  // the run of the body's outline round this arm below HYT; in it, the points where the taper starts (HYP) and the last points above HYS, at each end
  const arm=i=>s*P[i*2]>190&&P[i*2+1]>HYT;let i0=0;while(!(arm(i0)&&!arm(i0-1)))i0++;let i1=i0;while(arm(i1+1))i1++;
  let a=i0;while(P[a*2+3]<HYS)a++;let b=i1;while(P[b*2-1]<HYS)b--;
  let wa=i0;while(P[wa*2+3]<HYP)wa++;let wb=i1;while(P[wb*2-1]<HYP)wb--;
  const pc=[];for(let i=i0;i<wa;i++)pc.push(P[i*2],P[i*2+1]);
  const mid=crSpline([V(wa-1),V(wa)].concat(hPts(s,HPALM),[V(wb),V(wb+1)]),false,1);pc.push(...mid.slice(2,mid.length-2));
  for(let i=wb;i<=i1;i++)pc.push(P[i*2],P[i*2+1]);
  const parts=[mkShape(pc,8,0.5)],tips=[];   // (a band wider than the fillets, or the smooth union of what lies beyond the bands would sink below zero)
  const rAlong=(Q,R)=>{const c=[0];for(let i=1;i<Q.length;i++)c.push(c[i-1]+hyp(Q[i][0]-Q[i-1][0],Q[i][1]-Q[i-1][1]));const L=c[c.length-1];
    return t=>{const d=t*L;let i=1;while(i<c.length-1&&c[i]<d)i++;return mix(R[i-1],R[i],sstep(c[i-1],c[i],d))}};
  H.dg.forEach((g,f)=>{const D=HDG[f],m=H.mc[f],ph=g.ph,Q=[],R=[],st=k=>mix(D[3][0],D[3][1],k/ph.length);
    if(f===0){const M=HMC[0];Q.push([mix(M[0],M[2],0.5),mix(M[1],M[3],0.5)]);R.push(M[5]+D[3][0]+4)}
    Q.push(m.H);R.push(m.Rh+D[3][0]);
    ph.forEach((o,k)=>{const q=D[1][k],last=k===ph.length-1;Q.push([o.P0[0]+sin(g.a)*o.L*0.5,o.P0[1]+cos(g.a)*o.L*0.5]);R.push(q[2]+st(k+0.5));
      if(!last){Q.push(o.H);R.push(q[3]+st(k+1))}else{Q.push([g.tip[0]-sin(g.a)*q[3],g.tip[1]-cos(g.a)*q[3]]);R.push(q[3]+D[3][1])}});
    parts.push(mkShape(strokeP(hPts(s,Q),rAlong(Q,R),1,true),8,0.5));tips.push(hW(s,g.tip[0]+sin(g.a)*D[3][1],g.tip[1]+cos(g.a)*D[3][1]))});
  // Use narrower fillets between the fingers so the webs end near the bases of the proximal phalanges.
  const F=(X,Y)=>{let f=sdf(parts[0],X,Y);for(let i=1;i<parts.length;i++)f=sMin(f,sdf(parts[i],X,Y),i<3?6:i<5?3.4:2.25);return mx(f,HYT-4-Y)};
  let x0=1e9,x1=-1e9,y1=0;for(const q of parts){x0=mn(x0,q.bx0);x1=mx(x1,q.bx1);y1=mx(y1,q.by1)}
  const T=thin(traceF(F,x0,HYT-8,x1,y1+2,0.25),0.006),m=T.length/2;
  const near=(x,y)=>{let k=0,q=1e9;for(let j=0;j<m;j++){const d=hyp(T[j*2]-x,T[j*2+1]-y);if(d<q){q=d;k=j}}return k};
  const ka=near(P[a*2],P[a*2+1]),kb=near(P[b*2],P[b*2+1]);
  let dr=1;{let k=ka,top=false;while(k!==kb){if(T[k*2+1]<HYT)top=true;k=(k+1)%m}if(top)dr=-1}   // (from ka to kb round the hand, not across the top)
  const O=[];for(let i=i0;i<=a;i++)O.push(P[i*2],P[i*2+1]);const qa=O.length/2;
  for(let k=(ka+dr+m)%m;k!==kb;k=(k+dr+m)%m)O.push(T[k*2],T[k*2+1]);const qb=O.length/2;
  for(let i=b;i<=i1;i++)O.push(P[i*2],P[i*2+1]);
  const N=O.length/2,cnt=new Float64Array(N+1),L=[0];for(let i=0;i<qa;i++)cnt[i]=C[i0+i];for(let i=qb;i<N;i++)cnt[i]=C[b+i-qb];
  for(let i=qa;i<=qb;i++)L.push(L[L.length-1]+hyp(O[i*2]-O[i*2-2],O[i*2+1]-O[i*2-1]));
  const Lh=L[L.length-1],Lo=C[b]-C[a],tf=(Lo+Lh)/2;
  // the turn: at whichever tip of a digit lies nearest the place where an unstretched count would turn back
  let kf=qa,bt=1e9;for(const t of tips){let k=qa,q=1e9;for(let i=qa;i<qb;i++){const d=hyp(O[i*2]-t[0],O[i*2+1]-t[1]);if(d<q){q=d;k=i}}if(abs(L[k-qa+1]-tf)<bt){bt=abs(L[k-qa+1]-tf);kf=k}}
  const Tf=L[kf-qa+1],r=Lo/(2*Tf-Lh);
  for(let i=qa;i<qb;i++){const l=L[i-qa+1];cnt[i]=C[a]+(l<=Tf?r*l:r*Tf-r*(l-Tf))}
  cnt[N]=cnt[0];
  const sh=mkShape(O,10,0.5,true,[B.x0,B.y0],cnt,B.L);sh.hz=B.hz;
  return H.out={sh,s,x0:sh.x0,y0:sh.y0,x1:sh.x0+(sh.nx-1)*sh.h,y1:sh.y0+(sh.ny-1)*sh.h,w:(X,Y)=>sstep(HYW[0],HYW[1],Y),wall:handWall,r,tf:Tf}
}
// The hand's organs, added to the coronal list: the ends of the radius and ulna (their shafts, oR and oU, already in the list, are drawn with the
// ends as one bone), the carpal bones, the triangular fibrocartilage, the metacarpals and phalanges, then the joints: the wrist (radiocarpal,
// distal radioulnar, midcarpal, intercarpal, carpometacarpal and intermetacarpal, which lie close together and are drawn as one), and one for each digit.
const HCN=['Scaphoid','Lunate','Triquetrum','Trapezium','Trapezoid','Capitate','Hamate'],HMN=['First','Second','Third','Fourth','Fifth'];
// The hand on the viewer's left is the mirror image of the one on the right: each of its shapes is the right hand's read from the other side
// (mirS, in the shapes: the same grids, not copies of them), distance along an outline, where one is kept, counted the other way round, as it
// is along the body's own outline there.
let HG=null;   // the right hand, once built
function mirH(H){const B={};for(const k in H.B)B[k]=mirS(H.B[k]);
  return {B,s:-1,mc:H.mc.map(m=>Object.assign({},m,{sh:mirS(m.sh)})),dg:H.dg.map(g=>Object.assign({},g,{ph:g.ph.map(o=>Object.assign({},o,{sh:mirS(o.sh)}))})),
    wS:mirS(H.wS),dj:H.dj.map(mirS),mu:H.mu.map(mirS),td:H.td.map(mirS),da:mirS(H.da),dn:mirS(H.dn),out:null}}
// Where the bones of a joint list carry articular cartilage, the cartilage needs a coordinate along the surface for its rows and columns of cells:
// distance along the outline, without a step anywhere it has cartilage. Each bone gets one centre, or one at each end for a long bone, and round
// each centre a table of distance along the surface in 72 directions (from where a ray from the centre meets the surface). The seam where the
// count closes is put where there is no cartilage: down the shaft of a long bone, or at the place on the surface furthest from any other bone.
const HAN=72;
function hEnds(L){
  for(const w of L){if(w.fc){w.e=null;continue}const sh=w.sh,f=(X,Y)=>-sdf(sh,X,Y),E=[];
    const table=(cx,cy,ux,uy,cap)=>{const P=[];for(let k=0;k<=HAN;k++){const t=PI*(2*k/HAN-1),c=cos(t),n=sin(t),dx=ux*c-uy*n,dy=uy*c+ux*n;let r=0;
        for(let j=0;j<60&&r<cap;j++){const v=f(cx+dx*r,cy+dy*r);if(v<0.004)break;r+=v}P.push(cx+dx*mn(r,cap),cy+dy*mn(r,cap))}
      const T=new Float32Array(HAN+1);for(let k=1;k<=HAN;k++)T[k]=T[k-1]+hyp(P[k*2]-P[k*2-2],P[k*2+1]-P[k*2-1]);return {P,T}};
    if(w.ax){const A=w.ax;   // a long bone: a centre in each end, where the largest circle that fits the end touches it on the axis
      for(const k of [0,1]){const ux=k?A[2]:-A[2],uy=k?A[3]:-A[3];let ex=A[0]+A[2]*A[4]*0.5,ey=A[1]+A[3]*A[4]*0.5;
        for(let j=0;j<400&&f(ex,ey)>0;j++){ex+=ux*0.1;ey+=uy*0.1}
        let r=0.3;while(r<8&&f(ex-ux*(r+0.1),ey-uy*(r+0.1))>=(r+0.1)*0.97)r+=0.1;
        const cx=ex-ux*r,cy=ey-uy*r;E.push({x:cx,y:cy,ux,uy,t:table(cx,cy,ux,uy,3*r+2).T,o:k*50})}}
    else{ // any other: a centre at its deepest point, and the seam where the surface is furthest from every other bone of the list
      let cx=0,cy=0,b=-1e9;if(w.cen){cx=w.cen[0];cy=w.cen[1]}else for(let Y=sh.by0;Y<=sh.by1;Y+=0.4)for(let X=sh.bx0;X<=sh.bx1;X+=0.4){const v=f(X,Y);if(v>b){b=v;cx=X;cy=Y}}   // (cen: a centre given, for a bone with a head on a neck, from which its whole surface is in sight)
      const {P}=table(cx,cy,1,0,60);let kf=0,fb=-1e9;
      for(let k=0;k<HAN;k++){let q=1e9;for(const o of L)if(o!==w)q=mn(q,sdf(o.sh,P[k*2],P[k*2+1]));if(q>fb){fb=q;kf=k}}
      const t=PI*(2*kf/HAN-1),ux=-cos(t),uy=-sin(t);   // (the direction at angle pi from u is the free one)
      E.push({x:cx,y:cy,ux,uy,t:table(cx,cy,ux,uy,60).T,o:0})}
    w.e=E}}
function addHand(s,oR,oU){
  const H=s>0?(HG=buildHand(s,oR,oU)):mirH(HG),B=H.B,all=[],nbOf=o=>all.filter(q=>q!==o&&q.sh.bx1+HJC>o.sh.bx0&&q.sh.bx0-HJC<o.sh.bx1&&q.sh.by1+HJC>o.sh.by0&&q.sh.by0-HJC<o.sh.by1).map(q=>q.sh);
  const ax=(P0,a,L)=>{const p=hW(s,P0[0],P0[1]),q=hW(s,P0[0]+sin(a),P0[1]+cos(a));return [p[0],p[1],q[0]-p[0],q[1]-p[1],L]};
  const bn=(name,sh,ct,ct0,ex)=>{const o=NEW(add(name,sh,0,hBone,Object.assign({ct,ct0,s,id:all.length+1},ex||{})));all.push(o);return o};
  // the radius and ulna: their shafts take the function that draws them with their ends; the ends are organs of their own, after them
  for(const [o,sh,vc] of [[oR,B.R,-22],[oU,B.U,-14]]){const q={sh,fr:HF,s,sg:1,vc,nb:null,hol:null};o.sh2=o.sh;o.E.push(q);o.ct0=1;o.id=all.length+1;all.push(o);
    const e=NEW(add(o.name,sh,0,hBone,{sh2:o.sh,E:[q],ct:o.ct,ct0:1,red:0,l0:o.l0,l1:o.l1,id:o.id}));o.end=e}
  const cb=['Sc','Lu','Tq','Tm','Td','Ca','Ha'].map((k,i)=>bn(HCN[i],B[k],0.5,0.5));
  const T=NEW(add('Triangular fibrocartilage',B.T,0,(x,y,px,d,o)=>{hLoc(s,x/1000,y/1000);gLab='Fibrocartilage';meniscusT(x,y,px,hU+19.6)},{s}));
  if(s>0)addPsA(H.dg[1]);
  const mc=H.mc.map((m,i)=>bn(HMN[i]+' metacarpal',m.sh,1.1,0.45,{ax:ax(HMC[i],m.a,m.L)}));
  const ph=H.dg.map((g,f)=>g.ph.map((o,k)=>bn(HPN[1][f===0&&k===1?2:k]+(f===0?' of the thumb':' of the '+HPN[0][f].toLowerCase()),o.sh,0.8,0.35,{ax:ax(o.P0,g.a,o.L)})));
  for(const o of all)o.nb=nbOf(o).concat(o===oR||o===oU||o.name==='Lunate'||o.name==='Triquetrum'?[B.T]:[]);
  oR.end.nb=oR.nb;oU.end.nb=oU.nb;
  // the wrist: what lies round and between its bones out to the capsule, and in the carpus, beyond the joints, the ligaments between the bones
  const W=[{sh:B.R,id:1},{sh:B.U,id:2},{sh:B.T,id:3,fc:'Triangular fibrocartilage'}].concat(cb.map((o,i)=>({sh:o.sh,id:4+i})),mc.map((o,i)=>({sh:o.sh,id:11+i,cl:HMC[i][1]+(i?9:12),ax:o.ax})));   // (cl: the wrist reaches along each metacarpal no further than this)
  hEnds(W);
  const grow=(L,g,x0,y0,x1,y1)=>mkShape(thin(traceF((X,Y)=>{let f=1e9;for(const w of L){let v=sdf(w.sh,X,Y);if(w.cl){hLoc(s,X,Y);v=mx(v,hV-w.cl)}if(v<f)f=v}return f-g},x0,y0,x1,y1,0.2),0.004),HBB,0.25);
  const bx=L=>{let a=[1e9,1e9,-1e9,-1e9];for(const w of L){a=[mn(a[0],w.sh.bx0),mn(a[1],w.sh.by0),mx(a[2],w.sh.bx1),mx(a[3],w.sh.by1)]}return a};
  const wb=bx(W),wS=H.wS||(H.wS=grow(W,4,wb[0],wb[1],wb[2],wb[3]));
  const grp=id=>id<3?'R':id===3?'T':id<7?'P':id<11?'D':'M';
  NEW(add('Wrist',wS,0,hJoint,{L:W,cT:1.8,s,fr:HF,bb:HBB,rc1:3.2,rc0:2.4,a:0,
    // Beyond the capsule the carpus is bound by fibrous tissue. The level limits its extent only.
    fill:(X,Y)=>{if(sdf(wS,X,Y)>-3.3)return false;hLoc(s,X,Y);return hV>1&&hV<46},
    lig:(A,Bo)=>{const i=mn(A.id,Bo.id),j=mx(A.id,Bo.id);
      if(i===1&&j===4)return 'Radial collateral ligament';
      if((i===2||i===3)&&j===6)return 'Ulnar collateral ligament';
      // Only neighbours in a row of carpals or between the bases of metacarpals II to V.
      return j===i+1&&(i===4||i===5||i>=7&&i<=9||i>=12)?'Interosseous ligament':''},
    tie:(A,Bo)=>(A.id===1&&Bo.id===3)||(A.id===3&&Bo.id===1),
    nm:(A,Bo)=>{const g=grp(A.id)+grp(Bo.id),h=g.split('').sort().join(''),th=A.id===11||Bo.id===11;
      return h==='RR'||h==='RT'?'Distal radioulnar joint':h==='PR'||h==='PT'?'Radiocarpal joint':h==='DP'?'Midcarpal joint':h==='DD'||h==='PP'?'Intercarpal joint':
        h==='MM'?(th?'First carpometacarpal joint':'Intermetacarpal joint'):h==='DM'?(th?'First carpometacarpal joint':'Carpometacarpal joint'):'Wrist joint'}}));
  // the digits: the joints between the head of each bone and the base of the next
  if(!H.dj)H.dj=H.dg.map((g,f)=>{const m=H.mc[f],e=g.ph[g.ph.length-1];return mkShape(strokeP(hPts(s,[[m.H[0]-sin(g.a)*2,m.H[1]-cos(g.a)*2],e.P0]),m.Rh+3.4,2,true),2,0.3)});
  H.dg.forEach((g,f)=>{const L=[{sh:mc[f].sh,id:20+f*4,ax:mc[f].ax}].concat(ph[f].map((o,k)=>({sh:o.sh,id:21+f*4+k,ax:o.ax})));
    hEnds(L);
    NEW(add(f===0?'Thumb':HPN[0][f],H.dj[f],0,hJoint,{L,cT:1.6,s,fr:HF,bb:HBB,rc1:3.2,rc0:2.4,a:g.a,lig:()=>'Collateral ligament',
      nm:(A,Bo)=>{const k=mx(A.id,Bo.id)-21-f*4;return k===0?'Metacarpophalangeal joint':f===0?'Interphalangeal joint':k===1?'Proximal interphalangeal joint':'Distal interphalangeal joint'}}))});
  // In this plane the intrinsic tendons approach the sides of the phalangeal bases, superficial to the collateral ligaments.
  if(s>0)H.mt=HMT.map(([,,r,P])=>{
    const q=hPts(1,P),sh=mkShape(strokeP(q,t=>r*(0.1+0.9*sstep(0,0.32,t)),0.5,true),0.65,0.12);
    // Extend the fibre coordinates beyond the rounded ends so that the rows of tenocytes stay straight.
    const past=(p,b)=>[p[0]+0.2*(p[0]-b[0]),p[1]+0.2*(p[1]-b[1])],n=q.length;
    q.push(past(q[n-1],q[n-2]));q.unshift(past(q[0],q[1]));
    return {sh,cv:mkCurve(crSpline(q,false,0.4),r+0.48,0.2)}});
  HMT.forEach(([name,f],i)=>{const {sh,cv}=HG.mt[i];
    NEW(add(name,s>0?sh:mirS(sh),0,hTendon,{cv,base:ph[f][0].sh}))});
  // An oblique cut through a proper palmar digital bundle on the radial side of the middle finger.
  // Only short lengths lie in plane. The arch and common trunks are palmar to the metacarpals.
  const a=HRT+H.dg[2].a;
  if(!H.da){
    H.da=mkShape(ellP(...hW(1,12.1,112.8),0.44,3.4,-a),0.48,0.06,true);
    H.dn=mkShape(ellP(...hW(1,13.7,110.75),0.76,4.05,-a),0.5,0.08)}
  NEW(add('Proper palmar digital artery',H.da,0.15,vessel,{art:true,w:150,xs:true}));
  const [x,y]=hW(s,13.7,110.75),dx=s*sin(a)*6,dy=cos(a)*6;
  NEW(add('Proper palmar digital nerve',H.dn,0,nerve,{cv:mkCurve([x-dx,y-dy,x+dx,y+dy],1.2,0.2)}));
  // the muscles of the hand, and the tendon of extensor carpi ulnaris beside the head of the ulna
  if(!H.mu){const out=handOutline(H).sh,MU=HMU.map(m=>{const P=skSp(s,m[1]);return mkShape(thin(traceF(m[3]?(X,Y)=>sMax(P.f(X,Y),5.8+sdf(out,X,Y),1.5):P.f,P.bx0,P.by0,P.bx1,P.by1,0.25,true),0.004),1.5,0.3)});
    H.mu=MU;H.td=[axisShape(hPts(s,HECU),t=>mix(1.6,1.2,sstep(0.6,1,t)),2,0.12)]}   // (distance along the tendon's own line, the same at both sides of it; its band wider than it is half-wide)
  HMU.forEach((m,i)=>{const a=m[2]*PI/180;NEW(add(m[0],H.mu[i],0,hMuscle,{cx:s*(sin(a)*HCS+cos(a)*HSN),sx:-sin(a)*HSN+cos(a)*HCS}))});
  NEW(add('Extensor carpi ulnaris',H.td[0],0.36,hTendon,{}));
  return H;
}
// The muscles of the hand, each an outline (u, v) and the direction of its fibres (degrees towards the thumb); clip: kept as deep as the fat under the skin.
const HMU=[['Thenar muscles',[[19.8,29.7],[25.3,42.3],[32.6,56.3],[39.2,68.5],[42.1,74.4],[47.2,68.5],[48.3,58],[41.3,44.1],[29.8,32.5],[22.3,26.1]],28,1],
  ['Adductor pollicis',[[12,42],[15.6,56],[20.8,65],[26,70],[31.4,74],[34,74],[31,64],[27.4,52],[23.6,42.5],[17,40.5]],55,1],
  ['Interosseous muscles',[[18,57],[22,63],[30,74],[31,82],[29.5,89],[27.5,90],[22,84],[18,71]],17,0],
  ['Interosseous muscles',[[11.8,42.5],[14.6,57],[16,74],[15,83],[13,88],[11,88],[7,81],[3,59],[2,43.5],[6.5,41.5]],3,0],
  ['Interosseous muscles',[[1.8,43],[3,59],[1,76],[-1,83],[-3,87],[-5,86],[-8,81],[-10.8,71],[-8.6,42.5],[-3.4,41.5]],-2,0],
  ['Interosseous muscles',[[-8.6,42.5],[-9.8,57],[-12,72],[-16,78],[-19.5,80],[-21,78],[-24.6,72.5],[-21,57],[-16.4,41.5],[-12.4,40]],-12,0],
  ['Hypothenar muscles',[[-16,26.8],[-18.5,44.7],[-23.3,64.2],[-27,81],[-30.7,85.2],[-34.5,78],[-34,62],[-28.6,45.2],[-24.5,31.5],[-20.4,25.8]],-14,1],
  ['Pronator quadratus',[[-17,-47],[-15.5,-30],[-14,-17],[-5,-15.5],[7,-17],[6,-30],[5,-47],[-6,-50]],94,0]];   // (between the shafts, transverse to the forearm)
const HECU=[[-24.8,-40],[-24.4,-30],[-24.1,-20],[-24.2,-10],[-24,2],[-22.9,16],[-21.7,26],[-20.3,32],[-19.2,35]];


// The slips caught in the section, from the muscle belly into the base of the proximal phalanx. The dorsal interossei
// abduct from the middle digit: radial side of index, both sides of middle, ulnar side of ring. Their dorsal expansions,
// the long digital extensors and the palmar flexors lie out of this plane.
const HMT=[
  ['Abductor pollicis brevis tendon',0,0.55,[[40.5,59],[44.4,64],[47.8,69],[48,72],[49.7,77],[51.5,81],[51.75,83.4],[50,86]]],
  ['Adductor pollicis tendon',0,0.85,[[24,64],[29.5,69.5],[32.5,73],[35.3,77.8],[37.2,81],[38,83.5],[39.8,85.5]]],
  ['Dorsal interosseous tendon',1,0.56,[[26,78],[28.4,85],[29.5,91],[30.7,96],[31.1,101],[31.1,105],[31.08,107.8],[29.7,110]]],
  ['Dorsal interosseous tendon',2,0.9,[[12,76],[12.9,85],[13.1,94],[12.8,100],[12,105],[11.6,107.8],[10,110]]],
  ['Dorsal interosseous tendon',2,0.88,[[-4,76],[-3.8,87],[-3.8,94],[-3.15,102],[-2,106.5],[0,109]]],
  ['Dorsal interosseous tendon',3,0.77,[[-17.4,70],[-19.3,78],[-19.7,87],[-20.2,94],[-20.15,99],[-19.8,100.5],[-18,103]]],
  ['Abductor digiti minimi tendon',4,0.48,[[-30,66],[-32.8,73],[-33.55,80],[-34.15,86],[-34.55,90],[-34.45,92],[-33,94]]]];
