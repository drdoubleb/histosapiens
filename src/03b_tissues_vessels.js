// ===== blood vessels: the wall round a lumen =====
// o.w: thickness of the wall, um; o.art: an artery. Four kinds of wall, told by those two unless the vessel says otherwise:
//   an elastic artery (the aorta and its first branches, the pulmonary arteries): a thick intima of loose tissue under the endothelium, a media of
//     wavy elastic lamellae with smooth muscle between them, and a thinner adventitia that carries the wall's own vessels;
//   a muscular artery: endothelium on a scalloped internal elastic lamina, a media of smooth muscle, an external elastic lamina, and an adventitia
//     about as thick as the media;
//   a great vein (the venae cavae): a thin media, and a thick adventitia holding bundles of smooth muscle that run the length of the vessel;
//   a medium vein: a thin wall, a few layers of muscle among collagen, a collagenous adventitia; in the limbs, valves.
// o.elAt(X,Y): for an artery that changes kind along its course, how elastic it is there (1 to 0): the lamellae end one by one.
// The muscle of a vessel runs round it. These vessels are cut along their length, so the muscle of the media is cut across; o.xs marks a vessel
// cut across instead, whose muscle is seen along its length.
// Where a vein runs beside its artery and partly behind it (o.over), it still has a wall of its own along the artery.
// From far off each layer is the mean of what is drawn at high power (E, H; measured from the detail).
const VEI=[0.416,0.011],VEM=[0.8,0.04],VMM=[0.68,0.081],VMX=[0.786,0.053],VAA=[0.522,0.012],VVM=[0.599,0.049],VVX=[0.647,0.036],VCA=[0.56,0.022],VVA=[0.505,0.012];   // intima and media of an elastic artery; media of a muscular one, cut across and cut along; adventitia of an artery; media of a vein, cut across and cut along; adventitia of a great vein and of a lesser one
function vsMus(s,gw,px,lam,oc,el){ // the muscle of a media cut across: s along the wall, gw depth. lam: spacing of the elastic lamellae, which the nuclei keep clear of (0: none);
  const bd=0.2*(1-0.5*el);let E=0.74+0.04*el-0.33*bd,H=oc*(0.25-0.04*el);   // oc: the share of cells cut through the nucleus; el: between lamellae the cells lie aslant, so their nuclei are cut as short ovals
  if(px<5){voroB(s,gw,7.2,0.8,950);const w=det(px,1.5,5);E+=bd*(0.33-line(vB,0.4,px))*w;   // (when the cells cannot be told apart: the mean of what is drawn when they can)
    let h=0;if(h2(vI,vJ,951)<oc&&(!cgOn||cgR>=cgA*vDx+cgB*vDy)){const c=gw-vDy;if(!lam||abs(c/lam-floor(c/lam)-0.5)*lam>3.4){const a=(h2(vI,vJ,952)-0.5)*1.1*el;h=nucl(vDx,vDy,2+1.3*el,1.9-0.3*el,cos(a),sin(a),px,1.8,0.3)}}
    H=mix(H,h,w)}
  oE+=E;oH+=H;
}
function vsVasa(s,g,px,x,y,g0,g1,size,sd){ // the wall's own small vessels, in the layer between depths g0 and g1: each whole or absent
  if(px>=25||g1-g0<40)return false;
  voro(s,g,size,0.9,sd);const h=h2(vI,vJ,sd+1);if(h>=0.5)return false;
  const dx=vDx,dy=vDy,r=vF,vi=vI,vj=vJ,R=mn(mn(9+26*h2(vi,vj,sd+2),0.5*(g1-g0)-8),cellInr(vi,vj,size,0.9,sd)-6);
  if(!(R>7&&r<R)||!vsWhole(dx,dy,R+4,R+4))return false;
  const gc=g-dy;if(gc-R<g0+5||gc+R>g1-5)return false;
  gLab='Vasa vasorum';vesselRing(x,y,px,dx,dy,r,R,h<0.2?R*0.4:R*0.14+2,vi*5+vj);return true;
}
function vsBundles(s,g,px,med,w,cav){ // bundles of smooth muscle running along the vessel, seen lengthwise, with collagen between them (cav: how many of them there are, 0 to 1): true if one is drawn here
  voroB(s/13,g,96,0.8,957);if(vB<=9)return false;const ds=vDx*13,dg=vDy,gc=g-dg,h=h2(vI,vJ,958);let c=cav;   // each is kept or dropped whole: by how many there are at its own centre, and only if all of it lies on its pattern's side
  if(vjTp){if(!cjV)vsJac(vgP,vgPX,vgPY,vgS);const dw=cjD?vjTd-(vjTx*cjGy-vjTy*cjGx)/cjD*ds-(cjSx*vjTy-cjSy*vjTx)/cjD*dg:vjTd;c=mix(vjTo,vjTc,vjTp*sstep(vjTm,0,dw))}
  if(!(h<0.8*c&&gc>med+52&&gc<med+0.64*c*(w-med)-52)||!vsWhole(ds,dg,640,48))return false;
  gLab='Longitudinal smooth muscle';smusL(s,g,px,0);return true;
}
function vsValve(x,y,px,o){ // a valve of a vein: a cusp from each wall, thin, pointing towards the heart, the two nearly meeting. Each valve: a point of the axis (mm), the direction of the heart, the lumen's half-width (um)
  const V=o.valves;
  for(let i=0;i<V.length;i++){const v=V[i],ux=x-v[0]*1000,uy=y-v[1]*1000,a=ux*v[2]+uy*v[3],R=v[4],L=1.7*R;if(a<-60||a>L+20)continue;
    const q=R-abs(uy*v[2]-ux*v[3]);   // um into the lumen from the nearer wall, taking the walls as straight over the length of the cusps
    const t=a<0?0:a/L,m=110+2.5*px;if(t<=1&&(q<0.78*R*t+14-m||q>0.78*R*(0.15+0.85*t)+14+m))continue;   // (clear of the cusp: between these two lines lies its whole curve)
    const Q=0.78*R*Math.pow(t,0.85)+14,sl=0.78*R*0.85/(L*Math.pow(t>0.02?t:0.02,0.15)),th=((17-9*t)*(t>0.96?sqrt(mx(0,1-(t-0.96)*(t-0.96)/0.0016)):1)+45*sstep(0.035,0,t))*(a<0?sstep(-60,0,a):1),   // (half its thickness: thicker where it springs from the wall, rounded off at its free edge)
      d=abs(q-Q)/sqrt(1+sl*sl);
    if(t<=1&&d<th+2*px){const c=aa(th-d,px);if(c<=0)continue;
      const e0=oE,h0=oH,r0=oR;blood(x,y,px);const be=oE-e0,bh=oH-h0,br=oR-r0;oE=e0;oH=h0;oR=r0;
      const ed=th-d;gLab='Valve cusp';
      if(ed<2.2&&px<3.5){oE+=0.45;const k=floor(a/24),f=a-(k+0.5)*24;if(h2(k,q>Q?3:5,959+i)<0.65)oH+=nucl(f,ed-1.1,5.2,1.05,1,0,px,1.9,0.2)}   // endothelium on both faces
      else fibroL(a,q-Q,px,0.6);   // a core of collagen that runs the length of the cusp
      if(c<1){oE=e0+mix(be,oE-e0,c);oH=h0+mix(bh,oH-h0,c);oR=r0+br*(1-c);if(c<0.5)gLab='Blood'}
      return true}}
  return false;
}
const NONE=[];   // (an empty list, shared)
let vfE=0,vfH=0;   // (the mean of a layer from far off, as vsFar leaves it)
function vsS(o,X,Y){return sarc(o.sh,X,Y)*1000}   // distance along a vessel's outline (um), as its patterns count it
function vsEl(o,X,Y){return o.art?(o.elAt?o.elAt(X,Y):o.w>=800?1:0):0}   // how elastic a vessel's wall is, by its own measure
// Where one vessel opens into another (o.vj: a list of {o: the other, bx: where, mm; K: the corner's rounding, um; t: how far this one takes on
// the other's wall at the mouth, 0 to 1; ml: over how far it eases back to its own, um}). The two share one wall. Each point belongs to the
// nearer lumen, and is drawn by that vessel, except that a point deeper in the parent's lumen than the rounding reaches is the parent's; the depth below their common surface is the lesser of the two depths, the corner between them
// rounded (a smooth minimum), so the wall turns out of one into the other in a curve on both its faces. A branch takes on the wall of its parent
// at the mouth (its thickness, how elastic it is, a great vein's bundles of muscle) and eases back to its own over the first few millimetres:
// the elastic lamellae end one by one, the bundles drop out one by one, and no line shows where one kind of wall becomes the other.
// Where a cover (o.over) has c.k, the vessel behind it rounds its corners against it by that much (a smooth maximum): its lumen closes against
// the cover round a curve; with c.sa the wall that closes against the cover runs along the cover's outline, and takes its pattern from it.
//   Where the lumen closes to a point, the depth that smooth maximum gives grows only slowly along the point's axis: drawn by it, the layers would
// be stretched there, their cells and lamellae drawn out. So each layer is laid out by the distance from the lumen that the depth gives (the
// depth over the length of its gradient, as far as the smooth maximums have shortened that: vgF), and wraps round the rounded end of the lumen
// at its own thickness; what is left of the wall beyond the end, out to its outer surface, is adventitia.
//   Its outer surface, rounded the same way, meets the cover's tangentially, and the fat between them would taper to a hairline. Where only one
// cover still shapes the outer surface (another may lie further off, its rounding long spent), the narrow end of that cleft, where a disc of VFR um radius no longer fits in it, is filled by the vessel's adventitia
// (vsFill), so the cleft ends in a blunt, rounded tip and the two adventitias run on together beyond it. Where the cover is a vessel, the
// adventitia of the wall that closes against it carries on the cover's own adventitia (its pattern, and its depth counted on from the
// cover's), so no line shows where the one becomes the other.
//   Across the line where the pattern changes (between the two lumens of a mouth, or where the wall turns to close against a cover), each side
// keeps its own pattern. Within a narrow band of the line (10 + 3 px um) both are drawn: what lies between the cells is blended, and each
// nucleus is drawn whole, by whichever pattern it belongs to, if its own centre lies on that pattern's side of the line (the gate in the core);
// a bundle of muscle or a small vessel, further from the line too, only if all of it does. The lamellae, and the scallops of a muscular
// artery's lining, lose their waves near the line, so that they run on from one pattern into the other.
// What a join or a rounded cover leaves for the rest of the vessel: vjW, the wall's thickness here; vjE, vjC: how elastic, and how much a great
// vein's, the wall is where it meets another, if not its own (-1); vjK, vjBd, vjBx, vjBy: how many rounded covers are near, and the last one's distance and its gradient (vjBi: or, if 0 or more, the one at
// that place in the record of steps below); vjA: the
// cover whose pattern this side takes, or null for the vessel's own; vjN: within reach of a line where the pattern changes, vjZ the pattern
// across it (null: its own), vjR um from it on this side and (vjRx, vjRy) the gradient of that; vjDa, vjDz: where a pattern is a vessel's
// that lies in front, the point's depth as that vessel counts it, um (-1 if not); vjT*: where a branch eases from its parent's wall to its own,
// how far along the easing the point is (vjTd, um, and its gradient vjTx, vjTy), its length, share and the two walls' bundles (vjTm, vjTp,
// vjTo, vjTc). vgX, vgY: the gradient of the depth, once worked out (vgK); vgF: how much the smooth maximums have shortened it. Each vessel()
// call sets vjW and, if vsJoin or vsRound set anything for the point before it (vjF), puts the rest back. (They are worked out apart from
// vessel(), which every vessel on the slide runs through: what each point of an ordinary vessel pays for them is one look at o.vj. A vessel
// with mouths keeps the box round them, and the depth in its own lumen below which they cannot matter, on the list itself: vj.x0, y0, x1, y1, m.)
const VFR=26,VFC=55;   // (the radius of the blunt end of a cleft of fat, um; VFC: for a vessel drawn from its lumen as it shows, whose clefts are filled as far as a fat cell would not fit)
let vjF=1,vjW=0,vjE=-1,vjC=-1,vjK=0,vjBd=0,vjBx=0,vjBy=0,vjN=0,vjR=0,vjRx=0,vjRy=0,vjDa=-1,vjDz=-1,vjM=-1,vjTd=0,vjTx=0,vjTy=0,vjTm=0,vjTp=0,vjTo=0,vjTc=0,vjBi=-1,vgK=0,vgD=0,vgX=0,vgY=0,vgF=1,vjA=null,vjZ=null;
function vgOwn(o,X,Y){if(!vgK){sdfD(o.sh,X,Y,vgD);vgX=sgX;vgY=sgY;vgK=1}}   // (the gradient of a vessel's own depth, the first time it is needed: until then nothing has changed the depth)
// The depth is worked out first on its own (vsJoin, vsRound): most points near a mouth or a cover are blood, and need nothing more. Each step that
// bends the depth is kept (vr*: what it was, the join or cover, and the numbers it found), and only for a point of the wall are they gone over
// again (vsGrad), to bend the gradient of the depth the same way and to say which pattern the wall takes.
const vrT=new Int8Array(16),vrO=[],vrA=new Float64Array(16),vrB=new Float64Array(16),vrC=new Float64Array(16),vrD=new Float64Array(16);let vrN=0,vrH=0;   // (vrH: whether a cover is among them)
function vsJoin(X,Y,px,g0,o){ // a point near a mouth (o.vj, above): its depth, or NaN if the other vessel draws it
  const w=o.w,V=o.vj,Rz=px<13?o.vjR||60:0;
  for(let i=0;i<V.length;i++){const J=V[i],b=J.bx;if(X<b[0]||Y<b[1]||X>b[2]||Y>b[3]||g0<J.gm)continue;   // (J.gm, for the parent: deeper than this in its own lumen, the point is its own)
    const P=J.o,gj=sdf(P.sh,X,Y)*1000;if(gj<g0||gj<J.gp)return NaN;   // nearer the other's lumen, or (J.gp, for the branch) deep in the parent's: the other draws it
    const dl=gj-g0;let dw=1e9,ws=0;
    if(J.t&&dl<J.ml){ws=J.wsh?sdf(J.wsh,X,Y)*1000:0;dw=J.wsh?dl+ws-gj:dl;if(dw<J.ml){const t=J.t*sstep(J.ml,0,dw),cO=!o.art&&w>=600?1:0,cP=!P.art&&P.w>=600?1:0;vjW=mix(w,P.w,t);vjE=mix(vsEl(o,X,Y),vsEl(P,X,Y),t);vjC=mix(cO,cP,t)}}   // (the easing reaches further from the mouth than the parent's own outline measures: J.wsh, the same outline measured further)
    if((dl<J.K||dl<Rz||dw<J.ml)&&vrN<16){vrT[vrN]=0;vrO[vrN]=J;vrA[vrN]=dl;vrB[vrN]=dw;vrC[vrN]=gj/1000;vrD[vrN]=ws/1000;vrN++}
    if(dl<J.K){const h=1-dl/J.K;g0-=h*h*J.K*0.25}}
  return g0}
function vsRound(c,X,Y,g0){ // a cover with rounded corners (c.k, above): the depth after it
  const dc=(c.ob?obDepth(c,X,Y):sdf(c.sh,X,Y)*1000)-(c.w||0),q=vjW-dc;
  if(q<=g0-c.k)return g0;
  vjK++;vrH=1;vjBd=c.ob?-1:dc;if(vrN<16){vrT[vrN]=1;vrO[vrN]=c;vrA[vrN]=q;vrB[vrN]=g0;vrC[vrN]=dc;vrN++}
  return sMax(g0,q,c.k)}
function vsGrad(o,X,Y,px){ // the steps kept by vsJoin and vsRound, gone over again for a point of the wall
  vgOwn(o,X,Y);const w=o.w,R=px<13?o.vjR||60:0,cO=!o.art&&w>=600?1:0;
  for(let i=0;i<vrN;i++){
    if(vrT[i]===0){const J=vrO[i],P=J.o,dl=vrA[i],dw=vrB[i],cP=!P.art&&P.w>=600?1:0,eT=dw<J.ml&&cP!==cO&&px<13;let jx=0,jy=0;
      if(dl<J.K||dl<R||(eT&&!J.wsh)){sdfD(P.sh,X,Y,vrC[i]);jx=sgX;jy=sgY}
      if(dl<R){vjN=1;vjA=null;vjZ=P;vjR=dl;vjRx=jx-vgX;vjRy=jy-vgY;vjDa=-1;vjDz=-1}   // this side's pattern is its own; the other's across the line
      if(eT){if(J.wsh)sdfD(J.wsh,X,Y,vrD[i]);vjTd=dw;vjTx=J.wsh?sgX-vgX:jx-vgX;vjTy=J.wsh?sgY-vgY:jy-vgY;vjTm=J.ml;vjTp=J.t;vjTo=cO;vjTc=cP}   // (where the bundles drop out, how far each one's centre is along the easing)
      if(dl<J.K){const h=1-dl/J.K;vgX+=0.5*h*(jx-vgX);vgY+=0.5*h*(jy-vgY)}}
    else{const c=vrO[i],q=vrA[i],g0=vrB[i];let cx=0,cy=0;if(!c.ob){sdfD(c.sh,X,Y,(vrC[i]+(c.w||0))/1000);cx=-sgX;cy=-sgY}   // (cx, cy: the gradient of q)
      const gx=vgX,gy=vgY,lg=hyp(gx,gy),lq=hyp(cx,cy),r=q-g0;if(vjBi<0||i===vjBi){vjBx=-cx;vjBy=-cy}
      if(c.sa&&r>-R){const pA=vjA,pD=vjDa,cD=c.vs?vrC[i]:-1;   // (its pattern is looked up in vessel(), only if the point is wall)
        if(r>=R){vjA=c;vjDa=cD;vjN=0}
        else{vjN=1;if(r>=0){vjA=c;vjZ=pA;vjDa=cD;vjDz=pD;vjR=r;vjRx=cx-gx;vjRy=cy-gy}else{vjZ=c;vjDz=cD;vjR=-r;vjRx=gx-cx;vjRy=gy-cy}}}
      const a=mx(0,mn(1,0.5+(g0-q)/(2*c.k))),nx=a*gx+(1-a)*cx,ny=a*gy+(1-a)*cy,dn=a*lg+(1-a)*lq;if(dn>0)vgF*=hyp(nx,ny)/dn;vgX=nx;vgY=ny}}
  vrN=0}
function vsFill(a,r){ // a point a um beyond a vessel's rounded outer surface, vjBd um from the one rounded cover near it: whether it lies in the narrow end of the cleft between the two, which the vessel's wall fills (above)
  const b=vjBd,lg=hyp(vgX,vgY),lb=hyp(vjBx,vjBy);if(b<0||!(lg>0&&lb>0))return false;
  const cc=(vgX*vjBx+vgY*vjBy)/(lg*lb);if(a>=r&&b>=r)return false;   // (cc: the cosine between the two outward normals, near -1 in a narrow cleft)
  // The fat is what discs of radius r inside the cleft cover: the points within r of the cleft drawn in by r on both sides, a wedge whose point is
  // where a = b = r. From (al, be) along the two normals to that point: outside its corner region the point is fat; inside, if within r of it.
  const d=1-cc*cc;if(d<1e-4)return a+b<2*r;
  const al=((r-a)-cc*(r-b))/d,be=((r-b)-cc*(r-a))/d;if(al<0||be<0)return false;
  return al*al+be*be+2*al*be*cc>r*r}
// A vessel drawn from its lumen as it shows (shown(), with the body plans: o.cf, the things in front of it that shaped that lumen, each {P: its
// outline, or the several that are together its course; k: the fillet between those, mm; w: how far its outer surface stands from them, um, or
// wf(X,Y) where that changes; q: the box it can count in}) has no cover to look at: its outline already is the lumen, closed round a curve
// wherever it passes behind one of them, and the wall is laid out from it like any vessel's. Only the cleft is left to do. The wall's outer
// surface meets the cover's tangentially where the lumen's rounding begins, and lies against it from there on, the two measured on different
// grids; so a point g um beyond the outer surface that lies in the narrow end of the cleft between the two (as vsFill tells it) is the
// vessel's adventitia: the fat ends in a blunt tip where a fat cell would no longer fit, and no crack shows where wall lies against cover.
// vsCleft returns how far beyond the surface the point is, or 0 if it is not in such a cleft; cvD, the distance from a cover's outline, mm.
//   Where such a vessel divides, trunk and branches are one lumen and one wall. o.tr = [x, y, R, ml, w, c]: beyond R mm from the point (x, y),
// on the side of lesser y, the wall eases over ml um from the trunk's (o.w) to the branches' (w um thick; c: how much a great vein's, as vjC),
// a great vein's bundles of muscle dropping out one by one as they do at a mouth (vjT*).
function cvD(c,X,Y){const P=c.P;let d=sdf(P[0],X,Y);for(let i=1;i<P.length;i++)d=sMin(d,sdf(P[i],X,Y),c.k);return d}
// (cvG: um from a cover's outer surface. Where the cover is itself a vessel drawn from its lumen as it shows (c.lm), from the surface it is
// drawn with, not from where its outline says that would be: the two part company where its own lumen closes, and differ by a few um elsewhere.)
function cvG(c,X,Y){const w=c.wf?c.wf(X,Y):c.w,L=c.lm;if(!L)return cvD(c,X,Y)*1000-w;
  const Q=L.pc||(L.pc=L.mk());let d=1e6;for(let i=0;i<Q.length;i++){const q=Q[i];if(X<q.x0||Y<q.y0||X>q.x1||Y>q.y1)continue;const t=sdf(q.sh,X,Y)*1000;if(t<d)d=t}
  return d-w}
function vsCleft(o,X,Y,g){
  const C=o.cf;let b=1e9,cb=null;
  for(let i=0;i<C.length;i++){const c=C[i],q=c.q;if(X<q[0]||Y<q[1]||X>q[2]||Y>q[3])continue;const d=cvG(c,X,Y);if(d<b){b=d;cb=c}}
  if(b>=2*VFC)return 0;
  vgOwn(o,X,Y);vjBd=b;vjBx=cvG(cb,X+0.03,Y)-b;vjBy=cvG(cb,X,Y+0.03)-b;const l=hyp(vgX,vgY),a=l>0?g/l:1e9;return a<2*VFC&&vsFill(a,VFC)?a:0}
// (lumen: the organ that stands in the list for such a vessel. o.lm.pc: the pieces of its lumen, each drawn as a vessel from its own outline
// and found by its box; o.lm.mk makes them the first time a point near the vessel is asked for. Several organs, one for each outline of the
// vessel's course, may share them.)
function lumen(x,y,px,d,o){const X=x/1000,Y=y/1000,L=o.lm,Q=L.pc||(L.pc=L.mk());
  for(let i=0;i<Q.length;i++){const q=Q[i];if(X<q.x0||Y<q.y0||X>q.x1||Y>q.y1)continue;const dq=sdf(q.sh,X,Y);if(dq<q.ext&&vessel(x,y,px,dq,q)!==false)return}
  return false}
// The gate (cgR, cgA, cgB in the core) for the pattern of P at this point, which lies r um inside that pattern's side of the line, (rx, ry) the
// gradient of r: from how the pattern's coordinates (s along P's outline, the depth) change across the plane.
function vsGate(P,X,Y,s,r,rx,ry){vsJac(P,X,Y,s);cgR=r;if(cjD===0){cgA=0;cgB=0}else{cgA=(rx*cjGy-ry*cjGx)/cjD;cgB=(cjSx*ry-cjSy*rx)/cjD}}
let cjSx=0,cjSy=0,cjGx=0,cjGy=0,cjD=0;
function vsJac(P,X,Y,s){ // how s and the depth change across the plane, per um (the depth's from vgX, vgY)
  const e=0.002,L=P.sh.L*1000,h=L*0.5;let sx=vsS(P,X+e,Y)-s,sy=vsS(P,X,Y+e)-s;if(sx>h)sx-=L;else if(sx<-h)sx+=L;if(sy>h)sy-=L;else if(sy<-h)sy+=L;
  const f=mx(vgF,0.12);cjV=1;cjSx=sx*0.5;cjSy=sy*0.5;cjGx=vgX/f;cjGy=vgY/f;cjD=cjSx*cjGy-cjSy*cjGx;if(abs(cjD)<1e-3)cjD=0}
let vgP=null,vgS=0,vgR=0,vgRx=0,vgRy=0,vgL=0,vgPX=0,vgPY=0,cjV=0,vjMw=0,vjDp=1;   // (the pattern now being drawn near a line it does not cross, for the gate when a bundle or small vessel asks for it: vgL)
function vsWhole(ds,dg,es,eg){ // whether a bundle or small vessel centred (ds, dg) back from this point, reaching es along and eg across, lies all on its pattern's side
  if(vgL){vsGate(vgP,vgPX,vgPY,vgS,vgR,vgRx,vgRy);vgL=0;if(vjM>=0)cgB=-cgB}else if(!cgOn)return true;
  return cgR-cgA*ds-cgB*dg>=abs(cgA)*es+abs(cgB)*eg}
function vessel(x,y,px,d,o){
  let g0=d*1000,out=0,pl=0;const w=o.w,vj=o.vj;if(g0>w&&(!vj||g0>o.reach)&&(!o.cf||g0>=w+2*VFC))return false;   // (o.reach: as far as a rounded mouth carries the wall; o.cf: the narrow end of a cleft may lie beyond the wall)
  const X=x/1000,Y=y/1000;
  if(g0<-59&&o.clr){const i=Math.floor(X-o.clX),j=Math.floor(Y-o.clY);if(i>=0&&j>=0&&i<o.clN&&j<o.clM&&g0<(o.clr[j*o.clN+i]===32767?o.clr[j*o.clN+i]=o.clF(i,j):o.clr[j*o.clN+i])){   // deep in the lumen, where nothing in front of it or opening into it can reach: blood (o.clr, made with the covers)
      gOrg=o.nameAt?o.nameAt(X,Y):o.name;if(o.valves&&vsValve(x,y,px,o))return;blood(x,y,px);return}}
  vjW=w;vgK=0;vgD=d;vgF=1;vrN=0;vrH=0;vjBi=-1;if(vjF){vjF=0;vjE=-1;vjC=-1;vjN=0;vjA=null;vjZ=null;vjDa=-1;vjTp=0}
  if(vj&&g0>=vj.m&&X>=vj.x0&&Y>=vj.y0&&X<=vj.x1&&Y<=vj.y1){vjF=1;g0=vsJoin(X,Y,px,g0,o);if(g0!==g0)return false}
  if(o.tr&&g0>-60){const T=o.tr,ux=X-T[0],uy=Y-T[1],l=hyp(ux,uy),dw=(l-T[2])*1000;   // a branch of a vessel that divides (o.tr, above): the wall eases from the trunk's to the branch's
    if(uy<0&&dw>0){const t=sstep(T[3],0,dw),cT=!o.art&&w>=600?1:0;vjW=mix(T[4],w,t);
      if(T[5]!==cT){vjF=1;vjC=mix(T[5],cT,t);if(px<13&&dw<T[3]){vgOwn(o,X,Y);vjTd=dw;vjTx=ux/l;vjTy=uy/l;vjTm=T[3];vjTp=1;vjTo=T[5];vjTc=cT}}}}
  if(g0>vjW){if(!o.cf||!(out=vsCleft(o,X,Y,g0-vjW)))return false;g0=vjW}   // (what lies in front of a vessel only takes from it; o.cf: but for the narrow end of a cleft)
  if(o.over){let ga=-1e9;vjK=0;const k=o.overK,OV=o.overR?o.overR[Math.floor(Y/o.overG)-o.overY0]||NONE:Array.isArray(o.over)?o.over:null;
    if(OV){for(let i=0;i<OV.length;i++){const c=OV[i];if((c.bx&&(X<c.bx[0]||Y<c.bx[1]||X>c.bx[2]||Y>c.bx[3]))||(c.sex!==undefined&&c.sex!==gSex))continue;
        if(c.k){vjF=1;g0=vsRound(c,X,Y,g0);continue}
        const q=w-(c.ob?obDepth(c,X,Y):sdf(c.sh,X,Y)*1000)+(c.w||0);if(q>ga)ga=q}}   // (a list: several things in front of it, each {sh, w: um from its outline to its outer surface, bx: only within this box, mm; sex: only in that sex})
    else ga=w-sdf(o.over.sh,X,Y)*1000+(o.over.w||0);   // (o.over: a companion vessel that lies in front of this one along its length, or an organ in front of it. This one keeps a whole wall on that side, inside its own outline;
    if(k){if(ga>g0-k){let gu=g0;if(o.join)for(let i=0;i<o.join.length;i++){const q=sdf(o.join[i],X,Y)*1000;if(q<gu)gu=q}   //  o.overK: the wall turns the corner between the two in a curve of about this size, um.
        g0=sMax(gu,ga,k)}}                                                                                                     //  The lumen it bounds there is its own together with those it opens into, or the curve would start from the end of its own outline)
    else if(ga>g0&&ga>-50){g0=ga;pl=1;if(ga>vjW)return false}
    if(g0>vjW){if(!vjK||vjK>vrN||ga>-50)return false;let ri=-1;for(let i=0;i<vrN;i++)if(vrT[i]===1&&vrA[i]>g0-vrO[i].k){if(ri>=0)return false;ri=i}
      if(ri<0||vrO[ri].ob)return false;vjBi=ri;vjBd=vrC[ri];vsGrad(o,X,Y,px);const l=hyp(vgX,vgY),a=l>0?(g0-vjW)/l:1e9;if(a>=2*VFR||!vsFill(a,VFR))return false;out=a;g0=vjW}}   // beyond the outer surface: only the narrow end of a cleft
  gOrg=o.nameAt?o.nameAt(X,Y):o.name;   // a long vessel changes its name along its course
  if(g0<0&&o.valves&&vsValve(x,y,px,o))return;
  if(g0<-9||(px>=13&&g0<0)){blood(x,y,px);return}
  const wE=vjW,art=o.art,el=art?(vjE>=0?vjE:o.elAt?o.elAt(X,Y):w>=800?1:0):0,cv=vjC>=0?vjC:!art&&w>=600?1:0;   // (cv: how much the wall is a great vein's, 0 to 1)
  const ti=art?mix(6.2,mn(130,mx(40,0.07*wE)),el):cv>=1?9:cv<=0?5:mix(5,9,cv),med=wE*(art?mix(0.55,0.72,el):cv>=1?0.2:cv<=0?0.3:mix(0.3,0.2,cv));
  // A point of the wall: the gradient of its depth, and its pattern (above). From far off only how much the covers have shortened the gradient
  // counts, and only inside the media: beyond it the point is adventitia, however far the layers are pushed out.
  if(vrN&&(px<13||(vrH&&g0<med)))vsGrad(o,X,Y,px);if(pl)vgF=1;
  const dT=out?(vgF<0.995?vjW/mx(vgF,0.12):vjW)+out:vgF<0.995&&g0>0?g0/mx(vgF,0.12):g0;   // (the depth the layers are laid out by: see above)
  if(px>=13){vsFar(dT,o,art,el,cv,ti,med);oE+=vfE;oH+=vfH;return}   // from far off: each layer as its mean
  const B=10+3*px,A=vjA||o,s=vsS(A,X,Y);cjV=0;vjDp=vjN?sstep(0,40,vjR):1;vgPX=X;vgPY=Y;vgP=A;vgS=s;
  if(vjN&&vjR<B){const Z=vjZ||o,sZ=vsS(Z,X,Y),wB=0.5*sstep(B,0,vjR),e0=oE,h0=oH,r0=oR;   // near the line where the pattern changes: both, each nucleus whole
    cgOn=1;vsGate(A,X,Y,s,vjR,vjRx,vjRy);vjM=vjDa;vjMw=A.w;nM=0;vsTex(x,y,px,o,s,dT,art,el,cv,ti,med,wE);const eA=oE-e0,hA=oH-h0,rA=oR-r0,lA=gLab,nA=nM>0;oE=e0;oH=h0;oR=r0;
    vgP=Z;vgS=sZ;vsGate(Z,X,Y,sZ,-vjR,-vjRx,-vjRy);vjM=vjDz;vjMw=Z.w;nM=0;vsTex(x,y,px,o,sZ,dT,art,el,cv,ti,med,wE);const nZ=nM>0;cgOn=0;vjM=-1;
    oE=e0+mix(eA,oE-e0,wB);oR=r0+mix(rA,oR-r0,wB);oH=h0+(nA?(nZ?mx(hA,oH-h0):hA):nZ?oH-h0:mix(hA,oH-h0,wB));if(nA||!nZ)gLab=lA}
  else{if(vjN){vgR=vjR;vgRx=vjRx;vgRy=vjRy;vgL=1}vjM=vjDa;vjMw=A.w;vsTex(x,y,px,o,s,dT,art,el,cv,ti,med,wE);vjM=-1;vgL=0}
}
function vsFar(g,o,art,el,cv,ti,med){ // the layer at depth g (um) below the lumen, and its mean from far off (vfE, vfH)
  if(g<ti&&ti>12){gLab='Tunica intima';vfE=VEI[0];vfH=VEI[1]}
  else if(g<med){gLab='Tunica media';if(art){const M=o.xs?VMX:VMM;vfE=mix(M[0],VEM[0],el);vfH=mix(M[1],VEM[1],el)}else{const M=o.xs?VVX:VVM;vfE=M[0];vfH=M[1]}}
  else{gLab='Adventitia';if(art){vfE=VAA[0];vfH=VAA[1]}else if(cv>=1){vfE=VCA[0];vfH=VCA[1]}else if(cv<=0){vfE=VVA[0];vfH=VVA[1]}else{vfE=mix(VVA[0],VCA[0],cv);vfH=mix(VVA[1],VCA[1],cv)}}
}
function vsTex(x,y,px,o,s,g0,art,el,cv,ti,med,wE){ // the wall at depth g0 (um), s along it, from mid power down
  let g=g0;
  if(art&&el<1&&px<4&&g0<70)g+=(1-el)*3.2*(1+vjDp*sin(s/2.1+1.6*vnoise(s/37,0.5,953)))*det(px,2,4)*sstep(70,10,g0);   // a muscular artery, emptied, has drawn in: its inner elastic lamina is thrown into scallops, and the endothelium with it
  if(g<0){blood(x,y,px);return}
  const iel=art?3.8*sstep(0.9,0.3,el):0;vsFar(g,o,art,el,cv,ti,med);const fE=vfE,fH=vfH;
  const e0=oE,h0=oH,r0=oR,lab=gLab;
  vsWall(x,y,px,o,s,g,g0,el,cv,ti,med,iel,wE);
  if(o.xs||o.cf){const L=o.sh.L*1000,ds=s<L-s?s:L-s;   // round a vessel cut across, or one drawn from its lumen as it shows, the distance along the wall starts again somewhere: over a few um either side of that line the two ends of the pattern are blended, so no seam shows
    if(ds<14){const e1=oE-e0,h1=oH-h0,r1=oR-r0,l1=gLab;oE=e0;oH=h0;oR=r0;vsWall(x,y,px,o,s<L-s?s+L:s-L,g,g0,el,cv,ti,med,iel,wE);
      const k=0.5+0.5*ds/14;oE=e0+mix(oE-e0,e1,k);oH=h0+mix(oH-h0,h1,k);oR=r0+mix(oR-r0,r1,k);gLab=l1}}
  if(px>8){const k=det(px,8,13);oE=e0+mix(fE,oE-e0,k);oH=h0+mix(fH,oH-h0,k);oR=r0+(oR-r0)*k;if(k<0.5)gLab=lab}
}
function vsWall(x,y,px,o,s,g,gu,el,cav,ti,med,iel,w){ // g: depth below the lumen, as scalloped; gu: the same before scalloping, by which the muscle is laid out; w: the wall's thickness here
  const art=o.art;
  if(g<2.4&&px<3.5){gLab='Endothelium';oE+=0.45;const k=floor(s/26),f=s-(k+0.5)*26;if(h2(k,3,60)<0.7&&(!cgOn||cgR>=cgA*f+cgB*(g-1.2)))oH+=nucl(f,g-1.2,5.5,1.1,1,0,px,1.9,0.2);return}
  // An elastic sheet or fibre is thinner than a pixel from all but the closest views. c is how much of the pixel it covers, and the point takes that
  // share of its colour, so the sheets fade with distance instead of breaking up or dropping out all at once.
  let c=0,lab='',gw=gu-ti,lam=0;
  if(art){
    if(iel>0&&g<ti+2*px){c=line(abs(g-(ti-0.5*iel)),0.5*iel,px);lab='Internal elastic lamina'}
    if(g>=ti&&g<med){const gm=gu-ti;
      gw=gm+4.5*vjDp*sin(s/21+3*vnoise(s/90,gm/40,61));   // wavy elastic lamellae; the muscle between them waves with them
      const j=floor(gw/15),l=abs(gw-(j+0.5)*15),th=0.1+0.8*h2(j,7,956);let c2=0;
      if(el>th){c2=line(l,1.0,px)*sstep(th,th+0.05,el);lam=15;if(c2>c){c=c2;lab='Elastic lamella'}}   // (where the vessel turns muscular the lamellae end one by one)
      else if(h2(j,9,962)<0.3){c2=line(l,0.45,px)*sstep(0.5,0.62,vnoise(s/80,j*1.7,963))*vjDp;if(c2>c){c=c2;lab='Elastic fibre'}}   // in a muscular artery, only a fine fibre here and there
      if(el<0.9&&med-g<16+2*px){const k=1-sstep(0.3,0.9,el),u=med-g;   // the outer elastic lamina: two thinner wavy sheets
        c2=k*mx(line(abs(u-3.2-2.2*vjDp*sin(s/15+2*vnoise(s/70,1.5,954))),0.9,px),line(abs(u-9.5-2.4*vjDp*sin(s/19+1.3+2*vnoise(s/80,2.5,955))),0.6,px));if(c2>c){c=c2;lab='External elastic lamina'}}}}
  if(c>=0.999){gLab=lab;oE+=1.15;return}
  const e0=oE,h0=oH,r0=oR;
  if(g<ti){gLab='Tunica intima';fibroL(s,g,px,art?0.42:0.5)}
  else if(g<med){gLab='Tunica media';
    if(art){if(o.xs)smusL(s,gw,px,lam);else vsMus(s,gw,px,lam,mix(0.33,0.22,el),el)}
    else{ // a vein: thin layers of muscle, cut across, between layers of collagen
      const t=vnoise(s/240,(g-ti)/9,964),m=sstep(0.36,0.46,t);
      if(m<=0)fibroL(s,g,px,0.5);
      else if(m>=1){if(o.xs)smusL(s,g,px,0);else vsMus(s,g,px,0,0.3,0)}
      else{const a0=oE,b0=oH;fibroL(s,g,px,0.5);const a1=oE-a0,b1=oH-b0;oE=a0;oH=b0;if(o.xs)smusL(s,g,px,0);else vsMus(s,g,px,0,0.3,0);
        oE=a0+mix(a1,oE-a0,m);oH=b0+mix(b1,oH-b0,m)}}}
  else{gLab='Adventitia';
    if(vjM>=0){const m=vjMw+vjM;if(cgOn)cgB=-cgB;   // closing against a vessel in front: that vessel's own adventitia carried on (see vjDa), with this one's
      if(!vsVasa(s,m,px,x,y,vjMw+4,vjMw+w-med-12,art?290:240,968))fibroL(s,m,px,art?0.52:0.5);if(cgOn)cgB=-cgB}
    else if(cav){const gb=med+0.64*cav*(w-med),gx=vjTp?med+0.64*(w-med):gb;   // (cav: how much the wall is a great vein's: where a vein opens into one, its bundles drop out one by one; gx: as far as one of them can reach)
      if(!(g<gx&&vsBundles(s,g,px,med,w,cav))){if(g<gb)fibroL(s,g,px,0.5);else if(!vsVasa(s,g,px,x,y,gb,w,230,965))fibroL(s,g,px,0.5)}}
    else if(!vsVasa(s,g,px,x,y,med+(art?12:4),w,art?290:240,968))fibroL(s,g,px,art?0.52:0.5)}
  if(c>0){oE=e0+mix(oE-e0,1.15,c);oH=h0+(oH-h0)*(1-c);oR=r0+(oR-r0)*(1-c);if(c>0.5)gLab=lab}
}
