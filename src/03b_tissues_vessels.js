// ===== blood vessels: the wall round a lumen =====
// o.w: thickness of the wall, um; o.art: an artery. Four kinds of wall, told by those two unless the vessel says otherwise:
//   an elastic artery (the aorta and its first branches, the pulmonary arteries): a thick intima of loose tissue under the endothelium, a media of
//     wavy elastic lamellae with smooth muscle between them, and a thinner adventitia that carries the wall's own vessels;
//   a muscular artery: endothelium on a scalloped internal elastic lamina, a media of smooth muscle, an external elastic lamina, and an adventitia
//     about as thick as the media;
//     intracranial arteries retain the internal lamina but lack the external one and have a thin adventitia without vasa vasorum;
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
    let h=0;if(vF<3.6+px&&h2(vI,vJ,951)<oc&&(!cgOn||cgR>=cgA*vDx+cgB*vDy)&&(cgUp+cgLow>1e8||vsIn(s,gw))){const c=gw-vDy;if(!lam||abs(c/lam-floor(c/lam)-0.5)*lam>3.4){const a=(h2(vI,vJ,952)-0.5)*1.1*el,r=mn(2+1.3*el,cellInr(vI,vJ,7.2,0.8,950)-0.1),q=mn(1.9-0.3*el,r);if(r>0.9)h=nucl(vDx,vDy,r,q,cos(a),sin(a),px,1.8,0.3)}}
    H=mix(H,h,w)}
  oE+=E;oH+=H;
}
// Is there room in the media for the nucleus just found? vsG: the depth of the point in it, before its muscle waves with the lamellae (0: it does not).
let vsG=0;
function vsWave(s,g){return 4.5*vjDp*sin(s/21+3*vnoise(s/90,g/40,61))}
function vsIn(s,gw){
  let d=vDy;
  if(vsG){const u=s-vDx,v=gw-vDy;let g=v;for(let k=0;k<3;k++)g=v-vsWave(u,g);d=vsG-g}
  return d<cgUp-2.3&&-d<cgLow-2.3
}
function vsVasa(s,g,px,x,y,g0,g1,size,sd,amt){ // the wall's own small vessels, in the layer of collagen (amt) between depths g0 and g1: each whole or absent
  if(px>=25||g1-g0<40)return false;
  voro(s,g,size,0.9,sd);const h=h2(vI,vJ,sd+1);if(h>=0.5)return false;
  const dx=vDx,dy=vDy,r=vF,vi=vI,vj=vJ,R=mn(mn(9+26*h2(vi,vj,sd+2),0.5*(g1-g0)-8),cellInr(vi,vj,size,0.9,sd)-6);
  const near=px<CELL_PX&&!cgOn?17:0;
  if(!(R>7&&r<R+near)||!vsWhole(dx,dy,R+4,R+4))return false;
  const gc=g-dy;if(gc-R<g0+5||gc+R>g1-5)return false;
  if(r>=R){ // beside it: no nucleus of the collagen reaches under it
    cgOn=1;cgA=dx/r;cgB=dy/r;cgR=r-R-0.8-(6.7*abs(dx)+1.4*abs(dy))/r;fibroL(s,g,px,amt);cgOn=0;return true}
  gLab='Vasa vasorum';vesselRing(x,y,px,dx,dy,r,R,h<0.2?R*0.4:R*0.14+2,vi*5+vj);return true;
}
function vsBundles(s,g,px,med,w,cav){ // bundles of smooth muscle running along the vessel, seen lengthwise, with collagen between them (cav: how many of them there are, 0 to 1): true if one is drawn here
  voroB(s/13,g,96,0.8,957);if(vB<=9)return false;const ds=vDx*13,dg=vDy,gc=g-dg,h=h2(vI,vJ,958);let c=cav;   // each is kept or dropped whole: by how many there are at its own centre, and only if all of it lies on its pattern's side
  if(vjTp){if(!cjV)vsJac(vgP,vgPX,vgPY,vgS);const dw=cjD?vjTd-(vjTx*cjGy-vjTy*cjGx)/cjD*ds-(cjSx*vjTy-cjSy*vjTx)/cjD*dg:vjTd;c=mix(vjTo,vjTc,vjTp*sstep(vjTm,0,dw))}
  if(vjTp&&vgP.name==='Renal vein'){
    // Where the caval muscle tapers into a renal vein, fit the bundle
    // inside its own compartment. Test the reach of this bundle at the
    // mouth. A fixed allowance of 640 µm clipped the shorter ones square.
    const r=mn(42,cellInr(vI,vJ,96,0.8,957)-10),d=hyp(ds/10,dg);
    const wall=vgP.w+(w-vgP.w)*c/cav,m=wall*(0.3-0.1*c);
    if(d>=r||h>=0.8*c||gc<m+r+5||gc>m+0.64*c*(wall-m)-r-5||!vsWhole(ds,dg,10*r,r))return false;
    const gate=cgOn,a=cgA,b=cgB,gap=cgR;
    cgOn=1;cgA=-ds/(100*d||1);cgB=-dg/(d||1);cgR=r-d-2.3;
    gLab='Longitudinal smooth muscle';smusL(s,g,px,0);
    cgOn=gate;cgA=a;cgB=b;cgR=gap;return true}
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
      if(stainMode==='cd61'||nodeStain&&pathOn('sll'))oMarker*=1-c;
      const ed=th-d;gLab='Valve cusp';
      if(ed<2.2&&px<3.5){oE+=0.45;const k=floor(a/24),f=a-(k+0.5)*24;if(h2(k,q>Q?3:5,959+i)<0.65)oH+=nucl(f,ed-1.1,5.2,1.05,1,0,px,1.9,0.2)}   // endothelium on both faces
      else fibroL(a,q-Q,px,0.6);   // a core of collagen that runs the length of the cusp
      if(c<1){oE=e0+mix(be,oE-e0,c);oH=h0+mix(bh,oH-h0,c);oR=r0+br*(1-c);if(c<0.5)gLab='Blood'}
      return true}}
  return false;
}
let vfE=0,vfH=0;   // (the mean of a layer from far off, as vsFar leaves it)
function vsS(o,X,Y){return sarc(o.sh,X,Y)*1000}   // distance along a vessel's outline (um), as its patterns count it
function vsEl(o,X,Y){return o.art?(o.elAt?o.elAt(X,Y):o.w>=800?1:0):0}   // how elastic a vessel's wall is, by its own measure
// Where one vessel opens into another (o.vj: a list of {o: the other, bx: where, mm; K: the corner's rounding, um; t: how far this one takes on
// the other's wall at the mouth, 0 to 1; ml: over how far it eases back to its own, um}). The two share one wall. Each point belongs to the
// nearer lumen, and is drawn by that vessel, except that a point deeper in the parent's lumen than the rounding reaches is the parent's; the depth below their common surface is the lesser of the two depths, the corner between them
// rounded (a smooth minimum), so the wall turns out of one into the other in a curve on both its faces. A branch takes on the wall of its parent
// at the mouth (its thickness, how elastic it is, a great vein's bundles of muscle) and eases back to its own over the first few millimetres:
// the elastic lamellae end one by one, the bundles drop out one by one, and no line shows where one kind of wall becomes the other.
//   Across the line between the two lumens of a mouth, where the pattern changes, each side keeps its own pattern. Within a narrow band of the
// line (10 + 3 px um) both are drawn: what lies between the cells is blended, and each nucleus is drawn whole, by whichever pattern it belongs
// to, if its own centre lies on that pattern's side of the line (the gate in the core); a bundle of muscle or a small vessel, further from the
// line too, only if all of it does. The lamellae, and the scallops of a muscular artery's lining, lose their waves near the line, so that they
// run on from one pattern into the other.
// What a join leaves for the rest of the vessel: vjW, the wall's thickness here; vjE, vjC: how elastic, and how much a great vein's, the wall is
// where it meets another, if not its own (-1); vjN: within reach of a line where the pattern changes, vjZ the vessel whose pattern lies across
// it, vjR um from it on this side and (vjRx, vjRy) the gradient of that; vjT*: where a branch eases from its parent's wall to its own, how far
// along the easing the point is (vjTd, um, and its gradient vjTx, vjTy), its length, share and the two walls' bundles (vjTm, vjTp, vjTo,
// vjTc). vgX, vgY: the gradient of the depth, once worked out (vgK). Each vessel() call sets vjW and, if anything else was set for the point
// before it (vjF), puts the rest back. (They are worked out apart from vessel(), which every vessel on the slide runs through: what each point
// of an ordinary vessel pays for them is one look at o.vj. A vessel with mouths keeps the box round them, and the depth in its own lumen below
// which they cannot matter, on the list itself: vj.x0, y0, x1, y1, m.)
//   A vessel does not look at what lies in front of it in the plane: an organ or another vessel that comes earlier in the list is simply drawn
// over it, and it runs on behind. (One exception: o.over, below.)
//   Where a vessel divides and trunk and branches are drawn as one outline (tree, with the body plan), they are one lumen and one wall.
// o.tr = [x, y, R, ml, w, c, side]: beyond R mm from (x, y) on the side of the branches (by default above, 1 below, 2 towards lesser x, 3 greater),
// the wall eases over ml um from the trunk's (o.w) to
// the branches' (w um thick; c: how much a great vein's, as vjC), a great vein's bundles of muscle dropping out one by one as at a mouth.
let vjF=1,vjW=0,vjE=-1,vjC=-1,vjN=0,vjR=0,vjRx=0,vjRy=0,vjTd=0,vjTx=0,vjTy=0,vjTm=0,vjTp=0,vjTo=0,vjTc=0,vgK=0,vgD=0,vgX=0,vgY=0,vjZ=null;
function vgOwn(o,X,Y){if(!vgK){sdfD(o.sh,X,Y,vgD);vgX=sgX;vgY=sgY;vgK=1}}   // (the gradient of a vessel's own depth, the first time it is needed: until then nothing has changed the depth)
// The depth is worked out first on its own (vsJoin): most points near a mouth are blood, and need nothing more. Each step that bends the depth
// is kept (vr*: the join, and the numbers it found), and only for a point of the wall are they gone over again (vsGrad), to bend the gradient
// of the depth the same way and to say where the wall's pattern changes.
const vrO=[],vrA=new Float64Array(16),vrB=new Float64Array(16),vrC=new Float64Array(16),vrD=new Float64Array(16);let vrN=0;
function vsJoin(X,Y,px,g0,o){ // a point near a mouth (o.vj, above): its depth, or NaN if the other vessel draws it
  const w=o.w,V=o.vj,Rz=px<13?o.vjR||60:0;
  for(let i=0;i<V.length;i++){const J=V[i],b=J.bx;if(X<b[0]||Y<b[1]||X>b[2]||Y>b[3]||g0<J.gm)continue;   // (J.gm, for the parent: deeper than this in its own lumen, the point is its own)
    const P=J.o,gj=sdf(P.sh,X,Y)*1000;if(gj<g0||gj<J.gp)return NaN;   // nearer the other's lumen, or (J.gp, for the branch) deep in the parent's: the other draws it
    const dl=gj-g0;let dw=1e9,ws=0;
    if(J.t&&dl<J.ml){ws=J.wsh?sdf(J.wsh,X,Y)*1000:0;dw=J.wsh?dl+ws-gj:dl;if(dw<J.ml){const t=J.t*sstep(J.ml,0,dw),cO=!o.art&&w>=600?1:0,cP=!P.art&&P.w>=600?1:0;vjW=mix(w,P.w,t);vjE=mix(vsEl(o,X,Y),vsEl(P,X,Y),t);vjC=mix(cO,cP,t)}}   // (the easing reaches further from the mouth than the parent's own outline measures: J.wsh, the same outline measured further)
    if((dl<J.K||dl<Rz||dw<J.ml)&&vrN<16){vrO[vrN]=J;vrA[vrN]=dl;vrB[vrN]=dw;vrC[vrN]=gj/1000;vrD[vrN]=ws/1000;vrN++}
    if(dl<J.K){const h=1-dl/J.K;g0-=h*h*J.K*0.25}}
  return g0}
function vsGrad(o,X,Y,px){ // the steps kept by vsJoin, gone over again for a point of the wall
  vgOwn(o,X,Y);const w=o.w,R=px<13?o.vjR||60:0,cO=!o.art&&w>=600?1:0;
  for(let i=0;i<vrN;i++){const J=vrO[i],P=J.o,dl=vrA[i],dw=vrB[i],cP=!P.art&&P.w>=600?1:0,eT=dw<J.ml&&cP!==cO&&px<13;let jx=0,jy=0;
    if(dl<J.K||dl<R||(eT&&!J.wsh)){sdfD(P.sh,X,Y,vrC[i]);jx=sgX;jy=sgY}
    if(dl<R){vjN=1;vjZ=P;vjR=dl;vjRx=jx-vgX;vjRy=jy-vgY}   // this side's pattern is its own; the other's across the line
    if(eT){if(J.wsh)sdfD(J.wsh,X,Y,vrD[i]);vjTd=dw;vjTx=J.wsh?sgX-vgX:jx-vgX;vjTy=J.wsh?sgY-vgY:jy-vgY;vjTm=J.ml;vjTp=J.t;vjTo=cO;vjTc=cP}   // (where the bundles drop out, how far each one's centre is along the easing)
    if(dl<J.K){const h=1-dl/J.K;vgX+=0.5*h*(jx-vgX);vgY+=0.5*h*(jy-vgY)}}
  vrN=0}
// The gate (cgR, cgA, cgB in the core) for the pattern of P at this point, which lies r um inside that pattern's side of the line, (rx, ry) the
// gradient of r: from how the pattern's coordinates (s along P's outline, the depth) change across the plane.
function vsGate(P,X,Y,s,r,rx,ry){vsJac(P,X,Y,s);cgR=r;if(cjD===0){cgA=0;cgB=0}else{cgA=(rx*cjGy-ry*cjGx)/cjD;cgB=(cjSx*ry-cjSy*rx)/cjD}}
let cjSx=0,cjSy=0,cjGx=0,cjGy=0,cjD=0;
function vsJac(P,X,Y,s){ // how s and the depth change across the plane, per um (the depth's from vgX, vgY)
  const e=0.002,L=P.sh.L*1000,h=L*0.5;let sx=vsS(P,X+e,Y)-s,sy=vsS(P,X,Y+e)-s;if(sx>h)sx-=L;else if(sx<-h)sx+=L;if(sy>h)sy-=L;else if(sy<-h)sy+=L;
  cjV=1;cjSx=sx*0.5;cjSy=sy*0.5;cjGx=vgX;cjGy=vgY;cjD=cjSx*cjGy-cjSy*cjGx;if(abs(cjD)<1e-3)cjD=0}
let vgP=null,vgS=0,vgR=0,vgRx=0,vgRy=0,vgL=0,vgPX=0,vgPY=0,cjV=0,vjDp=1;   // (the pattern now being drawn near a line it does not cross, for the gate when a bundle or small vessel asks for it: vgL)
function vsWhole(ds,dg,es,eg){ // whether a bundle or small vessel centred (ds, dg) back from this point, reaching es along and eg across, lies all on its pattern's side
  if(vgL){vsGate(vgP,vgPX,vgPY,vgS,vgR,vgRx,vgRy);vgL=0}else if(!cgOn)return true;
  return cgR-cgA*ds-cgB*dg>=abs(cgA)*es+abs(cgB)*eg}
function vessel(x,y,px,d,o){
  let g0=d*1000;const w=o.w,vj=o.vj;if(g0>w&&(!vj||g0>o.reach))return false;   // (o.reach: as far as a rounded mouth carries the wall)
  const X=x/1000,Y=y/1000;
  vjW=w;vgK=0;vgD=d;vrN=0;if(vjF){vjF=0;vjE=-1;vjC=-1;vjN=0;vjZ=null;vjTp=0}
  if(vj&&g0>=vj.m&&X>=vj.x0&&Y>=vj.y0&&X<=vj.x1&&Y<=vj.y1){vjF=1;g0=vsJoin(X,Y,px,g0,o);if(g0!==g0)return false}
  if(o.tr&&g0>-60){const T=o.tr,ux=X-T[0],uy=Y-T[1],l=hyp(ux,uy),dw=(l-T[2])*1000;   // a branch of a vessel that divides (o.tr, above): the wall eases from the trunk's to the branch's
    if(dw>0&&(T[6]===1?uy>0:T[6]===2?ux<0:T[6]===3?ux>0:uy<0)){const t=sstep(T[3],0,dw),cT=!o.art&&w>=600?1:0;vjW=mix(T[4],w,t);
      if(T[5]!==cT){vjF=1;vjC=mix(T[5],cT,t);if(px<13&&dw<T[3]){vgOwn(o,X,Y);vjTd=dw;vjTx=ux/l;vjTy=uy/l;vjTm=T[3];vjTp=1;vjTo=T[5];vjTc=cT}}}}
  if(g0>vjW)return false;
  // o.over, the one place where a vessel keeps a wall of its own against something in front of it: a companion vessel that lies in front of this
  // one along its length (the iliac and femoral vein beside its artery). This one keeps a whole wall on that side, inside its own outline.
  if(o.over){const ga=w-sdf(o.over.sh,X,Y)*1000+o.over.w;if(ga>g0&&ga>-50){g0=ga;if(g0>vjW)return false}}
  gOrg=o.nameAt?o.nameAt(X,Y):o.name;   // a long vessel changes its name along its course
  if(g0<0&&o.valves&&vsValve(x,y,px,o))return;
  if(g0<-9||(px>=13&&g0<0)){blood(x,y,px,px<4&&!o.art&&pathOn('myeloma')?o:null);return}
  const wE=vjW,art=o.art,el=art?(vjE>=0?vjE:o.elAt?o.elAt(X,Y):w>=800?1:0):0,cv=vjC>=0?vjC:!art&&w>=600?1:0;   // (cv: how much the wall is a great vein's, 0 to 1)
  const ti=art?mix(6.2,mn(130,mx(40,0.07*wE)),el):cv>=1?9:cv<=0?5:mix(5,9,cv),med=wE*(o.intracranial?0.74:art?mix(0.55,0.72,el):cv>=1?0.2:cv<=0?0.3:mix(0.3,0.2,cv));
  if(px>=13){vsFar(g0,o,art,el,cv,ti,med);oE+=vfE;oH+=vfH;return}   // from far off: each layer as its mean
  if(vrN)vsGrad(o,X,Y,px);   // a point of the wall near a mouth: the gradient of its depth, and where its pattern changes (above)
  const B=10+3*px,s=vsS(o,X,Y);cjV=0;vjDp=vjN?sstep(0,40,vjR):1;vgPX=X;vgPY=Y;vgP=o;vgS=s;
  if(vjN&&vjR<B){const Z=vjZ,sZ=vsS(Z,X,Y),wB=0.5*sstep(B,0,vjR),e0=oE,h0=oH,r0=oR;   // near the line where the pattern changes: both, each nucleus whole
    cgOn=1;vsGate(o,X,Y,s,vjR,vjRx,vjRy);nM=0;vsTex(x,y,px,o,s,g0,art,el,cv,ti,med,wE);const eA=oE-e0,hA=oH-h0,rA=oR-r0,lA=gLab,nA=nM>0;oE=e0;oH=h0;oR=r0;
    vgP=Z;vgS=sZ;vsGate(Z,X,Y,sZ,-vjR,-vjRx,-vjRy);nM=0;vsTex(x,y,px,Z,sZ,g0,art,el,cv,ti,med,wE);const nZ=nM>0;cgOn=0;
    oE=e0+mix(eA,oE-e0,wB);oR=r0+mix(rA,oR-r0,wB);oH=h0+(nA?(nZ?mx(hA,oH-h0):hA):nZ?oH-h0:mix(hA,oH-h0,wB));if(nA||!nZ)gLab=lA}
  else{if(vjN){vgR=vjR;vgRx=vjRx;vgRy=vjRy;vgL=1}vsTex(x,y,px,o,s,g0,art,el,cv,ti,med,wE);vgL=0}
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
  if(o.xs||o.tr||o.intracranial){const L=o.sh.L*1000,ds=s<L-s?s:L-s;   // round a closed profile, the distance along the wall starts again somewhere: over a few um either side of that line the two ends of the pattern are blended, so no seam shows
    if(ds<14){const e1=oE-e0,h1=oH-h0,r1=oR-r0,l1=gLab;oE=e0;oH=h0;oR=r0;vsWall(x,y,px,o,s<L-s?s+L:s-L,g,g0,el,cv,ti,med,iel,wE);
      const k=0.5+0.5*ds/14;oE=e0+mix(oE-e0,e1,k);oH=h0+mix(oH-h0,h1,k);oR=r0+mix(oR-r0,r1,k);gLab=l1}}
  if(px>8){const k=det(px,8,13);oE=e0+mix(fE,oE-e0,k);oH=h0+mix(fH,oH-h0,k);oR=r0+(oR-r0)*k;if(k<0.5)gLab=lab}
}
function vsEndothelium(s,g,px){
  oE+=0.45;const k=floor(s/26),f=s-(k+0.5)*26;if(h2(k,3,60)<0.7&&(!cgOn||cgR>=cgA*f+cgB*(g-1.2)))oH+=nucl(f,g-1.2,5.5,1.1,1,0,px,1.9,0.2)}
function vsWall(x,y,px,o,s,g,gu,el,cav,ti,med,iel,w){ // g: depth below the lumen, as scalloped; gu: the same before scalloping, by which the muscle is laid out; w: the wall's thickness here
  const art=o.art;
  if(g<2.4&&px<3.5){gLab='Endothelium';vsEndothelium(s,g,px);return}
  // An elastic sheet or fibre is thinner than a pixel from all but the closest views. c is how much of the pixel it covers, and the point takes that
  // share of its colour, so the sheets fade with distance instead of breaking up or dropping out all at once.
  let c=0,lab='',gw=gu-ti,lam=0;
  if(art){
    if(iel>0&&g<ti+2*px){c=line(abs(g-(ti-0.5*iel)),0.5*iel,px);lab='Internal elastic lamina'}
    if(g>=ti&&g<med){const gm=gu-ti;
      gw=gm+vsWave(s,gm);   // wavy elastic lamellae; the muscle between them waves with them
      const j=floor(gw/15),l=abs(gw-(j+0.5)*15),th=0.1+0.8*h2(j,7,956);let c2=0;
      if(el>th){c2=line(l,1.0,px)*sstep(th,th+0.05,el);lam=15;if(c2>c){c=c2;lab='Elastic lamella'}}   // (where the vessel turns muscular the lamellae end one by one)
      else if(h2(j,9,962)<0.3){c2=line(l,0.45,px)*sstep(0.5,0.62,vnoise(s/80,j*1.7,963))*vjDp;if(c2>c){c=c2;lab='Elastic fibre'}}   // in a muscular artery, only a fine fibre here and there
      if(el<0.9&&med-g<16+2*px&&!o.intracranial){const k=1-sstep(0.3,0.9,el),u=med-g;   // the outer elastic lamina: two thinner wavy sheets
        c2=k*mx(line(abs(u-3.2-2.2*vjDp*sin(s/15+2*vnoise(s/70,1.5,954))),0.9,px),line(abs(u-9.5-2.4*vjDp*sin(s/19+1.3+2*vnoise(s/80,2.5,955))),0.6,px));if(c2>c){c=c2;lab='External elastic lamina'}}}}
  if(c>=0.999){gLab=lab;oE+=1.15;return}
  const e0=oE,h0=oH,r0=oR;
  cgUp=g-(g<ti?2.4:g<med?ti:med);cgLow=(g<ti?ti:g<med?med:w)-g;vsG=0;   // (no nucleus is cut where one coat ends)
  if(art&&g>=ti&&g<med){vsG=gu-ti||1e-9;cgUp=gu-ti;cgLow=med-gu-(1-el)*6.4*sstep(70,10,gu)}   // (the muscle does not follow the scallops)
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
    if(cav){const gb=med+0.64*cav*(w-med),gx=vjTp?med+0.64*(w-med):gb;   // (cav: how much the wall is a great vein's: where a vein opens into one, its bundles drop out one by one; gx: as far as one of them can reach)
      if(!(g<gx&&vsBundles(s,g,px,med,w,cav))){if(g<gb)fibroL(s,g,px,0.5);else if(!vsVasa(s,g,px,x,y,gb,w,230,965,0.5))fibroL(s,g,px,0.5)}}
    else if(o.intracranial||!vsVasa(s,g,px,x,y,med+(art?12:4),w,art?290:240,968,art?0.52:0.5))fibroL(s,g,px,art?0.52:0.5)}
  cgUp=cgLow=1e9;
  if(c>0){oE=e0+mix(oE-e0,1.15,c);oH=h0+(oH-h0)*(1-c);oR=r0+(oR-r0)*(1-c);if(c>0.5)gLab=lab}
}
