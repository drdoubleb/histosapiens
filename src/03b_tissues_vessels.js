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
    let h=0;if(h2(vI,vJ,951)<oc){const c=gw-vDy;if(!lam||abs(c/lam-floor(c/lam)-0.5)*lam>3.4){const a=(h2(vI,vJ,952)-0.5)*1.1*el;h=nucl(vDx,vDy,2+1.3*el,1.9-0.3*el,cos(a),sin(a),px,1.8,0.3)}}
    H=mix(H,h,w)}
  oE+=E;oH+=H;
}
function vsVasa(s,g,px,x,y,g0,g1,size,sd){ // the wall's own small vessels, in the layer between depths g0 and g1: each whole or absent
  if(px>=25||g1-g0<40)return false;
  voro(s,g,size,0.9,sd);const h=h2(vI,vJ,sd+1);if(h>=0.5)return false;
  const dx=vDx,dy=vDy,r=vF,vi=vI,vj=vJ,R=mn(mn(9+26*h2(vi,vj,sd+2),0.5*(g1-g0)-8),cellInr(vi,vj,size,0.9,sd)-6);
  if(!(R>7&&r<R))return false;
  const gc=g-dy;if(gc-R<g0+5||gc+R>g1-5)return false;
  gLab='Vasa vasorum';vesselRing(x,y,px,dx,dy,r,R,h<0.2?R*0.4:R*0.14+2,vi*5+vj);return true;
}
function vsBundles(s,g,px,g0,g1,cv){ // bundles of smooth muscle running along the vessel, seen lengthwise, with collagen between them (cv: how many of them there are, 0 to 1)
  voroB(s/13,g,96,0.8,957);const gc=g-vDy,ok=h2(vI,vJ,958)<0.8*cv&&gc>g0+52&&gc<g1-52;
  if(ok&&vB>9){gLab='Longitudinal smooth muscle';smusL(s,g,px,0);return}
  fibroL(s,g,px,0.5);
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
// the elastic lamellae end one by one, the bundles drop out one by one, and no line shows where one kind of wall becomes the other. Across the
// line between the two lumens each vessel's pattern runs along its own outline, so there the two patterns are blended over a narrow band.
// Where a cover (o.over) has c.k, the vessel behind it rounds its corners against it by that much (a smooth maximum): its lumen closes against
// the cover round a curve, its outer surface meets the cover's tangentially, so the fat between them tapers; with c.sa the wall that closes
// against the cover runs along the cover's outline, and takes its pattern from it.
// What a join or a rounded cover leaves for the rest of the vessel: vjW, the wall's thickness here; vjE, vjC: how elastic, and how much a great
// vein's, the wall is where it meets another, if not its own (-1); vjP, vjB: the vessel this one opens into here, and the share of its pattern;
// vjO: a cover whose pattern the wall takes here instead of its own; vjQ, vjQw: a cover whose pattern is blended in, and its share, across the
// line where the pattern changes. Each vessel() call sets vjW and, if vsJoin or vsRound set anything for the point before it (vjF), puts the
// rest back. (They are worked out apart from vessel(), which every vessel on the slide runs through: what each point of an ordinary vessel pays
// for them is one look at o.vj. A vessel with mouths keeps the box round them, and the depth in its own lumen below which they cannot matter,
// on the list itself: vj.x0, y0, x1, y1, m.)
let vjF=1,vjW=0,vjE=-1,vjC=-1,vjB=0,vjQw=0,vjP=null,vjO=null,vjQ=null;
function vsJoin(X,Y,px,g0,o){ // a point near a mouth (o.vj, above): its depth, or NaN if the other vessel draws it
  const B=10+3*px,w=o.w,V=o.vj;
  for(let i=0;i<V.length;i++){const J=V[i],b=J.bx;if(X<b[0]||Y<b[1]||X>b[2]||Y>b[3]||g0<J.gm)continue;   // (J.gm, for the parent: deeper than this in its own lumen, the point is its own)
    const P=J.o,gj=sdf(P.sh,X,Y)*1000;if(gj<g0||gj<J.gp)return NaN;   // nearer the other's lumen, or (J.gp, for the branch) deep in the parent's: the other draws it
    const dl=gj-g0;
    if(dl<J.K){const h=1-dl/J.K;g0-=h*h*J.K*0.25}
    if(J.t&&dl<J.ml){const dw=J.wsh?dl+sdf(J.wsh,X,Y)*1000-gj:dl;   // (the easing reaches further from the mouth than the parent's own outline measures: J.wsh, the same outline measured further)
      if(dw<J.ml){const t=J.t*sstep(J.ml,0,dw);vjW=mix(w,P.w,t);vjE=mix(vsEl(o,X,Y),vsEl(P,X,Y),t);vjC=mix(!o.art&&w>=600?1:0,!P.art&&P.w>=600?1:0,t)}}
    if(dl<B){vjP=P;vjB=0.5*sstep(B,0,dl)}}
  return g0}
function vsRound(c,px,g0,dc){ // a cover with rounded corners (c.k, above), dc um from the point: the depth after it
  const q=vjW-dc;if(q<=g0-c.k)return g0;
  if(c.sa&&px<13){const r=q-g0,B=10+3*px;if(r>-B){vjP=null;if(r>B){vjO=c;vjQ=null}else{vjQ=c;vjQw=sstep(-B,B,r)}}}   // (its pattern is looked up in vessel(), only if the point is wall)
  return sMax(g0,q,c.k)}
function vessel(x,y,px,d,o){
  let g0=d*1000;const w=o.w,vj=o.vj;if(g0>w&&(!vj||g0>o.reach))return false;   // (o.reach: as far as a rounded mouth carries the wall)
  const X=x/1000,Y=y/1000;vjW=w;if(vjF){vjF=0;vjE=-1;vjC=-1;vjP=null;vjO=null;vjQ=null}
  if(vj&&g0>=vj.m&&X>=vj.x0&&Y>=vj.y0&&X<=vj.x1&&Y<=vj.y1){vjF=1;g0=vsJoin(X,Y,px,g0,o);if(g0!==g0)return false}
  if(g0>vjW)return false;   // (what lies in front of a vessel only takes from it)
  if(o.over){let ga=-1e9;const k=o.overK,OV=o.overR?o.overR[Math.floor(Y/o.overG)-o.overY0]||NONE:Array.isArray(o.over)?o.over:null;
    if(OV){for(let i=0;i<OV.length;i++){const c=OV[i];if((c.bx&&(X<c.bx[0]||Y<c.bx[1]||X>c.bx[2]||Y>c.bx[3]))||(c.sex!==undefined&&c.sex!==gSex))continue;const dc=(c.ob?obDepth(c,X,Y):sdf(c.sh,X,Y)*1000)-(c.w||0);
        if(c.k){vjF=1;g0=vsRound(c,px,g0,dc);continue}
        const q=w-dc;if(q>ga)ga=q}}   // (a list: several things in front of it, each {sh, w: um from its outline to its outer surface, bx: only within this box, mm; sex: only in that sex})
    else ga=w-sdf(o.over.sh,X,Y)*1000+(o.over.w||0);   // (o.over: a companion vessel that lies in front of this one along its length, or an organ in front of it. This one keeps a whole wall on that side, inside its own outline;
    if(k){if(ga>g0-k){let gu=g0;if(o.join)for(let i=0;i<o.join.length;i++){const q=sdf(o.join[i],X,Y)*1000;if(q<gu)gu=q}   //  o.overK: the wall turns the corner between the two in a curve of about this size, um.
        g0=sMax(gu,ga,k)}}                                                                                                      //  The lumen it bounds there is its own together with those it opens into, or the curve would start from the end of its own outline)
    else if(ga>g0&&ga>-50)g0=ga;
    if(g0>vjW)return false}
  gOrg=o.nameAt?o.nameAt(X,Y):o.name;   // a long vessel changes its name along its course
  if(g0<0&&o.valves&&vsValve(x,y,px,o))return;
  if(g0<-9){blood(x,y,px);return}
  const wE=vjW,art=o.art,el=art?(vjE>=0?vjE:o.elAt?o.elAt(X,Y):w>=800?1:0):0,cv=vjC>=0?vjC:!art&&w>=600?1:0;   // (cv: how much the wall is a great vein's, 0 to 1)
  const ti=art?mix(6.2,mn(130,mx(40,0.07*wE)),el):cv>=1?9:cv<=0?5:mix(5,9,cv),med=wE*(art?mix(0.55,0.72,el):cv>=1?0.2:cv<=0?0.3:mix(0.3,0.2,cv));
  if(px>=13){if(g0<0){blood(x,y,px);return}vsFar(g0,o,art,el,cv,ti,med);oE+=vfE;oH+=vfH;return}   // from far off: each layer as its mean
  let sB=0,wB=0;if(vjP){sB=vsS(vjP,X,Y);wB=vjB}else if(vjQ){sB=vsS(vjQ,X,Y);wB=vjQw}
  const s=vsS(vjO||o,X,Y);
  if(wB>0){const e0=oE,h0=oH,r0=oR;vsTex(x,y,px,o,s,g0,art,el,cv,ti,med,wE);const e1=oE-e0,h1=oH-h0,r1=oR-r0,l1=gLab;oE=e0;oH=h0;oR=r0;
    vsTex(x,y,px,o,sB,g0,art,el,cv,ti,med,wE);oE=e0+mix(e1,oE-e0,wB);oH=h0+mix(h1,oH-h0,wB);oR=r0+mix(r1,oR-r0,wB);if(wB<0.5)gLab=l1}
  else vsTex(x,y,px,o,s,g0,art,el,cv,ti,med,wE);
}
function vsFar(g,o,art,el,cv,ti,med){ // the layer at depth g (um) below the lumen, and its mean from far off (vfE, vfH)
  if(g<ti&&ti>12){gLab='Tunica intima';vfE=VEI[0];vfH=VEI[1]}
  else if(g<med){gLab='Tunica media';if(art){const M=o.xs?VMX:VMM;vfE=mix(M[0],VEM[0],el);vfH=mix(M[1],VEM[1],el)}else{const M=o.xs?VVX:VVM;vfE=M[0];vfH=M[1]}}
  else{gLab='Adventitia';if(art){vfE=VAA[0];vfH=VAA[1]}else if(cv>=1){vfE=VCA[0];vfH=VCA[1]}else if(cv<=0){vfE=VVA[0];vfH=VVA[1]}else{vfE=mix(VVA[0],VCA[0],cv);vfH=mix(VVA[1],VCA[1],cv)}}
}
function vsTex(x,y,px,o,s,g0,art,el,cv,ti,med,wE){ // the wall at depth g0 (um), s along it, from mid power down
  let g=g0;
  if(art&&el<1&&px<4&&g0<70)g+=(1-el)*3.2*(1+sin(s/2.1+1.6*vnoise(s/37,0.5,953)))*det(px,2,4)*sstep(70,10,g0);   // a muscular artery, emptied, has drawn in: its inner elastic lamina is thrown into scallops, and the endothelium with it
  if(g<0){blood(x,y,px);return}
  const iel=art?3.8*sstep(0.9,0.3,el):0;vsFar(g,o,art,el,cv,ti,med);const fE=vfE,fH=vfH;
  const e0=oE,h0=oH,r0=oR,lab=gLab;
  vsWall(x,y,px,o,s,g,g0,el,cv,ti,med,iel,wE);
  if(o.xs){const L=o.sh.L*1000,ds=s<L-s?s:L-s;   // round a vessel cut across, the distance along the wall starts again somewhere: over a few um either side of that line the two ends of the pattern are blended, so no seam shows
    if(ds<14){const e1=oE-e0,h1=oH-h0,r1=oR-r0,l1=gLab;oE=e0;oH=h0;oR=r0;vsWall(x,y,px,o,s<L-s?s+L:s-L,g,g0,el,cv,ti,med,iel,wE);
      const k=0.5+0.5*ds/14;oE=e0+mix(oE-e0,e1,k);oH=h0+mix(oH-h0,h1,k);oR=r0+mix(oR-r0,r1,k);gLab=l1}}
  if(px>8){const k=det(px,8,13);oE=e0+mix(fE,oE-e0,k);oH=h0+mix(fH,oH-h0,k);oR=r0+(oR-r0)*k;if(k<0.5)gLab=lab}
}
function vsWall(x,y,px,o,s,g,gu,el,cav,ti,med,iel,w){ // g: depth below the lumen, as scalloped; gu: the same before scalloping, by which the muscle is laid out; w: the wall's thickness here
  const art=o.art;
  if(g<2.4&&px<3.5){gLab='Endothelium';oE+=0.45;const k=floor(s/26),f=s-(k+0.5)*26;if(h2(k,3,60)<0.7)oH+=nucl(f,g-1.2,5.5,1.1,1,0,px,1.9,0.2);return}
  // An elastic sheet or fibre is thinner than a pixel from all but the closest views. c is how much of the pixel it covers, and the point takes that
  // share of its colour, so the sheets fade with distance instead of breaking up or dropping out all at once.
  let c=0,lab='',gw=gu-ti,lam=0;
  if(art){
    if(iel>0&&g<ti+2*px){c=line(abs(g-(ti-0.5*iel)),0.5*iel,px);lab='Internal elastic lamina'}
    if(g>=ti&&g<med){const gm=gu-ti;
      gw=gm+4.5*sin(s/21+3*vnoise(s/90,gm/40,61));   // wavy elastic lamellae; the muscle between them waves with them
      const j=floor(gw/15),l=abs(gw-(j+0.5)*15),th=0.1+0.8*h2(j,7,956);let c2=0;
      if(el>th){c2=line(l,1.0,px)*sstep(th,th+0.05,el);lam=15;if(c2>c){c=c2;lab='Elastic lamella'}}   // (where the vessel turns muscular the lamellae end one by one)
      else if(h2(j,9,962)<0.3){c2=line(l,0.45,px)*sstep(0.5,0.62,vnoise(s/80,j*1.7,963));if(c2>c){c=c2;lab='Elastic fibre'}}   // in a muscular artery, only a fine fibre here and there
      if(el<0.9&&med-g<16+2*px){const k=1-sstep(0.3,0.9,el),u=med-g;   // the outer elastic lamina: two thinner wavy sheets
        c2=k*mx(line(abs(u-3.2-2.2*sin(s/15+2*vnoise(s/70,1.5,954))),0.9,px),line(abs(u-9.5-2.4*sin(s/19+1.3+2*vnoise(s/80,2.5,955))),0.6,px));if(c2>c){c=c2;lab='External elastic lamina'}}}}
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
    if(cav){const gb=med+0.64*cav*(w-med);   // (cav: how much the wall is a great vein's: where a vein opens into one, its bundles drop out one by one)
      if(g<gb){vsBundles(s,g,px,med,gb,cav);if(gLab!=='Longitudinal smooth muscle')gLab='Adventitia'}
      else if(!vsVasa(s,g,px,x,y,gb,w,230,965))fibroL(s,g,px,0.5)}
    else if(!vsVasa(s,g,px,x,y,med+(art?12:4),w,art?290:240,968))fibroL(s,g,px,art?0.52:0.5)}
  if(c>0){oE=e0+mix(oE-e0,1.15,c);oH=h0+(oH-h0)*(1-c);oR=r0+(oR-r0)*(1-c);if(c>0.5)gLab=lab}
}
