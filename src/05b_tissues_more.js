// ===== reproductive organs (both sexes), oesophagus, gallbladder, salivary gland, nerve =====
let esoK=1;   // how thick the squamous epithelium is, as a share of its full thickness (it thins towards an opening on the skin)
let sqJ=0,sqG=1;   // for a caller with an epithelium of its own measures (see lipCover): its line for the base, um below the surface (0: the usual one), and how pale its upper cells are (1: as usual, 0: not at all)
const SQH=0.204,SQE=0.045;   // once its cells are too small to draw: the haematoxylin their nuclei come to, and the eosin their pale borders take away (measured)
function squamous(t,gm,px){ // stratified squamous epithelium, non-keratinised, down to its basal layer: false below it
  const j=sqJ>0?sqJ:(330+60*sin(TAU*t/260+3*vnoise(t/700,1,391)))*esoK;
  if(gm>=j)return false;
  const f=gm/j;
  if(j-gm<9){gLab='Basal layer';oE+=0.5;oH+=0.25;const k=floor(t/6.2),ff=t-(k+0.5)*6.2;oH+=mix(0.8,nucl((j-gm)-4.5,ff,3.4,2.1,1,0,px,2,0.3),det(px,1.5,5));return true}
  gLab='Stratified squamous epithelium';
  const fl=1+2.2*(1-f)*(1-f),v=gm+2.2*j*(1-(1-f)*(1-f)*(1-f))/3,w=det(px,2,7);
  voroB(t,v,12.5,0.85,392);
  oE+=mix(0.62,sqG<1?mix(0.62,0.3,sqG):0.3,sstep(0.75,0.3,f))-0.2*line(vB,0.45,px)*w-SQE*(1-w);oH+=0.08+mix(SQH,nucl(vDx,vDy/fl,3,2.5/sqrt(fl),1,0,px,1.7,0.5),w);return true;
}
function mucEso(t,gm,px,x,y,tm){
  if(gm<0){gLab='Lumen';return}
  if(squamous(t,gm,px))return;
  if(gm>tm-70){gLab='Muscularis mucosae';smusL(t,gm,px);return}
  gLab='Lamina propria';lamina(x,y,px);
}
function mucEndo(t,gm,px,x,y,tm){ // proliferative-phase endometrium
  if(gm<0){gLab='Uterine cavity';return}
  t+=500*vnoise(x/900,y/900,360);
  const P=210,k=floor(t/P),hk=h2(k,0,361),dx=t-(k+0.5)*P-(hk-0.5)*60+26*sin(gm/170+hk*9),Dg=tm-260,rl=13;
  // Leave out whole glands round the two tubal openings. Their centres, allowing
  // for the mean displacement above, are counted from the right cornu along
  // the 62.84 mm coronal outline. The other cornu is 18 mm along it.
  const centre=(k+0.5)*P-250,clear=gPl!==0||centre>1450&&centre<61300&&abs(centre-18000)>1850;
  const cy=gm<-8?-8:gm>Dg-rl?Dg-rl:gm,dcap=hyp(dx,gm-cy)-rl,inG=clear&&dcap<gm,dl=inG?dcap:gm;
  if(dl<0){gLab='Gland lumen';return}
  if(dl<19){gLab=inG?'Endometrial gland':'Surface epithelium';colEpi(inG?gm+(dx>0?4000:0)+k*977.3:t,dl,19,px,5.6,0,k,0.5);return}
  if(px<12){voro(x,y,340,0.9,363);if(h2(vI,vJ,364)<0.3&&vF<15){gLab='Spiral arteriole';if(vF<6)oR+=1.3*rbcM(x,y,px,365,0.8);else{oE+=0.8;oH+=0.25}return}}
  gLab=gm>tm-750?'Stratum basalis':'Endometrial stroma';oE+=0.22;cellsN(x,y,px,8.2,gm>tm-750?0.88:0.76,2.5,1.75,0.3,362);
}
function graaf(x,y,px,r,dx,dy){ // antral follicle, 2.5 mm
  if(r>2390){gLab='Theca externa';fibro(x,y,px,0.62,379);return}
  if(r>2290){gLab='Theca interna';oE+=0.5;cellsN(x,y,px,10,0.7,2.6,1.6,0.5,380);return}
  const ox=dx-1830,oy=dy-720,ro=hyp(ox,oy);
  if(ro<62){gLab='Oocyte';oE+=0.46*(1+0.12*(vnoise(x/2,y/2,381)-0.5)*det(px,0.6,3));oH+=nucl(ox-10,oy+7,13.5,13,1,0,px,0.62,1);return}
  if(ro<73){gLab='Zona pellucida';oE+=1.0;return}
  // the cumulus: an uneven mound of granulosa cells round the oocyte, joined to the wall of the follicle by a smooth shoulder
  const ca=ro-(218+44*(vn1p((atan2(oy,ox)/TAU+0.5)*6,6,391)-0.5)),cb=2170-r,ch=c01(0.5+0.5*(cb-ca)/70);
  if(mix(cb,ca,ch)-70*ch*(1-ch)<0){gLab=ro<280?'Cumulus oophorus':'Membrana granulosa';oE+=0.3;cellsN(x,y,px,7.6,0.9,2.5,1.9,0.25,382);return}
  gLab='Antrum (follicular fluid)';oE+=0.13+0.06*vnoise(x/70,y/70,383);
}
function luteum(x,y,px,r){
  if(r<650*(1+0.25*vnoise(x/400,y/400,384))){gLab='Central coagulum';fibro(x,y,px,0.3,385);oR+=0.12;return}
  gLab='Granulosa lutein cells';
  if(px>40){oE+=0.52;oH+=0.2;return}
  const sep=abs(vnoise(x/420,y/420,386)-0.5);
  if(sep<0.02){gLab='Vascular septum';fibro(x,y,px,0.5,387);if(px<6)oR+=rbcM(x,y,px,388,0.25);return}
  voroB(x,y,24,0.85,389);const w=det(px,3,12);
  if(vB<0.9&&px<5&&vnoise(x/30,y/30,390)>0.6){gLab='Capillary';oE+=0.2;oR+=rbcM(x,y,px,393,0.8)*1.2;return}
  oE+=(0.56-0.12*line(vB,0.35,px)*w)*(1+0.22*(vnoise(x/2.2,y/2.2,394)-0.5)*det(px,0.6,3));
  oH+=0.05+mix(0.16,nucl(vDx,vDy,3.6,3.5,1,0,px,1.45,0.8),w);
}
const OVV=[0.013,-0.012,0.03];   // what the medulla's vessels add to its colour from far off (haematoxylin, eosin, red: measured)
function ovary(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<12){gLab='Surface epithelium';oE+=0.5;oH+=0.5;return}
  if(dep<90){gLab='Tunica albuginea';fibroD(x,y,px,0.8,o,dep);return}
  const lx=(x/1000-o.cx)*o.sg,ly=y/1000-o.cy;
  let dx=lx+3.6,dy=ly-0.2,r=hyp(dx,dy)*1000;
  if(r<2500){graaf(x,y,px,r,dx*1000,dy*1000);return}
  dx=lx-3.4;dy=ly+0.5;r=hyp(dx,dy)*1000;
  if(r<2650*(1+0.07*sin(7*atan2(dy,dx)))){gOrg='Ovary · corpus luteum';luteum(x,y,px,r);return}
  dx=lx-0.3;dy=ly-3.7;r=hyp(dx,dy)*1000;
  if(r<1000*(1+0.2*sin(5*atan2(dy,dx)))){gLab='Corpus albicans';fibro(x,y,px,0.36,372);return}
  // primordial and primary follicles of the cortex: each whole, by where its own centre lies
  if(dep<1700&&px<30){voro(x,y,150,0.9,373);const h=h2(vI,vJ,374);
    if(h<0.42){const R=h<0.3?17:34,rr=vF;
      if(rr<R){const dc=-sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)*1000;
        if(dc>95+R&&dc<1555-R){
          if(rr<R*0.62){gLab='Oocyte';oE+=0.42;oH+=nucl(vDx-1.5,vDy+1,R*0.3,R*0.29,1,0,px,0.8,1);return}
          gLab=h<0.3?'Primordial follicle':'Primary follicle';oE+=0.5;
          oH+=0.06+mix(0.4,ringN(atan2(vDy,vDx),rr,rr,R*0.81,R<20?7:13,R<20?1.5:2.7,R<20?3.4:2.6,px,1.8,0.3,vI*7+vJ),det(px,1.5,5));return}}}}
  // vessels of the medulla: whole or absent
  // (They do not vanish at one magnification: between 30 and 90 um a pixel each fades into the stroma, which takes up what they add to its colour.)
  const vw=det(px,30,90);
  if(dep>1800&&px<90){voro(x,y,380,0.9,376);const h=h2(vI,vJ,377),dx=vDx,dy=vDy,r=vF,vi=vI,vj=vJ;
    if(h<0.6){const R=mn(40+70*h2(vi,vj,378),cellInr(vi,vj,380,0.9,376)-8);
      if(R>14&&r<R&&-sdf(o.sh,(x-dx)/1000,(y-dy)/1000)*1000>1800+R+12){gLab='Medullary vessel';
        if(vw>=1){vesselRing(x,y,px,dx,dy,r,R,R*0.36,vi*5+vj);return}
        const e0=oE,h0=oH,r0=oR;fibro(x,y,px,0.5,396);const e1=oE+OVV[1]*(1-vw),h1=oH+OVV[0]*(1-vw),r1=r0+OVV[2]*(1-vw);oE=e0;oH=h0;vesselRing(x,y,px,dx,dy,r,R,R*0.36,vi*5+vj);
        oE=mix(e1,oE,vw);oH=mix(h1,oH,vw);oR=mix(r1,oR,vw);return}}}
  if(dep>1800&&vw<1){oH+=OVV[0]*(1-vw);oE+=OVV[1]*(1-vw);oR+=OVV[2]*(1-vw)}
  // stroma: cellular whorls in the cortex easing into the looser collagen of the medulla
  const w=sstep(1560,1800,dep);gLab=w<0.5?'Cortical stroma':'Ovarian medulla';
  if(w<=0){smusF(x,y,px,1);return}
  if(w>=1){fibro(x,y,px,0.5,396);return}
  const e0=oE,h0=oH;smusF(x,y,px,1);const e1=oE-e0,h1=oH-h0;oE=e0;oH=h0;fibro(x,y,px,0.5,396);
  oE=e0+mix(e1,oE-e0,w);oH=h0+mix(h1,oH-h0,w);
}
const TSE=0.31,TSH=0.15,EPE=0.36,EPH=0.225;   // testis and epididymis at low power: the mean colour of their tubules as drawn at high power
const TGH=0.261,TIE=0.398,TIH=0.073;   // at mid power, with the tubules still apart: the haematoxylin the germ cells' nuclei come to, and the interstitium with its Leydig cells (measured)
function testis(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<420){gLab='Tunica albuginea';fibroD(x,y,px,0.85,o,dep);return}
  gLab='Seminiferous tubules';
  if(px>90){oE+=TSE;oH+=TSH;return}
  voroB(x,y,205,0.8,332);
  const b=vB,r=vF||1e-3,ux=vDx/r,uy=vDy/r,inr=cellInr(vI,vJ,205,0.8,332),ov=mx(0,r-inr),k=1.4*ov/inr,wl=det(px,25,90);
  let rb=b-0.7*ov*ov/inr,gx=-vNx-k*ux,gy=-vNy-k*uy;
  if(rb>0&&(dep<680||y<o.junction.head[1]*1000+4500)){
    const room=profileRoom(o,x,y);
    if(room<rb+42){
      if(px<9){
        const w=c01(0.5+(rb-room)/84);
        gx=mix(gx,profileRoom(o,x+1,y)-room,w);gy=mix(gy,profileRoom(o,x,y+1)-room,w)}
      rb=sMin(rb,room,42)}}
  const te=mn(64,inr*0.62),g=rb-4;let E,H=0;
  if(rb<4){ // interstitium, with Leydig cells as whole polygonal cells in the gaps where three tubules meet
    gLab='Interstitium';E=0.28;H=0.03;
    if(px>=12){E=TIE;H=TIH}
    if(rb>2.2){gLab='Peritubular myoid layer';E=0.62}
    else if(px<12){voroB(x,y,13.5,0.8,333);const lb=vB,lx=vDx,ly=vDy,li=vI,lj=vJ;
      if(vnoise((x-lx)/48,(y-ly)/48,334)>0.52&&semRb(x-lx,y-ly)<-0.8){gLab='Leydig cell';E=0.6+0.08*vnoise(x/1.7,y/1.7,338)*det(px,0.6,2)-0.16*line(lb,0.4,px)*det(px,0.8,3);H+=nucl(lx,ly,2.7,2.6,1,0,px,1.6,0.75)}}}
  else{ // germinal epithelium and lumen: the background is smooth, and each germ cell takes its type from the depth of its own centre
    const f=g/te;
    if(f>1){gLab='Tubule lumen';E=0.08+0.22*vnoise((x*ux+y*uy)/9,(x*uy-y*ux)/2.5,335)*sstep(te+28,te,g);H=0.02}
    else{gLab='Germinal epithelium';E=mix(0.44,0.3,f)}
    if(px<9){voro2(x,y,8.6,0.8,336);const d2=vF2,bx=wDx,by=wDy,bi=wI,bj=wJ;
      let hn=germN(vDx,vDy,vI,vJ,(g-(gx*vDx+gy*vDy))/te,ux,uy,px),ty=nM>0.5?gnT:0;
      if(d2<5.2){const h=germN(bx,by,bi,bj,(g-(gx*bx+gy*by))/te,ux,uy,px);if(h>hn){hn=h;if(nM>0.5)ty=gnT}}
      if(ty)gLab=GERM[ty];
      H=mix(f>1?0.02:TGH,H+hn,det(px,2.5,9))}
    else if(f<=1)H=TGH}
  oE+=mix(TSE,E,wl);oH+=mix(TSH,H,wl);
}
function epididymis(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<60){gLab='Capsule';fibroD(x,y,px,0.7,o,dep);return}
  gLab='Epididymal duct';
  if(px>90){oE+=EPE;oH+=EPH;return}
  voroB(x,y,330,0.8,341);
  const b=vB,r=vF||1e-3,th=atan2(vDy,vDx),ux=vDx/r,uy=vDy/r,inr=cellInr(vI,vJ,330,0.8,341),ov=mx(0,r-inr),k=1.4*ov/inr,sd=vI*9+vJ,wl=det(px,25,90);
  let rb=b-0.7*ov*ov/inr,gx=-vNx-k*ux,gy=-vNy-k*uy;
  if(rb>0){
    const room=profileRoom(o,x,y);
    if(room<rb+42){
      if(px<9){
        const w=c01(0.5+(rb-room)/84);
        gx=mix(gx,profileRoom(o,x+1,y)-room,w);gy=mix(gy,profileRoom(o,x,y+1)-room,w)}
      rb=sMin(rb,room,42)}}
  let E,H=0.04;
  if(rb<6){gLab='Loose stroma';if(wl>=1){fibro(x,y,px,0.32,0);return}E=0.3}
  else if(rb<17){gLab='Smooth muscle coat';E=0.78;H=0.05+mix(0.082,ringN(th,r,rb,11.5,Math.round(TAU*inr/26),1.3,6,px,1.8,0.3,sd),det(px,1.5,5))}
  else{const te=mn(50,inr*0.42),g=rb-17;
    if(g<te){gLab='Pseudostratified epithelium';E=0.54;
      if(g>te-8){gLab='Stereocilia';E=0.2+0.2*vnoise((x*uy-y*ux)/0.9,g/6,342)}
      const hF=g>te-8?0:0.283;   // (what the two rows of nuclei come to once they cannot be drawn; none among the stereocilia: measured)
      if(px<8){voro(x,y,6.6,0.9,343);const c=h2(vI,vJ,344),gs=g-(gx*vDx+gy*vDy);   // nuclei by the depth of their own centre: basal cells below, principal cells above
        H=0.06+mix(hF,gs>2.6&&gs<9?(c<0.6?nucl(vDx,vDy,2.2,2.1,1,0,px,1.9,0.3):0):gs>=11&&gs<te-14?(c<0.85?nucl(vDx,vDy,4.3,1.9,ux,uy,px,1.75,0.4):0):0,det(px,2,8))}
      else H=0.06+hF}
    else{gLab='Spermatozoa in the lumen';E=0.209;H=spermHeads(x,y,px,g-te)}}
  oE+=mix(EPE,E,wl);oH+=mix(EPH,H,wl);
}
// Small dark ovals lying every which way, thinning towards the stereocilia.
function spermHeads(x,y,px,depth){
  if(px<6){voro2(x,y,5.2,0.9,345);const dn=0.5+0.5*sstep(0,40,depth)*(0.6+0.8*vnoise(x/38,y/38,346));let h=0;
    if(h2(vI,vJ,347)<dn){const a=TAU*h2(vI,vJ,348);h=nucl(vDx,vDy,2.3,0.95,cos(a),sin(a),px,2.3,0)}
    if(vF2<2.6&&h2(wI,wJ,347)<dn){const a=TAU*h2(wI,wJ,348);h=mx(h,nucl(wDx,wDy,2.3,0.95,cos(a),sin(a),px,2.3,0))}
    return mix(0.378,0.04+h,det(px,1.5,6))}
  return 0.378}
const PRE=0.572,PRH=0.05;   // the prostate from far off: the mean colour of its glands and stroma
function prostateStroma(x,y,px){
  const t=1.02-0.6*vnoise(x/150,y/150,352)-0.4*vnoise(x/61+7,y/61+3,358);
  fibMus(x,y,px,t,0.66);return t}
function prRadius(i,j,inr,t){
  return inr*0.9*(0.7+0.32*vnoise(cos(t)*3+i*1.3,sin(t)*3+j*1.7,357)+0.055*sin(9*t+j))}
// Test just outside an entire nucleus against the folded outer surface and, for the
// epithelium, the lumen. The same nucleus gets the same answer at every sample.
function prFits(i,j,inr,X,Y,nx,ny,a,b,inside){
  for(let p=0;p<12;p++){
    const t=p*TAU/12,du=(a+0.35)*cos(t),dv=(b+0.35)*sin(t),qx=X+nx*du-ny*dv,qy=Y+ny*du+nx*dv;
    const g=prRadius(i,j,inr,atan2(qy,qx))-hyp(qx,qy);
    if(inside?g<0||g>24:g>=0)return false}
  return true}
// A spindle in the stroma can cross the basement membrane even if its centre is
// outside. Retain the ordinary fibres, and check the nuclei contributing stain
// here against the gland, using the same two lattices as fibro and smusF.
function prSpindle(x,y,px,dx,dy,i,j,inr,X,Y,mus,duct){
  fibDir(x-dx,y-dy);
  const a=mus?7.5:6.5,b=mus?1.4:1.25,h=nucl(dx,dy,a,b,fbC,fbS,px,mus?1.75:1.9,mus?0.3:0.15);
  return h&&(duct?ductDistance(duct,(X-dx)/1000,(Y-dy)/1000)>0.032:prFits(i,j,inr,X-dx,Y-dy,fbC,fbS,a,b,false))?h:0}
function prRim(x,y,px,i,j,inr,X,Y,h0,t,duct){
  const w=sstep(0.44,0.56,t),f=det(px,2,5);
  if(oH-h0<=(1-f)*mix(FIBH,0.05,w)+1e-8)return;
  let c=0,m=0;
  if(w<1){voro(x,y,36,0.9,909);
    if(vF<8.5&&h2(vI,vJ,910)<0.45)c=prSpindle(x,y,px,vDx,vDy,i,j,inr,X,Y,false,duct)}
  if(w>0){voro2(x,y,19,0.9,52);
    if(vF<9&&h2(vI,vJ,53)<0.5)m=prSpindle(x,y,px,vDx,vDy,i,j,inr,X,Y,true,duct);
    if(vF2<9&&h2(wI,wJ,53)<0.5)m=mx(m,prSpindle(x,y,px,wDx,wDy,i,j,inr,X,Y,true,duct))}
  oH=h0+mix(mix(FIBH,c,f),mix(0.05,m,f),w)}
// The wall is folded. A count based on its radius at the sample changed in the
// middle of a nucleus. Space both rows once along their own closed curves, in µm.
const PR_BIN=13;   // wider than the longest semi-axis even with pixel smoothing
function prRows(o,i,j,inr){
  const n=mx(96,Math.ceil(TAU*inr/2)),x=new Float64Array(n),y=new Float64Array(n),
    u=new Float64Array(n),v=new Float64Array(n),s=new Float64Array(n+1);
  for(let k=0;k<n;k++){const t=TAU*k/n,r=prRadius(i,j,inr,t);x[k]=r*cos(t);y[k]=r*sin(t)}
  for(let k=0;k<n;k++){
    const l=(k+n-1)%n,r=(k+1)%n,dx=x[r]-x[l],dy=y[r]-y[l],d=hyp(dx,dy);
    u[k]=dy/d;v[k]=-dx/d}
  // Spatial bins also find neighbours across the closing seam and on the other row.
  const m=Math.ceil(inr/PR_BIN)+1,w=2*m,bins=new Array(w*w).fill(null),h=hi(i,j,351);
  const cx=(i+0.5+((h&65535)/65536-0.5)*0.85)*430,cy=(j+0.5+((h>>>16)/65536-0.5)*0.85)*430;
  function place(X,Y,nx,ny,a,b,basal){
    // Leave room for the whole nucleus at the capsule and the coronal urethral cuff.
    const xx=cx+X,yy=cy+Y;
    if(sdf(o.sh,xx/1000,yy/1000)>-0.154)return;
    if(!o.cuff){const dx=xx/1000-o.cx,dy=yy/1000-o.cy;if(hyp(dx/2.3,(dy-0.25*dx*dx)/0.45)<1.62)return}
    if(!prFits(i,j,inr,X,Y,nx,ny,a,b,true))return;
    // The extents of the ellipses projected onto the line joining their centres must leave a gap.
    const bin=(m+floor(Y/PR_BIN))*w+m+floor(X/PR_BIN);
    for(let l=bin-w;l<=bin+w;l+=w)for(let k=l-1;k<=l+1;k++)for(let q=bins[k];q;q=q.next){
      const dx=q.x-X,dy=q.y-Y,d2=dx*dx+dy*dy;
      if(d2<64&&d2<=hyp(a*(dx*nx+dy*ny),b*(dy*nx-dx*ny))+hyp(q.a*(dx*q.u+dy*q.v),q.b*(dy*q.u-dx*q.v))+0.35*sqrt(d2))return}
    bins[bin]={x:X,y:Y,u:nx,v:ny,a,b,basal,next:bins[bin]}}
  for(let row=0;row<2;row++){
    const depth=row?2.05:7.6,sd=h+row;
    for(let k=0;k<n;k++){
      const l=(k+1)%n;
      s[k+1]=s[k]+hyp(x[l]-x[k]-depth*(u[l]-u[k]),y[l]-y[k]-depth*(v[l]-v[k]))}
    const count=Math.round(s[n]/(row?11.5:6.7));let k=0;
    for(let p=0;p<count;p++){
      const t=(p+0.4+0.2*h2(p,sd,91))*s[n]/count;
      while(k<n-1&&s[k+1]<t)k++;
      const l=(k+1)%n,f=(t-s[k])/(s[k+1]-s[k]),nx=mix(u[k],u[l],f),ny=mix(v[k],v[l],f);
      const d=depth+(h2(p,sd,92)-0.5)*(row?0.48:1.35),tilt=(h2(p,sd,93)-0.5)*(row?0.14:0.36);
      const ax=nx-tilt*ny,ay=ny+tilt*nx,len=hyp(ax,ay);
      place(mix(x[k],x[l],f)-d*nx,mix(y[k],y[l],f)-d*ny,ax/len,ay/len,
        (row?1.05:2.95)*(0.9+0.2*h2(p,sd,94)),(row?3.05:2.35)*(0.9+0.2*h2(p,sd,95)),row)}}
  return {i,j,m,w,bins}}
function prNuclei(o,i,j,inr,x,y,px){
  // Keep only the last few acini, and only in a worker that has seen them at high power.
  const cache=o.rows||(o.rows=[]),k=(i&3)+4*(j&3);
  let a=cache[k];if(!a||a.i!==i||a.j!==j)a=cache[k]=prRows(o,i,j,inr);
  // Include the antialiased margin, largest relative to the thin basal nuclei.
  const reach=3.36+1.78*px,x0=a.m+floor((x-reach)/PR_BIN),x1=a.m+floor((x+reach)/PR_BIN);
  const y0=a.m+floor((y-reach)/PR_BIN),y1=a.m+floor((y+reach)/PR_BIN);
  let h=0;
  for(let l=y0;l<=y1;l++)for(let p=x0;p<=x1;p++)for(let q=a.bins[l*a.w+p];q;q=q.next){
    const dx=x-q.x,dy=y-q.y;
    h=mx(h,nucl(dx,dy,q.a,q.b,q.u,q.v,px,q.basal?1.9:1.8,q.basal?0.2:0.4))}
  return h}
function prostate(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<150){gLab='Prostatic capsule';fibroD(x,y,px,0.75,o,dep);return}
  if(prostaticDuct(x,y,px,o))return;
  const X=x/1000-o.cx,Y=y/1000-o.cy,cuff=o.cuff||o.paired,uq=o.cuff?9:hyp(X/2.3,(Y-0.25*X*X)/0.45);   // (in the sagittal section the urethra is drawn along its length, as an organ of its own)
  if(uq<1){gOrg='Prostatic urethra';gLab='Lumen';return}
  if(uq<1.22){gOrg='Prostatic urethra';gLab='Urothelium';oE+=0.42;oH+=0.06;cellsN(x,y,px,9.5,0.85,2.5,1.75,0.4,356);return}
  gLab='Fibromuscular stroma';
  // No glands in the cuff. Keep the stroma's own colour as the glands around it fade from view.
  if(cuff&&cuff(x/1000,y/1000,0)){prostateStroma(x,y,px);return}
  if(px>120){oE+=PRE;oH+=PRH;return}
  voro(x,y,430,0.85,351);
  const wl=detL(px,30,120);
  // The cuff test at the centre is the same for the whole acinus. Remember it
  // alongside the duct exclusions (0 unknown, 1 excluded, 2 clear).
  const cells=o.ducts.excluded,id=prCell(vI,vJ);
  if(!cells[id]){
    const h=hi(vI,vJ,351),Xc=(vI+0.5+((h&65535)/65536-0.5)*0.85)*0.43,Yc=(vJ+0.5+((h>>>16)/65536-0.5)*0.85)*0.43;
    cells[id]=cuff&&cuff(Xc,Yc,cellInr(vI,vJ,430,0.85,351)/1000)?1:2}
  if(cells[id]===1||uq<1.6){
    const e=oE,h=oH;prostateStroma(x,y,px);
    if(wl<1&&uq>=1.6){oE=e+mix(PRE,oE-e,wl);oH=h+mix(PRH,oH-h,wl)}return}
  const r=vF,dx=vDx,dy=vDy,gi=vI,gj=vJ,inr=cellInr(gi,gj,430,0.85,351);
  // Even the tip of a fold is inside the inradius. Only spindle nuclei
  // need the exact surface beyond it, within the 80 µm rim at high power.
  const g=r>=inr+(px<5?80:0)?-80:prRadius(gi,gj,inr,atan2(dy,dx))-r;
  if(g<0){const e0=oE,h0=oH,t=prostateStroma(x,y,px);
    if(px<5&&g>-80&&oH>h0)
      prRim(x,y,px,gi,gj,inr,dx,dy,h0,t);
    if(wl<1&&uq>=1.6){oE=e0+mix(PRE,oE-e0,wl);oH=h0+mix(PRH,oH-h0,wl)}return}   // the stroma comes into view at the same rate as the glands in it
  let E,H=0;
  if(g<24){gLab='Glandular epithelium';E=mix(0.52,0.3,sstep(9,14,g));const w=det(px,1.5,5);
    H=0.05+mix(0.13,w?prNuclei(o,gi,gj,inr,dx,dy,px):0,w)}
  else{gLab='Gland lumen';E=0.04;
    if(h2(gi,gj,354)<0.5){const a=gi*1.7,rc=hyp(vDx-inr*0.15*cos(a),vDy-inr*0.15*sin(a)),Rc=13+15*h2(gi,gj,355);
      if(rc<Rc&&Rc<inr*0.3){gLab='Corpus amylaceum';E=0.78+0.16*sin(rc*TAU/5)*det(px,0.8,3);H=0.06}}}
  oE+=mix(PRE,E,wl);oH+=mix(PRH,H,wl);
}
function scrotalWall(x,y,px,dS,a){
  const dep=-dS*1000;
  if(dep<1150){skin(x,y,px,dep,x/1000,y/1000,false,a.sh,1150);return}
  gOrg='Scrotum';
  if(dep<1800){detrusor(x,y,px,'Dartos muscle');return}
  gLab='Loose connective tissue';fibro(x,y,px,0.36,421);
}
function parotid(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<60){gLab='Capsule';fibroD(x,y,px,0.65,o,dep);return}
  if(px<400){voroB(x,y,2400,0.85,402);if(vB<24){gLab='Interlobular septum';if(px<60){fibro(x,y,px,0.5,403);return}oE+=0.4;return}}
  gLab='Serous acini';
  // o.muc: the share of acini that are mucous (none in the parotid); o.fat: the share of the lobule that is fat cells. E0,H0: what they come to from far off
  const mf=o.muc||0,ff=o.fat===undefined?0.2:o.fat,E0=(0.59-0.5*mf+0.13*mf*mf)*(1-1.12*ff),H0=(0.375-0.27*mf)*(1-1.2*ff);
  if(px>160){oE+=E0;oH+=H0;return}
  const wl=det(px,40,160);
  voro(x,y,78,0.9,404);let rb=-1;
  if(h2(vI,vJ,405)<ff*1.2){voroB(x,y,78,0.9,404,10);rb=vBS}   // (the patch of a fat cell with its corners well rounded: the acini fill the space the corners leave)
  if(rb>0.9){gLab='Fat cell';let e=0.03,h=0;   // a fat cell: empty but for its membrane and a nucleus flattened against it (1.2: rounded, a fat cell is that much smaller than its patch, and their share of the lobule is to be ff)
    if(px<12){e+=0.55*line(rb-1.7,0.6,px);
      if(px<4){const ang=h2(vI,vJ,412)*TAU,da=abs(wrapA(atan2(vDy,vDx)-ang));h=1.9*aa((1-hyp((rb-3.4)/1.5,da*vF/6.5))*1.5,px)*det(px,2,4)}}
    oE+=mix(E0,e,wl);oH+=mix(H0,h,wl);return}
  if(secDetail){
    profileUnit(x,y,406);
    const duct=h2(vI,vJ,407)<0.07&&cellInr(vI,vJ,36,0.85,406)>13;
    acinarSection(x,y,px,vBS,406,duct,mf&&h2(vI,vJ,409)<mf);return;
  }
  // Low power shows the different stains of the ducts and acini without individual nuclei.
  voroB(x,y,36,0.85,406);const b=vB,r=vF,dh=h2(vI,vJ,407),inr=cellInr(vI,vJ,36,0.85,406);let E,H;
  if(dh<0.07&&inr>13){gLab='Striated duct';const rl=inr*0.35;
    if(r<rl){E=0.03;H=0}else if(b>1){E=0.88;H=0.05+0.14}else{E=0.4;H=0.05}}
  else if(b<0.8){E=0.35;H=0.05}
  else if(mf&&h2(vI,vJ,409)<mf){gLab='Mucous acinus';E=0.17;H=0.05+0.05;if(r<1.8){E=0.05;H=0}}
  else{gLab='Serous acinus';E=0.62;H=0.3+0.13;if(r<1.8){E=0.1;H=0}}
  oE+=mix(E0,E,wl);oH+=mix(H0,H,wl);
}
function ganglion(x,y,px,d,o){ // autonomic ganglion: large neurons, each ringed by satellite cells, with bundles of nerve fibres between them
  const dep=-d*1000;
  if(dep<45){gLab='Capsule';fibroD(x,y,px,0.7,o,dep);return}
  // At low power the ganglion is drawn as the mean of what it holds, about a third cells and the rest fibres, so that its colour does not change
  // as the cells come into view.
  const wl=detL(px,14,64);let fe=0,fh=0;
  if(wl<1){const e0=oE,h0=oH;fibro(x,y,px,0.5,436);fe=0.64*(oE-e0)+0.205;fh=0.64*(oH-h0)+0.12;oE=e0;oH=h0;
    if(wl<=0){oE+=fe;oH+=fh;gLab='Ganglion cells';return}}
  const L=o.drg?86:58,rn0=o.drg?7.4:5.6;   // a dorsal root ganglion has larger cells, with central nuclei
  voroB(x,y,L,0.8,431);const r=vF,dx=vDx,dy=vDy,h=h2(vI,vJ,432),inr=cellInr(vI,vJ,L,0.8,431),sd=vI*13+vJ,th=atan2(dy,dx),R=mn(inr-3.5,o.drg?24+16*h2(vI,vJ,433):15+9*h2(vI,vJ,433)),ec=o.drg?0:0.3;
  if(h<0.84&&R>11&&r<R+3){let E,H;
    if(r<R){gLab='Ganglion cell';
      const ex=R*ec*cos(h*40),ey=R*ec*sin(h*40),rn=hyp(dx-ex,dy-ey);   // the nucleus lies a little off centre
      if(rn<(o.drg?1.9:1.5)){gLab='Nucleolus';E=0.4;H=0.3+1.4*det(px,2,6)}
      else if(rn<rn0){gLab='Nucleus';E=0.16;H=0.07+0.55*line(abs(rn-rn0+0.4),0.4,px)}
      else{E=0.62;H=0.3+0.26*sstep(0.45,0.7,vnoise(x/2.2,y/2.2,434))*det(px,0.8,4);   // Nissl substance
        if(hyp(dx+ex*1.7,dy+ey*1.7)<R*0.3)oY+=0.5*sstep(0.4,0.7,vnoise(x/1.5,y/1.5,435))*det(px,1,5)}}   // lipofuscin, on the far side from the nucleus
    else{gLab='Satellite cell';E=0.42;H=0.08+mix(0.3,ringN(th,r,-r,-(R+1.5),mx(6,Math.round(TAU*R/11)),1.2,3,px,1.8,0.3,sd),det(px,1.5,5))}
    oE+=mix(fe,E,wl);oH+=mix(fh,H,wl);return}
  gLab='Nerve fibres';const e0=oE,h0=oH;fibro(x,y,px,0.5,436);if(wl<1){oE=e0+mix(fe,oE-e0,wl);oH=h0+mix(fh,oH-h0,wl)}
}
function axons(al,ac,px){ // myelinated fibres running along `al`
  let E=0.4,H=0.018;   // from far off: the stain that lets through the light the fibres and their sparse nuclei do
  if(px<14){const dd=det(px,3,14);
    const v=ac+7*sin(al/21+2.5*vnoise(al/160,ac/160,416))+16*sin(al/95),cw=7.5,kk=floor(v/cw),tt=v-kk*cw;
    E=mix(E,0.26+0.55*line(abs(tt-cw*0.5),0.75,px)+0.28*line(mn(tt,cw-tt),0.5,px),dd);
    if(px<6){gLab='Myelinated axons';const q=al/60+h2(kk,0,417),j=floor(q);
      H=mix(H,h2(j,kk,418)<0.3?nucl((q-j-0.5)*60,tt-cw*0.5+2.3,5.5,1.4,1,0,px,1.8,0.3):0,det(px,2,6))}}
  oE+=E;oH+=H;
}
function epiF(x,y,px){fibro(x,y,px,0.6,412)}   // the collagen of a nerve's sheath
function nerve(x,y,px,d,o){
  const dep=-d*1000,hz=o&&o.hz;let al=hz?x:y,ac=hz?y:x;
  if(o&&o.cv&&curveAt(o.cv,x/1000,y/1000)){al=cvS*1000;ac=cvN*1000}   // a nerve with a drawn course: fascicles and axons follow it
  if(dep<330&&px<30){fatSeed(x,y,10);if(vnoise(fcX/260,fcY/260,411)>0.55&&-sdf(o.sh,fcX/1000,fcY/1000)*1000<255){gLab='Epineurium';fatIn(x,y,px,'Epineurium',epiF);return}}   // (fat cells in the sheath: whole, rounded, a few together)
  if(dep<260){gLab='Epineurium';const e0=oE,h0=oH;fibro(x,y,px,0.6,412);
    if(px>=30){const w=0.03+0.3*c01((px-30)/60),c=0.87*sstep(0.55-w,0.55+w,vnoise(x/260,y/260,411));   // (0.87: the fat cells are rounded, with the sheath between them)   // its islands of fat, a few pixels across from here on: by the share of the pixel they cover
      if(c>0){const f0=oE,g0=oH;fat(x,y,px);const fE=oE-f0,fH=oH-g0;oE=f0;oH=g0;lobMix(c,fE,fH,e0,h0)}}
    return}
  // Fascicles side by side, each in its own perineurium, with a strip of epineurium between each two. de: the distance to the middle of the nearest strip.
  const xf=ac+120*(vnoise(al/2600,ac/900,413)-0.5),W=1150,k=floor(xf/W),t=xf-k*W,de=mn(abs(t-(h2(k,0,414)-0.5)*300),abs(W+(h2(k+1,0,414)-0.5)*300-t));
  gLab='Nerve fascicle';
  if(px>10){const cA=line(de,70,px);   // the strip and the two sheaths are a few pixels wide at most: by the share of the pixel each covers
    if(cA>0){const cE=line(de,44,px),e0=oE,h0=oH;fibro(x,y,px,0.55,415);const w=cE/cA,sE=mix(0.8,oE-e0,w),sH=mix(0.14,oH-h0,w);oE=e0;oH=h0;
      if(cE>=cA-cE&&cE>=1-cA)gLab='Interfascicular epineurium';else if(cA-cE>=1-cA)gLab='Perineurium';
      if(cA>=1){oE+=sE;oH+=sH;return}
      axons(al,ac,px);lobMix(cA,sE,sH,e0,h0);return}
    axons(al,ac,px);return}
  if(de<70){if(de<44){gLab='Interfascicular epineurium';fibro(x,y,px,0.55,415);return}gLab='Perineurium';oE+=0.8*(1+0.2*sin(de*1.6)*det(px,0.8,3));oH+=0.14;return}
  axons(al,ac,px);
}
function semRb(x,y){voroB(x,y,205,0.8,332);const r=vF||1e-3,inr=cellInr(vI,vJ,205,0.8,332),ov=mx(0,r-inr);return vB-0.7*ov*ov/inr} // depth inside the nearest seminiferous tubule (negative out in the corners between tubules)
let gnT=0;
const GERM=['','Sertoli cell','Spermatogonium','Primary spermatocyte','Round spermatid','Elongating spermatid'];
function germN(dx,dy,i,j,fs,ux,uy,px){ // one germ-line nucleus; fs = how far its own centre sits between basement membrane (0) and lumen (1)
  nM=0;gnT=0;if(fs<=0.055||fs>=1.02)return 0;
  const c=h2(i,j,337);
  if(fs<0.2){if(c<0.3){gnT=1;return nucl(dx,dy,3.7,2.7,ux,uy,px,0.95,1)}if(c<0.9){gnT=2;const r=nucFit(i,j,8.6,0.8,336,2.9);return nucl(dx,dy,r,r*0.96,1,0,px,2,0.2)}return 0}
  if(fs<0.55){if(c<0.8){gnT=3;const r=nucFit(i,j,8.6,0.8,336,3.8);return nucl(dx,dy,r,r*0.97,1,0,px,1.5,0.25)}return 0}
  if(fs<0.84){if(c<0.92){gnT=4;return nucl(dx,dy,2.2,2.2,1,0,px,1.9,0.3)}return 0}
  gnT=5;return nucl(dx,dy,2.7,0.75,ux,uy,px,2.4,0);
}
