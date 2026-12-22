// ===== ear: auricle, external canal, drum, middle ear, cochlea, vestibule =====
// Everything here is laid out for the right ear, in millimetres; the left is its mirror image (o.s = -1), so positions are taken as o.s*x.
function auricleWall(x,y,px,dS,a){ // thin skin over a little connective tissue (the plate of elastic cartilage is a shape of its own); the lobule is skin over fat
  const dep=-dS*1000;
  if(dep<850){skin(x,y,px,dep,x/1000,y/1000,0,a.sh,850);return}
  gOrg='Auricle';if(a.lob){fatLob(x,y,px);if(gLab==='Adipose tissue')gLab='Fat of the lobule'}else{gLab='Subcutaneous tissue';fibro(x,y,px,0.5,671)}
}
function drumSide(o,X,Y){return ((X-o.ax)*(o.by-o.ay)-(Y-o.ay)*(o.bx-o.ax))/o.L}   // mm lateral (+) or medial (-) of the line of the tympanic membrane
function earCanal(x,y,px,d,o){ // lined by skin: thin and bound to the bone in its inner part, thicker in its outer part, with hairs and ceruminous glands
  const X=o.s*x/1000,Y=y/1000;if(drumSide(o,X,Y)<0.04)return false;   // (beyond the drum is the tympanic cavity)
  const g=d*1000;gOrg='External acoustic meatus';
  if(g<0){gLab='Lumen';oK+=0.0035;oH+=0.008;return}   // (open to the air: the tint of the bare glass outside, so no line shows at its mouth)
  if(g>-gDb*1000||g>mix(280,1700,sstep(60,66,X)))return false;   // (nearer the outer surface than the canal: the skin there is the body's own, and the two meet at the lip)
  if(X>62&&g>300&&px<30){ // ceruminous glands in the dermis of the outer part: coils of wide tubules, each coil whole and clear of the epidermis and the cartilage
    voro(x,y,820,0.8,681);const cx=x-vDx,cy=y-vDy,cr=190,gc=sdf(o.sh,cx/1000,cy/1000)*1000;
    if(h2(vI,vJ,682)<0.7&&vF<cr&&o.s*cx/1000>62.5&&gc>330+cr&&gc<mix(280,1700,sstep(60,66,o.s*cx/1000))-cr-30){sweatSection(x,y,px,true,cx,cy,h2(vI,vJ,1143)*PI);return}}
  skin(x,y,px,g,x/1000,y/1000,0,o.sh,mix(280,1700,sstep(60,66,X)));gOrg='External acoustic meatus';
}
function drum(x,y,px,d,o){ // tympanic membrane: skin without, mucosa within, and between them a sheet of radial and circular collagen
  const X=o.s*x/1000,Y=y/1000,n=drumSide(o,X,Y)*1000,t=((X-o.ax)*(o.bx-o.ax)+(Y-o.ay)*(o.by-o.ay))/o.L;
  if(t>o.L-0.2&&hyp((n-25)/102,(t-o.L-0.04)/0.24)<1){
    gOrg='Tympanic membrane';gLab='Fibrous annulus';fibroL(t*1000,n,px,0.78);return}
  if(abs(n)>52+(px>30?px*0.5:0)||t<-0.2||t>o.L)return false;
  gOrg='Tympanic membrane';
  if(px>30){const c=line(n,52,px);gLab=c>0.3?'Tympanic membrane':'Lumen';oE+=0.6*c;oH+=0.15*c;return}   // (from far off: a thin line, as much of each pixel as it covers)
  // The lateral squames flatten towards the keratin. Only a single, low row lines the medial face.
  const u=t*1000;
  if(n>44){gLab='Keratin';oE+=0.7;return}
  if(n>24||n<=-42){
    const muc=n<0,flat=n>34,w=muc?10:flat?12:8.5,k=floor(u/w),j=muc?0:flat?1:2;
    const a=u-(k+0.5)*w+1.6*(h2(k,j,686)-0.5),b=n-(muc?-47:flat?38.8:29.6)+2.4*(h2(k,j,687)-0.5);
    gLab=muc?'Mucosa':'Epidermis';oE+=muc?0.45:0.5;
    oH+=0.075+mix(flat?0.17:muc?0.22:0.32,nucl(a,b,flat?3.7:muc?3.2:2.5,flat?1.7:muc?2:3.3,1,0,px,1.6,0.3),det(px,1,5));return}
  gLab='Lamina propria (radial and circular fibres)';
  // The radial bundles run along this cut, over the paler circular layer.
  fibroL(u,n,px,mix(0.64,0.74,sstep(-18,-2,n)));
}
function tympCavity(x,y,px,d,o){ // an air space lined by a thin mucosa on the bone
  const X=o.s*x/1000,Y=y/1000;if(drumSide(o,X,Y)>0&&Y>o.ay-0.3&&Y<o.by+0.3)return false;
  const g=d*1000;gOrg='Tympanic cavity';
  if(g<0){gLab='Air space';return}
  if(g<9){gLab='Mucosa (simple cuboidal epithelium)';oE+=0.5;oH+=0.3;return}
  if(g<70){gLab='Lamina propria';fibro(x,y,px,0.45,672);return}
  return false;
}
function ossicle(x,y,px,d,o){
  // Intersecting ossicles meet at a synovial joint, halfway between the two surfaces. Taper the cartilage and
  // seal the cleft with a fibrous capsule at the edge of the overlap. Only the earlier shape sees both surfaces.
  if(o.partner){
    const b=sdf(o.partner.sh,x/1000,y/1000);
    if(b<0){
      const t=abs(d-b)*500,depth=-(d+b)*500;
      if(t<56&&t<depth){
        gOrg=o.joint;
        if(depth<28){gLab='Joint capsule';fibro(x,y,px,0.62,674);return}
        if(t<10){gLab='Joint cavity';oE+=0.02;return}
        // Keep the lacunae whole in the very thin cartilage. At this depth cartilage() draws one
        // chondrocyte per site and places its centre in vDx,vDy below 30 um/px.
        const e=oE,h=oH;cartilage(x,y,px,t+70);gLab='Articular cartilage';
        if(px<30&&vF<12){
          const X=(x-vDx)/1000,Y=(y-vDy)/1000,ac=sdf(o.sh,X,Y),bc=sdf(o.partner.sh,X,Y),tc=abs(ac-bc)*500;
          if(tc<17||tc>49||-(ac+bc)*500<mx(35,tc+7)){oE=e+0.29;oH=h+0.35}}
        return}
      if(b<d){d=b;gOrg=o.partner.name}}}
  if(d>0){ // the footplate is suspended in the oval window by an annular ligament
    if(abs(y/1000-143.525)<0.625+0.8*d)return false;
    gOrg='Oval window';gLab='Annular ligament of the stapes';fibro(x,y,px,0.6,675);return}
  if(o.continuation&&gOrg===o.name)d=mn(d,sdf(o.continuation.sh,x/1000,y/1000));   // no periosteal seam within an ossicle
  bone(x,y,px,-d,5,0);
}
function innerSpace(x,y,px,d,o){ // a space of the bony labyrinth, filled with perilymph, holding a membranous sac or duct filled with endolymph
  const g=d*1000;gOrg=o.name;
  if(g>0)return false;
  if(g>-9){gLab='Endosteum';oE+=0.7;oH+=0.1;return}
  const X=o.s*x/1000-o.cx,Y=y/1000-o.cy,e=hyp(X/o.rx,Y/o.ry),t=(1-e)*mn(o.rx,o.ry)*1000;   // t: um inside the wall of the membranous part
  const c=line(t,2.2,px);
  if(t>0){gLab=o.inner+' · endolymph';oE+=0.035}else{gLab='Perilymph';oE+=0.02}
  if(c>0){oE+=0.47*c;oH+=0.25*c;if(c>0.5)gLab=o.wall}   // (a line finer than a pixel is as faint as the share of the pixel it covers)
}
// ---- the vestibular labyrinth: utricle, saccule and an ampulla ----
// A membranous sac is an ellipse (o.cx,o.cy,o.rx,o.ry, mm). sacT gives the depth inside its wall in um (negative outside) and sets sacA, the angle round it.
let sacA=0;
function sacT(o,X,Y){const u=(X-o.cx)/o.rx,v=(Y-o.cy)/o.ry,e=hyp(u,v);sacA=atan2(v,u);return e<1e-6?mn(o.rx,o.ry)*1000:(1-e)*e/hyp(u/o.rx,v/o.ry)*1000}
// The sensory epithelium of a macula or a crista, in layer coordinates: q um along the surface, dl um below it, te its height. Two tiers of nuclei:
// those of the hair cells, round and pale, in the upper half; those of the supporting cells, oval and dark, in a row on the basement membrane. A type I
// hair cell is a flask in a pale calyx; a type II is a column. hc: the share of places that hold a hair cell (none at the edge of the patch).
function nseEpi(q,dl,te,px,hc){
  let E=0.44,H=0.05;const w=det(px,1.5,5),cs=floor(q/5.6),fs=q-(cs+0.5)*5.6;
  let n=nucl(dl-(te-5.3-2.6*h2(cs,1,1080)),fs,3.3,1.9,1,0,px,2,0.25);
  if(hc>0){const ch=floor(q/10.5),fh=q-(ch+0.5)*10.5-(h2(ch,2,1081)-0.5)*3;
    if(h2(ch,3,1082)<hc&&te>24){const dc=te*0.4+(h2(ch,4,1083)-0.5)*5;
      if(h2(ch,5,1084)<0.55)E=mix(E,0.2,aa((1-hyp(fh/4.4,(dl-dc-1.5)/8.5))*4.4,px)*w);   // the calyx round a type I cell
      else E=mix(E,0.54,aa((1-hyp(fh/3.1,(dl-dc+1)/9))*3.1,px)*w);
      const nh=nucl(dl-dc,fh,3.1,2.9,1,0,px,1.35,0.6);if(nh>n)n=nh}}
  if(dl<1.6)E+=0.3*w;   // the plates in which the hairs are rooted: a dense line at the surface
  oE+=E-0.05*hc*(1-w);oH+=H+mix((4.6+2*hc)/mx(te,20)*mn(1,te/14),n,w);   // (from far off, the mean of all this; measured)
}
function nseHair(q,h,px,len,hc){ // the hair bundles that stand on it: how much of a point h um above the surface one covers
  const ch=floor(q/10.5),fh=q-(ch+0.5)*10.5-(h2(ch,2,1081)-0.5)*3;
  if(h2(ch,3,1082)>=hc)return 0;
  const L=len*(0.65+0.35*h2(ch,6,1085));
  return h>L?0:line(abs(fh),1.5*(1-0.6*h/L)+0.3,px)*det(px,0.8,3);
}
function nseNerve(x,y,px,q,b,nm){ // the tissue under it, b um below the basement membrane: loose, with bundles of nerve fibres rising to the hair cells
  const c=floor(q/64),f=q-(c+0.5)*64-(h2(c,7,1086)-0.5)*22;
  if(h2(c,9,1088)<0.75&&b>5){const m=aa(9+5*h2(c,8,1087)-abs(f),px);
    if(m>0.5){axons(b+c*977,f,px);gLab=nm+' · nerve fibres';return}}
  gLab=nm+' · connective tissue';fibro(x,y,px,0.36,673);
}
// A macula: the patch of sensory epithelium of the utricle or the saccule (S), with on it a jelly into which the hair bundles reach, weighted with
// crystals, the otoconia. t: um inside the wall of the sac; q: um along it from the middle of the patch; k: 1 in the patch, falling to 0 at its edge.
// Under it, tissue with nerve fibres: a thin layer on the utricle, a pad that binds the saccule to the bone. Returns false outside the macula.
function macula(x,y,px,t,q,k,S){
  if(t<0){if(-t>S.ct*k)return false;nseNerve(x,y,px,q,-t,'Macula of the '+S.nm);return true}
  const te=3+36*sstep(0,0.7,k),kk=sstep(0.3,0.9,k),hc=sstep(0.45,0.9,k);
  if(t<te){gLab='Macula of the '+S.nm+' · sensory epithelium';nseEpi(q,te-t,te,px,hc);return true}
  const h=t-te;
  if(h<21*kk){gLab='Otolithic membrane';oE+=mix(0.145,0.13+0.3*nseHair(q,h,px,9,hc),det(px,0.8,3));return true}
  if(h<38*kk){gLab='Otoconia';let H=0.5;   // small crystals, packed
    if(px<4){voroB(x,y,4.6,0.85,675);H=mix(H,vB>0.45?0.45+0.55*h2(vI,vJ,1089):0.12,det(px,1,4))}
    oE+=0.2;oH+=H;return true}
  return false;
}
function vestibule(x,y,px,d,o){ // the bony vestibule: perilymph, and in it the utricle and the saccule (o.sacs)
  const g=d*1000;gOrg=o.name;
  if(g>0)return false;
  if(g>-9){gLab='Endosteum';oE+=0.7;oH+=0.1;return}
  const X=o.s*x/1000,Y=y/1000;let tw=-1e9,nm='';
  for(let i=0;i<o.sacs.length;i++){const S=o.sacs[i],t=sacT(S,X,Y);
    if(t>-S.ct-5){const dl=wrapA(sacA-S.a0),k=sstep(S.da,S.da-0.25,abs(dl));
      if(k>0&&macula(x,y,px,t,dl*S.R,k,S))return}
    if(t>tw){tw=t;nm=S.nm}}
  const c=line(tw,2.2,px);   // the wall of the sac: a line finer than a pixel from far off, and then as faint as the share of the pixel it covers
  if(tw>0){gLab=(nm==='utricle'?'Utricle':'Saccule')+' · endolymph';oE+=0.035}else{gLab='Perilymph';oE+=0.02}
  if(c>0){oE+=0.47*c;oH+=0.25*c;if(c>0.5)gLab='Wall of the '+nm}
}
// The ampulla of a semicircular canal: the membranous ampulla (an ellipse, as a sac) nearly fills its bony one. From its floor rises the crista, a
// ridge cut here across: a core of loose tissue with nerve fibres, covered at the crest by sensory epithelium and on its flanks by the tall cells of
// the planum semilunatum. On the crest stands the cupula, a jelly without crystals that reaches the roof, the hair bundles in its base.
// The ridge is laid out about the point of the wall where it stands (o.wx,o.wy), u um along the wall from it and v um up into the ampulla.
const CRH=400,CRS=240;   // the height of the ridge and its half-width, um
function crS(u){const a=abs(u);return CRH*exp(-u*u/(CRS*CRS))+24*sstep(2.9*CRS,2.1*CRS,a)}   // the height of its surface
const CRA=(()=>{const a=new Float32Array(121);for(let i=1;i<121;i++){const u=(i-0.5)*8,s=2*u/(CRS*CRS)*CRH*exp(-u*u/(CRS*CRS));a[i]=a[i-1]+8*sqrt(1+s*s)}return a})();   // length along its surface, every 8 um out from the crest
function ampulla(x,y,px,d,o){
  const g=d*1000;gOrg=o.name;
  if(g>0)return false;
  if(g>-9){gLab='Endosteum';oE+=0.7;oH+=0.1;return}
  const X=o.s*x/1000,Y=y/1000,t=sacT(o,X,Y),u=((X-o.wx)*o.tx+(Y-o.wy)*o.ty)*1000,v=((X-o.wx)*o.nx+(Y-o.wy)*o.ny)*1000,au=abs(u);
  if(au<720){const k=au/8,i=k>119?119:floor(k),q=(u<0?-1:1)*(CRA[i]+(CRA[i+1]-CRA[i])*(k-i)),hc=sstep(1.55*CRS,1.05*CRS,au);
    let m=-1e6;   // um under the surface of the ridge (its far side, the roof, is no part of it)
    if(v<650){
      if(t<0){if(au<300-0.5*t){nseNerve(x,y,px,u,-t+400,'Crista ampullaris');return}}   // under the ridge its core runs on through the wall to the bone
      else{const sl=2*u/(CRS*CRS)*CRH*exp(-u*u/(CRS*CRS)),te=24*sstep(2.9*CRS,2.1*CRS,au)+22*exp(-u*u/(0.8*CRS*CRS));m=(crS(u)-t)/sqrt(1+sl*sl);
        if(m>te){nseNerve(x,y,px,u,400-t,'Crista ampullaris');return}
        if(m>0){gLab=hc>0.5?'Crista ampullaris · sensory epithelium':'Planum semilunatum';nseEpi(q,m,te,px,hc);return}}}
    if(t>3&&aa(236+26*sin(v/260)+10*vnoise(v/110,1.5,1090)-au,px)>0.5){gLab='Cupula';   // faintly striped along the hairs it holds
      oE+=0.1+0.03*sin(u/6.5+2*vnoise(u/40,v/200,1091))*det(px,1.5,5)+(m>-40?0.28*nseHair(q,-m,px,34,hc):0);return}}
  const c=line(t,2.2,px);
  if(t>0){gLab='Ampulla · endolymph';oE+=0.035}else{gLab='Perilymph';oE+=0.02}
  if(c>0){oE+=0.47*c;oH+=0.25*c;if(c>0.5)gLab='Wall of the ampulla'}
}
// The vestibular ganglion, a swelling of the vestibular nerve in the fundus of the meatus: large round nerve cell bodies, each in a ring of
// satellite cells, among the fibres that run through it. Each cell is whole, by where its own centre lies. VGF: its colour from far off (E, H; measured).
const VGF=[0.408,0.063],VGR=0.5;
function vestGanglion(x,y,px,d,o){
  const dep=-d*1000;
  if(px>12){gLab='Vestibular ganglion';oE+=VGF[0];oH+=VGF[1];return}
  const e0=oE,h0=oH;
  voroB(x,y,38,0.8,1092);const r=vF,i=vI,j=vJ,R=mn(11+5*h2(i,j,1093),cellInr(i,j,38,0.8,1092)-3.5);
  if(h2(i,j,1094)<0.62&&R>8&&-sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)*1000>R+12&&r<R+3){
    gLab='Vestibular ganglion cell';const dx=vDx,dy=vDy,rn=hyp(dx-1.5,dy+1);
    if(r>R){oE+=0.4;oH+=0.06+mix(VGR,ringN(atan2(dy,dx),r,r,R+1.5,mx(4,Math.round(TAU*R/13)),1.15,3.3,px,1.9,0.2,i*7+j),det(px,1.5,6))}   // satellite cells (VGR: what their nuclei come to when they cannot be told apart)
    else if(rn<1.4){oE+=0.4;oH+=0.3+1.2*det(px,2,6)}                                    // nucleolus
    else if(rn<4.8){oE+=0.16;oH+=0.07+0.5*line(abs(rn-4.4),0.4,px)}                     // a pale round nucleus
    else{oE+=0.6;oH+=0.2+0.1*vnoise(x/3,y/3,1095)*det(px,0.8,3)}}                       // cytoplasm with Nissl substance
  else{gLab='Nerve fibres';if(curveAt(o.cv,x/1000,y/1000))axons(cvS*1000,cvN*1000,px);else axons(x,y,px)}
  {const c=bandC(dep,0,8,px);if(c>0){oE=e0+mix(oE-e0,0.68,c);oH=h0+mix(oH-h0,0.1,c);if(c>0.5)gLab='Perineurium'}}
  if(px>6){const k=det(px,6,12);oE=e0+mix(VGF[0],oE-e0,k);oH=h0+mix(VGF[1],oH-h0,k);if(k<0.5)gLab='Vestibular ganglion'}
}
function nerveTwig(x,y,px,d,o){ // a branch of the vestibular nerve in its canal through the bone, or crossing the perilymph: fibres in a thin sheath
  const c=bandC(-d*1000,0,8,px);
  if(c>=1){gLab='Perineurium';oE+=0.68;oH+=0.1;return}
  const e0=oE,h0=oH;gLab='Nerve fibres';if(curveAt(o.cv,x/1000,y/1000))axons(cvS*1000,cvN*1000,px);else axons(x,y,px);
  if(c>0){oE=e0+mix(oE-e0,0.68,c);oH=h0+mix(oH-h0,0.1,c)}
}
function iam(x,y,px,d,o){ // internal acoustic meatus: a canal lined by dura and filled with fluid, opening into the posterior fossa
  const w=-d*1000;if(w<0)return false;
  if(w>140||sdf(S.cav,x/1000,y/1000)<0.3){gOrg='Meninges';csf(x,y,px);return}
  gOrg='Dura mater';gLab='Dense connective tissue';fibroD(x,y,px,0.8,o,w);
}
function temporalBone(x,y,px,d,o){
  const X=x/1000,Y=y/1000,q=sdf(S.cav,X,Y);if(q<1.2)return false;   // (the dura, and the fluid inside it, are the skull's)
  const ax=abs(X);
  if(px<400&&(ax>55.5&&Y>151.5||ax>57&&Y<141.5)){ // mastoid air cells: each whole, by where its own centre lies
    voroB(x,y,1700,0.75,676);const cx=(x-vDx)/1000,cy=(y-vDy)/1000,ac=abs(cx);
    if((ac>56.3&&cy>152.3||ac>57.8&&cy<140.7)&&-sdf(o.sh,cx,cy)>1.5&&sdf(S.cav,cx,cy)>3&&h2(vI,vJ,677)<0.85){
      gOrg='Mastoid air cells';
      if(vB>122){gLab='Air space';return}
      if(vB>112){gLab='Mucosa';oE+=0.5;oH+=0.3;return}
      bone(x,y,px,(112-vB)/1000+0.08,5,0);return}}   // (thin plates of bone between the cells)
  const oc=hyp((ax-44.8)/7,(Y-147)/10)<1;   // round the labyrinth the bone is dense: the otic capsule
  let dep=mx(-d,q<7.4?mn(q-1.2,7.4-q):-1);for(let i=0;i<o.holes.length;i++)dep=mn(dep,sdf(o.holes[i],X,Y));   // (a cortex round the canal, the tympanic cavity and the internal meatus as well)
  bone(x,y,px,oc?0.3:dep,1.6,0.5);if(oc)gLab='Otic capsule · '+gLab.charAt(0).toLowerCase()+gLab.slice(1);
}
// The cochlea, cut along the axis of its modiolus: the canal is met five times, twice in each full turn, on alternate sides.
// Leave a bony septum between adjoining turns, keeping the basal tip of the spiral lamina at p=3.1425 mm.
const COS=[[1,3.2775,0.95,0.90,245,215,58,3.6,13],[-1,2.95,1.55,0.95,310,310,62,3.2,14],[1,2.3,2.45,0.82,355,370,68,2.6,16],[-1,1.9,3.0,0.72,400,400,74,2.2,18],[1,1.25,3.65,0.6,420,390,80,1.8,19]];
  // (um) width of the basilar membrane and of the bridge, height of the reticular lamina, thickness of the membrane's outer part, depth of the cells under it
  // Before them: side of the axis, mm from it, mm up it, radius of the canal
function cochlea(x,y,px,d,o){
  const X=o.s*x/1000-o.bx,Y=y/1000-o.by,q=X*o.ax+Y*o.ay,p=-X*o.ay+Y*o.ax;   // q: mm up the axis of the modiolus from its base; p: mm to one side of it
  let ps=0,qs=0,r=0,best=1e9,cc=null;
  for(let i=0;i<COS.length;i++){const c=COS[i],u=p*c[0]-c[1],v=q-c[2],dd=hyp(u,v)-c[3];if(dd<best){best=dd;ps=u;qs=v;r=c[3];cc=c}}
  gOrg='Cochlea';
  if(best<0){cochDuct(x,y,px,ps*1000,qs*1000,r*1000,cc);return}
  if(best<0.011&&!(ps<-r&&abs(qs)<0.062)){gLab='Endosteum';oE+=0.72;oH+=0.1;return}
  // A ganglion or its bundle may lie closer to the NEXT duct than to its own. Trace each back to the axis
  // independently so neither is clipped at the halfway line.
  const core=(0.7*(1-q/4.6)+0.12)*0.62;
  for(let i=0;i<COS.length;i++){
    const c=COS[i],v=q-c[2];if(abs(v)>0.45||p*c[0]<0)continue;
    const root=c[1]-c[3],a=root-p*c[0];   // distance inwards from the medial wall
    if(hyp((a-0.3)/0.21,(v+0.04)/0.32)<1){gLab='Spiral ganglion';
      if(px>10){oE+=0.47;oH+=0.115;return}   // (from far off: the mean of its cells and fibres)
      voroB(x,y,24,0.75,655);const rr=vF,dx=vDx,dy=vDy;
      if(h2(vI,vJ,656)<0.8&&rr<9){gLab='Spiral ganglion cell';const rn=hyp(dx-1,dy);
        if(rn<1.2){oE+=0.4;oH+=0.3+1.2*det(px,2,6)}else if(rn<4){oE+=0.16;oH+=0.07+0.5*line(abs(rn-3.6),0.4,px)}else{oE+=0.6;oH+=0.27}}
      else{oE+=0.42;oH+=0.05;cellsN(x,y,px,9,0.3,1.9,2,0.2,657)}
      return}
    if(a>=0&&a<0.14&&abs(v)<0.062){
      if(abs(v)<0.042){axons(-(a+c[3])*1000,v*1000,px);gLab='Radial nerve fibres'}   // (the same fibres as between the plates of the lamina)
      else{gLab='Osseous spiral lamina';oE+=BMM[0];oH+=BMM[1]*0.8}
      return}
    const b=root-0.48-core;
    if(a>0.48&&b>0.05&&a-0.48<b+0.1){
      const f=(a-0.48)/b,h=v+0.04+0.3*f;
      if(abs(h)<0.075*(1-0.35*f)){axons(a*1000,h*1000,px);gLab='Cochlear nerve';return}}}
  if(q>-0.6&&q<4.05&&abs(p)<core*(q>3.65?sqrt(1-(q-3.65)*(q-3.65)/0.16):1)){   // (its end is rounded)
    axons(q*1000,p*1000,px);gLab='Cochlear nerve';return}
  return false;   // (the bone of the modiolus and of the otic capsule is the temporal bone's)
}
// Shared by the cuts of one duct: where the parts of the partition lie (um). P runs towards the outer wall, Q towards the apex. u=P-pl is measured
// from the habenula perforata, where the nerve fibres leave the bone and the basilar membrane begins.
// In man the bony lamina does not reach the basilar membrane. Soft tissue, the bridge, carries the limbus between them. Bridge and membrane both
// widen towards the apex and the lamina narrows (Raufer and colleagues, J Assoc Res Otolaryngol 2020, table 1). The rows of COS follow that table.
function cochRow(k,p,seed,jit){const i=floor(k/p),j=(h2(i,7,seed)-0.5)*(jit||0.26)*p;crI=i;return k-(i+0.5)*p-j}   // a row of cells p wide: how far from the middle of its own
let crI=0;
function lamHalf(f){return mix(62,24,f)}
function limTop(P,L0,Lh){return Lh*sstep(0,1,(P-L0)/96)}   // the limbus rises from the bridge to the attachment of the vestibular membrane, then runs level
function flatNuc(s,g,p,occ,a,b,px,seed,jit){const f=cochRow(s,p,seed,jit);return h2(crI,3,seed)<occ?nucl(f,g,a,b,1,0,px,1.6,0.2):0}
function cochDuct(x,y,px,P,Q,r,c){ // one cut of the cochlear canal
  const w=r-hyp(P,Q),bm=c[4],pl=0.72*r-bm,Pe=pl-c[5],rl=c[6],u=P-pl,sd=c[2]*100|0;   // w: um in from the bony wall; pl: the habenula; Pe: the end of the bone
  // ---- outer wall: spiral ligament with its crest, the spiral prominence and the stria vascularis
  const lw=(r*(0.07+0.17*exp(-(Q/(0.3*r))*(Q/(0.3*r))))+0.04*r*exp(-abs(Q)/(0.03*r))+0.03*r*exp(-((Q-0.125*r)/(0.032*r))*((Q-0.125*r)/(0.032*r))))*sstep(0,0.3*r,P);
  if(w<lw){cochWall(x,y,px,P,Q,r,lw-w);return}
  // ---- the bony lamina: two thin plates with the nerve fibres between them
  const f=(P+r)/(Pe+r);
  if(P<Pe){
    const h=lamHalf(f),mid=-12*f,e=abs(Q-mid),tp=mix(20,11,f);
    if(e<h){
      const up=Q>mid,end=up?Pe:Pe-46*h2(sd,1,661),tip=end-P,m=e-(h-tp/2);   // (the plate towards the scala vestibuli is usually the longer)
      const hole=h2(floor(P/74),up?1:2,662)<0.16&&abs(cochRow(P,74,663))<5.5&&f>0.12;
      if(e>h-tp&&!hole&&tip>0&&(tip>tp/2||hyp(tp/2-tip,m)<tp/2)){gLab='Osseous spiral lamina';oE+=BMM[0];oH+=BMM[1]*0.8;
        if(px<4){const q=cochRow(P,31,up?664:665);if(h2(crI,5,666)<0.7)oH+=det(px,1.5,4)*nucl(q,m,4.4,1.3,1,0,px,1.7,0.2)}
        return}
      if(e<h-tp||hole){if(hole&&e>h-tp){gLab='Osseous spiral lamina · pore';oE+=0.24;oH+=0.03;return}
        axons(P,Q-mid,px);gLab='Radial nerve fibres';return}
      cochBridge(P,Q,px,mid,13);return}
    if(e<h+2.2){gLab='Endosteum';oE+=0.5;oH+=0.06+det(px,1.5,5)*flatNuc(P,e-h-1.1,44,0.8,5,1,px,667);return}}
  // ---- the bridge: collagen and fibroblasts, with the nerve fibres rising through it to the habenula
  else if(u<0){
    // Towards the habenula its collagen thins into the basilar membrane, and the cells of the tympanic covering layer begin below it.
    const g=(P-Pe)/c[5],top=mix(12,0,g),bot=-mix(36,c[8]-2,g),bc=mix(bot,-2.5,sstep(-64,-3,u));
    if(Q<top&&Q>bc){cochBridge(P,Q,px,mix(-12,-5,g)+4*sstep(-44,-4,u),mix(13,2.6,sstep(0,1,g)));return}
    if(Q<=bc&&Q>bot&&px<3){cochCover(P,-Q,-bc,-bot,px);return}
    if(Q<=bc&&Q>bot){gLab='Bridge of the cochlear partition';oE+=0.28;oH+=0.07;return}
    if(Q<=bot&&Q>bot-2){gLab='Mesothelium';oE+=0.4;oH+=0.05;if(px<5){const m=cochRow(P,38,668);if(u-m<-7&&h2(crI,3,668)<0.75)oH+=det(px,1.5,5)*nucl(m,Q-bot+1,5,0.95,1,0,px,1.6,0.2)}else oH+=0.14;return}}
  // ---- the basilar membrane: a thin fibrous sheet, over the cells of the tympanic covering layer
  else{
    const th=mix(1.7,c[7],sstep(55,95,u)),tc=mix(c[8],5.5,sstep(0.45*bm,bm-10,u));
    if(px<3){
      if(Q<=0&&Q>-th){gLab='Basilar membrane';oE+=0.86;oH+=0.03;return}
      if(Q<=0&&Q>-tc){
        const v=hyp((u-42)/5.2,(Q+th+5.6)/4.1);
        if(v<1){if(v>0.76){gLab='Spiral vessel · endothelium';oE+=0.5;oH+=0.25;return}gLab='Spiral vessel';oE+=0.05;oR+=1.1*redFree(u-42,Q+th+5.6,px,2.9,hi(sd,9,669));return}
        cochCover(P,-Q,th,tc,px);return}}
    else{const cb=line(Q+tc/2,tc/2,px);if(cb>0){oE+=(0.23+0.63*th/tc)*cb;oH+=0.075*cb;if(cb>0.5){gLab='Basilar membrane';return}}}}   // (from far off, a thin line: as much of each pixel as it covers)
  // ---- the limbus. Its vestibular lip overhangs the inner spiral sulcus; its upper surface carries the interdental cells
  const L0=pl-290,Lh=84+0.8*(rl-58),sb=(Lh-16.6)/2,sc=6+sb,k=hyp((u+34)/62,(Q-sc)/sb),ax=L0+84,ay=limTop(ax,L0,Lh)-1;
  if(u<-22&&P>L0&&Q>-14){
    const T=mx(limTop(P,L0,Lh),0),tip=-22-u,z=Lh-Q;
    if(Q<T&&(k>1||u<-96)&&(u<-40||Q<=0||z<5.5||hyp(5.5-tip,z-5.5)<5.5||tip>5.5&&Q>sc)){cochLimbus(x,y,px,P,Q,T,u,k,ax,sb);return}}
  if(Q>0&&u>-40&&u<bm+30&&Q<rl+14&&corti(px,u,Q,rl,bm,sd))return;
  // ---- the vestibular (Reissner) membrane, from the limbus to the outer wall above the stria: two thin layers of cells
  const bx=0.76*r,by=0.62*r,L=hyp(bx-ax,by-ay),tt=((P-ax)*(bx-ax)+(Q-ay)*(by-ay))/L,
    dn=((P-ax)*(by-ay)-(Q-ay)*(bx-ax))/L-0.05*tt*(1-tt/L);   // (positive on the side of the cochlear duct; it sags a little that way)
  if(tt>0&&tt<L+40){const cv=line(dn,1.4,px);
    if(px<1.6){let n=0;
      n=mx(flatNuc(tt,dn-0.7,30,0.85,4.6,1.5,px,674,0.6),flatNuc(tt+11,dn+0.9,62,0.8,5.4,1.05,px,675,0.7));
      if(cv>0.5||n>0.3){gLab='Vestibular (Reissner) membrane';oE+=0.46*cv;oH+=0.04*cv+n;return}}
    else if(cv>0){oE+=0.46*cv;oH+=0.36*cv;oY+=0.03*cv;if(cv>0.4){gLab='Vestibular (Reissner) membrane';return}}}
  // ---- the tectorial membrane: from the limbus out over the sulcus and the hair cells. Only the outer bundles reach its underside
  if(P>ax+12&&u<130&&dn>0){
    // Its upper face runs on from the limbus in one gentle curve. Its underside comes down to the bundles, and the two meet at a thin outer edge.
    const T=limTop(P,L0,Lh),v=(u+22)/152,b=u<-22?T:mix(Lh,rl+6.3,sstep(-22,62,u))-2.6*exp(-((u-1)/5)*((u-1)/5)),
      th=u<-22?1.5+9.5*sstep(ax+12,pl-22,P):mix(Lh+11,rl+6.3,v)+64*v*(1-v)-b;
    if(Q>=b&&Q<b+th){const d=det(px,1.2,5);gLab='Tectorial membrane';
      oE+=0.27+d*(0.05*sin((P+0.9*(Q-b))*0.71+5*vnoise(P/23,Q/17,672))*vnoise(P/31,Q/21,676)+0.09*(vnoise((P+0.9*(Q-b))/3.1,(Q-0.9*(P-b))/22,673)-0.5)+0.16*sstep(1.8,0.6,mn(Q-b,b+th-Q)));oH+=0.03;return}}
  if(Q<0){gLab='Scala tympani · perilymph';oE+=0.02}
  else if(dn>0&&P>ax){gLab=k<1&&u<-8&&Q<Lh-8?'Inner spiral sulcus':'Cochlear duct (scala media) · endolymph';oE+=0.04}
  else{gLab='Scala vestibuli · perilymph';oE+=0.02}
}
function cochCover(P,z,t0,t1,px){ // the tympanic covering layer, from t0 to t1 um below the basilar membrane: two loose layers of flat cells
  gLab='Tympanic covering layer';oE+=0.2+0.06*vnoise(P/26,z/2.4,670);oH+=0.02;
  const lay=z-t0>0.5*(t1-t0)?1:0;if(t1-t0>(lay?3:5))oH+=flatNuc(P+19*lay,z-t0-(t1-t0)*(lay?0.8:0.3),lay?33:41,0.7,5.4,1.15,px,671+lay)
}
function cochBridge(P,Q,px,mid,h){
  const e=abs(Q-mid);
  if(e<h){axons(P,(Q-mid)*13/h,px);gLab='Radial nerve fibres';return}
  gLab='Bridge of the cochlear partition';fibroL(P,Q*1.6,px,0.52)
}
function cochWall(x,y,px,P,Q,r,g){ // g: um below the surface that faces the duct or the scalae
  const s=atan2(Q,P)*r,q=Q/r;
  if(q>0.165&&q<0.63){
    const st=34*sqrt(sstep(0.165,0.205,q)*sstep(0.63,0.59,q));
    if(g<st){
      gLab='Stria vascularis';
      const w=det(px,2,5);if(w<=0){oE+=0.414;oH+=0.236;oY+=0.02;return}
      const e0=oE,h0=oH,r0=oR;
      const v=cochRow(s,44,676),vg=g-17-6*(h2(crI,2,677)-0.5),vr=hyp(v,vg);
      if(st>30&&h2(crI,1,677)<0.85&&vr<5.6){
        if(vr>4.5){gLab='Capillary of the stria · endothelium';oE+=0.5;oH+=0.3}
        else{gLab='Capillary of the stria';oE+=0.04;oR+=1.1*redFree(v,vg,px,3.6,hi(crI,8,678))}}
      else{
        // Marginal cells face the endolymph. Intermediate cells, some with melanin, and flat basal cells lie beneath.
        const a=cochRow(s,9.5,679),ia=crI;let n=nucl(a,g-6.5,3.7,2.2,1,0,px,1.9,0.15);
        const m=cochRow(s,15,680);n=mx(n,nucl(m,g-17-5*(h2(crI,4,680)-0.5),3,2.7,1,0,px,1.45,0.45));
        if(st>30)n=mx(n,flatNuc(s,g-st+4,17,0.85,4.8,1.2,px,681));
        const bs=g<11;oE+=(bs?0.56:0.4)+0.1*(vnoise(s/2.2,g/7,682)-0.5);oH+=(bs?0.13:0.08)+n;
        if(!bs&&g<st-6&&px<2.5){voro(s,g,8.5,0.9,683);if(h2(vI,vJ,684)<0.2&&vF<1.5)oY+=0.55*aa(1.5-vF,px)}
        if(g<0.9)oE+=0.2}
      if(w<1){oE=e0+mix(0.414,oE-e0,w);oH=h0+mix(0.236,oH-h0,w);oR=r0+(oR-r0)*w;oY+=0.02*(1-w)}
      return}}
  if(q>0&&q<=0.175){
    // The outer sulcus and the prominence are covered by low cells. Those of the sulcus send roots into the ligament.
    const root=q<0.085?9+15*sstep(0.35,1,sin(s/8.5))*sstep(0.01,0.03,q):8;
    if(g<root){gLab=q<0.085?'Outer sulcus cell':'Spiral prominence · epithelium';
      oE+=0.36;oH+=0.05+(px<5?mix(0.19,g<9?nucl(cochRow(s,10,685),g-4.6,3.2,2.6,1,0,px,1.5,0.35):0,det(px,1.5,5)):0.19);return}
    const v=hyp((Q-0.125*r)/7.5,(g-19)/6);
    if(v<1&&px<8){if(v>0.8){gLab='Vessel of the spiral prominence · endothelium';oE+=0.5;oH+=0.25;return}gLab='Vessel of the spiral prominence';oE+=0.05;oR+=1.1*redFree(Q-0.125*r,g-19,px,3.6,hi(3,8,686));return}}
  gLab='Spiral ligament';fibro(x,y,px,0.36,653);cellsN(x,y,px,17,0.3,2.2,1.9,0.2,654)
}
function cochLimbus(x,y,px,P,Q,T,u,k,ax,sb){
  const w=det(px,2.2,5.5);
  if(k<1.45&&u>-112&&k>=1){
    // The sulcus is lined by a row of low cells, from the border cells up its medial wall to where the lip above it thins. Each is whole.
    const X=(u+34)/62,Y=(Q-6-sb)/sb,g=(k-1)*k/hyp(X/62,Y/sb),a=atan2(-Y,-X),m=(62+sb)/2,n=(62-sb)/4;
    if(g<8.5&&a<1.4415&&a>-0.62){
      const s0=0.62*m-n*0.946,s1=1.4415*m-n*0.255+s0,N=floor(s1/10.6),f=(a*m-n*sin(2*a)+s0)*N/s1,i=floor(f);
      gLab='Inner sulcus cell';oE+=0.3+w*0.14*line(mn(f-i,i+1-f)*s1/N,0.35,px);
      oH+=0.05+mix(0.2,nucl((f-i-0.5)*s1/N,g-4.3,3.1,2.8,1,0,px,1.5,0.4),w);return}}
  const t=T-Q;
  if(P>ax+10&&t<14&&u<-24){ // Huschke's teeth, with the interdental cells between them
    const f=cochRow(u+24,12.5,688),a=abs(f);
    if(w<=0){gLab='Spiral limbus';oE+=0.52;oH+=0.2;return}
    let E=0.4,H=0.07;if(a>4.4){gLab='Auditory teeth (Huschke)';E=0.72;H=0.03}else{gLab='Interdental cell';H+=nucl(f,t-6.2,2.9,3.4,1,0,px,1.75,0.25)}
    oE+=mix(0.52,E,w);oH+=mix(0.2,H,w);return}
  gLab='Spiral limbus';if(P<ax&&t<2){oE+=0.45;oH+=0.05+w*flatNuc(P,t-1,40,0.8,5,1,px,689);return}
  fibro(x,y,px,0.46,659);cellsN(x,y,px,14,0.4,2.1,1.7,0.25,690)
}
// The organ of Corti (um): u outwards from the habenula, Q up from the basilar membrane; rl: the height of the reticular lamina. It is lowest in the
// basal turn, where the outer hair cells are shortest.
const OCZ=[[-40,0.311,0.098],[17,0.16,0.024],[74,0.3,0.083],[122,0.19,0.075],[192,0.251,0.215]];   // the mean of each stretch, by where it begins: border and inner hair cells, tunnel, outer hair cells, Hensen, Claudius
function cortiTop(u,rl,bm){return u<0?7+(rl-8)*sstep(-42,-2,u):u<116?rl:u<140?rl+6*sstep(116,138,u):mix(rl+6,13,sstep(140,mn(200,bm-28),u))}
function corti(px,u,Q,rl,bm,sd){
  if(Q>=rl&&Q<rl+6.2&&px<2){ // the hair bundles stand on the hair cells, above the reticular lamina
    const i=round3((u-82)/13),f=u<30?u-6:u-82-13*i,m=f-1.7*Math.round(f/1.7);
    if(abs(f)<3.6&&(u<30||u>75&&u<115)&&Q<rl+5.9-abs(f-1.5)*0.62&&line(m,0.34,px)>0.5){gLab='Stereocilia';oE+=0.62;return true}}
  const H=cortiTop(u,rl,bm);if(Q>H)return false;
  const w=det(px,2.2,5.5);let z=0;while(z<4&&u>=OCZ[z+1][0])z++;
  if(w<=0){gLab='Organ of Corti';oE+=OCZ[z][1];oH+=OCZ[z][2];oY+=0.01;return true}
  const e0=oE,h0=oH;cortiCell(px,u,Q,H,rl,bm,sd);
  if(w<1){oE=e0+mix(OCZ[z][1],oE-e0,w);oH=h0+mix(OCZ[z][2],oH-h0,w);oY+=0.01*(1-w)}
  return true
}
function round3(v){return v<0.5?0:v<1.5?1:2}
function cortiCell(px,u,Q,H,rl,bm,sd){
  if(u<116&&u>0&&rl-Q<2){gLab='Reticular lamina';oE+=0.8;oH+=0.03;return}
  if(u<44&&u<15+27*Math.pow(Q/rl,1.2)-1.9-4.2*exp(-Q/5)-2.4*sstep(0.82,1,Q/rl)){
    // The inner hair cell, a flask with a narrow neck, held by phalangeal cells. The fibres rise to its base from the habenula.
    const t=rl-Q,c=6-0.05*t,b=rl-41,hw=t<9?mix(4.2,3.7,t/9):mix(3.7,5.9,sstep(9,25,t)),lo=Q-b,f=u-c;
    const a=lo>7?abs(f)/hw:hyp(f/5.9,(7-lo)/7);
    if(a<1&&lo>0){gLab='Inner hair cell';oE+=0.55+(t<4.5?0.2:0)+0.12*sstep(0.86,1,a);oH+=0.07+nucl(f,t-25,4.2,4.4,1,0,px,1.75,0.35);return}
    if(px<1.6&&Q<b+3&&u>-6&&u<12){const g=Q/(b+3);for(let i=0;i<3;i++)if(abs(u+3-g*(5+4*i)-1.4*sin(g*5+i))<0.55){gLab='Afferent fibre of the inner hair cell';oE+=0.62;oH+=0.03;return}}
    if(u>c-hw-3){gLab='Inner phalangeal cell';oE+=0.27+0.14*line(u-c+hw+2.4,0.3,px);oH+=0.03+mx(nucl(u-11.6,Q-9.2,2.4,3.5,1,0,px,1.5,0.4),nucl(u+2,Q-15,2.6,3.6,1,0,px,1.5,0.4));return}
    gLab='Inner border cell';const q=cochRow(u+41,10.5,691);oE+=0.27+0.16*line(5.2-abs(q),0.35,px);oH+=0.03+(crI<3?nucl(q,Q-H*0.45,3.1,3.7,1,0,px,1.5,0.4):0);return}
  if(u<78){
    // The two rows of pillars stand on broad feet, lean together and close the tunnel with their heads.
    const t=Q/rl,b=1.7+4.2*exp(-Q/5)+2.4*sstep(0.82,1,t),i=15+27*Math.pow(t,1.2),o=73-25*Math.pow(t,1.12);
    const di=abs(u-i),de=abs(u-o);
    if(di<b||de<b){const inn=di<b&&(u<45||de>=b);gLab=inn?'Inner pillar cell':'Outer pillar cell';oE+=0.72+0.1*sin((inn?u-i:u-o)*3.2)*det(px,0.6,1.4);oH+=0.03;return}
    if(u>i&&u<o){
      const fl=2.2+7*exp(-((u-26)/6)*((u-26)/6))+7*exp(-((u-61)/6)*((u-61)/6));
      if(Q<fl){gLab=u<44?'Inner pillar cell':'Outer pillar cell';oE+=0.36;oH+=0.03+mx(nucl(u-26,Q-4.8,3.6,3,1,0,px,1.6,0.35),nucl(u-61,Q-4.8,3.6,3,1,0,px,1.6,0.35));return}
      gLab='Tunnel of Corti';if(px<1.5&&abs(Q-0.4*rl-1.6*sin(u/9))<0.42)oE+=0.4;else oE+=0.03;return}
    if(u<o){gLab='Inner pillar cell';oE+=0.6;return}}
  const v=u-0.1*(rl-Q);   // the outer hair cells lean a little towards the tunnel, and the Hensen cells with them
  if(v<118.5){
    const i=round3((v-82)/13),f=v-82-13*i,lo=Q-23;   // three outer hair cells, each cupped by its Deiters cell
    const a=lo>4.2?abs(f):hyp(f,4.2-lo);
    if(a<4.2&&Q>23){gLab='Outer hair cell';oE+=0.5+(rl-Q<4.5?0.22:0)+0.14*sstep(3.5,4.2,a);oH+=0.06+nucl(f,lo-6.6,3.2,3.3,1,0,px,1.8,0.25);return}
    if(Q<20||lo<7&&a<6.2){gLab='Deiters cell';const q=v-82-13*i;oE+=0.27+0.14*line(6.5-abs(q),0.35,px);oH+=0.03+nucl(q-0.8*(h2(i,sd,692)-0.5),Q-10-2*(h2(i,sd,693)-0.5),3.2,3.6,1,0,px,1.5,0.4);return}
    const g=(Q-20)/(rl-22);   // the phalangeal process of each Deiters cell climbs past the row behind it to the reticular lamina
    if(abs(v-82-13*i-6.5+(f<0?13:0)-1.1*sin(g*3))<0.95){gLab='Deiters cell · phalangeal process';oE+=0.55;oH+=0.02;return}
    gLab=v>115?'Outer tunnel':'Space of Nuel';oE+=0.03;return}
  if(u<mn(192,bm-34)){ // tall, pale, and in man often holding droplets of lipid
    const q=cochRow(v-118.5,11.5,694),i=crI,m=nucl(q,Q-H*(0.6+0.12*(h2(i,sd,695)-0.5)),3.4,4.3,1,0,px,1.5,0.45);gLab='Hensen cell';
    oE+=0.2+0.15*line(5.6-abs(q),0.35,px)+0.2*line(H-Q,0.7,px);oH+=0.02+m;
    if(px<2&&m<0.05&&Q>H*0.25){voro(u,Q,5.4,0.9,696);if(h2(vI,vJ,697)<0.22&&vF<1.7){oE*=0.3;oH*=0.3;gLab='Hensen cell · lipid'}}
    return}
  if(bm<330&&Q<6.2&&u>bm-52){gLab='Boettcher cell';oE+=0.4;oH+=0.08+nucl(cochRow(u,8,698),Q-3.1,2.5,2,1,0,px,1.7,0.2);return}
  const q=cochRow(u,10.8,699);gLab='Claudius cell';oE+=0.25+0.15*line(5.3-abs(q),0.35,px)+0.15*line(H-Q,0.6,px);oH+=0.03+(u-q<bm-1?nucl(q,Q-(bm<330&&u>bm-52?9.6:H*0.5),3.2,2.9,1,0,px,1.5,0.4):0)
}
