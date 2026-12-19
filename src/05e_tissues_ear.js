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
const COS=[[1,3.2775,0.95,0.90],[-1,2.95,1.55,0.95],[1,2.3,2.45,0.82],[-1,1.9,3.0,0.72],[1,1.25,3.65,0.6]];   // side of the axis, mm from it, mm up it, radius of the canal
function cochlea(x,y,px,d,o){
  const X=o.s*x/1000-o.bx,Y=y/1000-o.by,q=X*o.ax+Y*o.ay,p=-X*o.ay+Y*o.ax;   // q: mm up the axis of the modiolus from its base; p: mm to one side of it
  let ps=0,qs=0,r=0,best=1e9;
  for(let i=0;i<COS.length;i++){const c=COS[i],u=p*c[0]-c[1],v=q-c[2],dd=hyp(u,v)-c[3];if(dd<best){best=dd;ps=u;qs=v;r=c[3]}}
  gOrg='Cochlea';
  if(best<0){cochDuct(x,y,px,ps*1000,qs*1000,r*1000);return}
  if(best<0.011&&!(ps<-r&&abs(qs)<0.046)){gLab='Endosteum';oE+=0.72;oH+=0.1;return}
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
    if(a>=0&&a<0.14&&abs(v)<0.046){
      if(abs(v)<0.014){axons(a*1000,v*1000,px);gLab='Radial nerve fibres'}
      else{gLab='Osseous spiral lamina';oE+=0.82;oH+=0.05}
      return}
    const b=root-0.48-core;
    if(a>0.48&&b>0.05&&a-0.48<b+0.1){
      const f=(a-0.48)/b,h=v+0.04+0.3*f;
      if(abs(h)<0.075*(1-0.35*f)){axons(a*1000,h*1000,px);gLab='Cochlear nerve';return}}}
  if(q>-0.6&&q<4.05&&abs(p)<core){axons(q*1000,p*1000,px);gLab='Cochlear nerve';return}
  return false;   // (the bone of the modiolus and of the otic capsule is the temporal bone's)
}
function cochDuct(x,y,px,P,Q,r){ // one cut of the cochlear canal (um): P towards the outer wall, Q towards the apex
  const w=r-hyp(P,Q),pl=-0.15*r;   // w: um in from the bony wall; pl: where the osseous spiral lamina ends and the basilar membrane begins
  const lw=r*(0.07+0.17*exp(-(Q/(0.3*r))*(Q/(0.3*r))))*sstep(0,0.3*r,P);
  if(w<lw){ // spiral ligament, with the stria vascularis on its face in the cochlear duct
    if(Q>0.1*r&&Q<0.6*r&&lw-w<34){gLab='Stria vascularis';oE+=0.55;oH+=0.12;
      if(px<6){voro(x,y,38,0.9,651);if(h2(vI,vJ,658)<0.35&&vF<4.5){gLab='Capillary of the stria';oR+=1.2*redFree(vDx,vDy,px,3.64,hi(vI,vJ,659));return}}
      cellsN(x,y,px,7.5,0.8,2.3,1.9,0.2,652);return}
    gLab='Spiral ligament';fibro(x,y,px,0.36,653);cellsN(x,y,px,17,0.3,2.2,1.9,0.2,654);return}
  if(P<pl){const tl=mix(18,46,sstep(pl,-r,P));
    if(abs(Q)<tl){gLab='Osseous spiral lamina';if(abs(Q)<tl*0.3){axons(-P-r,Q,px);gLab='Radial nerve fibres'}else{oE+=0.82;oH+=0.05}return}
    const lh=90*sstep(-0.52*r,-0.38*r,P);
    if(Q>0&&Q<lh&&(P<-0.22*r||Q>60*sstep(-0.22*r,pl,P))){gLab='Spiral limbus';oE+=0.5;oH+=0.03;cellsN(x,y,px,12,0.4,2.2,1.9,0.2,659);return}}
  else if(px<3){if(Q>-10&&Q<=0.5){gLab='Basilar membrane';oE+=0.72;oH+=0.04;return}}
  else{const cb=line(Q+4.75,5.25,px);if(cb>0){oE+=0.72*cb;if(cb>0.5){gLab='Basilar membrane';return}}}   // (from far off, a thin line: as much of each pixel as it covers)
  const u=P-pl;
  if(Q>0&&Q<70&&u>-45&&corti(x,y,px,u,Q))return;
  // tectorial membrane: from the lip of the limbus out over the hair cells
  // Only the outer hair cell bundles reach its underside; the inner bundle stands free.
  if(P>-0.3*r&&u<168){const base=86-18*sstep(-18,79,u)+3*sstep(114,168,u),th=mix(28,9,sstep(-0.3*r-pl,168,u));
    if(Q>base&&Q<base+th){gLab='Tectorial membrane';oE+=0.24+0.05*sin(P*0.5)*det(px,1,4);return}}
  // vestibular (Reissner) membrane: from the limbus to the outer wall above the stria
  const ax=-0.4*r,ay=82,bx=0.76*r,by=0.62*r,L=hyp(bx-ax,by-ay),dn=((P-ax)*(by-ay)-(Q-ay)*(bx-ax))/L,tt=((P-ax)*(bx-ax)+(Q-ay)*(by-ay))/L;
  if(tt>0&&tt<L+40){const c=line(dn,2.4,px);
    if(px<1.6){if(c>0.5){gLab='Vestibular (Reissner) membrane';oE+=0.5*c;oH+=0.2*c+nucl(tt%14-7,dn,3.4,1.6,1,0,px,1.6,0.3);return}}
    else if(c>0){oE+=0.5*c;oH+=0.25*c;if(c>0.4){gLab='Vestibular (Reissner) membrane';return}}}
  if(Q<0){gLab='Scala tympani · perilymph';oE+=0.02}
  else if(dn>0&&P>ax){gLab='Cochlear duct (scala media) · endolymph';oE+=0.04}
  else{gLab='Scala vestibuli · perilymph';oE+=0.02}
}
function corti(x,y,px,u,Q){ // the organ of Corti on the basilar membrane (um): u outwards from the tip of the osseous lamina, Q up from the membrane
  const H=u<0?14+50*sstep(-45,0,u):u<112?64:u<165?mix(64,13,sstep(112,165,u)):13;
  if(Q>=64&&Q<70&&px<2&&(u>3&&u<13||u>77&&u<111)){const f=u<18?u-8:(u-76)%12-6,m=f-1.8*Math.round(f/1.8);   // the hair bundles stand on the hair cells, above the reticular lamina
    if(abs(f)<3.3&&Q<69.5-abs(f)*0.7&&line(m,0.32,px)>0.5){gLab='Stereocilia';oE+=0.6;return true}}
  if(Q>H)return false;
  gLab='Organ of Corti';
  if(px>4){oE+=0.4;oH+=0.2;return true}
  if(u<0){gLab='Inner border cell';oE+=0.3;oH+=nucl(u%11+5.5,Q-H*0.4,3.2,3.6,1,0,px,1.5,0.4);return true}
  if(u<112){
    if(abs(Q-62)<2.2){gLab='Reticular lamina';oE+=0.7;return true}
    // the tunnel, between the two rows of pillar cells that lean together over it
    const d1=((u-18)*57-(Q-3)*22)/61.1,d2=((u-72)*57+(Q-3)*32)/65.4;
    if(Q<60&&u>16&&u<74){
      if(abs(d1)<2.6&&Q>2){gLab='Inner pillar cell';oE+=0.8;return true}
      if(abs(d2)<2.6&&Q>2){gLab='Outer pillar cell';oE+=0.8;return true}
      if(d1>0&&d2<0){if(Q<11){gLab=u<45?'Inner pillar cell':'Outer pillar cell';oE+=0.4;oH+=nucl(u-(u<45?25:65),Q-6,4,3,1,0,px,1.5,0.4);return true}gLab='Tunnel of Corti';return true}}
    if(u<18){gLab='Inner hair cell';const e=hyp((u-8)/8.5,(Q-39)/22);if(e<1){oE+=0.5;oH+=nucl(u-8,Q-34,4,4.4,1,0,px,1.7,0.3)}else{gLab='Inner phalangeal cell';oE+=0.25;oH+=nucl(u-9,Q-9,3.6,3,1,0,px,1.5,0.4)}return true}
    if(u>76){const k=floor((u-76)/12),f=u-76-(k+0.5)*12;   // three outer hair cells, each on its Deiters cell
      if(abs(f)<4.6){if(Q>29){gLab='Outer hair cell';oE+=0.5;oH+=nucl(f,Q-37,3.5,4,1,0,px,1.7,0.3)}else{gLab='Deiters cell';oE+=0.27;oH+=nucl(f,Q-12,3.6,3.6,1,0,px,1.5,0.4)}return true}
      if(Q<24){gLab='Deiters cell';oE+=0.27;return true}}
    gLab='Space of Nuel';return true}
  if(u<165){gLab='Hensen cell';oE+=0.22;oH+=nucl(u%12.5-6.25,Q-H*0.5,3.6,4.2,1,0,px,1.4,0.5);return true}
  gLab='Claudius cell';oE+=0.3;oH+=nucl(u%11-5.5,Q-6.5,3.4,3,1,0,px,1.5,0.4);return true;
}
