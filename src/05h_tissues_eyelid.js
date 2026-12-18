// ===== the eyelids and conjunctiva, in front of the eye and drawn, like it, in projection =====
// The organ's outline is the space in front of the eye that is open to the air: between the lids, and in front of them, in the cleft between the lids
// and the side of the nose. d is distance from that space (mm). Everything else is placed in the eye's own polar coordinates: th, the angle from
// straight ahead (negative upward), and b, mm outside the surface of the globe.
const ELU=-0.36,ELL=0.5,ELFU=-1.05,ELFL=0.95;   // the angles of the upper and lower lid margins, and of the two fornices
function elRs(a){a=abs(a);return 12+(a<0.72?1.3*Math.pow(cos(a/0.72*PI/2),2):0)}   // the surface of the globe: mm from its centre (as in the eye's own outline)
function elT(th){return th<0?2.2+0.8*sstep(-0.36,-0.9,th):2+0.7*sstep(0.5,0.9,th)}   // the thickness of a lid, mm
function sebAcinus(x,y,px,din){ // a sebaceous acinus, din um inside its edge: flat dark cells at the rim, cells that swell and fill with lipid within
  if(din<9){oE+=0.5;oH+=0.12;cellsN(x,y,px,7,0.8,2.3,1.9,0.2,236);return}
  voroB(x,y,25,0.85,237);const rp=sstep(9,50,din);
  oE+=mix(0.3,0.11,rp)+0.07*vnoise(x/2.6,y/2.6,238)+0.3*line(vB,0.5,px)*det(px,1,5);oH+=0.02+nucl(vDx,vDy,2.5,2.5,1,0,px,1.7,0.25);
}
function conjEpi(q,dep,te,px,gob){ // conjunctival epithelium, te um tall: columnar cells with goblet cells among them, on a row of small basal cells
  gLab='Conjunctival epithelium';
  if(dep>te-7){oE+=0.5;oH+=0.2+mix(0.3,nucl(dep-(te-3.5),q-6*Math.round(q/6),2.4,2,1,0,px,1.9,0.3),det(px,1.2,4));return}
  colEpi(q,dep,te-7,px,6.2,gob,77,0.5);
}
function elOrb(x,y,px,din){ // the orbicularis oculi, din mm inside its layer: small bundles of striated muscle that run round the eye, cut across here, in loose connective tissue
  gOrg='Eyelid';
  if(px<60){voroB(x,y,250,0.8,719);
    if(din>0.07&&vB>26&&h2(vI,vJ,720)<0.82){muscleX(x,y,px);gOrg='Eyelid';if(gLab!=='Perimysium')gLab='Orbicularis oculi';return}
    gLab='Loose connective tissue';fibro(x,y,px,0.42,721);cellsN(x,y,px,16,0.3,2.3,1.9,0.2,722);return}
  gLab='Orbicularis oculi';oE+=0.6;oH+=0.048;   // (from far off: the mean of its bundles and of the tissue between them)
}
// Turn the lid epidermis down each side of a lash, keeping the cell rows
// continuous. z measures outwards from the canal, dep inwards from the skin.
function lashRim(x,y,px,dep,o,th,af,rf,r0,up){
  const z=abs(rf)-r0-15,h=65-hyp(65-z,mx(0,65-dep));
  gOrg='Eyelid';
  if(h<0){gLab='Follicular canal';return}
  // Project the arc of the bend onto the lid surface for skin(). Measure
  // along the middle of the epithelium and use the real dermis beneath it.
  const q=65-38*atan2(65-z,mx(0,65-dep))-mx(0,dep-65),u=(rf>0?1:-1)*(z-q)/1000;
  const X=x/1000+u*cos(th),Y=y/1000-u*sin(th);
  if(h<skinProfile(sarc(o.sh,X,Y)*1000,Y,0,true,px,h)){skin(x,y,px,h,X,Y,0,o.sh,600,true);gOrg='Eyelid'}
  else{gLab='Papillary dermis';fibro(x,y,px,0.46,219)}
  // The last few cell rows pass into the root sheath and its connective
  // tissue coat (40 + 9 um). The deeper follicle is unchanged.
  if(dep>77&&z<49){
    const H=oH,E=oE,Y0=oY,t=sstep(77,111,dep),lab=gLab;
    oH=oE=oY=0;follicleU(x,y,px,af,rf,dep,77,up?1500:1250,r0,true,0);
    oH=mix(H,oH,t);oE=mix(E,oE,t);oY=mix(Y0,oY,t);if(t<0.5)gLab=lab}
}
function eyelid(x,y,px,d,o){
  const X=x/1000,Y=y/1000,lx=X-o.cx,ly=Y-o.cy,ax=-lx;if(ax<2.5&&d>=0)return false;
  const r=hyp(lx,ly),th=atan2(ly,ax),rs=elRs(th),b=r-rs,up=th<0,sg=up?-1:1,tm=up?ELU:ELL,a=(th-tm)*sg*(rs+1.3);   // b: mm outside the globe; a: mm into the lid from its margin, along it
  // The eyelashes: two to each lid in this plane. Each follicle opens at the front of the margin and runs up inside the lid, between the muscle and the
  // tarsal plate, with a sebaceous gland (of Zeis) beside it; the lash stands out from the margin into the air, curving away from the eye.
  if(px<56&&a<2.2&&a>-2.3&&b>0.9&&b<3.4){const lo0=up?2.5:2.3;
    for(let i=0;i<2;i++){const b0=lo0-(i?0.86:0.42),ph=i?-0.02:0.07,c=cos(ph),sn=sin(ph),af=(a*c+(b-b0)*sn)*1000,rf=((b-b0)*c-a*sn)*1000,r0=(up?34:30)-(i?3:0),Lo=up?2000:1500;
      // The rounded margin lies 25 to 90 um beyond af=0. Carry the straight
      // shaft through the whole opening and taper only the curved, free end.
      if(af>-Lo&&d<(px<12?0.111:0.077)){
        const t=mn(0,af),dr=abs(rf-0.00009*t*t);
        if(dr<r0+80){
          const radius=r0*sqrt(1+t/Lo),w=d<0?line(dr,radius,px)*detL(px,16,56):+(dr<radius);
          if(w){gOrg='Eyelid';gLab='Eyelash';oE+=0.5*w;oY+=0.5*w;oH+=w*(0.05+0.15*line(dr,radius*0.14,px));return}
          if(d>=0&&px<12)return lashRim(x,y,px,d*1000,o,th,af,rf,r0,up)}}
      if(d>=0&&follicleU(x,y,px,af,rf,d*1000,77,up?1500:1250,r0,true,sstep(36,56,px))===1){
        gOrg='Eyelid';gLab=gLab==='Hair shaft'?'Eyelash':gLab==='Sebaceous gland'||gLab==='Sebaceous duct'?'Gland of Zeis':gLab==='Hair follicle'?'Eyelash follicle':gLab;return}}}
  if(d<0){gOrg='Eye';gLab='Palpebral fissure';oK+=0.0035;oH+=0.008;return}   // (open to the air: the tint of the bare glass)
  if(b<0)return false;
  const aF=((up?ELFU:ELFL)-tm)*sg*13.3,aT=up?6.8:4,lo=0.3+elT(th);   // aF, aT: where the fornix lies, and how tall the tarsal plate is; lo: the lid's outer surface
  // The main duct runs through the skin of the margin and flares at
  // its orifice. Measure that flare from the actual rounded surface.
  if(px<60&&a>-0.1&&a<0.15&&abs(b-1)<0.07){
    const w=abs(b-1)*1000-24*sstep(0.09,0,d);
    if(w<46){gOrg='Eyelid';meibDuct(x,y,px,w<26);return}}
  if(a<0){if(b<0.6){gOrg='Eye';gLab='Palpebral fissure';oK+=0.0035;oH+=0.008;return}}
  if(a<0||b>lo||a>aF+0.4){ // in front of the cleft: the skin of the side of the nose, and under it the orbicularis, as in the lids
    if(d<0.55){skin(x,y,px,d*1000,X,Y,0,o.sh,600);return}
    if(d<1.3){elOrb(x,y,px,mn(1.3-d,d-0.55));return}
    return false}
  gOrg='Eyelid';
  // the conjunctival sac, from the lid margin to the fornix, and the conjunctiva that lines it: on the lid, round the fornix, and back over the sclera to the limbus
  const bc=0.2*sstep(0.62,0.78,abs(th)),qs=mx(bc-b,b-0.3),ds=a<=aF-0.03?qs:hyp(a-aF+0.03,mx(0,qs+0.03))-0.03;   // bc: the thickness of the conjunctiva on the globe; ds: mm outside the sac
  if(b<0.5||ds<0.2){
    if(ds<0){gOrg='Conjunctiva';if(px>150){gLab='Lamina propria';oE+=0.36;oH+=0.06;return}gLab='Conjunctival sac';oE+=0.012;return}   // (from far off the sac, thinner than a pixel, is left out)
    if(a<=aF?b<bc||ds<0.19:ds<0.19){gOrg='Conjunctiva';const q=a>aF-0.03&&b>bc&&b<0.3?(aF+0.3-b)*1000:a*1000+(b<bc?5e4:0);   // (um along the sac's wall: on the lid, across its end, on the globe)   // (past the fornix: only the rounded end of the sac's own wall)
      if(ds<0.036&&a>0.12){conjEpi(q,ds*1000,36,px,a>aF-2.5?0.3:0.14);gLab=gLab==='Goblet cell'?gLab:b<bc?'Bulbar conjunctiva · epithelium':a>aF-1?'Fornix · epithelium':'Palpebral conjunctiva · epithelium';return}
      if(a>0.12||b<bc){gLab=b<bc?'Bulbar conjunctiva · stroma':'Lamina propria';
        if(px<8){voro(x,y,62,0.9,711);if(h2(vI,vJ,712)<0.35&&vF<5.6){gLab='Capillary';if(vF>4.1){oE+=0.3;oH+=0.5}else{oE+=0.07;oR+=rbcM(x,y,px,713,0.8)*1.4}return}}
        fibro(x,y,px,0.36,714);cellsN(x,y,px,12,0.4,2.2,1.9,0.2,715);return}
      gOrg='Eyelid'}
    if(a>aF&&b<0.49)return false}   // (round the end of the sac, down to the sclera: the fat of the orbit)
  const A=a*1000,C=(b-1)*1000,dS=d*1000;   // um into the lid; um in front of the middle of the tarsal plate; um below the skin
  if(a<0.07&&b<1.08){gLab='Lid margin · epithelium';const k=esoK;esoK=0.2;if(!squamous(C,A,px)){oE+=0.5;oH+=0.3}esoK=k;gLab='Lid margin · epithelium';return}   // behind the openings of the glands the margin is lined like the conjunctiva, not like skin
  if(dS<520&&b>1.08+0.24*sstep(0.07,0.17,a)){skin(x,y,px,dS,X,Y,0,o.sh,600,true);gOrg='Eyelid';return}
  // the tarsal plate, and in it a Meibomian gland cut along its length: a central duct that opens at the margin, with sebaceous acini on short ducts down both sides of it
  const tt=sstep(aT,aT-1.5,a);
  if(a<aT&&abs(C)<500*tt){
    if(px<60){const last=floor((aT*1000-1400)/260);
      const k=mx(0,mn(last,Math.round((A-300)/260))),sd=k*2+(C>0?1:0)+(up?0:400),Ak=300+k*260+70*(h2(sd,1,718)-0.5),Ck=(C>0?1:-1)*(170+30*h2(sd,2,718)),q=hyp((A-Ak)/122,(C-Ck)/104);
      // The collecting duct ends blindly above the last pair of acini.
      // The side branches open through both the duct wall and the acinar rim.
      if(abs(C)<46){const w=hyp(C,mx(0,A-(400+260*last)));
        if(w<46){meibDuct(x,y,px,w<26||abs(A-Ak)<9);return}}
      if(abs(A-Ak)<9&&abs(C)<abs(Ck)-84){meibDuct(x,y,px,true);return}
      if(q<1){gLab='Meibomian gland';if(px>=12){oE+=SGE;oH+=SGH;return}sebAcinus(x,y,px,(1-q)*104);return}
      if(abs(A-Ak)<22&&abs(C)<abs(Ck)){meibDuct(x,y,px,false);return}}
    gLab='Tarsal plate';if(px>=60){oE+=0.59;oH+=0.061;return}   // (from far off: the mean of the plate and of the gland in it)
    fibroL(A,C+2000,px,0.84);return}
  const tp=sstep(aF-0.05,aF-1.4,a);   // (what lies above the tarsal plate thins away to nothing just short of the fornix)
  if(a>aT-1.5&&b<0.5+0.95*tp){ // (from where the plate begins to narrow: they run down on to both faces of its tapering upper border, each starting from a point)
    // above the tarsal plate: the smooth muscle that holds the lid up (in the lower lid, its retractors), and in the upper lid the aponeurosis of the levator in front of it
    if(up&&b>0.5+0.6*tp){gLab='Levator aponeurosis';fibroL(A,C+2000,px,0.8);return}
    if(up){gLab="Müller's muscle";smusL(A,C,px);return}
    gLab='Lower lid retractors';fibroL(A,C+2000,px,0.7);return}
  if(a>aT-1.5&&b>0.5+0.95*tp&&d>1.5)return false;   // (above them, all the way: the fat of the orbit)
  if(d>0.55&&d<1.5&&b>1.6&&a>0.25){elOrb(x,y,px,mn(mn(1.5-d,d-0.55),b-1.6));if(a<1.1&&gLab==='Orbicularis oculi')gLab='Orbicularis oculi (muscle of Riolan)';return}
  if(b>1.5&&d>1.5)return false;   // (above the reach of the skin and its muscle: the fat of the orbit)
  gLab='Loose connective tissue';fibro(x,y,px,0.42,721);cellsN(x,y,px,16,0.3,2.3,1.9,0.2,722);
}
function meibDuct(x,y,px,lumen){
  gLab='Meibomian duct';
  if(lumen){oE+=0.1+0.1*vnoise(x/6,y/6,716);return}
  oE+=0.5;oH+=0.12;cellsN(x,y,px,6.5,0.85,2.3,1.9,0.25,717);
}
function lacrimal(x,y,px,d,o){parotid(x,y,px,d,o);if(gLab==='Striated duct')gLab='Duct';else if(gLab==='Serous acini')gLab='Serous acini (lacrimal)'}
