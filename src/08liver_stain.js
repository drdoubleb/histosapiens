// ===== the liver in special stains and immunostains =====
// oMarker carries the reaction of the stain that is on, whatever its color. hepStain counts from 1 in the order of HEPS (08liver.js):
// 1 Masson trichrome, 2 reticulin, 3 Prussian blue, 4 PAS after diastase, 5 rhodanine, 6 CK7, 7 HBsAg, 8 glutamine synthetase, 9 CD34,
// 10 glypican-3, 11 arginase-1, 12 LFABP, 13 albumin RNA, 14 C-reactive protein, 15 serum amyloid A, 16 beta-catenin.
// Collagen that has just been drawn. m: its share of the pixel.
function hepCollagen(m){
  if(!hepStain)return;
  oMarker=hepStain===1?m:hepStain===2?m*mn(0.80,0.34+0.75*mx(0,oE-0.60)+0.16*secDetail*speck(gX/2.1,gY/2.4)):hepStain===4?0.09*m:0
}
// The wall of an arteriole, s um from its middle
function hepMuscle(s){
  oMarker=hepStain===1?0.22*sstep(12.5,14.5,s):hepStain===2?0.16:hepStain===4?0.16*sstep(9.5,8,s):hepStain===9?0.95*bandC(s,5.6,8.4,gP+0.3):0
}
// The wall of a small vein. g: um outside its outline, 3 um outside the lumen
function hepVenous(g){
  hepCollagen(g>-3?0.8:0);
  if(hepStain===9)oMarker=0.95*bandC(g,-3.3,-0.5,gP+0.3)
}
// The lining of a duct or ductule
function hepBiliary(m){oMarker=hepStain===6?m*(0.92+0.10*speck(gX/3,gY/3)):hepStain===4?0.06*m:hepStain===13?0.05*m:hepStain===16?0.42*m:0}
// Beta-catenin lies along the borders between hepatocytes and is faint in the cytoplasm. b: um to the next cell, d: um from the sinusoid. hot: it has
// entered the nucleus and fills the cell.
function catCell(px,b,d,hot,grain){
  const e=line(b,0.55,px+0.25)*sstep(0.2,1.4,d);
  return hot?mx(0.46+grain+0.50*(px<6?hepNuc:0.12),0.75*e):mix(0.085,mx((0.045+0.3*grain)*(1-hepNuc),0.66*e*(1-0.8*hepNuc)),det(px,2,9))
}
function catMean(){return 0.085}
// Hepatocytes and sinusoids. The arguments are what sickLiver has found: depth in the plate, open: share of lumen, v: um from the wall of the
// vein, T: um outside the normal tract, gap: um outside the tract as it is, cell: the slot of the hepatocyte, hb: um to its neighbor.
function sickStain(x,y,px,depth,open,z,zone,v,T,gap,w,cell,hb,hn,cells,dead){
  const s=hepStain,C=livPlates,i=cell>=0?C[cell]:floor(x/20),j=cell>=0?C[cell+1]:floor(y/20),q=h2(i,j,8701),q2=h2(i,j,8702),solid=1-open,
    grain=secDetail?0.10*secDetail*speck(x/1.7,y/1.8):0,X=cell>=0?C[cell+3]:x,Y=cell>=0?C[cell+4]:y,nuc=mn(1,hn),f=det(px,1.6,5);
  if(s===1){oMarker=mx(hepMesh*1.05,0.10*line(abs(depth),0.3,px+0.2)*det(px,0.6,2))*w+(1-w)*(hepKind==='mash'?0.24*sstep(215,25,v):0.012);hepMesh=0;return}
  if(s===2){
    // Fibers in the space of Disse outline every plate. They stay behind where the cells have died.
    const far=0.066,t=det(px,4,8);let m=0;
    if(t&&abs(depth)<2.6+px){
      // Distance from the wall in um. The depth of a plate changes more slowly than that where a channel ends.
      const u=livDepth(x+0.7,y)-livDepth(x-0.7,y),v=livDepth(x,y+0.7)-livDepth(x,y-0.7),g=mx(0.45,hyp(u,v)/1.4),n=vnoise(x/7,y/6.4,8703);
      m=line(abs(livDepth(x,y)/g-0.1),0.24+0.26*n,px+0.1)*(0.62+0.5*n)}
    oMarker=mix(far,m,t)*w+(1-w)*far;return}
  if(s===3)return;   // hepIron has marked its granules
  if(s===4){if(hepKind!=='a1at')oMarker=0;oMarker=mx(oMarker,0.05*solid);return}
  if(s===5){
    const load=hepKind==='pbc'||hepKind==='psc'?sstep(46,6,gap)*(q<0.62?1:0.15):0;let m=0.20*load;
    if(load&&px<2.6){voro(x,y,1.75,0.85,8704);m=mix(m,h2(vI,vJ,8705)<0.42*load?aa(0.48+0.34*h2(vI,vJ,8706)-vF,px+0.1):0,det(px,0.6,2.6))}
    oMarker=m*solid*(1-nuc);return}
  let m=0;
  if(s===6){
    // Hepatocytes beside the tract take on CK7 in longstanding cholestasis
    const k=hepKind==='pbc'||hepKind==='psc'?1:hepKind==='ecca'?0.35:0,p=k*sstep(74,12,gap);
    m=q<0.85*p?(0.30+0.55*q2)*(1+grain)+0.25*line(hb,0.7,px+0.3)*f:0;m*=1-0.8*nuc}
  else if(s===7){
    if(hepKind==='hepatitis-b'){const g=(cell>=0?hepGlass(cell):0);
      m=g?(0.16+(0.45+0.55*q2)*glassBody(x,y,px,hb-0.3,depth-0.3)+grain)*(1-0.9*nuc):q<0.20?0.05+0.10*q2+0.45*line(mn(hb,depth-0.5),0.8,px+0.3)*f:0.012}}
  else if(s===8){
    // One to three rows of hepatocytes around each central vein
    const V=cell>=0?hepVein(X,Y):v;
    m=(V<34+22*q?0.86:0)*(1+0.5*grain+0.10*(q2-0.5));if(!m)m=0.012;m*=1-0.25*nuc}
  else if(s===9){m=0.55*sstep(26,4,gap)*line(abs(depth-0.2),0.5,px+0.2)}
  else if(s===11){m=(0.70+0.20*zone+0.16*(q-0.5)+grain)+0.18*nuc}
  else if(s===12){m=(0.60+0.18*zone+0.22*(q-0.5)+grain)*(1-0.25*nuc)}
  else if(s===13)m=albuminDots(x,y,px,0.80+0.2*(q-0.5),nuc);
  else if(s===14)m=0.02+0.04*q;
  else if(s===16){const n=hepNuc;hepNuc=nuc;m=catCell(px,hb,depth,false,grain);hepNuc=n}
  if(dead)m*=s===11||s===12?0.35:0.3;
  if(px>2.9&&hepLumen(s)){oMarker=stainOpen(m*w+(1-w)*1.36*hepMean(s,zone,v,gap),open);return}
  if(s!==9)m*=solid;
  oMarker=m*w+(1-w)*hepMean(s,zone,v,gap)
}
function hepVein(x,y){voro3(x,y,1150,0.55,63);return vF-36.2-26*h2(vI,vJ,64)}
function hepMean(s,zone,v,gap){return s===1?(hepKind==='mash'?0.24*sstep(215,25,v):0.012):s===2?0.066:s===4?(hepKind==='a1at'?0.03+0.055*sstep(0.40,0.95,zone):0.05):s===8?0.72*sstep(62,36,v)+0.01:s===11?0.56+0.16*zone:s===12?0.48+0.14*zone:s===13?0.42:s===16?catMean():s===6&&(hepKind==='pbc'||hepKind==='psc')?0.40*sstep(74,12,gap):s===7&&hepKind==='hepatitis-b'?0.02+0.33*glassShare(gX,gY):s===14?0.03:0.006}
// ----- the bile ducts and vessels that run through the liver -----
// They are organs of their own, drawn as elsewhere in the body. What each part takes up follows from its name: the shares of collagen, biliary
// epithelium and endothelium in it.
const HEPPARTS=new Map([
  ['Adventitia',[0.92,0,0]],['Dense connective tissue',[0.95,0,0]],['Interstitial connective tissue',[0.80,0,0]],['Serosa',[0.75,0,0]],
  ['Lamina propria',[0.55,0,0]],['Mucosa',[0.40,0.34,0]],['Smooth muscle',[0.14,0,0]],['Muscularis propria',[0.12,0,0]],
  ['Columnar epithelium',[0,0.94,0]],['Cuboidal epithelium',[0,0.94,0]],['Tall columnar epithelium',[0,0.94,0]],
  ['Peribiliary gland',[0,0.90,0]],['Peribiliary glands',[0.35,0.45,0]],['Gallbladder neck gland',[0,0.90,0]],
  ['Tunica intima',[0.60,0,0]],['Tunica media',[0.40,0,0]],['Longitudinal smooth muscle',[0.10,0,0]],['Endothelium',[0,0,0.92]],
  ['Vasa vasorum',[0,0,0]]]);
const hepKinds=new Map();
function hepKin(n){ // 1 for a bile duct or the gallbladder, 2 for a vein of the liver, 3 for an artery, 0 for anything else
  let k=hepKinds.get(n);
  if(k===undefined){
    const has=q=>n.toLowerCase().includes(q);
    k=has('bile duct')||has('hepatic duct')||has('sectoral duct')||has('cystic duct')||has('gallbladder')?1:has('hepatic vein')||has('portal vein')||n==='Inferior vena cava'?2:has('hepatic artery')?3:0;
    hepKinds.set(n,k)}
  return k
}
function hepAround(){
  const k=hepKin(gOrg),p=k?HEPPARTS.get(gLab):null;if(!p)return;
  if(hepStain===9){oMarker=gLab==='Vasa vasorum'?0.95*bandC(ringG,-1.4,1.2,gP+0.3):p[2];return}
  hepCollagen(k===3&&gLab==='Tunica media'?0.12:p[0]);
  // Clear in a lumen, weaker in cells that are full of mucus
  if(p[1]&&(hepStain===6||!p[0])){const t=oE+oH;hepBiliary(p[1]*sstep(0.05,0.11,t)*(0.60+0.40*sstep(0.20,0.50,t)))}
}
// RNA in situ hybridization: dots that run together where there are many
function albuminDots(x,y,px,p,nuc){
  const w=det(px,0.5,2.2);let m=0;
  if(w){voro(x,y,1.35,0.9,8711);m=h2(vI,vJ,8712)<p?aa(0.50+0.34*h2(vI,vJ,8713)-vF,px+0.12):0;m*=1-0.55*nuc}
  return mix(0.62*p,m,w)
}
// The colors of the stains that are not immunostains
function livColor(){
  const m=mn(1.15,oMarker),h=oH,e=oE,r=oR,Y=oY;
  if(hepStain===1){
    // Collagen blue, cytoplasm and muscle red, nuclei dark, red cells orange-red
    const k=mn(1,m),c=k*mn(1.7,0.30+e),t=(1-k)*e;
    cR=250*exp(-(1.04*c+0.10*t+0.95*h+0.06*r+0.1*Y));
    cG=248*exp(-(0.58*c+1.12*t+0.98*h+1.02*r+0.4*Y));
    cB=250*exp(-(0.20*c+0.76*t+0.44*h+1.05*r+0.8*Y));return}
  if(hepStain===3){
    // Iron bright blue on a pale ground, nuclei red
    cR=250*exp(-(2.35*m+0.025*e+0.16*h+0.05*r+0.15*Y));
    cG=248*exp(-(0.80*m+0.175*e+0.80*h+0.30*r+0.45*Y));
    cB=250*exp(-(0.24*m+0.105*e+0.44*h+0.26*r+0.9*Y));return}
  if(hepStain===4){
    // Magenta on a pale ground, nuclei blue
    cR=250*exp(-(0.26*m+0.040*e+0.62*h+0.08*r+0.1*Y));
    cG=248*exp(-(1.50*m+0.120*e+0.52*h+0.34*r+0.35*Y));
    cB=250*exp(-(0.62*m+0.050*e+0.15*h+0.30*r+0.7*Y));return}
  // Copper orange-red, nuclei pale blue
  cR=250*exp(-(0.13*m+0.030*e+0.50*h+0.05*r+0.1*Y));
  cG=248*exp(-(1.10*m+0.062*e+0.38*h+0.22*r+0.35*Y));
  cB=250*exp(-(1.75*m+0.085*e+0.12*h+0.30*r+0.8*Y))
}
