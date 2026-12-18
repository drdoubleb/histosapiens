// One mesothelial row on a thin collagenous bed. s follows the surface,
// g runs into the tissue from the free face (both in µm). Offset the two
// rows so their nuclei do not mirror each other across the fluid film.
function pleuralLeaf(s,g,px,outer,shift){
  gLab=outer?'Parietal pleura':'Visceral pleura';
  if(px>=35){oE+=0.61;oH+=0.04;return}
  s+=shift;
  if(g>=3){fibroL(s,g,px,0.63);return}
  if(px<4)gLab='Mesothelium';
  let H=0.23;
  if(px<4){
    const i=floor(s/24),u=s-(i+0.5)*24-8*(h2(i,17,410)-0.5);
    H=mix(H,nucl(u,g-1.5,4.4,1.04,1,0,px,1.9,0.17),det(px,1,4))}
  oE+=0.39;oH+=H;
}

// At the outside of a curve grid, an unmeasured point carries +band.
// Interpolating from a negative distance to this sentinel used to draw
// a second, fine fissure about 1.5 mm from the real one. Check the
// nearest corner only after a candidate has passed the distance test.
function fissureNear(c,x,y){
  const i=floor((x-c.x0)/c.h+0.5),j=floor((y-c.y0)/c.h+0.5);
  return abs(c.n[j*c.nx+i])<c.band-c.h;
}

// Follow the muscle fibres up the dome to their insertion on the central
// tendon. Vary that limit across the bundles. Continue the coordinates
// past both round ends so the muscle does not fan out over either cap.
function addDiaphragm(pts,sag,cava){
  const p=crSpline(pts,false,1.2),n=p.length;
  const extend=(i,j)=>{
    const x=p[i]-p[j],y=p[i+1]-p[j+1],k=3/hyp(x,y);
    return [p[i]+k*x,p[i+1]+k*y]};
  const axis=mkCurve([...extend(0,2),...p,...extend(n-2,n-4)],3.5,0.45);
  // The central tendon blends into the adventitia of the cava on either
  // side of the caval opening. Keep the vein itself in front of the tendon.
  add('Diaphragm',ST(pts,2,2),cava?1.35:0,(x,y,px,d)=>{
    let cuff=0;
    if(cava&&x> -29000&&x<0){
      const r=1.35,h=mx(0,mn(r,r-sdf(cava.sh,x/1000,y/1000)+cava.w/1000));
      cuff=r-sqrt(r*r-h*h)}
    if(d>=cuff)return false;
    curveAt(axis,x/1000,y/1000);
    const s=cvS*1000,g=cvN*1000/(1+0.5*cuff),b=sag?abs(x+40000)-16000:abs(x)-48000;
    if(b<2800*(vnoise(s/3300,g/370,307)-0.5)){
      gLab='Central tendon';fibroL(s,g,px,0.77)}
    else muscle(s,g,px,1,0)});
}

// End both bones against the same oblique plane. Measure cortex from
// the joint face as well, so the disc never opens directly onto marrow.
function addSternalBone(name,sh,side){
  add(name,sh,0,(x,y,px,d)=>{
    const z=side*((y-362000)*0.945-(x+53500)*0.327)/1000;
    if(z<0)return false;
    if(z<0.75){
      gOrg='Manubriosternal joint';gLab='Fibrocartilage';meniscusT(x,y,px,9);return}
    bone(x,y,px,mn(-d,z-0.75+0.07),0.8,0.9,1,sh)});
}

// The lateral wall from ribs 3 to 10. Both sides share one set of grids.
// The rib outlines, already in front of this sheet, cut it into slips.
function addIntercostals(ribs){
  const pair=(name,sh,ext,fn,extra)=>{for(const q of [sh,mirS(sh)])NEW(add(name,q,ext,fn,extra))};
  // One representative bundle under rib 5. From above: vein, artery,
  // then a nerve cut across with three fascicles in its epineurium.
  pair('Intercostal vein',EL(145.55,444.15,0.79,0.47,0,0.7,true),0.1,vessel,{art:false,w:100,xs:true});
  pair('Intercostal artery',EL(145.55,445.58,0.49,0.49,0,0.7,true),0.16,vessel,{art:true,w:160,xs:true});
  for(const [x,y,a,b] of [[145.3,446.88,0.22,0.2],[145.78,446.88,0.19,0.2],[145.55,447.22,0.22,0.16]])
    pair('Intercostal nerve',mkShape(ellP(x,y,a,b,0),0.2,0.035),0,footNerve);
  pair('Intercostal nerve',EL(145.55,447,0.68,0.53,0,0.6),0,(x,y,px)=>{gLab='Epineurium';epiF(x,y,px)});
  const p=ribs.slice(2),axis=mkCurve(crSpline(p,false,1.2),5.5,0.8);
  pair('Intercostal muscles',ST(p,3.4,1),0,(x,y,px,d)=>{
    const Y=y/1000;
    curveAt(axis,abs(x)/1000,Y);
    // The plane between the internal and innermost layers widens
    // around the bundle. The two deep layers share a fibre direction.
    const n=cvN,z=(Y-445.38)/2.75,w=0.085+1.04*sqrt(mx(0,1-z*z));
    if(abs(n+1.45)<w-0.08&&w>0.1){
      gLab='Loose connective tissue';fibro(x,y,px,0.35,403);return}
    if(abs(n+1.45)<w||abs(n-0.72)<0.055||d>-0.045){
      gLab='Intermuscular fascia';fibroL(cvS*1000,n*1000,px,0.63);return}
    const outer=n>0.72;
    gOrg=outer?'External intercostal muscle':n<-1.45?'Innermost intercostal muscle':'Internal intercostal muscle';
    muscle(x,n<-1.45?y+17000:y,px,(x>0)===outer?0.28:-0.28,0.96)});
}
