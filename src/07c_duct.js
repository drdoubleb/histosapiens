// A sagittal teaching section through one of the paired ejaculatory ducts. The
// distal vas comes into the section behind the bladder, on the medial side of
// the seminal vesicle. Join the two lumina first, then lay down a single wall.
function ejaculatoryTract(ur,sv,pro){
  const branch=(p,r)=>mkShape(strokeP(p,r,0.16,true),0.68,0.037);
  const vas=branch([[-30.68,884.37],[-30.97,885.16],[-31.18,886.42],[-31.02,888.23],[-31.22,889.72],
    [-32.5,890.7],[-35.62,892.04],[-38.8,893.93],[-40.08,894.39],[-41.56,894.51]],
    [0.22,0.41,0.43,0.35,0.28,0.26,0.24,0.23,0.22,0.21,0.2]);
  const outlet=branch([[-26.66,887.26],[-27.38,888.49],[-28.65,889.49],[-30.12,889.81],[-31.16,889.79]],
    [0.49,0.4,0.36,0.32,0.25]);
  const sh=unite([vas,outlet],0.34,0.032,1.6,0.042,-41.56,894.51);
  const urethra={sh:ur},duct=NEW(add('Ejaculatory duct',sh,1.36,ejaculatory,{sex:1,ur,sv,pro}));
  uroLips(urethra,duct,[[-40.39,894.11],[-40.75,894.8]],0.48,seminalRise);
  duct.urethralLips=urethra.lips;
  return sh}
function seminalRise(X,Y){
  const dx=X+40.52,dy=Y-894.45;
  return 0.23*bump(-0.48*dx+0.877*dy,0,1.12)*sstep(-0.59,-0.3,0.877*dx+0.48*dy)}
function ejLining(x,y,px,s,g,amp){
  const height=21+5*amp;
  if(g<height){
    gLab='Pseudostratified columnar epithelium';
    // A row of tall cells and occasional, shorter basal cells.
    const w=det(px,1.5,6);
    let H=0.214-0.05*amp;
    if(px<6){
      const k=floor(s/7.4),u=s-(k+0.5)*7.4,h=h2(k,0,1001);
      const a=nucl(g-height+9.4+(h-0.5)*2,u,4.15,2.25,1,0,px,1.8,0.4);
      const b=h2(k,1,1001)<0.48?nucl(g-height+2.55,u,1.55,2.6,1,0,px,1.95,0.2):0;
      H=mix(H,mx(a,b),w)}
    oE+=0.47+w*(0.05+0.08*amp*sstep(4,0,g));oH+=0.05+H;return}
  gLab='Lamina propria';
  if(px>=6){oH+=0.09;oE+=0.278;return}
  lamina(x,y,px);
  const w=det(px,1.5,6);oH=mix(0.09,oH,w);oE=mix(0.278,oE,w)}
// Depth past the end of the lamina propria round the orifice.
function orificeDepth(o){return (x,y)=>{
  const X=x/1000,Y=y/1000;
  return sMin(1000*sdf(o.sh,X,Y)-100,1000*(sdf(o.ur,X,Y)+seminalRise(X,Y))-260,480)}}
function ejaculatory(x,y,px,d,o){
  const X=x/1000,Y=y/1000,D=d*1000;
  // In the posterior wall of the prostatic urethra the duct opens on a low
  // seminal colliculus. Both linings turn round the same two lips.
  let g=D;
  if(X< -38.3){
    if(0.877*(X+40.52)+0.48*(Y-894.45)< -0.6)return false;
    const rise=1000*seminalRise(X,Y);
    const raw=1000*sdf(o.ur,X,Y),u=raw+rise;
    if(!rise&&D-u>480)return false;
    g=sMin(D,u,480);
    const uro=u<D;
    if(uro)gOrg='Prostatic urethra';
    if(g<0){gLab='Lumen';oE+=0.053*sstep(0,520,u-D);return}
    const z=sMin(D-100,u-260,480);
    if(z>=0){
      if(raw>=260)return false;
      gOrg='Prostate';gLab='Fibromuscular stroma';prostateStroma(x,y,px);return}
    let t=0,jit=0.85;
    if(g<64){
      if(px<20)t=sarc(uro?o.ur:o.sh,X,Y)*1000;
      // As at the bladder neck, correct the depth at each turn and put a cell
      // boundary at the change of lining. The two lips meet at different angles.
      const delta=uro?D-u:u-D;
      if(delta<480){
        const l=(uro?o.urethralLips:o.lips)[Y<894.45?0:1],z=delta*l.k,f=delta/480;
        g/=sqrt(mix(l.m,1,f*f));
        const p=uro?(g<13?25:9.8):7.4;
        t=mix(t,Math.round(l.t/p)*p+z,sstep(350,42,delta));
        jit*=sstep(4,22,abs(z))}}
    // The epithelial boundary is distinct. Under it the connective tissue
    // continues around the corner, becoming more cellular along the duct.
    if(!uro&&g<21){ejLining(x,y,px,t,g,0);return}
    if(!uro||g>=64){
      const duct=uro?0:sstep(65,460,u-D);
      prostaticLamina(x,y,px,z,mix(1,0.35,duct),o.depth||(o.depth=orificeDepth(o)),duct);
      if(uro&&rise>30&&gLab==='Lamina propria')gLab='Seminal colliculus'}
    else if(px>=20){gLab=rise>30?'Seminal colliculus':'Mucosa';oE+=0.48;oH+=0.05}
    else{
      mucUro(t,g,px,x,y,260,null,0,jit);
      const w=det(px,7,20);oE=mix(0.48,oE,w);oH=mix(0.05,oH,w);oR*=w}
    return}
  const amp=sstep(889.94,887.82,Y)*sstep(-29.85,-30.48,X);
  const branch=sstep(-31.25,-29.5,X)*sstep(887.75,889.24,Y),vas=Y<889.78-mx(0,X+31.18);
  if(vas)gOrg='Ampulla of ductus deferens';
  else if(X> -31.13)gOrg='Duct of seminal vesicle';
  const sv=X> -30.5?sdf(o.sv,X,Y):2;
  if(sv< -0.9)return false;
  // The duct flares into the folded cavity. Let its lamina propria thin
  // towards the last folds and the vesicle's muscle take over around it.
  let edge=1;
  if(sv<0.52){
    const floorSV=1000*(sv+0.9);
    if(D-floorSV>440)return false;
    edge=sstep(435,-70,D-floorSV);g=sMin(D,floorSV,440);
    if(D>floorSV&&g<60)return false}
  const end=sstep(-31.4,-33.2,X),tm=100+55*amp+35*branch;
  const muscle=(270+230*amp+100*branch)*(1-end),coat=100*(1-end);
  const total=tm+muscle+coat;
  const outer=branch?sMin(D-total,sv*1000,465):D-total;
  if(outer>=0)return false;
  if(g>=tm*edge&&sv<0&&D-total>sv*1000-30)return false;
  // Low folds in the ampulla flatten at the confluence and at the orifice.
  if(!amp&&g<0&&sv>0.15){gLab='Lumen';oE+=0.053;return}
  const s=sarc(o.sh,X,Y)*1000;
  if(g<tm*edge){
    const f=amp*sstep(884.47,885.25,Y),h=0.5+0.5*sin(s*TAU/640+0.7*sin(s*TAU/820));
    const depth=g+f*(45*h+74*h*h*h);
    if(depth<0){
      gLab='Lumen';const w=branch*sstep(0.15,-0.85,sv);
      oE+=w?mix(0.053,0.25+0.2*vnoise(x/90,y/90,516),w):0.053;oH+=0.02*w;return}
    if(X< -33.2&&depth>=21)prostaticLamina(x,y,px,D-100,0.35*sstep(-33.2,-34.6,X),o.depth||(o.depth=orificeDepth(o)),1);
    else ejLining(x,y,px,s,depth,amp);
    return}
  // The thick longitudinal and circular muscle layers of the vas taper. In
  // the prostate the duct has only a thin connective tissue wall in the stroma.
  if(outer>=-coat){
    if(sdf(o.pro,X,Y)<0){gOrg='Prostate';gLab='Fibromuscular stroma';prostateStroma(x,y,px);return}
    gLab='Adventitia';fibroL(s,g,px,0.5);return}
  // Match the mean stain of these two cuts as the nuclei fade out.
  const z=(g-tm*edge)/muscle,far=1-det(px,1.5,5);
  if(z>0.25*amp&&z<0.72){if(px<CELL_PX&&mn(z-0.25*amp,0.72-z)*muscle<5)cellEdge=true;gLab='Circular smooth muscle';smusX(x,y,px);oH-=0.044*far;oE-=0.098*far}
  else{gLab=z<0.25*amp?'Inner longitudinal smooth muscle':'Outer longitudinal smooth muscle';smusCoat(s,g,px,(z<0.25*amp?z:z-0.72)*muscle,(z<0.25*amp?0.25*amp-z:1-z)*muscle);oH-=0.007*far;oE-=0.053*far}}

// One bulbourethral gland in the sagittal cut. Its duct crosses the
// perineal membrane and opens on the floor of the proximal spongy urethra.
function bulbourethral(ur){
  const path=[[-45.1,910.2],[-46,911],[-46.6,912.7],[-47.7,915.5],[-49.4,917.7],[-51.8,918.7],
    [-54,918.1],[-56.1,916.4],[-56.7,915.1],[-56,914.3]];
  const sh=mkShape(strokeP(path,0.11,0.085,true),0.4,0.035,true),urethra={sh:ur};
  const duct=NEW(add('Bulbourethral duct',sh,0.33,cowperDuct,{sex:1,urethra}));
  uroLips(urethra,duct,[[-56.62,914.87],[-56.34,915.09]],0.18);
  const gland=SP([[-46.8,909],[-46.2,907.82],[-44.45,907.32],[-43.07,907.54],[-42.21,909.2],
    [-42.42,910.2],[-42.82,911.75],[-44.25,912.38],[-45.79,912.02],[-46.93,910.79]],1,true,0.085);
  // As in the palatine glands, pure mucous end pieces and small ducts.
  NEW(add('Bulbourethral gland',gland,0,(x,y,px,d,o)=>{
    parotid(x,y,px,d,o);
    if(gLab==='Serous acini')gLab='Mucous acini';
    if(gLab==='Striated duct')gLab='Intralobular duct'},{sex:1,muc:1,fat:0}));
  return sh}
function cowperDuct(x,y,px,d,o){
  const X=x/1000,Y=y/1000,D=1000*d,U=X< -55?1000*sdf(o.urethra.sh,X,Y):2000;
  if(D-U>=180||sMin(D-114,U-260,180)>=0)return false;
  const ur=U<D,delta=abs(U-D);
  if(ur)gOrg='Spongy urethra';
  let g=sMin(D,U,180);
  if(g<0){gLab='Lumen';return}
  if(px>=20){gLab='Mucosa';oE+=0.456;oH+=ur?0.05:0.075;return}
  if(g<45){
    const side=ur?o.urethra:o;
    let t=sarc(side.sh,X,Y)*1000;
    if(delta<180){
      // Turn the columnar lining round both lips. The two cell counts
      // meet at a cell boundary, as at the opening of the ejaculatory duct.
      const lip=side.lips[x+56576+0.67*(y-914815)<0?0:1];
      g/=sqrt(mix(lip.m,1,delta*delta/32400));
      t=mix(t,Math.round(lip.t/6.25)*6.25+delta*lip.k,sstep(160,20,delta))}
    urethralColumn(t,g,px,x,y,22+16*sstep(-180,120,D-U))}
  else if(ur)urethralColumn(0,g,px,x,y,38);
  else{gLab='Lamina propria';fibro(x,y,px,0.5,577)}
  const w=det(px,7,20);oE=mix(0.456,oE,w);oH=mix(ur?0.05:0.075,oH,w);oR*=w}
