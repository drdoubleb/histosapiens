// The fimbriae are pleated fringes. In this longitudinal section the margins
// turn in and out of the cut. Join the primary and secondary folds at set-up
// so that the cells run round one continuous outline on each lip.
function fimbrialFan(s){
  // The patient's right ovary lies further down and a little more medially.
  const point=(x,y)=>s>0?[x,y]:[
    x-0.76*sstep(835.2,837.7,y)*sstep(42.15,43.65,x),
    y+(2-0.37*sstep(41.5,40.5,x))*sstep(833.7,837.4,y)];
  const outline=P=>crSpline(P.map(p=>point(...p)),true,0.045);
  const lip=(base,folds)=>{
    const parts=[mkShape(outline(base),0.22,0.018)];
    for(const [r,...p] of folds){
      const path=[];for(let i=0;i<p.length;i+=2)path.push(point(p[i],p[i+1]));
      parts.push(mkShape(strokeP(path,r,0.042,true),0.16,0.015))}
    const a=unite(parts,0.104,0.018,0.13,0.02,base[0][0],base[0][1]);
    // Sample along the margin before pleating it. Round the narrow turns
    // so the inner and outer rows of the epithelium have room to follow.
    const P=[],n=Math.ceil(a.L/0.02);
    let j=0;
    for(let i=0;i<n;i++){
      const t=i*a.L/n;
      while(a.cum[j+1]<t)j++;
      const f=(t-a.cum[j])/(a.cum[j+1]-a.cum[j]),b=2*j,c=(b+2)%a.poly.length;
      const x=mix(a.poly[b],a.poly[c],f),y=mix(a.poly[b+1],a.poly[c+1],f),w=sstep(833,834.4,y);
      P.push(x+w*(0.08*sin(6.8*y+1.65*x+s)+0.097*(vnoise(x*4.5,y*5.3,989+s)-0.5)+0.013*sin(25*y+7*x)),
             y+w*(0.04*sin(8.2*x+1.1*y)+0.081*(vnoise(x*5,y*4.5,994+s)-0.5)+0.013*sin(26*x-9*y)))}
    for(let k=0;k<4;k++){
      const Q=P.slice(),m=P.length;
      for(let i=0;i<m;i++)P[i]=(Q[(i+m-2)%m]+2*Q[i]+Q[(i+2)%m])/4}
    return mkShape(thin(P,0.0006),0.22,0.017,true)};
  const medial=lip([[40.1,831.1],[40.49,832.05],[40.55,832.61],[40.51,833.25],[40.21,834.21],
    [39.76,834.53],[39.24,834.48],[39.24,833.97],[39.45,833.31],[39.32,832],[39.23,831.25],[39.61,831.1]],[
    [[0.32,0.22,0.15,0.1],40,834,40.23,834.89,40.12,835.9,40.45,836.53,40.52,837.01],
    [[0.24,0.17,0.105],39.49,834.21,39.35,834.94,39.5,835.56,39.1,836.24,39.04,836.73],
    [[0.2,0.14,0.085],39.42,833.97,39.01,834.55,38.42,834.92,38.16,835.31],
    [[0.155,0.08],40.34,833.42,40.75,833.85,40.89,834.28,41.2,834.6],
    [[0.15,0.085],40.23,834.62,40.59,834.84,40.88,835.3,41.01,835.91],
    [[0.115,0.075],40.12,835.7,40.56,836.15,40.99,836.49],
    [[0.115,0.075],40.19,835.77,39.9,836.09,39.84,836.53,39.62,836.88],
    [[0.125,0.078],39.4,834.71,39.76,835.13,39.73,835.64],
    [[0.119,0.07],39.43,835.4,39.05,835.53,38.81,835.94,38.42,836.4],
    [[0.114,0.066],38.87,834.55,38.68,835.13,38.43,835.69],
    [[0.10,0.063],40.78,835.12,41.17,835.21,41.37,835.49],
    [[0.10,0.069],40.38,833.07,40.9,833.24,41.15,833.62],
    [[0.088,0.065],40.77,833.85,41.04,833.94,41.27,834.13],
    [[0.088,0.069],40.12,836.04,40.19,836.56,40.11,836.96],
    [[0.098,0.062],39.24,836.02,39.42,836.41,39.31,836.8],
    [[0.091,0.062],39.43,835.04,39.09,835.04,38.9,835.24],
    [[0.102,0.068],39.46,833.64,39.02,833.97,38.51,834.35],
    [[0.087,0.06],40.4,836.3,40.7,836.66,40.79,837.18],
    [[0.084,0.065],39.73,836.67,39.93,837.06,39.79,837.49],
    [[0.09,0.064],39.1,836.55,38.81,836.95,38.68,837.34],
    [[0.084,0.057],40.85,835.37,41.21,835.81,41.29,836.17],
    [[0.076,0.052],38.66,836.03,38.43,835.91,38.2,836.12],
    [[0.085,0.067],39.99,836.27,39.85,836.86,40.18,837.37],
    [[0.087,0.058],40.74,835.13,40.59,835.52,40.69,835.85]]);
  const lateral=lip([[42.57,831.08],[42.74,832.1],[42.79,832.6],[43.02,833.39],[43.32,834.31],
    [43.82,834.6],[44.36,834.28],[44.21,833.69],[43.98,832.89],[43.81,832],[43.73,831.19],[43.19,831]],[
    // Only this long fimbria reaches the tubal pole of the ovary.
    [[0.36,0.216,0.23,0.19],43.57,834.12,43.71,834.9,43.52,835.63,43.71,836.38,43.47,837.02,43.54,837.72],
    [[0.206,0.16,0.09],43.28,834.1,43.02,834.91,43.18,835.61,42.85,836.31,42.89,836.95],
    [[0.24,0.16,0.118],44.1,834.23,44.35,835.04,44.23,835.74,44.46,836.35,44.82,836.83],
    [[0.22,0.15,0.085],44.11,833.92,44.78,834.61,45.03,835.23,45.64,835.63,45.86,836.09],
    [[0.14,0.078],43.03,833.52,42.63,833.86,42.4,834.29,42.17,834.45],
    [[0.104,0.064],42.89,833.05,42.55,833.29,42.27,833.77],
    [[0.092,0.062],42.5,834.13,42.57,834.41,42.42,834.72],
    [[0.127,0.087],43.03,834.97,42.59,835.27,42.4,835.77,42.14,836.02],
    [[0.089,0.068],42.91,836.01,42.56,836.11,42.35,836.51],
    [[0.102,0.062],43.51,835.78,43.28,836.2,43.19,836.68],
    [[0.112,0.07],43.69,835.03,43.97,835.55,43.9,836.03],
    [[0.112,0.064],44.28,835.97,44.04,836.39,44.13,836.8],
    [[0.109,0.065],44.35,835.47,44.74,835.78,44.93,836.28,45.27,836.58],
    [[0.115,0.069],44.24,833.93,44.96,834.11,45.5,834.65,46,834.95],
    [[0.098,0.066],45.04,835.23,45.52,835.16,45.93,835.39],
    [[0.093,0.063],45.31,835.41,45.31,835.8,45.57,836.25],
    [[0.09,0.068],42.86,836.49,42.55,836.74,42.36,837.02],
    [[0.087,0.06],44.33,836.2,44.48,836.69,44.38,837.06],
    [[0.083,0.058],42.74,835.19,42.3,835.3,42.1,835.51],
    [[0.082,0.063],45.49,835.61,45.84,835.81,46.02,836.32],
    [[0.082,0.058],45.16,836.46,45.68,836.61,45.8,836.92],
    [[0.094,0.066],44.36,834.78,44.7,835.05,44.76,835.39]]);
  const space=mkShape(outline([[39.8,833.2],[41.75,832.87],[43.95,833.16],[45.13,833.94],[46.26,834.85],[46.12,835.47],
    [46.28,836.31],[45.88,837.13],[45.15,837.29],[43.7,837.98],[41.7,838.03],[39,838.29],[38.06,836.48],
    [37.95,835.51],[38.02,834.71],[38.84,833.87]]),0.6,0.042,true);
  return {medial,lateral,space}}

// Coronal uterine tubes. The ampulla keeps its original distance along each wall,
// so the folds stay in place. The intramural passage and open funnel have small
// grids of their own. Only the two ends need the extra measurements.
function tubalEnds(fundus,right,left){
  const isthmus=mkShape(strokeP([[7.1,829.8],[10.5,827.7],[16.5,823.55],[20,821.15],[23,819.79],[27.5,818.2]],
    t=>0.32+0.16*sstep(0.13,0.58,t)+0.62*sstep(0.59,0.92,t),0.25),3,0.075);
  // The muscle of the uterus closes round the tube without a break.
  const amp={weave:uterineWeave(fundus)};
  for(const s of [1,-1]){
    const a=amp[s]=ST([[20*s,821],[31*s,818],[40*s,826],[42*s,836]],1.1,3.5,true);
    tubalHeights(a,s);
    NEW(add('Fallopian tube',s>0?isthmus:mirS(isthmus),2.65,tubalIsthmus,{sex:0,fundus,a,weave:amp.weave}));
    const fan=ST([[41.5*s,832],[41.9*s,s>0?836:838]],3,2.5);
    NEW(add('Fallopian tube',fan,2,tubalFunnel,Object.assign(fimbrialFan(s),{sex:0,a,ov:s>0?left:right})))}
  return amp}
function tubalAmpulla(x,y,px,d,o){
  if(abs(x)<26000||y>=832000)return false;
  return tube(x,y,px,d,o)}
function tubalMuscle(x,y,px,g,w,o,tm,s){ // inner circular, outer longitudinal, without an enteric plexus
  if(g<w*0.55){if(px<CELL_PX&&mn(g,w*0.55-g)<5)cellEdge=true;gLab='Circular smooth muscle';smusX(x,y,px)}
  else{gLab='Longitudinal smooth muscle';smusCoat(s,g+tm,px,g-w*0.55,w-g)}}
function tubalLining(x,y,px,s,g){
  if(g<-1050){gLab='Lumen';return}
  if(px<25){mucTubal(s,g,px,x,y,260);if(px<=8.75)return}
  const c=mfCovT(s,g,x,y),w=det(px,8.75,25);
  if(!w)gLab=c?'Mucosa':'Lumen';
  // The sparse folds in the intramural part and at the free end leave more light.
  const pale=mx(sstep(21000,13000,abs(x)),sstep(833100,834100,y));
  oE=mix((0.32-0.048*pale)*c,oE,w);oH=mix((0.14-0.032*pale)*c,oH,w)}
function tubalIsthmus(x,y,px,d,o){
  const X=x/1000,Y=y/1000,U=abs(X);
  if(U>=26)return false;
  const u=sdf(o.fundus,X,Y);
  if(u<0)return false;
  // Round the uterine ostium. The thin tubal mucosa first lies in endometrium
  // and then in myometrium. Only the free isthmus has its own serosa.
  const f=sstep(22,26,U),a=f?sdf(o.a,X,Y):d,g=1000*sMin(u,mix(d,a,f),0.85);
  const free=sstep(10.6,14.8,u),tm=22+123*sstep(0.17,1.1,u)+115*sstep(9,16,U);
  if(u<3.6&&(d-u>=0.85||g>=tm))return false;
  // Keep clear of the midline where the nearest point of the wall switches sides.
  // The short folds of the isthmus cannot reach it.
  if(g<0&&(U<9.5||-g>1050*mfGrowT(x,y)+155)){gLab='Lumen';return}
  // Continue the count along the wall from the existing ampulla.
  const down=sdf(o.sh,X,Y+0.04)>d,s0=x>0?(down?2.85:68.03):(down?68.81:3.63);
  const t=s0+((x>0)===down?1:-1)*(0.878*(U-23)-0.48*(Y-(down?820.975:818.595)));
  const s=1000*(f?mix(t,sarc(o.a,X,Y),f):t);
  if(g<tm){tubalLining(x,y,px,s,g);return}
  const thick=1100-450*sstep(20,26,U),tot=tm+thick+200;
  const outer=sMin(1000*(u-14.4),g-tot,1050);
  if(outer>=0)return false;
  if(outer>=-mix(300,200,sstep(-900,900,1000*(u-14.4)-(g-tot)))){
    if(g-tot>1000*(u-14.4)+1050)return false;
    if(outer>-2.5){serosalFace(s,-outer,px);return}
    gLab='Serosa';fibroL(s,g,px,0.45);return}
  if(g>=tm+thick*free&&u<14.1)return false;
  if(g>=tm+thick){gOrg='Uterus';detrusor(x,y,px,'Myometrium',o.weave,mn(1000*u-3600,g-tm-thick),14100-1000*u);return}
  tubalMuscle(x,y,px,g-tm,thick,o,tm,s)}
function tubalFunnel(x,y,px,d,o){
  if(y<832000)return false;
  const X=x/1000,U=abs(X),Y=y/1000,left=U<41.75,lip=left?o.medial:o.lateral;
  const a=sdf(o.a,X,Y),h=-sdf(lip,U,Y),k=sstep(832.43,833.24,Y);
  // At the ovarian fimbria the core spreads over the tunica albuginea.
  // Only its footprint interrupts the ovarian surface epithelium.
  const v=Y>836.45?sdf(o.ov,X,Y):2,tether=!left&&v<0.25&&h> -0.19;
  const z=mix(mn(a,1.11-a),h,k)*1000+(tether?120*sstep(0.25,0,v):0);
  if(v<=0){
    if(!tether||z<0||v<=-0.012)return false;
    gOrg='Ovary';gLab='Tunica albuginea';fibroD(x,y,px,0.8,o.ov,-v*1000);return}

  const axis=left?39.96-0.47*sstep(832.4,834.5,Y):43.28+0.64*sstep(832.25,834.5,Y);
  const offset=1000*mix(a-0.555,(U-axis)*(left?-1:1),k),inside=offset<0;
  // The lesion follows a short arc of one free edge of the right fimbria.
  if(X<0&&left&&Y>835.1&&Y<836.44&&z<22&&z> -26&&pathOn('hgsc')&&
      stic(sarc(lip,U,Y)*1000-10400,z,px))return;
  if(z<-5&&(!inside||Y>834.35)){
    // The peritoneal cleft is open to the ostium. Where the ovary faces
    // the fringe its own epithelium forms the opposite surface.
    const q=sdf(o.space,U,Y)*1000;
    if(q>38+245*sstep(834.32,833.45,Y))return false;
    if(Y<835.1&&inside){gLab='Lumen';return}
    gOrg='Peritoneum';gLab='Peritoneal cavity';
    if(q>=0){const s=sarc(o.space,U,Y)*1000;
      if(q<2.5)serosalFace(s,q,px);else{gLab='Serosa';fibroL(s,q,px,0.41)}}
    return}
  const r=sstep(834.35,832.7,Y);
  if(r>0){
    const s=sarc(o.a,X,Y)*1000;
    if(!inside&&z<200*r){if(z<0)return false;
      if(z<2.5)serosalFace(s,z,px);else{gLab='Serosa';fibroL(s,1110-z,px,0.45)}return}
    if(z>150*r&&offset> -295*r&&offset<355*r){
      tubalMuscle(x,y,px,offset+295*r,650*r,o,260,s);return}
    if(inside&&Y<833.09){tubalLining(x,y,px,s,z);return}
    if(z< -5){gLab='Lumen';return}
    if(z>22&&r>0.1){gLab='Lamina propria';lamina(x,y,px);return}}
  if(z<22){tubalCells(sarc(lip,U,Y)*1000,z,px,inside,Y,0.24);return}
  // Keep each capillary clear of the lining. Its centre stays more than a
  // radius from its square's edges, so only this square needs testing.
  if(px<30){
    const i=floor(x/124),j=floor(y/124),b=hi(i,j,991);
    const cx=(i+0.11+0.78*(b&65535)/65536)*124,cy=(j+0.11+0.78*(b>>>16)/65536)*124;
    const r=hyp(x-cx,y-cy);
    if(r<10&&h2(i,j,992)<0.62&&sdf(lip,abs(cx)/1000,cy/1000)<-0.035
      &&(v>0.026||sdf(o.ov,cx/1000,cy/1000)>0.012)){
      gLab='Capillary';
      if(r<8){oE+=0.07;oR+=px<5?1.2*rbcM(x,y,px,993,0.85):0.33}
      else{oE+=0.48;oH+=0.32}return}}
  const attached=!left&&v<0.78&&abs(U-(X>0?43.43:42.77)-0.22*sstep(0.15,0.86,v))<0.33;
  gLab=attached?'Ovarian fimbria':'Fimbria';
  // A loose vascular core. Keep stromal nuclei clear of the basal border.
  let H=0.071;
  if(px<5){
    voro(x,y,12.6,0.46,997);let n=0;
    if(vF<4.8&&h2(vI,vJ,998)<0.68){
      const dx=vDx,dy=vDy,cx=(x-dx)/1000,cy=(y-dy)/1000;
      const gap=tether?sdf(o.ov,cx,cy):2;
      if(gap>0.004&&(z>34||sdf(lip,abs(cx),cy)<0.12*sstep(0.25,0,gap)-0.027)){
        const angle=PI*h2(vI,vJ,999);n=nucl(dx,dy,3.22,1.76,cos(angle),sin(angle),px,1.86,0.2)}}
    H=mix(H,n,det(px,1.5,5))}
  oH+=0.02+H;oE+=0.306;
  if(secDetail)oE+=0.024*det(px,2,6)+0.156*secDetail*(vnoise(x/7+y/48+1.6*vnoise(x/59,y/62,1003),y/32,1004)-0.5)}
// Simple columnar lining, with secretory cells interspersed among
// ciliated cells. Each ciliary tuft belongs to its cell round the turn.
function tubalCells(q,z,px,inside,Y,fraction){
  const k=floor(q/6.4),u=q-(k+0.5)*6.4;
  const h=h2(k,0,995),secretory=h2(k,0,996)<fraction;
  if(z<0&&!secretory){
    gLab='Cilia';
    const comb=px<0.6?1+0.45*sin(q*TAU/0.94+sin(z*0.66)):1;
    oE+=0.165*comb*sstep(-5,-3.5,z);return}
  if(z< -2.4+0.21*u*u){
    if(inside&&Y<835.1)gLab='Lumen';else{gOrg='Peritoneum';gLab='Peritoneal cavity'}return}
  gLab=secretory?'Secretory cell':'Ciliated columnar epithelium';
  const w=det(px,1.5,6);let H=secretory?0.134:0.166;
  if(px<6){
    const d=z-(secretory?15.5:13.2)+2*(h-0.5);
    H=mix(H,nucl(d,u,secretory?3.86:3.53,secretory?1.78:2.25,1,0,px,1.86,0.32),w);
    // Scattered faint p53-positive nuclei in uninvolved tubal epithelium.
    if(stainMode==='p53'&&h2(k,0,7532)<(secretory?0.23:0.055))
      oMarker=nM*(0.48+0.23*h)*w}
  oH+=0.07+H;oE+=(secretory?0.58:0.48)+w*((secretory?0.62:0.52)*0.2*(h-0.5)+0.04+0.18*line(abs(z),1,px))}

// The proper ovarian ligament descends from just below each tube to the
// medial pole of the ovary. The ureter crosses in front in this projection.
function ovarianLigaments(){
  const sh=ST([[21.1,824.45],[24.2,827.82],[26.65,833.55],[29.5,840.3],[34.6,846.05]],radS([1.85,1.18,1.02,1.1,1.48]),0.6);
  for(const side of [1,-1])NEW(add('Ovarian ligament',side>0?sh:mirS(sh),0,ovarianLigament,{sex:0}))
}
function ovarianLigament(x,y,px,d){
  // Smooth muscle fascicles along the cord, with intervening collagen.
  const u=abs(x)-26500,v=y-833500,s=0.48*u+0.88*v,n=0.88*u-0.48*v-380*sin(v/3360+PI);
  const a=vnoise(s/1830,n/245,1146)+0.13*(vnoise(s/360,n/90,1147)-0.5);
  const w=sstep(0.37,0.54,a)*sstep(0.035,0.14,-d);
  gLab=w<0.5?'Collagen bundles':'Smooth muscle';
  if(!w){fibroL(s,n,px,0.58);return}
  if(w===1){smusL(s,n,px);return}
  fibroL(s,n,px,0.58);
  const e=oE,h=oH;oE=oH=0;smusL(s,n,px);
  oE=mix(e,oE,w);oH=mix(h,oH,w)
}
