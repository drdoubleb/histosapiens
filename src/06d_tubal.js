// Coronal uterine tubes. The ampulla keeps its original distance along each wall,
// so the folds stay in place. The intramural passage and open funnel have small
// grids of their own. Only the two ends need the extra measurements.
function tubalEnds(fundus){
  const isthmus=mkShape(strokeP([[7.1,829.8],[10.5,827.7],[16.5,823.55],[20,821.15],[23,819.79],[27.5,818.2]],
    t=>0.32+0.16*sstep(0.13,0.58,t)+0.62*sstep(0.59,0.92,t),0.25),3,0.075);
  // Each lip is one outline. Its lining turns right round each free finger.
  const lip=p=>{
    const outline=crSpline(p,true,0.047);
    for(let i=0;i<outline.length;i+=2){const x=outline[i],y=outline[i+1],w=0.113*sstep(833,834.7,y);
      outline[i]+=w*(vnoise(x*3.7,y*3.7,989)-0.5);
      outline[i+1]+=w*(vnoise(x*4,y*4,990)-0.5)}
    return mkShape(outline,1.3,0.028,true)};
  const medial=lip([[40.1,830],[40.4,831],[40.51,832],[40.57,832.55],[40.5,833.24],[40.22,834.24],
    [40.36,835.06],[40.24,835.82],[40.54,836.54],[40.46,836.81],[40.07,836.46],[39.86,835.94],
    [39.84,835.13],[39.67,834.86],[39.42,835.33],[39.21,836.06],[38.86,836.4],[38.65,836.29],
    [38.8,835.9],[39.02,835.2],[39.01,834.9],[38.48,835.33],[38.11,835.37],[38.1,835.14],
    [38.66,834.67],[39.18,834.01],[39.46,833.31],[39.39,832],[39.23,831],[39.06,830],[39.47,829.8]]);
  const lateral=lip([[42.45,830],[42.6,831],[42.72,832],[42.79,832.6],[43.02,833.39],[43.46,834.4],
    [43.29,835.22],[42.9,835.64],[42.73,835.99],[42.91,836.06],[43.36,835.69],
    [43.42,836.06],[43.12,836.64],[43.28,836.83],[43.66,836.45],[43.81,835.91],
    [43.77,835.31],[44,834.91],[44.34,835.38],[44.46,836.08],[44.93,836.63],[45.22,836.57],
    [44.93,835.97],[44.92,835.29],[44.73,834.85],[45.32,835.29],[45.9,835.5],[46.05,835.32],
    [45.48,834.86],[44.99,834.21],[44.25,833.5],[43.99,832.89],[43.81,832],[43.71,831],[43.58,830],[43,829.8]]);
  const space=mkShape(crSpline([[39.77,833.45],[41.7,833.2],[43.69,833.45],[45.06,834.03],[45.7,834.71],
    [46.26,835.27],[46.05,835.77],[45.51,836.1],[45.3,836.86],[44.23,836.99],[43.21,837.14],
    [41.87,837.04],[40.44,837.23],[39.54,836.96],[38.39,836.66],[38.22,835.92],[37.87,835.24],
    [38.27,834.66],[38.9,833.88]],true,0.12),0.6,0.046,true);
  const fan=ST([[41.45,832],[42,835.6]],2.5,2.6),amp={};
  for(const s of [1,-1]){
    const a=amp[s]=ST([[20*s,821],[31*s,818],[40*s,826],[42*s,836]],1.1,3.5,true);
    tubalHeights(a,s);
    NEW(add('Fallopian tube',s>0?isthmus:mirS(isthmus),2.65,tubalIsthmus,{sex:0,fundus,a}));
    NEW(add('Fallopian tube',s>0?fan:mirS(fan),2,tubalFunnel,{sex:0,medial,lateral,space,a}))}
  return amp}
function tubalAmpulla(x,y,px,d,o){
  if(abs(x)<26000||y>=832000)return false;
  return tube(x,y,px,d,o)}
function tubalMuscle(x,y,px,g,w,o,tm,s){ // inner circular, outer longitudinal, without an enteric plexus
  if(g<w*0.55){gLab='Circular smooth muscle';smusX(x,y,px)}
  else{gLab='Longitudinal smooth muscle';smusL(s,g+tm,px)}}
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
    gLab='Serosa';fibroL(s,g,px,0.45);if(outer>-2.5)oH+=0.5;return}
  if(g>=tm+thick*free&&u<14.1)return false;
  if(g>=tm+thick){gOrg='Uterus';detrusor(x,y,px,'Myometrium');return}
  tubalMuscle(x,y,px,g-tm,thick,o,tm,s)}
function tubalFunnel(x,y,px,d,o){
  if(y<832000)return false;
  const X=x/1000,U=abs(X),Y=y/1000,left=U<41.75,lip=left?o.medial:o.lateral;
  const a=sdf(o.a,X,Y),h=-sdf(lip,U,Y),k=sstep(832,833.15,Y);
  const z=mix(mn(a,1.11-a),h,k)*1000;
  const axis=left?39.96-0.47*sstep(832.4,834.5,Y):43.28+0.64*sstep(832.25,834.5,Y);
  const offset=1000*mix(a-0.555,(U-axis)*(left?-1:1),k),inside=offset<0;
  if(z<-5&&(!inside||Y>834.35)){
    // Beyond the abdominal ostium a sliver of peritoneal space separates the
    // fingers from one another and from the ovary. Its far side is mesothelium.
    const q=sdf(o.space,U,Y)*1000;
    if(q>38+245*sstep(834.32,833.45,Y))return false;
    if(Y<835.1&&inside){gLab='Lumen';return}
    gOrg='Peritoneum';gLab='Peritoneal cavity';
    if(q>=0){gLab=q<2.5?'Mesothelium':'Serosa';fibroL(sarc(o.space,U,Y)*1000,q,px,0.41);if(q<2.5)oH+=0.5}
    return}
  const r=sstep(834.35,832.7,Y);
  if(r>0){
    const s=sarc(o.a,X,Y)*1000;
    if(!inside&&z<200*r){if(z<0)return false;gLab='Serosa';fibroL(s,1110-z,px,0.45);if(z<2.5)oH+=0.5;return}
    if(z>150*r&&offset> -295*r&&offset<355*r){
      tubalMuscle(x,y,px,offset+295*r,650*r,o,260,s);return}
    if(inside&&Y<833.9){tubalLining(x,y,px,s,z);return}
    if(inside&&z<22){tubalLining(x,y,px,s,z);return}
    if(r>0.1){gLab='Lamina propria';lamina(x,y,px);return}}
  if(z<0){gLab='Cilia';oE+=0.18*sstep(-5,-3.5,z);return}
  if(z<22){gLab='Ciliated columnar epithelium';colEpi(sarc(lip,U,Y)*1000,z,22,px,6,0,3,0.55);return}
  // Sparse capillary profiles in the connective tissue core, each clear of the lining.
  if(px<30&&z>22){voro(x,y,124,0.78,991);
    if(vF<10&&h2(vI,vJ,992)<0.62&&sdf(lip,abs(x-vDx)/1000,(y-vDy)/1000)<-0.034){
      const r=vF;gLab='Capillary';
      if(r<8){oE+=0.07;oR+=px<5?1.2*rbcM(x,y,px,993,0.85):0.49}
      else{oE+=0.48;oH+=0.32}return}}
  gLab='Fimbria';lamina(x,y,px)}
