// Scrotum and spermatic ducts. The coronal teaching section follows both vasa,
// bending the plane around the back of the bladder. In the sagittal section
// the ascending duct leaves the cut in the cord. Its distal end is in 07c.
function spermaticTract(sag,pro){
  const app=sag?3:1;
  const sides=fn=>{fn(s=>s);if(!sag)fn(mirS)};
  const test=sag?EL(-53,950,9.5,15,0.15,2):EL(11.5,958,9.3,15.5,-0.1,2);
  // The head caps the upper pole, the narrow body follows the back of the
  // testis and the tail turns under the lower pole. The testis lies in front.
  const ep=sag?
    [[-53.6,935.2],[-51.9,932.99],[-48.7,933.06],[-45.6,933.86],[-43.9,935.46],
     [-41.86,939.6],[-40.68,944.4],[-40.1,949.3],[-40.76,955.3],[-41.37,958.55],
     [-41.54,961.4],[-43.45,963.51],[-46.39,963.56],[-47.96,961.63],[-45.42,957.22],
     [-43.42,951.9],[-43.22,946.75],[-44.7,941.88],[-48.67,938.3]]:
    [[6.45,938.53],[7.8,936.47],[11.1,935.38],[14.47,935.64],[16.86,937.4],[18.4,941.86],
     [20.46,947.17],[21.66,952.9],[22.06,958.45],[21.6,964.98],[20.25,970.3],
     [17.51,975.04],[14.28,977.18],[10.66,976.73],[9.43,975.21],[11.35,973.67],
     [15.5,972.5],[18.97,967.67],[20.14,960.1],[19.44,952.69],[17.44,946.55],
     [14.3,942.6],[9.19,941.35]];
  const epi=mkShape(crSpline(ep,true,0.17),1.1,0.11);
  const head=sag?[-46.28,938.62,0.62]:[11.2,942.62,1],a=head[2],b=sqrt(1-a*a);
  const frame=([u,v])=>[head[0]+a*u-b*v,head[1]+b*u+a*v];
  const neck=mkShape(crSpline([[-1.93,-0.16],[-1.95,-1.14],[-1.53,-2.72],[-0.44,-3.36],[0.84,-3.21],[1.68,-2.63],[2,-1.18],
    [1.99,0.22],[1.66,1.36],[0.98,2.49],[0.36,3.41],[-0.25,3.6],[-1.04,2.48],[-1.73,1.37]].map(frame),true,0.06),0.45,0.048);
  const net=reteNetwork(),junction={sag,head,a,b,neck,test,epi,net};
  sides(m=>NEW(add('Testis',m(neck),0,mediastinumTestis,{sex:1,app,sag,head,a,b,test:m(test),epi,net})));
  const course=sag?
    [[-45.36,961.25],[-44.81,960.63],[-44.22,961.12],[-43.98,962.06],[-43.22,962.5],
     [-42.16,962.14],[-41.3,961.02],[-40.48,958.53],[-39.3,953.5],[-38.47,948.11],[-38.83,942.6],
     [-40.9,936.52],[-45.72,931.67],[-52.65,928.41],[-58.14,924.81],[-61.41,921.93]]:
    [[14.42,975.22],[14.01,975.78],[13.2,975.8],[12.66,975.14],[11.87,974.92],[10.7,975.3],
     [8.17,975.09],[5.03,973.6],[2.92,970.62],[1.56,965.67],[1.12,958.3],[1.69,951.36],
     [3.33,943.61],[4.83,936.72],[7.54,929.6],[12.79,921.98],[19.84,915.08],[25.08,906.67],
     [27.58,897.6],[27.36,890.61],[25.15,886.89],[22.43,887.11],[19.2,890.06],
     [15.28,893.08],[11.69,894.97],[8.48,896.37],[6.61,897.4]];
  // One narrow grid per course, shared by the pair. The outline only culls
  // tiles. Inside, measure both sides from the same axis, including the turn
  // in the tail where a single coiled profile comes into the plane.
  const cv=mkCurve(crSpline(course,false,0.14),2.5,0.125);
  const sh=mkShape(strokeP(course,0.18,0.32),2.45,0.32);
  const paired=sag?null:pelvicDucts(pro,sides);
  sides(m=>NEW(add('Ductus deferens',m(sh),1.36,vasDeferens,{sex:1,any:true,sag,cv,paired})));
  const cx=sag?-55:10.55,cy=sag?931:932.2,cord=EL(cx,cy,3.12,3.12,0,0.4);
  sides(m=>NEW(add('Spermatic cord',m(cord),0,spermaticCord,{sex:1,app,sag,cx,cy})));
  junction.vas=sh;
  if(!sag){testisTumors(junction);addEmbryonalNode()}
  sides(m=>add('Testis',m(test),0.072,testis,{sex:1,app,junction}));
  sides(m=>add('Epididymis',m(epi),0,epididymis,{sex:1,app,junction,cv}));return paired}

// The vas runs in the section. The winding artery and pampiniform veins
// beside it cross obliquely, with cremaster fascicles at the periphery.
// Local centre, semiaxes, tilt and muscular wall (zero for a fascicle).
const cordProfiles=[
  [0,0,514,480,0.2,139],
  [-1280,-80,980,440,-1.63,45],[826,-1050,788,550,0.79,55],[-640,-1520,653,452,0.17,49],
  [1205,480,815,600,-0.69,66],[-217,1250,693,484,0.43,51],[865,1690,322,293,-0.5,36],
  [-1840,1300,545,275,0.67,26],[-2210,220,721,229,-1.12,31],
  [2150,810,977,247,-1.10,0],[2102,-880,655,294,1.22,0],[-575,2070,519,210,0.34,0]
].map(([u,v,a,b,t,w])=>({u,v,a,f:sqrt(b/a),R:sqrt(a*b),c:cos(t),s:sin(t),w}));
function spermaticCord(x,y,px,d,o){
  const X=(o.sag?x:abs(x))-1000*o.cx,Y=y-1000*o.cy;
  // A single gently varying field bends neighbouring veins round one
  // another without letting their walls collide. Keep the artery rounder.
  const a=o.sag?Y:X,b=o.sag?-X:Y,w=sstep(310,1200,hyp(a,b));
  const A=a+w*(106*sin(Y/379+X/875)+49*sin(X/186));
  const B=b+w*(104*sin(X/436-Y/675)+54*sin(Y/181));
  for(let i=0;i<cordProfiles.length;i++){
    const p=cordProfiles[i],u=A-p.u,v=B-p.v;
    if(abs(u)>p.a||abs(v)>p.a)continue;
    // Map the oblique section to a circle of equal area so the more
    // elongated veins keep the same density of smooth muscle nuclei.
    const dx=(u*p.c+v*p.s)*p.f,dy=(v*p.c-u*p.s)/p.f,r=hyp(dx,dy);
    if(r>=p.R)continue;
    if(r>p.R-18)fibro(x,y,px,0.56,0);
    else if(p.w)vesselRing(x,y,px,dx,dy,r,p.R-18,p.w,1561+i);
    else muscleX(x,y,px);
    gLab=!p.w?'Cremaster muscle':i?'Pampiniform plexus':'Testicular artery';return}
  return false}

// Thin serous sac on the free surface. The leaves meet near the attached
// border. Neither the slit nor its lining should cross the efferent ducts.
function testisSerosa(x,y,px,q,j){
  const X=j.sag?x/1000:abs(x)/1000,Y=y/1000;
  let room=mn(sdf(j.epi,X,Y),sdf(j.neck,X,Y));
  // In the coronal teaching plane the vas passes in front of the medial
  // surface. Its culling stroke already accounts for 0.18 mm of its radius.
  if(!j.sag)room=mn(room,sdf(j.vas,X,Y)-0.862);
  const k=sstep(0.04,0.4,room);
  if(q>=72*k)return false;
  gOrg='Tunica vaginalis';
  if(q>14*k&&q<42*k){gLab='Serous cavity';oE+=0.014;return}
  // Elliptic angle wraps behind the epididymis, outside the sac.
  const s=12400*atan2(Y-(j.sag?950:958),1.63*(X-(j.sag?-53:11.5)));
  const outer=q>=42*k,g=outer?q-42*k:14*k-q;
  pleuralLeaf(s,g,px,outer,outer?11:0);
  gLab=g<3?(outer?'Parietal mesothelium':'Visceral mesothelium'):(outer?'Parietal layer':'Visceral layer')
}

// Trace a small network once, including the islands of stroma between
// anastomosing channels. Local v runs from the head into the mediastinum.
const reteLoops=[];   // in local coordinates, shared between cuts as well as sides
function reteNetwork(){
  if(reteLoops.length)return reteLoops;
  const paths=[],duct=(r,...xy)=>{
    const p=[];for(let i=0;i<xy.length;i+=2)p.push([xy[i],xy[i+1]]);
    paths.push(mkShape(strokeP(p,r,0.045,true),0.17,0.018))};
  duct(0.069,-1.45,1.03,-0.86,0.72,-0.34,0.81,0.22,0.58,0.77,0.83,1.48,0.7);
  duct(0.062,-1.17,0.85,-0.91,1.29,-0.51,1.74,-0.32,2.42,0.13,2.87,0.16,3.32);
  duct(0.075,-0.25,0.77,-0.11,1.18,-0.52,1.72,0.05,1.89,0.62,1.72,0.87,1.05,1.23,0.76);
  duct(0.053,-0.95,1.24,-0.57,1.37,-0.09,1.17,0.4,1.38,0.84,1.21);
  duct(0.067,0.4,0.69,0.39,1.39,0.04,1.9,0.21,2.4,0.08,2.85);
  duct(0.051,-0.38,2.26,0.17,2.29,0.63,1.77,1.31,1.51);
  // Straight tubules entering from the lobules.
  duct(0.041,-1.52,1.39,-0.93,1.26);
  duct(0.045,-0.98,2.28,-0.54,1.74);
  duct(0.042,-0.49,2.96,-0.26,2.53);
  duct(0.041,0.68,2.61,0.17,2.39);
  // Representative efferent ductules traversing the capsule, entering
  // the head and twisting into the single duct of the epididymis.
  duct(0.087,-1.03,0.78,-1.18,0.29,-1.06,-0.3,-1.32,-0.88,-1.52,-1.48,-1.22,-1.8,-1.34,-2.21,-0.88,-2.47,-0.53,-2.18);
  duct(0.079,-0.52,0.78,-0.59,0.32,-0.34,-0.21,-0.66,-0.81,-0.48,-1.28,-0.72,-1.72,-0.53,-2.18,-0.19,-2.05);
  duct(0.084,0.2,0.6,0.43,0.16,0.18,-0.61,0.43,-1.12,0.11,-1.56,-0.19,-2.05,0.19,-2.47,0.63,-2.18);
  duct(0.092,1.09,0.78,1.21,0.27,0.91,-0.51,1.31,-1.06,1.11,-1.55,1.41,-2.03,1.15,-2.35,0.63,-2.18);
  duct(0.098,0.6,-2.2,0.81,-2.68,0.46,-2.88,-0.09,-2.69,-0.47,-2.95);
  const h=0.016,nx=246,ny=428;
  const loops=contour(k=>{
    const x=k%nx*h-1.96,y=floor(k/nx)*h-3.32;
    let g=1;for(const sh of paths)g=sMin(g,sdf(sh,x,y),0.074);return g},nx,ny,-1.96,-3.32,h,
    (val,q)=>{for(let j=1;j<ny-1;j+=5)for(let k=j*nx;k<j*nx+nx-1;k++)if(val(k)<0!==val(k+1)<0)q.push(k)});
  for(const p of loops.sort((p,q)=>q.length-p.length))reteLoops.push(mkShape(thin(p,0.00065),reteLoops.length?0.119:0.28,0.019,true));
  return reteLoops}

// Space available to a cross section in the head, body or tail. Turn its
// lining back before it reaches the capsule or a duct cut along its length.
function profileRoom(o,x,y){
  const j=o.junction,X=j.sag?x/1000:abs(x)/1000,Y=y/1000,td=sdf(j.test,X,Y);
  let r=o.cv?mn(-sdf(j.epi,X,Y)-0.06,td):-td-0.42;
  if(Y<j.head[1]+4.5){
    const d=sdf(j.neck,X,Y);
    if(d<0.25){
      const A=X-j.head[0],B=Y-j.head[1],f=sdf(j.net[0],A*j.a+B*j.b,B*j.a-A*j.b);
      const q=o.cv?mn(f-0.077,mn(td-0.03,-sdf(j.epi,X,Y)-0.19)):mn(f-0.089,d+0.13);
      r=mn(r,mx(d,q))}}
  // Outside the measured band the signed offset reads +band. Don't
  // interpolate that value with a negative offset at the far edge.
  if(o.cv&&Y>(j.sag?953:968)&&sdf(j.vas,X,Y)<1.65&&curveAt(o.cv,X,Y)){
    const c=o.cv,w=sstep(2.1,7.9,cvS);
    let n=abs(cvN);
    if(cvS<0.38){
      const u=X-c.pts[0],v=Y-c.pts[1];
      if(u*(c.pts[2]-c.pts[0])+v*(c.pts[3]-c.pts[1])<0)n=hyp(u,v)}
    r=mn(r,n-0.214-0.828*w)}
  return 1000*r}

function mediastinumTestis(x,y,px,d,o){
  const X=o.sag?x/1000:abs(x)/1000,Y=y/1000,A=X-o.head[0],B=Y-o.head[1];
  const u=A*o.a+B*o.b,v=B*o.a-A*o.b,net=o.net;
  let sh=net[0],f=sdf(sh,u,v);
  for(let i=1;i<net.length;i++){
    const hole=net[i];
    if(u<hole.bx0-0.12||u>hole.bx1+0.12||v<hole.by0-0.12||v>hole.by1+0.12)continue;
    const g=-sdf(net[i],u,v);if(g>f){f=g;sh=net[i]}}
  const eff=sstep(0.62,0.06,v),ep=sstep(-1.29,-1.98,v);
  const t=f<0.105?sarc(sh,u,v)*1000:0;
  // Low cuboidal rete lining, then alternating tall ciliated and short
  // absorptive cells. The height varies on the luminal side of the ductule.
  const scallop=0.5+0.5*sin(t*TAU/115+sin(t/74)),tall=eff*sstep(0.14,0.89,scallop);
  const height=mix(9+eff*3+16*tall,47,ep),base=mix(9,23,eff)+13*ep;
  const g=f*1000-base+height;
  gOrg=ep>0.5?'Epididymis':eff>0.5?'Efferent ductules':f<0.033?'Rete testis':'Testis';
  if(g<height){
    if(g<0){
      if(ep>0.5&&g> -11){gLab='Stereocilia';oE+=0.28+0.11*det(px,0.6,2)*sin(t*4);return}
      if(tall>0.65&&g> -5){gLab='Cilia';oE+=0.18+0.08*sin(t*TAU);return}
      gLab=ep>0.5?'Spermatozoa in the lumen':'Lumen';
      if(ep)spermLumen(x,y,px,-g-11,0,ep);
      oE+=0.047*(1-ep);oH+=0.02*(1-ep);return}
    gLab=ep>0.5?'Pseudostratified epithelium':eff>0.5?(tall>0.65?'Ciliated columnar cells':'Absorptive cells'): 'Simple cuboidal epithelium';
    const k=floor(t/7.3),z=t-(k+0.5)*7.3,w=det(px,1.5,6);
    const h=height-g-(4.4+3*tall+10*ep)-1.2*(h2(k,0,1007)-0.5);
    let H=w?nucl(h,z,2.65+1.37*tall+ep,2.11,1,0,px,1.85,0.47):0;
    if(w&&ep>0.78&&h2(k,0,1008)<0.48)H=mx(H,nucl(height-g-3.5,z,2.2,2.5,1,0,px,1.9,0.21));
    oH+=0.062+mix(0.31-0.11*eff,H,w);oE+=0.48+0.065*tall;return}
  if(eff>0.5&&f*1000<base+12){gLab='Smooth muscle coat';smusL(t,f*1000,px);return}
  // The mediastinum is a thickening of the tunica. Carry the collagen
  // round the shoulders of the bridge where the ductules cross it.
  const td=sdf(o.test,x/1000,Y);
  if(td>0.03&&f>0.077&&sdf(o.epi,X,Y)<-0.19)return false;
  if(td< -0.44&&f>0.089&&d> -0.13)return false;
  const loose=td>0.03;
  gOrg=loose?'Epididymis':'Testis';gLab=loose?'Loose stroma':'Mediastinum testis';
  if(td> -0.42&&td<0&&d> -0.61){
    fibroD(x,y,px,0.85-0.36*sstep(0,-0.61,d),o.test,-td*1000);return}
  fibro(x,y,px,0.7-0.31*eff,1009)}

function vasDeferens(x,y,px,d,o){
  const X=o.sag?x/1000:abs(x)/1000,Y=y/1000,c=o.cv;
  if(!o.sag&&X<10.8&&Y<899)return false; // the ampulla takes over
  if(!curveAt(c,X,Y))return false;
  const s=cvS,n=cvN*1000,side=n<0?-1:1;
  const w=sstep(2.1,7.9,s),end=o.sag?sstep(c.L-4.2,c.L,s):0;
  let r=abs(n),t=(s*1000+145)*side;
  // A lengthwise cut through the last coil turns into a round profile.
  if(s<0.38||end){
    const last=s>1,j=last?c.pts.length-2:0,k=j+(last?-2:2);
    const u=X-c.pts[j],v=Y-c.pts[j+1],dx=c.pts[k]-c.pts[j],dy=c.pts[k+1]-c.pts[j+1],dot=u*dx+v*dy;
    if(dot<0){
      r=hyp(u,v)*1000;
      const theta=atan2(u*dy-v*dx,-dot);
      t=last?c.L*1000+145+103*(PI/2+theta):92*theta}
    else if(last){
      // The terminal tangent continues up to the half circle. Interpolating
      // the rounded tip across it would pinch the lumen at the join.
      const l=hyp(dx,dy),along=dot/l,w0=sstep(0.35,0,along);
      r=mix(r,1000*abs(u*dy-v*dx)/l,w0);
      t=mix(t,((c.L-along)*1000+145)*side,w0)}}
  let g=r-92-93*w+82*end;
  if(!o.sag&&X<12.22&&Y<897.67-0.43*(X-8.6)){
    const f=sstep(12.22,10.8,X);
    g=mix(g,1000*sdf(o.paired,X,Y),f);
    t=mix(t,vasCount(o.paired,X,Y),f)}
  return vasWall(x,y,px,s,t,g,w,end)}
function vasWall(x,y,px,s,t,g,w,end,amp=0){
  const coil=1-w,tm=42+68*w+30*amp,th=36+613*w-140*end-168*amp,outer=g-tm-th;
  if(outer>=44+54*w+2*amp)return false;
  if(s<2.3)gOrg='Epididymis';
  if(outer>=0){
    if(!w){gLab='Loose stroma';fibro(x,y,px,0.32,0);return}
    gLab='Adventitia';fibroL(t,g,px,0.47);return}
  if(g>=tm){vasMuscle(x,y,px,t,g,(g-tm)/th,w,th);return}
  // Low longitudinal folds and a tall pseudostratified lining. Stereocilia
  // shorten and the coat thickens as the cauda gives way to the vas.
  const h=0.5+0.5*sin(t*TAU/790+0.55*sin(t/166));
  const z=g+mix(w*(1-end)*(18*h+52*h*h*h),amp?ampullaFold(t):0,amp);
  const height=32-10*coil-6*amp,fringe=(4+coil)*(1-amp);
  if(z< -fringe){
    if(coil>0){gLab='Spermatozoa in the lumen';spermLumen(x,y,px,-z-fringe,1,coil)}
    else gLab='Lumen';
    oE+=0.05*w+0.003*amp;return}
  if(z<0){gLab='Stereocilia';oE+=0.2+0.12*det(px,0.6,2)*sin(t*5.3+z*0.21);return}
  if(amp===1){ejLining(x,y,px,t,z,1);return}
  if(z<height){
    gLab='Pseudostratified epithelium';
    let H=0.26-0.096*amp;
    if(px<6){
      const k=floor(t/7.4),u=t-(k+0.5)*7.4;
      const a=nucl(z-height+mix(15-4*coil+(4-2*coil)*h2(k,0,1011),8.4+2*h2(k,0,1001),amp),u,4.55-0.4*amp,2.17+0.08*amp,1,0,px,1.8,0.4);
      const b=h2(k,1,1001)<0.65-0.17*amp?nucl(z-height+4-1.45*amp,u,2.21-0.66*amp,2.6,1,0,px,1.95,0.2):0;
      H=mix(H,mx(a,b),det(px,1.5,6))}
    oE+=0.51-0.04*amp+amp*det(px,1.5,6)*(0.05+0.08*sstep(4,0,z));oH+=0.05+H;return}
  gLab='Lamina propria';lamina(x,y,px)}
function vasMuscle(x,y,px,s,g,z,w,th){
  const far=1-det(px,1.5,5),a=0.24*w,b=1-0.27*w;
  if(z<a||z>b){
    gLab=z<a?'Inner longitudinal smooth muscle':'Outer longitudinal smooth muscle';
    smusCoat(s,g,px,(z<a?z:z-b)*th,(z<a?a-z:1-z)*th);oH-=0.007*far;oE-=0.053*far}
  else{if(px<CELL_PX&&mn(z-a,b-z)*th<5)cellEdge=true;gLab=w<0.1?'Smooth muscle coat':'Circular smooth muscle';smusX(x,y,px);oH-=0.044*far;oE-=0.098*far}}

// Both pelvic ducts pass medial to the seminal vesicles. The coronal cut
// catches the distal part of each vesicle, and crosses the urethra obliquely.
// Its crescent is the one already in the prostate (see prostate()).
function pelvicDucts(pro,sides){
  const branch=(p,r)=>mkShape(strokeP(p,r,0.13,true),0.56,0.032);
  const stem=branch([[15.28,893.08],[11.69,894.97],[8.48,896.37],[6.61,897.4],[5.4,898.72],
    [3.32,901.22],[1.87,903.64],[0.92,905.76],[0.74,906.64]],radS([0.185,0.185,0.185,0.185,0.263,0.376,0.295,0.25,0.226,0.199,0.172,0.163]));
  const lateral=branch([[13.97,897.8],[12.37,898.39],[10.09,898.7],[7.63,898.45],[5.44,898.65]],
    [0.48,0.39,0.31,0.26,0.235]);
  const sh=unite([stem,lateral],0.36,0.035,1.28,0.055,15.28,893.08);
  const sv=EL(18.23,896.46,6.51,2.6,-0.3,2);
  sides(m=>NEW(add('Ejaculatory duct',m(sh),1.06,coronalOutlet,{sex:1,pro,sv,duct:sh})));
  sides(m=>NEW(add('Seminal vesicle',m(sv),0,seminalVesicle,{sex:1,duct:m(sh)})));
  return sh}
// Continue the count of cells on the long shaft onto the confluence.
// The offsets match the shaft's two counts just before the join. Put the
// change of origin beyond the outlet, inside the urethral lumen.
function vasCount(sh,X,Y){
  const a=sarc(sh,X,Y);
  return a<37.5?a*1000+118580:(a-sh.L)*1000-118165}
function ampullaFold(t){
  const h=0.5+0.5*sin(t*TAU/640+0.7*sin(t*TAU/5140));
  return 42*h+69*h*h*h}
function coronalOutlet(x,y,px,d,o){
  const X=abs(x)/1000,Y=y/1000,D=d*1000;
  // The two branches run almost parallel. Keep the cut between them.
  const shaft=Y<897.67-0.43*(X-8.6);
  if(X>=10.8&&shaft)return false;
  const s=vasCount(o.duct,X,Y);
  if(X>8.6&&shaft){
    const amp=sstep(10.76,8.72,X);
    if(amp<0.5)gOrg='Ductus deferens';else gOrg='Ampulla of ductus deferens';
    return vasWall(x,y,px,10,s,D,1,0,amp)}
  if(Y>903.9){
    // Round the two lips at each opening. Scale the crescent's implicit
    // radius to micrometres along its normal before taking the union.
    const b=(Y-906.5-0.25*X*X)/0.45,u=hyp(X/2.3,b);
    if(b>0)return false;
    const raw=1000*(u-1)*u/(hyp(X/5.29-X*b/0.9,b/0.45)||1);
    if(D-raw>220)return false;
    const g=sMin(D,raw,220);
    if(raw<D)gOrg='Prostatic urethra';
    if(g<0){gLab='Lumen';oE+=0.05*sstep(0,180,raw-D);return}
    if(raw<D){
      if(u>1.22&&g>70)return false;
      uroOblique(x,y,px);return}
    if(g>=100)return false;
    ejLining(x,y,px,s,g,0);return}
  const side=sstep(5.35,7.96,X)*sstep(897.32,898.34,Y);
  const amp=(1-side)*sstep(898.93,897.5,Y);
  if(Y<898.64-mx(0,X-5.47)*0.32)gOrg='Ampulla of ductus deferens';
  else if(X>5.56)gOrg='Duct of seminal vesicle';
  const sv=X>10.6?sdf(o.sv,X,Y):2;
  let g=D,edge=1;
  if(sv< -0.9)return false;
  if(sv<0.52){
    const floorSV=1000*(sv+0.9);
    if(D-floorSV>440)return false;
    edge=sstep(435,-70,D-floorSV);g=sMin(D,floorSV,440);
    if(D>floorSV&&g<60)return false}
  const end=sstep(898.54,900.7,Y)*sstep(6.53,5.1,X);
  const tm=100+40*amp+35*side,th=(256+225*amp+75*side)*(1-end),coat=100*(1-end);
  const total=tm+th+coat,outer=side?sMin(D-total,sv*1000,465):D-total;
  if(outer>=0)return false;
  if(g>=tm*edge&&sv<0&&D-total>sv*1000-30)return false;
  if(g<tm*edge){
    const depth=g+amp*ampullaFold(s);
    if(depth<0){
      gLab='Lumen';const w=side*sstep(0.15,-0.85,sv);
      oE+=mix(0.053,0.25+0.2*vnoise(x/90,y/90,516),w);oH+=0.02*w;return}
    ejLining(x,y,px,s,depth,amp);return}
  if(outer>=-coat){
    if(sdf(o.pro,X,Y)<0){gOrg='Prostate';gLab='Fibromuscular stroma';prostateStroma(x,y,px);return}
    gLab='Adventitia';fibroL(s,g,px,0.5);return}
  vasMuscle(x,y,px,s,g,(g-tm*edge)/th,amp,th)}
