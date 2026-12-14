// ===== Shoulder and hip, coronal section =====
// Both sockets open laterally. In this section the glenoid is shallow and the acetabulum reaches well over the head of the femur.
// Lay out both sides of the articulation on circles about one centre, in mm. The angle runs up from the medial radius, through
// 90 degrees at the top. It is also the coordinate along the cartilage, so the columns stay normal to the surface through the turn.
// Off the bearing surface each outline leaves its circle independently. The labrum continues the socket, tapering to a free lip.
const BDG=PI/180;
function ballArc(J,r,a,b){
  const P=[],n=Math.ceil((b-a)/6);
  for(let i=0;i<=n;i++){
    const u=mix(a,b,i/n),v=u*BDG;
    // The fovea capitis, just below the equator, where the ligament enters the head.
    const R=J.hip&&r===J.r?r-1.8*bump(u,-14,13):r;
    P.push([J.x-R*cos(v),J.y-R*sin(v)])}
  return P}
function ballShape(P,band,h){return mkShape(crSpline(P,true,0.38),band,h)}

// A continuous outline from the old iliac wing into the roof and medial wall of the acetabulum. Keep the wing on its own
// lattice up to where it widens, beside the sigmoid colon. The fossa below the lunate surface holds the fat pad and ligament.
function hipSocket(J){
  const P=strokeP([[146,812],[132,848],[110,876]],[5,7,10]),W=mkShape(P,4);
  let i=0,k=P.length-2;while(P[i+1]<869.5)i+=2;while(P[k+1]<861)k-=2;
  const Q=[[P[i-2],P[i-1]],[P[i],P[i+1]],[101.1,871.2],[98.4,873.1],[92,875.1],[84,877.8],
    [76,881.3],[70.5,887.9],[67.2,896],[65.8,904.6],[65.9,914.5],[68.3,925.2],[70.8,932.6],[75.5,936.7],
    [80.5,936.5],[81.8,933.2],[79.8,928.7],[76,924.6],[72.1,919.5],[70.1,913.5],[70,908],[71.6,903],[73.9,899.9],
    ...ballArc(J,J.r+J.gap,28,118),[113.3,886.5],[116.5,883.5],[120.5,878.5],[125,872],[129,866.6],[P[k],P[k+1]],[P[k+2],P[k+3]]];
  const section=crSpline(Q,false,0.45);
  return mkShape(P.slice(0,i-2).concat(section,P.slice(k+4)),4,W.h,false,[W.x0,W.y0])}

function ballPlan(hip){
  const J=hip?{hip,x:98.7,y:909.5,r:22.5,gap:4,cut:990,lo:28,hi:118,wall:2.5}:
              {hip,x:189.5,y:352.5,r:21,gap:3.1,cut:414,lo:-34,hi:42,wall:1.4};
  // From the head round the anatomical neck, greater tubercle or trochanter and down the shaft. At the hip the neck runs
  // down and out at about 40 degrees to the horizontal. The lesser trochanter projects medially below it.
  J.head=ballShape(hip?[
    ...ballArc(J,J.r,-62,150),[119.6,901.6],[121.4,906],[125.7,910.9],[129.4,913.1],[131.7,911.1],[134,906.1],
    [137.6,902.9],[142.3,903.4],[146.5,908.1],[149,916.3],[149.2,924.5],[147.2,933],[144.8,943],[143.4,954],
    [142.7,965],[142,975],[141.5,985],[140.6,996],[139.5,1005],[110,1005],[109.1,996],[109.9,985],[110.6,975],
    [110.1,966],[107.6,958.8],[103.4,955.3],[102.7,952.3],[105.4,948.6],[105.1,942.7],[102.1,937.1],[97.1,932.9],[91.7,930.7]]:[
    ...ballArc(J,J.r,-53,113),[199.5,334.2],[201.6,334.4],[204.3,333.6],[207.8,334.2],[211.8,337.3],
    [215.3,343.1],[217,350],[217.5,359],[217.4,368],[217.6,379],[217.9,391],[217.8,403],[217.3,415],
    [216.5,427],[189,427],[187.9,415],[186.8,403],[185.3,392],[183.8,382],[181.8,375.6],[179.3,371.7]],5,0.32);
  J.cup=hip?hipSocket(J):ballShape([
    ...ballArc(J,J.r+J.gap,J.lo,J.hi),[170.2,334.5],[167.3,333.7],[161.4,335],[154.5,338.4],[146.1,340.9],
    [138.9,342],[134,345],[135.4,348.2],[142.3,349.1],[147.8,350.6],[150.4,354.1],[151.6,358.4],[150.9,363.2],
    [150.2,368.2],[149,372.7],[151.3,374.6],[155.2,372.7],[160,370],[165.3,369],[169,368]],4,0.26);
  // The outer surface of the capsule. The ends lie in the bones. Below the humeral head the slack capsule hangs in a pouch.
  J.cap=ballShape(hip?[
    [102,877],[112.8,880.3],[117.5,884.6],[122.2,891.4],[126.8,901.2],[131.6,910.3],[136,916],[125,937],
    [107,949],[100.5,942.4],[94,938.5],[86.7,936.1],[78.8,934],[72.2,927.7],[68.1,911.4],[72.8,891.2],[85,881.9]]:[
    [159.5,341],[165.1,333.7],[171.7,331.8],[180.2,328.6],[187.9,327.3],[193.4,327.7],[198.3,329.5],
    [202.9,333.3],[206,340],[201,361],[189.3,376.5],[183.7,379.5],[179.4,379.9],[174.6,377.6],
    [168.1,372.5],[162,369.3],[159.2,359]],3.5,0.24);
  // In the shoulder the section crosses the glenoid labrum twice. At the hip it crosses the acetabular labrum above
  // and the transverse acetabular ligament across the notch below. The inner edges lie against the cartilage of the head.
  J.lip=ballShape(hip?[[108,884.5],[109.5,886.9],[111.1,888.3],[113,889.7],[115.1,891.5],[117.5,893.7],
    [118.7,894.1],[118.4,891.3],[116.7,886.4],[114.4,883.9],[111.1,883.3]]:
    [[167,334.5],[169.6,337],[171.9,338.7],[173.4,336.9],[175.3,335.2],[177.2,333.8],[178.7,332.7],[176.6,332.1],[172.2,332.9]],2,0.15);
  J.low=ballShape(hip?[[74.8,923],[77.7,922.3],[80.6,925],[83.9,928.3],[86.6,930.7],[85.9,932.5],[82.2,933],[78,930.1]]:
    [[165.3,367.5],[168.2,365.5],[170.4,364.5],[172.4,367.4],[174.5,369.7],[175.5,371],[173,371.2],[169.2,370.2]],2,0.15);
  if(hip){
    J.lig=ballShape([[80.1,912.8],[77.6,912.7],[75.9,915.2],[75.5,918.4],[73.8,921.4],[72.2,924.7],
      [76.1,926.5],[78.3,924.1],[78.9,921.4],[78.8,918.6],[80.5,916.7]],2,0.12);
  }
  ballSoft(J);
  return J}

// Thickness of the covering on each bone. Shoulder cartilage is thicker centrally on the head and peripherally on
// the glenoid. At the hip the bearing surface is a crescent. The acetabular fossa and the fovea have no cartilage.
function headCart(J,a){
  return J.hip?(1.65+0.55*bump(a,89,64))*sstep(-60,-53,a)*sstep(148,138,a)*sstep(8,15,abs(a+14)):
    (1.22+0.62*bump(a,4,62))*sstep(-53,-45,a)*sstep(110,101,a)}
function cupCart(J,a,t,space){return mx(0,space-0.065-t)*sstep(J.lo,J.lo+4,a)*sstep(J.hi,J.hi-4,a)}

// Use the old shaft, on its original grid, below the new end. Cut it off well inside the new, slightly wider outline.
// The new end is drawn first. Its last 10 mm blend back into the shaft's actual distance field, so even the inner
// edge of the cortex runs through, and there is no extra work for a tile further down the limb.
function ballEnd(J,o){
  const sh=o.sh,cut=J.cut-22;
  for(let j=0;j<sh.ny;j++){
    const dy=cut-(sh.y0+j*sh.h);if(dy<=-sh.band)break;
    for(let i=j*sh.nx;i<(j+1)*sh.nx;i++)sh.d[i]=mx(sh.d[i],mn(dy,sh.band))}
  sh.by0=cut;
  NEW(add(o.name,J.head,0,ballBone,{J,shaft:sh}));
  ORG.splice(ORG.indexOf(o),0,ORG.pop())}

function ballBone(x,y,px,d,o){
  const J=o.J,X=x/1000,Y=y/1000,hip=J.hip,head=!!o.shaft;
  let dep=-d,ct=hip?1.5:1.1,red=hip?0.85:0.7,tr=1,sh=o.sh;
  if(head){
    if(Y>=J.cut)return false;
    if(Y>J.cut-10){dep=mix(dep,-sdf(o.shaft,X,Y),sstep(J.cut-10,J.cut,Y));if(dep<=0)return false;sh=o.shaft}
    const u=hip?(Y-875)/390:(Y-316)/301,m=sstep(0.1,0.3,u);
    ct=mix(1,hip?5:3.4,m);tr=1-0.92*m;red=hip?0.3:0.25}
  let plate=false;
  if(dep<1.6){
    const dx=J.x-abs(X),dy=J.y-Y,a=atan2(dy,dx)/BDG,t=headCart(J,a);
    plate=(head?t:cupCart(J,a,t,J.gap))>0&&abs(hyp(dx,dy)-J.r-(head?0:J.gap))<2;
    // No periosteum under the cartilage, along the intracapsular neck or in the acetabular fossa.
    if(dep<0.07&&(plate||sdf(J.cap,X,Y)<0))dep+=0.07;
    else if(head&&dep<0.07)for(const tendon of J.tendons)if(sdf(tendon[1],abs(X),Y)<0){dep+=0.07;break}}
  if(hip&&!head&&Y>876)gOrg=Y>927?'Ischium':'Acetabulum';
  if(!hip&&!head&&abs(X)>157)gOrg='Glenoid of scapula';
  // The neck and trochanters share the head's marrow. Only the label changes across these landmarks.
  if(head){
    if(hip){
      if((abs(X)-J.x)*0.74+(Y-J.y)*0.67<9)gOrg='Femoral head';
      else if(abs(X)>131&&Y<934)gOrg='Greater trochanter';
      else if(abs(X)<110&&Y>946&&Y<960)gOrg='Lesser trochanter';
      else if(Y<943&&abs(X)<132)gOrg='Femoral neck'}
    else if(Y<369)gOrg=abs(X)>201&&Y<354?'Greater tubercle':'Humeral head'}
  bone(x,y,px,dep,ct,red,tr,sh);
  if(plate&&gLab==='Cortical bone')gLab='Subchondral bone'}

function ballJoint(x,y,px,d,o){
  const J=o.J,X=x/1000,Y=y/1000,U=abs(X),dx=J.x-U,dy=J.y-Y,r=hyp(dx,dy),a=atan2(dy,dx)/BDG;
  const dh=sdf(J.head,X,Y),ds=sdf(J.cup,X,Y),hip=J.hip;
  const t0=headCart(J,a),th=r<J.r+3?t0:0,ts=r<J.r+J.gap+1?cupCart(J,a,t0,dh+ds):0;
  // Use the measured separation dh + ds for the outer cartilage, including the small departure from a circle
  // where a rim turns away. The narrow fluid cleft is only 65 um across. Give it its share of a pixel even from far off.
  const gh=dh-th,gs=ds-ts,gap=gh+gs;
  if(gh<0||gs<0||(gap<0.4&&th>0&&ts>0)){
    const head=gh<gs,t=head?th:ts,cov=line(abs(gh-gs)*500,gap*500,px);
    if(t>0&&(gh<0||gs<0||cov>0)){
      artCart((a*BDG*(J.r+(head?0:J.gap))+(head?80:280))*1000,mx(0,head?-gh:-gs)*1000,t*1000,px,true);
      if(cov>0){oE=mix(oE,0.015,cov);oH*=1-cov;if(cov>0.5)gLab='Joint cavity'}
      return}}
  // Continue the cleft where a labrum takes over from the socket and beside the ligament, up to the bare fovea.
  if(th>0&&gh<0.065){gLab='Joint cavity';oE+=0.015;return}
  const lip=sdf(J.lip,X,Y),low=sdf(J.low,X,Y);
  if(lip<0||low<0){
    // As at the annular ligament of the elbow, the section crosses the collagen bundles.
    if(hip&&low<0){annularT(x,y,px);gLab='Transverse acetabular ligament';return}
    gOrg=hip?'Acetabular labrum':'Glenoid labrum';gLab='Fibrocartilage';meniscusT(x,y,px,mx(0,-d-J.wall));return}
  const lig=hip?sdf(J.lig,X,Y):10;
  if(lig<0){
    gOrg='Ligament of head of femur';
    ligamentT(y*0.96-abs(x)*0.28,abs(x)*0.96+y*0.28,px,mn(dh,ds),'Ligamentum teres');return}
  const deep=-d-J.wall;
  if(deep<0){gLab='Joint capsule';fibroP(x,y,px,0.82,o.sh,-d*1000);return}
  // The lining reflects from the capsule onto the bare neck. Folds of loose vascular tissue and fat fill the
  // recesses, leaving a cleft facing the cartilage. The ligament of the head has a sleeve of synovium.
  if(lig<0.055){synovium(x,y,px,0.055-lig);return}
  const width=hip?0.35+0.45*sstep(111,125,U):0.36+0.95*bump(a,-57,18);
  const fold=sMax(gh-width,0.22-deep,0.25);
  // Keep the pattern of fat lobules in these broad folds even from far off. Only the individual cell outlines fade.
  if(fold>0){synovium(x,y,px,fold,true);return}
  if((th===0&&dh<0.026)||(ts===0&&ds<0.026)){synovium(x,y,px,0);return}
  gLab='Joint cavity';oE+=0.015}

// The cuff under the acromion, and the abductors over the hip. Each tendon has a centre line of its own for
// the direction of the collagen and the rows of tenocytes. The muscle bellies give way to the fascia under the skin.
function ballSoft(J){
  J.tendons=[];J.muscles=[];
  const tendon=(name,P,C,bursa)=>J.tendons.push([name,ballShape(P,1.3,0.2),mkCurve(crSpline(C,false,0.55),5,0.35),bursa]);
  const belly=(name,P,a)=>J.muscles.push([name,ballShape(P,1.1,0.48),a]);
  if(!J.hip){
    J.ac=ballShape([[157.5,310],[162,310.4],[171,311.6],[180,313.4],[187,315.9],[193.3,319.1],[195.5,321.8],
      [193.3,323],[186.4,322.3],[178,322.7],[170,322],[162,320.1],[157.6,318.1],[156.2,316.4],[157.1,314],[157.4,311.9]],2.8,0.19);
    // Loose tissue between the roof and bursa, and in the angle between capsule and cuff.
    J.pad=ballShape([[165,320],[172,318],[190,320],[196,324],[192,326],[180,331],[170,335],[162,335.6],[166,330],[169,326]],1,0.22);
    J.acj=ballShape([[152,306.9],[156.8,308.1],[160.5,310.7],[161,316.9],[158.5,319.1],[154.7,317.8],[151,315.6]],2,0.14);
    tendon('Supraspinatus tendon',[[146.5,331.4],[155,330],[165,327.2],[175,324.7],[183,323.6],[190,323.8],
      [196.8,325.5],[203.3,328.4],[209,332.3],[213,336.8],[214.5,342],[210,342.6],[204,336.2],[198.4,331.3],
      [190,328.2],[183,329],[175,331.3],[164,332.1],[154,332.4]],
      [[141,332],[155,331],[169,329],[182,326.4],[190,326],[198,328.4],[205,332.4],[211,338],[217,346]],true);
    belly('Supraspinatus',[[118,320],[131,313.3],[154,313.9],[167,317.4],[181.8,324.5],[178,328.2],
      [172,334.9],[160,340],[146,345],[133,341],[126,337],[116,330]],91);
    belly('Deltoid',[[176,318],[193,311.6],[218,320],[237,349],[246,398],[244,427],[232,446],[218.9,462],
      [215.4,467],[214,435],[211,387],[208,350],[197,333.7],[182,326]],-7);
  }else{
    tendon('Gluteus minimus tendon',[[132.4,876.5],[134.3,882],[136.2,892],[138,903.9],[136,909],[132.7,912.6],
      [131,908.9],[131.2,899.2],[131.8,888]],[[133,870],[133.7,887],[134,900],[135.1,911],[134.7,917]],false);
    tendon('Gluteus medius tendon',[[154.1,871],[155.1,884.8],[154.3,900],[152.9,912.1],[149.3,922.5],
      [146.4,923],[145.7,913.2],[148.2,903.1],[151.3,890]],[[155,865],[153.3,885],[151,900],[148.8,913],[147,928]],false);
    belly('Gluteus minimus',[[147,826],[151.4,842],[149.2,866],[142.2,886.4],[137.2,903.5],[131.7,914.3],
      [119,893],[112.5,881],[128.2,853]],-13);
    belly('Gluteus medius',[[144,811],[156,809],[171,830],[178,853],[177,876],[168,892],[156.1,913.5],
      [148.4,925],[142.6,915],[134.9,906.4],[140,870]],-10)}
}
function ballMuscle(x,y,px,d,o){
  wallAt(x,y,x/1000,y/1000);
  if(-gDb*1000<wSk+wFt+WFW)return false;
  hMuscle(x,y,px,d,o)}
function ballTendon(x,y,px,d,o){
  const X=x/1000,Y=y/1000,U=abs(X);
  if(!curveAt(o.cv,U,Y))return false;
  if(d>=0){
    // A synovial bursa on the upper face of the cuff, continuous round the tubercle under the deltoid.
    const w=0.62*sstep(166,171,U)*sstep(342,338,Y);
    if(cvN<0||d>=w)return false;
    gOrg='Subacromial bursa';
    const b=abs(d-w/2)+0.2-w/2;
    if(b<=0){gLab='Bursal cavity';oE+=0.015;return}
    synovium(x,y,px,mn(b,0.16));return}   // thin fibrous subintima, without a strip of fat against the tendon
  ligamentT(cvS*1000,cvN*1000,px,sdf(o.head,X,Y),'Tendon')}
// A small plane joint at the tip of the clavicle. Both articular faces carry fibrocartilage.
function acBone(o,other,cap,ct,red){
  const sh=o.sh;
  o.fn=(x,y,px,d)=>{
    const X=x/1000,Y=y/1000,joint=d>-1.4&&sdf(cap,X,Y)<0;
    bone(x,y,px,-d+(joint?0.07:0),ct,red,1,sh);
    if(joint&&gLab==='Cortical bone'&&sdf(other,X,Y)+d<2.75)gLab='Subchondral bone'}}
function acJoint(x,y,px,d,o){
  const X=x/1000,Y=y/1000,dc=sdf(o.cl,X,Y),da=sdf(o.ac,X,Y),w=da+dc;
  const t=0.5*(mn(w,2.3)-0.065)*sstep(2.75,2.3,w),g=mn(da,dc)-t;
  if(g<0){gLab='Fibrocartilage';meniscusT(x,y,px,9);return}
  if(d>-0.65){gLab='Joint capsule';fibroP(x,y,px,0.8,o.sh,-d*1000);return}
  if(g>0.12){synovium(x,y,px,g-0.12);return}
  gLab='Joint cavity';oE+=0.015}

// Both sides share the same distance grids. The wing of the ilium was already an organ in the coronal plan.
// All other new entries use NEW to leave the seeds of organs further down the list alone.
function addBallJoints(hip,shafts,clav){
  const plan=ballPlan(hip);
  for(const s of [1,-1]){
    const J=Object.assign({},plan);
    if(s<0)for(const key of ['head','cup','cap','lip','low','lig'])if(J[key])J[key]=mirS(J[key]);
    ballEnd(J,shafts[s]);
    const cup=add(hip?'Ilium':'Scapula',J.cup,0,ballBone,{J});
    if(!hip)NEW(cup);
    NEW(add(hip?'Hip joint':'Glenohumeral joint',J.cap,0,ballJoint,{J}));
    const side=sh=>s<0?mirS(sh):sh;
    if(!hip){
      const ac=side(J.ac),cap=side(J.acj),cl=clav[s].sh;
      acBone(clav[s],ac,cap,1.3,0.8);
      acBone(NEW(add('Acromion',ac,0,null)),cl,cap,1,0.7);
      NEW(add('Acromioclavicular joint',cap,0,acJoint,{ac,cl}))}
    for(const [name,sh,cv,bursa] of J.tendons)
      NEW(add(name,side(sh),bursa?0.65:0,ballTendon,{cv,bursa,head:J.head}));
    if(!hip)NEW(add('Subacromial space',side(J.pad),0,(x,y,px)=>{
      gLab='Loose connective tissue';fibro(x,y,px,0.46,759)}));
    for(const [name,sh,angle] of J.muscles)
      NEW(add(name,side(sh),0,ballMuscle,{cx:s*sin(angle*BDG),sx:cos(angle*BDG)}))}}
