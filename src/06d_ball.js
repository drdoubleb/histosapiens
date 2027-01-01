// ===== Shoulder and hip, coronal section =====
// Both sockets open laterally. In this section the glenoid is shallow and the acetabulum reaches well over the head of the femur.
// Lay out both sides of the articulation on circles about one centre, in mm. The angle runs up from the medial radius, through
// 90 degrees at the top. It is also the coordinate along the cartilage, so the columns stay normal to the surface through the turn.
// Off the bearing surface each outline leaves its circle independently. The labrum continues the socket, tapering to a free lip.
// The upper shaft points towards x 140 at the level of the head. Ease its lateral shift out above the knee.
// At and below the knee the grid and all the distances used for the condyles stay put.
function femurLean(y){const h=mx(0,1168-mx(940,y));return 0.000142*h*h}
const BDG=PI/180;
function ballArc(J,r,a,b){
  const P=[],n=Math.ceil((b-a)/6);
  for(let i=0;i<=n;i++){
    const u=mix(a,b,i/n),v=u*BDG;
    // The fovea capitis, just below the equator, where the ligament enters the head.
    const R=J.hip&&r===J.r?r-1.8*bump(u,-14,13):r;
    P.push([J.x-R*cos(v),J.y-R*sin(v)])}
  return P}
function ballShape(P,band,h,lat){return mkShape(crSpline(P,true,0.38),band,h,false,lat)}

// A continuous outline from the old iliac wing into the roof and medial wall of the acetabulum. Keep the wing on its own
// lattice up to where it widens, beside the sigmoid colon. The fossa below the lunate surface holds the fat pad and ligament.
const WNP=[[146,812],[132,848],[110,876]],WNR=[5,7,10];   // the iliac wing as a stroke: its course and how thick it is
function hipSocket(J){
  const P=strokeP(WNP,WNR),W=mkShape(P,4);
  let i=0,k=P.length-2;while(P[i+1]<869.5)i+=2;while(P[k+1]<861)k-=2;
  const Q=[[P[i-2],P[i-1]],[P[i],P[i+1]],[101.1,871.2],[98.4,873.1],[92,875.1],[84,877.8],
    [76,881.3],[70.5,887.9],[67.2,896],[65.8,904.6],[65.9,914.5],[67.2,923.7],[68,933],[68.1,941],[69.4,946.9],[72.6,949.2],
    [77.5,947.8],[81,943.2],[81.9,937.5],[81.2,932.2],[79.8,928.7],[76,924.6],[72.1,919.5],[70.1,913.5],[70,908],[71.6,903],[73.9,899.9],
    ...ballArc(J,J.r+J.gap,28,118),[113.3,886.5],[116.5,883.5],[120.5,878.5],[125,872],[129,866.6],[P[k],P[k+1]],[P[k+2],P[k+3]]];
  const section=crSpline(Q,false,0.45);
  return mkShape(P.slice(0,i-2).concat(section,P.slice(k+4)),4,W.h,false,[W.x0,W.y0])}

function ballPlan(hip){
  const J=hip?{hip,x:98.7,y:909.5,r:22.5,gap:4,cut:990,lo:28,hi:118,wall:2.5}:
              {hip,x:189.5,y:352.5,r:21,gap:3.1,cut:414,lo:-34,hi:42,wall:1.4};
  // From the head round the anatomical neck, greater tubercle or trochanter and down the shaft. At the hip the neck runs
  // down and out at about 47 degrees to the horizontal. The lesser trochanter projects medially below it.
  J.head=ballShape(hip?[
    ...ballArc(J,J.r,-62,150),[119.6,901.6],[121.5,907.8],[127,914.3],[133.1,920.4],[136.8,921.5],
    [139.1,918.7],[141.2,912.2],[145.4,907.3],[150.6,906.1],[155,908.6],[158.7,915.5],[159.7,923.6],[158.5,931.5],
    [155,940.6],[151.8,950.5],[149.6,962],[147.25,974],[145.42,988],[143.1,1005],[112.38,1005],[114.33,990],[115.7,977.5],
    [115,970.5],[111.3,966.4],[110.4,962.5],[112,958.6],[112.6,953.9],[110.1,948.3],[105.9,943.2],[99,936.5],[93.8,932.5]]:[
    ...ballArc(J,J.r,-53,113),[199.5,334.2],[201.6,334.4],[204.3,333.6],[207.8,334.2],[211.8,337.3],
    [215.3,343.1],[217,350],[217.5,359],[217.4,368],[217.6,379],[217.9,391],[217.8,403],[217.3,415],
    [216.5,427],[189,427],[187.9,415],[186.8,403],[185.3,392],[183.8,382],[181.8,375.6],[179.3,371.7]],5,0.32);
  // The blade ends lateral to the first rib, leaving room for muscle on its costal face.
  // Retain the original scapular grid so moving the medial border leaves the glenoid unchanged.
  J.cup=hip?hipSocket(J):ballShape([
    ...ballArc(J,J.r+J.gap,J.lo,J.hi),[170.2,334.5],[167.3,333.7],[161.2,334.9],[154,337.2],[146,338.8],[138.4,338.3],
    [133.1,334.2],[129.8,328.9],[127.3,323.9],[125.5,321.9],[124.1,321.5],[123.7,322.4],[124.6,324.9],
    [126.5,329.9],[129,336.1],[132.7,341.6],[140.3,345.7],[145.9,350],[148,355],
    [148.1,361.6],[146,369.8],[146.5,374.9],[150.4,374.1],[157.9,370.7],[165.3,369],[169,368]],4,0.26,[106.1968,317.0633959429002]);
  // The outer surface of the capsule. The ends lie in the bones. Below the humeral head the slack capsule hangs in a pouch.
  J.cap=ballShape(hip?[
    [102,877],[112.8,880.3],[117.5,884.6],[122.2,891.4],[128.8,901.5],[135.1,911.5],[141.8,917.5],[144,925],[131,946],
    [113.2,955.8],[106,947.4],[100.8,942.9],[94,938.5],[86.7,936.1],[78.8,934],[72.2,927.7],[68.1,911.4],[72.8,891.2],[85,881.9]]:[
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
  const end=NEW(add(o.name,J.head,0,ballBone,{J,shaft:sh}));
  ORG.splice(ORG.indexOf(o),0,ORG.pop());
  if(J.hip&&J.head.bx0>0){
    NEW(add('Femoral neck',J.head,2.8,hipFracture,{path:'hip-fracture',end}));
    ORG.splice(ORG.indexOf(end),0,ORG.pop())
  }
}

function ballBone(x,y,px,d,o){
  const J=o.J,X=x/1000,Y=y/1000,hip=J.hip,head=!!o.shaft;
  let dep=-d,ct=hip?1.5:1.1,red=hip?0.85:0.7,tr=1,sh=o.sh;
  if(head){
    if(Y>=J.cut)return false;
    if(Y>J.cut-10){dep=mix(dep,-sdf(o.shaft,X,Y),sstep(J.cut-10,J.cut,Y));if(dep<=0)return false;sh=o.shaft}
    const u=hip?(Y-875)/390:(Y-316)/301,m=sstep(0.1,0.3,u);
    ct=mix(1,hip?5:3.4,m);tr=1-0.92*m;red=hip?0.3:0.25;
    // Keep trabeculae inside the lesser trochanter. The thick shaft cortex begins below its base.
    if(hip&&Y>938&&Y<980){const w=sstep(938,952,Y)*sstep(980,967,Y)*sstep(128,116,abs(X));
      ct=mix(ct,0.85,w);tr=mix(tr,1,w)}}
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
      else if(abs(X)>139&&Y<938)gOrg='Greater trochanter';
      else if(abs(X)<119&&Y>951&&Y<973)gOrg='Lesser trochanter';
      else if(Y<953&&abs(X)<139)gOrg='Femoral neck'}
    else if(Y<369)gOrg=abs(X)>201&&Y<354?'Greater tubercle':'Humeral head'}
  bone(x,y,px,dep,ct,red,tr,sh);
  if(plate&&gLab==='Cortical bone')gLab='Subchondral bone'}

// The acetabular fossa and the fold beside the neck can span many tiles. If every point is in the
// fatty subintima, go straight to its cells. R bounds the change of any distance field over the tile
// (see cull). Bound the angle too, so neither surface of the lunate cartilage can enter it.
function hipTile(o,X,Y,R){
  o.fn=ballJoint;
  if(R>1.5)return;
  const J=o.J,U=abs(X),dx=J.x-U,dy=J.y-Y,r=hyp(dx,dy);
  if(r<=R||sdf(J.cap,X,Y)+R>=-J.wall||sdf(J.lig,X,Y)<=R+0.055||
     sdf(J.lip,X,Y)<=R+0.4||sdf(J.low,X,Y)<=R)return;
  const a=atan2(dy,dx)/BDG,da=Math.asin(R/r)/BDG;
  if(a+da>=J.lo&&a-da<=J.hi)return;
  // Below 28 degrees the covering is at most 1.66 mm. Above 118 it only gets thinner.
  const t=a<J.lo?1.66:headCart(J,a-da);
  if(sdf(J.head,X,Y)-R>t+hipWidth(U+R)+0.16)o.fn=hipPad}
function hipWidth(u){return 0.35+0.45*sstep(111,125,u)}
function hipPad(x,y,px){synovium(x,y,px,1,true)}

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
      artCart((a*BDG*(J.r+(head?0:J.gap))+(head?80:280))*1000,mx(0,head?-gh:-gs)*1000,t*1000,px);
      if(cov>0){oE=mix(oE,0.015,cov);oH*=1-cov;if(cov>0.5)gLab='Joint cavity'}
      return}}
  // Continue the cleft where a labrum takes over from the socket and beside the ligament, up to the bare fovea.
  if(th>0&&gh<0.065){gLab='Joint cavity';oE+=0.015;return}
  const lip=sdf(J.lip,X,Y),low=sdf(J.low,X,Y);
  // Where a lip blends into the capsule, keep or drop a whole bundle of fibrocartilage
  // by its centre in the same tessellation as meniscusT. The free margin still follows the head.
  const rim=hip||lip<low?J.lip:J.low;
  let edge=hip?lip:mn(lip,low);
  if(abs(edge)<0.18&&gh>0.08){
    voro(x,y,110,0.8,681);
    edge=mix(edge,sdf(rim,(x-vDx)/1000,(y-vDy)/1000),sstep(0.08,0.4,gh))}
  if(edge<0||hip&&low<0){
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
  const width=hip?hipWidth(U):0.36+0.95*bump(a,-57,18);
  const fold=sMax(gh-width,0.22-deep,0.25);
  // Keep the pattern of fat lobules in these broad folds even from far off. Only the individual cell outlines fade.
  if(fold>0){synovium(x,y,px,fold,true,edge<0.4?rim:null);return}
  if((th===0&&dh<0.026)||(ts===0&&ds<0.026)){synovium(x,y,px,0);return}
  gLab='Joint cavity';oE+=0.015}

// The cuff under the acromion, and the abductors over the hip. Each tendon has a centre line of its own for
// the direction of the collagen and the rows of tenocytes. The muscle bellies give way to the fascia under the skin.
function ballSoft(J){
  J.tendons=[];J.muscles=[];
  const tendon=(name,P,C,bursa)=>J.tendons.push([name,ballShape(P,1.3,0.2),mkCurve(crSpline(C,false,0.55),5,0.35),bursa]);
  const belly=(name,P,a,end)=>J.muscles.push([name,ballShape(P,end?8:1.1,0.48),a,end]);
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
    // The belly arises along the floor of the supraspinous fossa. Its medial end tapers onto the blade.
    belly('Supraspinatus',[[124.04,321.8],[127.3,317.9],[133.3,314.7],[143.7,312.5],[156,314.6],[167,317.4],[181.8,324.5],
      [178,328.2],[172,334.9],[160,340],[145,343],[132.5,336.4],[129.2,329.3],[127.3,325.3]],91);
    // Two partial muscle profiles on the costal side of the blade. Subscapularis arises on
    // the scapula. The upper slips of serratus anterior run from ribs 1 and 2 to its medial border.
    belly('Subscapularis',[[124.9,323.1],[127.4,327.8],[131.4,336.5],[137.5,341.5],[145.9,346.2],
      [150.7,354.4],[148.3,364.8],[146.1,359.4],[144.1,353],[140.4,348.9],[133.2,344.8],
      [128.1,340.1],[124.2,333.3],[122.7,327.7],[123.5,324.8]],82);
    belly('Serratus anterior',[[116.7,326.7],[120.2,324.1],[124.5,322.1],[125.7,327],[130.3,335.3],[136.8,341.5],
      [144.8,347.2],[146.7,354.9],[144.8,358.1],[140.2,362.2],[136.5,358.1],[133.6,351.6],
      [130.5,345.7],[126.5,340.2],[122.7,335.6],[117.7,332.1]],-32);
    // At the deltoid tuberosity the insertion is fibrous, along the lateral cortex of the shaft.
    tendon('Deltoid tendon',[[225.4,434],[221.6,447],[219.8,458],[217.9,467],[215.1,474.5],[214.1,465.4],
      [215.3,456.7],[219.9,444.7]],[[229,425],[224.6,435.5],[220.4,447],[217.6,458],[215.8,468],[215,477]],false);
    belly('Deltoid',[[176,318],[193,311.6],[218,320],[237,349],[246,398],[243,420],[233.2,438],
      [223.5,450.6],[217.4,464.2],[213.4,468.2],[214,435],[211,387],[208,350],[197,333.7],[182,326]],-10,414);
  }else{
    tendon('Gluteus minimus tendon',[[137.2,877.4],[140.6,887],[143.5,898],[145,907.8],[143,914.5],[139,918.1],
      [138.2,912.7],[138.5,903.2],[137.7,889.6]],[[135.7,871],[139.6,889],[141,901],[142.1,912],[141.8,922]],false);
    tendon('Gluteus medius tendon',[[159.1,872.5],[161.8,885.7],[163.6,901.2],[163.5,914.2],[160.5,925.4],
      [157,928.5],[155.9,917.7],[157.3,905.1],[158.5,891.4]],[[158,866],[160,887],[160.9,904],[159.7,917],[158,931]],false);
    belly('Gluteus minimus',[[147,826],[151.2,842],[150.8,863],[148.5,886],[144.5,908.5],[139.4,919.6],
      [132.1,912.4],[118.8,892.9],[112.5,881],[128.2,853]],-8);
    // Take the origin down the external surface of the ilium, below the crest.
    belly('Gluteus medius',[[148.9,812.7],[152.7,813.4],[162.1,821.2],[173,841.2],[176.8,868.1],[170.5,889.3],
      [166.4,900.4],[163.7,912.8],[159.9,924.6],[155.4,928.4],[143,913.3],[139,869],[143,830]],-4,870)}
}
function ballMuscle(x,y,px,d,o){
  const X=x/1000,Y=y/1000,edge=o.end&&Y>o.end&&abs(X)>(o.J.hip?156:214);
  if(!edge&&d>=0)return false;
  // Do not look up muscle fascicles in skin, subcutis or fascia over the shoulder and hip.
  wallAt(x,y,X,Y);
  if(-gDb*1000<wSk+wFt+WFW)return false;
  if(edge&&abs(d)<7.9){
    // Follow the borders of the adjacent wall fascicles down the outer side of each belly.
    voroB(y/5,-x,1500,0.8,21);
    const cx=X+vDy/1000,cy=Y-vDx/200;
    if(sdf(o.sh,cx,cy)>=0)return false;
    d=-1;
    if(vB<26){
      const h=hi(vNI,vNJ,21),u=(vNI+0.5+((h&65535)/65536-0.5)*0.8)*7.5,v=-(vNJ+0.5+((h>>>16)/65536-0.5)*0.8)*1.5;
      if(sdf(o.sh,v,u)>=0)d=-vB/(1000*hyp(vNx/5,vNy))}}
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
  if(o.name==='Deltoid tendon'){gLab='Tendon';fibroL(cvS*1000,cvN*1000,px,0.86);return}
  ligamentT(cvS*1000,cvN*1000,px,sdf(o.head,X,Y),'Tendon')}
// A small plane joint at the tip of the clavicle. Both articular faces carry fibrocartilage.
function acBone(o,other,cap,ct,red){
  const sh=o.sh,plain=o.fn;
  const tip=(x,y,px,d)=>{
    const X=x/1000,Y=y/1000,joint=d>-1.4&&sdf(cap,X,Y)<0;
    bone(x,y,px,-d+(joint?0.07:0),ct,red,1,sh);
    if(joint&&gLab==='Cortical bone'&&sdf(other,X,Y)+d<2.75)gLab='Subchondral bone'}
  o.fn=tip;
  // Use the clavicle's original renderer wherever the tile cannot reach the joint.
  if(plain)o.tcl=(q,x,y,R)=>{q.fn=x+R<cap.bx0-cap.h||x-R>cap.bx1+cap.h?plain:tip}}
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
    else{
      // No part of the capsule, bearing surface or acetabular label reaches the upper wing.
      const wing=(x,y,px,d)=>bone(x,y,px,-d,1.5,0.85,1,J.cup);
      cup.tcl=(q,x,y,R)=>{q.fn=y+R<875?wing:ballBone}}
    const joint=NEW(add(hip?'Hip joint':'Glenohumeral joint',J.cap,0,ballJoint,{J}));
    if(hip)joint.tcl=hipTile;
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
    for(const [name,sh,angle,end] of J.muscles)
      NEW(add(name,side(sh),end?7.9:0,ballMuscle,{J,end,cx:s*sin(angle*BDG),sx:cos(angle*BDG)}))}}
