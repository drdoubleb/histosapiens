// ===== Thigh, coronal section through the femoral shaft =====
// The two vasti flank the shaft. Rectus femoris, the convergence into the quadriceps tendon
// and the patella lie in front of this cut. Medially the long, ischiocondylar part of
// adductor magnus narrows into a tendon above the medial epicondyle.
function iliotibialWidth(Y){return 1250*sstep(908,944,Y)*sstep(1262,1244,Y)}
function addThighs(legs){
  const belly=(name,points,angle)=>{
    const sh=SP(points,3);
    for(const s of [1,-1])NEW(add(name,s>0?sh:mirS(sh),0,ballMuscle,{cx:s*sin(angle*BDG),sx:cos(angle*BDG)}))};
  const end=SP([[65.3,1166],[66.9,1176],[66.5,1193],[65.7,1209],[67.2,1221],[70.6,1231.1],[68.9,1234.6],
    [65,1227],[63.4,1214],[63.5,1194],[64,1179]],2);
  const cv=mkCurve(crSpline([[65.4,1162],[65.1,1186],[64.6,1209],[66,1223],[70,1235]],false,0.5),5,0.35);
  for(const s of [1,-1])NEW(add('Adductor magnus tendon',s>0?end:mirS(end),0,(x,y,px)=>{
    const X=x/1000,Y=y/1000;
    if(!curveAt(cv,s*X,Y))return false;
    ligamentT(cvS*1000,cvN*1000,px,-legs[s].K.dF(X,Y),'Tendon')}));
  // A strip of thickened fascia over vastus lateralis. Its distal attachment on the front
  // of the lateral tibial condyle falls out of this plane, anterior to the collateral ligament.
  const band=ST([[169,902],[170,962],[161,1070],[150,1166],[141,1228],[138,1270]],6,2);
  for(const s of [1,-1])NEW(add('Iliotibial tract',s>0?band:mirS(band),0,(x,y,px)=>{
    const Y=y/1000;
    wallAt(x,y,x/1000,Y);
    const b=-gDb*1000-wSk-wFt-WFW;
    if(b<0||b>=iliotibialWidth(Y))return false;
    gLab='Fascia lata';fibroL(y,b,px,0.85)}));
  belly('Adductor magnus',[[71,942],[79,945],[95,963],[101,986],[95,1025],[86,1067],[78,1124],[70,1172],[65,1192],
    [60,1175],[54,1136],[49,1093],[47,1049],[47,1004],[55,965]],3);
  belly('Vastus medialis',[[111,964],[121,981],[117,1049],[108,1121],[91,1175],[72,1228],[67.6,1233.3],
    [64.9,1212],[65.7,1178],[73,1124],[81,1064],[90,1013],[100,982]],15);
  belly('Vastus lateralis',[[149,929],[158,932],[168,960],[170,998],[165,1048],[159,1103],[152,1160],
    [145,1209],[141,1242],[138,1253],[132,1244],[121,1190],[117,1141],[123,1083],[133,1018],[139,966]],-10)}
