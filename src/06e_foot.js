// ===== ankle and hindfoot, in the coronal section =====
// The plane through the mortise cuts the body of the talus, the posterior subtalar facet and the heel.
// The forefoot lies anterior to this section. As elsewhere, smaller |x| is medial, y increases towards the sole.
// Fit the outline out over the malleoli and back in under them, with a broad, rounded plantar surface.
// Resample the two runs of the old outline in place. The original distance count resumes at either end
// (widenArms), so neither the grid of the body nor the skin patterns on the rest of it move.
function fitHeels(P,Q,moved){
  const curve=crSpline([[139,1480],[135.3,1500],[132.3,1520],[130.1,1540],[128.1,1565],[126.6,1590],
    [126.2,1615],[127.1,1638],[129.3,1659],[130.6,1674],[130.6,1684],[129.6,1692],[129.1,1703],
    [127.6,1717],[127.9,1729],[125.7,1739],[120.4,1746.7],[112,1751.2],[100,1753],[87.6,1752.6],
    [76.5,1750.2],[68.8,1744.5],[65.2,1735.2],[63.5,1722.3],[58,1708],[54.5,1693],[54.8,1680],
    [56.2,1669],[57,1659],[59.6,1644],[62.2,1623],[64.8,1597],[65.9,1564],[65.8,1540],[65.4,1520],[65,1500],[64.5,1480]],false,0.5);
  const D=[0];for(let i=2;i<curve.length;i+=2)D.push(D[D.length-1]+hyp(curve[i]-curve[i-2],curve[i+1]-curve[i-1]));
  for(let i=0;i<P.length/2;i++){
    if(P[2*i+1]<=1480)continue;
    let j=i;while(P[2*j+1]>1480)j++;
    const s=P[2*i]>0?1:-1;
    for(let k=i,l=1;k<j;k++){
      const d=D[D.length-1]*(k-i+1)/(j-i+1);
      while(D[l]<d)l++;
      const t=(d-D[l-1])/(D[l]-D[l-1]),a=2*(s>0?k:i+j-1-k),w=sstep(1480,1520,P[a+1]);
      Q[a]=P[a]=mix(P[a],s*mix(curve[2*l-2],curve[2*l],t),w);
      Q[a+1]=P[a+1]=mix(P[a+1],mix(curve[2*l-1],curve[2*l+1],t),w);
      moved[a/2]=1}
    i=j}
}

// The talar dome is gently grooved. On either side it turns into a facet for a malleolus.
// Shape the mortise and the subtalar facet against this same surface, leaving room for the
// two layers of hyaline cartilage and their fluid cleft. The fibula reaches further down.
function footBones(){
  // Start the count along the talus at the free medial surface, between the two joints.
  const T=SP([[69.9,1686.8],[72.8,1683.3],[74.4,1679.5],[74.9,1674],
    [75.4,1669],[76.8,1666.2],[79,1665.2],[84,1665.3],[91.5,1665.9],[99.6,1665.3],[104.6,1664.6],
    [107,1664.8],[108.4,1666.4],[108.7,1669.5],[109.4,1674.4],[110.9,1678.8],[112.8,1681.9],[113.7,1685.1],
    [114.3,1689.5],[114.25,1692.5],[112.8,1694.2],[109.9,1694.0],[106.3,1692.7],[101.8,1691.4],[96.4,1690.8],
    [90.7,1690.8],[85.9,1691.15],[81.8,1691.6],[77.2,1691.5],[72.5,1691.3],[69.5,1689.6]],HBB,true,0.18);
  // The posterior facet of the calcaneus rises into a shallow hollow in the talus. The lateral
  // process descends at its outer edge. Medially the sustentaculum roofs the long flexor of the great toe.
  const face=(P,g,h)=>{
    const sk=SP(P,3,false,0.3);
    const field=(X,Y)=>sMax(sdf(sk,X,Y),g(X,Y)-sdf(T,X,Y),1.35);
    // The tracing starts halfway down a side, away from the cartilage.
    return mkShape(thin(traceF(field,sk.bx0,sk.by0,sk.bx1,sk.by1,0.2,true),0.004),HBB,h,true)};
  const C=face([[68.3,1695.8],[71.5,1694.3],[75.4,1694.4],[80.7,1693.5],[86.8,1690.3],[94,1689],[101,1689.6],
    [107.9,1691.3],[110.4,1694.2],[111.7,1699.6],[113.1,1705.8],[114.6,1715.7],[113.7,1723.5],[110.8,1728.6],
    [107.1,1730.5],[102.8,1730.1],[98.7,1729.8],[94.4,1732.6],[89.5,1733.2],[84.6,1731.1],[81.7,1727.4],
    [80.4,1721.1],[82,1711.1],[81.3,1704.4],[78.5,1701.5],[75.2,1700.5],[71.3,1701.4],[68.4,1700]],()=>1.83,0.19);
  const A=face([[83,1510],[81.3,1530],[80,1555],[79,1580],[77.1,1605],[74.5,1624],[69.9,1642],
    [65.7,1655],[63.6,1664],[63.6,1672],[65.2,1677.6],[68,1679.3],[71,1678],[73.8,1673.2],
    [78.1,1666.4],[88,1665.9],[99.3,1666.5],[106.5,1664.6],[107.05,1660],[106.8,1651],[106.3,1642],
    [106.6,1624],[106.5,1603],[106.7,1580],[107.5,1555],[108.4,1530],[109.2,1510],[96,1502]],
    (X,Y)=>2.13-0.45*sstep(1665,1672,Y),0.32);
  const F=face([[114.2,1510],[112.9,1530],[111.8,1555],[111.2,1580],[110.8,1605],[110.9,1625],[111,1643],
    [111.1,1653],[110.5,1661],[108.4,1669],[109.1,1676],[113.2,1683.7],[117,1688.4],[120.2,1688.1],
    [122.9,1684.1],[124.5,1676.1],[123.9,1668.2],[122.1,1655],[121.5,1641],[121.5,1625],
    [121.7,1605],[122.3,1580],[123.3,1555],[124.9,1530],[126.1,1510],[120,1502]],()=>1.72,0.29);
  return {A,F,T,C}
}

// Above the ankle the original bones meet and the fibula runs into the skin. Keep the entire knee
// and proximal shafts, blend the two shaft distances over 24 mm, then follow the new contours.
// Change the shaft's drawing function only for tiles that reach this stretch.
function ankleEnd(o,sh,T,tib,insertions){
  const old=o.fn,upper=(x,y,px,d,q)=>y<1518000?old(x,y,px,d,q):false;
  o.tcl=(q,X,Y,R)=>{q.fn=Y+R<1518?old:upper};
  NEW(add(o.name,sh,1,(x,y,px,d,q)=>{
    const Y=y/1000;if(Y<1518)return false;
    const X=x/1000,w=sstep(1518,1542,Y);
    if(w<1)d=mix(sdf(o.sh,X,Y),d,w);
    if(d>=0)return false;
    if(Y>1630)return footBone(x,y,px,d,q);
    const u=(Y-(tib?1269:1298))/(tib?370:321);
    const m=mix(sstep(0.9,0.7,u),sstep(1630,1550,Y),w);
    bone(x,y,px,-d,mix(1,tib?4.5:2,m),tib?0.1*sstep(1630,1542,Y):0,1-0.92*m,w===1?sh:o.sh)
  },{ct:1,ct0:1,nb:[T],insertions}))
}

// At an enthesis the mineralised fibrocartilage meets cortex directly.
function footBone(x,y,px,d,o){
  if(d>-0.07)for(const sh of o.insertions)if(sdf(sh,x/1000,y/1000)<0){
    gLab='Cortical bone';boneM(x,y,px);return}
  hBone(x,y,px,d,o)
}

// Each pair shares one grid. The tibiofibular syndesmosis bridges the space between the
// shafts above the short synovial recess of the ankle. The two bones do not articulate here.
function addFeet(legs){
  const pair=(name,sh,ext,fn,extra)=>{for(const q of [sh,mirS(sh)])NEW(add(name,q,ext,fn,extra))};
  // A perforating branch of the fibular artery and accompanying vein
  // pass forwards through an opening just above the lateral malleolus.
  pair('Perforating branch of fibular artery',EL(108.55,1621.2,0.69,0.74,0,0.54,true),0.18,vessel,{art:true,w:180,xs:true});
  pair('Fibular vein · perforating branch',EL(108.88,1622.93,0.78,0.5,0.18,0.48,true),0.095,vessel,{art:false,w:95,xs:true});
  pair('Interosseous membrane of leg',EL(108.73,1621.94,1.36,2.15,-0.17,0.4),0,(x,y,px)=>{
    gLab='Perivascular connective tissue';fibro(x,y,px,0.48,817)});
  const H=footBones(),ankle=SP([[59,1644],[89,1639],[127,1644],[128,1688],[107,1690],[90,1681],[62,1687]],1,false,0.65),
    subtalar=SP([[63,1687],[89,1682],[115,1682],[116,1703],[94,1708],[65,1706]],1,false,0.65);
  // The medial process of the calcaneal tuberosity gives rise to the central band.
  const plantar=SP([[84.2,1730.4],[86,1729.6],[90.5,1731.4],[94.5,1730.7],[96.8,1730.6],
    [97.5,1731.65],[96.7,1733.15],[94.2,1734.85],[90.4,1735.8],[87.8,1735.6],[85.5,1734.25],[84.2,1732.5]],1,false,0.1);
  const tilt=0.78,bands=[
    ['Distal tibiofibular syndesmosis','A','F',[[105,1614],[111,1624],[113,1640],[114,1660.8],[110.6,1660],[108.4,1658.9],[105.3,1659],[103,1642]],tilt],
    ['Deltoid ligament · deep tibiotalar part','A','T',[[68.5,1675],[70.2,1676.6],[72.2,1680],[75.1,1681.4],[74.2,1685.9],[70.8,1686.3],[68.3,1681.9],[67.5,1677.5]],1.04],
    ['Deltoid ligament · tibiocalcaneal part','A','C',[[64.6,1675],[67.7,1675.7],[68.9,1683.5],[69.5,1690],[71.7,1697],[68.7,1698.4],[66.9,1691.5],[66,1684.8]],1.42],
    ['Calcaneofibular ligament','F','C',[[116.8,1683.5],[120.5,1686.1],[118.2,1693],[115.8,1698.5],[113.6,1706.4],[110.4,1707.2],[111.2,1701.6],[113.9,1695.8],[116.2,1689.6]],1.9]
  ].map(([name,b,c,P,a])=>({name,b,c,sh:SP(P,1,false,0.15),ca:cos(a),sa:sin(a)}));
  for(const s of [1,-1]){
    const side=sh=>s>0?sh:mirS(sh),B={A:side(H.A),F:side(H.F),T:side(H.T),C:side(H.C)}, {A,F,T,C}=B;
    const ins={A:[],F:[],T:[],C:[]},ls=bands.map(b=>{const sh=side(b.sh);ins[b.b].push(sh);ins[b.c].push(sh);return sh});
    const ap=side(plantar);
    ins.C.push(ap);
    ankleEnd(legs[s].tib,A,T,true,ins.A);ankleEnd(legs[s].fib,F,T,false,ins.F);
    NEW(add('Talus',T,0,footBone,{ct:0.78,ct0:0.78,nb:[A,F,C],insertions:ins.T}));
    NEW(add('Calcaneus',C,0,footBone,{ct:0.85,ct0:0.85,nb:[T],insertions:ins.C}));
    NEW(add('Plantar aponeurosis',ap,0,plantarOrigin,{bone:C}));
    bands.forEach((b,k)=>NEW(add(b.name,ls[k],0,ankleBand,{b:B[b.b],c:B[b.c],ca:s*b.ca,sa:b.sa})));
    const joint=(name,sh,L)=>{
      NEW(add(name,side(sh),0,sh===ankle?ankleJoint:hJoint,{L,cT:1.8,s,fr:HF,bb:HBB,rc1:2,rc0:1.4,a:0,uni:true,arc:true,nm:()=>name}))};
    const talus={sh:T,id:3};
    joint('Ankle joint',ankle,[{sh:A,id:1},{sh:F,id:2},talus]);
    joint('Subtalar joint',subtalar,[talus,{sh:C,id:4}])
  }
  addCrus(pair,tilt);
  // The flexor retinaculum roofs the tarsal tunnel. The tendon of flexor hallucis longus
  // passes deep to the vessels and nerve in the groove under the sustentaculum tali.
  // Count along the middle of the band and across it with a signed offset. Counting round
  // its outline would switch from one edge to the other halfway through the collagen.
  const roof=[[64.7,1671.5],[61,1677.4],[59.3,1684],[59.5,1692.6],[60.8,1699.2],
    [63.1,1704.8],[68.5,1709.5],[76,1711.8],[82.4,1713.5]];
  const cv=mkCurve(crSpline([[66,1669.5],...roof,[84.5,1714]],false,0.4),1.3,0.3);
  pair('Flexor retinaculum',ST(roof,0.52,1),0,(x,y,px)=>{
    gLab='Dense regular connective tissue';curveAt(cv,abs(x)/1000,y/1000);fibroL(cvS*1000,cvN*1000,px,0.84)});
  const tendon=(name,X,Y,a,b,t)=>pair(name+' tendon',EL(X,Y,a,b,t,0.65,false),0.21,footTendon);
  tendon('Tibialis posterior',62.85,1683.5,2.52,3.18,0.06);
  tendon('Flexor digitorum longus',63.1,1691.3,1.89,2.26,-0.31);
  tendon('Flexor hallucis longus',75.28,1704,2.49,2.37,-0.2);
  tendon('Fibularis brevis',120.4,1698.6,2.14,3.25,0.4);
  tendon('Fibularis longus',120.7,1705.4,2.65,2.35,-0.32);
  pair('Posterior tibial artery',EL(64.48,1698.5,1.31,1.19,-0.5,0.85,true),0.32,vessel,{art:true,w:320,xs:true});
  for(const [X,Y,t] of [[63.75,1695.64,-0.45],[65.1,1701.37,-0.55]])
    pair('Posterior tibial vein',EL(X,Y,1.68,0.87,t,0.65,true),0.13,vessel,{art:false,w:130,xs:true});
  // Complete fascicles in a common epineurium. Their separate outlines allow the tile
  // renderer to discard all but the bundle in view at high power.
  for(const [u,v,a,b,r] of [
    [-1.53,-0.99,0.43,0.32,-0.52],[-0.53,-1.19,0.5,0.44,-0.11],[0.61,-1.18,0.47,0.48,0.4],[1.62,-0.99,0.46,0.33,0.53],
    [-2.15,-0.12,0.4,0.55,0.25],[-1.05,-0.05,0.56,0.47,0.24],[0.16,-0.01,0.54,0.55,0.28],[1.25,-0.03,0.41,0.48,0.43],[2.2,0.04,0.36,0.58,-0.28],
    [-1.66,0.93,0.45,0.34,0.49],[-0.68,1.02,0.41,0.52,-0.41],[0.45,1.15,0.53,0.49,-0.34],[1.58,0.99,0.52,0.32,-0.44]]){
    const X=68.9+u*cos(0.36)+v*sin(0.36),Y=1704.42-u*sin(0.36)+v*cos(0.36);
    pair('Tibial nerve',mkShape(ellP(X,Y,a,b,r-0.36),0.25,0.055),0,footNerve)}
  pair('Tibial nerve',EL(68.9,1704.42,2.93,2.08,-0.36,1),0,(x,y,px)=>{gLab='Epineurium';epiF(x,y,px)});
  pair('Abductor hallucis',SP([[66.9,1715.5],[70.6,1712],[77,1713.2],[80.7,1716.1],[81.4,1723],[83.7,1728.8],[80.9,1731.6],
    [75.2,1731.2],[70.2,1728.2],[67.5,1723.3]],1,false,0.18),0,footMuscle,{heel:H.C});
  // The lateral intrinsic muscle comes off the lateral calcaneal process,
  // alongside the fat pad. It continues forwards out of the section.
  pair('Abductor digiti minimi of foot',SP([[114,1716.5],[117.9,1715.7],[120.9,1717.6],[121.8,1722.8],
    [120.1,1727.1],[116.1,1730.2],[111.4,1731.5],[107.4,1730.1],[109.8,1726.7],[112.2,1721.6]],1,false,0.15),0,footMuscle,{heel:H.C});
  pair('Hindfoot',SP([[43,1580],[91,1568],[144,1580],[144,1750],[97,1776],[44,1751]],1,false,1.7),0,footWall,{tcl:heelTile})
}
// A coronal section along the interosseous borders catches the membrane
// face on, with its collagen passing down and laterally from the tibia.
// Leave the proximal opening below the head of the fibula. Distally the
// sheet continues into the interosseous ligament of the syndesmosis.
function addCrus(pair,tilt){
  const ca=cos(tilt),sa=sin(tilt);
  const membrane=SP([[116,1338],[129,1342],[127,1380],[124,1450],[119,1510],[116,1575],[115,1624],
    [103,1628],[102,1580],[105,1515],[107,1450],[110,1380]],1.5,false,0.65);
  pair('Interosseous membrane of leg',membrane,0,(x,y,px)=>{
    // Continue the same collagen texture across the join at the syndesmosis.
    const c=x<0?-ca:ca;
    gLab='Dense regular connective tissue';fibroL(x*c+y*sa,y*c-x*sa,px,mix(0.71,0.86,sstep(1570000,1610000,y)))
  });
  // The coronal plane just grazes the inner margin of soleus and the
  // fibular muscles laterally. The long flexor and fibularis brevis are
  // deeper and appear progressively further down their respective bones.
  const medial=SP([[66,1344],[75,1339],[87,1345],[91,1410],[91,1490],[87,1570],[80,1627],
    [64,1627],[60,1570],[60,1490],[60,1410]],1.6,false,1);
  const fdl=SP([[84,1366],[80.2,1386],[78.4,1420],[77.1,1460],[76,1490],[74.4,1522],[70,1570],
    [61,1615],[86,1618],[90,1560],[91,1480],[92,1410]],1.5,false,0.6);
  const lateral=SP([[129,1338],[142,1346],[148,1390],[147,1430],[136,1488],[122,1518],
    [121,1480],[126,1410]],1.4,false,0.6);
  const brevis=SP([[129,1380],[132.7,1395],[133.7,1415],[134.1,1435],[135.7,1465],[134,1504],
    [123,1505],[124,1460]],1.4,false,0.6);
  pair('Soleus',medial,0,cruralMuscle,{inner:fdl,medial:true});
  pair('Fibularis longus',lateral,0,cruralMuscle,{inner:brevis,medial:false})
}
function cruralMuscle(x,y,px,d,o){
  const X=x/1000,Y=y/1000,U=abs(X);
  // The muscles reach the crural fascia, preserving the overlying fat.
  wallAt(x,y,X,Y);if(-gDb*1000<wSk+wFt+WFW)return false;
  const medial=o.medial,sep=sdf(o.inner,U,Y),deep=sep<0;
  if(deep)gOrg=medial?'Flexor digitorum longus':'Fibularis brevis';
  // The tendon of the long flexor descends behind the medial malleolus
  // and leaves this section before reappearing across the tarsal tunnel.
  if(medial&&Y>1512){
    const u=U-78.92+0.059*(Y-1540),r=hyp(u,0.064*mx(0,Y-1592));
    // Widen the central tendon as the belly narrows around it. Where
    // the tendon leaves the section it ends in a long, oblique profile.
    const gap=r-1.32-6*sstep(1572,1525,Y);
    if(gap>=0){gOrg=Y<1590?'Leg':'Ankle';fatLob(x,y,px,1000*gap);return}
    if(r<1.55*sstep(1512,1570,Y)-0.13){
      gOrg='Flexor digitorum longus tendon';gLab=gap>-0.04?'Epitenon':'Tendon';
      fibroL(y,u*1000,px,0.86);return}
    if(gap>-0.06){gLab='Epimysium';fibroL(y,gap*1000,px,0.74);return}}
  if(abs(sep)<0.13){
    gLab='Intermuscular fascia';fibroP(abs(x),y,px,0.71,o.inner,-sep*1000);return}
  if(d> -0.10){gLab='Epimysium';fibroP(x,y,px,0.74,o.sh,-d*1000);return}
  // Oblique fascicles on either side of the shared fascial plane.
  const a=medial?(deep?-0.104:0.087):(deep?0.035:-0.145);
  muscle(x,y,px,x>0?a:-a,sqrt(1-a*a))
}

// The three bones meet at the lateral shoulder of the talus. A single fold hangs from
// the syndesmosis into the recess. Measure its lining from all three surfaces so it does
// not fold back on itself where the nearest two bones change.
function ankleJoint(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  if(abs(X)>105&&abs(X)<112&&Y>1658&&Y<1666){
    const a=sdf(o.L[0].sh,X,Y),b=sdf(o.L[1].sh,X,Y),t=sdf(o.L[2].sh,X,Y);
    const da=a-HJT(a+t)*0.5,db=b-HJT(b+t)*0.5,dt=t-HJT(mn(a,b)+t)*0.5;
    if(da>0&&db>0&&dt>0&&mn(a,b)+t>2.2){
      const w=sstep(1659.3,1660.7,Y),rim=sMin(da-0.15*w,db-0.25*w,0.6);
      const fold=sMin(sMin(rim,dt-0.17,0.6),1664.35-Y,0.8);
      if(fold>0)synovium(x,y,px,fold,true);
      else if(mn(a,b)<0.025&&mn(a,b)+t>3)synovium(x,y,px,0);
      else{gLab='Joint cavity';oE+=0.015}
      return}}
  return hJoint(x,y,px,d,o)
}
function ankleBand(x,y,px,d,o){
  const X=x/1000,Y=y/1000,db=mn(sdf(o.b,X,Y),sdf(o.c,X,Y));
  ligamentT(x*o.ca+y*o.sa,y*o.ca-x*o.sa,px,db,'Ligament')
}
// Cross sections of tendon and nerve. The tendon sheath is the same as at the wrist, but here
// the collagen bundles are cut across, with flattened profiles of tenocytes among the fibrils.
function footTendon(x,y,px,d,o){
  if(d>=0)return hTendon(x,y,px,d,o);
  if(d>-0.038){gLab='Epitenon';fibroD(x,y,px,0.74,o,-d*1000);return}
  footBundles(x,y,px,d,false)
}
// The central band continues anteriorly out of the section. Only its origin and the
// adjacent bundles of collagen are in this cut, deep to the large fat chambers.
function plantarOrigin(x,y,px,d,o){
  const db=sdf(o.bone,x/1000,y/1000);
  if(d>-0.04){gLab='Dense connective tissue';fibroP(x,y,px,0.76,o.sh,-d*1000)}
  else footBundles(x,y,px,d,true);
  if(db<0.42){
    // The septa fade out where fibrocartilage replaces the distinct bundles.
    const w=sstep(0.14,0.42,db);
    oE=mix(0.86,oE,w);oH=mix(0.012,oH,w);
    enthesisT(y,x,px,db)
  }
}
function footBundles(x,y,px,d,plantar){
  voroB(x,y,310,0.82,801,11);
  const b=vBS,c=line(b,6,px),nx=vNx,ny=vNy;
  if(c>=0.5){gLab=plantar?'Fibrous septum':'Endotenon';fibro(x,y,px,0.43,802);return}
  gLab=plantar?'Collagen fascicle':'Tendon fascicle';
  let E=0.89,H=0.012;
  if(px<20){
    E+=0.22*(vnoise(x/3.4,y/3.4,803)-0.5)*det(px,1,9);
    if(px<6){voro(x,y,26,0.85,804);
      const a=PI*h2(vI,vJ,805),h=b+nx*vDx+ny*vDy>10&&d<-0.044&&h2(vI,vJ,806)<0.56?nucl(vDx,vDy,3.25,1.35,cos(a),sin(a),px,1.8,0.15):0;
      H=mix(H,h,det(px,1.5,6))}}
  oE+=mix(E,0.43,c);oH+=mix(H,FIBH,c)
}
function footNerve(x,y,px,d,o){
  if(d>-0.036){
    const sh=o.sh,dx=x-500*(sh.bx0+sh.bx1),dy=y-500*(sh.by0+sh.by1);
    perineurium(px,-d*1000,36,atan2(dy,dx),250*(sh.bx1-sh.bx0+sh.by1-sh.by0));return}
  gLab='Nerve fascicle';peripheralSeed(x,y,px);
  peripheralX(px,px<7&&d>-0.06?-1000*sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)-36:24)
}
function footMuscle(x,y,px,d,o){
  voroB(x,y,1650,0.8,809,52);
  // Let each myofibre choose its fascicle at its centre, including the outermost row.
  const h=sdf(o.heel,abs(x)/1000,y/1000);let rim=mx(d,-h);
  if(px<25&&(vBS<110||rim>-0.16)){
    voro(x,y,52,0.8,477);const u=x-vDx,v=y-vDy;
    rim=mx(sdf(o.sh,u/1000,v/1000),-sdf(o.heel,abs(u)/1000,v/1000));voroB(u,v,1650,0.8,809,52)}
  if(rim>-0.084){
    gLab='Epimysium';
    if(h< -d)fibroP(abs(x),y,px,0.76,o.heel,-h*1000);
    else fibroP(x,y,px,0.76,o.sh,-d*1000);
    return}
  if(vBS<35){gLab='Perimysium';fibro(x,y,px,0.53,810);return}
  // The mean of these fibres cut across, measured at 1 µm/px. Bring down the
  // contrast of the resolved myofibre edges as they fall below a pixel.
  if(px>=25){gLab='Skeletal muscle (cross-section)';oE+=0.909;oH+=0.009;return}
  muscleX(x,y,px);
  oE-=0.071*(1-det(px,5,25));oH-=0.036*(1-det(px,2.5,6))
}

function footWall(x,y,px){
  const X=x/1000,Y=y/1000;if(Y<1590)return false;
  const dep=-gDb*1000;
  if(Y>1718&&dep>3600){heelPad(x,y,px,dep);return}
  const acral=wallAt(x,y,X,Y);
  if(Y>1718&&dep>wSk-300){
    if(heelPad(x,y,px,dep,wSk)!==false)return;
    skJz=1;skin(x,y,px,dep,X,Y,acral,S.body,wSk);skJz=0;return}
  wallLayers(x,y,px,dep,X,Y,acral,S.body,wSk,wFt,footDeep,110*sstep(1672,1630,Y))
}
function footDeep(x,y,px){
  const Y=y/1000;
  gOrg=Y<1698?'Ankle':'Hindfoot';fatLob(x,y,px)
}

// In the loaded heel a fibrous sheet separates a thin layer of small chambers next
// to the dermis from much larger, deeper ones. Their walls are collagenous septa,
// thicker than those in ordinary subcutis. Stretch the deep chambers towards the
// bone. Transform their normals and distances back into micrometres before drawing
// the fibres and moulding each adipocyte against them.
function heelTile(o,X,Y,R,px){
  o.fn=footWall;
  if(!px||R>0.6||Y-R<=1718)return;
  const dep=-sdf(S.body,X,Y);
  if(dep-R<3.6||abs(dep-6.8)<R+0.6)return;
  const small=dep<6.8,x=X*1000;
  voroB(x+440*(vnoise(x/4000,Y/3.6,813)-0.5),Y*(small?1000:530),small?1450:4100,0.76,small?814:815);
  // The map to the chamber grid adds at most 0.25 R to a displacement R.
  // Beyond three times the rounding radius all the smoothing terms are zero.
  if(vB>1250*R+(small?225:450))o.fn=small?heelSmall:heelLarge
}
function heelSmall(x,y,px){gOrg='Heel fat pad';gLab='Superficial fat chambers';fat(x,y,px)}
function heelLarge(x,y,px){gOrg='Heel fat pad';gLab='Deep fat chambers';fat(x,y,px)}
// Use the same bank selection as ordinary lobular fat. The separate cache
// and disjoint chamber numbers keep the heel's centres out of the ordinary
// lobules even when a tile crosses the edge of the pad.
const heelSites=new Float64Array(64*8*5).fill(NaN);
let heelOwn=0,heelSheet=0,heelHalf=0,heelGap=0;
function heelChamber(x,y,dep){
  const w=sstep(1718000,1738000,y),
    mid=dep-6800-460*(vnoise(x/3200,y/3400,812)-0.5),small=mid<0,f=small?1:0.53;
  voroB(x+440*(vnoise(x/4000,y/3600,813)-0.5),y*f,small?1450:4100,0.76,small?814:815,w*(small?51:127));
  const n=hyp(vNx,vNy*f);
  vNx/=n;vNy*=f/n;
  heelOwn=(small?10000000:20000000)+vI*8191+vJ;
  heelGap=vBS/n;heelHalf=w*(small?39:115);heelSheet=abs(mid)-w*170;
  // Ease the two shoulders of the septum into the sheet.
  const edge=heelGap-heelHalf,t=mx(0,36-abs(edge-heelSheet));
  return mn(edge,heelSheet)-t*t/144
}
// A small cutaneous nerve crossing a stout septum in the heel, with a
// cellular perineurial cuff around the pale rings of the myelinated fibres.
function heelBundle(x,y,px){
  const u=x-94698,v=y-1746000;
  if(v<-56){septalPair(x,y,px,(u+13)/2,(v+125)/2,2);return}
  const r=hyp(u,v*1.12);
  if(r>57)return;
  const w=det(px,10,44),E=oE,H=oH;oE=0;oH=0;
  if(r<51){peripheralSeed(x,y,px);peripheralX(px,px<7?51-hyp(u-vDx,1.12*(v-vDy)):0);gLab='Cutaneous nerve'}
  else{
    gLab='Perineurium';
    oE=0.78+0.12*cos(2*r)*det(px,1,4);
    oH=0.06+mix(0.1,ringN(atan2(v*1.12,u),r,r,54,15,1.1,6,px,1.8,0.22,819),det(px,1.5,4))}
  oE=mix(E,oE,w);oH=mix(H,oH,w);if(w<0.5)gLab='Fibrous septum'
}
function heelPad(x,y,px,dep,skinDepth){
  const q=heelChamber(x,y,dep),own=heelOwn,small=own<15000000,
    sheet=heelSheet<heelGap-heelHalf,gap=heelGap,hw=heelHalf,nx=vNx,ny=vNy,
    bank=px<30&&q>0&&q<170;
  if(bank)fatBank(x,y,own,q,true);
  if(skinDepth){
    let u=x,v=y,z=dep;
    if(px<30){
      if(!bank||!flN)fatSeed(x,y);
      u=fcX;v=fcY;z=-sdf(S.body,u/1000,v/1000)*1000}
    if(z<skinDepth+260*(vnoise(u/900,v/900,203)-0.5)){if(bank)fcS=0;return false}}
  gOrg='Heel fat pad';gLab=small?'Superficial fat chambers':'Deep fat chambers';
  const c=aa(-q,px);
  if(c>=1||c>=0.5&&px<16){
    if(sheet){gLab='Fibrous layer';fibroD(x,y,px,0.81,S.body,dep)}
    else{
      gLab='Fibrous septum';septum(x,y,px,gap,nx,ny,0.78,hw);
      if(abs(y-1745930)<132&&abs(x-94698)<80&&px<44)heelBundle(x,y,px)}
    return}
  fat(x,y,px,q);if(bank)fcS=0;
  if(c>0&&px>=16){lobMix(c,0.78,FIBH,0,0);if(c>=0.5)gLab=sheet?'Fibrous layer':'Fibrous septum'}
}
