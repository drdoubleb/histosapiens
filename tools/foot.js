// Anatomy of the coronal leg, ankle and heel. Run node build.js, then node tools/foot.js.
// Sample the slide itself, so an overlying structure masking a landmark fails the test too.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib.js'),E=engine(BUILD,0,0);
const membrane='Interosseous membrane of leg',syndesmosis='Distal tibiofibular syndesmosis';
const artery='Perforating branch of fibular artery',vein='Fibular vein · perforating branch';
const sites=[
  [76,1425,'Soleus','Skeletal muscle'],
  [78.2,1425,'Soleus','Intermuscular fascia'],
  [81,1425,'Flexor digitorum longus','Skeletal muscle'],
  [115,1425,membrane,'Dense regular connective tissue'],
  [132,1425,'Fibularis brevis','Skeletal muscle'],
  [133.9,1425,'Fibularis longus','Intermuscular fascia'],
  [135.5,1425,'Fibularis longus','Skeletal muscle'],
  [77.3,1560,'Flexor digitorum longus tendon','Tendon'],
  [108.55,1621.2,artery,'Blood'],
  [108.88,1622.93,vein,'Blood'],
  [109.63,1621.94,membrane,'Perivascular connective tissue'],
  [109,1647,syndesmosis,'Ligament'],
  [92,1664.83,'Ankle joint','Joint cavity'],
  [74.2,1672,'Ankle joint','Joint cavity'],
  [109.87,1672,'Ankle joint','Joint cavity'],
  [69,1679.2,'Deltoid ligament · deep tibiotalar part','Enthesis · calcified fibrocartilage'],
  [67.8,1688,'Deltoid ligament · tibiocalcaneal part','Ligament'],
  [118.5,1688.86,'Calcaneofibular ligament','Enthesis · calcified fibrocartilage'],
  [118.5,1689.1,'Calcaneofibular ligament','Enthesis · fibrocartilage'],
  [115,1696,'Calcaneofibular ligament','Ligament'],
  [110,1693.4,'Talus','Subchondral bone'],
  [96,1691.7,'Subtalar joint','Joint cavity'],
  [75.28,1700.15,'Calcaneus','Cortical bone'],
  [61,1677.4,'Flexor retinaculum','Dense regular connective tissue'],
  [62.85,1683.5,'Tibialis posterior tendon'],
  [65.36,1683.62,'Tibialis posterior tendon','Epitenon'],
  [65.44,1683.62,'Tibialis posterior tendon','Tendon sheath'],
  [63.1,1691.3,'Flexor digitorum longus tendon'],
  [75.28,1701.59,'Flexor hallucis longus tendon','Synovial membrane'],
  [75.28,1701.66,'Flexor hallucis longus tendon','Epitenon'],
  [75.28,1704,'Flexor hallucis longus tendon'],
  [120.4,1698.6,'Fibularis brevis tendon'],
  [120.7,1705.4,'Fibularis longus tendon'],
  [63.75,1695.64,'Posterior tibial vein'],
  [65.92,1698.5,'Posterior tibial artery','Tunica media'],
  [65.1,1701.37,'Posterior tibial vein'],
  [69.05,1704.35,'Tibial nerve','Nerve fascicle'],
  [69.56,1704.35,'Tibial nerve','Perineurium'],
  [69.7,1704.35,'Tibial nerve','Epineurium'],
  [74.8,1724,'Abductor hallucis','Skeletal muscle (cross-section)'],
  [117.3,1723,'Abductor digiti minimi of foot','Skeletal muscle (cross-section)'],
  [90,1733.22,'Calcaneus','Cortical bone'],
  [90,1733.29,'Plantar aponeurosis','Enthesis · calcified fibrocartilage'],
  [90,1733.5,'Plantar aponeurosis','Enthesis · fibrocartilage'],
  [90,1734.2,'Plantar aponeurosis','Collagen fascicle'],
  [90,1735.8,'Plantar aponeurosis','Dense connective tissue'],
  [95,1742,'Heel fat pad','Deep fat chambers'],
  [95,1746.35,'Heel fat pad','Fibrous layer'],
  [95,1747,'Heel fat pad','Superficial fat chambers'],
  [95,1752.95,'Skin','Stratum corneum']
];

// Follow the original shafts into the new ends. The fibula used to overlap the
// tibia and come right up to the skin. Require room for the syndesmosis and the
// overlying soft tissues, even where the two shafts come closest.
function shafts(at,where){
  let space=Infinity,cover=Infinity;
  // Follow the membrane down into the syndesmosis. Only the distal
  // vascular opening interrupts it, before the synovial recess below.
  for(let y=1345;y<=1661;y+=0.5){
    let tib=0,fib=Infinity,edge=0,skin=0;
    for(let x=97;x<154;x+=0.25){
      const q=at(x,y,20);
      if(q.organ==='Tibia')tib=x;
      if(q.organ==='Fibula'){fib=Math.min(x,fib);edge=x}
      if(tib&&x>tib&&!edge&&y<1658){
        const o=q.organ;
        assert.ok(o===membrane||o===syndesmosis||y>=1619&&y<=1624&&(o===artery||o===vein),
          where+' unexpected '+o+' between the shafts at '+x+', '+y)}
      if(q.organ==='Glass'){skin=x;break}
      assert.notEqual(q.part,'Articular cartilage',where+' between the shafts at '+y)}
    assert.ok(tib&&edge&&skin,where+' shafts at '+y);
    space=Math.min(space,fib-tib-0.25);cover=Math.min(cover,skin-edge-0.25)}
  assert.ok(space>=2.5&&cover>=4,where+' shaft separation '+space+', fibular cover '+cover);
  const tip=(x,name)=>{let y=1665;while(y<1692&&at(x,y,4).organ===name)y+=0.05;return y};
  const delta=tip(118.5,'Fibula')-tip(68,'Tibia');
  assert.ok(delta>6&&delta<13,where+' malleolar height difference '+delta);
  return [space,cover,delta.toFixed(1)]}

// Walk across both load-bearing joints and the cartilage on each malleolus.
// In an oblique profile the 60 µm fluid cleft measures slightly wider.
const layers=['Subchondral bone','Calcified cartilage','Articular cartilage','Joint cavity',
  'Articular cartilage','Calcified cartilage','Subchondral bone'];
function bearing(at,where,name,from,to,x,y,dx,dy){
  const msg=where+' '+name+' at '+x+', '+y,order=[];
  const read=t=>at(x+dx*t,y+dy*t,2);
  assert.equal(read(0).organ,from,msg);
  let u=0,fluid=0,cleft=0;
  while(u<7000&&read(u/1000).organ===from)u+=20;
  for(u-=100;u<8000;u+=5){
    const q=read(u/1000),part=q.part==='Haversian canal'?'Subchondral bone':q.part;
    if(part!==order.at(-1))order.push(part);
    if(q.organ===to)break;
    if(q.organ===name){if(part==='Joint cavity'){if(!fluid)cleft=u;fluid+=5}}
    else assert.equal(q.organ,from,msg)}
  assert.deepEqual(order,layers,msg);
  assert.ok(fluid>=55&&fluid<=75,msg+' fluid '+fluid+' µm');
  return (cleft+fluid/2)/1000}

// Trace the epitenon and outer sheath across the start of the closed contour.
// An abrupt change of collagen texture here used to leave a line across both layers.
// At 4 µm/px the collagen texture is still at full strength, while the fine
// stain grain that otherwise trips this contrast check has faded out.
function sheath(at,where){
  for(const x of [65.34,65.44]){
    let prev=at(x,1683.64,4).rgb;
    for(let i=1;i<=240;i++){
      const rgb=at(x,1683.64+i/10000,4).rgb;
      assert.ok(rgb.every((v,k)=>Math.abs(v-prev[k])<6),where+' sheath seam at '+x);
      prev=rgb}}}

let points=0,profiles=0;
for(const sex of [0,1])for(const side of [1,-1]){
  E.setSex(sex);
  const at=(x,y,px)=>E.identify(side*x*1000,y*1000,px),where='sex '+sex+', side '+side;
  for(const [x,y,name,part] of sites){
    const q=at(x,y,2),msg=where+' at '+x+', '+y;
    assert.equal(q.organ,name,msg);if(part)assert.equal(q.part,part,msg);
    points++}
  console.log(where,'shaft separation, cover, malleolar height difference (mm)',...shafts(at,where));
  sheath(at,where);
  const check=(...args)=>{profiles++;return bearing(at,where,...args)};
  for(let x=79;x<=105;x++)check('Ankle joint','Tibia','Talus',x,1661,0,1);
  for(let y=1669;y<=1675;y++)check('Ankle joint','Tibia','Talus',71.5,y,1,0);
  for(let y=1669;y<=1677;y++)check('Ankle joint','Talus','Fibula',107,y,1,0);
  // The posterior facet arches up centrally and descends more steeply laterally.
  const facet=[];
  for(let x=84;x<=108;x++)facet[x]=check('Subtalar joint','Talus','Calcaneus',x,1689,0,1);
  assert.ok(facet[84]>facet[94]+0.4&&facet[108]>facet[94]+2,where+' posterior facet curvature');
  for(const x of [90,95,100]){
    let base=0,sole=0,septa=0,origin=0;
    for(let i=0;i<=300;i++){
      const y=1726+i/10,q=at(x,y,4);
      if(q.organ==='Calcaneus')base=y;
      if(q.organ==='Plantar aponeurosis')origin++;
      if(q.organ==='Heel fat pad'&&q.part==='Fibrous septum')septa++;
      if(q.organ==='Skin')sole=y;
      assert.notEqual(q.organ,'Skeletal muscle',where+' muscle under heel')}
    assert.ok(x===100?origin===0:origin>=15&&origin<=32,where+' plantar origin at '+x);
    assert.ok(sole-base>16&&sole-base<25&&septa>0,where+' heel at '+x)}
  // The long flexor tendon must have room on both sides where the
  // plane grazes it before it passes behind the medial malleolus.
  for(let y=1575;y<1610;y++){
    const x=78.92-0.059*(y-1540);
    assert.equal(at(x,y,4).organ,'Flexor digitorum longus tendon',where);
    for(const d of [-1.5,1.5])assert.equal(at(x+d,y,4).organ,y<1590?'Leg':'Ankle',where+' tendon at '+y)}
  // Surface receptors are placed by a hash of world coordinates. The tour
  // uses the positive-x heel, where the new skin landmarks must hold in both sexes.
  if(side===1)for(const [x,y,label] of [[94.883,1752.536,'Meissner corpuscle'],[92.726,1750.939,'Pacinian corpuscle'],[95.78,1750.543,'Eccrine sweat gland']]){
    assert.equal(at(x,y,2).part,label,where);points++}}
console.log('Foot and ankle passed at',points,'landmarks and',profiles,'profiles');
