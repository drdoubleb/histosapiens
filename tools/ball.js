// Anatomical checks on the coronal shoulder and hip. Run node tools/ball.js after node build.js.
// A tile can render correctly even if a layer has vanished or another organ has covered the site.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib.js'),E=engine(BUILD,0,0);
const sites=[
  [166.63,352.5,'Glenohumeral joint','Joint cavity'],
  [168.45,352.5,'Glenohumeral joint','Calcified cartilage'],
  [165.2,352.5,'Glenoid of scapula','Subchondral bone'],
  [167.1,352.5,'Glenohumeral joint','Articular cartilage'],
  [172.8,334.8,'Glenoid labrum','Fibrocartilage'],
  [170.6,367,'Glenoid labrum','Fibrocartilage'],
  [186,323.33,'Subacromial bursa','Synovial membrane'],
  [186,323.2,'Subacromial bursa','Bursal cavity'],
  [156.6,312,'Acromioclavicular joint','Fibrocartilage'],
  [189.5,326,'Supraspinatus tendon','Tendon'],
  [205,333.4,'Supraspinatus tendon','Enthesis · fibrocartilage'],
  [205,333.5,'Supraspinatus tendon','Enthesis · calcified fibrocartilage'],
  [127,321.8,'Supraspinatus','Skeletal muscle'],
  [127,325,'Scapula','Cortical bone'],
  [118.7,326.1,'Serratus anterior','Skeletal muscle'],
  [124,327,'Subscapularis','Skeletal muscle'],
  [217,460,'Deltoid tendon','Tendon'],
  [98.7,884.76,'Hip joint','Joint cavity'],
  [98.7,886.9,'Hip joint','Calcified cartilage'],
  [98.7,884,'Hip joint','Articular cartilage'],
  [98.7,885,'Hip joint','Articular cartilage'],
  [98.7,887.1,'Femoral head','Subchondral bone'],
  [115,888.8,'Acetabular labrum','Fibrocartilage'],
  [77.3,917,'Ligament of head of femur','Ligamentum teres'],
  [79,926,'Hip joint','Transverse acetabular ligament'],
  [74,943,'Ischium','Haematopoietic marrow'],
  [130,943,'Femoral neck','Fatty marrow'],
  [110.8,962,'Lesser trochanter','Cortical bone'],
  [113,962,'Lesser trochanter','Fatty marrow'],
  [151,914,'Greater trochanter','Fatty marrow'],
  [152,816,'Gluteus medius','Skeletal muscle'],
  [142,910.4,'Gluteus minimus tendon','Enthesis · fibrocartilage'],
  [142,910.75,'Gluteus minimus tendon','Enthesis · calcified fibrocartilage'],
  [157,911,'Gluteus medius tendon','Enthesis · fibrocartilage'],
  [156.75,911,'Gluteus medius tendon','Enthesis · calcified fibrocartilage']
];
const layers=['Subchondral bone','Calcified cartilage','Articular cartilage','Joint cavity',
              'Articular cartilage','Calcified cartilage','Subchondral bone'];
// Trace the facing edges towards the blade or the lung. The shortest line
// is often oblique, so compare points across rows as well as within a row.
function ribGap(at,where,rx,ry,target='Scapula'){
  const rib=[],facing=[],dir=target==='Scapula'?1:-1,msg=where+' rib at '+rx+', '+ry;
  // Scan in 0.5 mm steps and refine each crossing to within 4 µm.
  function edge(x,y,dx,name){
    for(let h=0.25;h>0.002;h/=2)if(at(x+dx*h,y,4).organ===name)x+=dx*h;
    return [x,y]}
  for(let j=-140;j<=140;j++){
    const y=ry+j/10;
    let last;
    for(let i=-14;i<=34;i++){
      const x=rx+dir*i/2,name=at(x,y,4).organ;
      if(name==='Rib')last=x;
      if(name===target){facing.push(edge(x,y,-dir,name));break}}
    if(last!==undefined)rib.push(edge(last,y,dir,'Rib'))}
  assert.ok(rib.length&&facing.length,msg+' missing rib or '+target);
  let gap=Infinity,start,end;
  for(const a of rib)for(const b of facing){
    const d=Math.hypot(b[0]-a[0],b[1]-a[1]);
    if(d<gap){gap=d;start=a;end=b}}
  if(target!=='Scapula'){
    assert.ok(gap>=2,msg+' only '+gap.toFixed(2)+' mm from '+target);
    const cortex=at(start[0]+0.35,start[1],4).part;
    assert.ok(cortex==='Cortical bone'||cortex==='Haversian canal',msg+' missing cortex');
    assert.equal(at(start[0]+0.02,start[1],4).part,'Periosteum',msg);
    assert.equal(at(end[0]-0.01,end[1],4).part,'Visceral pleura',msg);
    return gap.toFixed(1)}
  assert.ok(gap>=4,msg+' only '+gap.toFixed(2)+' mm from scapula');
  const order=[];
  for(let i=0;i<=100;i++){
    const x=start[0]+(end[0]-start[0])*i/100,y=start[1]+(end[1]-start[1])*i/100;
    const name=at(x,y,4).organ;
    if(name!==order[order.length-1])order.push(name)}
  assert.deepEqual(order,['Rib','Serratus anterior','Subscapularis','Scapula'],msg);
  return gap.toFixed(1)}
// Measure on the rendered section. Intersect the upper shaft at two levels and the neck
// across its waist, then use the midpoints of the cortices to find the axes.
function alignment(at,where){
  const femur=/^(Femur|Femoral neck|Femoral head|Greater trochanter|Lesser trochanter)$/;
  function middle(x,y,dx,dy){
    const inside=t=>femur.test(at(x+t*dx,y+t*dy,4).organ);
    assert.ok(inside(0)&&!inside(-25)&&!inside(25),where+' missing femoral cortex near '+x+', '+y);
    const edge=s=>{
      let lo=0,hi=25;
      while(hi-lo>0.005){
        const t=(lo+hi)/2;
        if(inside(s*t))lo=t;else hi=t}
      return s*(lo+hi)/2};
    return (edge(1)+edge(-1))/2}
  const x1=130+middle(130,990,1,0),x2=122+middle(122,1050,1,0),dx=x2-x1;
  const offset=((x1-98.7)*60-(990-909.5)*dx)/Math.hypot(dx,60);
  const a=47*Math.PI/180,c=Math.cos(a),s=Math.sin(a);
  const mid=middle(98.7+28*c,909.5+28*s,-s,c);
  const angle=180+(a+Math.atan2(mid,28)-Math.atan2(60,dx))*180/Math.PI;
  assert.ok(offset>=40&&offset<=45,where+' femoral offset '+offset+' mm');
  assert.ok(angle>=125&&angle<=135,where+' neck–shaft angle '+angle+'°');
  return offset.toFixed(1)+' mm offset, '+angle.toFixed(1)+'° neck–shaft angle'}
let points=0,profiles=0;
for(const sex of [0,1])for(const side of [1,-1]){
  E.setSex(sex);
  const at=(x,y,px)=>E.identify(side*x*1000,y*1000,px),where='sex '+sex+', side '+side;
  const lung=side>0?'Left lung':'Right lung';
  console.log(where,'scapula to ribs 1 and 2 (mm)',ribGap(at,where,116,330),ribGap(at,where,137,358));
  console.log(where,'lung to ribs 1 to 3 (mm)',ribGap(at,where,116,330,lung),ribGap(at,where,137,358,lung),ribGap(at,where,143,384,lung));
  for(const [x,y,organ,part] of sites){
    const q=at(x,y,4);
    assert.deepEqual([q.organ,q.part],[organ,part],where+' at '+x+', '+y);
    points++}
  assert.notEqual(at(147,806,4).organ,'Gluteus medius',where+' muscle over the iliac crest');
  // Walk in from the medial tip. A hollow outline alone would also pass the two marrow and cortex landmarks.
  let cortex=0,trabeculae=0;
  for(let x=110000;x<119000;x+=10){
    const q=at(x/1000,962,4);
    if(q.organ!=='Lesser trochanter')continue;
    if(q.part==='Cortical bone')cortex+=10;
    if(q.part==='Trabecular bone')trabeculae+=10}
  assert.ok(cortex>400&&cortex<1300&&trabeculae>400,where+' lesser trochanter, cortex '+cortex+' µm, trabeculae '+trabeculae+' µm');
  console.log(where,alignment(at,where));
  // Every two degrees across the bearing surface, walk out from the head into the socket in 5 µm steps.
  // Include 225 µm of bone at either end. A Haversian canal can lie within the subchondral plate.
  for(const [name,x,y,r,gap,lo,hi] of [['shoulder',189.5,352.5,21,3.1,-30,38],['hip',98.7,909.5,22.5,4,33,114]]){
    for(let a=lo;a<=hi;a+=2){
      const angle=a*Math.PI/180,dx=Math.cos(angle),dy=Math.sin(angle),order=[],msg=name+' '+where+' at '+a+'°';
      let fluid=0;
      for(let u=-225;u<gap*1000+225;u+=5){
        const t=r+u/1000,q=at(x-t*dx,y-t*dy,2);
        const part=q.part==='Haversian canal'?'Subchondral bone':q.part;
        if(part==='Joint cavity')fluid+=5;
        if(part!==order[order.length-1])order.push(part)}
      assert.deepEqual(order,layers,msg);
      assert.ok(Math.abs(fluid-65)<=5,msg+' has '+fluid+' µm of fluid');
      profiles++}
  }
}
console.log('Shoulder and hip passed at',points,'landmarks and',profiles,'profiles');
