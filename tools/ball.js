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
  [98.7,884.76,'Hip joint','Joint cavity'],
  [98.7,886.9,'Hip joint','Calcified cartilage'],
  [98.7,884,'Hip joint','Articular cartilage'],
  [98.7,885,'Hip joint','Articular cartilage'],
  [98.7,887.1,'Femoral head','Subchondral bone'],
  [115,888.8,'Acetabular labrum','Fibrocartilage'],
  [77.3,917,'Ligament of head of femur','Ligamentum teres'],
  [79,926,'Hip joint','Transverse acetabular ligament'],
  [132,910,'Gluteus minimus tendon','Enthesis · fibrocartilage'],
  [132,910.4,'Gluteus minimus tendon','Enthesis · calcified fibrocartilage'],
  [147,908.6,'Gluteus medius tendon','Enthesis · fibrocartilage'],
  [147,909,'Gluteus medius tendon','Enthesis · calcified fibrocartilage']
];
const layers=['Subchondral bone','Calcified cartilage','Articular cartilage','Joint cavity',
              'Articular cartilage','Calcified cartilage','Subchondral bone'];
let points=0,profiles=0;
for(const sex of [0,1])for(const side of [1,-1]){
  E.setSex(sex);
  const at=(x,y,px)=>E.identify(side*x*1000,y*1000,px),where='sex '+sex+', side '+side;
  for(const [x,y,organ,part] of sites){
    const q=at(x,y,4);
    assert.deepEqual([q.organ,q.part],[organ,part],where+' at '+x+', '+y);
    points++}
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
