// Run after node build.js. Check both thighs, the two compartments of each knee and
// the separate synovial joint on the head of the fibula.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const sites=[
  [76,1078,'Adductor magnus'],[96,1078,'Vastus medialis'],[143,1078,'Vastus lateralis'],
  [159.5,1078,'Iliotibial tract','Fascia lata'],[64.6,1210,'Adductor magnus tendon','Tendon'],
  [67.42,1230,'Adductor magnus tendon','Enthesis · calcified fibrocartilage'],
  [65.75,1244,'Knee joint','Enthesis · calcified fibrocartilage'],
  [133.47,1240,'Knee joint','Enthesis · calcified fibrocartilage'],
  [64.2,1263,'Knee joint','Medial collateral ligament'],
  [136.7,1263,'Knee joint','Lateral collateral ligament'],
  [135.9,1283.75,'Knee joint','Enthesis · calcified fibrocartilage'],
  [135.9,1283.9,'Fibula','Cortical bone'],[128,1289.725,'Proximal tibiofibular joint','Joint cavity']
];
let profiles=0;
for(const sex of [0,1])for(const s of [1,-1]){
  E.setSex(sex);
  const at=(x,y)=>E.identify(s*x*1000,y*1000,2);
  for(const [x,y,organ,part] of sites){
    const p=at(x,y),where=[sex,s*x,y].join(' ');
    assert.equal(p.organ,organ,where);
    if(part)assert.equal(p.part,part,where)}
  // A thin strip of capsule could previously run along both free faces of a meniscus.
  function profile(x,a,b,expected){
    const parts=[];
    for(let y=a;y<=b;y+=0.005){
      const q=at(x,y).part,p=q==='Radial tie fibres'?E.identify(s*x*1000,y*1000,4).part:q;
      if(p!==parts.at(-1))parts.push(p)}
    assert.deepEqual(parts,expected,[sex,s*x,a,b].join(' '));
    profiles++}
  const ac='Articular cartilage',fluid='Joint cavity',cc='Calcified cartilage';
  profile(73,1264.1,1266.05,[ac,fluid,'Medial meniscus',fluid,ac]);
  profile(126,1264.1,1266.55,[ac,fluid,'Lateral meniscus',fluid,ac]);
  profile(81,1265.5,1266.4,[ac,fluid,ac]);
  profile(118,1265.5,1266.4,[ac,fluid,ac]);
  profile(128,1289.035,1290.42,[cc,ac,fluid,ac,cc]);
  // Follow the distal attachment of the MCL: the subcutis must stay outside it.
  for(let i=0;i<10;i++){
    const y=1300+i;
    let lig=false,bone=false;
    for(let x=64;x<69;x+=0.015){
      const p=at(x,y);
      if(p.organ==='Tibia'){bone=true;break}
      if(p.organ==='Knee joint')lig=true;
      if(lig)assert.equal(p.organ,'Knee joint',[s*x,y].join(' '))}
    assert.ok(lig&&bone);profiles++}
}
console.log('Thigh and knee passed at '+(sites.length*4)+' landmarks and '+profiles+' profiles');
