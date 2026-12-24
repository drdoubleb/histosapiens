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
  // From the joint centre, measure the curve at each free tip.
  // The free faces still clear both cartilage surfaces behind that tip.
  for(const [x,y,dir,name] of [[75.8,1265.53,-1,'Medial meniscus'],[121.9,1265.75,1,'Lateral meniscus']]){
    const edge=dy=>{
      let i=0;
      while(i<350&&at(x+dir*i/1000,y+dy).part===fluid)i+=2;
      assert.equal(E.identify(s*(x*1000+dir*i),(y+dy)*1000,4).part,name);
      return i
    };
    const tip=edge(0);
    assert(tip>70&&tip<200);
    for(const side of [edge(-0.1),edge(0.1)])
      assert(side-tip>15&&side-tip<110,'rounded free margin');
    profile(x+0.26*dir,y-0.5,y+0.5,[ac,fluid,name,fluid,ac]);
    // The capillary-bearing rim must grade into capsule. Sample the
    // coarse matrix tone to exclude individual collagen bundles.
    const green=u=>E.identify(s*(dir<0?u:199-u)*1000,1264100,390).rgb[1];
    const start=green(67.6),end=green(70),span=Math.abs(end-start);
    let prev=start;
    for(let u=67.66;u<=70;u+=0.06){
      const g=green(u);
      assert(Math.abs(prev-g)<span/3,'capsular transition');
      prev=g
    }
  }
  // Both ends of the intercondylar pad have a thin intima wrapping a
  // rounded core. Measure along the long axis, then move off centre.
  for(const [x,y,dir] of [[88,1265.2,1],[113.4,1265.75,-1]]){
    const lining=dy=>{
      let a=0;
      const part=()=>at(x+a*dir/1000,y+dy).part;
      while(a<900&&part()===fluid)a++;
      const start=a;
      while(a<900&&part()==='Synovial membrane')a++;
      assert(a-start>=18&&a-start<=44,[x,y,dy,start,a].join(' '));
      assert.equal(part(),'Subsynovial tissue');
      return start
    };
    const tip=lining(0);
    assert(lining(-0.23)+lining(0.23)>2*tip+45,'rounded synovial reflection')
  }
  // Follow the lining into the recess. A fluid cleft must remain
  // between the villi and the edge of either cartilage cap.
  for(const y of [1259.73,1260,1260.3,1260.53,1261.12])for(const med of [true,false]){
    const parts=[];
    let gap=0;
    for(let u=68.4;u<69.2;u+=0.005){
      const p=at(med?u:199-u,y).part;
      if(p===fluid)gap++;
      if(p!==parts.at(-1))parts.push(p)
    }
    assert.deepEqual(parts.slice(-3),['Synovial membrane',fluid,ac]);
    assert(gap>26,'fluid beside the cartilage');
    assert(!parts.some(p=>p.includes('meniscus')),'lining reaches the upper attachment')
  }
  // Keep the adipose lobules above the meniscus visible even when
  // individual cells recede. At low power they used to turn solid pink.
  for(const dir of [1,-1]){
    const green=px=>{
      let sum=0;
      for(let i=0;i<32;i++)for(let j=0;j<32;j++){
        const u=67120+i*24;
        sum+=E.identify(s*(dir>0?u:199000-u),1259940+j*24,px).rgb[1]
      }
      return sum/1024
    };
    assert(Math.abs(green(16)-green(32))<4,'fat lobule tone')
  }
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
