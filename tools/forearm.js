// Check the visible coronal section, including the outline that replaces the body's mitten.
// Run node build.js, then node tools/forearm.js.
const assert=require('node:assert/strict'),{engine,BUILD,BOX,stops}=require('./lib.js'),E=engine(BUILD,0,0);
const angle=(dx,dy)=>Math.atan2(dx,dy)*180/Math.PI;
const tour=new Map(stops().map(s=>[s.t,s]));
const targets=[
  ['Hand','Third metacarpal'],['Wrist','Capitate'],
  ['Triangular fibrocartilage','Triangular fibrocartilage','Fibrocartilage'],
  ['Finger joint','Proximal interphalangeal joint','Joint cavity']
];

// Find the two edges of each structure to within 2 µm. For skin, take the outside of the whole limb.
function section(at,y,x0,x1){
  const row={};
  const edge=(x,step,name)=>{
    for(let h=step/2;Math.abs(h)>0.001;h/=2)if(at(x+h,y).organ===name)x+=h;
    return x};
  for(let x=x0;x<=x1;x+=0.5){
    const name=at(x,y).organ;
    if(!['Skin','Humerus','Ulna','Radius','Third metacarpal'].includes(name))continue;
    if(!row[name])row[name]={lo:x};
    row[name].hi=x}
  for(const [name,r] of Object.entries(row)){
    r.lo=edge(r.lo,-0.5,name);r.hi=edge(r.hi,0.5,name);
    r.mid=(r.lo+r.hi)/2;r.width=r.hi-r.lo}
  return row}

for(const sex of [0,1])for(const side of [1,-1]){
  E.setSex(sex);
  const where='sex '+sex+', side '+side,at=(x,y,px=32)=>E.identify(side*x*1000,y*1000,px);
  // The radial nerve pierces the septum between the two muscle profiles.
  const membrane='Interosseous membrane of forearm',septum='Lateral intermuscular septum';
  for(const [x,y,name,part] of [[232,483,'Triceps brachii'],[194,552,'Brachialis'],
    [223,510,'Brachialis'],[230.51,510,septum],[220.7,493,'Radial nerve','Nerve fascicle'],
    [222.27,495.72,'Radial collateral artery','Blood'],[238,700,membrane,'Central band']])
    for(const px of [1,4,16]){
      const q=at(x,y,px),msg=where+' at '+x+', '+y+', '+px+' µm/px';
      assert.equal(q.organ,name,msg);
      if(part)assert.equal(q.part,part,msg)}
  // A millimetre-scale ridge on the way into the elbow shows up as a sudden
  // change of slope on either side of a shaft, even with the right overall axis.
  for(const [name,y0,y1] of [['Humerus',545,572],['Ulna',644,656],['Radius',648,662]]){
    let a,b;
    for(let y=y0;y<=y1;y++){
      const c=section(at,y,190,252)[name];
      if(a)for(const k of ['lo','hi'])assert.ok(Math.abs(c[k]-2*b[k]+a[k])<0.18,where+' '+name+' ridge at '+(y-1));
      a=b;b=c}}
  // The common flexor tendon stays inside the muscle, deep to the fascia.
  for(let y=612;y<=630;y++){
    const line=[];
    for(let x=1870;x<1990;x++){
      const n=at(x/10,y).organ;
      if(n!==line[line.length-1])line.push(n)}
    const i=line.indexOf('Common flexor tendon');
    assert.ok(i>0&&line[i-1]==='Flexor muscles'&&line[i+1]==='Flexor muscles',where+' flexor tendon at '+y)}
  // The central band runs down and medially, spanning the full space in its middle.
  for(const y of [690,702,720]){
    const {Ulna:u,Radius:r}=section(at,y,210,265);
    assert.equal(at(u.hi+0.02,y).organ===membrane,y!==690,where+' ulnar insertion');
    assert.equal(at(r.lo-0.02,y).organ===membrane,y!==720,where+' radial origin')}
  const shaft=(name,y0,y1,x0,x1)=>angle(section(at,y1,x0,x1)[name].mid-section(at,y0,x0,x1)[name].mid,y1-y0);
  const hum=shaft('Humerus',455,540,180,230),hand=shaft('Third metacarpal',854,875,240,310);
  const rows=[];
  for(let y=665;y<=785;y+=5){
    const {Skin:skin,Ulna:u,Radius:r}=section(at,y,185,300),msg=where+' at y '+y;
    assert.ok(skin&&u&&r,msg+' missing outline or bone');
    assert.ok(u.lo-skin.lo>5&&skin.hi-r.hi>5,msg+' bone too near skin');
    assert.ok(r.lo-u.hi>3,msg+' shafts too close');
    rows[y]={axis:(r.mid+u.mid)/2,skin}}
  // Measure each half before the metaphyseal flare. An overall angle alone misses a return bend near the wrist.
  const upper=angle(rows[715].axis-rows[665].axis,50),lower=angle(rows[765].axis-rows[715].axis,50);
  const carry=upper-hum,outline=angle(rows[770].skin.mid-rows[700].skin.mid,70);
  assert.ok(carry>10&&carry<13,where+' carrying angle '+carry);
  assert.ok(Math.abs(upper-lower)<1,where+' change in forearm axis '+(upper-lower));
  assert.ok(Math.abs(hand-lower)<1,where+' wrist deviation '+(hand-lower));
  assert.ok(Math.abs(outline-lower)<2.5&&rows[665].skin.width>rows[770].skin.width+12,where+' forearm taper');
  for(const [title,name,part] of targets){
    const {x,y}=tour.get(title),q=at(x,y,4);
    assert.equal(q.organ,name,where+' '+title);
    if(part)assert.equal(q.part,part,where+' '+title)}
  // The thumb now extends past the old slide edge. The gaps beside and between the fingers must show glass.
  assert.equal(at(348,911).organ,'Distal phalanx of the thumb',where);
  assert.equal(at(355,913).organ,'Skin',where);
  assert.equal(at(BOX[0][2],913).organ,'Glass',where);
  for(const x of [227,260,283,310])assert.equal(at(x,954).organ,'Glass',where+' at '+x);
  for(const [x,finger] of [[250,'little'],[273,'ring'],[298,'middle'],[323,'index']])
    assert.ok(at(x,954).organ.endsWith('phalanx of the '+finger+' finger'),where+' '+finger);
  console.log(where,'carrying angle',carry.toFixed(2),'degrees, proximal and distal shafts',upper.toFixed(2),lower.toFixed(2),'third metacarpal',hand.toFixed(2))}
console.log('Forearms and hands passed');
