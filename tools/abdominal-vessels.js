// Mesenteric vessels and the transition from aorta to muscular arteries.
// Run node tools/abdominal-vessels.js after node build.js.
const assert=require('node:assert/strict'),{blood,engine}=require('./lib'),E=engine();
const at=(x,y,px)=>E.identify(x*1000,y*1000,px);
const sma='Superior mesenteric artery',smv='Superior mesenteric vein',ima='Inferior mesenteric artery',
  cel='Coeliac trunk',ao='Abdominal aorta',gas='Left gastric artery';

// Check the actual confluence behind the neck, where the interactive
// slide correctly shows pancreatic tissue over all three venous lumens.
// The plaque has the same organ name and outline as the aorta. The
// branch connections belong to the underlying vessel on the normal slide.
const {org,sdf}=require('./debug').ev('({org:plane().ORG.filter(o=>!o.path),sdf})');
for(const [a,b,x,y] of [[smv,'Portal vein',-4,705],[smv,'Splenic vein',-4,705],[sma,ao,8,704]]){
  const p=org.find(o=>o.name===a),q=org.find(o=>o.name===b);
  for(const [u,v] of [[p,q],[q,p]]){
    assert.ok(sdf(u.sh,x,y)<-0.5,u.name);
    assert.ok(u.join.some(j=>j===v.sh||j.sh===v.sh&&x>j.bx[0]&&y>j.bx[1]&&x<j.bx[2]&&y<j.bx[3]),u.name)}
}

// Walk out through both walls into adjacent tissue or a vessel
// lying behind this one. Losing one bank at an overlap is an error.
function walls(x,y,px,name){
  for(const sign of [-1,1]){
    const seen=new Set();
    for(let i=0;i<600;i++){
      const p=at(x+i*sign/100,y,px);
      if(p.organ!==name)break;
      seen.add(p.part)}
    for(const part of ['Blood','Tunica media','Adventitia'])assert.ok(seen.has(part),[name,sign,part,px].join(' '))}
}
function mouth(x,y,u,v,px,branch,parent){
  const n=Math.ceil(100*Math.hypot(u-x,v-y)),seen=[];
  for(let i=0;i<=n;i++){
    const a=x+(u-x)*i/n,b=y+(v-y)*i/n,q=at(a,b,px);
    assert.ok(blood.has(q.part),[a,b,px,q.organ,q.part].join(' '));
    if(seen.at(-1)!==q.organ)seen.push(q.organ)}
  assert.deepEqual(seen,[branch,parent])}
for(const sex of [0,1]){
  E.setSex(sex);
  E.setPlane(0);
  for(const px of [1,4,16]){
    for(const [x,y,name] of [[-4,705,'Pancreas'],[8,704,'Pancreas'],[-5.2,716.5,smv],[4.6,715.5,sma],
        [-8,730,'Duodenum'],[2,730,'Duodenum'],[4,744,'Renal vein']])assert.equal(at(x,y,px).organ,name);
    walls(-5.2,716.5,px,smv);
    walls(4.6,715.5,px,sma)}
  E.setPlane(1);
  for(const px of [1,4,16]){
    mouth(-18.6,598,-21.5,604,px,gas,cel);
    mouth(-22,605,-10,604,px,cel,ao);
    mouth(-22,621,-13,615,px,sma,ao);
    mouth(-28.45,702.7,-19,698,px,ima,ao);
    walls(-29.8,706.3,px,ima);
    // Anterior to posterior: the left renal vein and D3 occupy
    // successive levels of the aortomesenteric angle.
    for(const [x,y,name] of [[-30,624.5,'Splenic vein'],[-30,645,sma],[-24,645,'Left renal vein'],[-14,645,ao],
        [-35,688,sma],[-27.7,688,'Duodenum'],[-14,688,ao],[-15,721,ao]])assert.equal(at(x,y,px).organ,name)}
  // The media continues out of the aorta round the lips of each ostium.
  for(const [x,y] of [[-15.32,600.12],[-16.6,608.04],[-17.12,613.12],[-18.56,623.16],[-24.04,697.48],[-24.16,702.12]]){
    const layers=new Set();
    for(let i=-80;i<=80;i++)layers.add(at(x+i/1000,y,1).part);
    for(const part of ['Tunica media','Elastic lamella'])assert.ok(layers.has(part),[x,y,part].join(' '))}
}
console.log('Abdominal arterial ostia, elastic media, aortomesenteric angle and portal confluence passed in both anatomies.');
