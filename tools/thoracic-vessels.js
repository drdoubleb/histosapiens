// Thoracic great vessels and coronary profiles. Run node tools/thoracic-vessels.js after node build.js.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const at=(x,y,px)=>E.identify(x*1000,y*1000,px);
const blood=new Set(['Blood','Leukocyte','Monocyte','Basophil','Platelet']);
const svc='Superior vena cava',aorta='Aorta';

// A single wall crossing the mouth can disappear at low power. Trace the
// exposed lumen in 10 µm steps and require exactly one change of vessel.
function mouth(px,branch,parent,x,y,u,v){
  const n=Math.ceil(100*Math.hypot(u-x,v-y)),seen=[];
  for(let i=0;i<=n;i++){
    const a=x+(u-x)*i/n,b=y+(v-y)*i/n,q=at(a,b,px);
    assert.ok(blood.has(q.part),[q.organ,q.part,a,b,px].join(' '));
    if(seen.at(-1)!==q.organ)seen.push(q.organ)}
  assert.deepEqual(seen,[branch,parent])}

for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [1,4,16]){
    mouth(px,'Brachiocephalic trunk',aorta,13.7,337,14.6,343);
    mouth(px,'Left common carotid artery',aorta,22,330,22,346);
    mouth(px,'Left subclavian artery',aorta,34,330,32,349);
    mouth(px,'Right brachiocephalic vein',svc,-29,307,-20,320);
    mouth(px,'Left brachiocephalic vein',svc,-11.6,314,-20,320);
    mouth(px,svc,'Right atrium',-21,405,-21,425);
    mouth(px,'Right superior pulmonary vein','Left atrium',25,415,37,417);
    mouth(px,'Right inferior pulmonary vein','Left atrium',26,424,34,425);
    mouth(px,'Left superior pulmonary vein','Left atrium',60,413.2,41,416);
    mouth(px,'Left inferior pulmonary vein','Left atrium',63,427.8,42,424);

    // Preserve superposition at the thoracic inlet and at the hila.
    for(const [x,y,organ] of [[0,313,'Trachea and bronchi'],[28,306,'Left brachiocephalic vein'],
      [-49.5,298,'Clavicle'],[38.7,297,'Clavicle'],[61,298,'Clavicle'],
      [-35.5,401.5,'Right pulmonary artery'],[-20,399,svc],[2,398,aorta],
      [18,397,'Pulmonary trunk'],[49.5,379.5,'Left pulmonary artery']]){
      assert.equal(at(x,y,px).organ,organ,[x,y,px].join(' '))}

    // Both pairs of coronary vessels have their own wall before the fat.
    for(const [x,y,dx,name] of [[-34.66,446.56,-1,'Right coronary artery'],
      [-35.93,449.96,-1,'Small cardiac vein'],[69.3,441,1,'Circumflex artery'],
      [71.05,444.85,1,'Great cardiac vein']]){
      const seen=new Set();
      for(let i=0;i<=250;i++){
        const q=at(x+dx*i/100,y,px);
        if(q.organ!==name){seen.add(q.organ);break}
        seen.add(q.part)}
      for(const part of ['Blood','Tunica media','Adventitia','Epicardial fat'])assert.ok(seen.has(part),name+' '+part)}}
}
// In the sagittal projection the trachea and oesophagus obscure the
// middle of the arch. Walk through the joins on either side of them.
E.setPlane(1);
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [1,4,16]){
    mouth(px,'Ascending aorta','Aortic arch',-41,370,-41,358);
    mouth(px,'Aortic arch','Descending aorta',11.8,394,14,408)}}
console.log('Arch branches, brachiocephalic veins, pulmonary vessels and coronary walls passed in both anatomies.');
