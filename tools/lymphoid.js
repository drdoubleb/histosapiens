// Trace the capsule-facing and deep poles of a secondary follicle.
// Positions are in micrometres. Use the built slide for both the tissue
// names and the transmitted colour, independently of renderer helpers.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib');
const E=engine(),at=(x,y,p)=>E.identify(x,y,p);
const light='Germinal centre · light zone',dark='Germinal centre · dark zone';
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [4,16,64]){
    const row=[];
    for(let y=394290;y<396170;y+=2){
      const {organ,part}=at(155290,y,px);
      assert.equal(organ,'Axillary lymph node');
      if(part!==row.at(-1))row.push(part)}
    assert.deepEqual(row,['Capsule','Subcapsular sinus','Paracortex','Mantle zone',light,
      'Germinal centre',dark,'Mantle zone','Paracortex','Medullary sinus','Medullary cord'])}
  for(const [x,y,name,bed] of [
    [155324.3,394979.4,'Tingible body macrophage','Germinal centre'],
    [155250,394325,'Lymphatic sinus lining','Subcapsular sinus'],
    [151662,399548,'Lymphatic sinus lining','Medullary sinus'],
    [-115449.5,760225,'Eosinophil','Lamina propria'],
    [-100141.4,812167.7,'Eosinophil','Villus core']]){
    for(const px of [0.25,1])assert.equal(at(x,y,px).part,name);
    assert.equal(at(x,y,8).part,bed)}
}
// The poles must be distinguishable even after the nuclei become
// unresolved. Measure the same points throughout the handover.
const rand=rng(853),fields=[[],[]],scales=[0.25,1,2,3,4,8,16];
for(let i=0;i<15000;i++){
  const x=155290+220*(rand()-0.5),y=394980+250*(rand()-0.5);
  const zone=[light,dark].indexOf(at(x,y,8).part);
  if(zone>=0)fields[zone].push(scales.map(p=>at(x,y,p).rgb[1]))}
const mean=fields.map(f=>{
  assert.ok(f.length>1000);
  return scales.map((p,j)=>f.reduce((a,b)=>a+b[j],0)/f.length)});
for(let i=0;i<scales.length;i++)assert.ok(mean[0][i]>mean[1][i]+10,'Lost polarity at '+scales[i]);
for(const zone of mean)assert.ok(Math.max(...zone)-Math.min(...zone)<6,zone.join(', '));
console.log('lymphoid: cortex to medulla, sinus lining, macrophage, intestinal eosinophils and follicle polarity passed');
