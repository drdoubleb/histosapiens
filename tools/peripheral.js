// Trace the sensory fibres through each ganglion and distinguish them
// from the sympathetic cell field. Positions in mm except pixel size.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine(),at=(x,y,p=0.5)=>E.identify(x*1000,y*1000,p);
function root(side,px){
  const path=[[7.1,-5.27],[8.6,-5.4],[10.4,-5.88],[12.6,-5],[14.6,-4.5]],names=[];
  for(let i=1;i<path.length;i++){
    const [x,y]=path[i-1],[u,v]=path[i];
    for(let j=0;j<=100;j++){
      const q=at(58.5+side*(x+(u-x)*j/100),51+y+(v-y)*j/100,px);
      if(names.at(-1)!==q.organ)names.push(q.organ);
      assert.match(q.part,/^(Myelinated axons|Schwann cell nucleus|Nerve fibres|Myelinated nerve fibres)$/)
    }}
  assert.deepEqual(names,['Dorsal root','Dorsal root ganglion','Spinal nerve'])
}
// Follow radial rays from the centre of a nucleolus to the outer
// surface of the soma. Count rays which meet the satellite cell cuff.
function cuff(x,y){
  let count=0;
  for(let i=0;i<32;i++){
    const th=Math.PI*i/16;
    for(let r=0;r<50;r+=0.5){
      const p=at(x+Math.cos(th)*r/1000,y+Math.sin(th)*r/1000).part;
      if(['Nucleolus','Nucleus','Ganglion cell'].includes(p))continue;
      if(p==='Satellite cell')count++;
      break
    }}
  return count
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  assert.equal(at(30.0015,236.007).part,'Nucleolus');
  const n=cuff(30.0015,236.007);
  assert.ok(n>0&&n<32,'sympathetic satellite coverage '+n);
  for(const side of [-1,1]){
    assert.equal(at(side*69.56,1704.35).part,'Perineurium');
    assert.equal(at(side*69.7,1704.35).part,'Epineurium')}
  assert.deepEqual([65.45,65.49,65.54,65.6,65.64].map(x=>at(x,1090,3).part),
    ['Myelinated axons','Perineurium','Interfascicular epineurium','Perineurium','Myelinated axons']);
  assert.deepEqual([297,297.04,297.1].map(x=>at(x,906.95,3).part),
    ['Epineurium','Perineurium','Myelinated axons']);
  for(const px of [0.25,0.5,0.95]){
    const xs=at(69.036,1704.3555,px),ls=at(66.0045,1089.9935,px);
    assert.equal(xs.part,'Schwann cell nucleus');assert.equal(ls.part,'Schwann cell nucleus');
    const row=[1704.354,1704.352,1704.350].map(y=>at(69.0525,y,px));
    assert.deepEqual(row.map(q=>q.part),['Axon','Myelin sheath','Endoneurium']);
    assert.ok(row[1].rgb[1]>row[0].rgb[1]+20&&row[0].rgb[0]>xs.rgb[0]+40)}
  E.setPlane(2);
  for(const side of [-1,1])for(const px of [0.5,4,16])root(side,px);
  assert.equal(at(69.3445,45.692).part,'Nucleolus');
  assert.equal(cuff(69.3445,45.692),32)
}
console.log('Peripheral nerve sheaths, Schwann nuclei, sympathetic and sensory ganglia and both dorsal root paths passed in both anatomies.');
