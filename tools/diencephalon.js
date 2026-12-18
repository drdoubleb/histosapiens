// Deep nuclei and ventricular continuity, in mm.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
for(const sex of [0,1]){
  E.setSex(sex);
  const at=(x,y,p=4)=>E.identify(1000*x,1000*y,p);
  function trace(x,y,X,Y){
    const n=Math.ceil(Math.hypot(X-x,Y-y)/0.004),seq=[];
    for(let i=0;i<=n;i++){
      const q=at(x+(X-x)*i/n,y+(Y-y)*i/n);
      const label=q.part==='Ependyma'?q.part:q.organ;
      if(seq.at(-1)!==label)seq.push(label)
    }
    return seq
  }
  E.setPlane(0);
  for(const s of [-1,1]){
    assert.deepEqual(trace(0,75,3*s,75),['Third ventricle','Ependyma','Thalamus']);
    assert.deepEqual(trace(15*s,61.8,15*s,64),['Lateral ventricle','Ependyma','Caudate nucleus']);
    assert.deepEqual(trace(24*s,80,34*s,80),['Globus pallidus','Putamen']);
    assert.equal(at(22.5*s,72.5).organ,'Internal capsule')
  }
  E.setPlane(1);
  assert.deepEqual(trace(6,56.98,6,61),['Tela choroidea','Choroid plexus','Third ventricle']);
  assert.deepEqual(trace(4,63,4,76),['Third ventricle','Ependyma','Thalamus','Ependyma','Third ventricle']);
  assert.equal(at(4,70,16).part,'Interthalamic adhesion');
  // Clear channels from the recesses to the body and from there into the aqueduct.
  assert.deepEqual(trace(-11,99,-9,91),['Third ventricle']);
  assert.deepEqual(trace(-9,91,-6,82),['Third ventricle']);
  assert.deepEqual(trace(-6,82,2,76),['Third ventricle']);
  assert.deepEqual(trace(2,76,18,79.95),['Third ventricle']);
  assert.deepEqual(trace(18,79.95,21,81.5),['Third ventricle','Cerebral aqueduct']);
  assert.deepEqual(trace(21,81.5,22,84.75),['Cerebral aqueduct']);
  for(const [x,y,organ] of [[0,92,'Hypothalamus'],[0.5,100.6,'Mammillary body'],[-17.85,101.65,'Optic chiasm'],
    [-12,66,'Fornix'],[24.5,76,'Pineal gland']])assert.equal(at(x,y).organ,organ)
}
console.log('Deep nuclei, ependyma, third ventricle and open aqueduct passed in both anatomies.');
