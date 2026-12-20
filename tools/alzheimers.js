// Compare the same brain before and after temporal atrophy. Count retained
// neurons in CA1 and CA3 separately, including cells with tangles.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine(),c=E.pathologies.find(v=>v.id==='alzheimers');
assert.deepEqual(c.stains,['abeta','ptau']);
const at=(x,y)=>E.identify(x,y,0.25);
function neurons(x,y,id){
  E.setPathology(id);
  let total=0,tangled=0;
  for(let i=-350;i<=350;i+=5)for(let j=-240;j<=240;j+=5){
    const {part}=at(x+i,y+j);
    if(part.endsWith('pyramidal neuron'))total++;
    if(part.endsWith('neurofibrillary tangle')){total++;tangled++}
  }
  return {total,tangled}
}
for(const side of [-1,1]){
  const x=side*29500;
  E.setPathology('');
  assert.equal(at(x,94850).part,'White matter');
  const dentate=at(side*23140,100980);
  assert.match(dentate.part,/granule cell layer/);
  E.setPathology(c.id);
  assert.deepEqual(at(side*23140,100980),dentate);
  for(const [y,part] of [[93936,'Ependyma'],[94850,'Alzheimer · enlarged temporal horn'],
      [97664,'Ependyma'],[97730,'Alveus']])assert.equal(at(x,y).part,part);
  for(const [u,v,ca1] of [[29630,102370,true],[27130,98260,false]]){
    const a=neurons(side*u,v,''),b=neurons(side*u,v,c.id),retained=b.total/a.total;
    assert(a.total>2500&&a.tangled===0);
    assert(ca1?retained>0.24&&retained<0.45:retained>0.77&&retained<0.98);
    assert(ca1?b.tangled>b.total/10:b.tangled<b.total/10)
  }
}
// The rim and the core of the same plaque give opposite reactions.
// A stain change must preserve the target, the camera and its label.
for(const [id,positive,feature] of [
  ['tangle','ptau','neurofibrillary tangle'],['cortical-tangle','ptau','neurofibrillary tangle'],
  ['neuritic-plaque','abeta','amyloid core'],['diffuse-plaque','abeta','diffuse plaque'],
  ['dystrophic-neurites','ptau','dystrophic neurite']]){
  const s=c.stops.find(f=>f.id===id),x=s.x*1000,y=s.y*1000;
  for(const stain of c.stains)for(const active of ['',c.id]){
    E.setPathology(active);E.setStain(stain);
    const {part,rgb:[r,g,b]}=at(x,y);
    if(active)assert.equal(part,'Alzheimer · '+feature);
    assert.equal(r-g>18&&g-b>9,!!active&&positive===stain,id+' / '+stain)
  }
}
E.setStain();E.setPathology('');
assert.match(at(47536,94894).part,/^Layer/);
E.setPathology(c.id);
assert.match(at(47536,94894).part,/widened subarachnoid space/);
assert.match(at(50000,98000).part,/thinned cortex/);
console.log('alzheimers: bilateral temporal horns, CA1 vs CA3, dentate preservation, cortical atrophy, tangles and two plaque patterns with paired stains')
