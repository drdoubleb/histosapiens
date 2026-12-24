// Check the two limbs and both anatomies, including the fine detail
// which disappears before a whole muscle is in view.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const at=(x,y,px=0.5)=>E.identify(x*1000,y*1000,px);
for(const sex of [0,1]){
  E.setSex(sex);
  for(const side of [1,-1]){
    const spindle=(s,n,px)=>at(side*(141+(0.984808*n-0.173648*s)/1000),1078+(0.984808*s+0.173648*n)/1000,px);
    for(const px of [0.5,1,4,16]){
      const parts=[];
      for(let n=-107;n<108;n++){
        const q=spindle(0,n,px);assert.equal(q.organ,'Muscle spindle');
        if(parts.at(-1)!==q.part)parts.push(q.part)}
      const space='Periaxial space',capsule='Spindle capsule',chain='Nuclear chain fibre';
      assert.deepEqual(parts,[capsule,space,chain,space,'Intrafusal muscle fibre','Nuclear bag fibre','Intrafusal muscle fibre',space,chain,space,capsule]);
      for(let s=-1690;s<=1690;s+=10)assert.equal(spindle(s,0,px).organ,'Muscle spindle');
      for(const s of [-1800,1800])assert.equal(spindle(s,0,px).organ,'Vastus lateralis')}
    // Only a thin cellular lining surrounds a loose core. Walk right
    // across the fold, including joint fluid above and below it.
    const parts=[];
    for(let k=-210;k<=210;k++){
      const p=at(side*65.84,1253.71+k/1000,2).part;
      if(p==='Joint cavity'||p==='Synovial membrane'){
        if(p!==parts.at(-1))parts.push(p)}
      else if(parts.at(-1)!=='core')parts.push('core')}
    assert.deepEqual(parts,['Joint cavity','Synovial membrane','core','Synovial membrane','Joint cavity']);
    const fibre=new Set();
    for(let i=-240;i<=240;i++)for(let j=-150;j<=150;j+=10)fibre.add(at(side*(142+i/1000),1078+j/1000).part);
    for(const name of ['Peripheral myonucleus','Endomysium','Endomysial capillary','Skeletal muscle'])assert.ok(fibre.has(name),name)
  }
  for(const [x,y,name] of [[80.977,1263.982,'Chondrocyte'],[98.705,886.866,'Tidemark'],[73,1265.252,'Radial tie fibres'],
    [73.043,1265.286,'Fibrochondrocyte'],[65.877,1253.746,'Synoviocyte'],[-4.47,545.86,'Central tendon']]){
    assert.equal(at(x,y).part,name);
    if(name!=='Central tendon')assert.notEqual(at(x,y,16).part,name)}
  assert.equal(at(-15,543.5).organ,'Inferior vena cava')
}
console.log('Muscle fibres, spindles, synovial folds, cartilage, meniscus and central tendon passed');
