// The scale rises above the old surface. Neutrophils lie in it, the
// vascular papillae remain in the dermis, and hairs cross the plaque.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px);
E.setPathology('psoriasis');
assert(at(147260,1260060,1024).rgb.every(Number.isFinite),'cold overview');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const nearby=()=>[at(147616,1255420),at(146400,1272740),at(146100,1260120),at(-147260,1260060)];
  const normal=nearby();
  assert.equal(at(147380,1260510).organ,'Glass');
  assert.equal(at(147329,1260964).organ,'Glass');
  assert.equal(at(147260,1260060).part,'Stratum spinosum');
  E.setPathology('psoriasis');
  assert.deepEqual(nearby(),normal);
  for(const [x,y,label] of [
    [147260,1260060,'elongated rete ridge'],
    [147270,1260370,'dilated capillary'],
    [147320,1260400,'thin suprapapillary plate'],
    [147380,1260510,'parakeratosis'],
    [147329,1260964,'Munro microabscess']
  ])for(const px of [0.25,1,4,16]){
    const p=at(x,y,px);
    assert.equal(p.organ,'Skin');assert.equal(p.part,'Psoriasis · '+label);
    assert(p.rgb.every(Number.isFinite))
  }
  assert.equal(at(147100,1260770).part,'Infundibulum');
  const layers=[];
  for(let x=147450;x>=147235;x--){
    const part=at(x,1260964).part;
    if(layers.at(-1)!==part)layers.push(part)
  }
  assert.deepEqual(layers,['','Psoriasis · parakeratosis','Psoriasis · Munro microabscess',
    'Psoriasis · parakeratosis','Psoriasis · elongated rete ridge']);
  E.setPathology('');
  assert.equal(at(147329,1260964).organ,'Glass');
  assert.deepEqual(nearby(),normal)
}
console.log('Plaque psoriasis, skin relief and unaffected margins OK')
