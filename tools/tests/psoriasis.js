// The scale rises above the old surface. Neutrophils lie in it, the
// vascular papillae remain in the dermis, and epidermis surrounds the ostia.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px);
E.setPathology('psoriasis');
assert(at(147260,1260060,1024).rgb.every(Number.isFinite),'cold overview');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const nearby=()=>[at(147616,1255420),at(146400,1272740),at(146100,1260120),
    at(-147935,1253000),at(-146480,1271000),at(-253200,605000),at(251800,599000),at(254600,611000)];
  const normal=nearby();
  assert.equal(at(147380,1260510).organ,'Glass');
  assert.equal(at(147329,1260964).organ,'Glass');
  assert.equal(at(147260,1260060).part,'Stratum spinosum');
  E.setPathology('psoriasis');
  assert.deepEqual(nearby(),normal);
  for(const [x,y,label] of [
    [147260,1260060,'elongated rete ridge'],
    [-147170,1261000,'elongated rete ridge'],
    [253200,605000,'elongated rete ridge'],
    [147270,1260330,'dilated capillary'],
    [147320,1260330,'thin suprapapillary plate'],
    [147380,1260510,'parakeratosis'],
    [147329,1260964,'Munro microabscess']
  ])for(const px of [0.25,1,4,16]){
    const p=at(x,y,px);
    assert.equal(p.organ,'Skin');assert.equal(p.part,'Psoriasis · '+label);
    assert(p.rgb.every(Number.isFinite))
  }
  // The section passes through a shaft at one opening and just
  // the canal at another. Both have an epithelial lining on each side.
  for(const [x,y0,y1,y2,centre] of [
    [147080,1258985,1259025,1259060,'Hair shaft'],
    [147100,1260700,1260740,1260770,'Follicular canal']
  ])assert.deepEqual([y0,y1,y2].map(y=>at(x,y).part),['Infundibulum',centre,'Infundibulum']);
  const layers=[];
  for(let x=147450;x>=147250;x--){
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
