// Compare the same knee in a single worker. A fold expands into fluid,
// pannus crosses the bare area and the central surfaces still bear cartilage.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px),label='RA · ';
E.setPathology('ra');
assert(at(68460,1258230,1024).rgb.every(Number.isFinite),'cold overview');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const spared=()=>[at(64200,1263000),at(72200,1264800),at(81000,1265280),
    at(118000,1265000),at(72500,1254300),at(-68850,1258230),at(-69480,1257240)],
    margin=px=>[at(69230,1259765,px),at(68460,1258230,px),
      at(69480,1257240,px),at(131530,1256070,px)],
    before=spared(),rim=margin();
  assert.deepEqual(rim.map(p=>p.part),['Articular cartilage','Cortical bone','Fatty marrow','Cortical bone']);
  assert.equal(at(65900,1254845).part,'Joint cavity');
  const open=()=>{
    let n=0;
    for(let x=65300;x<66700;x+=2)
      if(/^(Joint cavity|RA · (joint fluid|neutrophil))$/.test(at(x,1252990,1).part))n+=2;
    return n
  };
  const gap=open();
  E.setPathology('ra');
  assert.deepEqual(spared(),before);
  // The contralateral synovium expands too, with a much shallower
  // defect at the margin and intact marrow at the left erosion's depth.
  assert.equal(at(-66260,1256800).part,label+'lymphoid aggregate');
  assert.equal(at(-68000,1257500).part,label+'pannus');
  assert.equal(at(-81310,1265940).part,label+'joint fluid');
  const reduced=open();
  assert(reduced>100&&reduced<gap-100,'enlarged folds leave a fluid cleft');
  for(const px of [0.25,1,4,16]){
    assert(margin(px).every(p=>p.part===label+'pannus'));
    assert.equal(at(65900,1254845,px).part,label+'chronic synovitis');
    assert.equal(at(66261,1257091,px).part,label+'lymphoid aggregate')
  }
  assert.equal(at(66511,1257033).part,label+'small vessel');
  assert.equal(at(66593,1257072).part,label+'plasma cell');
  assert.equal(at(81310,1265940).part,label+'neutrophil');
  // At the upper attachment, keep the free neutrophil but omit
  // neighbouring profiles that the folded lining would cut in half.
  assert.equal(at(68774,1260752).part,label+'neutrophil');
  assert.equal(at(68758,1260748).part,label+'joint fluid');
  assert.equal(at(68757,1260772).part,label+'joint fluid');
  const field=margin();
  E.setPathology('oa');
  assert.deepEqual(margin(),rim);
  assert.equal(at(81310,1265940).part,'Osteoarthritis · eburnation');
  E.setPathology('ra');assert.deepEqual(margin(),field);
  E.setPathology('');assert.deepEqual(margin(),rim)
}
console.log('Rheumatoid knee passed for synovitis, erosions, spared cartilage and OA comparison in both anatomies.');
