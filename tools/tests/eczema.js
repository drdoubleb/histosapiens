// Eczema and psoriasis share the same knee. The vesicle remains inside
// the living epidermis, distinct from both the scale and dermal edema.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px);
E.setPathology('eczema');
assert(at(147260,1260060,1024).rgb.every(Number.isFinite),'cold overview');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const nearby=()=>[at(147616,1255100),at(146400,1272860),at(146100,1260120),at(-147260,1260060)];
  const normal=nearby();
  assert.equal(at(147364,1260045).organ,'Glass');
  assert.equal(at(147260,1260060).part,'Stratum spinosum');
  E.setPathology('eczema');
  assert.deepEqual(nearby(),normal);
  for(const [x,y,label] of [
    [147290,1259930,'spongiosis'],
    [147282,1260090,'intraepidermal vesicle'],
    [147364,1260045,'serum crust'],
    [147110,1260030,'perivascular inflammation'],
    [147128,1259992,'superficial vessel']
  ])for(const px of [0.25,1,4,16]){
    const p=at(x,y,px);
    assert.equal(p.organ,'Skin');assert.equal(p.part,'Eczema · '+label);
    assert(p.rgb.every(Number.isFinite))
  }
  for(const px of [0.25,1])assert.equal(at(147258,1260174,px).part,'Eczema · lymphocyte exocytosis');
  const layers=[];
  for(let x=147450;x>=147145;x--){
    const part=at(x,1260090).part;
    if(part!=='Eczema · lymphocyte exocytosis'&&layers.at(-1)!==part)layers.push(part)
  }
  assert.deepEqual(layers,['','Eczema · serum crust','Eczema · acanthosis','Eczema · spongiosis',
    'Eczema · intraepidermal vesicle','Eczema · spongiosis','Eczema · acanthosis','Eczema · papillary edema']);
  const field=at(147260,1260060);
  const opening=()=>[1258950,1259014,1259070].map(y=>at(147170,y).part);
  assert.deepEqual(opening(),['Infundibulum','Hair shaft','Infundibulum']);
  E.setPathology('psoriasis');
  assert.deepEqual(opening(),['Infundibulum','Hair shaft','Infundibulum']);
  assert.match(at(147260,1260060).part,/^Psoriasis · /);
  E.setPathology('eczema');
  assert.deepEqual(at(147260,1260060),field);
  E.setPathology('');
  assert.equal(at(147364,1260045).organ,'Glass');
  assert.deepEqual(nearby(),normal)
}
console.log('Spongiotic dermatitis, vesicle roof and floor, psoriasis switch and normal margins OK')
