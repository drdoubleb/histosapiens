// A left atrial mass carried on a vascular fibrous stalk. Distances in µm.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y)=>E.identify(x,y,0.25);
const controls=()=>[at(31800,430520),at(31800,430600),at(38500,415100),at(48000,422000),
  at(44000,442000),at(38000,441000)];
// The low-power view must not inherit a capillary from a recent fine tile.
E.setPlane(0);E.setPathology('myxoma');
const overview=()=>{
  const a=new Uint8ClampedArray(32*32*4);
  E.renderTile(32000,416000,500,32,a);
  return a
};
const cold=overview();
at(38756,420903);
assert.deepEqual(overview(),cold);
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology('');
  const saved=controls(),attachment=at(31800,430427),field=at(38747,420920);
  assert.deepEqual(saved.map(q=>q.part),['Subendocardium','Myocardium','Blood','Blood','Blood','Valve leaflet']);
  assert.equal(attachment.part,'Endothelium');
  assert.equal(field.part,'Blood');
  E.setPathology('myxoma');
  assert.deepEqual(controls(),saved);
  const part=(x,y,p)=>{
    const q=at(x,y);
    assert.equal(q.organ,'Left atrium');
    assert.equal(q.part,'Cardiac myxoma · '+p);
    return q.rgb
  };
  // Superficial endocardium merges into the stalk. No blood left
  // between the two or deep extension into the atrial muscle.
  for(let y=430427;y>=430200;y-=4)part(31800,y,'fibrous stalk');
  part(33000,429500,'stalk vessel');
  part(40000,416284,'surface endothelium');
  part(40000,416300,'surface collagen');
  part(40000,416330,'myxoid matrix');
  // Within the same field, resolve blood, endothelium, a lepidic
  // cuff, then isolated cells in a loose matrix.
  const lumen=part(38756,420903,'vascular lumen');
  part(38740,420910,'endothelium');
  const cuff=part(38747,420920,'perivascular cuff');
  part(38775,420933,'lepidic cell');
  const matrix=part(38700,421050,'myxoid matrix');
  assert(lumen[0]-lumen[1]>100&&cuff[2]>cuff[0]&&matrix[1]-cuff[1]>90);
  const blood=part(42900,426400,'hemorrhage'),iron=part(42331,425601,'hemosiderin');
  assert(blood[0]-blood[1]>80&&iron[0]-iron[2]>75&&iron[1]>iron[2]);
  E.setPathology('');
  assert.deepEqual(at(31800,430427),attachment);
  assert.deepEqual(at(38747,420920),field)
}
console.log('Cardiac myxoma, endocardial attachment, lepidic cuffs, hemorrhage and spared atrial muscle passed.');
