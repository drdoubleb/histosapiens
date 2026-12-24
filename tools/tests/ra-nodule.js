// The coronal cut catches the medial epicondyle of the humerus. The
// extra-articular nodule lifts its skin and leaves fat over the cortex.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y=602700,px=0.25)=>E.identify(x,y,px);
function darkFraction(x,y){
  let n=0,total=0;
  for(let i=-40;i<=40;i+=2)for(let j=-40;j<=40;j+=2){
    const [r,,b]=at(x+i,y+j,0.5).rgb;
    if(r<158&&b-r>25)n++;
    total++
  }
  return n/total
}
E.setPathology('ra');
assert(at(183590,602700,1024).rgb.every(Number.isFinite),'cold overview');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const section=()=>[at(179200),at(181020),at(183590),at(184112,603578)],
    spared=()=>[at(187100),at(-183590),at(181300,590000),at(183590,614000)],
    before=section(),normal=spared();
  assert.equal(before[0].organ,'Glass');
  assert.equal(before[1].organ,'Skin');
  assert.equal(before[2].part,'Adipose tissue');
  assert.equal(normal[0].organ,'Humerus');
  E.setPathology('ra');
  assert.deepEqual(spared(),normal);
  const nodule=section();
  assert.equal(nodule[0].organ,'Skin');
  assert.equal(nodule[1].part,'Adipose tissue');
  assert.equal(nodule[2].organ,'Subcutis');
  assert.equal(at(186230).part,'Adipose tissue');
  assert.equal(at(183590,602700,128).part,'RA · rheumatoid nodule');
  for(const px of [0.25,1,4,16]){
    assert.equal(at(181500,602700,px).part,'RA · fibrous cuff');
    assert.equal(at(183590,602700,px).part,'RA · fibrinoid necrosis');
    assert.equal(at(184112,603578,px).part,'RA · palisading histiocytes')
  }
  assert.equal(at(181800).part,'RA · small vessel');
  assert.equal(at(181450,602560).part,'RA · plasma cell');
  const core=darkFraction(183590,602700),rim=darkFraction(184112,603578);
  assert(core<0.03&&rim>0.10,'a cell-rich palisade surrounds a nearly acellular center');
  E.setPathology('oa');assert.deepEqual(section(),before);
  E.setPathology('ra');assert.deepEqual(section(),nodule);
  E.setPathology('');assert.deepEqual(section(),before)
}
console.log('Rheumatoid elbow nodule passed for skin elevation, fat, intact cortex and palisading in both anatomies.');
