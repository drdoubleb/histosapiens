// Compare the distal interphalangeal joint in one worker. One margin
// loses cortex, the opposing ligament insertion makes new woven bone.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px),label='PsA · ';
E.setPathology('psoriasis');
assert(at(327622,958316,1024).rgb.every(Number.isFinite),'cold overview');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const preserved=()=>[at(-327622,958316),at(-329913,962596),at(325230,961254),at(327770,959680),
      at(330823,962052),at(327792,957527),at(68460,1258230),at(183590,602700)],
    affected=px=>[at(327622,958316,px),at(327395,958393,px),at(328577,960590,px),
      at(329994,962052,px),at(329913,962596,px),at(330225,963307,px)],
    normal=preserved(),before=affected();
  assert.deepEqual(before.map(p=>p.part),['Subchondral bone','Fatty marrow','Subsynovial tissue',
    'Collateral ligament','Enthesis · fibrocartilage','Enthesis · calcified fibrocartilage']);
  assert.equal(at(327752,957645).part,'Cortical bone');
  assert.equal(normal[2].part,'Articular cartilage');
  E.setPathology('psoriasis');
  assert.deepEqual(preserved(),normal);
  for(const px of [0.25,1,4,16]){
    assert.deepEqual(affected(px).map(p=>p.part),['marginal erosion','marginal erosion','synovitis',
      'enthesitis','new woven bone','new woven bone'].map(s=>label+s));
  }
  assert.equal(at(327752,957645).part,label+'osteoclast');
  assert.equal(at(328567,960562).part,label+'congested vessel');
  assert.equal(at(328154,960510).part,label+'synovial lining');
  const field=affected();
  E.setPathology('ra');assert.deepEqual(affected(),before);
  E.setPathology('psoriasis');assert.deepEqual(affected(),field);
  E.setPathology('');assert.deepEqual(affected(),before)
}
console.log('Psoriatic DIP joint passed for synovitis, resorption, insertional new bone and spared sites in both anatomies.');
