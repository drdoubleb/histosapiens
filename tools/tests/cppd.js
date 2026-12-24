// CPPD affects cartilage, synovium and the fluid between the folds.
// It preserves the adjacent femoral cortex eroded in the gout comparison.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px),label='CPPD · ';
E.setPathology('cppd');
assert(at(69000,1255050,1024).rgb.every(Number.isFinite),'cold overview');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const spared=()=>[at(64300,1255000),at(68000,1256000),at(69000,1255050),
    at(81000,1264900),at(118000,1265000),at(-72300,1264900)],
    sites=(px)=>[at(72300,1264900,px),at(81000,1266860,px),at(65820,1252990,px)],
    normal=spared(),joint=sites();
  assert.deepEqual(normal.map(p=>p.part),['Medial collateral ligament','Cortical bone','Fatty marrow',
    'Articular cartilage','Articular cartilage','Medial meniscus']);
  assert.deepEqual(joint.map(p=>p.part),['Medial meniscus','Articular cartilage','Subsynovial tissue']);
  assert.equal(at(66150,1254515).part,'Joint cavity');
  E.setPathology('cppd');
  assert.deepEqual(spared(),normal);
  for(const px of [0.25,1,4,16])assert.deepEqual(sites(px).map(p=>p.part),
    ['meniscal deposits','chondrocalcinosis','acute synovitis'].map(s=>label+s));
  for(const i of [0,1])assert(sites()[i].rgb[0]+37<joint[i].rgb[0],'basophilic deposits');
  assert.equal(at(66150,1254515).part,label+'CPP crystal');
  assert.equal(at(66107,1254492).part,label+'neutrophil');
  assert.equal(at(66104.5,1254528.5).part,label+'CPP crystal');
  assert.equal(at(66106,1254528.5).part,label+'neutrophil');

  // Opposite to MSU with this same horizontal compensator. Check
  // each short rod along its long axis and across its narrow axis.
  const rods=()=>[at(66180,1254491.5),at(66123,1254529)],he=rods();
  assert(he.every(p=>p.part===label+'CPP crystal'&&p.rgb[1]>180));
  E.setStain('urate');
  const [blue,yellow]=rods().map(p=>p.rgb);
  assert(blue[0]<120&&blue[1]>110&&blue[2]>170);
  assert(yellow[0]>210&&yellow[1]>142&&yellow[2]<127);
  for(const offset of [-1.23,1.23]){
    assert(at(66180+offset,1254491.5).rgb[1]>110&&at(66180,1254491.5+offset).rgb[1]<75,'horizontal blue');
    assert(at(66123+offset,1254529).rgb[1]<75&&at(66123,1254529+offset).rgb[1]>130,'vertical yellow')
  }
  E.setPathology('');
  assert(rods().every(p=>p.rgb[1]<65),'Normal');
  E.setPathology('cppd');E.setStain('');
  assert.deepEqual(rods(),he,'back to H&E')
}
console.log('CPPD passed for chondrocalcinosis, synovitis and positive birefringence in both anatomies.');
