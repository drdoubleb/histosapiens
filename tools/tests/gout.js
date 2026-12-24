// Medial femoral erosion, the cellular response around the deposits,
// and two needles at right angles under a red compensator.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px),label='Gout · ';
E.setPathology('gout');
assert(at(69000,1255000,1024).rgb.every(Number.isFinite),'cold overview');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const spared=()=>[at(64300,1255000),at(71000,1265200),at(81000,1264900),at(118000,1265000),
    at(76000,1252700),at(-68000,1256000)];
  const normal=spared();
  assert.deepEqual(normal.map(p=>p.part),['Medial collateral ligament','Medial meniscus',
    'Articular cartilage','Articular cartilage','Fatty marrow','Cortical bone']);
  const erosion=()=>[at(66500,1255300),at(68000,1256000),at(69000,1255050),at(72480,1252500)];
  assert.deepEqual(erosion().map(p=>p.part),['Joint cavity','Cortical bone','Fatty marrow','Fatty marrow']);
  E.setPathology('gout');
  assert.deepEqual(spared(),normal);
  assert.deepEqual(erosion().map(p=>p.part),['urate deposit','urate deposit','urate deposit','erosion margin'].map(s=>label+s));
  for(const px of [0.25,1,4,16])assert.equal(at(72480,1252500,px).part,label+'erosion margin');
  assert.equal(at(69830,1254650).part,label+'histiocytes');
  assert.equal(at(69808,1254770).part,label+'giant cell');

  // The advancing tophus flattens the opposite villi. Keep separate
  // linings and fluid even in the narrowest part of the recess.
  function lining(y){
    const parts=[];
    let membrane=0,fluid=0;
    for(let x=65300;x<66400;x+=2){
      const p=at(x,y,2).part;
      if(p==='Synovial membrane')membrane=x;
      if(p==='Joint cavity')fluid+=2;
      if(p!==parts.at(-1))parts.push(p);
      if(p===label+'synovium')break
    }
    return {parts,membrane,fluid}
  }
  for(const y of [1253600,1254700,1255300]){
    const compressed=lining(y);
    assert.deepEqual(compressed.parts.slice(-3),['Synovial membrane','Joint cavity',label+'synovium']);
    assert(compressed.fluid>15);
    E.setPathology('');
    assert(lining(y).membrane>compressed.membrane+30);
    E.setPathology('gout')
  }

  // The same pale clefts house orthogonally oriented urate needles in
  // a simulated crystal-preserving preparation. The slow axis runs left to right.
  const needles=()=>[at(69813,1254710),at(69771,1254709)],he=needles();
  assert(he.every(p=>p.part===label+'urate deposit'&&p.rgb[1]>206));
  E.setStain('urate');
  const [yellow,blue]=needles().map(p=>p.rgb);
  assert(yellow[0]>220&&yellow[1]>160&&yellow[2]<122);
  assert(blue[0]<100&&blue[1]>143&&blue[2]>196);
  for(const offset of [-0.6,0.6]){
    assert(at(69813+offset,1254710).rgb[1]>150&&at(69813,1254710+offset).rgb[1]<80,'horizontal yellow');
    assert(at(69771+offset,1254709).rgb[1]<80&&at(69771,1254709+offset).rgb[1]>150,'vertical blue')
  }
  assert(at(69808,1254770).rgb[1]<60,'giant cell');
  E.setPathology('');
  assert(needles().every(p=>p.rgb[1]<60),'Normal');
  E.setPathology('gout');E.setStain('');
  assert.deepEqual(needles(),he,'back to H&E')
}
console.log('Gout passed for marginal erosion, preserved knee structures and orthogonal urate needles in both anatomies.');
