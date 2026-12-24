// A solitary dermal plaque with an intact pigmented epidermis. Compare
// the same left flank in the systemic case and in Normal. Distances in µm.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y)=>E.identify(x,y,0.25);
const brown=q=>q.rgb[0]-q.rgb[2]>32;
function area(x,y){
  let n=0;
  for(let i=-80;i<=80;i+=4)for(let j=-80;j<=80;j+=4)if(brown(at(x+i,y+j)))n++;
  return n/1681
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology('');E.setStain('');
  const controls=()=>[at(156425,685799),at(157571,698623),at(155420,692000),
    at(154010,692000),at(155818,695789),at(157340,695882),at(123684,857730)];
  const saved=controls(),before=at(157040,693315);
  assert.deepEqual(saved.map(z=>z.part),['Stratum granulosum','Stratum spinosum','Reticular dermis',
    'Adipose tissue','Eccrine sweat gland','Sweat pore','Haematopoietic marrow']);
  assert.equal(at(157066,693355).part,'Hair shaft');
  assert.equal(at(157790,693355).organ,'Glass');
  E.setPathology('sm');E.setStain('tryptase');
  const macule=area(156947,693283);
  assert(macule>0.03&&macule<0.15);
  E.setPathology('mastocytoma');
  assert(area(156947,693283)>4*macule,'dense sheet of tryptase-positive cells');
  assert(area(156293,692250)>0.08&&area(155420,692000)===0,'infiltrate thins out before deep dermis');
  for(const [x,y,part,positive] of [
    [156947,693283,'mast cell',true],[156881,693273,'mast cell',true],
    [157000,692000,'mast cell',false], // nucleus
    [156996,693337,'eosinophil',false],[156958,693376,'small vessel',false]
  ]){
    const q=at(x,y);
    assert.equal(q.part,'Mastocytoma · '+part);
    assert.equal(brown(q),positive,part)
  }
  E.setStain('');
  assert.deepEqual(controls(),saved);
  assert.equal(at(157790,693355).part,'Hair shaft');
  assert.notEqual(at(157066,693355).part,'Hair shaft');
  assert.equal(at(158259,691339).part,'Mastocytoma · basal hyperpigmentation');
  // Across the summit the raised epidermis stays continuous above
  // the infiltrate, more than a millimetre outside the normal silhouette.
  for(let y=690950;y<=692300;y+=53){
    const layers=new Set();
    for(let x=158520;x>157700;x-=2)layers.add(at(x,y).part);
    for(const part of ['Stratum corneum','Stratum spinosum','Mastocytoma · mast cell'])assert(layers.has(part),part+' at '+y)
  }
  E.setPathology('sm');
  assert.equal(at(157790,693355).organ,'Glass');
  assert.equal(at(157040,693315).part,'Systemic mastocytosis · basal hyperpigmentation');
  E.setPathology('');assert.deepEqual(at(157040,693315),before)
}
console.log('Cutaneous mastocytoma, raised epidermis, displaced follicle, tryptase and spared controls passed.');
