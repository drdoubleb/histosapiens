// Trace the mitral stalk and a complete transverse cut through one
// frond in both anatomies. Compare its core with the other valve mass.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px);
const label='Fibroelastoma · ';
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology('');
  const controls=()=>[at(41895,455790),at(41770,455800),at(41480,455910),
    at(42850,458570),at(49000,452440),at(44800,458024)];
  const spared=controls(),lining=at(42010,455790),blood=at(44360,455015);
  assert.deepEqual(spared.map(p=>p.part),['Atrialis','Spongiosa','Fibrosa','Spongiosa','Fibrosa','Blood']);
  assert.equal(lining.part,'Endothelium');
  assert.equal(blood.part,'Blood');
  E.setPathology('pfe');
  assert.deepEqual(controls(),spared);
  assert.equal(at(42010,455790).part,label+'stalk');
  // The native surface lining does not cross the stalk.
  for(let x=41995;x<=42600;x+=4)assert.equal(at(x,455790-0.424*(x-42010)).part,label+'stalk');
  const trace=[];
  for(let x=44915;x<=45130;x++){
    const q=at(x,453390);
    if(q.part!==trace.at(-1))trace.push(q.part);
    if(q.part!=='Blood')assert.equal(q.organ,'Mitral valve')
  }
  assert.deepEqual(trace,['Blood',label+'endothelium',label+'myxoid layer',label+'fibroelastic core',
    label+'myxoid layer',label+'endothelium','Blood']);
  const core=at(44360,455015);
  assert(at(44515,452960).rgb[1]>core.rgb[1]+20,'pale matrix around the core');
  for(const px of [0.25,1,4,16])assert.equal(at(44360,455015,px).part,label+'fibroelastic core');
  E.setPathology('endocarditis');
  assert.equal(at(44360,455015).part,'Infective endocarditis · bacterial colonies');
  assert.equal(at(41770,455800).part,'Infective endocarditis · valve injury');
  E.setPathology('pfe');assert.deepEqual(at(44360,455015),core);
  E.setPathology('');assert.deepEqual(at(44360,455015),blood);assert.deepEqual(at(42010,455790),lining)
}
console.log('Papillary fibroelastoma, mitral attachment, endothelial lining, myxoid layer and solid cores passed.');
