// Check both cortical exits, the clot between fragments and the
// unaffected surfaces of the same hip, in both anatomies.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px),fx='Femoral neck fracture · ';
function across(s){
  const parts=[];
  for(let n=-3000;n<=3000;n+=75)
    parts.push(at(114000+0.8*s+0.6*n,926000-0.6*s+0.8*n).part);
  return parts
}
function spared(){
  return [[98700,909500],[98700,885100],[125600,901400],[148000,916000],
    [113600,955300],[128400,966200],[79000,935000],[-114000,926000]].map(([x,y])=>at(x,y))
}
E.setPlane(0);E.setPathology('hip-fracture');
assert.equal(at(114000,926000,1024).organ,'Femoral neck');
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const intact=spared();
  assert.equal(intact[1].part,'Articular cartilage');
  assert.equal(at(128460,915180).part,'Joint cavity');
  assert.equal(at(113650,925710).part,'Fatty marrow');
  assert.equal(at(113830,925780).part,'Fatty marrow');
  assert.equal(at(113880,925440).part,'Trabecular bone');
  for(const s of [-17300,17200]){
    assert(across(s).every(p=>['Cortical bone','Haversian canal','Osteocyte'].includes(p)))
  }
  E.setPathology('hip-fracture');
  assert.deepEqual(spared(),intact);
  for(const s of [-17300,17200]){
    const parts=across(s),first=parts.indexOf(fx+'broken cortex'),last=parts.lastIndexOf(fx+'broken cortex');
    assert(first>0&&last<parts.length-1);
    assert(parts.slice(first,last).filter(p=>p===fx+'hematoma').length>7,'gap through the cortex')
  }
  assert.equal(at(113650,925710).part,'Fatty marrow');
  assert.equal(at(113830,925780).part,fx+'marrow hemorrhage');
  for(const px of [0.25,1,4,16]){
    assert.equal(at(128460,915180,px).part,fx+'blood in joint');
    assert.equal(at(113880,925440,px).part,fx+'broken trabecula');
    assert.equal(at(113865,926170,px).part,fx+'bone fragment')
  }
  let nuclei=0,cells=0,fibrin=0;
  for(let x=113730;x<114110;x+=3)for(let y=925855;y<926155;y+=3){
    const {part,rgb:[r,g,b]}=at(x,y);
    if(part===fx+'neutrophil'&&b-r>35)nuclei++;
    if(part===fx+'hematoma'&&r-g>135&&b<130)cells++;
    if(part===fx+'fibrin')fibrin++
  }
  assert(nuclei>25&&cells>400&&fibrin>1300,'neutrophils, red cells and fibrin in the hematoma');
  E.setPathology('');
  assert.deepEqual(spared(),intact);
  assert.equal(at(127870,915690).part,'Cortical bone')
}
console.log('Femoral neck fracture passed for both cortical exits, hemarthrosis, marrow hemorrhage and unaffected hip tissue.')
