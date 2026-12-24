// Hard palate and matching stain controls, in µm.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine(undefined,1);
const at=(x,y,px=0.25)=>E.identify(x,y,px);
function lining(){
  const layer=[];
  for(let y=157600;y<161000;y+=2){
    const t=at(-71000,y).part;
    if(t==='Stratified squamous epithelium'||t.endsWith('attenuated mucosa'))layer.push(y)
  }
  assert.equal(layer.at(-1)-layer[0],2*(layer.length-1));
  return layer
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const spared=()=>[at(-71000,154060),at(-71000,154940),at(-71000,162440),at(-79000,161010),at(-63000,156410)],
    normal=spared(),flat=lining();
  assert.deepEqual(normal.slice(0,3).map(p=>p.part),['Cortical bone','Adipose tissue','Stratified squamous epithelium']);
  assert.equal(at(-72000,155600).part,'Adipose tissue');
  assert.equal(at(-71000,160702).part,'Lumen');
  E.setPathology('pbl');
  assert.deepEqual(spared(),normal);
  const raised=lining();
  assert(raised.length>40&&raised.length<flat.length*0.7&&raised[0]>flat[0]+2200);
  assert.equal(at(-71000,160910).part,'Lumen');
  assert.equal(at(-72000,155600).part,'Plasmablastic lymphoma · plasmablast');
  assert.equal(at(-71993,155593).part,'Plasmablastic lymphoma · entrapped fat');
  for(const [x,y,label,positive] of [
    [-71022,158005,'plasmablast',['cd138']],
    [-70983,157970,'small lymphocyte',['cd20']],
    [-70984,158004,'prominent nucleolus',['ki67','eber']],
    [-71000,160702,'attenuated mucosa',['cd138']],
    [-70938,157989,'tingible body macrophage',[]],
    [-71993,155593,'entrapped fat',[]]
  ]){
    const he=at(x,y);
    assert.equal(he.part,'Plasmablastic lymphoma · '+label);
    for(const stain of ['cd138','cd20','ki67','eber']){
      E.setStain(stain);
      const {part,rgb:[r,g,b]}=at(x,y);
      assert.equal(part,he.part);
      assert.equal(r-b>35&&r>g&&g>b,positive.includes(stain),label+' '+stain)
    }
    E.setStain();assert.deepEqual(at(x,y),he)
  }
}
console.log('Plasmablastic lymphoma, palatal displacement, fat entrapment and stain controls passed.');
