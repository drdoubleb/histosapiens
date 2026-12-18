// Sagittal sections. Follow each lining across the airway, then sample it along the wall.
// All distances here are in µm. Run after node build.js.
const assert=require('node:assert/strict'),{BUILD,engine}=require('./lib');
const E=engine(BUILD,1);
const at=(x,y,px=0.5)=>E.identify(x,y,px);
function across(x,y,step,organ,expected){
  const found=[];
  for(const [offset,name] of expected){
    const p=at(x,y+step*offset);
    assert.equal(p.organ,organ,organ+' at '+x+', '+(y+step*offset));
    found.push(p.part)}
  assert.deepEqual(found,expected.map(e=>e[1]),organ)}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,name] of [[-85000,86697,'Frontal sinus'],[-21000,115089,'Sphenoid sinus']]){
    across(x,y,-1,name,[[-10,'Air space'],[-3,'Cilia'],[15,'Respiratory epithelium'],[70,'Lamina propria'],[140,'Periosteum'],[190,'Cortical bone']]);
    let darkest=255,lightest=0,w=0;
    for(let z=1;z<50;z++){
      const p=at(x,y-z);
      if(p.part==='Basement membrane')break;
      w++;darkest=Math.min(darkest,p.rgb[1]);lightest=Math.max(lightest,p.rgb[1])}
    assert(w>=27&&w<40,'thin sinus epithelium');
    assert(lightest-darkest>70,'distinct nuclei in '+name)}
  for(const [x,y,name] of [[-67000,140100,'Inferior turbinate'],[-62000,134298,'Middle turbinate']]){
    across(x,y,1,name,[[-3,'Cilia'],[10,'Respiratory epithelium'],[48,'Basement membrane'],[70,'Lamina propria'],
      [303,'Trabecula'],[1197,'Trabecula'],[1210,'Periosteum'],[1320,'Cortical bone']])}
  across(-49400,130225,1,'Superior turbinate',[[10,'Olfactory epithelium · supporting cells'],[40,'Olfactory epithelium · receptor neurons'],
    [70,'Olfactory epithelium · basal cells'],[210,'Olfactory nerve bundle'],[1000,'Periosteum'],[1200,'Cortical bone']]);
  // The conchae must be separate, with a patent passage from the vestibule to the nasopharynx.
  for(const px of [0.5,4,16,64]){
    for(const [x,y] of [[-53500,130600],[-53500,134500],[-62000,139000]])assert.equal(at(x,y,px).part,'Lumen');
    for(let x=-93000;x<-22000;x+=125)assert.equal(at(x,147000,px).part,'Lumen','airway at '+x)}
  // Respiratory epithelium over the adenoid and a squamous-lined crypt in the tongue base.
  across(-24500,127950,1,'Pharyngeal tonsil',[[-1150,'Germinal centre'],[0,'Respiratory epithelium'],[42,'Cilia']]);
  across(-26300,185000,1,'Lingual tonsil',[[-100,'Stratified squamous epithelium'],[0,'Lumen'],[100,'Stratified squamous epithelium'],[400,'Diffuse lymphoid tissue']])}
const names=new Set();
for(let x=-67500;x<-66500;x+=8)for(let y=140210;y<140386;y+=7)names.add(at(x,y).part);
for(const name of ['Serous gland','Mucous gland','Gland lumen'])assert(names.has(name),name);
console.log('Sinus walls, conchae, airway and tonsil linings passed');
