// The adult hippocampal body in coronal section. Coordinates in µm.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
for(const sex of [0,1])for(const side of [-1,1]){
  E.setSex(sex);
  const at=(x,y,px)=>E.identify(side*x,y,px);
  for(const px of [0.5,4,16,64]){
    // Follow the ventricular floor from its ependymal lining to the
    // alveus. White fibres continue medially into the fimbria.
    for(const [x,top,layer] of [[24570,96900,'Fimbria'],[29000,96400,'Alveus'],[31000,97200,'Alveus']]){
      const names=[];
      for(let y=top;y<=top+1100;y+=3){
        const q=at(x,y,px),name=q.organ==='Fimbria'?q.organ:q.part;
        if(names.at(-1)!==name)names.push(name)}
      assert.deepEqual(names.slice(0,3),['Temporal horn','Ependyma',layer])}
    for(let x=23500;x<=26600;x+=5){
      const q=at(x,97350,px);
      assert.ok(q.organ==='Fimbria'||q.part==='Alveus','fimbria separated from alveus at '+x)}
    if(px<40){
      assert.equal(at(26700,97900,px).part,'Stratum oriens');
      assert.equal(at(26700,98700,px).part,'Stratum radiatum');
      assert.equal(at(26700,99700,px).part,'Dentate gyrus · hilus');
      assert.equal(at(26700,101400,px).part,'Dentate gyrus · molecular layer')}
    // The hippocampal sulcus opens into the ambient cistern. Its lower
    // bank is continuous with the subiculum, free of a rim of alveus.
    for(let x=19700;x<=23500;x+=5)
      assert.ok(['Subarachnoid space','Hippocampal sulcus'].includes(at(x,101640,px).part),'closed sulcus at '+x);
    assert.equal(at(22700,103000,px).part,'Subiculum');
    for(let y=103720;y<=105000;y+=10)assert.notEqual(at(27000,y,px).part,'Alveus')}
  // A vertical cut crosses Ammon's horn above and below, with its
  // returning end between the two blades of the dentate gyrus.
  for(const px of [8,16,40,41,64]){
    const rows=[];
    for(let y=97900;y<=104600;y+=10){
      const p=at(26700,y,px).part;
      const band=p==='Stratum pyramidale'||p==='Pyramidal layer'||p.endsWith(' · pyramidal neuron')?'CA':
        p==='Dentate gyrus · granule cell layer'||p==='Dentate gyrus'?'DG':'';
      if(band!==rows.at(-1))rows.push(band)}
    assert.deepEqual(rows.filter(Boolean),['CA','DG','CA','DG','CA'])}
  // At high power the same four fields contain identifiable cell bodies.
  const cells=side>0?[[29638.5,102371.5],[29786.5,98786.5],[25294,98824],[25153.5,99940]]:
    [[29640,102370],[29803.5,98803.5],[25300,98830],[25171,99961]];
  for(const px of [0.25,0.5,1]){
    assert.equal(at(26270,101270,px).part,'Dentate gyrus · granule cell layer');
    cells.forEach(([x,y],i)=>assert.equal(at(x,y,px).part,'CA'+(i+1)+' · pyramidal neuron'))}
}
console.log('Hippocampal layers, open sulcus and ventricular floor passed bilaterally in both anatomies.');
