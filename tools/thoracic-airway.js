// The shared conducting airway lining, from the tracheal bifurcation to
// a folded cross section in the right lung. See bronchi.js for the tree.
'use strict';
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
function at(x,y,px,part){
  assert.equal(E.identify(x,y,px).part,part,[x,y,px].join(' '))}

for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const px of [1,4,16]){
    at(0,360980,px,'Lumen');
    at(0,361150,px,px<14?'Lamina propria':'Mucosa');
    at(0,361800,px,'Hyaline cartilage');
    at(-84420,434548,px,'Bronchiole lumen');
    at(-84156,434548,px,'Bronchiolar smooth muscle');
    at(-84110,434548,px,'Peribronchiolar adventitia')}
  for(const px of [0.5,1,4]){
    // Cilia stop at the mucus-filled opening. Basal cells lie above
    // the basement membrane in the trachea and segmental bronchus.
    at(8497,300032.9,px,'Lumen');
    at(8515,300032.9,px,'Goblet cell');
    at(8497,299998.1,px,'Cilia');
    at(8541,300002,px,'Basal cell');
    at(8549,300002,px,'Basement membrane');
    at(-71000,366358,px,'Basal cell');
    at(-71000,366352,px,'Basement membrane')}
  // Each radial path through the mucosal folds has a single epithelial
  // layer. Club cells protrude into the lumen without a ciliary fringe.
  const count=new Set();
  for(let j=0;j<40;j++){
    const t=j*Math.PI/20,parts=[];
    for(let r=160;r<330;r++){
      const p=E.identify(-84420.436+r*Math.cos(t),434547.673+r*Math.sin(t),1).part;
      if(parts.at(-1)!==p)parts.push(p)}
    assert.equal(parts.shift(),'Bronchiole lumen');
    const club=parts[0]==='Club cell';
    count.add(club);
    // Macrophages with carbon lie in the adventitia, never in the lining or the muscle.
    const outer=parts.indexOf('Peribronchiolar adventitia')+1;
    assert.ok(parts.splice(outer).every(p=>p==='Peribronchiolar adventitia'||p==='Carbon-laden macrophage'));
    assert.deepEqual(parts,[...(club?['Club cell']:['Cilia','Bronchiolar epithelium']),
      'Basement membrane','Lamina propria','Bronchiolar smooth muscle','Peribronchiolar adventitia'])}
  assert.equal(count.size,2);
  E.setPlane(1);
  for(const px of [1,4,16]){
    at(-34263,300000,px,px<14?'Basal cell':'Mucosa');
    at(-18111,300000,px,px<14?'Basal cell':'Mucosa');
    at(-24000,300000,px,'Lumen');
    at(-16920,300000,px,'Trachealis muscle')}}
console.log('Thoracic airway lining, carina and folded bronchiolar wall passed in both anatomies.');
