// node tools/larynx.js after building. Follow the passage from the
// hypopharynx to the upper airway and muscular esophagus in both anatomies.
'use strict';
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
let checks=0;
function at(x,y,px,organ,part){
  const p=E.identify(x*1000,y*1000,px);
  assert.equal(p.organ,organ,`${x},${y} @ ${px} µm: ${p.organ} vs ${organ}`);
  if(part)assert.equal(p.part,part,`${x},${y} @ ${px} µm: ${p.part} vs ${part}`);
  checks++;
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const s of [-1,1]){
    for(const px of [0.5,4,16]){
      at(s*14,225,px,'Laryngopharynx · piriform recess','Lumen');
      at(s*12.6,225,px,'Aryepiglottic fold','Stratified squamous epithelium');
      at(s*5,233,px,'Vestibular fold');
      at(s*6,235.4,px,'Larynx · ventricle','Lumen');
      at(s*0.6,238.3,px,'Larynx · rima glottidis','Lumen');
      at(s*1.8,238.3,px,'Vocal fold',"Reinke's space");
      at(s*2.3,238.3,px,'Vocal fold','Vocal ligament');
      at(s*4,238.3,px,'Vocal fold','Vocalis muscle');
    }
    at(s*1.39,238.3,0.5,'Vocal fold','Stratified squamous epithelium');
  }
  at(5,233,0.5,'Vestibular fold','Mucous gland');
  at(8.5151,300.0329,0.5,'Trachea and bronchi','Goblet cell');
  at(8.4966,299.9981,0.5,'Trachea and bronchi','Cilia');
  E.setPlane(1);
  at(-25.25,200,0.5,'Epiglottis','Stratified squamous epithelium');
  at(-25.45,205,0.5,'Epiglottis','Respiratory epithelium');
  at(-23.9,200.15,0.5,'Epiglottis','Chondrocyte');
  for(const px of [0.5,4,16]){
    at(-23.89,200.2,px,'Epiglottis','Elastic cartilage');
    at(-36.8,262.2,px,'Cricoid cartilage','Hyaline cartilage');
    at(-16.92,300,px,'Trachea','Trachealis muscle');
    at(-9.2,265,px,'Pharynx','Longitudinal skeletal muscle');
    at(-13.37,300,px,'Esophagus','Muscularis mucosae');
    for(const x of [-7.45,-14.25])at(x,300,px,'Esophagus','Circular skeletal muscle');
    for(const x of [-6.6,-15])at(x,300,px,'Esophagus','Longitudinal skeletal muscle');
    at(-5.35,510,px,'Esophagus','Circular smooth muscle');
    at(-4.7,510,px,'Esophagus','Longitudinal smooth muscle');
  }
  // On a single transect through the middle third both coats are mixed.
  const parts=new Set();
  for(let x=-1800;x<-200;x+=10)parts.add(E.identify(x,400000,1).part);
  for(const coat of ['Circular','Longitudinal'])for(const type of ['skeletal','smooth']){
    const name=coat+' '+type+' muscle';assert(parts.has(name),name);checks++}
  at(-0.856,401.313,1,'Esophagus','Ganglion cell');
  at(-0.834,402.525,1,'Esophagus','Myenteric (Auerbach) plexus');
}
console.log(checks+' airway and esophageal checks passed');
