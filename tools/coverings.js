// Follow the peritoneal reflections in the drawn sections, including the
// anterior and posterior sides of the same organ at the same level.
const assert=require('node:assert/strict');
const {engine,BUILD}=require('./lib.js');
const E=engine(BUILD,0,0);
let count=0;
const A='Adventitia',S='Serosa';
function coat(organ,x,y,part){
  for(const px of [1,4,16,65]){
    const q=E.identify(x*1000,y*1000,px);
    assert.equal(q.organ+' / '+q.part,organ+' / '+part,x+', '+y+' at '+px+' um/px');
    count++}}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  coat('Esophagus',27,560,A);
  coat('Esophagus',44.24,560,S);
  coat('Gallbladder',-86.7,660,A);
  coat('Gallbladder',-63.5,660,S);
  E.setPlane(1);
  for(const [x,y] of [[-15.56,300],[-6.2,300],[-11.1,470],[-1.24,470]])coat('Esophagus',x,y,A);
  coat('Esophagus',-29.45,570,S);
  coat('Esophagus',-18.22,570,A);
  coat('Stomach',-34.7,580,S);
  coat('Stomach',-17.15,580,S);
  if(!sex){
    // The rectouterine pouch reflects from the posterior fornix onto the
    // anterior rectum at y = 876.5 mm. Check both sides of each turn.
    coat('Uterus',-33,865,S);
    coat('Cervix',0.92,865,S);
    coat('Cervix',-20.42,870,A);
    coat('Vagina',5.6,875,S);
    coat('Vagina',6.06,877,A);
    coat('Vagina',-19.72,905,A);
    coat('Rectum',13.23,875,S);
    coat('Rectum',30.96,875,A);
    coat('Rectum',13.36,877,A);
    coat('Rectum',1.56,905,A);
    coat('Anal canal',0.4,917,A)}
  else{
    // The male reflection is higher, at y = 867 mm.
    coat('Rectum',-12.68,866,S);
    coat('Rectum',23.05,866,A);
    coat('Rectum',-13.22,868,A);
    coat('Rectum',-26.55,900,A);
    coat('Anal canal',-23.86,920,A)}}
console.log('coverings: '+count+' checks passed across the esophagus, stomach, gallbladder and pelvis in both sexes');
