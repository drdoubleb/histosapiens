// Every case in every section, each in an engine that has never built the other two. A case may only look up the anatomy of the section it is drawn in, so
// none fails where it has nothing to show. Two cases of the brain leave the cortex of a section that they do not name as Normal has it.
const assert=require('node:assert/strict'),{engine,rng}=require('../lib.js');
const HEAD=[[-66,66,10,132],[-70,70,10,150],[-20,80,5,60]],BODY=[[-250,250,20,1200],[-90,90,20,1000],[-20,260,0,200]],PX=[0.5,1.2,2.5,6,24];
const UNTOUCHED=[   // case, section, places (mm): vessels in the cortex, and cortex
  ['bacterial-meningitis',0,[[58.79,71.95],[43.79,50.27],[53.45,42.04],[43.998,64.963],[60.906,85.688]]],
  ['dlb',1,[[57.24,96.91],[-45.55,26.05],[10,24]]]];
let samples=0;
for(const pl of [0,1,2]){
  const E=engine(undefined,pl,0);
  for(const [id,p,places] of UNTOUCHED)if(p===pl)for(const [X,Y] of places)for(let k=0;k<1600;k++){
    const x=X*1000+(k%40-20)*4,y=Y*1000+((k/40|0)-20)*4;
    E.setPathology(id);let a;try{a=E.identify(x,y,1)}catch(e){assert.fail(`${id} fails in section ${pl} at ${X}, ${Y} mm: ${e.message}`)}
    E.setPathology('');assert.deepEqual(a,E.identify(x,y,1),`${id} in section ${pl} at ${X}, ${Y} mm`)}
  for(const c of E.pathologies){
    const r=rng(17);E.setPathology(c.id);
    for(let k=0;k<1200;k++){
      const [a,b,t,u]=k%2?HEAD[pl]:BODY[pl],x=(a+r()*(b-a))*1000,y=(t+r()*(u-t))*1000,px=PX[k%5];samples++;
      try{E.identify(x,y,px)}catch(e){assert.fail(`${c.id} fails in section ${pl} at ${(x/1000).toFixed(3)}, ${(y/1000).toFixed(3)} mm, ${px} um per pixel: ${e.message}`)}
    }
  }
}
console.log(`Every case passed in all three sections, ${samples.toLocaleString('en-US')} samples.`);
