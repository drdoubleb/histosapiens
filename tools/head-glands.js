// Salivary and endocrine glands of the head and neck. Coordinates in µm.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine();
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [p,x,y,name,group] of [
    [0,47810,178186,'Intercalated duct','Serous acini'],
    [0,48068.7,178180.5,'Striated duct','Serous acini'],
    [0,30990,213006,'Serous demilune','Mixed acini'],
    [1,-73557,204989,'Serous demilune','Predominantly mucous acini'],
    [1,-11183,111802,'Herring body','Pars nervosa'],
    [1,-12651,111802,'Colloid cyst','Pars intermedia']]){
    E.setPlane(p);
    for(const px of [0.25,0.5,1])assert.equal(E.identify(x,y,px).part,name);
    for(const px of [40,180])assert.equal(E.identify(x,y,px).part,group)
  }
  E.setPlane(0);
  // A coarse sample at the same chief cell must not change whether its
  // nucleus is clear of an adjoining fat cell on the next fine sample.
  for(const [x,y] of [[-13094.48,262187.73],[-13021.98,262218.65]]){
    E.identify(x-30,y,0.45);
    const fine=E.identify(x,y,0.45);
    E.identify(x-30,y,4);E.identify(x,y,4);
    assert.deepEqual(E.identify(x,y,0.45),fine)
  }
  E.setPlane(1);
  assert.equal(E.identify(-12300,105000,1).part,'Infundibulum');
  assert.equal(E.identify(-13200,108400,1).part,'Pars nervosa');
  // Check both sides of the old sharp transition to the far-field stain.
  for(const [x,y] of [[-15500,111800],[-12625,111800]]){
    let delta=0;
    for(let i=-12;i<12;i++)for(let j=-12;j<12;j++){
      const rgb=px=>E.identify(x+i*12,y+j*12,px).rgb;
      delta+=Math.abs(rgb(39.99)[1]-rgb(40.01)[1])
    }
    assert(delta/(24*24)<0.5,'pituitary zoom step')
  }
}
console.log('Salivary duct types, demilunes, parathyroid repeatability and pituitary transitions passed in both anatomies.');
