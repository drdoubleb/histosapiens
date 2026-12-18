// Built-slide probes, in µm. Follow each free wall from epicardial fat to sac,
// including the very thin mesothelial layers visible only at high power.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const layers=['Adipose tissue','Epicardium','Visceral mesothelium','Pericardial cavity',
  'Parietal mesothelium','Parietal pericardium','Fibrous pericardium'];
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [plane,x,dir] of [[0,82738,1],[0,-39736,-1],[1,-65093,-1],[1,-13772,1]]){
    E.setPlane(plane);
    for(const px of [0.5,1,4,16]){
      const parts=[];
      for(let u=-60;u<=240;u++){
        const hit=E.identify(x+dir*u,480000,px);
        if(parts[parts.length-1]!==hit.part)parts.push(hit.part)
      }
      assert.deepEqual(parts,px<3.5?layers:layers.filter(s=>!s.endsWith('mesothelium')),'wall '+x+' at '+px+' µm/px')
    }
  }
  E.setPlane(1);
  for(const px of [1,4,16]){
    assert.equal(E.identify(-8210,430890,px).part,'Esophageal gland');
    assert.equal(E.identify(-7350,430000,px).organ,'Esophagus');
    if(px<16)assert.equal(E.identify(-39850,342130,px).part,"Hassall's corpuscle");
  }
  assert.equal(E.identify(-39890,342130,0.5).part,'Thymocyte');
  assert.equal(E.identify(-39896,342146,0.5).part,'Thymic epithelial cell')
}
console.log('Pericardial layers, esophageal glands and thymic cells passed')
