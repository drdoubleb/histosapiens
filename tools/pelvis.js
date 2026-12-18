// Pelvic sidewalls, diaphragm, posterior attachments and iliac bifurcations.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const blood=new Set(['Blood','Leukocyte','Monocyte','Basophil','Platelet']);
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const px of [1,4,16,65]){
    const hit=(x,y)=>E.identify(x*1000,y*1000,px);
    for(const side of [-1,1]){
      const planes=[];
      for(let x=30;x<=43;x+=0.04){
        const q=hit(side*x,896);
        if(q.organ!==planes.at(-1))planes.push(q.organ)
      }
      assert.deepEqual(planes,['Levator ani','Ischioanal fossa','Obturator internus']);
      assert.equal(hit(side*40,900).part,'Skeletal muscle (cross-section)');
      assert.equal(hit(side*26,898).organ,'Levator ani');
      assert.equal(hit(side*29,911).organ,'Ischioanal fossa');
      const ii=hit(side*33,868);
      assert.equal(ii.organ,'Internal iliac artery');assert.equal(ii.part,'Blood')
    }
    // Follow blood into both limbs of the left bifurcation and the
    // proximal right branch. The ovaries lie in front in the female.
    if(sex)for(const [x,y,u,v,target] of [[44,846,36,858,'Internal'],[44,846,51,859,'External'],[-35,845,-33,857,'Internal']]){
      const names=new Set();
      for(let i=0;i<=240;i++){
        const pos=hit(x+(u-x)*i/240,y+(v-y)*i/240);
        assert.ok(blood.has(pos.part),'interrupted iliac origin at '+x+', '+y);
        names.add(pos.organ)
      }
      assert.deepEqual([...names],['Common iliac artery',target+' iliac artery'])
    }
  }
  E.setPlane(1);
  for(const px of [1,4,16,65]){
    const hit=(x,y)=>E.identify(x*1000,y*1000,px);
    assert.equal(hit(...(sex?[-10,909.5]:[15.5,908])).organ,'Puborectalis');
    assert.equal(hit(...(sex?[-15.5,929.5]:[-8,924])).organ,'Perineal body');
    const layers=[];
    for(let y=905;y<929;y+=0.04){
      const name=hit(26,y).organ;
      if(name!==layers.at(-1))layers.push(name)
    }
    const i=layers.indexOf('Levator ani');
    assert.ok(i>=0);
    assert.deepEqual(layers.slice(i,i+3),['Levator ani','Deep postanal space','Anococcygeal ligament'])
  }
}
console.log('Iliac branches, both pelvic sidewalls and the pelvic floor passed in both anatomies.');
