// Cross the pleural leaves and the sternal joints in the rendered slide.
// Also walk far enough from a fissure to catch the old false second slit.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine();
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [1,4,16]){
    const at=(x,y)=>E.identify(x*1000,y*1000,px);
    const msg='sex '+sex+' at '+px+' µm/px';
    E.setPlane(0);
    for(const s of [-1,1]){
      const row=[139.25,139.27,139.279,139.289,139.31].map(x=>at(s*x,462).part);
      const v='Visceral pleura',p='Parietal pleura';
      assert.deepEqual(row,[v,px<4?'Mesothelium':v,'Pleural cavity',px<4?'Mesothelium':p,p],msg);
      for(const [x,y] of [[116,330],[137,358],[143,384],[146,410],[147,436],[147,462],[146.5,488],[145.5,514],[144,540],[143,566]])
        assert.equal(at(s*x,y).organ,'Rib',msg+' rib at '+s*x+','+y);
      // At the lateral wall the deep muscle used to disappear completely
      // between the lowest ribs, leaving subcutaneous fat against cavity fat.
      for(const [x,y] of [[147,450],[144.75,527],[143.5,553]]){
        assert.deepEqual([-2.6,0,2.2].map(u=>at(s*(x+u),y).organ),
          ['Innermost intercostal muscle','Internal intercostal muscle','External intercostal muscle'],msg+' at y '+y)}
      assert.equal(at(s*138,553).organ,'Mediastinal and extrapleural fat',msg);
      assert.deepEqual([440,444.15,445.58,447].map(y=>at(s*145.55,y).organ),
        ['Rib','Intercostal vein','Intercostal artery','Intercostal nerve'],msg);
      assert.deepEqual([144,145.55,147].map(x=>at(s*x,445.58).organ),
        ['Innermost intercostal muscle','Intercostal artery','Internal intercostal muscle'],msg);
      assert.equal(at(s*145.3,446.88).part,'Nerve fascicle',msg);
      assert.equal(at(s*145.55,447).part,'Epineurium',msg);
    }
    for(const [x,y] of [[-112,408],[-103,444],[123,450]]){
      assert.equal(at(x,y).part,'Fissure',msg);
      for(const s of [-1,1])assert.equal(at(x,y+0.025*s).part,'Visceral pleura',msg);
      for(let k=-2000;k<=2000;k++)if(Math.abs(k)>70){
        const part=at(x,y+k/1000).part;
        assert.ok(!['Visceral pleura','Mesothelium','Fissure'].includes(part),msg+' duplicate fissure at '+x+','+(y+k/1000))}
    }
    assert.equal(at(10,543.5).part,'Central tendon',msg);
    assert.equal(at(-100,556).part,'Skeletal muscle',msg);
    E.setPlane(1);
    assert.equal(at(-42,514).part,'Central tendon',msg);
    assert.equal(at(-53.5,362).part,'Fibrocartilage',msg);
    for(const y of [361,363])assert.equal(at(-53.5,y).part,'Cortical bone',msg);
    for(const [x,y0,y1,want] of [
      [-53.5,355,370,['Manubrium','Manubriosternal joint','Sternum']],
      [-74,467,494,['Sternum','Xiphoid process','Diaphragm']]]){
      const names=[];
      for(let i=y0*50;i<=y1*50;i++){
        const name=at(x,i/50).organ;
        if(names[names.length-1]!==name)names.push(name)}
      assert.deepEqual(names,want,msg);
    }
  }
}
console.log('Chest wall, pleural leaves, fissures and diaphragm passed in both anatomies');
