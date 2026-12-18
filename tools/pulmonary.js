// Small pulmonary arteries, intact transverse pairs and alveolar mouths.
// Run after node build.js.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine();
for(const px of [1,4,16]){
  // A complete cross-section next to a bronchiole. Follow the same four
  // layers all the way round, including the angular seam.
  for(let i=0;i<48;i++){
    const a=2*Math.PI*i/48;
    for(const [r,part] of [[90,'Blood'],[137,'Endothelium'],[150,'Tunica media'],[173,'Tunica adventitia']]){
      const p=E.identify(-84258.21+r*Math.cos(a),434045.41+r*Math.sin(a),px);
      assert.equal(p.organ,'Pulmonary artery');
      if(part==='Blood')assert(['Blood','Leukocyte'].includes(p.part),p.part);
      else assert.equal(p.part,part)
    }
  }
  // Formerly clipped by the next profile, visceral pleura and a hilar vein.
  // Neither member of a rejected pair should survive as a fragment.
  for(const [x,y] of [[-88887,335241],[-88404,334641],[137931,401337],[137250,400890],[74268,408289],[74959,408097]]){
    const p=E.identify(x,y,px);
    assert.notEqual(p.organ,'Pulmonary artery');
    assert.notEqual(p.part,'Bronchiole lumen')
  }
}
const tip=E.identify(-89923,430194,0.5);
assert.equal(tip.part,'Smooth muscle at alveolar opening');
assert(tip.rgb[2]>tip.rgb[0]&&tip.rgb[1]<110,'nucleus in the septal tip');
assert.equal(E.identify(-89936,430201,0.5).part,'Alveoli');
assert.equal(E.identify(-90158,429929,0.5).part,'Capillary endothelium');
console.log('pulmonary artery layers, transverse profile clearance and alveolar opening passed');
