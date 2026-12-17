// Each search destination should still point to its named tissue after anatomy edits.
// Run after node build.js. Positions in the catalogue are mm, the engine takes µm.
const assert=require('node:assert/strict'),{engine,BOX}=require('./lib');
const E=engine(),sets=require('../src/viewer/landmarks.json');
const seen=new Set();
let checked=0;
for(const [detail,rows] of sets.entries()){
  for(const [title,region,x,y,w,plane,sex,expected,aliases] of rows){
    const id=[title,region,plane,sex].join(' / ');
    assert.ok(!seen.has(id),'duplicate search destination '+id);
    seen.add(id);
    assert.ok(title&&region&&expected&&expected!=='Glass'&&typeof aliases==='string',id);
    assert.ok([0,1,2].includes(plane)&&[-1,0,1].includes(sex),id);
    const [l,t,r,b]=BOX[plane];
    assert.ok(x>l&&x<r&&y>t&&y<b&&w>0&&Number.isFinite(w),id);
    for(const sx of sex===-1?[0,1]:[sex]){
      E.setPlane(plane);E.setSex(sx);
      const hit=E.identify(x*1000,y*1000,detail?0.5:1);
      assert.equal(detail?hit.part:hit.organ,expected,id+' sex '+sx);
      checked++
    }
  }
}
console.log(seen.size+' landmarks, '+checked+' anatomy and position checks passed');
