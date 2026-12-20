// Check the same centroblast and its surroundings across a panel of stains.
// Run with node tools/fl-stains.js after building, or reuse a pathology engine.
const assert=require('node:assert/strict');
function flStains(E){
  const panel=['cd20','cd3','cd10','bcl2','ki67','pax5','cd30','cd15'];
  const fl=E.pathologies.find(c=>c.id==='fl');
  for(const mode of panel)assert(fl.stains.includes(mode),mode+' missing in FL');
  const blast=fl.stops.find(s=>s.id==='centroblast');
  function cell(dx){
    const [r,,b]=E.identify(1000*blast.x+dx,1000*blast.y,0.25).rgb;
    return r-b
  }
  // Count brown pixels in 64 µm fields. This measures stained area, not
  // the percentage of positive cells or a clinical proliferation index.
  const tile=new Uint8ClampedArray(64*64*4);
  function field(x,y){
    E.renderTile(x-32,y-32,1,64,tile);
    let n=0;
    for(let i=0;i<tile.length;i+=4)if(tile[i]>tile[i+2]+15&&tile[i]>tile[i+1]+8)n++;
    return n/4096
  }
  E.setPlane(0);
  for(const sex of [0,1]){
    E.setSex(sex);
    E.setPathology('fl');
    const follicle={},between={},marrow={};
    for(const mode of panel){
      E.setStain(mode);
      assert.equal(cell(0)>35,mode==='pax5'||mode==='ki67',mode+' centroblast nucleus');
      assert.equal(cell(6.5)>35,['cd20','cd10','bcl2'].includes(mode),mode+' centroblast rim');
      if(mode==='cd20'||mode==='cd10')assert(cell(6.5)>cell(5.5)+15,mode+' membrane accent');
      if(mode==='bcl2')assert(cell(5.5)>45,'BCL2 cytoplasmic signal');
      follicle[mode]=field(152098,397467);
      between[mode]=field(152205,397467);
      marrow[mode]=field(123700,857960);
      assert.equal(field(123700,858050),0,mode+' staining in adjacent trabecula')
    }
    for(const f of [follicle,marrow]){
      assert(f.cd20>0.25&&f.cd10>0.15&&f.bcl2>0.25&&f.pax5>0.15,'B-cell infiltrate');
      assert(f.cd3>0&&f.cd3<0.1&&f.ki67>0&&f.ki67<0.1,'scattered T cells and proliferating cells');
      assert.equal(f.cd30+f.cd15,0,'FL negative controls')
    }
    assert(between.cd3>0.2&&between.cd20<0.18&&between.cd10<0.04,'interfollicular T cells');
    assert(marrow.cd10<follicle.cd10,'weaker CD10 in marrow')
  }
  E.setStain();E.setPathology('');E.setSex(0)
}
module.exports=flStains;
if(require.main===module){
  flStains(require('./lib.js').engine());
  console.log('Follicular lymphoma stains passed in lymph node and iliac marrow in both anatomies.')
}
