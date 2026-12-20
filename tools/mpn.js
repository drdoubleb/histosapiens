// Four matched cases in the same engine. The sampled areas below test
// the relative abundance of profiles in a section, not clinical counts.
const assert=require('node:assert/strict'),{engine,rng,raster}=require('./lib');
const E=engine(),ids=['pv','et','pmf','cml'],counts={};
function select(id,mode=''){E.setPathology(id);E.setStain(mode)}
for(const key of ['marrow','cords','clusters','megakaryocyte','reticulin','rib-marrow','blood','splenomegaly','splenic-red-pulp','splenic-megakaryocyte','splenic-precursors']){
  let site;
  for(const id of key.startsWith('splen')?['pmf','cml']:ids){
    const c=E.pathologies.find(c=>c.id===id);
    assert.equal(c.compareGroup,'mpn');
    const {x,y,pl,w,h}=c.stops.find(s=>s.id===key);
    if(site)assert.deepEqual([x,y,pl,w,h],site,key);
    site=[x,y,pl,w,h]
  }
}
const control=raster(E,1.8841,197.9752,271,192);
for(const id of ['',...ids]){
  const random=rng(3384);
  select(id);
  let myeloid=0,erythroid=0,bone=0,fat=0,spindle=0;
  for(let i=0;i<18000;i++){
    const {part,rgb}=E.identify(1000+3175*(random()-0.5),198500+3175*(random()-0.5),0.25);
    if(/granulocyte|myeloid/i.test(part))myeloid++;
    if(/erythroid/i.test(part))erythroid++;
    if(part==='Trabecular bone')bone++;
    if(/marrow|panmyelosis|proliferation|hyperplasia/i.test(part)&&Math.min(...rgb)>230)fat++;
    if(/Spindle cell/.test(part))spindle++
  }
  // Count silver-positive fibers separately from the blue counterstain.
  select(id,'reticulin');
  let silver=0;
  for(let i=0;i<14000;i++){
    const {rgb}=E.identify(1939.3+480*(random()-0.5),198033.5+480*(random()-0.5),0.25);
    if(Math.max(...rgb)<90)silver++
  }
  let area=0,brown=0,blue=0;
  if(id){
    select(id,'cd61');
    const {part}=E.identify(937.3,198266.9,0.25);
    assert.match(part,/megakaryocyte$/);
    for(let x=-38;x<=38;x+=0.5)for(let y=-38;y<=38;y+=0.5){
      const p=E.identify(937.3+x,198266.9+y,0.25);
      if(p.part!==part)continue;
      const [r,g,b]=p.rgb;
      area++;
      if(r-g>12&&g-b>10&&b<115)brown++;
      if(b>r+15&&b>g+15)blue++
    }
  }
  counts[id||'normal']={bone,fat,myeloid,erythroid,spindle,silver,area,brown,blue}
}
// Compare area fractions at corresponding sites.
const {normal,pv,et,pmf,cml}=counts;
for(const c of [pv,et,pmf,cml]){
  assert(c.brown>0.25*c.area&&c.blue>0.06*c.area);
  if(c!==pmf)assert(pmf.silver>3*c.silver&&pmf.bone>1.2*c.bone);
  assert(c.erythroid>60)
}
assert(pv.erythroid>1.5*normal.erythroid&&pv.myeloid>normal.myeloid);
assert(et.fat>pv.fat*1.6&&et.fat>normal.fat*0.7);
assert(pmf.spindle>40&&pmf.silver>normal.silver*5);
assert(cml.myeloid>10*cml.erythroid&&cml.myeloid>pv.myeloid&&cml.fat<pv.fat*0.7);
assert(et.area>pv.area&&pv.area>cml.area*2&&pmf.blue/pmf.area>et.blue/et.area);
// Revisit a cluster across changes in marrow spacing, stain and case.
// The cache must never let another population bleed into this field.
for(const id of ['aml','pmf','myeloma','et','pv','cml']){
  select(id);
  const a=raster(E,1.8841,197.9752,271,192);
  select('pmf','reticulin');raster(E,1.8841,197.9752,271,192);
  select('');assert.deepEqual(raster(E,1.8841,197.9752,271,192),control);
  select(id);assert.deepEqual(raster(E,1.8841,197.9752,271,192),a,id)
}
console.log('MPN marrow, megakaryocytes, CD61 and reticulin passed');
