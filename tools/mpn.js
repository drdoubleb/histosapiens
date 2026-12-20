// Five matched cases in the same engine. The sampled areas below test
// the relative abundance of profiles in a section, not clinical counts.
const assert=require('node:assert/strict'),{engine,rng,raster}=require('./lib');
const E=engine(),ids=['pv','et','pre-pmf','pmf','cml'],counts={};
function select(id,mode=''){E.setPathology(id);E.setStain(mode)}
const matches={'giant-cells':['et','pre-pmf','pmf'],'spindle-cells':['pre-pmf','pmf'],'large-platelet':['et','pre-pmf']};
for(const key of [...Object.keys(matches),'marrow','cords','clusters','megakaryocyte','reticulin','rib-marrow','blood','splenomegaly','splenic-red-pulp','splenic-megakaryocyte','splenic-precursors']){
  let site;
  for(const id of key.startsWith('splen')?['pmf','cml']:matches[key]||ids){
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
const {normal,pv,et,'pre-pmf':pre,pmf,cml}=counts;
assert(pre.myeloid>1.7*et.myeloid&&pre.erythroid<et.erythroid&&pre.fat<et.fat*0.6);
assert(pre.spindle===0&&pre.silver>et.silver*2&&pre.silver<pmf.silver/3);
assert(pre.area<et.area&&pre.blue/pre.area>et.blue/et.area*1.25);
for(const c of [pv,et,pre,pmf,cml]){
  assert(c.brown>0.25*c.area&&c.blue>0.06*c.area);
  if(c!==pmf)assert(pmf.silver>3*c.silver&&pmf.bone>1.2*c.bone);
  assert(c.erythroid>60)
}
assert(pv.erythroid>1.5*normal.erythroid&&pv.myeloid>normal.myeloid);
assert(et.fat>pv.fat*1.6&&et.fat>normal.fat*0.7);
assert(pmf.spindle>40&&pmf.silver>normal.silver*5);
assert(cml.myeloid>10*cml.erythroid&&cml.myeloid>pv.myeloid&&cml.fat<pv.fat*0.7);
assert(et.area>pv.area&&pv.area>cml.area*2&&pmf.blue/pmf.area>et.blue/et.area);
// In ET even the largest cells remain separate. In the same pre-PMF
// field, follow neighboring profiles across gaps narrower than a marrow
// cell. Count only the megakaryocytes contiguous with the central one.
function cluster(id){
  const {x,y}=E.pathologies.find(c=>c.id===id).stops.find(s=>s.id==='giant-cells');
  select(id);
  const n=109,mid=54,mask=new Uint8Array(n*n);
  for(let j=2;j<n-2;j++)for(let i=2;i<n-2;i++){
    const p=E.identify(x*1000+2*(i-mid),y*1000+2*(j-mid),0.5);
    if(p.part.endsWith('megakaryocyte'))mask[j*n+i]=1
  }
  const start=mid*n+mid,q=[start];
  assert(mask[start]);mask[start]=0;
  for(const k of q)for(const step of [1,-1,n,-n,2,-2,2*n,-2*n]){
    if(mask[k+step]){mask[k+step]=0;q.push(k+step)}
  }
  return 4*q.length
}
const loose=cluster('et'),tight=cluster('pre-pmf');
assert(tight>2*loose,[loose,tight].join(' vs '));
// Revisit a cluster across changes in marrow spacing, stain and case.
// The cache must never let another population bleed into this field.
for(const id of ['aml','pmf','pre-pmf','myeloma','et','pv','cml']){
  select(id);
  const a=raster(E,1.8841,197.9752,271,192);
  select('pmf','reticulin');raster(E,1.8841,197.9752,271,192);
  select('');assert.deepEqual(raster(E,1.8841,197.9752,271,192),control);
  select(id);assert.deepEqual(raster(E,1.8841,197.9752,271,192),a,id)
}
console.log('MPN marrow, megakaryocytes, CD61 and reticulin passed');
