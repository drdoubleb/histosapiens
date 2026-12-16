// Run after node build.js. Locate the profiles from the source grids, then
// ask the built slide which structure actually won at each sample.
const assert=require('node:assert/strict'),{engine,stops}=require('./lib');
const {API,ev}=require('./debug'),{sdf,plane}=ev('({sdf,plane})');
const E=engine(),at=(x,y,px)=>E.identify(x*1000,y*1000,px);
const tour=stops().filter(s=>s.nodes);
const landmarks=[
  [[48,178,'Parotid gland'],[31,213,'Submandibular gland'],[40,230,'Common carotid artery'],
   [50,269,'Internal jugular vein'],[64,296,'Clavicle'],[20,284,'Thyroid'],
   [0,331,'Trachea and bronchi'],[-16,330,'Superior vena cava'],[20,345,'Aorta'],[-4,375,'Aorta'],
   [-51,369,'Right upper lobar bronchus'],[-50,384,'Bronchus intermedius'],
   [-71,418,'Right middle lobar bronchus'],[-65,427,'Right lower lobar bronchus'],
   [59,376,'Left pulmonary artery'],[56,400,'Left main bronchus'],[69,393,'Left upper lobar bronchus'],
   [77,391,'Lingular bronchus'],[73,400,'Left lower lobar bronchus']],
  [[-65,208,'Tongue'],[-40,247,'Thyroid cartilage'],[-35,247,'Larynx · infraglottic']]];

// Follow rays from the centre to the capsule. A centre-only check will
// miss a sliver lost to the thyroid, a bronchus or an adjacent vessel.
function checkNode(o,px){
  const sh=o.sh,cx=(sh.bx0+sh.bx1)/2,cy=(sh.by0+sh.by1)/2;
  assert.equal(at(cx,cy,px).organ,o.name);
  for(let i=0;i<96;i++){
    const a=Math.PI*i/48,u=Math.cos(a),v=Math.sin(a);
    let lo=0,hi=Math.hypot(sh.bx1-cx,sh.by1-cy)+1;
    while(hi-lo>0.001){
      const r=(lo+hi)/2;
      if(sdf(sh,cx+u*r,cy+v*r)<0)lo=r;else hi=r}
    const edge=at(cx+u*(lo-0.02),cy+v*(lo-0.02),px);
    assert.equal(edge.organ,o.name,o.name+' at ray '+i);
    assert.equal(edge.part,'Capsule',o.name);
    const beyond=at(cx+u*(hi+0.04),cy+v*(hi+0.04),px);
    assert.notEqual(beyond.organ,o.name);
    if(o.ext)assert.equal(beyond.organ,'Perinodal fat',o.name)}
  if(o.hil){
    const [x,y,u,v]=o.hil;
    // Sample the vessel walls. Both lumina read as blood.
    for(const [d,t,part] of [[0.43,-0.27,'Hilar artery'],[0.552,0.16,'Hilar vein'],[0.195,-0.025,'Efferent lymphatic vessel']]){
      const q=at(x+u*d-v*t,y+v*d+u*t,px);
      assert.equal(q.organ,o.name);assert.equal(q.part,part)}}}

for(const pl of [0,1]){
  API.setPlane(pl);E.setPlane(pl);
  const nodes=plane().ORG.filter(o=>o.level!==undefined||o.station);
  assert.equal(nodes.length,pl?2:24);
  assert.equal(new Set(nodes.map(o=>o.name)).size,nodes.length);
  for(const sex of [0,1])for(const px of [1,16,160]){
    E.setSex(sex);
    for(const o of nodes)checkNode(o,px);
    for(const [x,y,name] of landmarks[pl])assert.equal(at(x,y,px).organ,name);
    const seen=new Set();
    for(const s of tour.filter(s=>(s.pl|0)===pl)){
      for(const [code,r,x=s.x,y=s.y] of s.nodes){
        const name=at(x,y,px).organ,o=nodes.find(o=>o.name===name);
        assert(o,s.t+' '+code);
        assert.equal(o.station||o.level||'Periparotid',code);
        assert(Math.abs(sdf(o.sh,x+r,y))<0.08,s.t+' leader misses '+code);
        seen.add(o.name)}}
    for(const o of nodes)if(o.station||pl||o.sh.bx0>0)assert(seen.has(o.name),o.name+' missing from tour')}}
console.log('nodes: 26 profiles, capsules, hilar vessels, neighbours and tour keys passed in both anatomies at 1, 16 and 160 µm/px.');
