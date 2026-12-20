// Landmarks in the three skin cases. Use one long-lived worker so the
// forearm silhouette has to follow the case through plane changes.
const {engine}=require('./lib.js'),assert=require('node:assert/strict');
const e=engine(),pk='porokeratosis',ls='lichen-sclerosus',aa='alopecia';
const point=(x,y)=>e.identify(x,y,0.25);
function tile(x,y,p=0.25,n=32){
  const data=new Uint8ClampedArray(n*n*4);
  e.renderTile(x-p*n/2,y-p*n/2,p,n,data);
  return data
}
function finding(id,target){
  const s=e.pathologies.find(c=>c.id===id).stops.find(s=>s.id===target);
  return point(s.x*1000,s.y*1000).part.split(' · ')[1]
}
function spared(id,x,y){
  e.setPathology(id);
  const q=point(x,y),field=tile(x,y,2);
  e.setPathology('');
  assert.deepEqual(point(x,y),q);
  assert.deepEqual(tile(x,y,2),field,id+' unexpectedly changed '+x+', '+y)
}
for(const sex of [0,1]){
  e.setSex(sex);e.setPlane(0);
  // Both ends of the rim project beyond the normal silhouette. Select
  // the case before the very first tile, and again after drawing hair.
  for(const [x,y] of [[268707,679500],[270192,689486]]){
    e.setPathology(pk);
    const raised=tile(x,y);
    assert.match(point(x,y).part,/Cornoid lamella|Retained nucleus/);
    e.setPathology('');
    const glass=tile(x,y);
    assert.equal(point(x,y).organ,'Glass');
    assert.notDeepEqual(raised,glass);
    e.setPathology(aa);
    assert.deepEqual(tile(x,y),glass);
    e.setPathology(pk);
    assert.deepEqual(tile(x,y),raised)
  }
  for(const [key,part] of [['thin-center','Attenuated epidermis'],['retained-nuclei','Retained nucleus'],
    ['granular-layer','Loss of granular layer'],['dyskeratosis','Dyskeratotic keratinocyte']])
    assert.equal(finding(pk,key),part);
  spared(pk,-268626,679500);
  e.setPathology(aa);
  for(const [key,part] of [['peribulbar-lymphocytes','Peribulbar lymphocyte'],['matrix-infiltration','Intrabulbar lymphocyte'],
    ['pigment-cast','Pigment cast'],['miniaturization','Miniaturized follicle'],
    ['follicular-streamer','Follicular streamer'],['sebaceous-gland','Preserved sebaceous gland']])
    assert.equal(finding(aa,key),part);
  spared(aa,5200,1790);
  e.setPlane(1);e.setPathology(ls);
  if(sex){spared(ls,-51000,929736);continue}
  assert.equal(finding(ls,'basal-injury'),'basal vacuolar change');
  assert.equal(finding(ls,'capillary'),'dilated capillary');
  // Walk inward across two plaques. The lymphocytes sit below the
  // homogenized zone, with normal reticular dermis deeper still.
  for(const [x,y] of [[-51000,929890],[6600,940855]]){
    const layers=[];
    for(let d=1;d<730;d+=2)layers.push(point(x,y-d).part);
    let k=-1;
    for(const part of ['compact hyperkeratosis','thin epidermis','subepithelial edema',
      'homogenized collagen','lymphocytic band','Reticular dermis']){
      k=layers.findIndex((s,i)=>i>k&&s.endsWith(part));
      assert.ok(k>=0,x+' missing '+part)
    }
  }
  assert.equal(point(-23900,932300).part,'Stratified squamous epithelium');
  spared(ls,-23900,932300);
  spared(ls,-13000,938435);
  spared(ls,-51000,929050)
}
console.log('Skin cases passed for both rims, follicular injury, superficial sclerosis, spared fields and Normal.');
