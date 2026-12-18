// Run after node build.js. Check what the viewer identifies in both coronal hands.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib.js'),E=engine(BUILD);
const dorsal='Dorsal interosseous tendon';
// On each slip, a point in its shaft and a short line into the base of the proximal phalanx, in mm.
const insertions=[
  ['Abductor pollicis brevis tendon','thumb',324.522,861.810,329.937,873.153,329.593,873.901],
  ['Adductor pollicis tendon','thumb',312.990,869.681,316.669,874.899,317.168,875.372],
  [dorsal,'index finger',312.788,893.258,313.929,899.891,313.762,900.623],
  [dorsal,'middle finger',293.861,889.414,294.790,902.777,294.477,903.983],
  [dorsal,'middle finger',277.206,892.282,281.771,905.073,282.316,905.543],
  [dorsal,'ring finger',261.044,895.065,262.664,901.550,263.303,902.212],
  ['Abductor digiti minimi tendon','little finger',245.939,889.548,246.350,894.677,246.788,895.695]];
for(const sex of [0,1])for(const side of [1,-1]){
  E.setSex(sex);
  for(const px of [1,4,16,64]){
    const at=(x,y)=>E.identify(side*x*1000,y*1000,px);
    for(const [name,digit,u,v,x,y,b,c] of insertions){
      assert.equal(at(u,v).organ,name);
      const tissues=[];
      for(let i=-5;i<=24;i++){
        const h=at(x+(b-x)*i/20,y+(c-y)*i/20),part=h.organ===name?h.part:h.organ;
        if(part!=='Endotenon'&&part!==tissues.at(-1))tissues.push(part)}
      assert.deepEqual(tissues,['Tendon','Enthesis · fibrocartilage','Enthesis · calcified fibrocartilage','Proximal phalanx of the '+digit],
        name+' to '+digit+', side '+side+', sex '+sex+', px '+px)}
    // The capsule alongside the ulnar head and the triangular fibrocartilage crosses the old level cutoff.
    for(const y of [803.48,803.72,803.96])assert.equal(at(244.19,y).part,'Joint capsule');
    const artery=at(296.066,908.111);
    assert.equal(artery.organ,'Proper palmar digital artery');assert.equal(artery.part,'Blood');
    // The elastic lamina undulates, so look across the wall rather than requiring a fixed layer at one point.
    const wall=Array.from({length:18},(_,k)=>at(295.635-k*0.01,908.111));
    assert.ok(wall.some(h=>h.organ===artery.organ&&h.part==='Tunica media'));
    assert.equal(at(297.295,905.819).organ,'Proper palmar digital nerve');
    // All three clefts should already be open here, well before the proximal interphalangeal joints.
    for(const [x,y] of [[260.896,922.487],[279.943,918.193],[301.471,916.515]])assert.equal(at(x,y).organ,'Glass')}}
console.log('Hand tendons, digital bundle and webs passed');
