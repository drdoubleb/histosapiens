// Coronal ear. Trace the interfaces on both sides rather than checking one landmark in each organ.
const assert=require('node:assert/strict'),E=require('./lib').engine();
for(const side of [-1,1]){
  const at=(x,y,px=1)=>E.identify(side*x*1000,y*1000,px);
  function across(x,a,y,key){
    const names=[];
    for(let u=x;u<=a;u+=0.003){
      const n=at(u,y)[key];if(n!==names[names.length-1])names.push(n)}
    return names}
  assert.deepEqual(across(53.48,53.68,149.5,'part'),['Air space','Mucosa','Lamina propria (radial and circular fibres)','Epidermis','Keratin','Lumen']);
  for(const [x,y] of [[51.68,139.9],[50.14,143.55]]){
    const parts=across(x-0.05,x+0.05,y,'part');
    assert.deepEqual(parts,['Articular cartilage','Joint cavity','Articular cartilage'])}
  assert.deepEqual(across(48.4,49,143.2,'organ'),['Vestibule','Stapes','Tympanic cavity']);
  for(const y of [142.74,144.3])assert.equal(at(48.74,y).part,'Annular ligament of the stapes');
  // Inverse of the projection along the modiolus. A radial cut must contain a bony septum between the two
  // basal profiles on this side, and a continuous path from each spiral lamina to the ganglion.
  const coch=(p,q)=>at(41.8+(0.94*q-0.342*p)/1.000564,149.6+(0.342*q+0.94*p)/1.000564);
  assert.equal(coch(2.767,1.732).organ,'Temporal bone');
  for(const [sign,R,q,r] of [[1,3.2775,0.95,0.90],[-1,2.95,1.55,0.95],[1,2.3,2.45,0.82],[-1,1.9,3,0.72],[1,1.25,3.65,0.6]]){
    const root=R-r;
    for(let j=-50;j<=85;j+=3)assert.equal(coch(sign*(root-j/1000),q).part,'Radial nerve fibres');
    assert.match(coch(sign*(root-0.3),q-0.04).part,/Spiral ganglion/);
    // Trace each bundle through the modiolus. At the apex the ganglion already abuts the nerve.
    if(R>1.25)for(let i=0;i<=30;i++){
      const f=i/30,v=q-0.04-0.3*f,core=(0.7*(1-v/4.6)+0.12)*0.62;
      assert.match(coch(sign*((root-0.48)*(1-f)+f*core),v).part,/Spiral ganglion|Cochlear nerve|Myelinated axons/)}
    // Reissner's membrane must reach the limbus without leaving a sliver of perilymph.
    for(let k=80;k<=104;k++){
      const p=-0.4*r+(k/1000-0.082)*1.16*r/(0.62*r-0.082);
      assert.match(coch(sign*(R+p),q+k/1000).part,/Spiral limbus|Reissner/)}
    const hair=(u,h)=>coch(sign*(R-0.15*r+u/1000),q+h/1000).part;
    assert.equal(hair(8,39),'Inner hair cell');
    assert.match(hair(8,73),/endolymph/);
    for(const u of [82,94,106]){
      assert.equal(hair(u,37),'Outer hair cell');
      assert.equal(hair(u,66),'Stereocilia');
      assert.equal(hair(u,70.5),'Tectorial membrane')}}
}
console.log('ear: bilateral drum, ossicular joints, oval window and five cochlear profiles passed');
