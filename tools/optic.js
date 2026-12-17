// Sagittal disc and the projected nerve to the optic chiasm. Run after build.js.
const assert=require('node:assert/strict'),{engine,BUILD,rng}=require('./lib');
const E=engine(BUILD,1,0),at=(x,y,p=1)=>E.identify(x*1000,y*1000,p);
const path=[[-61.95,118],[-58,118],[-55,117.83],[-50,117],[-41,114.5],[-35,111.4],[-28,106.5],[-23.5,104],[-18,101.8]];
for(const sex of [0,1]){
  E.setSex(sex);
  for(const p of [0.5,1,4,16,65,260]){
    // The floor of the cup and both rims. No retina or pigment across the cup.
    assert.equal(at(-62.2,118,p).part,'Vitreous body');
    for(const side of [-1,1]){
      assert.equal(at(-62.2,118+side*0.85,p).part,'Unmyelinated axons');
      assert.equal(at(-62.2,118+side*1.68,p).organ,'Eye · retina')}
    // Follow the axons above the central vessels, from the disc to the chiasm.
    const seen=new Set();
    for(let j=1;j<path.length;j++){
      const [x,y]=path[j-1],[u,v]=path[j],N=Math.ceil((u-x)*40);
      for(let i=0;i<=N;i++){
        const a=x+(u-x)*i/N,b=y+(v-y)*i/N-0.62*Math.min(1,Math.max(0,(-a-20)/7)),q=at(a,b,p);
        seen.add(q.organ);
        assert(['Eye · optic disc','Optic nerve','Optic chiasm'].includes(q.organ),
          'Interruption at '+a+', '+b+' mm by '+q.organ+' / '+q.part);
        if(q.organ==='Optic nerve')assert(['Myelinated axons','Pial septum'].includes(q.part),q.part);
        if(a< -61.8)assert.equal(q.part,'Unmyelinated axons')}}
    assert.deepEqual([...seen],['Eye · optic disc','Optic nerve','Optic chiasm'])}
  // The collagen plate is perforated and the bundles posterior to it separated by pia.
  const layers=[];
  for(let i=-2300;i<=2300;i+=2){
    const q=at(-56.5,118+i/1000);
    if(q.organ==='Optic nerve'&&q.part!==layers.at(-1))layers.push(q.part)}
  const sheath=['Dura mater','Arachnoid mater','Subarachnoid space','Pia mater'];
  assert.deepEqual(layers.slice(0,4),sheath);
  assert.deepEqual(layers.slice(-4).reverse(),sheath);
  assert(layers.filter(p=>p==='Pial septum').length>=8);
  let beams=0,pores=0;
  for(let i=-800;i<=800;i+=4){
    if(Math.abs(i)<210)continue; // stay either side of the central vessel channel
    const q=at(-61.49-0.125*(i/1000)**2,118+i/1000);
    if(q.part==='Lamina cribrosa')beams++;
    else{assert.equal(q.part,'Unmyelinated axons');pores++}}
  assert(beams>50&&pores>50,'Expected open pores and collagen beams')}
let worst=0;
for(const [x,y,w] of [[-61.55,118.55,0.5],[-56.5,118,2],[-61.9,118,0.15]]){
  let last;
  for(const p of [0.5,1,2,4,8,16,32,64]){
    const random=rng(46),mean=[0,0,0],N=4000;
    for(let i=0;i<N;i++){
      const {rgb}=at(x+w*(random()-0.5),y+w*(random()-0.5),p);
      for(let k=0;k<3;k++)mean[k]+=rgb[k]/N}
    if(last)for(let k=0;k<3;k++)worst=Math.max(worst,Math.abs(mean[k]-last[k]));
    last=mean}}
assert(worst<3,'Optic zoom step '+worst);
console.log('optic: passed, both sexes, disc to chiasm. Largest mean RGB step '+worst.toFixed(2));
