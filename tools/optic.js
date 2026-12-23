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
  // The strands of the arachnoid belong to the fluid between it and the pia.
  const sheath=['Dura mater','Arachnoid mater','Subarachnoid space','Pia mater'],
    solid=a=>a.map(q=>q==='Arachnoid trabecula'?'Subarachnoid space':q).filter((q,i,b)=>q!==b[i-1]);
  assert.deepEqual(solid(layers).slice(0,4),sheath);
  assert.deepEqual(solid(layers).slice(-4).reverse(),sheath);
  assert(layers.filter(p=>p==='Pial septum').length>=8);
  let beams=0,pores=0;
  for(let i=-800;i<=800;i+=4){
    if(Math.abs(i)<210)continue; // stay either side of the central vessel channel
    const q=at(-61.49-0.125*(i/1000)**2,118+i/1000);
    if(q.part==='Lamina cribrosa')beams++;
    else{assert.equal(q.part,'Unmyelinated axons');pores++}}
  assert(beams>50&&pores>50,'Expected open pores and collagen beams')}
// The arachnoid of the sheath: one thin layer with cells on the dura, all the way along. At the skull it turns round the edge of the dura and leaves the
// sheath open to the fluid of the cranial cavity. Behind the globe the space closes.
for(const sex of [0,1]){
  E.setSex(sex);
  for(const p of [0.5,2,8,16]){
    for(const [x,y] of [[-59,118],[-55,117.83],[-50,117],[-41,114.5],[-35,111.4],[-31,108.65]])for(const side of [-1,1]){
      let n=0,seen='';
      for(let i=700;i<2300;i+=2){const q=at(x,y+side*i/1000,p);
        if(q.part==='Arachnoid mater')n+=2;
        if(q.organ==='Optic nerve'&&/mater/.test(q.part)&&!seen.endsWith(q.part[0]))seen+=q.part[0]}
      assert(n>8&&n<48&&seen==='PAD','sheath at '+x+', side '+side+', '+p+' um: '+n+' '+seen)}
    // Rays from the middle of the rounded edge, above the nerve and below it.
    for(const [x,y,a0,a1] of [[-27.6,104.28,-100,90],[-23.28,105.745,205,325]])for(let a=a0;a<=a1;a+=5){
      const c=Math.cos(a/57.29578),s=Math.sin(a/57.29578);let n=0,seen='';
      for(let r=0;r<260&&seen!=='DAF';r+=2){const q=at(x+r*c/1000,y+r*s/1000,p).part,k=/^(Dura|Dense)/.test(q)?'D':q==='Arachnoid mater'?'A':'F';if(k==='A')n+=2;if(!seen.endsWith(k))seen+=k}
      assert(seen==='DAF'&&n>8&&n<75,'edge of the dura at '+x+', '+a+' degrees, '+p+' um: '+seen+' '+n)}
    // From the sheath into the cranial cavity nothing but fluid and strands, 60 um from the pia. (Found as the far side of the pia at each place.)
    for(const side of [-1,1])for(let x=-34;x<-22.5;x+=0.02){
      const k=(x+35)/7,y=111.4-4.9*Math.min(1,k)-Math.max(0,x+28)*0.5556;let r=500;while(r<1900&&!(at(x,y+side*r/1000,p).part==='Pia mater'))r+=8;
      while(at(x,y+side*r/1000,p).part==='Pia mater')r+=4;
      const q=at(x,y+side*(r+50)/1000,p);
      assert(q.part==='Subarachnoid space'||q.part==='Arachnoid trabecula','the way out of the sheath at '+x+', side '+side+': '+q.organ+' / '+q.part)}
    for(const side of [-1,1])for(let r=1.1;r<1.4;r+=0.004)assert.notEqual(at(-61.045,118+side*r,p).part,'Subarachnoid space')}
  for(const [x,y] of [[-55,117.83],[-41,114.5],[-31,108.65]])for(const side of [-1,1]){
    let n=0,dark=0;
    for(let j=0;j<300;j++)for(let i=700;i<2300;i+=3){const q=at(x+j/1000,y+side*i/1000,0.5);if(q.part==='Arachnoid mater'){n++;if(q.rgb[0]<150)dark++}}
    assert(dark/n>0.05&&dark/n<0.35,'cells of the arachnoid at '+x+', side '+side+': '+dark+' of '+n)}}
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
console.log('optic: passed, both sexes, disc to chiasm, sheath open to the cranial cavity. Largest mean RGB step '+worst.toFixed(2));
