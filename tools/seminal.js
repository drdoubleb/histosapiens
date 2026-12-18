// Both cuts of the seminal vesicle, and the bulbourethral duct in the male
// sagittal section. Run node build.js, then node tools/seminal.js.
const assert=require('node:assert/strict'),{engine,BUILD,raster}=require('./lib.js');
const E=engine(BUILD,1,1),at=(x,y,px)=>E.identify(x,y,px),lining='Pseudostratified columnar epithelium';
const sv='Seminal vesicle',duct='Bulbourethral duct',gland='Bulbourethral gland';
for(const [pl,x,y] of [[0,-18230,896460],[0,18230,896460],[1,-23500,881000]]){
  E.setPlane(pl);
  const seen=new Set();
  for(let i=-350;i<350;i+=2)for(let j=-25;j<25;j+=2){
    const q=at(x+i,y+j,0.5);assert.equal(q.organ,sv);seen.add(q.part)}
  for(const p of ['Basal cell','Secretory columnar cell','Secretion in the lumen','Lamina propria',lining])
    assert(seen.has(p),'missing '+p+' in vesicle at '+x);
  // From inside out, the lining between the secretion and muscle
  // should be present along the wall as well as on the folds.
  const layers=[];
  for(let i=0;i<5500;i+=2){
    const q=at(x+(pl?i:0),y+(pl?0:i),8);
    if(q.organ!==sv)break;
    if(q.part!==layers.at(-1))layers.push(q.part)}
  assert.deepEqual(layers.slice(-5),[lining,'Lamina propria','Circular smooth muscle','Outer longitudinal smooth muscle','Adventitia']);
  // Revisit the same nuclei on other tile boundaries after eviction.
  const field=n=>raster(E,x/1000,y/1000,n/2,n),a=field(128);
  raster(E,x/1000,y/1000,1200,360);
  const b=field(192);
  for(let j=0;j<128;j++){
    const k=4*((j+32)*192+32);
    assert.deepEqual(a.subarray(j*512,j*512+512),b.subarray(k,k+512),'vesicle changed after panning')}}

// Follow the narrowing turn through the bulb every 10 µm.
const {crSpline}=require('./debug.js').ev('({crSpline})');
const path=crSpline([[-45.1,910.2],[-46,911],[-46.6,912.7],[-47.7,915.5],[-49.4,917.7],[-51.8,918.7],
  [-54,918.1],[-56.1,916.4],[-56.7,915.1],[-56,914.3]],false,0.01);
for(const px of [1,4,16,64]){
  const route=[];
  for(let j=0;j<path.length;j+=2){
    const x=1000*path[j],y=1000*path[j+1],q=at(x,y,px);
    assert.equal(q.part,'Lumen','obstruction at '+x+', '+y);
    if(q.organ!==route.at(-1))route.push(q.organ)}
  assert.deepEqual(route,[duct,'Spongy urethra']);
  assert.equal(at(-44800,909800,px).organ,gland);
  if(px>=20)continue;
  for(const [x,y,dx,dy] of [[-56704,914728,-0.98,0.18],[-56447,914902,0.2,0.98]]){
    const part=d=>at(x+d*dx,y+d*dy,px).part;
    assert.equal(part(-8),'Lumen');
    assert.equal(part(9),lining);
    assert.equal(part(49),'Lamina propria')}}
assert.equal(at(-44800,909800,1).part,'Mucous acinus');
const parts=new Set();
for(let y=940950;y<941100;y++)for(let x=-99080;x<-98900;x++)parts.add(at(x,y,0.5).part);
for(const p of ['Sinusoidal endothelium','Vascular sinus','Trabecula'])assert(parts.has(p),p);
E.setSex(0);
for(const [x,y] of [[-44800,909800],[-45100,910200],[-56500,914900]])
  assert(![gland,duct].includes(at(x,y,1).organ));
console.log('seminal: both sections, secretory and basal cells, muscle coats, panning, gland outlet and penile sinuses passed');
