// High-power blood and red marrow. Run node tools/marrow.js after node build.js.
const assert=require('node:assert/strict'),{engine,BUILD,rng}=require('./lib');
const E=engine(BUILD),at=(x,y,px=0.4)=>E.identify(x,y,px);
const fields=[
  [46056.25,477974.5,'Circulating lymphocyte'],[45932.711,478285.577,'Monocyte'],[45316.551,478527.718,'Basophil'],
  [45936.42,478274.58,'Platelet'],[45319.08,478538.24,'Platelet'],
  [142916.234,410359.808,'Osteoclast'],[142712.99,410375.47,'Osteoblasts'],[143142.41,410320.99,'Bone lining cells'],
  [142773.743,409857.731,'Sinusoidal endothelium'],[143322.67,410201.72,'Marrow sinusoid'],
  [143197.962,410132.706,'Erythroid precursor'],[143469.828,409917.98,'Myeloid precursor'],
  [142851.76,409762.21,'Megakaryocyte'],[142774.47,409510.06,'Osteocyte']];
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const [x,y,part] of fields)assert.equal(at(x,y).part,part,x+', '+y);
  for(const [x,y,part] of fields)if(part==='Platelet'){
    // A discrete small profile, lost among the red cells at lower power.
    assert.equal(at(x,y,1).part,'Blood');
    for(const [u,v] of [[2,0],[-2,0],[0,2],[0,-2]])assert.equal(at(x+u,y+v).part,'Blood')}}
E.setSex(0);

// A single osteoclast contacting trabecular matrix. Count its distinct,
// nuclear-sized dark profiles in the rendered colour, excluding its neighbours.
const N=144,mask=new Uint8Array(N*N);
for(let j=0;j<N;j++)for(let i=0;i<N;i++){
  const q=at(142916.234+(i-N/2)*0.25,410359.808+(j-N/2)*0.25,0.25);
  if(q.part==='Osteoclast'&&q.rgb[0]<160)mask[i+N*j]=1}
const areas=[];
for(let i=0;i<mask.length;i++)if(mask[i]){
  const queue=[i];mask[i]=0;
  for(const k of queue)for(const n of [k-1,k+1,k-N,k+N])if(mask[n]){mask[n]=0;queue.push(n)}
  if(queue.length>80)areas.push(queue.length/16)}
assert.equal(areas.length,5,'osteoclast nuclear areas in µm²: '+areas.join(', '));
assert.equal(at(142920.6,410372.2).part,'Trabecular bone');

// Compare the same tissue at each scale, including the loss of individual
// precursors, then of fat cell outlines. Revisit after sampling fatty marrow.
const r=rng(7),points=Array.from({length:6200},()=>[143500+1350*(r()-0.5),410000+1350*(r()-0.5)]);
let prev=null,max=0;
for(const px of [0.5,1,2,4,8,16,32,64]){
  const mean=[0,0,0];
  for(const [x,y] of points){
    const q=at(x,y,px);
    for(let i=0;i<3;i++)mean[i]+=q.rgb[i]/points.length}
  if(prev)for(let i=0;i<3;i++)max=Math.max(max,Math.abs(mean[i]-prev[i]));
  prev=mean}
assert.ok(max<3,'largest step in rib colour '+max);
const sample=()=>fields.map(([x,y])=>at(x,y).rgb);
const first=sample();
at(130000,943000);E.setPlane(1);at(0,425000);E.setPlane(0);
assert.deepEqual(sample(),first);
console.log('Marrow, trabeculae and blood passed. Largest rib colour step',max.toFixed(2));
