// Coronal adrenals and sagittal pineal. Run after node build.js.
const assert=require('node:assert/strict'),{engine,BUILD,rng}=require('./lib.js');
const E=engine(BUILD,0,0),at=(x,y,px=0.4)=>E.identify(x*1000,y*1000,px);
function field(x,y,checks){
  for(const [dx,dy,part] of checks){
    const p=at(x+dx/1000,y+dy/1000);
    assert.equal(p.part,part,x+', '+y+' offset by '+dx+', '+dy+' µm');
    assert.ok(p.rgb.every(Number.isFinite),part)}}
// Check the same sites after visiting a different field. A nearby
// sinusoid must not inherit the tangent of the last one sampled.
function overlap(x,y){
  const n=48,px=0.5,tile=(u,v)=>{
    const out=new Uint8ClampedArray(n*n*4);
    E.renderTile(x*1000+u*px,y*1000+v*px,px,n,out);
    return out};
  const first=tile(-24,-24);
  tile(328,387);
  const shifted=tile(-18,-20);
  for(let j=4;j<n;j++)assert.deepEqual(first.slice((j*n+6)*4,(j+1)*n*4),shifted.slice((j-4)*n*4,((j-3)*n-6)*4))}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  // From the upper edge towards the centre on each side.
  for(const [x,ys] of [[-63,[680.54,680.66,681.3,682.5,683.1]],[70.3,[678.91,679.03,679.55,680.55,680.88]]]){
    assert.deepEqual(ys.map(y=>at(x,y,16).part),
      ['Adrenal capsule','Zona glomerulosa','Zona fasciculata','Zona reticularis','Adrenal medulla'])}
  field(70.3,679.55,[[4,-6,'Spongiocyte'],[-2,0,'Sinusoid'],[-24,26,'Sinusoidal endothelium']]);
  field(70.3,680.55,[[-18,-4,'Lipofuscin'],[2,0,'Zona reticularis']]);
  field(72.2,680.91,[[0,0,'Chromaffin cell'],[2,-10,'Sinusoidal endothelium'],[56,20,'Longitudinal smooth muscle'],[160,0,'Medullary vein']]);
  overlap(70.3,679.55);overlap(70.3,680.55);overlap(72.2,680.91);
  E.setPlane(1);
  field(24.052,76.4326,[[0,0,'Pinealocytes'],[-10,4,'Interstitial nucleus'],[-20,4,'Vascular septum'],[-28,8,'Capillary'],[-34,12,'Capillary endothelium']]);
  overlap(24.036,76.4366);
  // Across a concretion there are multiple light and dark lamellae.
  const profile=[];
  for(let i=0;i<125;i++){
    const p=at(24.6385,76.2039+i/1000,1);
    assert.equal(p.part,'Corpus arenaceum (brain sand)');
    profile.push(p.rgb[0])}
  assert.ok(Math.max(...profile)-Math.min(...profile)>40,'lamellae');
  overlap(24.614,76.14)}
// At the handover from sinusoids to cords, or from individual
// pinealocyte nuclei to the coarser field, keep the same physical crop.
for(const [plane,x,y,width,organ] of [[0,80,680,1600,'Adrenal gland'],[1,23,74,800,'Pineal gland']]){
  E.setPlane(plane);
  const random=rng(481),levels=[1,2,4,8],means=levels.map(()=>[0,0,0]);
  let count=0;
  for(let i=0;i<5200;i++){
    const a=x+(random()-0.5)*width/1000,b=y+(random()-0.5)*width/1000;
    if(at(a,b,2).organ!==organ)continue;
    count++;
    levels.forEach((p,j)=>at(a,b,p).rgb.forEach((v,c)=>means[j][c]+=v))}
  assert(count>1000);
  for(let j=1;j<levels.length;j++){
    const step=Math.hypot(...means[j].map((v,c)=>v-means[j-1][c]))/count;
    assert(step<5,organ+' mean colour step at '+levels[j]+' µm/px = '+step)}}
console.log('Adrenal cortex, medullary nests and vein, pineal septa and brain sand passed in both anatomies');
