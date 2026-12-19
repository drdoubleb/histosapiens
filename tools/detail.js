// High-power labels, intact nuclear profiles and colour across viewer levels.
// Run after node build.js.
const assert=require('node:assert/strict');
const {engine,BUILD,raster,rng}=require('./lib');
const E=engine(BUILD);
const part=(x,y,px=1)=>E.identify(x,y,px).part;

for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  assert.equal(part(46038.31,477962.61),'Blood');
  assert.equal(part(46056.25,477974.5),'Circulating lymphocyte');
  assert.equal(part(7774,154976),'Capillary');
  E.setPlane(1);
  // An empty site must not inherit the last sampled nucleus, even when
  // these nuclei have been replaced with their mean stain.
  for(const px of [1,5.85]){
    assert.equal(part(-11026,111770),'Pituicyte');
    assert.equal(part(-11035,111760,px),'Pars nervosa');
    assert.equal(part(-11040,111760),'Pars nervosa');
    assert.equal(part(-11035,111760,px),'Pars nervosa')}
}
E.setPlane(0);E.setSex(0);

// The right edge of the bronchiole at Lung. Count connected dark profiles
// away from the frame. Changing the number of cells with the local radius
// used to leave a row of narrow fragments and an occasional fused mass.
const W=480,H=300,a=raster(E,-84.24275,434.549875,132,W,H);
const seen=new Uint8Array(W*H),areas=[];
for(let i=0;i<seen.length;i++)seen[i]=a[4*i]>166||a[4*i+2]<a[4*i+1];
for(let i=0;i<seen.length;i++)if(!seen[i]){
  let whole=true;const q=[i];seen[i]=1;
  for(const p of q){
    if(p<W||p>=seen.length-W||p%W===0||p%W===W-1){whole=false;continue}
    for(const k of [p-1,p+1,p-W,p+W])if(!seen[k]){seen[k]=1;q.push(k)}}
  if(whole&&q.length>=20)areas.push(q.length)}
assert.ok(areas.length>=12&&areas.every(n=>n>150&&n<700),'bronchiolar profiles in pixels: '+areas);

// Sample the same area at every power. A single bright septum on a coarse
// grid can otherwise swamp the colour change we want to measure.
for(const [x,y] of [[70,1080],[289,875],[-45,845],[45,845]]){
  const rand=rng(5),points=Array.from({length:4096},()=>[x*1000+(rand()-.5)*1200,y*1000+(rand()-.5)*1200]);
  let prev,step=0;
  for(const px of [1,2,4,8,16,32,64]){
    const m=[0,0,0];
    for(const [u,v] of points){
      const q=E.identify(u,v,px).rgb;
      for(let c=0;c<3;c++)m[c]+=q[c]/points.length}
    if(prev)step=Math.max(step,...m.map((s,c)=>Math.abs(s-prev[c])));
    prev=m}
  console.log(x,y,'largest step in one channel',step.toFixed(2));
  assert.ok(step<3,'colour step at '+x+', '+y)}
console.log('detail: labels, bronchiolar nuclei and zoom steps passed');
