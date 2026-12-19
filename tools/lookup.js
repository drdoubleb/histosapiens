// Compare point lookup in the built viewer with a full scan in the source
// engine. Include exact 32 mm strip boundaries and the 1 mm identify margin.
// Run after node build.js. Add --time to time a fixed set of point probes
// against the reference from node tools/ref.js.
const assert=require('node:assert/strict');
const {engine,BUILD,REF,BOX,PLANES,rng}=require('./lib');
const {API:full,ev}=require('./debug');
const current=engine(BUILD),rand=rng(7);
let count=0;
for(const [pl,[x0,y0,x1,y1]] of BOX.entries()){
  current.setPlane(pl);full.setPlane(pl);
  ev('const P=plane(),normal=P.ORG.filter(o=>!o.path); P.normalIndex.strips={get:()=>normal}');
  for(const sx of [0,1]){
    current.setSex(sx);full.setSex(sx);
    for(let i=0;i<10000;i++){
      const x=(x0+rand()*(x1-x0))*1000,y=(y0+rand()*(y1-y0))*1000;
      const v=i%2?Math.round(y/32000)*32000+1000*(i%3-1):y,px=2**(rand()*10-1);
      assert.deepEqual(current.identify(x,v,px),full.identify(x,v,px),[pl,sx,x,v,px].join(', '));count++}
  }
}
console.log('lookup: '+count+' point probes agree with the full list');

if(process.argv.includes('--time')){
  const a=engine(REF),b=engine(BUILD),random=rng(3);
  for(const [pl,[x0,y0,x1,y1]] of BOX.entries()){
    const points=Array.from({length:30000},()=>[(x0+random()*(x1-x0))*1000,(y0+random()*(y1-y0))*1000]);
    const time=E=>{
      const start=process.cpuUsage();
      for(const [x,y] of points)E.identify(x,y,1);
      const {user,system}=process.cpuUsage(start);
      return (user+system)/points.length};
    for(const E of [a,b]){E.setPlane(pl);time(E)}
    const runs=[[],[]];
    for(let i=0;i<4;i++)for(const k of i%2?[1,0]:[0,1])runs[k].push(time(k?b:a));
    const median=r=>{r.sort((u,v)=>u-v);return ((r[1]+r[2])/2).toFixed(2)};
    console.log(PLANES[pl],runs.map(median).join(' -> '),'µs per point')}
}
