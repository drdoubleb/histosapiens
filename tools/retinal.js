// Follow both central retinal vessels in the sagittal section after build.js.
const assert=require('node:assert/strict'),{engine,BUILD,rng}=require('./lib');
const E=engine(BUILD,1,0),at=(x,y,p=1)=>E.identify(x*1000,y*1000,p);
const artery='Central retinal artery',vein='Central retinal vein';
const upper=[[-48.57,118.69],[-49,118.16],[-49.475,117.756],[-50.03,117.495],[-50.64,117.269],
  [-51.15,117.185],[-52.4,117.35],[-55,117.71],[-56.3,117.846],[-57.64,117.877],[-59.59,117.882],[-61.8,117.885]];
const lower=[[-49.28,118.89],[-49.684,118.382],[-50.12,117.984],[-50.644,117.701],[-51.24,117.582],
  [-51.8,117.55],[-52.95,117.687],[-54.795,117.925],[-56.67,118.073],[-58.57,118.138],[-60.31,118.119],[-61.8,118.115]];
// Each profile turns at the cup. One branch follows the nerve fibre
// layer, the other leaves the section near the disc.
const rim=[[-61.86,0.15],[-61.93,0.24],[-61.986,0.34],[-62.09,0.44],[-62.23,0.6],[-62.3,0.76],
  [-62.34,1],[-62.33,1.24],[-62.328,1.40],[-62.375,1.72],[-62.432,2.04],[-62.48,2.28]];
const side=[[-61.86,0.15],[-61.86,0.24],[-61.90,0.37],[-61.986,0.49]];
function walk(points,name,p){
  for(let j=1;j<points.length;j++){
    const [x,y]=points[j-1],[u,v]=points[j],N=Math.ceil(Math.hypot(u-x,v-y)*80);
    for(let i=0;i<=N;i++){
      const a=x+(u-x)*i/N,b=y+(v-y)*i/N,q=at(a,b,p);
      assert(q.organ===name&&q.part==='Blood',name+' at '+a+', '+b+' mm met '+q.organ+' / '+q.part)}}}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const p of [0.5,1,4,16,65,260]){
    for(const d of [-1,1]){
      const turn=P=>P.map(([x,y])=>[x,118+d*y]),name=d<0?artery:vein;
      walk((d<0?upper:lower).concat(turn(rim)),name,p);
      walk(turn(side),name,p);
      // The vessels on the retina remain superficial, separate from the choroid.
      assert.equal(at(-62.44,118+d*1.72,p).part,'Vitreous body');
      assert.equal(at(-62.313,118+d*1.72,p).organ,'Eye · retina');
      assert.equal(at(-62.04,118+d*1.72,p).organ,'Eye · choroid')}}
  const widths=[];
  for(const name of [artery,vein]){
    const wall=[];let lumen=0;
    for(let j=-220;j<=220;j++){
      const q=at(-61.55,118+j/1000);
      if(q.organ!==name)continue;
      if(wall.at(-1)!==q.part)wall.push(q.part);
      if(q.part==='Blood')lumen++}
    const half=name===artery?['Adventitia','Tunica media','Endothelium']:['Adventitia','Endothelium'];
    assert.deepEqual(wall,[...half,'Blood',...half.reverse()]);
    widths.push(lumen)}
  assert(widths[0]>=90&&widths[1]>widths[0])}
let worst=0;
for(const [x,y,w,h] of [[-60,117.88,0.7,0.1],[-60,118.12,0.7,0.12],[-61.7,118,0.5,0.5],[-62.04,117.6,0.42,0.42]]){
  let last;
  for(const p of [0.5,1,2,4,8,16,32,64]){
    const random=rng(46),mean=[0,0,0],N=5000;
    for(let i=0;i<N;i++){
      const {rgb}=at(x+w*(random()-0.5),y+h*(random()-0.5),p);
      for(let k=0;k<3;k++)mean[k]+=rgb[k]/N}
    if(last)for(let k=0;k<3;k++)worst=Math.max(worst,Math.abs(mean[k]-last[k]));
    last=mean}}
assert(worst<3,'Retinal vessels zoom step '+worst);
console.log('retinal vessels: both sexes, continuous lumens and distinct walls. Largest mean RGB step '+worst.toFixed(2));
