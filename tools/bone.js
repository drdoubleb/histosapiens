// Compact bone, both sides. Run node tools/bone.js after node build.js.
const assert=require('node:assert/strict'),{engine,BUILD,rng}=require('./lib');
const E=engine(BUILD),at=(x,y,px=0.5)=>E.identify(x,y,px);
// Trace the connected canal from a point inside it. Its long axis should
// follow the shaft, with the opposite lean on the opposite side. The rib
// is cut across and the canal there should be nearly round.
const fields=[
  ['Humerus',0.042,197030,491996,-197054,491936],
  ['Radius',0.25,244252,699888,-244420,699984],
  ['Ulna',0.25,232539,699996,-232731,699900],
  ['Femur',-0.13,132092,1050199,-133896,1049924],
  ['Tibia',-0.022,86819,1474996,-87083,1475176],
  ['Fibula',-0.058,127024,1474996,-127180,1474972],
  ['Rib',0,142068,410063,-142193,410032]];
function profile(name,x,y,lean){
  const open=[[0,0]],seen=new Set();
  let n=0,sx=0,sy=0,xx=0,xy=0,yy=0;
  for(const [dx,dy] of open){
    const key=dx+dy*1024;
    if(seen.has(key))continue;
    seen.add(key);
    const q=at(x+dx,y+dy,1);
    if(q.part!=='Haversian canal')continue;
    assert.equal(q.organ,name);
    assert.ok(Math.abs(dx)<200&&Math.abs(dy)<400,name+' runaway canal');
    n++;sx+=dx;sy+=dy;xx+=dx*dx;xy+=dx*dy;yy+=dy*dy;
    open.push([dx+4,dy],[dx-4,dy],[dx,dy+4],[dx,dy-4])}
  assert.ok(n>60,name+' canal absent or too small at '+x+', '+y);
  const u=xx-sx*sx/n,v=yy-sy*sy/n,c=xy-sx*sy/n;
  const slope=c/v,aspect=Math.sqrt(v/(u-c*c/v)),where=name+' at '+x+', '+y;
  assert.ok(Math.abs(slope-lean)<0.035,where+' lean '+slope);
  assert.ok(name==='Rib'?Math.abs(aspect-1)<0.1:aspect>4.8&&aspect<6.2,where+' aspect '+aspect)}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [name,lean,x,y,a,b] of fields){profile(name,x,y,lean);profile(name,a,b,-lean)}
  for(const [x,part] of [[136500,'Periosteum'],[136436,'Cortical bone'],[131491,'Osteocyte'],
    [131464,'Bone lining cells'],[131355,'Fatty marrow']])assert.equal(at(x,1050000).part,part);
  assert.equal(at(131491,1050000,4).part,'Cortical bone')}
E.setSex(0);

// The canal contains a vessel. Erythrocytes stay within a smaller lumen
// and flattened purple profiles occur along its wall.
let red=0,lining=0,outer=0;
for(let j=-54;j<=54;j++)for(let i=-54;i<=54;i++){
  const [r,g,b]=at(142068+i/2,410063+j/2).rgb,d=Math.hypot(i,j)*0.5;
  if(r-b>58&&g<180&&d<25){red++;if(d>16)outer++}
  if(d>14&&d<19&&b>r+15)lining++}
assert.ok(red>250&&outer===0,'red cells outside the vessel or absent '+[red,outer]);
assert.ok(lining>60,'no endothelial nuclei at vessel wall');

// Mean colour through loss of individual cells and then of canals.
let max=0;
for(const [x,y,w,h] of [[133950,1050000,3500,4400],[142180,410000,650,2500]]){
  const rnd=rng(744),points=Array.from({length:6000},()=>[x+w*(rnd()-0.5),y+h*(rnd()-0.5)]);
  let last;
  for(const px of [0.5,1,2,4,8,16,32,64]){
    const mean=[0,0,0];
    for(const [u,v] of points){const q=at(u,v,px);for(let i=0;i<3;i++)mean[i]+=q.rgb[i]/points.length}
    if(last)for(let i=0;i<3;i++)max=Math.max(max,Math.abs(mean[i]-last[i]));
    last=mean}}
assert.ok(max<3,'largest cortical colour step '+max);
console.log('Shaft and rib osteons, vascular canal and bone surfaces passed. Largest colour step',max.toFixed(2));
