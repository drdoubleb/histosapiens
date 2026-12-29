// Septal profiles, the two banks of the heel septa and the skin/fat/fascial
// interfaces. Run after node build.js. Coordinates in micrometres.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib'),{API,ev}=require('./debug');
const E=engine();
function pair(x,y,scale,org){
  for(const [dx,dy,rx,ry,name] of [[0,-17,17,17,'Arteriole'],[-7,20,22,11,'Venule']]){
    for(const px of [0.5,1,4,8]){
      for(let i=0;i<32;i++){
        const a=Math.PI*i/16;
        for(const z of [0.92,1.12]){
          const q=E.identify(x+scale*(dx+z*rx*Math.cos(a)),y+scale*(dy+z*ry*Math.sin(a)),px);
          assert.equal(q.organ,org);
          assert.equal(q.part,z<1?name:'Fibrous septum',name+' at '+x+', '+y+' px '+px)}}
      const [r,g,b]=E.identify(x+dx*scale,y+dy*scale,px).rgb;
      if(px===4)assert(r>b&&r>g+40,name+' lumen')}
    assert.equal(E.identify(x+dx*scale,y+dy*scale,22*scale).part,'Fibrous septum')}
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  pair(-148304,598176,1,'Subcutis');
  pair(94685,1745875,2,'Heel fat pad');
  for(const px of [0.5,1,3.99,4,15.99,16,24,29.99,30,44,64]){
    const at=(x,y)=>E.identify(x,y,px);
    if(px<=24){
      for(let i=0;i<32;i++){
        const t=Math.PI*i/16;
        for(const [r,name] of [[46,'Cutaneous nerve'],[54,'Perineurium'],[64,'Fibrous septum']])
          assert.equal(at(94698+r*Math.cos(t),1746000+r*Math.sin(t)/1.12).part,name)}}
    if(px>=44)assert.equal(at(94698,1746000).part,'Fibrous septum');
    assert.equal(at(168500,1060000).organ,'Subcutis');
    assert.equal(at(168960,1060000).organ,'Skin');
    for(const side of [1,-1]){
      const parts=[];
      for(let y=1745200;y<1750200;y+=20){
        const q=at(side*95200,y);
        if(q.organ==='Skin')break;
        assert.equal(q.organ,'Heel fat pad');
        if(q.part!=='Fibrous septum'&&parts.at(-1)!==q.part)parts.push(q.part)}
      assert.deepEqual(parts,['Deep fat chambers','Fibrous layer','Superficial fat chambers'])}}
  E.setPlane(1);
  pair(-89880,594768,1,'Subcutis');
  for(const px of [1,4,16,29.99,30]){
    const line=[];
    for(let x=-88400;x<-87500;x+=4){
      const q=E.identify(x,597500,px);if(q.organ!==line.at(-1))line.push(q.organ)}
    assert.deepEqual(line,['Subcutis','Rectus sheath','Rectus abdominis'])}
}
// Check which cell won the patch, even where a rounded corner leaves empty
// space. At the cutover to ordinary fat the two cell calculations must agree.
API.setPlane(0);ev('plane()');
const rand=rng(784),test=ev(`(x,y)=>{
  const q=heelChamber(x,y,-sdf(S.body,x/1000,y/1000)*1000),own=heelOwn;
  if(q<=0||q>=180)return 0;
  fatBank(x,y,own,q,true);
  if(!flN||heelChamber(fcX,fcY,-sdf(S.body,fcX/1000,fcY/1000)*1000)<=7||heelOwn!==own)return -1;
  if(q<160)return 1;
  const i=fcI,j=fcJ,d=fcD;fatSeed(x,y);
  return i===fcI&&j===fcJ&&abs(mn(d,8)-mn(fcD,8))<0.01?2:-2
}`);
let count=0,overlap=0;
for(let i=0;i<15000;i++){
  const x=(i%2?1:-1)*(84500+21000*rand()),y=1740000+9500*rand(),k=test(x,y);
  assert(k>=0,'Chamber mismatch '+k+' at '+x+', '+y);
  if(k===1)count++;
  if(k===2)overlap++}
assert(count>1500&&overlap>150);
console.log('Subcutaneous septal vessels and heel nerve in both sexes, '+count+' heel cell samples, '+overlap+' at handoff.')
