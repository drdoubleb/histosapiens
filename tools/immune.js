// Test the cells and their enclosing compartments on each side of the
// handover to the unresolved field. Units here are micrometres.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib');
const E=engine(),at=(x,y,p)=>E.identify(x,y,p);
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,part,compartment] of [
    [151687.7,399479.6,'Sinus histiocyte','Medullary sinus'],
    [151927,399238,'Plasma cell','Medullary cord'],
    [-80183.5,620020.8,'Probable Kupffer cell','Hepatic sinusoid'],
    [130116,628030,'Central arteriole','Central arteriole'],
    [130059,627970,'Periarteriolar lymphoid sheath','Periarteriolar lymphoid sheath'],
    [130420,628000,'Splenic cord','Splenic cord'],
    [130534,627955,'Splenic sinus','Splenic sinus']]){
    for(const p of [0.25,0.5,1,2])assert.equal(at(x,y,p).part,part);
    assert.equal(at(x,y,4).part,compartment);
    for(const p of [1,4,16]){
      const a=new Uint8ClampedArray(4*40*40),b=new Uint8ClampedArray(a.length);
      E.renderTile(x-20*p,y-20*p,p,40,a);
      at(151918,399416,0.5);
      E.renderTile(x-11*p,y-13*p,p,40,b);
      for(let j=0;j<33;j++)assert.ok(b.subarray(j*160,j*160+124).every((v,i)=>v===a[(j+7)*160+36+i]),part+' shifted tile')}
  }
}
// Sinuses should be visibly richer in erythrocytes than the intervening cords.
const rnd=rng(7),count=[0,0],red=[0,0],total=[0,0,0,0,0],powers=[1,2,4,8,16];
for(let i=0;i<6000;i++){
  const x=130420+270*(rnd()-0.5),y=628000+270*(rnd()-0.5);
  for(let j=0;j<powers.length;j++){
    const {part,rgb}=at(x,y,powers[j]);total[j]+=rgb[1]/6000;
    if(j===0){
      const k=part==='Red pulp macrophage'?0:part==='Splenic sinus endothelium'?1:['Splenic cord','Splenic sinus'].indexOf(part);assert.ok(k>=0,part);
      count[k]++;if(rgb[0]>rgb[2]+45&&rgb[1]<125)red[k]++}}}
assert.ok(Math.min(...count)>1000);
assert.ok(red[1]/count[1]>1.7*red[0]/count[0]);
assert.ok(Math.max(...total)-Math.min(...total)<5,total);
console.log('immune: sinus and cord cells, hepatic lining, splenic arterioles, red pulp contrast, colour and shifted tiles passed');
