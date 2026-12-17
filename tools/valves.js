// Trace a transverse line through both visible leaflets of each coronal valve,
// starting on the outflow side. Run after node build.js.
const assert=require('assert'),{engine,BUILD}=require('./lib.js');
const E=engine(BUILD,0,0);
for(const [name,x,y,dx,dy] of [
  ['Aortic',27.7,437.8,0,1],['Aortic',21.6,444.4,1,0],
  ['Pulmonary',0.8,455.1,-1,1],['Pulmonary',-8.3,451.5,0,1],
  ['Tricuspid',-13.5,455,-1,0],['Tricuspid',-21.5,454.5,1,0],
  ['Mitral',40,451,1,0],['Mitral',49.5,449,-1,0]]){
  const av=name==='Mitral'||name==='Tricuspid',order=av?['Ventricularis','Fibrosa','Spongiosa','Atrialis']:['Fibrosa','Spongiosa','Ventricularis'];
  for(const px of [0.5,4,16]){
    const labels=[],sum={},n={};
    for(let h=-620;h<=620;h++){
      const p=E.identify(x*1000+h*dx,y*1000+h*dy,px);
      if(p.organ!==name+' valve')continue;
      if(labels[labels.length-1]!==p.part)labels.push(p.part);
      sum[p.part]=(sum[p.part]||0)+p.rgb[1];n[p.part]=(n[p.part]||0)+1}
    const expected=px<3.5?['Endothelium',...order,'Endothelium']:order;
    assert.deepStrictEqual(labels,expected,name+' at '+x+' mm, '+px+' um per pixel: '+labels);
    assert(sum.Spongiosa/n.Spongiosa>sum.Fibrosa/n.Fibrosa+15,name+' pale spongiosa')}
}
// Keep exactly the same points in the mitral leaflet as the layers resolve.
const points=[],rand=require('./lib').rng(11);
for(let i=0;i<3200;i++){
  const x=40000+800*(rand()-0.5),y=450000+800*(rand()-0.5);
  if(E.identify(x,y,2).organ==='Mitral valve')points.push([x,y])}
assert(points.length>1800);
let previous;
for(const p of [256,128,64,32,16,8,4,2,1]){
  const mean=[0,0,0];
  for(const [x,y] of points){
    const {rgb}=E.identify(x,y,p);
    for(let i=0;i<3;i++)mean[i]+=rgb[i]/points.length}
  if(previous)assert(Math.hypot(...mean.map((v,i)=>v-previous[i]))<3,'mitral leaflet zoom at '+p);
  previous=mean}
console.log('valves: all eight profiles retain layer order, relative stain and surface lining');
