// Three neighbouring submucosal profiles, sampled on the built slide.
// Positions in µm. Check the sections of the wall as well as each centre.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib');
const E=engine(),at=(x,y,p)=>E.identify(x,y,p);
const names=['Submucosal arteriole','Submucosal venule','Submucosal lymphatic'];
const groups=[
  [0,'Stomach',53635,573527,[[53662,573506],[53606,573526],[53652,573562]]],
  [0,'Jejunum',28735,717365,[[28706,717352],[28748,717390],[28758,717335]]],
  [0,'Ascending colon',-115033,725752,[[-115061,725738],[-115006,725746],[-115042,725788]]],
  [1,'Transverse colon',-74550,673987,[[-74549,673952],[-74531,674011],[-74589,673994]]]
];
for(const [plane,organ,x,y,points] of groups){
  E.setPlane(plane);
  for(const sex of [0,1]){
    E.setSex(sex);
    points.forEach(([u,v],i)=>{
      for(const p of [0.25,1,4,16,27.9,28.1,40]){
        const q=at(u,v,p);
        assert.equal(q.organ,organ);
        assert.equal(q.part,p<=28?names[i]:'Submucosa')}
      // A sliver of connective tissue must separate all three profiles.
      const radii=[];
      for(let j=0;j<16;j++){
        const a=j*Math.PI/8,c=Math.cos(a),s=Math.sin(a);
        let r=2;
        while(r<46&&at(u+r*c,v+r*s,1).part===names[i])r++;
        assert.ok(r>=5&&r<46,names[i]+' radius '+r);
        assert.equal(at(u+r*c,v+r*s,1).part,'Submucosa');
        radii.push(r)}
      const ratio=Math.min(...radii)/Math.max(...radii);
      if(i===0)assert.ok(ratio>0.84,'round arteriole');
      if(i===2)assert.ok(ratio<0.48,'flattened lymphatic')})}
  // Count red-cell coloured pixels and dark nuclear profiles by compartment.
  const red=[0,0,0],blue=[0,0,0],clear=[0,0,0],total=[0,0,0],rand=rng(227);
  for(let j=0;j<3200;j++){
    const q=at(x+144*(rand()-0.5),y+144*(rand()-0.5),0.4),i=names.indexOf(q.part);
    if(i<0)continue;
    const [r,g,b]=q.rgb;
    total[i]++;
    if(r>b+45&&g<116)red[i]++;
    if(b>r+12&&r<133)blue[i]++;
    if(g>218)clear[i]++}
  assert.ok(blue.every(n=>n>0),organ+' lining');
  assert.ok(red[0]>0&&red[1]>0&&red[2]===0,organ+' red cells');
  assert.ok(clear[2]>0.5*total[2],organ+' lymphatic lumen');
  assert.ok(clear[0]/total[0]<clear[1]/total[1],organ+' muscular wall');
}
console.log('microvessels: separate arterioles, venules and lymphatics, stain and zoom passed in both anatomies');
