// Uterine glands, the two cervical lips and the female perineum.
// Run node build.js, then node tools/uterine.js.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib.js');
const E=engine(BUILD,0,0),at=(x,y,p=1)=>E.identify(x*1000,y*1000,p);
for(const px of [0.5,1,4]){
  assert.equal(at(4.1051,840.3022,px).part,'Endometrial gland');
  assert.equal(at(3.9817,839.865,px).part,'Spiral arteriole')
}
// Look across the fan at the narrow end of each cavity. The lumens
// used to balloon to hundreds of micrometres around the bend.
for(const plane of [0,1]){
  E.setPlane(plane);
  let width=0,count=0;
  for(let i=-600;i<=600;i++){
    const a=i/500,x=plane?-44-2.8*Math.cos(a):2.8*Math.sin(a),y=plane?846+2.8*Math.sin(a):847.75+2.8*Math.cos(a);
    if(at(x,y).part==='Gland lumen'){
      if(!width)count++;
      width+=5.6;
      assert(width<70,[plane,x,y,width])
    }else width=0
  }
  assert(count>=8,[plane,count])
}
for(const px of [1,4,16]){
  assert.equal(at(-9.04,881.63,px).part,'Mucinous columnar epithelium');
  assert.equal(at(-9.04,881.73,px).part,'Ectocervix · stratified squamous epithelium');
  assert.equal(at(-17.5,906.16,px).part,'Stratified squamous epithelium');
  assert.equal(at(-16,906,px).part,'Lumen');
  assert.equal(at(-61,915,px).organ,'Clitoris');
  assert.match(at(-55,923.5,px).part,/^Glans/);
  assert.match(at(-65,908,px).part,/^Corpus cavernosum/);
  assert.equal(at(-56,927,px).organ,'Skin')
}
// Scan along both sides of the lower canal at different depths. Every
// cleft should have its own mucinous lining on both sides and none should
// run under the squamous epithelium of the ectocervix.
for(const side of [-1,1])for(const depth of [0.75,1.5,2]){
  const parts=[];
  for(let i=0;i<=2000;i++){
    const u=i/2000,x=-8.1+side*depth-1.5*u,y=883.5-9.5*u,p=at(x,y).part;
    if(p!==parts.at(-1))parts.push(p)
  }
  let glands=0;
  for(let i=0;i<parts.length;i++)if(parts[i]==='Endocervical gland'){
    assert.equal(parts[i-1],'Mucinous columnar epithelium');
    assert.equal(parts[i+1],'Mucinous columnar epithelium');
    glands++
  }
  assert(glands>=15)
}
E.setSex(1);
assert.notEqual(at(-61,915).organ,'Clitoris');
console.log('uterine: glands, squamocolumnar junction, vagina and clitoral profile passed');
