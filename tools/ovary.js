// The female coronal section. Run after node build.js.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const at=(x,y,p=1)=>E.identify(x*1000,y*1000,p);
for(const side of [-1,1]){
  const cx=side>0?42:40,cy=side>0?844:846;
  const part=(x,y,p)=>at(side*(cx+x),cy+y,p).part;
  // Follow the oocyte through its cumulus to the follicular wall.
  for(const p of [0.5,1,4,12,24,65]){
    for(const [r,name] of [[0,'Oocyte'],[67,'Zona pellucida'],[79,'Corona radiata'],[110,'Cumulus oophorus'],
      [310,'Membrana granulosa'],[390,'Theca interna'],[490,'Theca externa']])
      assert.equal(part(-1.77+r/1000,0.92,p),name);
    assert.equal(part(-3.6,0.2,p),'Antrum (follicular fluid)');
    assert.equal(part(3.4,-0.5,p),'Central coagulum');
    assert.equal(part(0.3,3.7,p),'Corpus albicans')}
  // A folded luteal wall carries smaller cells on either side of vessels.
  const cells=new Set();
  for(let i=0;i<64;i++)for(let j=0;j<64;j++){
    const a=part(1.1+i*0.073,-2.8+j*0.073,0.5);
    cells.add(a)}
  for(const a of ['Granulosa lutein cells','Theca lutein cells','Capillary','Septal vessel','Vascular septum'])
    assert(cells.has(a),side+' '+a);
  // Both ligaments dip behind the ureter on the way to the medial pole.
  const path=[[21.1,824.45],[24.2,827.82],[26.65,833.55],[29.5,840.3],[34.6,846.05]],seen=[];
  for(let i=1;i<path.length;i++){
    const [x,y]=path[i-1],[u,v]=path[i];
    for(let k=0;k<32;k++){
      const q=at(side*(x+(u-x)*k/32),y+(v-y)*k/32,8);
      if(q.organ!==seen.at(-1))seen.push(q.organ)}}
  assert.deepEqual(seen,['Uterus','Ovarian ligament','Ureter','Ovary']);
  // Look for both epithelial cell types in each ampulla, away from the fimbriae.
  const lining=new Set();
  for(let i=0;i<=60;i++)for(let j=0;j<=55;j++)lining.add(at(side*(37.2+i*0.015),823.6+j*0.015).part);
  for(const a of ['Ciliated columnar epithelium','Cilia','Secretory cell','Lamina propria'])assert(lining.has(a),side+' '+a)
}
// Three stages of follicular growth side by side in the left cortex.
for(const [x,y,r,label] of [[33.975,842.936,14,'Primordial follicle'],[33.991,843.201,29,'Primary follicle'],[33.888,843.081,50,'Preantral follicle']]){
  assert.equal(at(x,y).part,'Oocyte');
  for(let i=0;i<24;i++){
    const a=i*Math.PI/12;
    assert.equal(at(x+r*Math.cos(a)/1000,y+r*Math.sin(a)/1000).part,label)}}
for(const [y,label] of [[837.627,'Surface epithelium'],[837.66,'Tunica albuginea'],[837.75,'Cortical stroma']])
  assert.equal(at(40.75,y).part,label);
// The septal channel should contain both visible red cells and clear spaces.
let blood=0,clear=0;
for(let i=0;i<100;i++)for(let j=0;j<20;j++){
  const q=at(47.07+i*0.001,842.51+j*0.003,0.5);
  if(q.part!=='Septal vessel')continue;
  if(q.rgb[1]<150)blood++;
  if(q.rgb[1]>210)clear++}
assert(blood>5&&clear>5,'Expected blood and clear spaces in a luteal septum');
E.setSex(1);
for(const side of [-1,1])for(const [x,y] of [[26.65,833.55],[41,844],[37.65,824.1]])
  assert(!/Ovarian ligament|Ovary|Fallopian tube/.test(at(side*x,y).organ));
console.log('ovary: both ligaments, follicular stages, luteal cells, ampullary epithelium and sex selection passed');
