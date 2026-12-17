// The outlet of the hepatopancreatic ampulla, coronal. Run after build.js.
const assert=require('node:assert/strict'),{engine,BUILD,rng}=require('./lib');
const E=engine(BUILD,0,0),at=(x,y,p=1)=>E.identify(x,y,p).part;
for(const p of [0.5,1,4,8,16]){
  for(let x=-42900;x<=-42300;x+=25){
    // Through the lumen between the lips, and across each lining.
    for(const d of [-1,1]){
      let y=710000;
      while(at(x,y,p)==='Lumen'&&Math.abs(y-710000)<1200)y+=d*2;
      assert.equal(at(x,y,p),'Columnar epithelium',x+', '+y);
      while(at(x,y,p)==='Columnar epithelium')y+=d*2;
      assert.equal(at(x,y,p),'Lamina propria',x+', '+y)}}
  // Follow the exposed turn at each lip, where the two walls used to
  // form a pointed spur. Every radial cut crosses one epithelial band.
  const ep=new Set(['Columnar epithelium','Surface epithelium','Goblet cell']);
  for(const [x,y,start] of [[-43157,709693,1.48],[-42882,710886,2.98]]){
    for(let i=0;i<=32;i++){
      const a=start+1.5*i/32,part=r=>at(x+r*Math.cos(a),y+r*Math.sin(a),p);
      let r=210;
      while(r>0&&part(r)==='Lumen')r--;
      const outer=r;
      while(r>0&&ep.has(part(r)))r--;
      assert.equal(part(r),'Lamina propria',[x,i,r,part(r)].join(' '));
      assert(outer-r>=22&&outer-r<=33,[x,i,r,outer].join(' '))}}
  // A venule used to end in a straight cut against the sphincter.
  for(let x=-42610;x<=-42520;x+=3)for(let y=708470;y<=708570;y+=3)
    assert.notEqual(at(x,y,p),'Submucosal venule');
  const layers=[];
  for(let y=708000;y<709510;y+=2){
    const part=at(-42500,y,p);
    if(part!==layers.at(-1))layers.push(part)}
  const i=layers.indexOf('Sphincter of Oddi');
  assert(i>0&&layers[i-1]==='Interstitial connective tissue');
  assert.deepEqual(layers.slice(-3),['Lamina propria','Columnar epithelium','Lumen'])}
let worst=0;
for(const [x,y,w] of [[-42500,708440,900],[-42200,710660,550]]){
  let last;
  for(const p of [0.5,1,2,4,8,16,32,64]){
    const random=rng(46),mean=[0,0,0],N=4000;
    for(let i=0;i<N;i++){
      const {rgb}=E.identify(x+w*(random()-0.5),y+w*(random()-0.5),p);
      for(let k=0;k<3;k++)mean[k]+=rgb[k]/N}
    if(last)for(let k=0;k<3;k++)worst=Math.max(worst,Math.abs(mean[k]-last[k]));
    last=mean}}
assert(worst<2.5,'Papilla zoom step '+worst);
console.log('papilla: passed. Both lips lined. Largest mean RGB step '+worst.toFixed(2));
