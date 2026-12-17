// Run after node build.js. Read the slide in both anatomies, including the
// open ends of the papillary ducts and a section through a vascular pole.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib.js'),E=engine();
const at=(x,y,px=0.5)=>E.identify(x*1000,y*1000,px);
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,name] of [
    [-100.272,752.184,'Afferent arteriole'],[-100.264,752.151,'Efferent arteriole'],
    [-100.263,752.177,'Juxtaglomerular cells'],[-100.261,752.169,'Extraglomerular mesangium'],
    [-100.241,752.173,'Macula densa'],[-100.229,752.175,'Distal tubule']]){
    for(const px of [0.5,1,2])assert.equal(at(x,y,px).part,name)}
  // The open loops should be paler than the tissue between them.
  let lumen=0,solid=0,lg=0,sg=0;
  for(let y=752075;y<752215;y+=2)for(let x=-100447;x<-100307;x+=2){
    const {part,rgb}=E.identify(x,y,0.5);
    if(part==='Glomerular capillary'){lumen++;lg+=rgb[1]}
    if(part==='Mesangium'){solid++;sg+=rgb[1]}}
  assert.ok(lumen>420&&solid>100&&lg/lumen>sg/solid+40,'vascular loops and mesangium');
  for(const [x,y,side] of [[-74.63,751.43,-1],[75.62,739.51,1]]){
    // A trace along the duct should pass into the pelvis without a tissue plug.
    for(const px of [1,4,16]){
      const parts=[];
      for(let d=-0.1;d<1.5;d+=0.002){
        const part=at(x-side*d,y-0.12*d,px).part;
        if(part!==parts.at(-1))parts.push(part)}
      assert.deepEqual(parts,['Papillary duct','Minor calyx','Renal pelvis'])}
    const layers=[];
    for(let d=0;d<5;d+=0.005){
      const part=at(x+side*1.8,y+d,16).part;
      if(part!==layers.at(-1))layers.push(part)}
    assert.equal(layers.indexOf('Minor calyx'),layers.indexOf('Papillary epithelium')+1);
    assert.ok(layers.includes('Renal papilla')&&layers.includes('Urothelium')&&layers.includes('Calyceal wall'))}
}
// Same fixed points across zooms. Include nearby tissues in the field mean.
const rand=rng(3),scales=[0.5,1,2,4,8,15.99,16,32],means=scales.map(()=>0);
for(let i=0;i<12000;i++){
  const x=84.2+rand()*1.6,y=749.2+rand()*1.6;
  scales.forEach((p,k)=>means[k]+=at(x,y,p).rgb[1]/12000)}
console.log('Medulla, mean green at',scales.join(', '),'um/px',means.map(v=>v.toFixed(1)).join(', '));
for(let i=1;i<means.length;i++)assert.ok(Math.abs(means[i]-means[i-1])<4,'medulla changed tone at '+scales[i]);
console.log('Glomerular profiles, vascular pole and papillary drainage passed in both anatomies');
