// Compare the same cancellous fields and shell in both anatomies.
// The fractions describe this section only. They are not DXA values.
const {engine}=require('../lib.js'),assert=require('node:assert/strict');
const E=engine(),at=(x,y,px=0.25)=>E.identify(x,y,px);
const ids=['osteoporosis','','osteopetrosis'];
for(const id of ids.filter(Boolean)){
  E.setPathology(id);
  // A whole-slide request can precede the first fine tile.
  for(const px of [2048,1024,512])assert(at(114000,926000,px).rgb.every(Number.isFinite))
}
function boneFraction(x,y){
  let bone=0,n=0;
  for(let i=-3500;i<3500;i+=70)for(let j=-3300;j<3300;j+=67){
    const {part}=at(x+i,y+j,1);
    if(/trabecula|calcified cartilage|Osteocyte/i.test(part))bone++;
    n++
  }
  return bone/n
}
function compare(x,y){
  const [sparse,normal,dense]=ids.map(id=>{E.setPathology(id);return boneFraction(x,y)});
  assert(normal>0.12&&normal<0.35&&sparse<0.7*normal&&dense>1.8*normal&&dense<0.86,
    [x,y,sparse,normal,dense].join(', '))
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  const spared=()=>[at(98700,885100),at(125600,901400),at(128460,915180),at(81000,1264900)];
  E.setPathology('');
  const native=spared();
  assert.equal(native[0].part,'Articular cartilage');
  assert.equal(native[2].part,'Joint cavity');
  compare(114000,926000);compare(-114000,926000);
  const cortex=ids.map(id=>{
    E.setPathology(id);
    assert.deepEqual(spared(),native);
    let width=0;
    for(let x=128000;x<131500;x+=10)if(/cortex|Cortical bone|Haversian canal/.test(at(x,919000,1).part))width+=10;
    return width
  });
  assert(cortex[0]<0.65*cortex[1]&&cortex[1]<cortex[2],cortex.join(', '));
  for(const px of [0.25,1,4,16]){
    const bridge=ids.map(id=>{E.setPathology(id);return at(113900,926600,px).part});
    assert.deepEqual(bridge,['Osteoporosis · expanded marrow space','Trabecular bone','Osteopetrosis · thick trabecula']);
    assert.equal(at(98845,1207000,px).part,'Osteopetrosis · calcified cartilage')
  }
  const [r,,b]=at(98845,1207000).rgb;
  assert(b>r,'basophilic calcified cartilage');
  // Multiple nuclear profiles within a single osteoclast.
  let nuclei=0,cytoplasm=0;
  for(let x=98565;x<98615;x+=0.5)for(let y=1230489;y<1230539;y+=0.5){
    const p=at(x,y);
    if(p.part!=='Osteopetrosis · osteoclast')continue;
    if(p.rgb[2]>p.rgb[0]+20)nuclei++;
    if(p.rgb[0]>p.rgb[2]+20)cytoplasm++
  }
  assert(nuclei>240&&cytoplasm>1100,[nuclei,cytoplasm].join(', '));
  E.setPlane(1);E.setPathology('');
  const disc=at(21000,663000);
  assert(!/vertebral body/.test(disc.organ),disc.organ);
  compare(21000,683000);
  for(const id of ids){
    E.setPathology(id);
    assert.deepEqual(at(21000,663000),disc);
    assert.equal(at(21000,683000).organ,'L3 vertebral body')
  }
  E.setPathology('');E.setPlane(0);assert.deepEqual(spared(),native)
}
console.log('Matched hip and lumbar bone, trabecular loss and thickening, cortical width, osteoclasts and spared joints passed.')
