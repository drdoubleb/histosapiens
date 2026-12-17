// Normal marrow. Run node tools/maturation.js after node build.js.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib');
const E=engine(BUILD),at=(x,y,px)=>E.identify(x,y,px);
// One small coronal field, including the bodies of the cells, not just their nuclei.
const cells=[
  [143132.690,409377.957,'Early erythroid precursor'],
  [143132.075,409371.120,'Erythroid precursor'],
  [143141.523,409378.644,'Late erythroid precursor'],
  [143141.005,409387.198,'Myeloid precursor'],
  [143132.666,409394.392,'Granulocyte · indented nucleus'],
  [143141.032,409395.196,'Granulocyte · band form'],
  [143132.097,409403.071,'Segmented granulocyte']];
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,part] of cells){
    for(const px of [0.125,0.5,1])assert.equal(at(x,y,px).part,part);
    for(const px of [4,16])assert.equal(at(x,y,px).part,'Haematopoietic marrow')}}
E.setSex(0);

// Nuclear area and staining from the rendered section. The small disc
// around each cell excludes neighbouring profiles with the same label.
const N=72,px=0.125;
function profile([x,y,label]){
  const mask=new Uint8Array(N*N);
  let nucleus=0,dark=0,rim=0,light=0;
  for(let j=0;j<N;j++)for(let i=0;i<N;i++){
    const u=(i-N/2)*px,v=(j-N/2)*px;
    if(u*u+v*v>4.3*4.3)continue;
    const q=at(x+u,y+v,px);
    if(q.part!==label)continue;
    if(q.rgb[0]<145){mask[i+j*N]=1;nucleus++;dark+=q.rgb[0]}
    else{rim++;light+=q.rgb[0]}}
  return {mask,area:nucleus*px*px,dark:dark/nucleus,light:light/rim}}
const [early,mid,late,round,indented,band,segmented]=cells.map(profile);
assert.ok(late.area<0.7*early.area&&late.area<0.7*mid.area);
assert.ok(early.dark>mid.dark&&mid.dark>late.dark);
assert.ok(early.light<mid.light&&mid.light<late.light);

// A narrow chromatin bridge links the lobes. Eroding by 0.375 µm
// should separate them, but leave the wider band in one piece.
function components(mask,r){
  const keep=mask.slice();
  for(let k=0;k<mask.length;k++)if(mask[k])
    for(let i=-r;i<=r;i++)for(let j=-r;j<=r;j++)
      if(i*i+j*j<=r*r&&!mask[k+i+j*N])keep[k]=0;
  let count=0;
  for(let k=0;k<keep.length;k++)if(keep[k]){
    const q=[k];keep[k]=0;
    for(const p of q)for(const n of [p-1,p+1,p-N,p+N])if(keep[n]){keep[n]=0;q.push(n)}
    if(q.length*px*px>1)count++}
  return count}
assert.equal(components(segmented.mask,0),1);
assert.equal(components(segmented.mask,3),3);
for(const p of [round,indented,band])assert.equal(components(p.mask,3),1);
assert.ok(round.dark>band.dark&&round.dark>segmented.dark);
console.log('Marrow maturation passed in both anatomies. Erythroid nuclear area (µm²)',early.area.toFixed(1),'to',late.area.toFixed(1));
