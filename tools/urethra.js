// Male sagittal section. The bladder neck and gland openings are checked in
// urinary.js. Continue down the lumen, through the bulb and out of the meatus.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib.js');
const E=engine(BUILD,1,1),at=(x,y,px=1)=>E.identify(x*1000,y*1000,px);
const path=[[-44.5,900],[-48,906],[-49.6,910.5],[-50.4,914.5],[-51.5,916],
  [-52.5,916.5],[-53.7,916],[-55.5,914.8],[-59,912.3],[-62,909.5],
  [-63,908],[-64,907],[-65.4,908],[-67.1,910],[-70.2,913],[-73.1,916],
  [-76.7,920],[-80.3,926],[-84.6,935],[-87.5,943],[-89.3,950],[-90.4,960],
  [-90.6,965],[-91.2,968],[-93.7,975],[-94.5,979],[-94.75,997],[-94.75,998.2]];
const seen=[];
for(let j=1;j<path.length;j++){
  const [x,y]=path[j-1],[a,b]=path[j],n=Math.ceil(100*Math.hypot(a-x,b-y));
  for(let i=0;i<=n;i++){
    const X=x+(a-x)*i/n,Y=y+(b-y)*i/n,q=at(X,Y);
    assert.equal(q.part,'Lumen','interrupted lumen at '+X+', '+Y);
    if(q.organ!==seen.at(-1))seen.push(q.organ)}}
assert.deepEqual(seen,['Prostatic urethra','Membranous urethra','Spongy urethra','Penile urethra']);

// On both walls the umbrella cells stop beyond the prostate. Check both
// sides of the overlap between the separate sections of bulb and shaft.
const col='Pseudostratified columnar epithelium',sq='Stratified squamous epithelium';
for(const px of [1,4,16]){
  for(const [y,x1,x2,part] of [[904,-47.668,-46.125,'Umbrella cell'],
      [910,-50.115,-48.8,col],[910,-62.26,-60.744,col],
      [912.2,-70.05,-68.72,col],[912.8,-70.66,-69.34,col],
      [935,-85.08,-84.16,col],[976,-94.66,-93.28,sq],
      [997,-95.5,-94,sq],[998,-95.5,-94,sq]]){
    for(const x of [x1,x2])assert.equal(at(x,y,px).part,part,'lining at '+x+', '+y)}
  // The glans used to close across the lumen with dartos and skin.
  for(const x of [-95,-94.75,-94.5]){
    let glass=false;
    for(let i=0;i<=400;i++){
      const y=995+i/100,q=at(x,y,px);
      if(q.organ==='Glass')glass=true;
      else assert.ok(!glass&&q.part==='Lumen','obstruction at '+x+', '+y)}
    assert.ok(glass,'did not reach glass at '+x)}}
console.log('urethra: continuous male lumen, columnar and squamous transitions, both lips and external opening passed');
