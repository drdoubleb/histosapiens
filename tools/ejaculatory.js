// Follow the two tributaries separately in the male sagittal slide.
// Run node build.js, then node tools/ejaculatory.js.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib.js'),E=engine(BUILD,1,1);
const at=(x,y,px=1)=>E.identify(x*1000,y*1000,px);
const vas='Ampulla of ductus deferens',sv='Seminal vesicle',branch='Duct of seminal vesicle',
  duct='Ejaculatory duct',ur='Prostatic urethra',epi='Pseudostratified columnar epithelium';
const common=[[-32.5,890.7],[-35.62,892.04],[-38.8,893.93],[-40.08,894.39],[-41.56,894.51]];
function trace(points,expected){
  const path=points.concat(common);
  for(const px of [1,4,16,25,64]){
    const organs=[];
    for(let i=1;i<path.length;i++){
      const [a,b]=path[i-1],[c,d]=path[i],n=Math.ceil(100*Math.hypot(c-a,d-b));
      for(let k=0;k<=n;k++){
        const x=a+(c-a)*k/n,y=b+(d-b)*k/n,q=at(x,y,px);
        // The vesicle averages its secretion and folds into one colour above 60 µm/px.
        const lumen=q.organ===sv?(px>60?'Mucosal folds':'Secretion in the lumen'):'Lumen';
        assert.equal(q.part,lumen,[x,y,px,q.organ,q.part].join(' '));
        if(q.organ!==organs.at(-1))organs.push(q.organ)}}
    assert.deepEqual(organs,expected)}}
trace([[-30.68,884.37],[-30.97,885.16],[-31.18,886.42],[-31.02,888.23],[-31.22,889.72]],[vas,duct,ur]);
trace([[-26.66,887.26],[-27.38,888.49],[-28.65,889.49],[-30.12,889.81],[-31.16,889.79]],[sv,branch,duct,ur]);

// Three layers of muscle in the vas. Inside the prostate only a thin wall
// separates the lining from the stroma. Check both lips of the ostium.
for(const [x,y,organ,part] of [
  [-30.67,882.91,ur,'Adventitia'],[-31.609,886.52,vas,epi],
  [-31.816,886.52,vas,'Inner longitudinal smooth muscle'],[-31.916,886.52,vas,'Circular smooth muscle'],
  [-32.056,886.52,vas,'Outer longitudinal smooth muscle'],[-29.6,889.405,branch,epi],
  [-35.6,891.75,duct,epi],[-35.6,892.35,duct,'Lamina propria'],[-35.6,891.6,'Prostate','Fibromuscular stroma'],
  [-40.38,894.09,ur,'Umbrella cell'],[-40.355,894.12,duct,epi],
  [-40.73,894.79,duct,epi],[-40.75,894.8,ur,'Umbrella cell'],[-40.7,894.95,ur,'Seminal colliculus']]){
  for(const px of [0.25,1,4,16]){
    const q=at(x,y,px);
    assert.deepEqual([q.organ,q.part],[organ,part],[x,y,px,q.organ,q.part].join(' '))}}
for(const [title,organ] of [[duct,duct],['Seminal colliculus',ur]]){
  const s=stops().find(t=>t.t===title);
  assert(s&&s.pl===1&&s.sex===1,title);
  const q=at(s.x,s.y,s.w/1280);
  assert.equal(q.organ,organ);
  assert.notEqual(q.part,'Lumen')}
console.log('ejaculatory: passed both paths, muscle layers, intraprostatic wall, both lips and tour stops');
