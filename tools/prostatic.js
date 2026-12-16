// Trace the routes on the built slide without using the renderer's edge index.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib');
const {prostaticPaths,crSpline}=require('./debug').ev('({prostaticPaths,crSpline})');
const tour=[
  ['Prostatic ducts','Prostatic duct','Ductal epithelium'],
  ['Duct branches','Branch of prostatic duct','Ductal epithelium'],
  ['Acinar fold','Prostate','Glandular epithelium'],
  ['Prostatic sinuses','Prostatic duct','Ductal epithelium']];
let count=0;
for(const pl of [0,1]){
  const E=engine(BUILD,pl,1),at=(x,y,p=1)=>E.identify(x*1000,y*1000,p);
  const trees=prostaticPaths(pl);
  assert.equal(trees.length,pl?3:4);
  for(const paths of trees){
    const nodes=new Set();
    for(const {pts,name} of paths){
      if(name==='Prostatic duct'){
        assert.equal(nodes.size,0);
        assert.equal(at(...pts[0]).organ,'Prostatic urethra');
        assert.equal(at(...pts[1]).organ,name)}
      else assert(nodes.has(pts[0].join()),'unattached branch at '+pts[0]);
      for(const pt of pts)nodes.add(pt.join());
      const xy=crSpline(pts,false,0.005);
      for(const px of [1,16,65]){
        for(let i=0;i<xy.length;i+=2){
          const q=at(xy[i],xy[i+1],px);
          if(!['Prostatic urethra','Prostatic duct','Branch of prostatic duct','Prostate'].includes(q.organ)||
             !['Lumen','Gland lumen'].includes(q.part))
            assert.fail([pl,px,xy[i],xy[i+1],q.organ,q.part].join(' '))}
        if(name==='Prostatic acinus')assert.equal(at(...pts.at(-1),px).part,'Gland lumen')}
      count++}}
  for(const [title,organ,part] of tour){
    const s=stops().find(s=>s.t===title);
    assert.equal(s.sex,1);
    if((s.pl|0)!==pl)continue;
    const q=at(s.x,s.y);
    assert.equal(q.organ,organ,title);assert.equal(q.part,part,title)}}
console.log('prostatic: '+count+' paths open at 1, 16 and 65 µm/px. Urethral openings, acini and tour labels passed.');
