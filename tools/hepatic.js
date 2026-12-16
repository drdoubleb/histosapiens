// Run after node build.js. Inspect the slide, independently of its edge index.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib');
const {hepaticPaths,crSpline,livQ}=require('./debug').ev('({hepaticPaths,crSpline,livQ})');
const paths=[];
for(const right of [true,false]){
  const parents=[crSpline(right?[[-34,630.5],[-39,625.5]]:[[-34,630.5],[-26,623.5]],false,0.02)];
  for(const {pts} of hepaticPaths(right)){
    const [x,y]=pts[0],p=crSpline(pts,false,0.02);
    let best=Infinity,from;
    for(const a of parents)for(let i=0;i<a.length;i+=2){
      const d=Math.hypot(x-a[i],y-a[i+1]);
      if(d<best){best=d;from=[a[i],a[i+1]]}}
    const main=parents.length===1;
    const link=main?parents[0]:crSpline([from,[x,y]],false,0.008);
    paths.push({points:link.concat(p),main});parents.push(p);
    if(!main)assert(livQ(1000*pts.at(-1)[0],1000*pts.at(-1)[1])<110,'end outside a portal tract')}}
for(const sex of [0,1]){
  const E=engine(BUILD,0,sex),at=(x,y,p=1)=>E.identify(x*1000,y*1000,p);
  for(const px of [1,16,65]){
    for(const {points:p,main} of paths){
      let q;
      for(let i=0;i<p.length;i+=2){
        q=at(p[i],p[i+1],px);
        if(!/duct/i.test(q.organ)||!['Lumen','Bile'].includes(q.part))
          assert.fail([sex,px,p[i],p[i+1],q.organ,q.part].join(' '))}
      if(!main)assert.equal(q.organ,'Interlobular bile duct')}
    for(const [title,label] of [['Intrahepatic ducts','Right hepatic duct'],['Segmental bile duct','Segmental bile duct'],
      ['Septal bile duct','Septal bile duct'],['Interlobular bile duct','Interlobular bile duct'],['Liver lobule','Liver'],['Hepatocytes','Liver']]){
      const s=stops().find(s=>s.t===title);
      assert.equal(at(s.x,s.y,px).organ,label,title)}}
  for(const [x,y,part] of [[-109.34,669.37,'Portal venule'],[-109.31,669.312,'Hepatic arteriole']])assert.equal(at(x,y).part,part);
  for(const [x,y,layer] of [[-109.44,669.25,'Cuboidal epithelium'],[-40.636,621.879,'Columnar epithelium']]){
    const parts=new Set();
    for(let i=-80;i<=80;i++)parts.add(at(x+i/1000,y).part);
    assert(parts.has(layer),layer)}}
console.log('hepatic: '+paths.length+' paths open at 1, 16 and 65 µm/px in both sexes. Portal tracts, lining and labels passed.');
