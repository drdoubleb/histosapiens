// Run after node build.js. Inspect the slide, independently of its edge index.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib');
const {hepaticPaths,crSpline,livQ,hepaticDistance,trees}=require('./debug').ev(
  '({hepaticPaths,crSpline,livQ,hepaticDistance,trees:plane().ORG.filter(o=>o.fn===hepaticWall)})');
// Check both sides of every duct. Count crossings of the full outline
// independently of the nearby edges chosen by the renderer.
assert.equal(trees.length,2);
for(const {b} of trees){
  const step=b.step/5;
  for(let y=b.y0+step/2;y<b.y1;y+=step){
    const cuts=[];
    for(const a of b.edges)if((a.y<=y)!==(a.y+a.dy<=y))cuts.push(a.x+(y-a.y)*a.dx/a.dy);
    cuts.sort((a,b)=>a-b);
    let i=0;
    for(let x=b.x0+step/2;x<b.x1;x+=step){
      while(i<cuts.length&&cuts[i]<x)i++;
      if((hepaticDistance(b,x,y)<0)!==!!(i%2))assert.fail('wrong side of duct at '+x+', '+y)}}}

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
  // These fields used to contain detached rectangles of lumen and bile.
  for(const [x,y] of [[7.099,596.44],[6.319,598.26],[-109.174,628.617],[-116.194,582.077]])
    for(const px of [1,5.58,6.95,16,65])assert.equal(at(x,y,px).part,'Hepatic parenchyma','beside tip at '+x+', '+y);
  for(const [x,y,part] of [[-109.34,669.37,'Portal venule'],[-109.31,669.312,'Hepatic arteriole']])assert.equal(at(x,y).part,part);
  for(const [x,y,layer] of [[-109.44,669.25,'Cuboidal epithelium'],[-40.636,621.879,'Columnar epithelium']]){
    const parts=new Set();
    for(let i=-80;i<=80;i++)parts.add(at(x+i/1000,y).part);
    assert(parts.has(layer),layer)}
  // Distinct rounded profiles in one small tract. The duct should have
  // a pale centre surrounded by a continuous ring of cuboidal cells.
  for(const p of [0.5,1,4,16]){
    for(const [x,y,part] of [[-79.39658,620.77426,'Portal venule'],[-79.44146,620.77666,'Hepatic arteriole'],[-79.42853,620.80589,'Bile duct']])
      assert.equal(at(x,y,p).part,part)
  }
  const cx=-79.42853,cy=620.80589;
  assert.ok(at(cx,cy,0.5).rgb[1]>220);
  const counts=[];
  for(let i=0;i<180;i++){
    const a=i*Math.PI/90,x=cx+0.0095*Math.cos(a),y=cy+0.0095*Math.sin(a),q=at(x,y,0.5);
    assert.equal(q.part,'Bile duct');counts.push(q.rgb[0]<170)
  }
  const nuclei=counts.filter((b,i)=>b&&!counts[(i+179)%180]).length;
  assert.ok(nuclei>=6&&nuclei<=11,'cuboidal duct nuclei '+nuclei);
  // At the transition to unresolved portal profiles, the same field
  // formerly flashed purple. Compare identical coordinates on each side.
  const avg=p=>{
    const sum=[0,0,0];
    for(let i=-87;i<=87;i+=6)for(let j=-87;j<=87;j+=6){
      const rgb=E.identify(-79414+i,620786+j,p).rgb;
      for(let k=0;k<3;k++)sum[k]+=rgb[k]/900
    }
    return sum
  };
  const before=avg(59.99),after=avg(60);
  assert.ok(after.every((v,i)=>Math.abs(v-before[i])<4),'portal tract colour step');
  // Each central vein has both endothelial nuclei and open
  // sinusoid mouths. Check both section planes plus the capsule.
  for(const [pl,x,y,r] of [[0,-80099.69,619589.39,59.46],[1,-54808.8,544383.36,38.4]]){
    E.setPlane(pl);
    assert.equal(E.identify(x,y,1).part,'Central vein');
    const parts=new Set();
    for(let i=0;i<360;i++){
      const a=i*Math.PI/180;
      parts.add(E.identify(x+r*Math.cos(a),y+r*Math.sin(a),0.5).part)
    }
    for(const part of ['Hepatic sinusoid','Central vein endothelium','Central vein'])assert.ok(parts.has(part),part)
  }
  for(const p of [1,4,16])assert.equal(at(-83.944,541,p).part,"Glisson's capsule");
  for(const p of [1,4,16]){
    const a=new Set();
    for(let j=-45;j<=45;j+=2)for(let i=-45;i<=45;i+=2)a.add(E.identify(-55305+i,544827+j,p).part);
    for(const part of ['Portal venule','Hepatic arteriole','Bile duct'])assert.ok(a.has(part),part)
  }
}
console.log('hepatic: '+paths.length+' paths open at 1, 16 and 65 µm/px in both sexes. Portal triads, central veins, capsule, lining and labels passed.');
