// Run after node build.js. Trace the lumens at the scale of the slide.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib');
const E=engine(BUILD,0,0),at=(x,y,px)=>E.identify(1000*x,1000*y,px);
const {crSpline,sdf,org}=require('./debug').ev('({crSpline,sdf,org:plane().ORG})');
const vein=org.find(o=>o.name==='Splenic vein'),portal=org.find(o=>o.name==='Portal vein');
assert.ok(vein.vj.some(j=>j.o===portal)&&portal.vj.some(j=>j.o===vein));
// The confluence is behind the pancreas. Check the actual lumen there
// without asking the viewer to show through overlying organs.
const hidden=crSpline([[-4,705],[14,703.8],[34,701.3],[54,696.6],[63,687.2],[68,682.5],[71,681.1],[75,679.97],[77.6,679.9],[82,680.85],[88,679.25]],false,0.1);
assert.ok(sdf(portal.sh,hidden[0],hidden[1])<0);
for(let i=0;i<hidden.length;i+=2)assert.ok(sdf(vein.sh,hidden[i],hidden[i+1])<0,'break behind pancreas');

function trace(name,path){
  const p=crSpline(path,false,0.12);
  for(const px of [1,16,65])for(let i=0;i<p.length;i+=2){
    const x=p[i],y=p[i+1],q=at(x,y,px);
    assert.ok((q.organ.startsWith(name)||name==='Splenic artery'&&q.organ==='Coeliac trunk')&&
      ['Blood','Leukocyte','Monocyte','Basophil','Platelet'].includes(q.part),[x,y,px,q.organ,q.part].join(' '))}}
for(const sex of [0,1]){
  E.setSex(sex);
  trace('Splenic artery',[[6,689],[14,685],[22,682.3],[32,685.1],[42,682.4],[51,681.2],[61,680.1],[72,675.9],[80,674.4],[88,671.5],[94,664.8],[101,659.1],[108,652.5],[112,644.6],[115,640]]);
  trace('Splenic artery',[[115,640],[117.5,632],[119.7,624.8],[121.5,619.2],[125,616.8],[127.8,613.6]]);
  trace('Splenic artery',[[115,640],[118,637.6],[122.6,635.8],[125.6,632.7],[127.7,631]]);
  trace('Splenic vein',[[85,680],[88,679.25],[93,675.2],[99,666.6],[104,663.7],[109,660.5],[115.5,651.8]]);
  trace('Splenic vein',[[115.5,651.8],[118.2,646.6],[122.4,642.6],[126,641],[129.6,637]]);
  trace('Splenic vein',[[115.5,651.8],[119.8,651.7],[123,652.9],[126,655.3],[128,658.4]]);
  for(const [x,y] of [[-4,705],[34,701.3]])assert.equal(at(x,y,16).organ,'Pancreas');
  // Follow each branch through media, adventitia and the fibrous sleeve into pulp.
  for(const [x,y] of [[125,616.8],[125.6,632.7],[126,641],[126,655.3]]){
    for(const dir of [-1,1]){
      const parts=new Set();
      for(let i=0;i<=250;i++){
        const q=at(x,y+dir*i/100,16);
        if(q.organ.startsWith('Spleen')&&q.part!=='Hilar trabecula')break;
        assert.match(q.organ,/^Splenic |^Spleen/);
        parts.add(q.part)}
      for(const part of ['Blood','Tunica media','Adventitia','Hilar trabecula'])assert.ok(parts.has(part),[x,y,dir,part].join(' '))}}
  // Trabeculae used to cut through follicles and even their germinal
  // centres. Sample the medial margin too, where the capsule and
  // branches from the hilum limit the room available to a follicle.
  let white=0;
  for(let i=0;i<180;i++)for(let j=0;j<160;j++){
    const x=122+i/10,y=616+j/10;
    if(at(x,y,16).organ!=='Spleen · white pulp')continue;
    white++;
    for(const [dx,dy] of [[0.02,0],[0,-0.02],[-0.02,0],[0,0.02]]){
      const q=at(x+dx,y+dy,16);
      assert.doesNotMatch(q.part,/trabecula|capsule/i,x+', '+y)
    }
  }
  assert.ok(white>1000,'too little white pulp in splenic field');
  for(const [x,y,part,region=part] of [
    [125.75,628.025,'Germinal centre'],[125.75,627.95,'Mantle zone'],[125.75,627.85,'Marginal zone'],
    [130.4308,627.9998,'Red pulp macrophage','Splenic cord'],
    [130.4583,628.0256,'Splenic sinus endothelium','Splenic sinus']]){
    for(const p of [0.25,0.5,1,2])assert.equal(at(x,y,p).part,part);
    assert.equal(at(x,y,4).part,region)}
  // Adjacent resolutions on either side of former hard cutoffs.
  for(const [x,y,p] of [[125.75,623.1,120],[130.116,628.03,900]]){
    const rgb=at(x,y,p).rgb;
    assert.ok(at(x,y,p-1).rgb.every((c,i)=>Math.abs(c-rgb[i])<1))}
  for(const title of ['Splenic vessels','Splenic hilum']){
    const p=stops().find(s=>s.t===title);
    assert.match(at(p.x,p.y,65).organ,/^Splenic artery/)}}
console.log('Splenic vessels and hilar branches, follicle clearance and red pulp profiles passed in both anatomies.');
