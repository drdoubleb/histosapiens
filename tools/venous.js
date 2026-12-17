// Visible venous return on the coronal slide. Run node tools/venous.js after node build.js.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib.js'),E=engine(BUILD,0,0);
const at=(x,y,px=16)=>E.identify(x*1000,y*1000,px);
const la='Left atrium',ra='Right atrium',ivc='Inferior vena cava',svc='Superior vena cava';
const rs='Right superior pulmonary vein',ri='Right inferior pulmonary vein';
const tour=new Map(stops().map(s=>[s.t,s]));

// Walk across a mouth at intervals of at most 10 µm. A thin wall across a lumen is easy to
// miss at low power, even when the labels at both ends are right.
function lumen(x,y,u,v,...expected){
  const n=Math.ceil(100*Math.hypot(u-x,v-y)),seen=[];
  for(let i=0;i<=n;i++){
    const a=x+(u-x)*i/n,b=y+(v-y)*i/n,q=at(a,b);
    assert.equal(q.part,'Blood',q.organ+' at '+a+', '+b);
    if(q.organ!==seen.at(-1))seen.push(q.organ)}
  assert.deepEqual(seen,expected)}

for(const sex of [0,1]){
  E.setSex(sex);
  // Walk through each attachment. A leaflet separated from its insertion
  // by even a narrow band of blood can look closed at low power.
  // One pulmonary cusp overlaps the tricuspid leaflet in this projection.
  for(const [x,y,u,v,name] of [
    [18.4,450,19.7,448.05,'Aortic'],[32,434.93,31.6,435.3,'Aortic'],
    [5.6,458.43,4.9,458,'Pulmonary'],[-13.3,450,-13.3,450.8,'Pulmonary'],
    [-25.8,446,-24.88,446,'Tricuspid'],[-12.9,444.6,-12.9,445.35,'Tricuspid'],
    [37.25,441,37.96,441,'Mitral'],[50.12,441,49.4,441,'Mitral']]){
    const valve=name+' valve';
    assert.notEqual(at(x,y).organ,valve);
    assert.equal(at(u,v).organ,valve);
    for(let i=0;i<=270;i++){
      const q=at(x+(u-x)*i/270,y+(v-y)*i/270);
      assert.notEqual(q.part,'Blood','gap at '+name+' insertion near '+u+', '+v)}}
  const wall=tour.get(ivc);
  for(const [dx,part] of [[-0.4,'Blood'],[-0.2,'Tunica media'],[0,'Longitudinal smooth muscle'],[0.28,'Adventitia']]){
    const q=at(wall.x+dx,wall.y,1);
    assert.deepEqual([q.organ,q.part],[ivc,part],'caval wall at '+dx)}
  lumen(25,415,37,417,rs,la);
  lumen(26,424,34,425,ri,la);
  lumen(60,413.2,41,416,'Left superior pulmonary vein',la);
  lumen(63,427.8,42,424,'Left inferior pulmonary vein',la);
  lumen(-21,403,-21,425,svc,ra);
  lumen(-30.3,442,-29,433,ivc,ra);
  // Follow the returning blood through the open mitral and tricuspid valves.
  lumen(43,428,44,457,la,'Left ventricle');
  lumen(-21,430,-17.25,457.5,ra,'Right ventricle');
  lumen(-15,536,-15,558,ivc);
  lumen(-35,570,-17,561,'Right hepatic vein',ivc);
  lumen(-21,578,-15,564,'Middle hepatic vein',ivc);
  lumen(3,570,-12,561,'Left hepatic vein',ivc);
  lumen(-28,689,-21,688,'Right adrenal vein',ivc);
  lumen(47.3,735,41,746,'Left adrenal vein','Renal vein');

  // The section of cava drawn with the right adrenal vein must end out of sight on both sides.
  for(const y of [674,675,676,701,702,703])for(let x=-24;x<-3;x+=0.1)
    assert.notEqual(at(x,y).organ,ivc,'exposed caval segment at '+x+', '+y);

  // Check both sides of the crossings and what lies in front. The right atrial wall separates
  // venous blood on either side, even where the right inferior pulmonary vein passes behind it.
  for(const [x,y,organ,part] of [
    [-40,414,rs],[-21,410,svc],[-10,410,rs],[-39,426,ri],[-35,426,'Heart','Myocardium'],
    [-22,426,ra],[-9.2,422,'Heart','Myocardium'],[-7,422,ri],[7,426,'Pulmonary trunk'],
    [27,420,'Heart','Myocardium'],[51,420.5,'Heart','Myocardium'],[49,429,'Heart','Myocardium'],[-26.7,442,'Heart','Myocardium'],
    [21.1,437.8,'Aortic valve'],[-2,448.8,'Pulmonary valve'],[40,451,'Mitral valve'],[-24.5,446,'Tricuspid valve'],
    [-34.66,446.56,'Right coronary artery'],[-35.93,449.96,'Small cardiac vein'],
    [-14,484,'Right ventricle'],[-28,544.8,'Diaphragm'],[-3,544,'Diaphragm'],[-62,612.5,'Right portal vein'],
    [-57,688.4,'Adrenal gland'],[-54,688.4,'Right adrenal vein'],[-43,688.4,'Duodenum'],[-31,688.4,'Common bile duct'],
    [62,685,'Adrenal gland'],[58,685,'Left adrenal vein'],[51,693,'Pancreas'],[49,720,'Left adrenal vein'],[52,739,'Renal artery']]){
    const q=at(x,y);
    assert.equal(q.organ,organ,x+', '+y);
    if(part)assert.equal(q.part,part,x+', '+y)}
  for(const [title,organ] of [['Pulmonary veins',rs],['Venae cavae',ivc],['Hepatic veins','Right hepatic vein'],
    ['Right adrenal vein','Right adrenal vein'],['Left adrenal vein','Left adrenal vein']]){
    const s=tour.get(title),q=at(s.x,s.y,s.w/400);
    assert.deepEqual([q.organ,q.part],[organ,'Blood'],title)}
}
console.log('Venous openings, crossings and tour views passed in both anatomies');
