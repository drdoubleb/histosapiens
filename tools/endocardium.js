// Walk from blood through the chamber linings. Run node tools/endocardium.js after node build.js.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib.js'),E=engine(BUILD);
const view=stops().find(s=>s.t==='Atrial endocardium');
const la='Left atrium',ra='Right atrium',lv='Left ventricle',rv='Right ventricle';
const at=(x,y,px)=>E.identify(x*1000,y*1000,px);
const part=q=>['Leukocyte','Monocyte','Basophil','Platelet'].includes(q.part)?'Blood':
  ['Cardiomyocyte nucleus','Intercalated disc','Myocardial capillary'].includes(q.part)?'Myocardium':q.part;

// A point of the free surface in mm, a unit normal into the wall, and the range of
// thicknesses in the model. Sample the ventricles between bands of conducting cells.
const walls=[
  [0,la,39.5,413.001,0,-1,80,114],[0,ra,-33.998,426,-1,0,50,74],
  [0,lv,68.568,484.047,0.985,-0.175,51,53],[0,rv,2.451,479.591,0.999,0.037,51,53],
  // Sample the free wall just above each leaflet insertion. At y 446.5
  // the tricuspid leaflet now attaches to the wall (see venous.js).
  [0,lv,37.838,438.231,-0.999,0.048,51,53],[0,rv,-25.271,445,-0.973,0.23,51,53],
  [1,la,-13.5,423,1,0,80,114],[1,lv,-20.963,474,0.997,-0.082,51,53],
  [1,rv,-43.462,458,0.996,0.089,51,53]];
function wall(pl,organ,x,y,nx,ny,lo,hi){
  E.setPlane(pl);
  for(const px of [0.5,1,3.49,3.5,20]){
    const expected=['Blood'],seen=[],depth=[];
    if(px<3.5)expected.push('Endothelium');
    expected.push('Endocardium');
    if(organ===la||organ===ra)expected.push('Subendocardium');
    expected.push('Myocardium');
    for(let d=-6;d<=hi+8;d++){
      const q=at(x+d*nx/1000,y+d*ny/1000,px),label=part(q);
      if(label!==seen.at(-1)){seen.push(label);depth.push(d)}
      assert.equal(q.organ,label==='Myocardium'?'Heart':organ)}
    const id=organ+' at '+x+', '+y+' at '+px+' um/px';
    assert.deepEqual(seen,expected,id);
    if(px<3.5)assert.equal(depth[2]-depth[1],3,id);
    const w=depth.at(-1)-depth[1];assert.ok(w>=lo&&w<=hi,id+' width '+w)}
}

// Both lips of each of the eight mouths. From blood where the old outlines crossed,
// trace the bend into the new wall at intervals of half a micrometre or less.
const bends=[
  [48.265,429.472,48.4116,429.5168],[37.582,432.86,37.4517,432.9764], // mitral inlet
  [29.073,418.784,28.8758,418.8691],[35.335,413.679,35.3306,413.5378], // right superior pulmonary vein
  [29.338,427.678,29.2515,427.7978],[28.261,420.888,28.1608,420.7264], // right inferior
  [43.301,413.564,43.2532,413.4067],[49.782,418.524,49.9949,418.6241], // left superior
  [49.215,428.348,49.2742,428.4975],[50.976,422.369,51.1037,422.2538], // left inferior
  [-14.635,437.84,-14.4849,437.8838],[-26.475,439.916,-26.5932,440.0086], // tricuspid inlet
  [-27.733,439.176,-27.6152,439.4173],[-32.165,433.972,-32.3058,433.9926], // inferior vena cava
  [-27.008,412.371,-27.1398,412.2886],[-14.688,414.108,-14.549,414.0538]]; // superior vena cava
function bend(x,y,u,v){
  const n=Math.ceil(2000*Math.hypot(u-x,v-y)),seen=[];
  for(let j=0;j<=n;j++){
    let label=part(at(x+(u-x)*j/n,y+(v-y)*j/n,1));
    if(['Endocardium','Subendocardium','Tunica intima'].includes(label))label='Lining';
    if(label!==seen.at(-1))seen.push(label)}
  assert.deepEqual(seen,['Blood','Endothelium','Lining'],x+', '+y)}

for(const sex of [0,1]){
  E.setSex(sex);
  for(const row of walls)wall(...row);
  E.setPlane(0);
  for(const row of bends)bend(...row);
  for(const px of [0.5,1,2,4]){
    const q=at(view.x,view.y,px);
    assert.deepEqual([q.organ,q.part],[la,'Endocardium'])}
  for(const [x,y,organ] of [[69.07,486,lv],[2.25,484,rv]]){
    const q=at(x,y,1);
    assert.deepEqual([q.organ,q.part],[organ,'Purkinje fibres'])}
}
console.log('Chamber linings, 16 bends, ventricular conducting cells and atrial tour view passed in both anatomies');
