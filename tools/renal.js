// Coronal kidneys and adrenals. Run node build.js, then node tools/renal.js.
// Measure what shows on the slide, including the overlap of the pancreas on the left.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib.js'),E=engine(BUILD,0,0);
const at=(x,y,px=16)=>E.identify(x*1000,y*1000,px);
const tour=new Map(stops().map(s=>[s.t,s]));

// Compare the centres of two transverse chords. The extreme tips can be hidden by bowel or pancreas.
function mid(side,y){
  let first,last;
  for(let x=40;x<120;x+=0.1)if(at(side*x,y).organ==='Kidney'){if(!first)first=x;last=x}
  assert.ok(last-first>25,'missing renal parenchyma at '+y);
  return (first+last)/2}

// Trace a short vertical line from the gland to the kidney where both capsules are visible.
// The widths are checks on this section, not normal ranges for the separation of these organs.
function pole(side,cy,x,y0){
  const upper=mid(side,cy-40),lower=mid(side,cy+40),name=side<0?'Right':'Left';
  assert.ok(upper<lower,name+' upper pole should be nearer the spine');
  const layers=[];
  for(let y=y0;y<y0+6;y+=0.01){
    const q=at(x,y),label=q.part.endsWith(' capsule')?q.part:q.organ;
    if(label!==layers.at(-1)?.label)layers.push({label,y});
    if(q.organ==='Kidney'&&q.part!=='Renal capsule')break}
  assert.deepEqual(layers.map(r=>r.label),['Adrenal gland','Adrenal capsule','Perirenal fat','Renal capsule','Kidney'],name);
  const gap=layers[3].y-layers[2].y;
  assert.ok(gap>0&&gap<4,name+' adrenal no longer close to the upper pole');
  console.log(name,'upper and lower centres from midline',upper.toFixed(1),lower.toFixed(1),'mm, fat at x =',x,gap.toFixed(2),'mm');
  return layers[3].y}

// Follow the normal into each lip of both ureteropelvic junctions.
// A cut between two separately drawn tubes used to interrupt these layers.
function junctions(){
  for(const [x,y,nx,ny] of [
    [-65.7666,766.6423,-0.324,0.946],[-63.4756,763.9666,0.999,-0.050],
    [64.7505,752.4998,-1,-0.025],[67.2968,754.7494,0.461,0.888]]){
    for(const px of [1,4,16]){
      const part=(d,t=0)=>at(x+(nx*d-ny*t)/1000,y+(ny*d+nx*t)/1000,px).part;
      for(const t of [-16,0,16]){
        assert.match(part(-12,t),/^(Lumen|Renal pelvis)$/);
        assert.equal(part(6,t),'Umbrella cell');
        assert.equal(part(30,t),'Urothelium');
        assert.match(part(85,t),/^(Lamina propria|Pelvic wall|Capillary)$/)}
      assert.equal(part(590),'Longitudinal smooth muscle');
      assert.equal(part(945),'Circular smooth muscle');
      assert.equal(part(1300),'Adventitia')}}}

for(const sex of [0,1]){
  E.setSex(sex);
  junctions();
  // A longitudinal bundle in the adventitia should taper at both ends
  // where the right renal vein meets the cava.
  const widths=[-25.14,-24.91,-24.69].map(x=>{
    let n=0;
    for(let y=753000;y<753360;y++)if(at(x,y/1000,1).part==='Longitudinal smooth muscle')n++;
    return n});
  assert.ok(widths[1]>45&&widths[0]>10&&widths[2]>10&&Math.max(widths[0],widths[2])<32,'venous bundle '+widths);
  const right=pole(-1,752,-70.15,694),left=pole(1,740,82,682);
  assert.ok(right>left,'right kidney should lie lower');
  for(const [x,y,organ,part] of [
    [-58,750,'Renal artery','Blood'],[-57,756,'Renal vein','Blood'],[-68,751,'Kidney','Renal pelvis'],[-66,763,'Ureter','Lumen'],
    [59,736,'Renal artery','Blood'],[58,744,'Renal vein','Blood'],[69,739,'Kidney','Renal pelvis'],[67,752,'Ureter','Lumen']]){
    const q=at(x,y);
    assert.deepEqual([q.organ,q.part],[organ,part],'hilum at '+x+', '+y)}
  for(const [title,part] of [['Kidney','Renal medulla'],['Adrenal gland','Adrenal medulla'],['Adrenal cortex','Zona fasciculata'],
    ['Zona fasciculata','Zona fasciculata'],['Adrenal medulla','Adrenal medulla']]){
    const s=tour.get(title);
    assert.equal(at(s.x,s.y,s.w/1000).part,part,title)}
  const cortex=tour.get('Adrenal cortex'),zones=new Set();
  for(let dy=-cortex.h/2;dy<cortex.h/2;dy+=10){
    const q=at(cortex.x,cortex.y+dy/1000);
    if(q.organ==='Adrenal gland')zones.add(q.part)}
  assert.deepEqual([...zones],['Adrenal capsule','Zona glomerulosa','Zona fasciculata','Zona reticularis','Adrenal medulla']);
  const med=tour.get('Adrenal medulla');
  assert.equal(at(med.x+0.16,med.y,1).part,'Medullary vein')}
console.log('Kidneys and adrenals passed in both anatomies');
