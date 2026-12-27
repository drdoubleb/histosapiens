// Coronal kidneys and adrenals. Run node build.js, then node tools/renal.js.
// Measure what shows on the slide, including the overlap of the pancreas on the left.
const assert=require('node:assert/strict'),{engine,BUILD,stops,rng}=require('./lib.js'),E=engine(BUILD,0,0);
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

const SINUS=[[77.96,730.16],[76.64,746.4],[70,756.8],[61.72,752.76],[61.4,755.6],[62.4,728.48],
  [-64.72,734.76],[-61.4,740.48],[-60.72,764.72],[-75.24,759.6],[-77.28,747.88]];
// Cortex, pyramids and ureter meet the fat of the sinus without a capsule. Walk
// across that border in random directions. No tubule opens into the fat or the
// ureter, no fat cell ends without its membrane, and the mean tone holds as
// single cells give way to tissue.
function sinus(){
  const r=rng(8),tubule=/tubule$|limb|^Collecting duct$|^Vasa recta$/,outer=/^(Adipose tissue|Adventitia)$/,beyond=(x,y)=>outer.test(at(x,y,4).part),seen={walks:0,tubule:0,fat:0};
  for(const [x0,y0] of SINUS){
    // The same points one power at a time, as a tile is drawn.
    const tone=[4,10,16,24,31,38,45,64].map(px=>{
      const q=rng(2);let g=0;
      for(let k=0;k<1600;k++)g+=at(x0+1.2*(q()-0.5),y0+1.2*(q()-0.5),px).rgb[1]/1600;
      return g});
    assert.ok(Math.max(...tone)-Math.min(...tone)<7,[x0,y0,...tone.map(v=>v.toFixed(1))].join(', '))}
  for(const [x0,y0] of SINUS)for(let k=0,n=0;n<60&&k<6000;k++){
    const x=x0+1.2*(r()-0.5),y=y0+1.2*(r()-0.5),a=2*Math.PI*r(),c=Math.cos(a),s=Math.sin(a);
    // One end lies in the fat or the ureter and the other outside them.
    if(beyond(x,y)===beyond(x+0.12*c,y+0.12*s))continue;
    let last='',pale=0;
    n++;seen.walks++;
    for(let d=0;d<0.12;d+=0.0004){
      const q=at(x+d*c,y+d*s,0.4),fat=q.part==='Adipose tissue',empty=fat&&Math.min(...q.rgb)>238,
        where=()=>[(x+d*c).toFixed(3),(y+d*s).toFixed(3),last,q.part].join(', ');
      if(tubule.test(last)&&!tubule.test(q.part)){assert.ok(!outer.test(q.part),'open tubule at '+where());seen.tubule++}
      if(last==='Adipose tissue'&&!fat&&pale){assert.ok(pale<215,'open fat cell at '+where());seen.fat++}
      pale=empty?255:fat?Math.min(pale,q.rgb[1]):0;
      last=q.part}}
  assert.ok(seen.walks===60*SINUS.length&&seen.tubule>250&&seen.fat>200,JSON.stringify(seen))}

for(const sex of [0,1]){
  E.setSex(sex);
  junctions();
  if(!sex)sinus();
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
