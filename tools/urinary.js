// Urinary openings in the two longitudinal sections. Run node build.js, then node tools/urinary.js.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib.js'),E=engine(BUILD,0,0);
const at=(x,y,px=1)=>E.identify(x*1000,y*1000,px);
const bladder='Urinary bladder',tour=new Map(stops().map(s=>[s.t,s]));

// Follow the lumen at intervals of at most 10 µm. On the female coronal slide the
// adnexa cross in front of the ureters. Check what comes into view on either side.
function trace(path,organs,adnexa=false){
  const seen=[];
  for(let j=1;j<path.length;j++){
    const [a,b]=path[j-1],[u,v]=path[j],n=Math.ceil(100*Math.hypot(u-a,v-b));
    for(let i=0;i<=n;i++){
      const x=a+(u-a)*i/n,y=b+(v-b)*i/n,q=at(x,y,4);
      if(!(adnexa&&y>820&&y<850&&(q.organ==='Ovary'||q.organ==='Fallopian tube')))
        assert.equal(q.part,q.organ==='Kidney'?'Renal pelvis':'Lumen',q.organ+' at '+x+', '+y);
      if(q.organ!==seen.at(-1))seen.push(q.organ)}}
  assert.deepEqual(seen,organs)}

// Points at the lips and inward normals, independent of the renderer. Read each row
// at the join and just to either side. An oblique turn used to stretch the lining
// several times thicker than the same epithelium on a straight stretch of wall.
function lip(x,y,nx,ny){
  for(const px of [1,4,16])for(const t of [-12,0,12]){
    const part=d=>at(x+(nx*d-ny*t)/1000,y+(ny*d+nx*t)/1000,px).part;
    const tag='lip at '+x+', '+y+' offset '+t+', '+px+' µm/px';
    assert.equal(part(-10),'Lumen',tag);
    assert.equal(part(7),'Umbrella cell',tag);
    assert.equal(part(18),'Urothelium',tag);
    assert.equal(part(57),'Urothelium',tag);
    assert.ok(['Lamina propria','Capillary'].includes(part(75)),tag);
    if(t===0)assert.equal(part(2),'Lumen',tag+' umbrella cell border')}}

// Read outwards from the lumen. Both walls acquire the extra longitudinal layer.
function coats(x,y,expected){
  for(const side of [-1,1]){
    const layers=[];
    for(let i=0;i<350;i++){
      const q=at(x+side*i/100,y);
      if(q.organ!=='Ureter')break;
      assert.doesNotMatch(q.part,/plexus|Ganglion|Muscularis mucosae/);
      if(q.part.endsWith('smooth muscle')&&q.part!==layers.at(-1))layers.push(q.part)}
    assert.deepEqual(layers,expected,'muscle at '+x+', '+y+', side '+side)}}

// Read outwards from the lumen through the dome and sides of the bladder. Thin,
// interrupted strands of muscularis mucosae lie within the lamina propria, clear
// of both the urothelium and the detrusor. Some of the veins lie among them.
function strands(cx,cy,strand,vein){
  const muscle='Muscularis mucosae';
  let lines=0,crossed=0;
  for(let a=200;a<=340;a+=2){
    const c=Math.cos(a*Math.PI/180),s=Math.sin(a*Math.PI/180);
    let last='',wall=false,seen=false,width=0,r=6;
    for(;r<24;r+=0.006){
      const x=cx+r*c,y=cy+r*s,{part}=at(x,y);
      if(part==='Lamina propria')wall=true;
      if(part===muscle){
        if(last!==muscle)assert.equal(last,'Lamina propria','border of a strand at '+x+', '+y);
        width+=6;seen=true;
        assert.ok(width<200,'strand too thick at '+x+', '+y)}
      else{
        if(last===muscle)assert.equal(part,'Lamina propria','border of a strand at '+x+', '+y);
        width=0}
      last=part;
      if(wall&&part==='Detrusor muscle')break}
    assert.ok(r<24,'no detrusor at '+a+' degrees');
    lines++;if(seen)crossed++}
  assert.ok(crossed>0.55*lines&&crossed<0.95*lines,'strands on '+crossed+' of '+lines+' lines');
  for(const [part,places] of [[muscle,strand],['Venule',vein]])for(const [x,y] of places)
    assert.deepEqual([at(x,y).organ,at(x,y).part],[bladder,part],part+' at '+x+', '+y)}

function stop(name,px,organ,part){
  const s=tour.get(name),q=at(s.x,s.y,px);
  assert.deepEqual([q.organ,q.part],[organ,part],name)}

// Read down from the neck and outwards from the prostatic urethra at 10 µm intervals.
// Each line must cross the wall once and meet stroma or capsule before any glands.
function prostateJoin(ur){
  function section(x0,y0,dx,dy){
    let n=0,lining=false;
    for(let i=0;i<=300;i++){
      const x=x0+dx*i/100,y=y0+dy*i/100,q=at(x,y,4);
      if(q.organ==='Prostate'){
        assert.ok(i>0,'missing wall at '+x+', '+y);
        if(n<6)assert.ok(['Fibromuscular stroma','Prostatic capsule'].includes(q.part),'cut gland at '+x+', '+y);
        n++;
        if(dx&&n===6)break}
      else{
        assert.ok(!n&&(q.organ===bladder||q.organ===ur),'split neck at '+x+', '+y);
        if(q.part==='Urothelium')lining=true;
        if(dy&&x>=-43.5&&x<=-38.5)assert.notEqual(q.part,'Adventitia','outer coat deep in the prostate at '+x+', '+y)}}
    assert.ok(n>=6,'missing prostate beyond '+x0+', '+y0);
    if(dx)assert.ok(lining,'missing urethral lining at '+y0)}
  // Scan both flanks of the outlet every 50 µm. A single row across the funnel missed the split just below it.
  for(const [left,right] of [[-44.9,-38.5],[-35.8,-35]])for(let i=left*20;i<=right*20;i++)section(i/20,883,0,1);
  for(const [x,y] of [[-37.5,886.3],[-40,892],[-44.5,899.5],[-44.5,900.5],[-47.1,904.5]])for(const side of [-1,1])section(x,y,side,0);
  // At 900 mm the posterior wall opens into the lowest gland duct.
  // Check both flanks above and below it, and this exact row through the mouth.
  section(-44.5,900,-1,0);
  const layers=[];
  for(let i=0;i<=161;i++){
    const q=at(-44.5+i/100,900,4),label=q.organ+' / '+q.part;
    if(layers.at(-1)!==label)layers.push(label)}
  assert.deepEqual(layers,[ur+' / Lumen','Prostatic duct / Lumen',
    'Prostatic duct / Ductal epithelium','Prostate / Fibromuscular stroma']);
  // The rounded outer coat continues past the join behind the outlet.
  for(let i=0;i<=20;i++)assert.equal(at(-29.9,881.65+i/100,4).part,'Adventitia')}

for(const sex of [0,1]){
  E.setPlane(0);E.setSex(sex);
  for(const side of [-1,1]){
    const upper=side<0?[[67,758],[66,763],[60,774],[54,792],[46,815],[35,838]]:
      [[67,747],[67,752],[61,763],[55,782],[47,808],[36,834]];
    const path=upper.concat([[25,858],[22.8,868],[21.9,875],[20.6,880],[18.6,883.4],[15.4,885.6],[11.8,886.8],[7.5,887.4],[0,887.4]]);
    const organs=['Kidney','Ureter'];
    if(!sex){organs.push('Fallopian tube','Ureter');if(side<0)organs.push('Ovary','Ureter')}
    trace(path.map(([x,y])=>[side*x,y]),organs.concat(bladder),!sex);
    const L='Longitudinal smooth muscle',C='Circular smooth muscle';
    coats(side<0?-50.5:49,802.35,[L,C]);
    coats(25*side,858,[L,C,L]);
    assert.equal(at(18*side,886).part,L)}
  lip(-15.174353,884.280512,-0.71053,-0.70367);lip(-11.548850,888.070722,-0.38316,0.92368);
  lip(15.175522,884.279324,0.72265,-0.69122);lip(11.547642,888.070943,0.38325,0.92365);

  // Same distance inside the outline at the base and at the dome. Only the dome has folds.
  const dome=new Set();
  for(let x=-7;x<=7;x+=0.25){
    const h=11*Math.sqrt(1-x*x/256);
    assert.equal(at(x,880+h-0.1,32).part,'Lumen');
    assert.equal(at(x,880+h+0.1,32).part,'Trigone');
    dome.add(at(x,880-h+0.5,32).part)}
  assert.ok(dome.has('Lumen')&&dome.has('Mucosa'),'folds missing at the dome');
  strands(0,880,[[-14.26,875.466],[-9.661,871.19],[-11.333,872.598]],[[-11.463,872.485],[1.428,869.599]]);
  for(let x=-7;x<=7;x+=0.05)for(const d of [0.15,0.3,0.45])
    assert.notEqual(at(x,880+11*Math.sqrt(1-x*x/256)+d).part,'Muscularis mucosae','strand in the trigone at '+x);
  assert.equal(at(-113.22,749.38).part,'Myenteric (Auerbach) plexus');
  assert.equal(at(-113.22,749.42).part,'Ganglion cell');
  stop('Ureteric openings',96,bladder,'Trigone');
  stop('Intramural ureter',16,'Ureter','Lamina propria');

  E.setPlane(1);
  const ur=sex?'Prostatic urethra':'Urethra';
  if(sex){
    trace([[-36,873],[-35.5,877],[-36.5,884],[-40,892],[-44.5,900]],[bladder,ur]);
    lip(-36.830660,879.618196,-0.64811,0.76154);lip(-34.513937,878.784793,0.81498,0.57949);
    prostateJoin(ur);
    strands(-46,868,[[-53.886,859.784],[-47.737,857.974]],[[-44.647,879.845],[-41.949,879.324]]);
    stop('Male bladder neck',32,ur,'Internal urethral sphincter')}
  else{
    trace([[-45.6,884],[-45.6,888],[-44.6,897],[-40.5,912]],[bladder,ur]);
    lip(-46.516735,890.367517,-0.69604,0.718);lip(-44.366297,890.307587,0.75487,0.65588);
    strands(-50,878,[[-54.553,872.634],[-48.766,870.14]],[[-56.645,886.338],[-54.504,888.083]]);
    stop('Female bladder neck',32,ur,'Urethral sphincter')}
  // Neither fat nor prostate should interrupt the muscular funnel at the bladder neck.
  const [x0,x1,y]=sex?[-39.8,-32,883]:[-49.5,-41.5,895];
  for(let x=x0;x<=x1;x+=0.01)assert.ok([bladder,ur].includes(at(x,y,16).organ),'gap at '+x+', '+y)}
console.log('urinary: both ureters, muscle coats, muscularis mucosae, trigone, both bladder necks, prostate base and urethra, eight lips and four tour stops passed');
