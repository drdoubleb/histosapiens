// Sample the visible mucosa from the surface to the muscularis mucosae.
// These are checks on the proportions in the drawing, not diagnostic cutoffs.
const assert=require('node:assert/strict'),{engine,BUILD,stops,rng}=require('./lib');
const E=engine(BUILD,0,0),tour=new Map(stops().map(s=>[s.t,s]));
// A new worker can receive a low-power tile before it has ever needed
// the fine-grain stain tables. Warming it up must not change that tile.
function bodyTile(){
  const tile=new Uint8ClampedArray(64*64*4);
  E.renderTile(112800,611200,24,64,tile);
  return tile}
const cold=bodyTile();
// Cross the fork, mid-gland and base at half-micron intervals. Dark
// nuclear stain should fall inside a cell, clear of the lumen and septa.
function glandRows(){
  const cell=p=>['Chief cell','Parietal cell','Mucous neck cell'].includes(p);
  let nuclei=0,lumens=0,septa=0;
  for(const x0 of [113030,113300,113480,113665])for(let i=0;i<5;i++){
    const x=x0+7*i;
    let last=null;
    for(let y=611680;y<=612320;y+=0.5){
      const a=E.identify(x,y,0.5);
      if(cell(a.part)&&a.rgb[0]<145)nuclei++;
      if(last&&last.part!==a.part){
        if(a.part==='Gland lumen')lumens++;
        if(a.part==='Lamina propria')septa++;
        for(const q of [last,a])if(cell(q.part))assert.ok(q.rgb[0]>=145,'cut nucleus at '+x+', '+y)}
      last=a}}
  assert.ok(nuclei>500&&lumens>50&&septa>100,'expected nuclei, lumens and septa across body glands')}
glandRows();
assert.deepEqual(bodyTile(),cold);
// Follow the old diagonal seam across a cardiac fold (coordinates in µm).
// Points a micron apart should differ only when they straddle a real
// boundary such as the side of a gland. The old slope jump changed 64%.
function cardiacFold(){
  for(const px of [0.25,0.5,1,4]){
    let changed=0,total=0;
    const labels=new Set();
    for(let x=46000;x<46600;x+=0.5){
      const y=577541.5-0.533*(x-46350);
      const a=E.identify(x,y-0.5,px).part,b=E.identify(x,y+0.5,px).part;
      if(a!==b)changed++;
      total++;labels.add(a)}
    for(const part of ['Cardiac mucous cell','Gland lumen','Surface mucous cells'])
      assert.ok(labels.has(part),'cardiac fold missing '+part);
    assert.ok(changed<0.15*total,'abrupt gland displacement across cardiac fold at '+px+' µm/px')}
}
function field(region,x,y,dx,dy){
  const labels=new Set(),name='Stomach · '+region;
  let deepest=0;
  for(let j=-12;j<=12;j++){
    const at=(i,px)=>E.identify(x*1000+i*dx+j*11*dy,y*1000+i*dy-j*11*dx,px);
    const row=[];
    for(let i=-1100;i<=1100;i+=10){
      const q=at(i,45);
      if(q.organ===name&&q.part==='Mucosa')row.push(i)}
    assert.ok(row.length>62,name+' at '+x+', '+y);
    for(const i of row){
      const q=at(i,1);
      assert.equal(q.organ,name);labels.add(q.part);
      if(q.part==='Gastric pit')deepest=Math.max(deepest,(i-row[0])/(row.at(-1)-row[0]))}}
  for(const l of ['Surface mucous cells','Gastric pit','Muscularis mucosae'])assert.ok(labels.has(l),name+' missing '+l);
  const oxy=region==='body'||region==='fundus';
  for(const l of ['Parietal cell','Chief cell'])assert.equal(labels.has(l),oxy,name+' '+l);
  assert.equal(labels.has('Pyloric mucous cell'),region==='antrum');
  assert.equal(labels.has('Cardiac mucous cell'),region==='cardia');
  assert.ok(labels.has('Gland lumen'));
  const [lo,hi]=oxy?[0.16,0.31]:region==='antrum'?[0.43,0.68]:[0.2,0.42];
  assert.ok(deepest>lo&&deepest<hi,name+' pit fraction '+deepest);
  return Math.round(100*deepest)+'%'}
// Trace the interface itself. A pit or crypt opening sideways into
// another organ here means the boundary has cut a gland in two.
function zLine(sag){
  for(const x0 of sag?[-27.14,-22.67]:[44.32,46.86])for(let i=70;i<610;i+=15){
    const x=x0*1000+(x0<(sag?-25:45)?-i:i),y=sag?576000:576000-(3000+0.592*(x-47500))/0.806;
    assert.equal(E.identify(x,y-1,1).organ,'Esophagus');
    const p=E.identify(x,y+1,1);
    assert.equal(p.organ,'Stomach · cardia');
    assert.doesNotMatch(p.part,/lumen|pit/i)}
}
function pylorus(){
  for(const [x,y] of [[26000,664000],[30300,673160]])for(let i=0;i<=285;i+=15){
    const Y=y+(x===26000?-i:i);
    let lo=x-650,hi=x+250;
    while(hi-lo>0.5){
      const X=(lo+hi)/2;
      if(E.identify(X,Y,1).organ==='Duodenum')lo=X;else hi=X}
    const a=E.identify(lo,Y,1),b=E.identify(hi,Y,1);
    assert.equal(a.organ,'Duodenum');
    assert.equal(b.organ,'Stomach · antrum');
    for(const p of [a,b])assert.doesNotMatch(p.part,/lumen|pit/i)}
  // The circular coat thickens on both lips, with the longitudinal
  // muscle and serosa still outside it. Check through the shared wall.
  for(const px of [1,4,16]){
    for(const [x,y] of [[24000,662000],[30150,675500]])assert.equal(E.identify(x,y,px).part,'Pyloric sphincter');
    for(let x=29500;x<=30700;x+=40){
      assert.equal(E.identify(x,677100,px).part,'Longitudinal smooth muscle');
      assert.equal(E.identify(x,677490,px).part,'Serosa')}}
}
function coats(points){
  for(const [x,y,layer] of points)for(const px of [1,4,16])
    assert.equal(E.identify(x,y,px).part,layer+' smooth muscle')}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);cardiacFold();zLine(false);pylorus();
  coats([[115140,612000,'Oblique'],[115950,612000,'Circular'],[117040,612000,'Longitudinal']]);
  for(const title of ['Gastric cardia','Gastric fundus','Gastric antrum']){
    const s=tour.get(title),name=title.split(' ')[1];
    for(const px of [0.25,1,4.9,5,14,39.9,40,64])assert.equal(E.identify(s.x*1000,s.y*1000,px).organ,'Stomach · '+name)}
  const f=field('fundus',82,569.42,0,-1),b=field('body',113.3,612,1,0),
    a=field('antrum',49,674,0,1),c=field('cardia',46.25,577.3,-1,0);
  console.log(sex?'Male':'Female','deepest pit as share of mucosa, fundus',f,'body',b,'antrum',a,'cardia',c);
  for(const [x,y] of [[79,663.45],[55,649.25]]){
    const parts=new Set();
    for(let i=-700;i<=700;i+=20)for(let j=-300;j<=300;j+=20)parts.add(E.identify(x*1000+i,y*1000+j,1).part);
    for(const l of ['Parietal cell','Pyloric mucous cell'])assert.ok(parts.has(l),'mixed glands at '+x+', '+y)}
  E.setPlane(1);zLine(true);
  coats([[-64000,648200,'Oblique'],[-64000,649150,'Circular'],[-64000,650100,'Longitudinal']]);
  field('cardia',-21.2,579,1,0);field('cardia',-27.65,578,-1,0);field('body',-64,645,0,1)}
// The circular coat should keep its mean light as its nuclei fade.
for(const [plane,x,y] of [[0,45,565],[0,25,550],[0,30.15,675.5],[1,-49,586]]){
  E.setPlane(plane);
  const random=rng(11),pts=Array.from({length:5400},()=>[1000*x+1600*(random()-0.5),1000*y+1600*(random()-0.5)]);
  let last;
  for(const px of [0.5,1,2,4,8,16]){
    const mean=[0,0,0];
    for(const [X,Y] of pts){
      const {rgb}=E.identify(X,Y,px);
      for(let k=0;k<3;k++)mean[k]+=rgb[k]/pts.length}
    if(last)assert(Math.hypot(...mean.map((v,k)=>v-last[k]))<4,'muscle zoom step at '+[x,y,px]);
    last=mean
  }
}
console.log('Regional gastric mucosa passed in both anatomies and both abdominal sections.');
