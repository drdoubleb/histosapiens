// Run after node build.js. A single worker switches between ordinary
// anatomy, matched normal implantation and the three depths of attachment.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const pas=E.pathologies.filter(v=>v.compareGroup==='pas'),c=pas[0],ids=pas.map(v=>v.id);
assert.deepEqual(ids,['accreta','increta','percreta']);
const st=c.stops.find(v=>v.id==='direct-attachment');
function field(item,key){
  const {x,y,w,h}=item.stops.find(s=>s.id===key);
  return [x,y,w,h]
}
for(const item of pas){
  assert.equal(item.normalCase,'placenta');
  assert(item.stops.every(t=>t.pl===1&&t.sex===0));
  for(const {id:key} of c.stops)
    assert.deepEqual(field(item,key),field(c,key),item.id+' / '+key+' moved')
}
assert(!E.pathologies.some(v=>v.id===c.normalCase),'reference listed as a disease');
const x=st.x*1000,y=st.y*1000,at=(u,v)=>E.identify(u,v,0.25);
const N=32;
function tile(u,v,px=1){
  const a=new Uint8ClampedArray(N*N*4);
  E.renderTile(u,v,px,N,a);
  return a
}
function select(id,pl=1,sex=0){
  E.setPathology(id);E.setPlane(pl);E.setSex(sex)
}
// Opening a direct link to the gravid overview can request a coarse
// tile before a single fine pixel has initialized the stain textures.
const overview=[];
for(const id of [...ids,c.normalCase]){
  select(id);
  for(const px of [4096,1024,512]){
    // Include the fibrin at the tip of the extrauterine projection.
    for(const [cx,cy] of [[x,y],[-80673,816343]]){
      const u=cx-16.5*px,v=cy-16.5*px;
      overview.push({id,px,u,v,a:tile(u,v,px)})
    }
  }
}
for(const {id,px,u,v,a} of overview){
  select(id);at(x,y);
  assert.deepEqual(tile(u,v,px),a,'overview depends on zoom history')
}
select('');
const resting=tile(x,y,32);
select(c.normalCase);
const normal=tile(x,y,32);
assert.notDeepEqual(normal,resting);
assert.equal(at(x,y).part,'Decidua basalis');

// Follow the same line from anterior muscle into the normal basal plate.
// In accreta the first tissue after muscle is an anchoring villus.
let edge=x;
while(edge>x-900&&at(edge,y).part!=='Myometrium')edge--;
assert(edge>x-900,'no muscle at the attachment');
let decidua=0;
for(let u=edge+1;u<edge+1500;u+=5)if(at(u,y).part==='Decidua basalis')decidua+=5;
assert(decidua>400,'thin or absent decidua in normal implantation');

// Find both sides of the normal wall independently on every row. Keep
// the actual tissue, including the fat on the far side of the serosa.
const wall=[],edges=[];
for(let v=y-11700;v<=y+16800;v+=150){
  const centre=x+0.25*(v-y);
  let inner,outer;
  for(let u=centre+2600;u>=centre-11000;u-=100){
    const p=at(u,v);
    if(inner===undefined&&p.part==='Myometrium'){
      inner=u;
      while(at(inner+1,v).part==='Myometrium')inner++;
      edges.push([inner,v])
    }
    if(p.part==='Serosa')outer??=u;
    if(inner!==undefined)wall.push({u,v,p,depth:inner-u})
  }
  assert(inner-outer>6000,'missing normal wall at '+v)
}

// A section through the cord crosses two arteries around one vein,
// surrounded by jelly and continuous with the plate at its insertion.
const cord=new Set(),vessels=[];
for(let v=775000;v<792000;v+=10){
  const p=at(-51500,v);
  cord.add(p.part);
  if(p.part.startsWith('Fetal blood in umbilical')&&p.part!==vessels.at(-1))vessels.push(p.part)
}
assert(cord.has("Wharton's jelly")&&cord.has('Amniotic epithelium'));
assert.deepEqual(vessels,['artery','vein','artery'].map(s=>'Fetal blood in umbilical '+s));
for(let u=-64000;u<=-47000;u+=100)assert(['Placenta','Umbilical cord'].includes(at(u,783500).organ));
for(let v=762000;v<844000;v+=100)assert.equal(at(-34000,v).part,'Amniotic cavity');
// The free membranes line the opposite wall and bridge the internal os.
// Coincident contours must never generate islands of placental tissue.
function membranes(x0,y0,x1,y1,outer){
  const layers=[];
  for(let i=0;i<=570;i++){
    const p=at(x0+(x1-x0)*i/570,y0+(y1-y0)*i/570);
    if(p.part!=='Amniotic cavity'&&p.part!==outer)assert.equal(p.organ,'Fetal membranes');
    if(p.part!==layers.at(-1))layers.push(p.part)
  }
  assert.deepEqual(layers,['Amniotic cavity','Amniotic epithelium','Compact layer of amnion',
    'Amniotic mesenchyme','Chorionic connective tissue','Chorionic trophoblast',outer])
}
membranes(-8340,834000,-7200,834000,'Decidua parietalis');
membranes(-12400,862810,-11575,863825,'Endocervical mucus');
const villi=new Set();
for(let u=-67000;u<-66500;u+=5)for(let v=783200;v<783700;v+=5)villi.add(at(u,v).part);
for(const name of ['Syncytiotrophoblast','Villous cytotrophoblast','Fetal capillary · red blood cell',
  'Intervillous space · maternal red blood cell'])assert(villi.has(name),name);
// Distant villi, an uninvolved basal plate and the dome of the bladder.
const remote=[[-67000,783200,1],[-74500,789300,4],[-45100,865000,128]];
const controls=remote.map(args=>tile(...args));

select(c.id);
assert.match(at(x,y).part,/Accreta.*[Aa]nchoring villus/);
assert.match(at(edge+1,y).part,/Accreta/);
// The scan runs from superior to inferior. Count distinct rows with
// villi directly against muscle, allowing spared patches.
const span=rows=>rows.at(-1)-rows[0],contacts=[];
for(const [u,v] of edges)if(/^Accreta · Anchoring villus/.test(at(u+1,v).part))contacts.push(v);
assert(contacts.length>=10&&span(contacts)>16000,'accreta confined to a narrow focus');
for(const {u,v,p} of wall)assert.deepEqual(at(u,v),p,'accreta displaced the wall at '+u+','+v);
const focus=tile(x,y,32);
assert.notDeepEqual(focus,normal);
// A switch at high power must also refresh the fitted vessels and nuclei.
const contact=tile(x-18,y-16,0.5);
select(c.normalCase);
assert.notDeepEqual(tile(x-18,y-16,0.5),contact);
select(c.id);
assert.deepEqual(tile(x-18,y-16,0.5),contact);

// Increta reaches deep muscle and leaves a covering of intact uterine
// wall. Only percreta crosses the serosa and reaches the outer fat.
const sites=[[x-100,y-80],[-67000,783200]];
// Measure vessel area in a fixed strip of outer muscle on either side
// of the breach. Both the sampled points and denominator stay fixed.
const flanks=wall.filter(({v,depth})=>depth>=5800&&depth<=7100&&
  Math.abs(v-y-1600)>4000&&Math.abs(v-y-1600)<11500);
const vessel=p=>p.part==='Myometrial artery'||p.part==='Myometrial vein';
const baseline=flanks.filter(({p})=>vessel(p)).length;
for(const id of ['increta','percreta']){
  select(id);
  const vascular=flanks.filter(({u,v})=>vessel(at(u,v))).length;
  if(id==='percreta')assert(vascular>2*baseline&&vascular>0.06*flanks.length,'missing enlarged vessels beside breach');
  else assert.equal(vascular,baseline,'outer vascular changes in increta');
  const cores=[],residual=new Set(),breach=[];
  let deep,surface,outside,maxDepth=1500;
  for(const {u,v,p,depth} of wall){
    const q=at(u,v);
    if(id==='increta'&&depth>6300)assert.deepEqual(q,p,'increta disturbed the outermost wall');
    const mid=depth>1500&&depth<4400;
    if(mid&&q.part==='Myometrium')residual.add(v);
    // Count fetal capillaries and stromal cores, so extending the
    // intervillous space or fibrin alone cannot satisfy these checks.
    if(!q.part.toLowerCase().startsWith(id+' · '))continue;
    if(p.part==='Myometrium'&&depth>maxDepth&&q.part.includes('Fetal capillary')){
      deep=[u,v];maxDepth=depth
    }
    if(!q.part.endsWith('villus · stroma'))continue;
    if(mid&&p.part==='Myometrium')cores.push(v);
    if(p.part==='Serosa'){surface??=[u,v];breach.push(v)}
    if(p.organ==='Mesentery')outside??=[u,v]
  }
  const mixed=[...new Set(cores)].filter(v=>residual.has(v));
  assert(mixed.length>=12&&span(mixed)>12000,id+' needs villi between residual bundles across the placental bed');
  assert(deep,id+' missing fetal capillaries in deep muscle');
  sites.push(deep);
  if(id==='percreta'){
    assert(surface&&outside&&span(breach)>3500,'percreta must cross a broad stretch of serosa and reach the fat');
    sites.push(surface,outside)
  }
}
// Sample the same fields at high power in both switching orders. A
// previous case must not affect the fitted fetal vessels or nuclei.
const saved=new Map();
for(const id of [c.normalCase,...ids]){
  select(id);
  remote.forEach((args,i)=>assert.deepEqual(tile(...args),controls[i],id+' changed distant tissue'));
  saved.set(id,sites.map(([u,v])=>tile(u-8,v-8,0.5)))
}
for(const id of ['increta','percreta',c.id,c.normalCase]){
  select(id);
  sites.forEach(([u,v],i)=>assert.deepEqual(tile(u-8,v-8,0.5),saved.get(id)[i],id+' depends on previous view'));
  // Reproduce the overlapping rectangle of two tiles at different origins.
  for(const [u,v] of sites)for(const px of [0.5,4,16]){
    const a=tile(u,v,px),b=tile(u+5*px,v+7*px,px);
    for(let j=0;j<N-7;j++){
      const start=4*((j+7)*N+5),other=4*j*N,len=4*(N-5);
      assert.deepEqual(a.subarray(start,start+len),b.subarray(other,other+len))
    }
  }
}
// The altered anatomy is specific to the sagittal female pelvis. Include
// a field occupied by a displaced bowel loop in the ordinary slide.
for(const [pl,sx,u,v] of [[0,0,0,838000],[1,1,-64000,774000],[1,1,x,y],[2,0,27000,53000]]){
  select('',pl,sx);const a=tile(u,v,32);
  for(const id of [...ids,c.normalCase]){E.setPathology(id);assert.deepEqual(tile(u,v,32),a)}
}
for(const [id,a] of [[c.normalCase,normal],[c.id,focus],['',resting]]){
  select(id);assert.deepEqual(tile(x,y,32),a)
}
console.log('Placenta passed: cord, cavity, villi, decidua, breadth and depth of attachment, serosa and myometrial vessels.');
