// Run after node build.js. A single worker switches between ordinary
// anatomy, matched normal implantation and focal placenta accreta.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const c=E.pathologies.find(v=>v.id==='accreta'),st=c.stops.find(v=>v.id==='direct-attachment');
assert.equal(c.normalCase,'placenta');
assert(!E.pathologies.some(v=>v.id===c.normalCase),'reference listed as a disease');
assert(c.stops.every(t=>t.pl===1&&t.sex===0));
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
for(const id of [c.id,c.normalCase]){
  select(id);
  for(const px of [4096,1024,512]){
    const u=x-16.5*px,v=y-16.5*px;
    overview.push({id,px,u,v,a:tile(u,v,px)})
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
const wall=[];
for(let v=y-4500;v<=y+4500;v+=100)for(let u=x-9000;u<=x+2200;u+=100){
  const p=at(u,v);
  if(p.part==='Myometrium'||p.part==='Serosa')wall.push([u,v,p])
}
assert(wall.length>1000);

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
const free=tile(-67000,783200);

select(c.id);
assert.match(at(x,y).part,/Accreta.*[Aa]nchoring villus/);
assert.match(at(edge+1,y).part,/Accreta/);
for(const [u,v,p] of wall)assert.deepEqual(at(u,v),p,'muscle or serosa displaced at '+u+','+v);
assert.deepEqual(tile(-67000,783200),free,'distant villi changed');
const focus=tile(x,y,32);
assert.notDeepEqual(focus,normal);
// A switch at high power must also refresh the fitted vessels and nuclei.
const contact=tile(x-18,y-16,0.5);
select(c.normalCase);
assert.notDeepEqual(tile(x-18,y-16,0.5),contact);
select(c.id);
assert.deepEqual(tile(x-18,y-16,0.5),contact);
// Reproduce the overlapping rectangle of two tiles at different origins.
for(const [u,v] of [[x-100,y-80],[-67000,783200]])for(const px of [0.5,4,16]){
  const a=tile(u,v,px),b=tile(u+5*px,v+7*px,px);
  for(let j=0;j<N-7;j++){
    const start=4*((j+7)*N+5),other=4*j*N,len=4*(N-5);
    assert.deepEqual(a.subarray(start,start+len),b.subarray(other,other+len))
  }
}
// The altered anatomy is specific to the sagittal female pelvis. Include
// a field occupied by a displaced bowel loop in the ordinary slide.
for(const [pl,sx,u,v] of [[0,0,0,838000],[1,1,-64000,774000],[1,1,x,y],[2,0,27000,53000]]){
  select('',pl,sx);const a=tile(u,v,32);
  for(const id of [c.id,c.normalCase]){E.setPathology(id);assert.deepEqual(tile(u,v,32),a)}
}
for(const [id,a] of [[c.normalCase,normal],[c.id,focus],['',resting]]){
  select(id);assert.deepEqual(tile(x,y,32),a)
}
console.log('Placenta passed: cord, cavity, villi, decidua, direct attachment and preserved muscle across cases.');
