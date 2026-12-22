// Run after node build.js. Use one sagittal slide for all three moles and
// the normal placenta, including the positive control for nuclear p57.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine(null,1);
const moles=E.pathologies.filter(c=>c.compareGroup==='moles');
assert.deepEqual(moles.map(c=>c.id),['complete-mole','partial-mole','invasive-mole']);
assert.deepEqual(moles.map(c=>c.name),['Complete hydatidiform mole','Partial hydatidiform mole','Invasive mole']);
const [complete,partial,invasive]=moles,normal='placenta';
const stop=(c,id)=>c.stops.find(s=>s.id===id);
const frame=({id,x,y,w,h})=>[id,x,y,w,h];
for(const c of moles){
  assert.equal(c.normalCase,normal);
  assert.deepEqual(c.stains,['p57']);
  assert(c.stops.every(s=>s.sex===0&&s.pl===1));
  for(const id of ['gravid-uterus','villous-pattern','cisterns','villous-contour','trophoblast','villous-stroma',
    'implantation-site','myometrial-invasion','invasive-front','p57-control','p57-villus'])
    assert(stop(c,id),c.id+' / '+id);
  assert.deepEqual(c.stops.map(frame),complete.stops.map(frame),c.id+' unmatched mole findings')
}
function tile(id,x,y,px){
  E.setPathology(id);
  const a=new Uint8ClampedArray(32*32*4);
  E.renderTile(x-16*px,y-16*px,px,32,a);
  return a
}
// A direct link can request a coarse tile before any fine detail.
const cold=moles.map(c=>tile(c.id,-32000,809000,4096));
const at=(x,y)=>E.identify(x,y,0.5);
// The cord and a broad area of amniotic cavity survive only in Partial.
const cord=[-51566.51,783456.7],wall=[[-74932.48,789106.51],[-78000,791000],[-71906.62,814221.47]];
E.setPathology(normal);
const maternal=wall.map(p=>at(...p));
assert.deepEqual(maternal.map(p=>p.part),['Decidua basalis','Myometrium','Decidua basalis']);
for(const c of moles){
  E.setPathology(c.id);
  const points=wall.map(p=>at(...p));
  if(c===invasive){
    assert.deepEqual(points.slice(0,2),maternal.slice(0,2),'distant wall changed');
    assert.match(points[2].part,/^Invasive mole · /,'decidua intact at the breach')
  }else assert.deepEqual(points,maternal,c.id);
  assert.equal(at(...cord).organ,c===partial?'Umbilical cord':'Placenta');
  for(const [key,part] of [['cisterns','Hydropic villus · cistern'],['trophoblast','Syncytiotrophoblast'],
      ['villous-contour',c===partial?'Trophoblastic pseudoinclusion':'Syncytiotrophoblast']]){
    const s=stop(c,key);
    assert.equal(at(s.x*1000,s.y*1000).part,part,c.id+' / '+key)
  }
  for(let x=-44000;x<=-24000;x+=2000)for(let y=765000;y<=841000;y+=2000){
    const p=at(x,y);
    if(c!==partial)assert.equal(p.organ,'Placenta');
    else assert.equal(p.part,'Amniotic cavity')
  }
}

// Measure depth from the first bundle of normal myometrium on each
// transect. Follow the same tissue out to the serosa in every case.
const site=stop(invasive,'implantation-site'),bed=[];
E.setPathology(normal);
for(let y=site.y*1000-10000;y<=site.y*1000+10000;y+=1000){
  let inner,outer;
  for(let x=site.x*1000+6500;x>=site.x*1000-11000;x-=150){
    const p=at(x,y);
    if(p.part==='Myometrium')inner??=x;
    if(inner!==undefined)bed.push({x,y,p,depth:inner-x});
    if(p.part==='Serosa'){outer=x;break}
  }
  assert(inner-outer>6000,'missing normal uterine wall at '+y)
}
const cores=new Set(),muscle=new Set(),deep=new Set();
for(const c of moles){
  E.setPathology(c.id);
  for(const {x,y,p,depth} of bed){
    const q=at(x,y);
    if(c!==invasive||depth>=6000)assert.deepEqual(q,p,c.id+' altered wall at '+x+','+y);
    else if(p.part==='Myometrium'&&depth>1500&&depth<4000){
      deep.add(q.part);
      if(q.part==='Invasive mole · Hydropic villus · stroma')cores.add(y);
      if(q.part==='Myometrium')muscle.add(y)
    }
  }
}
// Hemorrhage or trophoblast alone must not count as invading villi.
assert([...cores].filter(y=>muscle.has(y)).length>=4,'missing villi among residual muscle bundles');
for(const part of ['Hydropic villus · cistern','Villous cytotrophoblast','hemorrhage','necrosis'])
  assert(deep.has('Invasive mole · '+part),'missing intramural '+part);

// Sample corresponding H&E and p57 pixels throughout a field. A brown
// signal should coincide with dark nuclei, leaving the cytoplasm pale.
function field(c,key,radius=24){
  E.setPathology(c.id);
  const {x,y,w,h}=stop(c,key),step=(h||w)/(2*radius);
  const counts={};
  for(let i=-radius;i<=radius;i++)for(let j=-radius;j<=radius;j++){
    const u=x*1000+i*step,v=y*1000+j*step;
    E.setStain();
    const {part,rgb:[r,,b]}=at(u,v);
    E.setStain('p57');
    const p=at(u,v),signal=p.rgb[0]-p.rgb[2],nucleus=b-r>20;
    assert.equal(p.part,part,c.id+' / '+key+' p57 registration');
    const a=counts[part]??={total:0,nuclei:0,dab:0,overlap:0,blue:0};
    a.total++;a.nuclei+=nucleus;a.dab+=signal>40;
    a.overlap+=nucleus&&signal>40;a.blue+=nucleus&&signal<-20
  }
  E.setStain();
  return counts
}
function marker(counts,part,positive){
  const a=counts[part];
  assert(a?.nuclei>5,part+' nuclei missing');
  if(positive)assert(a.overlap>a.nuclei*0.35&&a.overlap>a.dab*0.65,part+' missing nuclear p57');
  else assert(a.dab===0&&a.blue>a.nuclei*0.5,part+' expected blue nuclei without p57')
}
const reference={id:normal,stops:complete.stops};
for(const c of [reference,...moles]){
  marker(field(c,'p57-control'),'Decidua basalis',true);
  const a=field(c,'p57-villus'),positive=c===partial||c===reference;
  marker(a,'Villous cytotrophoblast',positive);
  marker(a,c===reference?'Chorionic villus · stroma':'Villous stromal cell',positive);
  marker(a,'Syncytiotrophoblast',false)
}
const invaded=field(invasive,'myometrial-invasion',32);
for(const part of ['Villous cytotrophoblast','Villous stromal cell','Syncytiotrophoblast'])
  marker(invaded,'Invasive mole · '+part,false);
assert(!Object.keys(invaded).some(p=>/Fetal|Small villus/.test(p)));
const front=field(invasive,'invasive-front',12);
for(const part of ['Myometrium','Invasive mole · Hydropic villus · stroma','Invasive mole · Villous cytotrophoblast'])
  assert(front[part]?.total>10,'missing '+part+' at the invasive front');

const [chm,phm]=[complete,partial].map(c=>field(c,'villous-pattern',65));
// Both fields contain swollen villi with cisterns. Complete shows a
// thicker mantle of cytotrophoblast, without the small vascular villi.
for(const a of [chm,phm]){
  assert(a['Hydropic villus · stroma']?.total>500);
  assert(a['Hydropic villus · cistern']?.total>100)
}
assert(chm['Villous cytotrophoblast'].total>1.5*phm['Villous cytotrophoblast'].total);
assert(chm['Stromal karyorrhexis']);
assert(!Object.keys(chm).some(p=>/Fetal|Small villus/.test(p)));
assert(phm['Small villus · stroma']?.total>100);
marker(phm,'Fetal endothelium',false);
assert(field(partial,'villous-stroma')['Fetal capillary · nucleated red blood cell']?.nuclei>0);
// The complete and invasive specimens share the same villi in the
// cavity. Only the invasive case should alter the muscle at the front.
const pattern=stop(invasive,'villous-pattern'),edge=stop(invasive,'invasive-front');
const cavity=id=>tile(id,pattern.x*1000,pattern.y*1000,128);
assert.deepEqual(cavity(complete.id),cavity(invasive.id));
for(const stain of ['p57','']){
  E.setStain(stain);
  const detail=id=>tile(id,edge.x*1000,edge.y*1000,2);
  const intact=detail(normal),lesion=detail(invasive.id);
  assert.notDeepEqual(lesion,intact);
  for(const id of [normal,partial.id,complete.id])assert.deepEqual(detail(id),intact,id+' failed to restore muscle');
  assert.deepEqual(detail(invasive.id),lesion,'invasive front changed after switching')
}
for(const [i,c] of moles.entries())
  assert.deepEqual(tile(c.id,-32000,809000,4096),cold[i],c.id+' overview changed after switching');
console.log('Molar pregnancy passed. Cavity, villous populations, depth of invasion, spared wall and nuclear p57 controls.');
