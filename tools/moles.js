// Run after node build.js. Use one sagittal slide for both moles and
// the normal placenta, including the positive control for nuclear p57.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine(null,1);
const moles=E.pathologies.filter(c=>c.compareGroup==='moles');
assert.deepEqual(moles.map(c=>c.id),['complete-mole','partial-mole']);
const [complete,partial]=moles,normal='placenta';
const stop=(c,id)=>c.stops.find(s=>s.id===id);
for(const c of moles){
  assert.equal(c.name,(c===complete?'Complete':'Partial')+' hydatidiform mole');
  assert.equal(c.normalCase,normal);
  assert.deepEqual(c.stains,['p57']);
  assert(c.stops.every(s=>s.sex===0&&s.pl===1));
  for(const id of ['gravid-uterus','villous-pattern','cisterns','villous-contour','trophoblast','villous-stroma','p57-control','p57-villus'])
    assert(stop(c,id),c.id+' / '+id)
}
const frame=({id,x,y,w,h})=>[id,x,y,w,h];
assert.deepEqual(complete.stops.map(frame),partial.stops.map(frame),'unmatched mole findings');
function tile(id,x,y,px){
  E.setPathology(id);
  const a=new Uint8ClampedArray(32*32*4);
  E.renderTile(x-16*px,y-16*px,px,32,a);
  return a
}
// A direct link can request a coarse tile before any fine detail.
const cold=moles.map(c=>tile(c.id,-32000,809000,4096));
const at=(x,y)=>E.identify(x,y,0.5);
// The cord and a broad area of amniotic cavity survive in Partial.
// Neither mole should displace the decidua or invade the myometrium.
const cord=[-51566.51,783456.7],wall=[[-74932.48,789106.51],[-78000,791000],[-71906.62,814221.47]];
E.setPathology(normal);
const maternal=wall.map(p=>at(...p));
assert.deepEqual(maternal.map(p=>p.part),['Decidua basalis','Myometrium','Decidua basalis']);
for(const c of moles){
  E.setPathology(c.id);
  assert.deepEqual(wall.map(p=>at(...p)),maternal,c.id);
  assert.equal(at(...cord).organ,c===complete?'Placenta':'Umbilical cord');
  for(const [key,part] of [['cisterns','Hydropic villus · cistern'],['trophoblast','Syncytiotrophoblast'],
      ['villous-contour',c===partial?'Trophoblastic pseudoinclusion':'Syncytiotrophoblast']]){
    const s=stop(c,key);
    assert.equal(at(s.x*1000,s.y*1000).part,part,c.id+' / '+key)
  }
  for(let x=-44000;x<=-24000;x+=2000)for(let y=765000;y<=841000;y+=2000){
    const p=at(x,y);
    if(c===complete)assert.equal(p.organ,'Placenta');
    else assert.equal(p.part,'Amniotic cavity')
  }
}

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
  const a=field(c,'p57-villus');
  marker(a,'Villous cytotrophoblast',c!==complete);
  marker(a,c===reference?'Chorionic villus · stroma':'Villous stromal cell',c!==complete);
  marker(a,'Syncytiotrophoblast',false)
}
const [chm,phm]=moles.map(c=>field(c,'villous-pattern',65));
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
for(const [i,c] of moles.entries())
  assert.deepEqual(tile(c.id,-32000,809000,4096),cold[i],c.id+' overview changed after switching');
console.log('Molar pregnancy passed. Cavity, villous populations and nuclear p57 controls.');
