// Run after node build.js. Compare the same field at each switch, including
// the matched gravid control for acute inflammation and the resting uterus
// for the intermediate trophoblast differential.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine(null,1);
const chorio=E.pathologies.find(c=>c.id==='chorioamnionitis');
const group=E.pathologies.filter(c=>c.compareGroup==='trophoblast'),markers=['hpl','p63','ki67'];
const stop=(c,id)=>c.stops.find(s=>s.id===id);
assert.equal(chorio.normalCase,'placenta');
assert.deepEqual(group.map(c=>c.id).sort(),['eps','ett','pstt']);
for(const c of [chorio,...group])assert(c.stops.every(s=>s.sex===0&&s.pl===1),c.id);
const frames=c=>c.stops.map(({id,x,y,w,h,stain})=>[id,x,y,w,h,stain]);
for(const c of group){
  assert(!c.normalCase,c.id+' should use the resting uterus');
  assert.deepEqual(frames(c),frames(group[0]),c.id+' unmatched fields');
  for(const mode of markers){
    assert(c.stains.includes(mode));
    assert.equal(stop(c,mode).stain,mode)
  }
}

function field(id,{x,y},w,h,n,px=0.5,stain=''){
  E.setPathology(id);E.setStain(stain);
  const result=[];
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)
    result.push(E.identify(x*1000+w*((i+0.5)/n-0.5),y*1000+h*((j+0.5)/n-0.5),px));
  return result
}

// Locate individual neutrophils against the layers they replace in Normal
// placenta. White cells circulating in a vessel do not count as funisitis.
E.setPathology(chorio.id);
for(const [id,px,label] of [
  ['neutrophils',0.5,'Maternal neutrophil'],
  ['amnion',6,'Acute chorioamnionitis · Amniotic mesenchyme'],
  ['phlebitis',6,'Funisitis · Umbilical phlebitis'],
  ['arteritis',6,'Funisitis · Umbilical arteritis'],
  ['funisitis',6,"Funisitis · Wharton's jelly"]
]){
  const {x,y}=stop(chorio,id);
  assert.equal(E.identify(x*1000,y*1000,px).part,label,id)
}
for(const [key,w,h,target,layers] of [
  ['free-membranes',660,2400,'Maternal neutrophil',['Amniotic mesenchyme','Chorionic connective tissue']],
  ['cord',2400,8200,'Fetal neutrophil',['Umbilical vein','Umbilical artery',"Wharton's jelly"]]
]){
  const frame=stop(chorio,key),base=field('placenta',frame,w,h,40),
    inflamed=field(chorio.id,frame,w,h,40),hits=new Map();
  inflamed.forEach(({part,organ},i)=>{
    const control=base[i];
    assert.equal(organ,control.organ);
    if(/^(Fetal|Maternal) neutrophil$/.test(part)){
      assert.equal(part,target);
      hits.set(control.part,(hits.get(control.part)||0)+1)
    }
    if(control.part.startsWith('Fetal blood in umbilical'))assert.deepEqual(inflamed[i],control)
  });
  for(const name of layers)assert(hits.get(name)>5,target+' missing from '+name);
  // Both responses must still form a visible band at scanning power.
  const normal=field('placenta',frame,w,h,24,9),scan=field(chorio.id,frame,w,h,24,9);
  let dark=0;
  for(let i=0;i<scan.length;i++)if(normal[i].rgb[0]-scan[i].rgb[0]>4)dark++;
  assert(dark>60,key+' infiltrate too focal or pale at low power')
}
const placenta=E.pathologies.find(c=>c.id==='accreta');
for(const key of ['chorionic-villi','decidua-basalis']){
  const frame=stop(placenta,key);
  assert.deepEqual(field(chorio.id,frame,frame.w,frame.w,12),field('placenta',frame,frame.w,frame.w,12),
    key+' altered by chorioamnionitis')
}

// At low power, EPS preserves muscle and glands between clusters of cells.
// The tumors replace much more of the wall, with geographic necrosis in ETT.
for(const c of group){
  const density=(id,n,px)=>{
    const f=stop(c,id),samples=field(c.id,f,f.w,f.h||f.w,n,px);
    return name=>samples.filter(p=>p.part===name).length/samples.length
  };
  const area=density('architecture',40,12),vessel=density('vessel',30,8),edge=density('edge',26,12);
  const muscle=edge('Myometrium');
  assert(c.id==='eps'?muscle>0.6:muscle>0.1&&muscle<0.7,c.id+' muscle at lesion margin');
  if(c.id!=='ett'){
    const prefix=c.id.toUpperCase()+' · ';
    assert(vessel('Maternal blood')>0.03&&vessel(prefix+'mural trophoblast')>0.03&&
      vessel(prefix+'fibrinoid')>0.01,c.id+' remodeled vessel')
  }
  if(c.id==='eps'){
    assert(area('EPS · decidua')>0.05&&area('Endometrial gland')>0.01&&area('Myometrium')>0.2,
      'EPS should preserve glands and muscle');
    assert(density('cytology',24,0.5)('EPS · multinucleated trophoblast')>0.02,'EPS cytology')
  }else if(c.id==='ett'){
    assert(area('ETT · geographic necrosis')>0.05&&area('ETT · hyaline material')>0.02&&
      area('ETT · chorionic-type trophoblast')>0.1,'ETT nests');
    assert(vessel('Blood in tumor vessel')>0,'ETT vessel')
  }else{
    assert(area('PSTT · implantation-site trophoblast')>0.35,'PSTT sheets')
  }
}

// The same crosshair should land on a preserved gland, a confluent
// sheet and a zone of necrosis as the user changes specimens.
for(const c of group){
  const {x,y}=stop(c,'lining');
  E.setPathology(c.id);
  const expected={eps:'Endometrial gland',pstt:'PSTT · implantation-site trophoblast',ett:'ETT · geographic necrosis'};
  assert.equal(E.identify(x*1000,y*1000,0.25).part,expected[c.id])
}

// Estimate nuclear and cytoplasmic localization by measuring brown signal
// over H&E chromatin and over the rest of the cell separately. These are
// pixel fractions in a teaching field, not clinical labeling indices.
for(const c of group)for(const mode of markers){
  const frame=stop(c,mode),w=frame.w,he=field(c.id,frame,w,w,52),
    ihc=field(c.id,frame,w,w,52,0.5,mode);
  let nuclei=0,cytoplasm=0,nuclearDab=0,cytoplasmicDab=0;
  he.forEach(({part,rgb:[r,,b]},i)=>{
    if(!part.endsWith('trophoblast'))return;
    const [red,,blue]=ihc[i].rgb,dab=red-blue>32;
    if(b-r>18){nuclei++;nuclearDab+=dab}
    else{cytoplasm++;cytoplasmicDab+=dab}
  });
  const tag=c.id+' '+mode,n=nuclearDab/nuclei,k=cytoplasmicDab/cytoplasm;
  assert(nuclei>50&&cytoplasm>200,tag+' too few cells in guided field');
  if(mode==='hpl'){
    assert(n<0.1,tag+' should spare nuclei');
    assert(c.id==='ett'?k>0.01&&k<0.3:k>0.6,tag+' cytoplasmic expression')
  }else{
    assert(k<0.04,tag+' should spare cytoplasm');
    if(mode==='p63')assert(c.id==='ett'?n>0.55:n===0,tag+' chorionic-type marker');
    else assert(c.id==='eps'?n===0:n>0.03&&n<0.45,tag+' proliferating nuclei')
  }
}

// In a single engine, switch directly between the three stained views.
// The H&E checks in pathology.js cover the same points without markers.
for(const mode of markers){
  const frame=stop(group[0],mode),capture=id=>field(id,frame,frame.w,frame.w,10,0.5,mode);
  const normal=capture(''),snapshots=group.map(c=>capture(c.id));
  for(const p of normal)assert(p.rgb[0]-p.rgb[2]<32,mode+' in resting uterus');
  E.setSex(1);
  const male=capture('');
  for(const c of group)assert.deepEqual(capture(c.id),male,c.id+' '+mode+' in male pelvis');
  E.setSex(0);
  for(let i=group.length-1;i>=0;i--)assert.deepEqual(capture(group[i].id),snapshots[i],mode+' after comparison');
  assert.deepEqual(capture(''),normal,mode+' after reset')
}
console.log('Gestational cases passed. Maternal and fetal inflammation, uterine architecture, hPL, p63 and Ki-67.');
