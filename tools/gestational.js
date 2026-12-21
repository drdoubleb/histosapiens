// Run after node build.js. Compare the same field at each switch, including
// the matched gravid control for acute inflammation and the resting uterus
// for the uterine trophoblast differential.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine(null,1);
const chorio=E.pathologies.find(c=>c.id==='chorioamnionitis');
const group=E.pathologies.filter(c=>c.compareGroup==='trophoblast'),markers=['hpl','p63','ki67','hcg'];
const stop=(c,id)=>c.stops.find(s=>s.id===id);
assert.equal(chorio.normalCase,'placenta');
assert.deepEqual(group.map(c=>c.id).sort(),['choriocarcinoma','eps','ett','psn','pstt']);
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
  const muscle=edge('Myometrium'),benign=c.id==='eps'||c.id==='psn';
  assert(benign?muscle>0.6:muscle>0.1&&muscle<0.7,c.id+' muscle at lesion margin');
  if(c.id==='psn'){
    const bed=density('endometrium',48,4),cells=density('cytology',32,0.5);
    assert(bed('PSN · hyaline material')>0.1&&bed('Endometrial gland')>0.02&&
      area('PSN · hyaline material')<0.1,'PSN should be a small hyalinized endometrial focus');
    assert(cells('PSN · chorionic-type trophoblast')>0.04&&cells('PSN · degenerating trophoblast')>0&&
      cells('PSN · hyaline material')>0.25,'PSN cells should be scattered in hyaline material');
    for(const key of ['edge','vessel']){
      const frame=stop(c,key);
      assert.deepEqual(field(c.id,frame,600,600,12),field('',frame,600,600,12),'PSN changed deep '+key)
    }
    continue
  }
  if(c.id==='choriocarcinoma'){
    const cells=density('cytology',32,0.5);
    assert(area('Choriocarcinoma · hemorrhage')>0.1&&area('Choriocarcinoma · necrosis')>0.05,
      'Choriocarcinoma should be hemorrhagic and necrotic at low power');
    assert(cells('Choriocarcinoma · cytotrophoblast')>0.1&&cells('Choriocarcinoma · syncytiotrophoblast')>0.05,
      'Choriocarcinoma should show both cell populations in the same field');
    assert(vessel('Choriocarcinoma · vascular invasion')>0&&vessel('Maternal artery · residual media')>0&&
      vessel('Maternal blood')>0,'Choriocarcinoma should invade a recognizable vessel');
    // The matched EPS vessel provides a map of the lumen before invasion.
    const f=stop(c,'vessel'),reference=field('eps',f,f.w,f.w,22,8),invaded=field(c.id,f,f.w,f.w,22,8);
    assert(invaded.filter(({part},i)=>reference[i].part==='Maternal blood'&&part.endsWith('trophoblast')).length>3,
      'Choriocarcinoma should cross the wall into the vessel lumen');
    continue
  }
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

// Check the structures targeted by the crosshair as specimens change.
for(const [id,key,expected] of [
  ['eps','lining','Endometrial gland'],
  ['pstt','lining','PSTT · implantation-site trophoblast'],
  ['ett','lining','ETT · geographic necrosis'],
  ['choriocarcinoma','lining','Choriocarcinoma · necrosis'],
  ['choriocarcinoma','glands','Choriocarcinoma · hemorrhage']
]){
  const {x,y}=stop(group.find(c=>c.id===id),key);
  E.setPathology(id);
  assert.equal(E.identify(x*1000,y*1000,0.25).part,expected,id+' '+key)
}

// Sample the anterior lining in micrometres along and perpendicular to
// the wall at the crown of the nodule. Count separate lumen crossings on
// each transect, so simply widening a straight gland cannot mimic coiling.
const lining=(t,d)=>E.identify(-21800+0.837*t+0.547*d,852930+0.547*t-0.837*d,3);
function glands(id){
  E.setPathology(id);
  let area=0,coils=0,rims=0;
  for(let t=-6000;t<=6000;t+=110){
    let inside=false,crossings=0;
    for(let d=120;d<=3300;d+=70){
      const part=lining(t,d).part,lumen=part==='Gland lumen';
      if(lumen||part==='Endometrial gland')area++;
      if(lumen){
        if(!inside)crossings++;
        // Follow each sampled lumen in tumor to its epithelial rim.
        // Only its mouth may open directly into the uterine cavity.
        if(id==='pstt'||id==='ett')for(const [dt,dd] of [[1,0],[-1,0],[0,1],[0,-1]]){
          for(let r=3;r<=900;r+=3){
            const next=lining(t+r*dt,d+r*dd).part;
            if(next==='Gland lumen')continue;
            if(next==='Endometrial gland')rims++;
            else assert(next==='Surface epithelium'||next==='Uterine cavity',
              id+' gland lumen abuts '+next+' near '+[t,d]);
            break
          }
        }
      }
      inside=lumen
    }
    if(crossings>=3)coils++
  }
  return {area,coils,rims}
}
const normalGlands=glands(''),eps=glands('eps'),pstt=glands('pstt'),ett=glands('ett');
assert(eps.area>normalGlands.area*0.5&&eps.coils>10&&eps.coils>2*normalGlands.coils,'EPS coiled glands');
assert(pstt.area<eps.area/3&&pstt.rims>25,'PSTT should retain only scattered intact glands');
assert(ett.area<eps.area/3&&ett.rims>5,'ETT should compress the overlying glands');
assert.deepEqual(glands(''),normalGlands,'glands after returning to normal');

// Locate both walls independently from inside the canal. Its narrowing
// should peak over the crown and fade towards both shoulders.
for(const t of [-5000,-900,0,900,5000]){
  const boundary=direction=>{
    for(let d=-900;d>-3000&&d<400;d+=direction*8){
      const {part}=lining(t,d);
      if(part!=='Lumen'&&part!=='Uterine cavity')return d
    }
    assert.fail('missing uterine wall at '+t)
  };
  E.setPathology('');
  const front=boundary(1),back=boundary(-1),posterior=lining(t,back-100);
  E.setPathology('ett');
  const lift=front-boundary(1);
  assert(Math.abs(t)<1000?lift>520&&lift<730:lift>=0&&lift<250,'ETT displacement at '+t);
  assert.equal(boundary(-1),back,'ETT shifted opposite wall');
  assert.deepEqual(lining(t,back-100),posterior,'ETT changed opposite lining')
}

// Estimate nuclear and cytoplasmic localization by measuring brown signal
// over H&E chromatin and over the rest of the cell separately. These are
// pixel fractions in a teaching field, not clinical labeling indices.
function signal(he,ihc,tag,cell){
  let nuclei=0,cytoplasm=0,nuclearDab=0,cytoplasmicDab=0;
  he.forEach(({part,rgb:[r,,b]},i)=>{
    if(cell?part!==cell:!part.endsWith('trophoblast'))return;
    const [red,,blue]=ihc[i].rgb,dab=red-blue>32;
    if(b-r>18){nuclei++;nuclearDab+=dab}
    else{cytoplasm++;cytoplasmicDab+=dab}
  });
  assert(nuclei>50&&cytoplasm>200,tag+' too few cells in guided field');
  return {n:nuclearDab/nuclei,k:cytoplasmicDab/cytoplasm}
}
for(const c of group)for(const mode of markers){
  const frame=stop(c,mode),w=frame.w,count=c.id==='psn'||c.id==='choriocarcinoma'?64:52,
    he=field(c.id,frame,w,w,count),ihc=field(c.id,frame,w,w,count,0.5,mode),tag=c.id+' '+mode;
  if(c.id==='choriocarcinoma'){
    // A brown rim around an unstained core and brown nuclei in the core
    // can give the same total stain. Check the two populations separately.
    const mono=signal(he,ihc,tag,'Choriocarcinoma · cytotrophoblast'),
      sync=signal(he,ihc,tag,'Choriocarcinoma · syncytiotrophoblast');
    if(mode==='hcg'||mode==='hpl'){
      assert(sync.n<0.1&&mono.n<0.1&&mono.k<0.02,tag+' should spare nuclei and cytotrophoblast');
      assert(mode==='hcg'?sync.k>0.6:sync.k>0.01&&sync.k<0.4,tag+' syncytial cytoplasm')
    }else{
      assert(sync.n===0&&sync.k<0.04&&mono.k<0.04,tag+' should spare syncytium and cytoplasm');
      assert(mode==='ki67'?mono.n>0.45:mono.n>0&&mono.n<0.25,tag+' cytotrophoblast nuclei')
    }
    continue
  }
  const {n,k}=signal(he,ihc,tag),chorionic=c.id==='ett'||c.id==='psn';
  if(mode==='hcg'){
    assert(n<0.1&&k<0.25,tag+' should lack diffuse staining');
    if(c.id==='eps'||c.id==='psn')assert(k===0,tag+' should be negative in this example');
    else assert(k>0,tag+' should show focal staining')
  }else if(mode==='hpl'){
    assert(n<0.1,tag+' should spare nuclei');
    assert(chorionic?k>0.01&&k<0.3:k>0.6,tag+' cytoplasmic expression')
  }else{
    assert(k<0.04,tag+' should spare cytoplasm');
    if(mode==='p63')assert(chorionic?n>0.55:n===0,tag+' chorionic-type marker');
    else if(c.id==='psn')assert(n<0.08,tag+' should show very low proliferation');
    else assert(c.id==='eps'?n===0:n>0.03&&n<0.45,tag+' proliferating nuclei')
  }
}

// In a single engine, switch directly between all five stained views.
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
console.log('Gestational cases passed. Maternal and fetal inflammation, uterine architecture and lining, hPL, p63, Ki-67 and β-hCG.');
