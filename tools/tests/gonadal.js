// Comparisons share a camera and an anatomic site. Sample the same section
// under each stain, including negative cases and normal internal controls.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y)=>E.identify(x,y,0.25),brown=({rgb:[r,,b]})=>r-b>22,blue=({rgb:[r,,b]})=>b-r>15;
function grid(x,y,step=17,w=12,h=w){
  const points=[];
  for(let i=-w;i<=w;i++)for(let j=-h;j<=h;j++)points.push(at(x+i*step,y+j*step));
  return points
}
function matched(name,sex,ids,keys){
  const cases=E.pathologies.filter(c=>c.compareGroup===name);
  assert.deepEqual(cases.map(c=>c.id).sort(),[...ids].sort(),name);
  for(const c of cases)assert.equal(c.sex,sex,c.id);
  sameFrames(cases,keys);
  return cases
}
function sameFrames(cases,keys){
  for(const key of keys){
    const frames=cases.map(c=>{
      const s=c.stops.find(s=>(s.compareId||s.id)===key);
      assert(s,c.id+' / '+key);
      return [s.pl,s.x,s.y,s.w,s.h,s.stain]
    });
    for(const frame of frames)assert.deepEqual(frame,frames[0],key)
  }
}
function select(id){E.setPathology(id);E.setStain('')}
// Minimum fractions of the field occupied by brown signal, including the
// intervening stroma and lumina. Compare p53 to basophilic nuclei instead
// so that thin cyst linings and solid tumor can use the same thresholds.
const minimum={
  'ov-endometrioid':{er:0.06},'ov-clear':{'napsin-a':0.03},
  dysgerminoma:{oct4:0.10,cd117:0.10},agct:{inhibin:0.35},slct:{inhibin:0.10},
  seminoma:{oct4:0.10,cd117:0.10},embryonal:{oct4:0.26,cd30:0.08},
  yst:{afp:0.07},leydig:{inhibin:0.35},'mixed-gct':{oct4:0.07,cd30:0.05,afp:0.03}
};
function profile({id,stains},field,panel){
  assert.deepEqual(stains,panel,id);
  const he=grid(...field);
  for(const mode of panel){
    E.setStain(mode);
    const points=grid(...field),n=points.filter(brown).length,
      overlap=he.filter((p,i)=>blue(p)&&brown(points[i])).length,
      msg=id+' / '+mode+' ('+n+' brown, '+overlap+' over nuclei)';
    if(mode==='p53'){
      const fraction=overlap/he.filter(blue).length;
      assert(id==='hgsc'?fraction>0.65:fraction>0&&fraction<0.24,msg)
    }else if(minimum[id][mode]){
      assert(n/points.length>minimum[id][mode]&&n/points.length<0.93,msg)
    }else assert.equal(n,0,msg);
    if(n)assert(['oct4','er','p53'].includes(mode)?overlap>0.80*n:overlap<0.15*n,msg);
    if(n&&id==='mixed-gct'){
      const component=mode==='afp'?'Yolk sac tumor':'Embryonal carcinoma';
      assert(points.filter(brown).every(p=>p.part.startsWith(component)),msg+' outside '+component)
    }
    assert(!points.some(p=>brown(p)&&/fibrous septum|fibrovascular core|vessel|lumen/.test(p.part)),msg)
  }
  E.setStain('');
  assert.deepEqual(grid(...field),he,id+' back to H&E')
}
function endometriosis(id){
  // Old blood and hemosiderin stay brown even without DAB. Restrict the
  // ER control to nuclei in the lining and the underlying stroma, where
  // staining can be weaker than in endometrioid carcinoma.
  const sample=()=>grid(-53920,839074,4,30,16),he=sample(),weak=({rgb:[r,,b]})=>r-b>10;
  E.setStain('er');const er=sample();
  E.setStain('napsin-a');const napsin=sample();
  for(const part of ['endometriotic lining','endometrial stroma']){
    const msg=id+' / '+part;
    assert(he.filter((p,i)=>p.part.endsWith(part)&&blue(p)&&weak(er[i])).length>5,msg+' ER control');
    assert(!napsin.some(p=>p.part.endsWith(part)&&weak(p)),msg+' Napsin A')
  }
  E.setStain('')
}

E.setSex(0);select('');
const linings={'ov-serous':/ciliated epithelium/,'ov-mucinous':/mucinous columnar lining/,sbot:/stratified epithelium/},
  epithelial=matched('ovarian-epithelial',0,['hgsc',...Object.keys(linings),'ov-endometrioid','ov-clear'],['right-ovary']),
  other=matched('ovarian-other',0,['dermoid','dysgerminoma','agct','slct'],['right-ovarian-mass']),
  cysts=epithelial.filter(c=>linings[c.id]),glands=epithelial.filter(c=>c.id==='ov-endometrioid'||c.id==='ov-clear'),
  leftOvary=at(42000,844000),follicle=grid(-36500,846200,160);
sameFrames([...cysts,...other].filter(c=>['ov-mucinous','sbot','slct','dysgerminoma'].includes(c.id)),['slct-capsule']);
sameFrames([...cysts,...epithelial.filter(c=>c.id==='hgsc')],['cyst-wall']);
sameFrames(cysts,['cyst-lining','cyst-p53']);
sameFrames(glands,['ov-glands','ov-cells','ov-er','ov-napsin','endometriosis','old-blood']);
sameFrames(other.filter(c=>c.id!=='dermoid'),['slct-lobules','sertoli-cords']);
assert(follicle.some(p=>p.part==='Membrana granulosa'));
// Compare how much of the section each tumor occupies, independently
// of stain and fine labels. Retain overlap without sharing an outline.
const ovaryFootprints=new Set(),corpus=at(-43400,845500);
for(const c of [...epithelial,...other]){
  const {id}=c;select(id);
  if(id!=='hgsc'){
    // Localized masses leave the opposite ovary and the adjacent follicle intact.
    assert.deepEqual(at(42000,844000),leftOvary,id);
    assert.deepEqual(grid(-36500,846200,160),follicle,id+' residual follicle');
    const {x,y}=c.stops.find(s=>s.id==='residual-ovary'||s.id==='slct-capsule');
    assert.match(at(x*1000,y*1000).part,/fibrous capsule/,id);
    assert.equal(at(-39300,846000).organ,'Ovary',id);
    if(['ov-serous','ov-clear','dermoid'].includes(id))assert.deepEqual(at(-43400,845500),corpus,id);
    else assert.equal(at(-43400,845500).organ,'Right ovary',id);
    const footprint=grid(-54000,836000,1600,13).map(p=>+(p.organ==='Right ovary')).join('');
    assert(!ovaryFootprints.has(footprint),id+' used the same outline');
    ovaryFootprints.add(footprint)
  }
  if(id==='dermoid'){
    for(const [x,y,part] of [[-57800,833018,'Stratum spinosum'],[-57920,832713,'loose hair shaft'],
      [-56254,833759,'Sebocyte'],[-58330,837450,'Respiratory epithelium'],[-59250,839770,'Hyaline cartilage']])
      assert.equal(at(x,y).part,'Mature cystic teratoma · '+part)
  }else if(id==='hgsc'||linings[id]){
    if(linings[id])assert.match(at(-57800,833000).part,linings[id]);
    profile(c,[-57800,833000,4,72,8],['p53'])
  }else if(glands.includes(c)){
    profile(c,[-53102.1,835074.11],['p53','er','napsin-a']);
    endometriosis(id)
  }else{
    profile(c,[-48401,843304],id==='dysgerminoma'?['oct4','cd117','inhibin']:['inhibin'])
  }
}
select('dysgerminoma');E.setStain('inhibin');
const granulosa=grid(-36500,846200,160).filter(p=>p.part==='Membrana granulosa');
assert(granulosa.some(brown),'inhibin in residual granulosa cells');

E.setSex(1);select('');
const testis=matched('testis-tumors',1,['seminoma','embryonal','yst','leydig','mixed-gct'],
  ['left-testis','testis-margin','testis-architecture','testis-cells']),
  right=grid(-11500,957500),areas={},nodeBed=grid(31300,760000,600,13,7);
sameFrames(testis.filter(c=>c.id!=='leydig'),['gcnis','gcnis-oct4']);
for(const c of testis){
  const {id}=c;select(id);
  assert.deepEqual(grid(-11500,957500),right,id+' spares the right testis');
  areas[id]=grid(11500,957500,500,18,28)
    .filter(p=>/^(Seminoma|Mixed germ cell tumor|Yolk sac tumor|Leydig cell tumor|Embryonal carcinoma) · /.test(p.part)).length;
  if(id!=='embryonal')assert.deepEqual(grid(31300,760000,600,13,7),nodeBed,id);
  profile(c,[11500,957500],['oct4','cd117','cd30','afp','inhibin']);
  // An OCT3/4-negative yolk sac tumor still has OCT3/4-positive GCNIS.
  // Normal spermatogonia can express CD117 in neighboring tubules.
  for(const mode of ['oct4','cd117']){
    E.setStain(mode);
    const edge=grid(17689.2,957059.2,5,16),atypical=p=>p.part==='GCNIS · atypical germ cell',
      positive=edge.filter(p=>atypical(p)&&brown(p));
    if(id==='leydig')assert(!edge.some(atypical));
    else assert(positive.length>3,id+' / '+mode+' in GCNIS');
    if(mode==='oct4')assert(!edge.some(p=>!atypical(p)&&brown(p)),id+' / OCT3/4 outside GCNIS');
    else assert(edge.some(p=>p.part==='Germinal epithelium'&&brown(p)),id+' / normal CD117')
  }
}
assert(areas.leydig<areas.yst&&areas.yst<areas.seminoma&&areas.seminoma<areas.embryonal&&
  areas.embryonal<areas['mixed-gct'],JSON.stringify(areas));
// EC has much less clear cytoplasm than seminoma in the matched cell
// view. Check that the dense sheets are also present in the mixed tumor.
select('seminoma');
const nuclearArea=()=>grid(11500,957500,4,25).filter(blue).length,
  semBlue=nuclearArea();
for(const id of ['embryonal','mixed-gct']){
  select(id);
  assert(nuclearArea()>1.5*semBlue,id+' crowded nuclei')
}
// Cross the same field from open spaces through reticular strands to
// solid yolk sac tumor. The two extremes still belong to one component.
select('yst');
const above=grid(10600,955200,8,28),below=grid(10600,956205,8,28);
assert(above.filter(p=>p.part.endsWith('cystic space')).length>650);
assert(grid(10600,955700,8,16).filter(p=>p.part.endsWith('reticular growth')).length>230);
assert(below.filter(p=>p.part.endsWith('solid growth')).length>1300);
assert(below.filter(blue).length>2*above.filter(blue).length);
const solid=grid(12680,953280,5,29);
assert(solid.some(p=>p.part.endsWith('microcyst')));
assert(solid.some(p=>p.part.endsWith('capillary')));
for(const mode of ['oct4','cd30','afp']){
  E.setStain(mode);
  const pos=grid(12680,953280,5,29).filter(brown);
  assert(mode==='afp'?pos.length>30:!pos.length,'solid yolk sac tumor / '+mode)
}
// Embryonal carcinoma occupies a real lumen. In the mixed tumor
// its cells should be AFP-negative even next to the yolk sac component.
for(const [id,x,y] of [['embryonal',5470,953280],['mixed-gct',5010,962490]]){
  select(id);
  const section=()=>grid(x,y,4,32),he=section();
  for(const part of ['intravascular tumor','venous lumen','endothelium','venous wall'])
    assert(he.some(p=>p.part.endsWith(part)),id+' / '+part);
  for(const mode of ['oct4','cd30','afp']){
    E.setStain(mode);
    const positive=section().filter(brown);
    if(mode==='afp')assert.equal(positive.length,0,id);
    else assert(positive.length>30&&positive.every(p=>p.part.endsWith('intravascular tumor')),mode)
  }
  E.setStain('');assert.deepEqual(section(),he)
}
select('embryonal');
assert.equal(at(26300,759400).part,'Paracortex');
assert.equal(at(31180,761900).part,'Efferent lymphatic vessel');
assert.equal(at(34720,758590).part,'Metastatic embryonal carcinoma · necrosis');
for(const mode of ['oct4','cd30','afp','cd117','inhibin']){
  E.setStain(mode);
  const positive=grid(28020,758260,11,15).filter(brown);
  if(mode==='oct4'||mode==='cd30'){
    assert(positive.filter(p=>p.part.startsWith('Metastatic embryonal carcinoma')).length>90,mode);
    assert(positive.every(p=>p.part.startsWith('Metastatic embryonal carcinoma')||
      mode==='cd30'&&p.part==='Immunoblast'),mode)
  }else assert.equal(positive.length,0,mode)
}
console.log('Matched ovarian and testicular tumors, residual tissues, GCNIS and immunostains passed.');
