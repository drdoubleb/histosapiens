// Inspect live references instead of relying on garbage collection timing.
const assert=require('node:assert/strict'),{API:E,ev}=require('./debug.js');
function sample(id,x,y,p=0){
  E.setPlane(p);E.setPathology(id);
  const pixels=new Uint8ClampedArray(16*16*4);
  E.renderTile(x*1000-4,y*1000-4,.5,16,pixels);
  return pixels
}
const early=()=>sample('larynxscc',1.8072,238.6055),
  deep=()=>sample('glotticscc',4.725,240.357),
  skin=()=>sample('skinscc',266.77429,673.51815),
  ka=()=>sample('ka',127.3047,294.6218),
  tongue=()=>sample('tonguescc',-60.9521,161.7317,1);
const initial=early(),surface=ev('vocalSurface.nests'),advanced=deep();
assert.ok(surface);
assert.ok(ev("PL[0].lesions.get('glotticscc')[0].o.front"));
E.setStain('reticulin');deep();E.setStain('');
sample('',1.8072,238.6055);
assert.equal(ev('recentFamilies.size'),1);
assert.ok(surface===ev('vocalSurface.nests'));

// Touch the first case again so skin is evicted first. Both KAs share
// a slot, as do the two stages of glottic carcinoma.
const originalSkin=skin();
assert.ok(ev('cutGrid'));
early();ka();sample('ka',-139.2331,297.0322);
assert.ok(ev('!cutGrid&&KA_SKIN.every(o=>o.cup&&o.base)'));
assert.ok(surface===ev('vocalSurface.nests'));
const originalTongue=tongue();
assert.ok(ev("!vocalSurface.nests&&!PL[0].lesions.get('glotticscc')[0].o.front"));
assert.deepEqual(early(),initial);
assert.deepEqual(deep(),advanced);
assert.ok(ev('KA_SKIN.every(o=>!o.cup&&!o.base&&!o.edge&&!o.flatEdge)'));
assert.deepEqual(skin(),originalSkin);
assert.ok(ev("!PL[1].lesions.get('tonguescc')[0].o.nests"));
assert.deepEqual(tongue(),originalTongue);

// Evict the standalone case while the syndrome still needs its shapes.
const ppb=()=>ev("PL[0].lesions.get('ppb')[0].o"),
  single=sample('ppb',-126.46757,524.05322),cysts=ppb().cysts;
assert.ok(cysts);
assert.deepEqual(sample('dicer1',-126.46757,524.05322),single);
ka();
assert.ok(ppb().cysts===cysts);
skin();
assert.ok(!ppb().cysts&&!ppb().nearby);

// The adrenal cortex and tumor have separate grids but share one
// lifetime across the standalone pheochromocytoma and VHL.
const pheo=(id='pheochromocytoma')=>sample(id,-61,673.2),initialPheo=pheo(),
  adrenal=ev("PL[0].lesions.get('pheochromocytoma')[0].o"),cortex=adrenal.cortex.sh;
assert.ok(cortex&&adrenal.tumour);
assert.deepEqual(pheo('vhl'),initialPheo);
ka();assert.strictEqual(cortex,adrenal.cortex.sh);
skin();assert.ok(!adrenal.tumour&&!adrenal.cortex.sh);
assert.deepEqual(pheo(),initialPheo);

// The pregnancy comparison has a separate normal anatomy. Switching
// away on another plane must free the displaced organs and their index.
const pregnant=id=>sample(id,-71,814,1),
  normal=pregnant('placenta'),index=ev('PL[1].gravid.index');
assert.ok(index);
pregnant('accreta');pregnant('increta');
assert.ok(index===ev('PL[1].gravid.index'));
ka();skin();
assert.ok(ev('!PL[1].gravid.index&&!PL[1].caseIndex'));
assert.deepEqual(pregnant('placenta'),normal);

// Widen the normal fold only for the malignant polyp. Keep the original
// lining available to every case when the wider grid is evicted.
const polyp=()=>sample('earlycolon',-54.39,673,1),
  earlyWall=ev("PL[1].lesions.get('earlycolon')[0].o"),
  lining=earlyWall.wall.lining;
assert.ok(!earlyWall.fold);
const initialPolyp=polyp(),fold=earlyWall.fold;
assert.ok(fold&&fold!==lining);
const turn=()=>sample('colon',-63.43,670.92,1),
  primary=ev("PL[1].lesions.get('colon')[0].o"),
  initialTurn=turn();
assert.ok(earlyWall.fold===fold&&primary.turns);
ka();skin();
assert.ok(!earlyWall.fold&&earlyWall.wall.lining===lining);
assert.ok(!primary.turns&&primary.wall.lining===lining);
assert.deepEqual(polyp(),initialPolyp);
assert.deepEqual(turn(),initialTurn);
// Neither cell cache in the septa should survive eviction.
const abc=()=>sample('abc',-84.1,1227.84),initialAbc=abc(),
  cyst=ev("PL[0].lesions.get('abc')[0].o");
assert.ok(cyst.giants&&cyst.nuclei);
ka();skin();
assert.ok(!cyst.giants&&!cyst.nuclei);
assert.deepEqual(abc(),initialAbc);
// The contracted spleen and the tumor cell cache share the case lifetime.
const scd=()=>sample('scd',129,635),initialScd=scd(),
  spleen=ev("PL[0].lesions.get('scd').find(v=>v.o.remnant).o"),
  rmc=()=>sample('scd',-90.386,754.708),initialRmc=rmc(),
  tumor=ev("PL[0].lesions.get('scd').find(v=>v.o.room).o");
assert.ok(spleen.remnant&&spleen.pcO&&tumor.room);
ka();skin();
assert.ok(!spleen.remnant&&!spleen.pcO&&!tumor.room);
assert.deepEqual(rmc(),initialRmc);
assert.deepEqual(scd(),initialScd);
// The detailed fronds are needed only at the valve. Rebuild the same
// oblique cut when the reader comes back after two unrelated cases.
const frond=()=>sample('pfe',44.36,455.015),initialFrond=frond(),
  pfe=ev("PL[0].lesions.get('pfe')[0].o");
assert.ok(pfe.fan);
ka();skin();
assert.ok(!pfe.fan);
assert.deepEqual(frond(),initialFrond);
// Only the invasive example needs the cervical nest grid.
const cervical=()=>sample('cervixscc',-11.27,882.46,1),initialCervical=cervical();
assert.ok(ev('cervicalSCC.grid'));
sample('cin1',-11.13,883.41,1);sample('cin3',-11.13,883.41,1);
assert.ok(!ev('cervicalSCC.grid'));
assert.deepEqual(cervical(),initialCervical);
// The goiter keeps recent cells of one gland and a list of the organs that
// it displaces. Both go with the case and come back the same.
const goiter=()=>sample('graves',-24.471,278.976),initialGoiter=goiter(),
  neck=()=>sample('graves',-46,262),initialNeck=neck(),
  region=ev("PL[0].lesions.get('graves').find(v=>v.o.side<0).o");
assert.ok(region.all&&ev('grvNuc&&grvCell&&grvFold'));
ka();skin();
assert.ok(!region.all&&ev('!grvO&&!grvNuc&&!grvCell&&!grvFold'));
assert.deepEqual(goiter(),initialGoiter);
assert.deepEqual(neck(),initialNeck);
// The primary and both deposits grow their branches separately on demand.
const ptcPrimary=()=>sample('ptc',-24.471,278.976),firstPapilla=ptcPrimary();
assert.ok(ev('papTrees[0]&&!papTrees[1]&&!papTrees[2]'));
sample('ptc',-13.05,296.91);sample('ptc',-53.59,267.72);
assert.ok(ev('papTrees[1]&&papTrees[2]'));
ka();skin();
assert.ok(!ev('papTrees'));
assert.deepEqual(ptcPrimary(),firstPapilla);
// Follicular carcinoma and the follicular variant share a cell cache but
// not their capsules. Each shape is released with its own case.
const fvptc=()=>sample('fvptc',29.259,269.977),initialVariant=fvptc(),
  variant=ev("PL[0].lesions.get('fvptc')[0].o"),
  ftc=()=>sample('ftc',29.259,269.977),initialFtc=ftc(),
  carcinoma=ev("PL[0].lesions.get('ftc')[0].o");
assert.ok(variant.cover&&carcinoma.cover);
ka();
assert.ok(!variant.cover&&carcinoma.cover);
skin();
assert.ok(!carcinoma.cover);
assert.deepEqual(fvptc(),initialVariant);
assert.deepEqual(ftc(),initialFtc);
// The fronds and nests of a urothelial carcinoma belong to its site. Two
// sites can stay in memory together, and each comes back the same.
E.setSex(1);
const uroSites=[['uc-pelvis',74.4,746.3,0],['uc-ureter',54.451,801.697,0],['uc-bladder',10.773,865.887,0],['uc-urethra',-43.603,889.403,1]].map(([id,x,y,p])=>({
  read:()=>sample(id,x,y,p),kept:()=>ev("PL["+p+"].lesions.get('"+id+"').some(a=>a.o.fronds||a.o.nests)"),id}));
for(const site of uroSites){
  const first=site.read();
  assert.ok(site.kept(),site.id);
  ka();skin();
  assert.ok(!site.kept(),site.id);
  assert.deepEqual(site.read(),first,site.id)
}
E.setSex(0);
// A desmoid tumor pushes normal organs aside. Its tables and the copies of those
// organs go together, and FAP keeps the ones that the mesenteric tumor uses.
for(const [id,x,y,kept] of [['desmoid',-85.753,747.698,'dwA'],['desmoid-mesentery',-36.6245,814.614,'dmSe']]){
  const read=()=>sample(id,x,y,1),first=read();
  assert.ok(ev(kept+'&&dsFa&&dsCe&&dsVe'),id);
  ka();skin();
  assert.ok(ev('!'+kept+'&&!dsFa&&!dsSq&&!dsCe&&!dsVe&&!dsRo&&!dsZo&&!dsBy'),id);
  assert.ok(ev("PL[1].indexedCase===null||PL[1].indexedCase===undefined||PL[1].indexedCase.id!=='"+id+"'"),id+' index');
  assert.deepEqual(read(),first,id)
}
assert.deepEqual(sample('fap',-36.6245,814.614,1),sample('desmoid-mesentery',-36.6245,814.614,1));
// Each comparison has its own small-cell distribution. Moving between
// fields and returning after eviction must restore the same profiles.
for(const [id,key,x,y] of [['mcl','sbSites'],['sll','sbSites'],['nmzl','sbSites'],
    ['sll','cllSites',123.701,857.626],['lpl','lplSites',123.59465,857.66794]]){
  const read=()=>sample(id,x??67.771,y??289.423),
    cache=()=>ev(id==='lpl'?key:"PL[0].lesions.get('"+id+"').some(a=>a.o."+key+")"),
    initial=read();
  assert.ok(cache(),id);
  ka();skin();
  assert.ok(!cache(),id);
  assert.deepEqual(read(),initial)
}
// Switching the local renal examples reuses the compressed border while
// the two papillary patterns keep their own cell and vascular coordinates.
const papillary=()=>sample('prcc',70,713),papilla=papillary(),pole=ev('renalMassShape');
assert.ok(pole&&ev('rpAxes&&rpCells'));
for(const id of ['tfe3rcc','ccprct','oncocytoma','chromophobe']){
  sample(id,70,713);
  assert.strictEqual(ev('renalMassShape'),pole)
}
assert.deepEqual(papillary(),papilla);
ka();skin();
assert.ok(ev('!renalMassShape&&!rpAxes&&!rpCells'));
assert.deepEqual(papillary(),papilla);
// A cyst can have several compartments or hundreds of small papillae.
// Release the contour indices and the cached nuclei as a unit.
E.setSex(0);
for(const [id,keys,x,y] of [
  ['ov-serous',['ovLocules'],-57.8,833],['ov-mucinous',['ovLocules'],-57.8,833],
  ['sbot',['ovLocules','ovFronds','ovNuclei'],-57.8,833],
  ['dermoid',['cavity','mucosa','plates'],-58.33,837.45],
  ['ov-endometrioid',['ovSites'],-53.1021,835.07411],['agct',[],-48.401,843.304],['dysgerminoma',[],-53.1321,834.46811],
  ['ov-clear',['ovSites','endo'],-53.1021,835.07411]
]){
  const read=()=>sample(id,x,y),initial=read(),o=ev("PL[0].lesions.get('"+id+"')[0].o");
  assert(o.contour&&keys.every(k=>o[k]),id);
  ka();skin();
  assert(!o.contour&&keys.every(k=>!o[k]),id);
  assert.deepEqual(read(),initial,id)
}
// The breast masses are traced on demand, and Li-Fraumeni shares the outline of the HER2-positive one.
for(const [id,x,y] of [['idc',-97.68,407.42],['idc-her2',-97.68,407.42],['idc-tnbc',-96.9,416.55]]){
  const read=()=>sample(id,x,y,1),initial=read(),o=ev("PL[1].lesions.get('"+id+"').find(l=>'contour' in l.o).o");
  assert(o.contour,id);
  ka();skin();
  assert(!o.contour,id);
  assert.deepEqual(read(),initial,id)
}
assert.deepEqual(sample('lfs',-97.68,407.42,1),sample('idc-her2',-97.68,407.42,1));
// The swollen pia of the acute infarct is built by the first tile of the brain, not by the clot in the neck, and is released on every later visit too.
{const clot=()=>sample('acute-infarct',42.6,221.3),bank=()=>sample('acute-infarct',61,83.748),initial=[clot(),ev('SW_INFARCT.grid')];
  assert.equal(initial[1],null);const slit=bank();assert.ok(ev('SW_INFARCT.grid'));
  for(let k=0;k<2;k++){ka();skin();assert.equal(ev('SW_INFARCT.grid'),null,'swollen pia after visit '+(k+1));assert.deepEqual(bank(),slit)}
  assert.deepEqual(clot(),initial[0])}
// The fibers of a fascicle are listed for a case when it is first drawn, and go with that case. Those of the normal muscle stay.
{const held=k=>ev('myAll.some(c=>c.fib['+k+'])'),invaded=()=>sample('polymyositis',84.5,71.47,2),wasted=()=>sample('neurogenic-atrophy',85.18,71.42,2);
  sample('',84.5,71.47,2);const initial=[invaded(),wasted()];assert.ok(held(0)&&held(1)&&held(6)&&!held(3));
  for(let k=0;k<2;k++){ka();skin();assert.ok(held(0)&&!held(1)&&!held(6),'fibers after visit '+(k+1));assert.deepEqual([invaded(),wasted()],initial)}}
// The three diffuse gliomas share the tables of their cells and the swollen pia. Each glioma with an edge has its own, and the directions of the fibers are shared.
{const at=(id,x,y)=>()=>sample(id,x,y),cells=at('oligo',-33.96,44),bank=at('oligo',-46,41.2),initial=[cells(),bank()],tables=[ev('gcT'),ev('cnT'),ev('SW_GLIOMA.grid')];
  assert.ok(tables.every(Boolean)&&ev('ogS'));sample('astro2',-33.96,44);sample('astro3',-33.96,44);assert.ok(tables[0]===ev('gcT')&&tables[2]===ev('SW_GLIOMA.grid'));
  ka();skin();assert.ok(ev('!gcT&&!cnT&&!ogS&&!SW_GLIOMA.grid'),'diffuse gliomas are kept');assert.deepEqual([cells(),bank()],initial)}
for(const [id,x,y,kept] of [['pilocytic',-41.12,123.93,"pzT&&pzR"],['pxa',-60,89,"xaT&&xaB&&SW_PXA.grid"],['sega',10.05,61.01,"sjT&&sjB&&PL[0].lesions.get('sega')[0].o.roof"]]){
  const initial=sample(id,x,y);assert.ok(ev(kept+'&&smT&&smG'),id);
  ka();skin();assert.ok(ev('!smT&&!smG&&'+kept.split('&&').map(k=>'!'+k).join('&&')),id+' is kept');assert.deepEqual(sample(id,x,y),initial,id)}
console.log('Pathology geometry released, shared and rebuilt consistently.');
