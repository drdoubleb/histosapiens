// All finding stops, both anatomies. Check the actual stain and labels, with
// the same long-lived engine switching repeatedly between cases and normal.
// Pass --cases ID [ID ...] [--related] for just the guided fields.
const assert=require('node:assert/strict'),{engine,stops}=require('./lib.js');
const E=engine(),cases=E.pathologies;
function selection(args){
  if(!args.length)return cases;
  const related=args.includes('--related');
  const ids=new Set(args.filter(v=>v!=='--cases'&&v!=='--related').flatMap(v=>v.split(',')));
  if(!args.includes('--cases')||!ids.size||ids.has(''))throw Error('Usage: --cases ID [ID ...] [--related]');
  const byId=new Map(cases.map(c=>[c.id,c]));
  for(const id of ids)if(!byId.has(id))throw Error('Unknown case ID: '+id);
  if(related){
    // One hop only. A component may belong to several syndromes.
    const requested=Array.from(ids,id=>byId.get(id));
    for(const c of cases)if(requested.some(r=>
      r.compareWith===c.id||c.compareWith===r.id||
      r.compareGroup&&r.compareGroup===c.compareGroup||
      r.members?.includes(c.id)||c.members?.includes(r.id)))ids.add(c.id)
  }
  console.log('Checking guided fields for '+[...ids].join(', '));
  return Array.from(ids,id=>byId.get(id))
}
const selected=selection(process.argv.slice(2)),focused=selected!==cases;
// A worker opening a direct UIP link can receive the overview before
// its first fine tile. The low-power stain must not require fine grain.
if(!focused||selected.some(c=>c.id==='uip')){
  E.setPathology('uip');
  const coarse=new Uint8ClampedArray(64*64*4);
  E.renderTile(-145000,492000,1000,64,coarse);
  E.identify(-90739,537919,0.25);
  const warm=new Uint8ClampedArray(coarse.length);
  E.renderTile(-145000,492000,1000,64,warm);
  assert.deepEqual(coarse,warm,'UIP overview must be independent of zoom history');
  E.setPathology('')
}
// Validate the public links after composing syndromes. Two members may
// be unambiguous individually but collide in their shared findings list.
function linkIds(rows,scope){
  const seen=new Set();
  for(const {id} of rows){
    assert.match(id,/^[a-z][a-z0-9]*(?:-[a-z0-9]+)*$/,scope+' invalid ID '+id);
    assert(!seen.has(id),scope+' duplicate ID '+id);
    seen.add(id)
  }
  return seen
}
linkIds(stops(),'tour');
const ids=linkIds(cases,'cases');
for(const c of cases){
  linkIds(c.stops,c.id);
  // File a lesion by what it is, even one drawn for a syndrome.
  assert(['Tumors','Conditions','Infections','Syndromes'].includes(c.type),c.id+' has an unknown category, '+c.type);
  if(c.compareGroup)linkIds(c.stops.map(st=>({id:st.compareId||st.id})),c.id+' comparison');
  for(const st of c.stops)if(st.stain!==undefined)
    assert(c.stains?.includes(st.stain),c.id+' / '+st.id+' unsupported teaching stain '+st.stain);
  if(c.stains){
    assert.equal(new Set(c.stains).size,c.stains.length);
    for(const id of c.stains)assert(E.stains.get(id)?.scope,c.id+' / '+id)
  }
  // Switching section resets the camera to a whole slide. Catch detours
  // in individual cases and in the composed syndrome itineraries.
  const sections=c.stops.filter((s,i)=>!i||s.pl!==c.stops[i-1].pl).map(s=>s.pl);
  assert.equal(new Set(sections).size,sections.length,c.id+' returns to a previous section');
  if(['pitnet','mucosal-neuroma','pbl','angiofibroma','lichen-sclerosus','bcc','okc','lisch','naegleria','bacterial-meningitis','earlycolon','uc-urethra','desmoid','desmoid-mesentery'].includes(c.id))assert.deepEqual(sections,[1],c.id);
  if(['hip-fracture','gout','cppd','endocarditis','pfe','myxoma','sm','mastocytoma','nlphl','acc','dnmb','oligo','astro2','astro3','pilocytic','pxa','sega','porokeratosis','alopecia','celiac','alzheimers','caa','acute-infarct','subacute-infarct','old-infarct','global-ischemia','oa','ra','psoriasis','eczema','pv','et','pre-pmf','pmf','cml','mfs','lgfms','wdlps','reactive','tb','giardia','hpylori','histoplasmosis','hsv','aml','mel','osteo','fl','mcl','sll','nmzl','lpl','pca','pdac','chl','vhl','uip','nsip','amyloid','myeloma','myeloma-al','lch','ecd','rdd'].includes(c.id))assert.deepEqual(sections,[0],c.id);
  if(['mtc','men2a','pannet','gastrinoma','parathyroid-hyperplasia','cortical-tuber','subependymal-nodule','aml-renal','pheochromocytoma','cmtc','dicer1','ppb','cystic-nephroma','slct','cafe-au-lait','cutaneous-neurofibroma','plexiform-neurofibroma','vestibular-schwannoma','meningioma','fvptc','uc-pelvis','uc-ureter','uc-bladder'].includes(c.id))assert.deepEqual(sections,[0],c.id);
  if(c.id==='nf2')assert.deepEqual(sections,[0,2],c.id);
  if(c.id==='ependymoma')assert.deepEqual(sections,[2],c.id);
  if(c.id==='dlb')assert.deepEqual(sections,[0,2],c.id);
  if(c.id==='parkinson')assert.deepEqual(sections,[2,1,0],c.id);
  if(c.id==='gorlin')assert.deepEqual(sections,[1,0],c.id);
  if(['men1','men2b','osteoporosis','osteopetrosis','tsc','lfs','nf1','fap','hgsc','uc','crohn','graves','aplastic'].includes(c.id))assert.deepEqual(sections,[0,1],c.id)
}
// Previously shared links should still reach the same tissue, even if
// a finding has a new caption, position or place in its itinerary.
for(const [id,finding,part] of [
  ['amyloid','marrow-clone','AL · plasma cell'],
  ['lch','grooved-nuclei','grooved nucleus'],
  ['lch','eosinophilic-abscess','eosinophilic abscess'],
  ['lch','epidermis','epidermal involvement'],
  ['ecd','touton-cell','Touton giant cell'],
  ['ecd','perirenal-rind','foamy histiocyte'],
  ['ecd','osteosclerosis','thickened trabecula'],
  ['rdd','emperipolesis','engulfed lymphocyte'],
  ['rdd','plasma-cells','Plasma cell'],
  ['rdd','dural-cells','large histiocyte'],
  ['myeloma','marrow-clone','Myeloma · plasma cell'],
  ['myeloma','perinuclear-hof','perinuclear hof'],
  ['myeloma','binucleate-cell','binucleate plasma cell'],
  ['myeloma','osteoclast','osteoclast'],
  ['myeloma','rouleaux','rouleaux'],
  ['myeloma','cast-reaction','multinucleated giant cell'],
  ['myeloma','collecting-duct','collecting duct cast'],
  ['myeloma-al','renal-comparison','fractured cast'],
  ['myeloma-al','glomerular-loops','mesangial deposit'],
  ['amyloid','interstitial-deposits','interstitial deposit'],
  ['amyloid','pericapillary-deposits','pericapillary deposit'],
  ['amyloid','pericellular-deposits','pericellular deposit'],
  ['amyloid','confluent-deposits','confluent deposits'],
  ['amyloid','mesangium','mesangial deposit'],
  ['amyloid','capillary-walls','capillary wall deposit'],
  ['amyloid','arterioles','arteriolar wall deposit'],
  ['amyloid','advanced-glomerulus','confluent deposits'],
  ['amyloid','space-of-disse','perisinusoidal deposit'],
  ['amyloid','portal-tract','hepatic arteriole'],
  ['amyloid','fat-pad','septal deposit'],
  ['amyloid','adipocytes','pericellular deposit'],
  ['uip','architecture','honeycomb space'],
  ['uip','bronchiolar-metaplasia','bronchiolar metaplasia'],
  ['uip','fibrosis','fibroblastic focus'],
  ['uip','myofibroblasts','myofibroblast'],
  ['nsip','thickened-septa','fibrotic septum'],
  ['nsip','interstitial-inflammation','interstitial plasma cell'],
  ['nsip','type-ii-pneumocytes','reactive type II pneumocyte'],
  ['vhl','renal-cyst-lining','epithelial lining'],
  ['vhl','renal-clear-cells','capillary'],
  ['vhl','pancreatic-honeycomb','central scar'],
  ['vhl','clear-cuboidal-lining','clear cuboidal lining'],
  ['vhl','simple-pancreatic-cysts','lumen'],
  ['vhl','cerebellar-cyst','cyst'],
  ['vhl','capillary-endothelium','endothelium'],
  ['vhl','vacuolated-stromal-cells','stromal cell'],
  ['fap','ascending-polyposis','dysplastic gland'],
  ['fap','rounded-adenoma','oblique gland'],
  ['fap','glands-beta-catenin','malignant glands'],
  ['fap','front-beta-catenin','poorly differentiated nest'],
  ['fap','sigmoid-polyposis','dysplastic gland'],
  ['fap','duodenal-dysplasia','dysplastic tubule'],
  ['fap','adenomatous-shoulder','high-grade dysplasia'],
  ['fap','retinal-pigment-epithelium','RPE hyperplasia'],
  ['pca','infiltrating-acini','small acinus'],
  ['pca','blue-mucin','blue mucin'],
  ['pca','nucleoli','prominent nucleolus'],
  ['pca','epithelial-bridges','cribriform growth'],
  ['pca','perineural-invasion','perineural invasion'],
  ['pca','woven-bone','reactive woven bone'],
  ['pca','osteoblastic-rimming','osteoblastic rimming'],
  ['pca','cribriform-metastasis','cribriform growth'],
  ['pca','rib-acini','acinar lumen'],
  ['pdac','biliary-obstruction','desmoplasia'],
  ['pdac','desmoplasia','desmoplasia'],
  ['pdac','angulated-glands','malignant gland'],
  ['pdac','nuclear-atypia','prominent nucleolus'],
  ['pdac','inside-perineurium','perineural invasion'],
  ['chl','collagen-bands','collagen band'],
  ['chl','reed-sternberg-cell','Reed–Sternberg cell'],
  ['chl','mononuclear-hodgkin-cell','mononuclear Hodgkin cell'],
  ['chl','lacunar-cell','lacunar cell'],
  ['aml','vertebral-marrow','Myeloblast'],
  ['aml','circulating-blasts','Circulating myeloblast'],
  ['lupus','nose-basal-injury','Apoptotic keratinocyte'],
  ['dicer1','ppb-cambium','primitive subepithelial cells'],
  ['dicer1','ppb-rhabdomyoblasts','rhabdomyoblast'],
  ['dicer1','nephroma-hobnails','hobnail cell'],
  ['dicer1','thyroid-nodules','colloid'],
  ['dicer1','sertoli-cords','Sertoli cord'],
  ['dicer1','leydig-cells','Leydig cell'],
  ['dicer1','slct-goblet-cells','goblet cell'],
  ['nf1','basal-pigment','basal hyperpigmentation'],
  ['nf1','dermal-mast-cells','mast cell'],
  ['nf1','perineurial-sheath','perineurium'],
  ['nf1','retained-axons','retained axon'],
  ['nf1','iris-nodules','melanocytic hamartoma'],
  ['nf2','verocay-body','Verocay body'],
  ['nf2','antoni-b','Antoni B'],
  ['nf2','hyalinized-vessel','hyalinized vessel wall'],
  ['nf2','dural-tail','thickened dura'],
  ['nf2','dural-vessels','congested vessel'],
  ['nf2','arachnoid-attachment','dural attachment'],
  ['nf2','dural-interface','dural attachment'],
  ['nf2','meningothelial-whorls','whorl'],
  ['nf2','ependymoma-margin','reactive gliosis'],
  ['nf2','psammoma-body','psammoma body'],
  ['nf2','nuclear-pseudoinclusion','intranuclear pseudoinclusion'],
  ['nf2','perivascular-pseudorosette','central vessel'],
  ['nf2','true-rosette','rosette lumen'],
  ['lfs','adrenal-mitosis','atypical mitosis'],
  ['lfs','lace-like-osteoid','malignant osteoid'],
  ['lfs','dcis','comedo necrosis'],
  ['gorlin','retraction-cleft','retraction cleft'],
  ['gorlin','basal-palisade','palisaded basal cells'],
  ['gorlin','internodular-reticulin','internodular tumor'],
  ['gbm','pseudopalisading','pseudopalisading cells'],
  ['med','homer-wright-rosette','Homer Wright rosette'],
  ['cowden','capillary-loop','capillary loop'],
  ['papilloma','capillary-loop','capillary loop']
]){
  if(focused&&!selected.some(c=>c.id===id))continue;
  const st=cases.find(c=>c.id===id)?.stops.find(s=>s.id===finding);
  assert(st,id+' / '+finding);
  E.setPathology(id);E.setPlane(st.pl);E.setSex(st.sex??0);
  assert(E.identify(st.x*1000,st.y*1000,0.25).part.endsWith(part),id+' / '+finding)
}
E.setPathology('');
assert.throws(()=>E.setPathology('unknown'),RangeError);
// The underlying tissue stays in place. Some stains reveal structures
// that cannot be identified on H&E alone.
// The original amyloid fields all point directly into extracellular deposits.
assert.throws(()=>E.setStain('unknown'),RangeError);
const amyloid=cases.find(c=>c.id==='amyloid');
const combined=cases.find(c=>c.id==='myeloma-al');
if(!focused)assert(amyloid.stains);
E.setPlane(0);
let stainChecks=0;
for(const c of selected.filter(c=>c.stains))for(const sex of [0,1])for(const s of c.stops){
  const x=s.x*1000,y=s.y*1000;
  E.setPlane(s.pl);E.setSex(sex);E.setPathology(c.id);
  const base=E.identify(x,y,0.25);
  for(const stain of c.stains){
    stainChecks++;
    E.setStain(stain);
    const {organ,part,rgb:[r,g,b]}=E.identify(x,y,0.25);
    assert.equal(organ,base.organ);
    if(stain==='afb'&&s.id==='acid-fast-bacilli'){
      assert.equal(base.part,'Tuberculosis · caseous necrosis');
      assert.equal(part,'Acid-fast bacillus')
    }else if(stain==='prolactin'&&s.id==='pituitary-lactotrophs'){
      assert.equal(base.part,'PitNET · compressed anterior lobe');
      assert.equal(part,'PitNET · residual lactotroph')
    }else if(stain==='prolactin'&&['pituitary-margin','pituitary-reticulin','pituitary-prolactin'].includes(s.id)){
      assert.equal(base.part,'PitNET · sheets of tumor cells');
      assert.equal(part,'PitNET · Golgi staining')
    }else if(stain!=='em')assert.equal(part,base.part);   // (the electron microscope names finer parts)
    if(c===amyloid&&!['renal-comparison','marrow-clone','plasma-cell','amyloid-fibrils'].includes(s.id)&&
       (stain==='congo'||stain==='polarized'))assert(stain==='congo'?r-g>85&&r-b>90:g>65&&g>r&&g>b,s.id+' '+stain);
    E.setPathology('');
    if(stain==='polarized')assert(Math.max(...E.identify(x,y,0.25).rgb)<=40,s.id);
    E.setPathology(c.id);
    // Check a shifted crop after changing stain and pathology. This also
    // exercises the low-power averaging used by the overview.
    for(const px of [0.25,1,4,16,128,500]){
      const full=new Uint8ClampedArray(16*16*4),crop=new Uint8ClampedArray(8*8*4);
      E.renderTile(x-8*px,y-8*px,px,16,full);
      E.setStain();E.setPathology('');E.identify(x,y,1);
      E.setStain(stain);E.setPathology(c.id);
      E.renderTile(x-5*px,y-4*px,px,8,crop);
      for(let j=0;j<8;j++)assert.deepEqual(crop.subarray(32*j,32*j+32),
        full.subarray(64*(j+4)+12,64*(j+4)+44),s.id+' '+stain+' at '+px)
    }
  }
  E.setStain();assert.deepEqual(E.identify(x,y,0.25),base,s.id)
}
E.setPathology('');
// The full suite also checks unguided stain controls and plasma cell morphology.
if(!focused){
for(const mode of E.stains.keys()){
  E.setStain(mode);
  const rgba=new Uint8ClampedArray(4),glass=mode==='polarized'||mode.endsWith('-fish')||E.stains.get(mode).dark?[7,9,13]:mode==='urate'?[193,42,115]:mode==='em'?[252,252,252]:[247,246,249];
  E.renderTile(-500000,-500000,1,1,rgba);
  assert.deepEqual(Array.from(rgba),[...glass,255]);
  assert.deepEqual(E.identify(-500000,-500000,1).rgb,glass)
}
// Compare an early tuft to a heavily infiltrated one and check that
// interstitial deposits leave myocardial nuclei and sinusoids visible.
function amyloidField(id,x,y,step=2){
  E.setPathology(id);
  const counts=new Map();
  for(let j=-32;j<32;j++)for(let i=-32;i<32;i++){
    const {part}=E.identify(x+step*i,y+step*j,0.5);
    counts.set(part,(counts.get(part)||0)+1)
  }
  return label=>counts.get(label)||0
}
const muscle=amyloidField('',75675.5,499873.8),infiltrated=amyloidField('amyloid',75675.5,499873.8);
assert(infiltrated('Amyloid · interstitial deposit')>200);
assert.equal(infiltrated('Cardiomyocyte nucleus'),muscle('Cardiomyocyte nucleus'));
assert(infiltrated('Myocardial capillary')>0&&infiltrated('Myocardial capillary')<muscle('Myocardial capillary'));
const early=amyloidField('amyloid',-102129,748011),late=amyloidField('amyloid',97079,753450);
assert(early('Amyloid · mesangial deposit')>200&&late('Amyloid · confluent deposits')>1000);
assert(early('Glomerular capillary')>late('Glomerular capillary')*1.5);
const plates=amyloidField('amyloid',-109170,628617);
assert(plates('Amyloid · perisinusoidal deposit')>800);
assert.equal(plates('Hepatic sinusoid'),amyloidField('',-109170,628617)('Hepatic sinusoid'));
const pad=amyloidField('amyloid',153156,727376,4);
assert(pad('Amyloid · pericellular deposit')>100&&pad('Amyloid · septal deposit')>100);
// The two lesions must coexist in one field at diagnostic power. Check the
// glomerulus and cast independently so neither can overwrite its neighbour.
assert.equal(combined.stops[0].id,'renal-comparison');
for(const id of ['marrow-clone','plasma-cell','renal-comparison']){
  const {x,y,w,pl}=combined.stops.find(s=>s.id===id);
  for(const c of [amyloid,cases.find(c=>c.id==='myeloma')]){
    const s=c.stops.find(s=>s.id===id);
    assert.deepEqual([s.x,s.y,s.w,s.pl],[x,y,w,pl],id)
  }
}
function dab([r,g,b]){return r>b+25&&r>g+15}
// A plasma cell may show cytoplasmic CD138 as well as stronger membrane
// staining. Compare three points on the same profile, including its nucleus.
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const [id,points] of [
    ['myeloma',[[974.75,198681.25],[978.25,198675],[975.25,198677.25]]],
    ['amyloid',[[975.5,198678.75],[972.5,198676.25],[972,198675.5]]],
    ['',[[912.25,198698],[908,198698.25],[908,198702.5]]]
  ]){
    E.setPathology(id);E.setStain('cd138');
    const [rim,cytoplasm,nucleus]=points.map(([x,y])=>{
      const [r,,b]=E.identify(x,y,0.25).rgb;return r-b
    });
    assert(rim>cytoplasm+10&&cytoplasm>15&&nucleus< -40,id+' CD138 localization')
  }
  E.setPathology('myeloma');E.setStain();
  let hof=0;
  for(let j=0;j<192;j+=2)for(let i=0;i<192;i+=2)
    if(E.identify(879+i,198579+j,0.25).part==='Myeloma · perinuclear hof')hof++;
  // A few conspicuous Golgi regions in this field, including the guided one.
  assert(hof>10&&hof<140,'prominent hof area '+hof);
  for(const id of ['','myeloma','amyloid','myeloma-al']){
    E.setPathology(id);E.setPlane(0);
    for(const [x,y,chain] of [[151889.2,399323.1,'lambda'],[151927,399238,'kappa'],[38746,807522.9,'lambda']]){
      for(const stain of ['cd138','kappa','lambda']){
        E.setStain(stain);
        const q=E.identify(x,y,0.25);
        assert.equal(q.part,'Plasma cell');
        assert.equal(dab(q.rgb),stain==='cd138'||stain===chain,stain+' '+q.organ)
      }
    }
    // Esophageal, oral and pharyngeal membranes are CD138-positive controls
    // even with an empty case ID. A nearby epithelial nucleus stays blue.
    const {x,y}=E.stains.get('cd138').example;
    for(const [pl,u,v] of [[0,x*1000,y*1000],[0,44006.7,574497.1],[1,-85909,172999],[1,-14329,185004]]){
      E.setPlane(pl);
      for(const stain of ['cd138','kappa','lambda']){
        E.setStain(stain);
        const q=E.identify(u,v,0.25);
        assert.equal(dab(q.rgb),stain==='cd138',q.organ+' '+stain)
      }
    }
    E.setPlane(0);E.setStain('cd138');
    const [r,,b]=E.identify(43936.4,574450.4,0.25).rgb;
    assert(b>r+30)
  }
  E.setStain();E.setPathology('')
}
for(const sex of [0,1]){
  E.setSex(sex);
  const {x,y,w}=combined.stops[0];
  for(const [X,Y,source,part] of [[-100541,752176,'myeloma','fractured cast'],
     [-100547,752165,'myeloma','multinucleated giant cell'],[-100377,752145,'amyloid','mesangial deposit']]){
    assert(Math.hypot(X-x*1000,Y-y*1000)<w*0.3);
    for(const px of [0.25,1,2])for(const stain of ['',...combined.stains.filter(id=>id!=='em')]){
      E.setStain(stain);
      const at=id=>{E.setPathology(id);return E.identify(X,Y,px)};
      const q=at(combined.id);
      assert(q.part.endsWith(part),part);
      assert.deepEqual(q,at(source));
      assert.deepEqual(at(source==='amyloid'?'myeloma':'amyloid'),at(''));
      if(stain==='lambda'&&part!=='mesangial deposit')assert.equal(dab(q.rgb),part==='fractured cast');
      if(stain==='kappa'||stain==='cd138')assert(!dab(q.rgb));
      if(stain==='polarized')assert.equal(q.rgb[1]>60,source==='amyloid')
    }
  }
  // Marker-positive areas, not counts of cells. Normal plasma cells of
  // both light chains, a small lambda clone, then sheets of myeloma.
  const {x:cx,y:cy}=combined.stops.find(s=>s.id==='marrow-clone');
  function profile(id){
    E.setPathology(id);
    const counts=[],n=208,seen=new Uint8Array(n*n);
    for(const mode of ['cd138','kappa','lambda']){
      const rgba=new Uint8ClampedArray(4*n*n);
      E.setStain(mode);E.renderTile(cx*1000-n,cy*1000-n,2,n,rgba);
      let area=0;
      for(let i=0;i<n*n;i++)if(dab(rgba.subarray(i*4,i*4+3))){
        area++;
        if(mode==='kappa')seen[i]=1;
        if(mode==='lambda')assert(!seen[i],'light chains overlap')
      }
      counts.push(area)
    }
    return counts
  }
  const normal=profile(''),al=profile('amyloid'),mm=profile('myeloma');
  assert(normal.every(n=>n>0),'polytypic controls '+normal);
  assert(al[0]>normal[0]*2&&mm[0]>al[0]*4);
  assert(al[1]>0&&al[2]>al[1]*4&&mm[1]>0&&mm[2]>mm[1]*10);
  assert.deepEqual(profile(combined.id),mm);
  E.setStain();
  function skull(id){
    E.setPathology(id);
    let cortex=0,trabeculae=0;
    for(let y=4400;y<10400;y+=100)for(let x=14200;x<22200;x+=100){
      const {part}=E.identify(x,y,2);
      if(part==='Cortical bone')cortex++;
      if(part==='Trabecular bone')trabeculae++
    }
    return [cortex,trabeculae]
  }
  const control=skull(''),lytic=skull('myeloma');
  assert(lytic[0]<0.75*control[0]&&lytic[1]<0.5*control[1]);
  assert.deepEqual(skull('amyloid'),control);
  assert.deepEqual(skull(combined.id),lytic)
}
E.setPathology('');
}
const tour=stops(),basic=tour.filter(s=>s.basic);
assert(basic.length>=40&&basic.length<=50);
for(const s of tour){
  assert(s.home||s.sys,s.t);
  if(s.path)assert(ids.has(s.path))
}
// A colour change by itself is not enough. At high power, each guided
// field must land in the intended lesion, including sites in a syndrome.
const mucosalScc=/Squamous cell carcinoma · |High-grade squamous dysplasia/;
const markers={
  ppb:/Pleuropulmonary blastoma · /,'cystic-nephroma':/Cystic nephroma · /,slct:/Sertoli–Leydig cell tumor · /,
  'cafe-au-lait':/Café-au-lait macule · /,lisch:/Lisch nodule · /,
  'cutaneous-neurofibroma':/Cutaneous neurofibroma · /,'plexiform-neurofibroma':/Plexiform neurofibroma · /,
  'vestibular-schwannoma':/Vestibular schwannoma · /,meningioma:/(?:Meningioma|Dural tail) · /,ependymoma:/Ependymoma · /,
  cin1:/CIN1 · /,cin3:/CIN3 · /,cervixscc:/(?:HSIL|Cervical SCC) · /,
  'ov-serous':/Serous cystadenoma · /,'ov-mucinous':/Mucinous cystadenoma · /,sbot:/Serous borderline tumor · /,
  'ov-endometrioid':/Ovarian endometrioid carcinoma · /,'ov-clear':/Ovarian clear cell carcinoma · /,
  agct:/Adult granulosa cell tumor · /,dermoid:/Mature cystic teratoma · /,dysgerminoma:/Dysgerminoma · /,
  seminoma:/(?:Seminoma|GCNIS) · /,embryonal:/(?:Embryonal carcinoma|Metastatic embryonal carcinoma|GCNIS) · /,
  yst:/(?:Yolk sac tumor|GCNIS) · /,leydig:/Leydig cell tumor · /,
  'mixed-gct':/(?:Embryonal carcinoma|Yolk sac tumor|GCNIS|Mixed germ cell tumor) · /,
  hgsc:/(?:High-grade serous carcinoma|Metastatic serous carcinoma|STIC) · /,
  pv:/PV · /,et:/ET · /,'pre-pmf':/Pre-PMF · /,pmf:/PMF · /,cml:/CML · /,
  porokeratosis:/Porokeratosis · /,alopecia:/Alopecia areata · /,'lichen-sclerosus':/Lichen sclerosus · /,
  tonguescc:mucosalScc,larynxscc:mucosalScc,glotticscc:mucosalScc,
  skinscc:/Actinic keratosis|SCC in situ|Squamous cell carcinoma · |Solar elastosis/,ka:/Keratoacanthoma · /,
  uc:/UC · /,crohn:/Crohn’s · /,
  dlb:/Lewy body dementia · |Lewy (?:body|neurite)/,parkinson:/Parkinson · |Lewy (?:body|neurite)/,
  caa:/(?:Amyloid angiopathy|Lobar hemorrhage) · |Red cell in the tissue/,
  'acute-infarct':/Acute infarct · |Carotid thrombus · |Embolus · |Eosinophilic neuron|Neutrophil/,'subacute-infarct':/Subacute infarct · |Embolus · /,'old-infarct':/Old infarct · |Recanalized embolus · /,
  'global-ischemia':/Global ischemia · |Eosinophilic (?:neuron|Purkinje cell)/,
  'bacterial-meningitis':/Bacterial meningitis · |Neutrophil|Diplococci/,
  polymyositis:/Endomysial lymphocyte|Macrophage|Invaded muscle fiber|Regenerating muscle fiber/,
  dermatomyositis:/Perivascular lymphocyte|Perifascicular atrophic fiber|Necrotic fiber|Punched-out vacuole|Interface dermatitis|Tubuloreticular inclusion/,
  ibm:/[Rr]immed vacuole|Angular atrophic fiber|Invaded muscle fiber|Endomysial lymphocyte|COX-deficient fiber|Tubulofilaments/,
  'mitochondrial-myopathy':/Ragged red fiber|Subsarcolemmal mitochondria$|COX-deficient fiber|Abnormal mitochondrion|Paracrystalline inclusion/,
  dmd:/Endomysial fibrosis|Regenerating muscle fiber|Necrotic fiber|Hypercontracted fiber|Revertant fiber/,
  'neurogenic-atrophy':/Angular atrophic fiber|Nuclear clump|Target fiber|Degenerated corticospinal tract|loss of motor neurons|Bunina body/,
  celiac:/Celiac disease · /,alzheimers:/Alzheimer · /,oa:/Osteoarthritis · /,ra:/RA · /,psoriasis:/(Psoriasis|PsA) · /,eczema:/Eczema · /,
  mfs:/Myxofibrosarcoma · /,lgfms:/LGFMS · /,wdlps:/ALT · /,desmoid:/Desmoid fibromatosis · /,'desmoid-mesentery':/Desmoid fibromatosis · /,
  nlphl:/NLPHL · /,sm:/Systemic mastocytosis · /,mastocytoma:/Mastocytoma · /,pbl:/Plasmablastic lymphoma · /,
  osteoporosis:/Osteoporosis · /,osteopetrosis:/Osteopetrosis · /,
  'hip-fracture':/Femoral neck fracture · /,gout:/Gout · /,cppd:/CPPD · /,
  endocarditis:/Infective endocarditis · /,pfe:/Fibroelastoma · /,myxoma:/Cardiac myxoma · /,
  reactive:/Reactive node · /,tb:/Tuberculosis · /,giardia:/Giardia · /,
  hpylori:/H\. pylori gastritis · |Helicobacter pylori/,histoplasmosis:/Histoplasmosis · |Histoplasma capsulatum/,
  naegleria:/Naegleria · |Naegleria fowleri trophozoite/,hsv:/Herpes (?:esophagitis|encephalitis) · |infected (?:squamous )?cell|viral inclusion/i,
  amyloid:/(?:Amyloid|AL) · |Amyloid fibrils/,myeloma:/Myeloma · /,'myeloma-al':/(?:Myeloma|Amyloid) · |Amyloid fibrils/,
  uip:/UIP · /,nsip:/NSIP · /,
  lch:/Langerhans cell histiocytosis · |^Eosinophil$/,ecd:/Erdheim–Chester disease · /,rdd:/Rosai–Dorfman disease · /,
  'cortical-tuber':/Cortical tuber · /,'subependymal-nodule':/Subependymal nodule · /,
  men1:/Parathyroid hyperplasia · /,men2a:/Medullary thyroid carcinoma · /,men2b:/Medullary thyroid carcinoma · /,
  'parathyroid-hyperplasia':/Parathyroid hyperplasia · /,mtc:/Medullary thyroid carcinoma · |C-cell hyperplasia/,
  gastrinoma:/Duodenal gastrinoma · /,pannet:/Pancreatic neuroendocrine tumor · /,pitnet:/PitNET · /,'mucosal-neuroma':/Mucosal neuroma · /,
  cmtc:/CMTC · /,'aml-renal':/Angiomyolipoma/i,angiofibroma:/Facial angiofibroma · /,pheochromocytoma:/Pheochromocytoma/i,
  'renal-vhl':/Clear cell (?:RCC|renal cell carcinoma)|Renal cyst/,
  'serous-cystadenoma':/Serous cystadenoma|Simple pancreatic cyst/,
  hemangioblastoma:/Hemangioblastoma/,
  'duodenal-adenoma':/Duodenal adenoma/,
  fap:/Tubular adenoma|adenocarcinoma|Pigmented fundus lesion/,
  pca:/prostatic adenocarcinoma/i,pdac:/Pancreatic ductal adenocarcinoma/,chl:/Hodgkin lymphoma/,
  mel:/melanoma/i,osteo:/Osteosarcoma/,
  ptc:/papillary (?:thyroid carcinoma|microcarcinoma)/i,
  earlycolon:/adenocarcinoma/i,colon:/adenocarcinoma/i,
  adenoma:/Tubular adenoma/i,
  acc:/Adrenocortical carcinoma/,bcc:/Basal cell carcinoma · /,
  okc:/Odontogenic keratocyst · /,dnmb:/Nodular medulloblastoma · /,
  gbm:/Glioblastoma/,med:/Medulloblastoma/,
  oligo:/Oligodendroglioma · /,astro2:/Astrocytoma · /,astro3:/Astrocytoma · /,pilocytic:/Pilocytic astrocytoma · /,
  pxa:/Pleomorphic xanthoastrocytoma · /,sega:/Subependymal giant cell astrocytoma · /,tsc:/Subependymal nodule · /,
  ftc:/follicular thyroid carcinoma/i,fvptc:/Papillary carcinoma, follicular variant · /,
  graves:/Graves disease · |Thyroid eye disease · /,aplastic:/Aplastic marrow · |Aplastic anemia · /,lung:/Lung adenocarcinoma/,
  gct:/Giant cell tumor/,abc:/Aneurysmal bone cyst/,scd:/Sickle cell disease|Renal medullary carcinoma/,
  ...Object.fromEntries(['idc','idc-her2','idc-tnbc'].map(id=>[id,/Invasive ductal carcinoma|Ductal carcinoma in situ|Metastatic breast carcinoma/])),
  ilc:/Invasive lobular carcinoma|Lobular carcinoma in situ|Metastatic breast carcinoma/,
  rcc:/Clear cell (?:RCC|renal cell carcinoma)/i,
  chromophobe:/Chromophobe RCC · /,oncocytoma:/Oncocytoma · /,
  'uc-pelvis':/Urothelial carcinoma/,'uc-ureter':/Urothelial carcinoma|Von Brunn nest/,
  'uc-bladder':/Urothelial carcinoma|Von Brunn nest/,'uc-urethra':/Urothelial carcinoma/,
  prcc:/Papillary RCC · /,tfe3rcc:/TFE3 RCC · /,ccprct:/Clear cell papillary tumor · /,
  athero:/Atheroma|Atherosclerosis/,
  fl:/Follicular lymphoma/,mcl:/MCL · /,sll:/CLL\/SLL · /,nmzl:/NMZL · /,lpl:/LPL · /,
  aml:/myeloblast|Auer rod/i,
  hcc:/Hepatocellular carcinoma · /,hca:/Hepatocellular adenoma · |Unpaired artery/,iha:/Inflammatory adenoma · |Bile ductule/,bhca:/β-catenin-activated adenoma · |Bile (?:plug|in a pseudogland)|Unpaired artery/,fnh:/Focal nodular hyperplasia|Bile ductule/,
  icca:/Intrahepatic cholangiocarcinoma · /,ecca:/Perihilar cholangiocarcinoma · |Biliary intraepithelial neoplasia|Bile plug/,
  lupus:/lupus nephritis|Wire loop|Mesangial hypercellularity|Subendothelial deposit|Tubuloreticular inclusion|Interface dermatitis|Apoptotic keratinocyte|Libman–Sacks vegetation/,
  trichilemmoma:/Trichilemmoma/,papilloma:/Oral papilloma/,polyp:/Hamartomatous polyp/,
  nodules:/Thyroid nodule/,lhermitte:/Dysplastic (?:folium|ganglion)/
};
// These fields frame structures adjacent to tumor. Their centers retain
// the names of the duct lumen or nerve fibers, including in the case.
const adjacent=new Map([
  ['global-ischemia/dentate-gyrus','Hippocampus / Dentate gyrus · granule cell layer'],
  ['pdac/dilated-bile-duct','Common bile duct / Lumen'],
  ['pdac/pancreatic-duct','Common bile duct · in the pancreas / Lumen'],
  ['pdac/perineural-invasion','Pancreas / Endoneurium'],
  ['uc-ureter/uc-dilated','Ureter / Lumen'],
  ['ecca/stricture','Common hepatic duct / Lumen'],['ecca/obstructed-tract','Liver / Portal venule']
]);
// Check the specific architecture at the center of selected fields. An
// undifferentiated patch labelled only by case would also pass markers.
const findings=new Map([
  ['hcc/margin','capsule'],['hcc/architecture','thick plates'],['hcc/pseudoglands','pseudoglands'],['hcc/vein-invasion','tumor in a portal vein'],
  ['hca/margin','hepatocytes'],['hca/vessels','Unpaired artery'],['hca/hemorrhage','hemorrhage'],
  ['iha/margin','hepatocytes'],['iha/dilated-sinusoids','dilated sinusoid'],['iha/inflamed-artery','thick-walled artery'],['iha/ductules','thick-walled artery'],
  ['bhca/margin','hepatocytes'],['bhca/pseudoglands','Bile in a pseudogland'],['bhca/cholestasis','Bile plug'],['bhca/vessels','Unpaired artery'],['bhca/nuclear-beta-catenin','hepatocytes'],['fnh/central-scar','thick-walled artery'],['fnh/thick-artery','thick-walled artery'],
  ['fnh/ductular-reaction','Bile ductule'],['icca/cells','glands'],['icca/hyaline-center','hyaline center'],['ecca/cells','malignant gland'],['ecca/lining','Biliary intraepithelial neoplasia'],
  ['ecca/perineural-invasion','perineural invasion'],['ecca/cholestasis','Bile plug'],
  ['hepatitis-c/bile-duct','Bile duct'],['hepatitis-c/acidophil-body','Acidophil body'],['aih/bile-duct','Bile duct'],['aih/plasma-cells','Plasma cell'],['aih/rosette','Hepatocyte rosette'],
  ['aih/emperipolesis','Emperipolesis'],['pbc/bile-duct','Damaged bile duct'],['pbc/portal-tract','Damaged bile duct'],['psc/bile-duct','Atrophic bile duct'],['psc/portal-tract','Atrophic bile duct'],['psc/duct-scar','Periductal fibrosis'],
  ['mash/central-vein','Central vein'],['mash/ballooned-cells','Mallory–Denk body'],['hepatitis-b/ground-glass','Ground-glass hepatocyte'],['hepatitis-b/hbsag','Ground-glass hepatocyte'],
  ['hemochromatosis/hepatocytes','Iron granules'],['a1at/globules','Alpha-1 antitrypsin globule'],['acetaminophen/framework','Necrotic hepatocytes'],
  ['cirrhosis/septum','Fibrous septum'],['cirrhosis/plates','Regenerative nodule'],
  ['ov-serous/cyst-lining','ciliated epithelium'],['ov-mucinous/cyst-lining','mucinous columnar lining'],
  ['sbot/cyst-lining','stratified epithelium'],['sbot/branches','fibrovascular core'],
  ['sbot/sbt-core','capillary'],['sbot/tufts','epithelial tuft'],
  ['ov-endometrioid/ov-cells','crowded glands'],['ov-endometrioid/morule','squamous morule'],
  ['ov-clear/ov-cells','hobnail cell'],['ov-clear/ov-napsin','hobnail cell'],
  ...['ov-endometrioid','ov-clear'].map(id=>[id+'/old-blood','endometriotic lining']),
  ['agct/agct-hemorrhage','hemorrhage'],['embryonal/tumor-embolus','intravascular tumor'],
  ['mixed-gct/mixed-tumor-embolus','Embryonal carcinoma · intravascular tumor'],
  ['embryonal/nodal-necrosis','Metastatic embryonal carcinoma · necrosis'],
  ...['para-aortic-node','subcapsular-deposit','nodal-cells','nodal-oct4','nodal-cd30']
    .map(key=>['embryonal/'+key,'Metastatic embryonal carcinoma · primitive cells']),
  ['agct/call-exner','Call–Exner body'],['agct/grooves','grooved nucleus'],
  ['dysgerminoma/germ-cells','clear germ cell'],['dysgerminoma/lymphocytes','lymphocyte'],
  ['dermoid/epidermis','Stratum spinosum'],['dermoid/hair','Outer root sheath'],
  ['dermoid/sebaceous','Sebocyte'],['dermoid/respiratory','Respiratory epithelium'],
  ['dermoid/cartilage','Hyaline cartilage'],['seminoma/testis-oct4','clear germ cell'],
  ['seminoma/seminoma-kit','clear germ cell'],['embryonal/embryonal-mitosis','mitotic figure'],
  ['embryonal/embryonal-necrosis','necrosis'],['embryonal/embryonal-cd30','primitive gland lumen'],
  ['yst/yolk-patterns','microcyst'],['yst/yolk-solid','solid growth'],
  ['yst/schiller-duval','central vessel'],['yst/hyaline-globule','hyaline globule'],
  ['yst/yolk-afp','microcyst'],['leydig/reinke-crystal','Reinke crystal'],
  ['leydig/leydig-inhibin','polygonal cell'],['mixed-gct/mixed-interface','Embryonal carcinoma · primitive cells'],
  ...['seminoma','embryonal','yst','mixed-gct'].map(id=>[id+'/gcnis-oct4','GCNIS · atypical germ cell']),
  ['chromophobe/binucleate-cell','binucleate cell'],['oncocytoma/stellate-scar','stellate scar'],
  ['oncocytoma/renal-ck7','oncocyte'],['prcc/foamy-macrophages','foamy macrophages'],
  ['prcc/papillary-calcification','psammoma body'],['tfe3rcc/tfe3-calcification','psammoma body'],
  ['tfe3rcc/nuclear-tfe3','tumor cell'],['ccprct/renal-caix','tubular lumen'],
  ['men1/men-neck','chief cells'],['men2a/men-neck','tumor nests'],['men2b/men-neck','tumor nests'],
  ['parathyroid-hyperplasia/parathyroids','chief cells'],['parathyroid-hyperplasia/parathyroid-chief-cells','chief cells'],
  ['parathyroid-hyperplasia/parathyroid-chromogranin','chief cells'],['parathyroid-hyperplasia/parathyroid-interface','compressed thyroid · Colloid'],
  ['pannet/pancreatic-nodules','organoid nests'],['pannet/compressed-acini','fibrous pseudocapsule'],
  ['pannet/organoid-nests','organoid nests'],['pannet/stippled-chromatin','tumor cell'],
  ['pannet/pannet-chromogranin','organoid nests'],['pannet/pancreatic-microadenoma','trabeculae'],['pannet/islet-control','trabeculae'],
  ['gastrinoma/duodenal-gastrinomas','organoid nests'],['gastrinoma/gastrinoma-margin','organoid nests'],
  ['gastrinoma/gastrinoma-nests','organoid nests'],['gastrinoma/gastrinoma-gastrin','organoid nests'],
  ['gastrinoma/gastrinoma-second','trabeculae'],
  ['pitnet/pituitary-prolactin','sheets of tumor cells'],['pitnet/pituitary-lactotrophs','compressed anterior lobe'],
  ['pitnet/pituitary-microadenoma','sheets of tumor cells'],['pitnet/pituitary-reticulin','sheets of tumor cells'],
  ['mtc/mtc-thyroid','tumor nests'],['mtc/mtc-margin','entrapped follicle'],['mtc/mtc-calcitonin','tumor nests'],
  ['mtc/mtc-amyloid','stromal amyloid'],['mtc/mtc-congo','stromal amyloid'],['mtc/mtc-polarized','stromal amyloid'],
  ['mtc/c-cell-hyperplasia','C-cell hyperplasia'],['mucosal-neuroma/neuroma-s100','Schwann cell'],
  ['mcl/irregular-cells','irregular mantle cell'],['nmzl/monocytoid-cells','monocytoid B cell'],
  ['sll/small-cells','small lymphocyte'],['sll/paraimmunoblast','paraimmunoblast'],
  ['sll/iliac-marrow','marrow nodule'],['sll/marrow-nodule','marrow nodule'],
  ['sll/marrow-cells','small lymphocyte'],['sll/circulating-lymphocyte','circulating small lymphocyte'],
  ['lpl/iliac-marrow','marrow infiltrate'],['lpl/marrow-b-cells','small B lymphocyte'],
  ['lpl/dutcher-body','Dutcher body'],['lpl/plasma-cells','plasma cell'],['lpl/open-sinus','patent sinus'],
  ['cin1/surface','binucleated koilocyte'],['cin1/interface','lower third atypia'],
  ['cin3/surface','high-grade squamous dysplasia'],['cervixscc/margin','high-grade squamous dysplasia'],
  ['cervixscc/invasive-front','invasive nest'],['cervixscc/nest-rna','invasive nest'],
  ['wdlps/muscle-interface','compressed muscle'],['wdlps/adipocytes','adipocytes'],['wdlps/lipoblast','lipoblast'],
  ['wdlps/atypical-stroma','atypical stromal cell'],['wdlps/mdm2','atypical stromal cell'],
  ['wdlps/cdk4','atypical stromal cell'],['wdlps/mdm2-fish','atypical stromal cell'],
  ['osteoporosis/proximal-femur','expanded marrow space'],['osteoporosis/superior-cortex','thin cortex'],
  ['osteoporosis/trabecular-bridge','expanded marrow space'],['osteoporosis/lamellae','thin trabecula'],
  ['osteoporosis/lumbar-vertebra','thin trabecula'],['osteoporosis/vertebral-marrow','thin trabecula'],
  ['osteopetrosis/proximal-femur','residual marrow'],['osteopetrosis/superior-cortex','cortex'],
  ['osteopetrosis/trabecular-bridge','thick trabecula'],['osteopetrosis/lamellae','thick trabecula'],
  ['osteopetrosis/cartilage-core','calcified cartilage'],['osteopetrosis/osteoclast','osteoclast'],
  ['osteopetrosis/lumbar-vertebra','thick trabecula'],['osteopetrosis/vertebral-marrow','thick trabecula'],
  ['hip-fracture/femoral-neck','fibrin'],['hip-fracture/superior-cortex','hematoma'],['hip-fracture/inferior-cortex','broken cortex'],
  ['hip-fracture/hemarthrosis','blood in joint'],['hip-fracture/trabecula','broken trabecula'],
  ['hip-fracture/bone-fragment','bone fragment'],['hip-fracture/fracture-hematoma','hematoma'],
  ['ra/medial-compartment','joint fluid'],['ra/synovitis','pannus'],
  ['ra/aggregate','lymphoid aggregate'],['ra/plasma-cells','plasma cell'],['ra/lining','hyperplastic lining'],
  ['ra/fibrin','surface fibrin'],['ra/pannus','pannus'],['ra/erosion','pannus'],['ra/joint-fluid','neutrophil'],
  ['ra/right-knee','lymphoid aggregate'],['ra/nodule','fibrinoid necrosis'],['ra/necrosis','fibrinoid necrosis'],['ra/palisade','palisading histiocytes'],
  ['psoriasis/plaque','elongated rete ridge'],['psoriasis/rete','elongated rete ridge'],['psoriasis/papilla','dilated capillary'],
  ['psoriasis/scale','parakeratosis'],['psoriasis/munro','Munro microabscess'],
  ['psoriasis/follicle','dermal papilla'],['psoriasis/right-knee','elongated rete ridge'],['psoriasis/elbow','elongated rete ridge'],
  ['eczema/plaque','granular layer'],['eczema/rete','intraepidermal vesicle'],['eczema/spongiosis','spongiosis'],
  ['eczema/exocytosis','lymphocyte exocytosis'],['eczema/vesicle','intraepidermal vesicle'],
  ['eczema/crust','serum crust'],['eczema/cuff','perivascular inflammation'],
  ['psoriasis/dip','marginal erosion'],['psoriasis/synovitis','congested vessel'],['psoriasis/erosion','marginal erosion'],
  ['psoriasis/osteoclast','osteoclast'],['psoriasis/enthesitis','enthesitis'],['psoriasis/new-bone','new woven bone'],
  ['gout/tophi','urate deposit'],['gout/erosion','erosion margin'],['gout/tophus','histiocytes'],
  ['gout/giant-cell','giant cell'],['gout/clefts','urate deposit'],['gout/urate-crystals','urate deposit'],
  ['cppd/knee','meniscal deposits'],['cppd/meniscus','meniscal deposits'],['cppd/cartilage','chondrocalcinosis'],
  ['cppd/synovitis','acute synovitis'],['cppd/cpp-crystals','CPP crystal'],['cppd/positive-birefringence','CPP crystal'],
  ['endocarditis/mitral-valve','fibrin'],['endocarditis/attachment','valve injury'],
  ['endocarditis/neutrophils','neutrophil'],['endocarditis/fibrin','fibrin'],['endocarditis/mass-detail','bacterial colonies'],
  ['endocarditis/gram-positive-cocci','bacterial colonies'],
  ['pfe/mitral-valve','fibroelastic core'],['pfe/attachment','stalk'],['pfe/fronds','fibroelastic core'],
  ['pfe/cross-section','fibroelastic core'],['pfe/endothelium','endothelium'],['pfe/mass-detail','fibroelastic core'],
  ['myxoma/atrial-mass','myxoid matrix'],['myxoma/stalk-vessel','stalk vessel'],['myxoma/attachment','fibrous stalk'],
  ['myxoma/myxoid-matrix','myxoid matrix'],['myxoma/lepidic-cuff','perivascular cuff'],
  ['myxoma/hemorrhage','hemorrhage'],['myxoma/hemosiderin','hemosiderin'],
  ['sm/mast-cell-aggregates','mast cell aggregate'],['sm/mast-cell-trabecula','mast cell aggregate'],
  ['sm/spindled-mast-cells','spindled mast cell'],['sm/marrow-eosinophils','eosinophil'],
  ['sm/marrow-tryptase','ovoid mast cell'],['sm/aberrant-cd25','ovoid mast cell'],
  ['sm/scattered-mast-cell','scattered mast cell'],['sm/contralateral-ilium','ovoid mast cell'],
  ['sm/flank-skin','basal hyperpigmentation'],['sm/pigmented-macule','basal hyperpigmentation'],['sm/dermal-mast-cells','perivascular mast cell'],
  ['sm/dermal-tryptase','interstitial mast cell'],
  ['mastocytoma/flank-skin','mast cell'],['mastocytoma/follicle-displacement','mast cell'],
  ['mastocytoma/plaque-epidermis','basal hyperpigmentation'],['mastocytoma/pigmented-macule','mast cell'],
  ['mastocytoma/dermal-mast-cells','mast cell'],['mastocytoma/plaque-eosinophils','eosinophil'],
  ['mastocytoma/dermal-tryptase','mast cell'],['mastocytoma/plaque-margin','mast cell'],
  ['pbl/palatal-mass','plasmablast'],['pbl/palatal-lining','attenuated mucosa'],['pbl/palatal-fat','entrapped fat'],
  ['pbl/pbl-turnover','tingible body macrophage'],['pbl/pbl-plasmablast','prominent nucleolus'],['pbl/pbl-mitosis','mitotic figure'],
  ['pbl/pbl-cd138','plasmablast'],['pbl/pbl-cd20','small lymphocyte'],['pbl/pbl-ki67','plasmablast'],['pbl/pbl-eber','prominent nucleolus'],
  ['nlphl/nlphl-capsule','capsule'],['nlphl/mixed-infiltrate','B-cell nodule'],
  ['nlphl/supraclavicular-node','B-cell nodule'],['nlphl/follicle-comparison','B-cell nodule'],
  ['nlphl/reed-sternberg-cell','LP cell'],['nlphl/lp-cell-markers','LP cell'],['nlphl/t-cell-rosette','LP cell'],
  ['cmtc/multifocal-cmtc','cribriform growth'],['cmtc/cmtc-capsule','fibrous capsule'],
  ['cmtc/cribriform-bridges','cribriform growth'],['cmtc/squamoid-morule','squamoid morule'],
  ['cmtc/cmtc-beta-catenin','cribriform growth'],
  ...['desmoid','desmoid-mesentery'].flatMap(id=>[[id+'/fascicles','collagen'],[id+'/spindle-cells','spindle cell'],
    [id+'/gaping-vessels','vessel lumen'],[id+'/nuclear-beta-catenin','spindle cell']]),
  ['desmoid/trapped-muscle','trapped muscle fiber'],['desmoid-mesentery/trapped-muscle','trapped smooth muscle'],
  ['desmoid-mesentery/infiltrating-edge','trapped fat cell'],['desmoid-mesentery/keloid-like-collagen','keloid-like collagen'],
  ['aml-renal/aml-hmb45','smooth muscle'],['aml-renal/aml-actin','thick vessel wall'],
  ['pheochromocytoma/pheo-chromogranin','zellballen'],['pheochromocytoma/pheo-sustentacular','sustentacular cell'],
  ['tonguescc/dyskeratosis','dyskeratosis'],['tonguescc/muscle-invasion','invasive nest'],
  ['larynxscc/mitosis','mitotic figure'],['larynxscc/reinkes-space','invasive nest'],
  ['glotticscc/paraglottic-space','invasive nest'],['glotticscc/leading-edge','invasive nest'],
  ['ka/mature-crater','keratin plug'],['ka/involuting-crater','keratin plug'],
  ['ka/plug-margin','keratin plug'],['ka/keratin-cyst','keratin cyst'],['ka/fibrosis','superficial fibrosis'],
  ['skinscc/actinic-keratosis','Actinic keratosis'],['skinscc/scc-in-situ','SCC in situ'],
  ['skinscc/solar-elastosis','Solar elastosis'],['skinscc/suprabasal-mitosis','mitotic figure'],
  ['skinscc/invasive-front','invasive nest'],
  ['acc/adrenal-necrosis','geographic necrosis'],['acc/adrenal-mitosis','atypical mitosis'],
  ['acc/adrenal-invasion','capsular invasion'],['bcc/peripheral-palisading','peripheral palisading'],
  ['bcc/retraction-cleft','retraction cleft'],['okc/corrugated-parakeratin','corrugated parakeratin'],
  ['okc/basal-palisade','palisaded basal cells'],['okc/daughter-cyst','daughter cyst'],
  ['dnmb/neuronal-differentiation','pale nodule'],['dnmb/internodular-mitosis','mitotic figure'],
  ['Junctional nests','junctional nest'],['Pagetoid spread','pagetoid spread'],
  ['mel/dermal-invasion','dermal invasion'],['Variable melanin','melanin'],
  ['Dermal mitosis','mitotic figure'],['Deep invasive edge','dermal invasion'],
  ['Lack of maturation','prominent nucleolus'],
  ['Back-to-back follicles','neoplastic follicle'],['Centrocytes','centrocyte'],
  ['A centroblast','centroblast'],['Iliac marrow','paratrabecular infiltrate'],
  ['Paratrabecular infiltrate','centrocyte'],
  ['High-grade dysplasia at the ulcer edge','high-grade dysplasia'],['Well-formed invasive glands','well-formed glands'],
  ['earlycolon/dysplastic-surface','high-grade dysplasia'],
  ['earlycolon/wall-depth','well-formed glands'],['colon/wall-depth','malignant glands'],
  ['earlycolon/muscularis-mucosae','desmoplasia'],
  ['earlycolon/submucosal-invasion','well-formed glands'],['earlycolon/desmoplasia','desmoplasia'],
  ['earlycolon/mesocolic-attachment','Mesocolic connective tissue'],['colon/mesocolic-attachment','poorly differentiated nest'],
  ['earlycolon/free-serosa','Peritoneal cavity'],['colon/free-serosa','Peritoneal cavity'],
  ['Cribriform growth','cribriform growth'],
  // The colon and mole tours share a finding name but teach different structures.
  ['colon/invasive-front','poorly differentiated nest'],
  ['invasive-mole/invasive-front','Invasive mole · Villous cytotrophoblast'],
  ['complete-mole/invasive-front','Myometrium'],['partial-mole/invasive-front','Myometrium'],
  ['Tumor budding','tumor bud'],['Nodal cribriform growth','cribriform growth'],
  ['Second middle colic node','well-formed glands'],['Liver metastasis','central necrosis'],
  ['Liver · gland-forming rim','well-formed glands'],['Liver · poorly differentiated nests','poorly differentiated nest'],
  ['Brain · fused glands','cribriform growth'],['Stalk to head','fibrovascular stalk'],
  ['Crowded tubules','oblique gland'],
  ['Low-grade dysplasia','dysplastic gland'],['Desmoplastic trichilemmoma','desmoplastic stroma'],
  ['Branching papillary cores','fibrovascular core'],['Capillary loop','capillary loop'],
  ['Hard palate papule','fibrous core'],
  ['Right upper lobe nodule','desmoplasia'],['Lepidic growth','lepidic growth'],
  ['Tumor on an alveolar septum','lepidic growth'],['Invasion into lung','desmoplasia'],
  ['Acinar growth','acinar growth'],['Atypia in an acinus','acinar growth'],
  ['Papillary growth','papillary growth'],['Fibrovascular core','fibrovascular core'],
  ['graves/diffuse-goiter','pale colloid'],['graves/right-thyroid-lobe','pale colloid'],
  ['graves/papillary-infoldings','pale colloid'],['graves/basal-nuclei','tall follicular cell'],
  ['graves/scalloped-colloid','pale colloid'],['graves/lymphoid-follicle','germinal center'],
  ['graves/b-and-t-cells','germinal center'],['graves/isthmus','tall follicular cell'],
  ['graves/eye-muscles','endomysial edema'],['graves/muscle-edema','endomysial edema'],['graves/spared-tendon','swollen muscle'],
  ...['vertebral-marrow','lymphocytes','t-cells','erythroid-island','megakaryocytes','reticulin','iliac-marrow']
    .map(key=>['aplastic/'+key,'fat in place of blood-forming cells']),
  ['aplastic/blood','erythrocyte'],
  ...['lumbar-vertebra','lumbar-marrow'].map(key=>['aplastic/'+key,'residual island of erythroid precursors']),
  ['fvptc/cleared-nuclei','large, clear, overlapping nuclei'],['fvptc/pseudoinclusions','dense colloid'],
  ['fvptc/capsular-invasion','capsular invasion · large, clear, overlapping nuclei'],['fvptc/free-capsular-vein','capsular vein lumen'],
  ...['uc-pelvis','uc-ureter','uc-bladder','uc-urethra'].flatMap(id=>[[id+'/uc-papillary','papillary frond'],[id+'/uc-cells','papillary frond']]),
  ['uc-pelvis/uc-overview','papillary frond'],['uc-pelvis/uc-wall','papillary frond'],['uc-pelvis/uc-lamina','invasive nest'],
  ['uc-pelvis/uc-muscle','desmoplastic stroma'],['uc-pelvis/uc-deep','desmoplastic stroma'],
  ...['uc-situ','uc-mimic','uc-marker'].map(id=>['uc-pelvis/'+id,'in situ · collecting duct']),['uc-pelvis/uc-fornix','in situ'],
  ['uc-ureter/uc-overview','papillary frond'],['uc-ureter/uc-wall','papillary frond'],['uc-ureter/uc-lamina','papillary frond'],
  ['uc-ureter/uc-muscle','desmoplastic stroma'],['uc-ureter/uc-deep','invasive nest'],['uc-ureter/uc-situ','flat margin'],
  ['uc-ureter/uc-mimic','Von Brunn nest'],['uc-ureter/uc-marker','invasive nest'],
  ['uc-bladder/uc-overview','papillary frond'],['uc-bladder/uc-wall','papillary frond'],['uc-bladder/uc-lamina','invasive nest'],
  ['uc-bladder/uc-muscularis-mucosae','invasive nest'],['uc-bladder/uc-muscle','invasive nest'],['uc-bladder/uc-deep','invasive nest'],
  ['uc-bladder/uc-situ','carcinoma in situ'],['uc-bladder/uc-mimic','in situ · von Brunn nest'],['uc-bladder/uc-marker','carcinoma in situ'],
  ['uc-bladder/uc-denuded','carcinoma in situ'],['uc-bladder/uc-benign-nest','Von Brunn nest'],
  ['uc-urethra/uc-overview','papillary frond'],['uc-urethra/uc-wall','carcinoma in situ'],
  ...['uc-lamina','uc-muscle','uc-deep','uc-marker'].map(id=>['uc-urethra/'+id,'invasive nest']),
  ...['uc-situ','uc-mimic','uc-duct-end'].map(id=>['uc-urethra/'+id,'in situ · prostatic duct']),
  ['polymyositis/invaded-fibers','Endomysial lymphocyte'],['polymyositis/cd8','Endomysial lymphocyte'],['polymyositis/necrotic-fiber','Macrophage'],
  ['polymyositis/regenerating-fiber','Regenerating muscle fiber'],
  ['dermatomyositis/atrophic-fibers','Perifascicular atrophic fiber'],['dermatomyositis/perivascular-lymphocytes','Perivascular lymphocyte'],
  ['dermatomyositis/microinfarct','Necrotic fiber with macrophages'],['dermatomyositis/punched-out-vacuoles','Punched-out vacuole'],
  ['ibm/rimmed-vacuole','Rimmed vacuole'],['ibm/trichrome','Rimmed vacuole'],['ibm/p62','Fiber with rimmed vacuoles'],['ibm/invaded-fibers','Invaded muscle fiber'],
  ['ibm/angular-fibers','Angular atrophic fiber'],['ibm/cox-sdh','COX-deficient fiber'],
  ['mitochondrial-myopathy/ragged-fibers','Subsarcolemmal mitochondria'],['mitochondrial-myopathy/ragged-red-fiber','Ragged red fiber'],
  ['mitochondrial-myopathy/cox-deficient-fibers','COX-deficient fiber'],
  ['mitochondrial-myopathy/ragged-fiber-em','Abnormal mitochondrion'],['mitochondrial-myopathy/crescent-em','Abnormal mitochondrion'],['mitochondrial-myopathy/parking-lot','Paracrystalline inclusion'],
  ['ibm/vacuole-em','Tubulofilaments'],['ibm/tubulofilaments','Tubulofilaments'],['dermatomyositis/capillary-em','Tubuloreticular inclusion'],['dermatomyositis/tubuloreticular-inclusion','Tubuloreticular inclusion'],
  ['dmd/fibrosis','Endomysial fibrosis'],['dmd/regenerating-group','Regenerating muscle fiber'],['dmd/necrotic-group','Necrotic fiber with macrophages'],
  ['dmd/hypercontracted-fiber','Hypercontracted fiber'],['dmd/revertant-fibers','Revertant fiber'],['dmd/spectrin','Necrotic fiber with macrophages'],
  ['neurogenic-atrophy/atrophic-group','Angular atrophic fiber'],['neurogenic-atrophy/nuclear-clumps','Nuclear clump'],['neurogenic-atrophy/target-fibers','Target fiber'],
  ['neurogenic-atrophy/ventral-horn','loss of motor neurons'],['neurogenic-atrophy/bunina-body','Bunina body'],
  ...['corticospinal-tracts','myelin-loss','pyramids'].map(id=>['neurogenic-atrophy/'+id,'Degenerated corticospinal tract']),
  ['parkinson/lewy-body','Lewy body'],['parkinson/free-pigment','pigment-laden macrophage'],['parkinson/vagal-lewy-body','Lewy body'],
  ['dlb/cingulate-cortex','Cortical Lewy body'],['dlb/cortical-lewy-body','Cortical Lewy body'],['dlb/cortical-synuclein','Cortical Lewy body'],
  ['dlb/ca2-neurites','Lewy neurite'],['dlb/nigral-lewy-body','Lewy body'],['dlb/amyloid-plaques','diffuse plaque'],
  ['mpgn/capillary-loops','Double contour'],['crescentic/glomerulus','Cellular crescent'],['crescentic/crescent','Fibrinoid necrosis'],['crescentic/red-cell-casts','Red cell cast'],
  ...['subcapsular-scars','scar','sclerosed-glomerulus'].map(id=>['nephrosclerosis/'+id,'Globally sclerosed glomerulus']),
  ['nephrosclerosis/ischemic-glomerulus','Wrinkled basement membrane'],['nephrosclerosis/afferent-arteriole','Hyalinosis of the arteriole'],['nephrosclerosis/arcuate-artery','thickened intima'],
  ...['flea-bitten','hemorrhage'].map(id=>['malignant-hypertension/'+id,'Red cell cast']),...['onion-skin','onion-skin-silver'].map(id=>['malignant-hypertension/'+id,'onion-skin intima']),
  ['malignant-hypertension/arcuate-artery','mucoid intima'],['malignant-hypertension/afferent-arteriole','Fibrinoid necrosis'],['malignant-hypertension/glomerulus','Fibrin thrombus'],
  ['malignant-hypertension/ischemic-glomerulus','Wrinkled basement membrane'],['malignant-hypertension/capillary-wall','Subendothelial widening'],
  ...['boxcar-nuclei','wide-fibers'].map(id=>['hypertensive-heart/'+id,'Enlarged cardiomyocyte nucleus']),['hypertensive-heart/interstitial-fibrosis','Interstitial fibrosis'],
  ['hypertensive-brain/deep-hemorrhage','red cells'],['hypertensive-brain/clot-edge','compressed, swollen tissue'],['hypertensive-brain/hyaline-arteriole','Hyaline arteriolosclerosis'],
  ['hypertensive-brain/lacune','cavity'],['hypertensive-brain/lacune-wall','glial scar'],
  ...['meningeal-arteries','split-wall','congo-red','birefringence'].map(id=>['caa/'+id,'thickened, split wall']),
  ['caa/early-amyloid','amyloid in the wall'],['caa/cortical-arteriole','cortical arteriole'],['caa/old-bleed','cortical arteriole'],['caa/capillary-amyloid','· capillary'],
  ['acute-infarct/territory','pale cortex'],['acute-infarct/carotid-thrombus','platelets and fibrin'],['acute-infarct/ruptured-cap','platelets and fibrin'],['acute-infarct/embolus','red cells'],
  ['acute-infarct/narrow-sulcus','pale cortex'],['acute-infarct/cortex','pale cortex'],['acute-infarct/sharp-edge','pale cortex'],['acute-infarct/red-neurons','Eosinophilic neuron'],['acute-infarct/neutrophils','Neutrophil'],['acute-infarct/white-matter','swollen axon'],
  ['subacute-infarct/macrophages','foamy macrophage'],['subacute-infarct/macrophage-stain','foamy macrophage'],['subacute-infarct/spared-layer','reactive astrocyte'],
  ['subacute-infarct/reactive-astrocytes','reactive astrocyte'],['subacute-infarct/embolus','new capillary'],
  ...['territory','cortex','spared-layer'].map(id=>['old-infarct/'+id,'cavity']),['old-infarct/glial-scar','glial scar'],['old-infarct/last-macrophages','hemosiderin in a macrophage'],['old-infarct/embolus','fibrous tissue'],
  ['global-ischemia/ca1','Eosinophilic neuron'],['global-ischemia/red-neurons','Eosinophilic neuron'],['global-ischemia/ca2-border','Eosinophilic neuron'],['global-ischemia/purkinje-cells','Eosinophilic Purkinje cell'],
  ['bacterial-meningitis/convexity','purulent exudate'],['bacterial-meningitis/frontal-base','purulent exudate'],['bacterial-meningitis/purulent-exudate','purulent exudate'],
  ['bacterial-meningitis/gram-positive-diplococci','Diplococci'],['bacterial-meningitis/perivascular-spread','Neutrophil'],['bacterial-meningitis/vein-thrombosis','red cells'],
  ['global-ischemia/laminar-necrosis','laminar necrosis'],['global-ischemia/cortical-neurons','Eosinophilic neuron'],['global-ischemia/cortex','Eosinophilic neuron'],
  ['Microfollicles','colloid'],['Follicular cells','follicular cells'],
  ['Angioinvasion','tumor thrombus · colloid'],['Tumor thrombus','endothelium over tumor thrombus'],
  ['Cerebellar margin','cerebellar margin'],['Sheets of small blue cells','small blue cells'],
  ['Homer Wright rosette','Homer Wright rosette'],['Mitotic activity','mitotic figure'],
  ['Apoptotic bodies','apoptosis'],['Intact tumor capsule','fibrous capsule'],
  ['Infiltrating cortex','infiltrating edge'],['Geographic necrosis','geographic necrosis'],
  ['Pseudopalisading','pseudopalisading cells'],['Microvascular proliferation','glomeruloid microvascular proliferation'],
  ['Pleomorphism and mitosis','mitotic figure'],['Osteoclast-like giant cell','osteoclast-like giant cell'],
  ['gct/metaphyseal-pattern','mononuclear stromal cells'],['gct/giant-cell-distribution','osteoclast-like giant cell'],
  ['gct/stromal-cells','mononuclear stromal cells'],['abc/tumor-and-trabeculae','Fatty marrow'],
  ['abc/thin-cortex','fibrous septum'],['abc/metaphyseal-pattern','blood-filled space'],
  ['abc/giant-cell-distribution','osteoclast-like giant cell'],['abc/stromal-cells','fibrous septum'],
  ['abc/reactive-bone','reactive woven bone'],
  ['pheochromocytoma/adrenal-pheochromocytoma','zellballen'],['pheochromocytoma/compressed-adrenal-cortex','fibrous capsule'],
  ['pheochromocytoma/zellballen','zellballen'],['pheochromocytoma/chromaffin-tumor-cells','chromaffin tumor cell'],
  ['pheochromocytoma/pheochromocytoma-clear-cells','clear cytoplasm'],
  ['cortical-tuber/cortical-tuber','subcortical gliosis'],['cortical-tuber/disordered-cortex','disorganized cortex'],
  ['cortical-tuber/dysmorphic-neuron','dysmorphic neuron'],['cortical-tuber/tuber-giant-cell','giant cell'],
  ['subependymal-nodule/subependymal-nodules','calcification'],['subependymal-nodule/displaced-ependyma','displaced ependyma'],
  ['subependymal-nodule/nodule-calcification','calcification'],['tsc/subependymal-nodules','calcification'],
  ['oligo/frontal-mass','tumor'],['oligo/tumor-cells','tumor cell'],['oligo/branching-capillaries','branching capillary'],['oligo/infiltrating-cortex','tumor cell'],
  ['oligo/calcification','calcification'],['oligo/mucin-pools','mucin'],['oligo/diffuse-edge','tumor cell'],['oligo/mutant-idh1','tumor cell'],['oligo/atrx','tumor cell'],
  ...['astro2','astro3'].flatMap(id=>[[id+'/frontal-mass','tumor'],[id+'/tumor-cells','tumor cell'],[id+'/infiltrating-cortex','infiltrated cortex'],[id+'/gemistocytes','gemistocyte'],
    [id+'/p53-overexpression','tumor cell'],[id+'/proliferation','tumor cell']]),
  ['astro2/microcysts','microcyst'],['astro3/mitosis','mitotic figure'],['gbm/tumor-cells','viable tumor'],
  ['pilocytic/mural-nodule','piloid tumor cell'],['pilocytic/biphasic-pattern','microcyst'],['pilocytic/rosenthal-fibers','Rosenthal fiber'],['pilocytic/hair-like-processes','Rosenthal fiber'],
  ['pilocytic/granular-bodies','eosinophilic granular body'],['pilocytic/multinucleated-cell','multinucleated cell'],['pilocytic/glomeruloid-vessels','glomeruloid microvascular proliferation'],
  ['pilocytic/gliotic-wall','reactive gliosis'],['pilocytic/inhibin','Rosenthal fiber'],['hemangioblastoma/inhibin','stromal cell'],
  ['pxa/meningeal-spread','spindled tumor cell'],['pxa/giant-and-foamy-cells','lipidized (xanthomatous) cell'],['pxa/multinucleated-giant-cell','multinucleated giant cell'],
  ['pxa/nuclear-inclusion','nuclear inclusion'],['pxa/lymphocytes','lymphocyte'],
  ['sega/tumor-base','reactive gliosis'],['sega/giant-cells','ganglion-like cell'],['sega/sega-calcification','calcification'],['sega/ependymal-surface','ependyma'],
  ['aml-renal/right-angiomyolipomas','smooth muscle'],['aml-renal/compressed-tubules','compressed proximal tubule'],
  ['aml-renal/triphasic-tumor','mature fat'],['aml-renal/dysmorphic-vessel','thick vessel wall'],
  ['aml-renal/left-angiomyolipomas','smooth muscle'],['angiofibroma/facial-angiofibromas','fibrous papule'],
  ['angiofibroma/ectatic-vessels','dilated vessel'],['angiofibroma/stellate-fibroblasts','stellate fibroblast'],
  ['angiofibroma/perifollicular-fibrosis','perifollicular fibrosis'],
  ['scd/bowed-tubules','compressed proximal straight tubule'],['scd/entrapped-duct','entrapped collecting duct'],
  ['scd/circulating-blood','blood'],['scd/sickled-cells','sickled erythrocyte'],
  ['scd/target-cell','target cell'],['scd/howell-jolly','Howell–Jolly body'],
  ['scd/erythroblasts','late erythroid precursor'],['scd/autosplenectomy','splenic fibrosis'],
  ['scd/siderotic-nodule','siderotic nodule'],['scd/pigment-stones','black pigment gallstone'],
  ['scd/calculus','black pigment gallstone'],['scd/papillary-necrosis','papillary necrosis'],
  ['scd/ghost-ducts','ghost collecting duct'],['scd/vasa-recta','congested vasa recta'],
  ['scd/renal-medullary-carcinoma','desmoplastic stroma'],['scd/reticular-growth','anastomosing cords'],
  ['scd/rhabdoid-cells','prominent nucleolus'],['scd/ini1-loss','prominent nucleolus'],
  ['Matrix mineralization','mineralized matrix'],['Lace-like osteoid','malignant osteoid'],
  ['Pleomorphic osteoblasts','pleomorphic tumor cell'],['Tripolar mitosis','atypical mitosis'],
  ['Hemorrhage and hemosiderin','hemorrhage'],
  ['Renal pseudocapsule','fibrous pseudocapsule'],
  ['Viable tumor in the vein','tumor thrombus'],
  ['Foam cells','foam cell'],['Fibrous cap','fibrous cap'],
  ['idc/breast-fat-invasion','angular tubule'],['idc/tubules-and-nests','angular tubule'],['idc/dcis','cribriform growth'],
  ...['idc','idc-her2','idc-tnbc'].map(id=>[id+'/atypia-and-mitosis','mitotic figure']),
  ...['breast-fat-invasion','tubules-and-nests','estrogen-receptor','ki-67','nodal-deposit'].map(id=>['idc-her2/'+id,'nest of large cells']),
  ...['dcis','dcis-her2'].map(id=>['idc-her2/'+id,'comedo necrosis']),
  ...['pushing-border','solid-sheets','estrogen-receptor','ki-67','nodal-deposit'].map(id=>['idc-tnbc/'+id,'solid sheet']),
  ['idc-tnbc/circumscribed-mass','geographic necrosis'],['idc-tnbc/internal-control','compressed stroma'],
  ...['ill-defined-mass','single-file','estrogen-receptor','her2-protein','ki-67'].map(id=>['ilc/'+id,'single file']),
  ['ilc/cells-between-adipocytes','cells between adipocytes'],['ilc/small-uniform-cells','intracytoplasmic lumen'],
  ...['targetoid-rings','e-cadherin'].map(id=>['ilc/'+id,'targetoid ring']),['ilc/lcis','Lobular carcinoma in situ'],
  ['ilc/lcis-e-cadherin','residual luminal cells'],...['right-axillary-node','nodal-deposit','nodal-er'].map(id=>['ilc/'+id,'single lobular cells']),
  ['Cholesterol clefts','cholesterol cleft'],['Dystrophic calcification','dystrophic calcification']
]);
// Some views are centred between two lesions, or frame the organ beside one.
// Test the lesion inside the frame.
const probes=new Map([
  // Cells beside the middle of a field of a glioma
  ...['oligo','astro2','astro3'].map(c=>[c+'/frontal-mass',[-36.97,43.03]]),
  ...['tumor-cells','p53-overexpression','proliferation'].flatMap(id=>['astro2','astro3'].map(c=>[c+'/'+id,[-33.99,43.988]])),['oligo/tumor-cells',[-33.972,43.982]],
  ['oligo/branching-capillaries',[-33.29,43.998]],...['infiltrating-cortex','mutant-idh1','atrx'].map(id=>['oligo/'+id,[-34.451,48.599]]),['oligo/mucin-pools',[-37.656,43.028]],
  ['oligo/diffuse-edge',[-24.176,46.173]],['astro2/microcysts',[-36.004,43.302]],['astro2/gemistocytes',[-33.045,41.202]],['astro3/gemistocytes',[-33.045,41.202]],
  ['pilocytic/biphasic-pattern',[-41.12,123.93]],['pilocytic/rosenthal-fibers',[-40.064,125.504]],['pilocytic/hair-like-processes',[-40.064,125.504]],
  ['pxa/giant-and-foamy-cells',[-60.08,89.04]],['pxa/lymphocytes',[-60.958,87.17]],
  ['sega/giant-cells',[10.054,61.01]],['tsc/giant-cells',[10.054,61.01]],['sega/ependymal-surface',[8.586,55.202]],
  ['hca/mass',[-91.5,582]],['ecca/perineural-invasion',[-36.27,641.44]],   // (a sinusoid and a nerve lie at the centers)
  ['men1/men-neck',[20.8,296]],['men2a/men-neck',[-22.4,264.8]],['men2b/men-neck',[-22.4,264.8]],
  ['parathyroid-hyperplasia/parathyroids',[20.8,296]],['mtc/mtc-thyroid',[-22.4,264.8]],
  ['mucosal-neuroma/lip-nodules',[-94.77,175.512]],['men2b/lip-nodules',[-94.77,175.512]],
  // The midline views of the goiter and the orbit center on the trachea and the
  // optic nerve, and those of the lumbar marrow on bone.
  ['graves/diffuse-goiter',[-24.5,279]],['graves/eye-muscles',[-55,124.6]],
  ['aplastic/iliac-marrow',[-124.1,858.1]],
  ['aplastic/lumbar-vertebra',[21.106,682.653]],['aplastic/lumbar-marrow',[21.106,682.653]],
  // The shared iliac view centers on residual marrow in CLL and LPL.
  ['sll/iliac-marrow',[123.7,857.625]],['lpl/iliac-marrow',[123.7,857.96]],
  // The camera follows the shaft. Probe the adjacent psoriatic papilla.
  // The wide field centers between two follicles. Probe the streamer under the miniaturized one.
  ['alopecia/scalp-patch',[-4.565,1.404]],
  // A follicle stands at the center of the perianal field. Probe the sclerosis beside it.
  ['lichen-sclerosus/perianal',[6.4,940.6]],
  ['psoriasis/follicle',[147.26,1259.19]],['psoriasis/dip',[327.622,958.316]],
  ['cppd/knee',[72.3,1264.9]],
  ['endocarditis/attachment',[41.77,455.8]],
  ['sm/flank-skin',[157.04,693.315]],['mastocytoma/follicle-displacement',[157.9,693.09]],
  ['cmtc/multifocal-cmtc',[-22.1,270]],['fap/multifocal-cmtc',[-22.1,270]],
  // The stained field centers on the edge of the adenoma, with normal crypts on one side.
  ['fap/adenoma-beta-catenin',[-133.28,727.3]],
  // These center on the wall beside a tumor, on fat or muscle among its nests,
  // or on the lumen beside carcinoma in situ.
  ['uc-pelvis/uc-wall',[69.832,750.53]],['uc-pelvis/uc-situ',[77.375,739.988]],
  ['uc-pelvis/uc-marker',[77.779,739.496]],['uc-pelvis/uc-fornix',[78.392,741.817]],
  ['uc-ureter/uc-wall',[51.85,796.2]],['uc-ureter/uc-deep',[54.451,801.697]],
  ['uc-ureter/uc-situ',[49.932,808.94]],['uc-ureter/uc-marker',[54.469,801.685]],
  ['uc-bladder/uc-overview',[8.7,876.36]],['uc-bladder/uc-wall',[4.725,870]],
  ['uc-bladder/uc-muscularis-mucosae',[5.396,869.272]],['uc-bladder/uc-muscle',[6.888,868.593]],
  ['uc-bladder/uc-deep',[10.773,865.887]],['uc-bladder/uc-situ',[-3.397,890.811]],['uc-bladder/uc-denuded',[-5.434,890.403]],
  ['uc-urethra/uc-overview',[-39.675,889.5]],['uc-urethra/uc-wall',[-42.025,897.188]],['uc-urethra/uc-deep',[-44.124,888.505]],
  ['uc-urethra/uc-situ',[-41.305,897.169]],['uc-urethra/uc-duct-end',[-37.882,896.218]],
  ['ecd/knees',[105,1180]],['ecd/perirenal-tissue',[112.8,752]],
  ['rdd/neck-nodes',[52.047,203.685]],['rdd/plasma-cells',[52.1525,203.6302]],
  ['rdd/dural-plaque',[-40.1533,18.3]],
  ['histoplasmosis/adrenal-glands',[-67.95,689.25]],
  ['hsv/esophageal-ulcers',[34.55,561.7]],['hsv/ulcer-margin',[34.55,561.7]],
  // The nigra lies to either side of the midline, and the vagal nuclei beside theirs.
  ['parkinson/substantia-nigra',[27.398,26.1295]],['dlb/substantia-nigra',[27.374,26.303]],['parkinson/vagal-nucleus',[18.9759,45.0239]],
  // The six muscle cases share cameras that center on a healthy fiber or on the space between fibers.
  ['polymyositis/muscle-section',[84.6733,71.3642]],['polymyositis/fascicle',[84.6744,71.3583]],['polymyositis/cd8',[84.5135,71.4707]],['polymyositis/mhc1',[84.7843,71.35]],
  ['dermatomyositis/muscle-section',[84.3412,71.2094]],...['fascicle','mxa','mhc1'].map(id=>['dermatomyositis/'+id,[84.3954,71.1721]]),['dermatomyositis/atrophic-fibers',[85.243,71.35]],
  ['dermatomyositis/perivascular-lymphocytes',[84.0483,71.7382]],['dermatomyositis/capillaries',[85.232,71.3932]],['dermatomyositis/punched-out-vacuoles',[82.7592,73.9277]],
  ['dermatomyositis/holster-sign',[170.7889,1060.1639]],
  ['ibm/muscle-section',[84.7423,71.3697]],['ibm/fascicle',[84.7179,71.3638]],['ibm/trichrome',[84.5695,71.4201]],['ibm/p62',[85.7412,71.4922]],
  ['ibm/angular-fibers',[84.7344,71.5628]],['ibm/mhc1',[84.7495,71.3538]],['ibm/cox-sdh',[84.7852,71.6614]],
  ['mitochondrial-myopathy/ragged-fiber-em',[84.5670,71.6464]],['mitochondrial-myopathy/crescent-em',[84.5670,71.6464]],['mitochondrial-myopathy/parking-lot',[84.5672,71.6462]],
  ['ibm/vacuole-em',[84.4446,71.538]],['ibm/tubulofilaments',[84.4446,71.538]],['dermatomyositis/capillary-em',[88.57983,73.22709]],['dermatomyositis/tubuloreticular-inclusion',[88.57983,73.22709]],
  ['mitochondrial-myopathy/muscle-section',[84.7357,71.35]],['mitochondrial-myopathy/fascicle',[84.7337,71.3529]],['mitochondrial-myopathy/trichrome',[84.5579,71.5075]],
  ['dmd/fibrosis',[84.4352,71.5514]],['dmd/necrotic-group',[87.6684,72.1104]],['dmd/dystrophin',[85.0656,71.1425]],['dmd/spectrin',[85.0656,71.1425]],['dmd/revertant-fibers',[85.6116,70.44]],
  ['neurogenic-atrophy/muscle-section',[84.7088,71.2859]],['neurogenic-atrophy/fascicle',[84.7079,71.289]],['neurogenic-atrophy/atrophic-group',[85.1928,71.4231]],
  ['neurogenic-atrophy/nuclear-clumps',[85.7225,69.298]],['neurogenic-atrophy/fiber-type-grouping',[84.6935,71.2877]],['neurogenic-atrophy/bunina-body',[43.557,73.4517]],
  ['neurogenic-atrophy/corticospinal-tracts',[62.4,49.85]],['neurogenic-atrophy/pyramids',[23.9,56.5]],
  ['mpgn/capillary-loops',[-100.4368,752.088]],['crescentic/glomerulus',[-100.4214,752.2142]],['crescentic/crescent',[-100.3725,752.1995]],['crescentic/red-cell-casts',[-100.5401,752.2763]],
  ['nephrosclerosis/sclerosed-glomerulus',[-107.8362,751.3398]],['nephrosclerosis/ischemic-glomerulus',[-109.3983,762.9208]],
  ['hypertensive-heart/wide-fibers',[73.279,485.8727]],['hypertensive-heart/interstitial-fibrosis',[73.5242,485.7725]],
  ['hypertensive-brain/clot-edge',[-21.4564,77.4879]],['hypertensive-brain/lacune-wall',[30.085,78.6583]],
  // The combined condition shows some of the same fields.
  ...Object.entries({'flea-bitten':[-106.6554,757.9474],hemorrhage:[-108.0569,755.8635],'onion-skin':[-101.8055,752.3925],'onion-skin-silver':[-101.8055,752.3925],'arcuate-artery':[-99.545,734.34],
    'afferent-arteriole':[-100.2731,752.1833],glomerulus:[-100.4065,752.2259],'ischemic-glomerulus':[-109.3764,762.9421],'capillary-wall':[-100.4313,752.0979]}).map(([at,xy])=>['malignant-hypertension/'+at,xy]),
  ...[['nephrosclerosis','subcapsular-scars',[-107.8655,757.6915]],['nephrosclerosis','scar',[-107.8655,757.6915]],['nephrosclerosis','afferent-arteriole',[-100.277,752.1702]],
    ['nephrosclerosis','arcuate-artery',[-99.5145,734.3055]],['hypertensive-heart','thick-wall',[64.5,472]],['hypertensive-heart','boxcar-nuclei',[75.7068,499.8842]],
    ['hypertensive-brain','hyaline-arteriole',[34.553,73.178]]].flatMap(([id,at,xy])=>[[id+'/'+at,xy],['hypertension/'+at,xy]]),
  // These center on the lumen of an artery or on the fluid between several.
  ['caa/meningeal-arteries',[42.0383,34.94]],...['split-wall','congo-red','birefringence'].map(id=>['caa/'+id,[42.0383,34.94]]),
  ['caa/early-amyloid',[41.761,35.595]],['caa/capillary-amyloid',[50.6148,40.8662]],['caa/cortical-arteriole',[53.45,42.038]],['caa/old-bleed',[54.3684,45.8678]],
  // One cell of the kind named, close to the middle of the field.
  ['acute-infarct/red-neurons',[63.0862,76.6279]],['acute-infarct/neutrophils',[57.8407,57.1547]],['acute-infarct/white-matter',[40.8598,71.9756]],
  ['subacute-infarct/macrophages',[62.6509,76.0176]],['subacute-infarct/macrophage-stain',[62.6509,76.0176]],['subacute-infarct/spared-layer',[63.8979,75.9847]],
  ['subacute-infarct/reactive-astrocytes',[39.9158,71.9653]],['subacute-infarct/embolus',[45.3211,78.4975]],['old-infarct/last-macrophages',[40.7157,72.2896]],
  ['global-ischemia/ca1',[29.5275,102.2433]],['global-ischemia/red-neurons',[29.5275,102.2433]],['global-ischemia/ca2-border',[29.959,99.0117]],['global-ischemia/cortex',[62.4102,76.0601]],['global-ischemia/border-zone',[-31.1225,22.0607]],['global-ischemia/purkinje-cells',[44.209,123.3955]],
  ['bacterial-meningitis/convexity',[-40,20.5]],['bacterial-meningitis/sulcus',[-17.003,22.003]],['bacterial-meningitis/gram-positive-diplococci',[-60.1427,95.0841]],
  ['bacterial-meningitis/intact-pia',[-45.62,25.95]],['bacterial-meningitis/perivascular-spread',[-45.0139,25.7702]],
  ['dlb/hippocampus',[29.7403,98.7981]],['dlb/ca2-neurites',[29.7403,98.7981]],['dlb/amyloid-plaques',[48.007,96.2271]],
  ['hsv/ulcer-base',[33.928,561.0935]],['hsv/temporal-lobe',[27,107.6]],
  // The breast carcinomas share cameras, which center on stroma, fat or a duct in some of them.
  ['idc/breast-fat-invasion',[-96.9,416.796]],['idc/tubules-and-nests',[-97.7528,407.462]],['idc/e-cadherin',[-94.5698,408.6804]],['idc/nodal-deposit',[-150.0095,396.3092]],
  ...['estrogen-receptor','progesterone-receptor','ki-67'].map(id=>['idc/'+id,[-97.6741,407.4057]]),
  ['idc-her2/breast-fat-invasion',[-96.7768,416.4902]],['lfs/breast-fat-invasion',[-96.7768,416.4902]],
  ...['tubules-and-nests','estrogen-receptor','ki-67'].map(id=>['idc-her2/'+id,[-97.6485,407.4116]]),['lfs/tubules-and-nests',[-97.6485,407.4116]],
  ['idc-her2/nodal-deposit',[-149.9251,396.3589]],
  ['idc-tnbc/pushing-border',[-96.9,416.5517]],['idc-tnbc/geographic-necrosis',[-97.35,409.1]],['idc-tnbc/internal-control',[-100.3714,416.731]],
  ['ilc/cells-between-adipocytes',[-96.8979,416.9639]],
  ['ilc/small-uniform-cells',[-98.2786,407.7033]],['ilc/her2-protein',[-98.2819,407.7147]],
  ['ilc/single-file',[-97.6616,407.4256]],...['estrogen-receptor','ki-67'].map(id=>['ilc/'+id,[-97.6618,407.4263]]),
  ...['targetoid-rings','e-cadherin'].map(id=>['ilc/'+id,[-94.4592,408.671]]),
  ['ilc/lcis',[-97.9359,399.4837]],['ilc/lcis-e-cadherin',[-97.9074,399.4954]]
]);
// Some findings appear on one stain alone. Look for them there.
const stainOnly=new Set(['dlb/hippocampus','dlb/ca2-neurites','mcd/loops-em','mcd/capillary-wall','mcd/mesangium-em',
  'lupus/subendothelial-deposits','lupus/tubuloreticular-inclusion','amyloid/amyloid-fibrils','myeloma-al/amyloid-fibrils',
  ...['ragged-fiber-em','crescent-em','parking-lot'].map(id=>'mitochondrial-myopathy/'+id),'ibm/vacuole-em','ibm/tubulofilaments','dermatomyositis/capillary-em','dermatomyositis/tubuloreticular-inclusion']);
const N=24;
let fields=0,tiles=0;
for(const c of selected){
  assert(c.name&&c.type&&c.system&&c.stops.length,c.id);
  const peer=focused&&selected.length>1&&selected[(selected.indexOf(c)+1)%selected.length];
  for(const st of c.stops){
    assert(st.t&&st.s&&st.w>0&&Number.isFinite(st.x+st.y)&&[0,1,2].includes(st.pl),st.t);
    // A label that points away from the middle still lies within the view.
    if(st.at)assert(st.site&&2000*Math.abs(st.at[0]-st.x)<0.9*st.w&&2000*Math.abs(st.at[1]-st.y)<0.9*(st.h||st.w*0.56),st.t+' label');
    if(c.sex!==undefined){
      assert.equal(st.sex,c.sex,st.t);
      // The same worker may switch anatomy while the user inspects
      // another organ. Neither the primary nor its deposits may persist.
      E.setPlane(st.pl);E.setSex(1-c.sex);
      for(const px of [0.25,4,32]){
        const x=st.x*1000,y=st.y*1000;
        E.setPathology('');const normal=E.identify(x,y,px);
        E.setPathology(c.id);assert.deepEqual(E.identify(x,y,px),normal,st.t)
      }
    }
    // Also compare a shared primary when the syndrome takes only
    // selected fields from a case with distant metastases.
    const member=c.members&&cases.find(v=>!v.members&&v.stops.includes(st))?.id;
    if(c.members&&!member)assert(markers[c.id],st.t);
    for(const sex of st.sex===undefined?[0,1]:[st.sex]){
      E.setSex(sex);E.setPlane(st.pl);fields++;
      E.setStain(stainOnly.has(c.id+'/'+st.id)?st.stain:'');
      // The bilateral overview is centred on the mediastinum. Test
      // the right base inside that frame, then both bases below.
      const chest=st.id==='distribution'&&(c.id==='uip'||c.id==='nsip');
      const tuft=c===amyloid&&st.id==='renal-comparison';
      // The three sarcomas share a camera. Only MFS is superficial.
      const thigh=st.id==='thigh-overview',superficial=c.id==='mfs';
      const probe=probes.get(c.id+'/'+st.id);
      const x=probe?probe[0]*1000:thigh?(superficial?164500:145000):chest?-77000:tuft?-100377:st.x*1000,
        y=probe?probe[1]*1000:thigh?(superficial?1070000:1080000):chest?539000:tuft?752145:st.y*1000,tag=c.id+' / '+st.t+' / '+sex;
      const target=adjacent.get(c.id+'/'+st.id);
      if(target){
        E.setPathology(c.id);
        const q=E.identify(x,y,0.25);
        assert.equal(q.organ+' / '+q.part,target,tag)
      }
      // These comparison stops show uninvolved tissue.
      // Confirm normal tissue throughout each field at the finer scales.
      const spared=c.id==='uc'&&st.id==='terminal-ileum'||
        c.id==='crohn'&&(st.id==='interval'||st.id==='rectum')||
        c.compareGroup==='colon-cancer'&&st.id==='free-serosa'||
        c.id==='earlycolon'&&st.id==='mesocolic-attachment'||
        c.id==='abc'&&st.id==='tumor-and-trabeculae'||
        c.id==='parkinson'&&st.id==='cingulate-cortex'||
        c.id==='neurogenic-atrophy'&&st.id==='oculomotor-nucleus'||
        c.id==='psn'&&st.id==='edge'||
        // Minimal change disease earns its name on every light microscopic stain.
        c.id==='mcd'&&st.stain!=='em';
      // A field for the electron microscope is read at its own scale.
      const marker=!target&&markers[member||c.id],near=st.stain==='em'&&stainOnly.has(c.id+'/'+st.id)?st.w/900:0.25;
      if(marker)for(const id of [c.id,'']){
        E.setPathology(id);
        const q=E.identify(x,y,near);
        assert.equal(marker.test(q.organ+' '+q.part),!!id&&!spared,tag+' '+q.organ+' / '+q.part)
      }
      const expectedPart=findings.get((member||c.id)+'/'+st.id)??findings.get(st.t);
      if(expectedPart){
        E.setPathology(c.id);
        assert.ok(E.identify(x,y,near).part.endsWith(expectedPart),tag+' expected '+expectedPart)
      }
      const render=(px,id)=>{
        E.setPathology(id);
        const rgba=new Uint8ClampedArray(4*N*N);
        E.renderTile(x-px*N/2,y-px*N/2,px,N,rgba);tiles++;
        return rgba
      };
      // Probe a broad enough patch to catch tiny foci with a normal centre.
      let different=false;
      for(const px of [0.25,0.5,1,2,4,8,16,32,64,128,250]){
        const tissue=render(px,c.id);
        for(let i=0;i<N;i++){
          const j=i*7%N,q=E.identify(x+(i+0.5-N/2)*px,y+(j+0.5-N/2)*px,px);
          assert(q.organ&&(q.part||q.organ==='Glass'),tag);
          const k=4*(j*N+i);
          assert.equal(tissue[k+3],255);
          q.rgb.forEach((v,ch)=>assert(Math.abs(v-tissue[k+ch])<0.51,tag+' at '+px+' µm/px'))
        }
        // A shared cast can have amyloid in the adjacent glomerulus.
        // At high power the cast itself must still match the isolated case.
        const mixed=c===combined&&['fractured-cast','cast-reaction','collecting-duct','amyloid-fibrils'].includes(st.id);
        // A wide field in MEN2A can include both thyroid and parathyroid disease.
        // The MEN2 adrenal lacks the VHL clear areas. Compare it across MEN2 cases.
        const men2=c.id==='men2a'||c.id==='men2b',adrenal=men2&&member==='pheochromocytoma',
          neck=c.id==='men2a'&&(member==='mtc'||member==='parathyroid-hyperplasia');
        if(adrenal)assert.deepEqual(tissue,render(px,c.id==='men2a'?'men2b':'men2a'),tag+' differs in MEN2');
        else if(member&&(!mixed||px<=2)&&(!neck||px<=32))assert.deepEqual(tissue,render(px,member),tag+' differs alone');
        const normal=render(px,'');
        if(spared&&(px<=32||c.id==='psn'))assert.deepEqual(tissue,normal,tag+' should be spared');
        if(!different){
          different=normal.some((v,i)=>v!==tissue[i]);
          if(different){
            assert.deepEqual(render(px,c.id),tissue,tag+' changed on reactivation');
            assert.deepEqual(render(px,''),normal,tag+' changed on reset')
          }
        }
      }
      if(!spared)assert(different,tag+' has no tissue change')
      // The next case can share a field. Check that returning from it
      // restores this finding and its own normal reference exactly.
      if(peer||c.normalCase){
        const at=id=>{E.setPathology(id);return E.identify(x,y,0.25)};
        const normal=at(c.normalCase||''),finding=at(c.id);
        if(peer)at(peer.id);
        assert.deepEqual(at(c.id),finding,tag+' after case switch');
        assert.deepEqual(at(c.normalCase||''),normal,tag+' after normal switch')
      }
    }
  }
}
// Keep both stages in register from the overview to the free surface.
if(selected.some(c=>c.id==='earlycolon'||c.id==='colon')){
  const stages=cases.filter(c=>c.compareGroup==='colon-cancer');
  assert.deepEqual(stages.map(c=>c.id),['earlycolon','colon']);
  for(const c of stages)assert.equal(c.stops[0].id,'transverse-colon-primary');
  for(const id of ['transverse-colon-primary','wall-depth','mesocolic-attachment','free-serosa']){
    const views=stages.map(c=>{const {x,y,w,h,pl}=c.stops.find(s=>s.id===id);return [x,y,w,h,pl]});
    assert.deepEqual(views[0],views[1],id)
  }
}
// Register the two distal femur cases down to the edge of a blood space.
// The cyst thins the cortex but leaves its outer shell and muscle intact.
if(selected.some(c=>c.id==='abc'||c.id==='gct')){
  const pair=['gct','abc'].map(id=>cases.find(c=>c.id===id));
  assert.equal(pair[0].compareWith,pair[1].id);
  for(const id of ['right-distal-femur','tumor-and-trabeculae','metaphyseal-pattern','giant-cell-distribution','stromal-cells']){
    const views=pair.map(c=>{const {x,y,w,h,pl}=c.stops.find(s=>s.id===id);return [x,y,w,h,pl]});
    assert.deepEqual(views[0],views[1],id)
  }
  E.setPlane(0);
  for(const sex of [0,1]){
    E.setSex(sex);E.setPathology('');
    const at=(x,y)=>E.identify(x,y,0.25),
      outside=()=>[at(-74000,1203000),at(-73000,1203000),at(-81000,1263200),at(-81000,1264100),at(83000,1244000)],
      control=outside();
    assert.equal(control[0].part,'Cortical bone');
    assert.equal(control[1].part,'Skeletal muscle');
    assert.equal(at(-74500,1203000).part,'Cortical bone');
    E.setPathology('abc');
    assert.deepEqual(outside(),control);
    assert.match(at(-84183,1227840).part,/blood-filled space/);
    // Traverse the projecting cell from the blood to its septal attachment.
    // Three nuclear profiles cross the same pink cytoplasm in this section.
    const parts=[];
    let blue=false,nuclei=0;
    for(let x=-84656;x<=-84600;x++){
      const {part,rgb:[r,,b]}=at(x,1228834);
      if(parts.at(-1)!==part)parts.push(part);
      if(!blue&&b>r+16&&part.endsWith('giant cell'))nuclei++;
      blue=b>r+16
    }
    assert.deepEqual(parts,['blood-filled space','osteoclast-like giant cell','fibrous septum'].map(s=>'Aneurysmal bone cyst · '+s));
    assert(nuclei>=3,'giant cell at the blood lake');
    E.setPathology('gct');
    assert.match(at(-84183,1227840).part,/mononuclear stromal cells/)
  }
  // At low power both pale and densely packed lakes used to lose their
  // texture abruptly. Check local contrast and mean light in the same
  // 192 µm square as individual red cells give way to small clumps.
  E.setPathology('abc');
  for(const [x,y] of [[-88400,1208850],[-85300,1227900]]){
    let fine;
    for(const px of [1,2,4,8,16]){
      const n=192/px,rgba=new Uint8ClampedArray(n*n*4);
      E.renderTile(x-96,y-96,px,n,rgba);
      let green=0,contrast=0;
      for(let i=0;i<n*n;i++){
        green+=rgba[4*i+1];
        if(i%n)contrast+=Math.abs(rgba[4*i+1]-rgba[4*i-3])
      }
      const mean=green/(n*n);
      if(px===1)fine=mean;
      assert(Math.abs(mean-fine)<6,'ABC blood tone at '+px+' µm/px');
      assert(contrast/(n*(n-1))>2.5,'ABC blood texture at '+px+' µm/px')
    }
  }
}
if(selected.some(c=>c.id==='scd')){
  E.setPlane(0);
  for(const sex of [0,1]){
    E.setSex(sex);
    const at=(x,y)=>E.identify(x,y,0.25),
      spared=()=>[at(125000,617400),at(125000,617750),at(-80000,666000),at(-43269,646749),
        at(-74280,751360),at(-81721.7,751462.9),at(76300,739460),
        at(-103000,754000),at(-85000,754000),at(-73000,751500)],
      marrow=()=>{
        let bone=0,erythroid=0;
        for(let x=-500;x<2500;x+=51)for(let y=197000;y<200000;y+=47){
          const q=at(x,y).part;
          if(q==='Trabecular bone')bone++;
          if(/erythroid precursor/i.test(q))erythroid++
        }
        return {bone,erythroid}
      };
    E.setPathology('');
    const control=spared(),before=marrow();
    assert.equal(at(-76699,751201.8).part,'Collecting duct');
    assert.equal(at(-77119.9,751353.3).part,'Vasa recta');
    assert.equal(at(127500,595000).organ,'Spleen · white pulp');
    assert.equal(at(-90386,754708).part,'Thick ascending limb');
    assert.equal(at(-87115,754000).part,'Vasa recta');
    assert.equal(at(-95766,759518).part,'Thick ascending limb');
    for(const x of [-95600,-90386,-89800,-86600])assert.equal(E.identify(x,754000,64).part,'Renal medulla');
    E.setPathology('scd');
    // Preserve the hilum, biliary tract, opposite papilla, cortex,
    // pelvis and medulla between the tumor and the papillary infarct.
    assert.deepEqual(spared(),control);
    assert.equal(at(127500,595000).organ,'Mesentery');
    // The tubules shift between tongues of tumor and along the lower border.
    assert.match(at(-87920,754000).part,/carcinoma/);
    for(const x of [-87115,-87128])assert.match(at(x,754000).part,/compressed collecting duct/);
    assert.match(at(-95766,759518).part,/compressed collecting duct/);
    assert.match(at(-96884,752967).part,/entrapped vasa recta/);
    assert.match(at(-86600,754000).part,/carcinoma/);
    assert.match(at(-95600,755300).part,/tumor necrosis/);
    assert.match(at(-90386,754703).part,/rhabdoid cell/);
    assert.match(at(-90382,754730).part,/microcystic space/);
    assert.match(at(-90386,754738).part,/neutrophil/);
    assert(at(-90386,754708).rgb[1]+60<at(-90386,754703).rgb[1]);
    // INI1 loss is interpretable only with positive internal controls.
    // Sample the lobes and intervening cytoplasm of one neutrophil,
    // then compare the negative tumor with intact tubules on Normal.
    const brown=({rgb:[r,g,b]})=>r-g>14&&r-b>30&&b<130,
      field=()=>[at(-90382,754696),at(-90386,754708),at(-90383,754740),
        at(-90386,754738),at(-90492,754738),at(-90489,754738)],
      he=field();
    assert.match(he[0].part,/tumor nucleus/);
    assert.match(he[2].part,/neutrophil/);
    assert.match(he[4].part,/desmoplastic stroma/);
    E.setStain('ini1');
    const ihc=field();
    assert.match(at(-96767,752862).part,/entrapped collecting duct/);
    assert(brown(at(-96767,752862)),'retained tubular INI1 in the scar');
    assert.deepEqual(ihc.map(q=>q.part),he.map(q=>q.part));
    assert.deepEqual(ihc.map(brown),[false,false,true,false,true,false]);
    for(const q of ihc.slice(0,2))assert(q.rgb[2]>q.rgb[0]+35);
    for(const q of [at(-90386,754703),at(-90382,754730),at(-95600,755300),at(-76699,751201.8)])
      assert(!brown(q),q.part);
    E.setPathology('');
    assert(brown(at(-90387,754704))&&brown(at(-90386,754738)));
    E.setPathology('scd');
    assert.deepEqual(field(),ihc);
    E.setStain();
    assert.deepEqual(field(),he);
    assert.match(at(128200,633800).part,/hemosiderin/);
    assert.match(at(128380,633800).part,/sclerosed arteriole/);
    assert.match(at(128440,633800).part,/dystrophic calcification/);
    const after=marrow();
    assert(after.bone>0&&after.bone===before.bone);
    assert(before.erythroid>0&&after.erythroid>2*before.erythroid);
    // Check actual stain, including the pale annulus around a red
    // centre and a much smaller blue inclusion in its neighbour.
    const green=x=>at(x,548097).rgb[1],body=at(-15136.8,548095.2).rgb;
    assert(green(-15140.6)>Math.max(green(-15139.1),green(-15142.1))+45);
    assert(body[2]>body[0]+20&&body[0]<80);
    assert.match(at(-15135.8,548095.2).part,/erythrocyte/);
    // Two tapered ends, with a concavity on the inside of the bend.
    const sickle=(x,y)=>at(-14975.3+x,548080.8+y).part.endsWith('sickled erythrocyte');
    assert(sickle(-1.5,5)&&sickle(0,0)&&sickle(5,-1));
    assert(!sickle(1.5,2));
    E.setPathology('');
    assert.deepEqual(marrow(),before)
  }
}
// The small catalogue that tests the check runner has no comparisons.
const grouped=!focused||cases.some(c=>c.compareGroup);
// Keep shared cameras aligned, even when the tours have different
// lengths or different public names for the paired findings.
for(const [group,expected,fields] of !grouped?[]:[
  ['knee-arthritis',['oa','ra'],['medial-compartment','bearing-surfaces']],
  ['cervical-squamous',['cin1','cin3','cervixscc'],['anterior-lip','maturation','surface','margin','interface','p16','hpv-rna']],
  ['thigh-sarcomas',['mfs','lgfms','wdlps'],['thigh-overview']],
  ['dermatitis',['psoriasis','eczema'],['plaque','rete']],
  ['crystal-arthritis',['gout','cppd'],['knee','crystal-shape','birefringence']],
  ['bone-density',['osteoporosis','osteopetrosis'],['proximal-femur','superior-cortex','trabecular-bridge','lamellae','lumbar-vertebra','vertebral-marrow']],
  ['mitral',['endocarditis','pfe'],['mitral-valve','attachment','mass-detail']],
  ['nodes',['fl','mcl','sll','nmzl','lpl','reactive'],['supraclavicular-node','follicle-comparison']],
  ['hodgkin',['chl','nlphl'],['supraclavicular-node','follicle-comparison','mixed-infiltrate','reed-sternberg-cell']],
  ['neurodegeneration',['alzheimers','dlb','parkinson','caa'],[]],
  ['brain-ischemia',['acute-infarct','subacute-infarct','old-infarct','global-ischemia'],['cortex']]
]){
  const pair=cases.filter(c=>c.compareGroup===group);
  assert.deepEqual(pair.map(c=>c.id),expected);
  function sameCamera(id,group=pair){
    const positions=group.map(c=>{const {x,y,w,h,pl}=c.stops.find(s=>(s.compareId||s.id)===id);return [x,y,w,h,pl]});
    for(const position of positions.slice(1))assert.deepEqual(position,positions[0],id)
  }
  if(group==='mitral')assert.deepEqual(pair.map(c=>c.stains),[['gram'],undefined]);
  else if(group==='thigh-sarcomas')assert.deepEqual(pair.map(c=>c.stains),[['muc4'],['muc4'],['mdm2','cdk4','mdm2-fish','muc4']]);
  else if(group==='nodes'){
    const shared=['cd20','cd3','cd5','cd23','cyclind1','cd10','bcl2','ki67','pax5'];
    assert.deepEqual(pair.map(c=>c.compareLabel),['FL','MCL','CLL/SLL','NMZL','LPL','Reactive']);
    for(const c of pair){
      const extra=c.id==='lpl'?['cd138','kappa','lambda']:c.id==='fl'||c.id==='reactive'?['cd30','cd15']:[];
      assert.deepEqual(new Set(c.stains),new Set([...shared,...extra]),c.id+' stain panel')
    }
    sameCamera('iliac-marrow',pair.filter(c=>['fl','sll','lpl'].includes(c.id)));
    sameCamera('architecture',pair.filter(c=>['mcl','sll','nmzl','lpl'].includes(c.id)));
    sameCamera('small-cells',pair.filter(c=>['mcl','sll','nmzl'].includes(c.id)))
  }
  else if(group==='neurodegeneration'){
    assert.deepEqual(pair.map(c=>c.stains),[['abeta','ptau'],['asyn','abeta'],['asyn'],['congo','polarized','abeta']]);
    for(const id of ['hippocampus','plaques'])sameCamera(id,pair.slice(0,2));
    for(const id of ['cingulate-cortex','substantia-nigra','neuronal-loss'])sameCamera(id,pair.slice(1,3))
  }
  else if(group==='brain-ischemia'){
    assert.deepEqual(pair.map(c=>c.stains),[undefined,['cd163'],undefined,undefined]);
    for(const id of ['territory','embolus'])sameCamera(id,pair.slice(0,3));
    sameCamera('spared-layer',pair.slice(1,3))
  }
  else for(const c of pair.slice(1))assert.deepEqual(c.stains,pair[0].stains);
  for(const id of fields)sameCamera(id)
}
// Pairs chosen for one diagnostic question. Fields that exist in only one of
// the two keep their own names, and the viewer then holds the exact position.
for(const [id,other,labels,fields] of !grouped?[]:[
  ['ptc','graves',['PTC','Graves'],['right-thyroid-lobe','fibrovascular-cores','papillary-nuclei']],
  ['fvptc','ftc',['FVPTC','FTC'],['left-thyroid-lobe','microfollicles','follicular-cells','intact-capsule','capsular-invasion','angioinvasion']],
  ['aplastic','aml',['Aplastic','AML'],['vertebral-marrow','circulating-blasts']],
  ['naegleria','bacterial-meningitis',['Naegleria','Bacterial'],['frontal-base','purulent-exudate']]
]){
  const pair=[id,other].map(id=>cases.find(c=>c.id===id)),key=s=>s.compareId||s.id;
  assert.equal(pair[0].compareWith,other);
  assert.deepEqual(pair.map(c=>c.compareLabel),labels);
  const shared=pair[0].stops.map(key).filter(k=>pair[1].stops.some(s=>key(s)===k));
  assert.deepEqual(new Set(shared),new Set(fields),id+' and '+other+' shared fields');
  for(const name of fields){
    const views=pair.map(c=>{const {x,y,w,h,pl}=c.stops.find(s=>key(s)===name);return [x,y,w,h,pl]});
    assert.deepEqual(views[0],views[1],name)
  }
}
// The sites of one disease share the findings and their field widths, so that
// the reader compares walls at one magnification. Each has its own place.
// Findings of one site alone can stand among them.
if(grouped){
  for(const [group,expected,labels,sex,stains,shared,own] of [
    ['urothelial',['uc-pelvis','uc-ureter','uc-bladder','uc-urethra'],['Pelvis','Ureter','Bladder','Urethra'],1,['gata3','ck7','ck20','p53'],
      ['uc-overview','uc-wall','uc-papillary','uc-cells','uc-lamina','uc-muscle','uc-deep','uc-situ','uc-mimic','uc-marker'],['uc-situ','uc-marker']],
    ['desmoid',['desmoid','desmoid-mesentery'],['Abdominal wall','Mesentery'],0,['beta-catenin'],
      ['desmoid-overview','fascicles','spindle-cells','gaping-vessels','infiltrating-edge','trapped-muscle','nuclear-beta-catenin'],[]]
  ]){
    const sites=cases.filter(c=>c.compareSite&&c.compareGroup===group);
    assert.deepEqual(sites.map(c=>c.id),expected);
    assert.deepEqual(sites.map(c=>c.compareLabel),labels);
    for(const c of sites){
      assert.equal(c.sex,sex);
      assert.deepEqual(c.stains,stains);
      assert.deepEqual(c.stops.map(s=>s.id).filter(id=>shared.includes(id)),shared,c.id)
    }
    // (own: findings with a field width of their own at each site)
    for(const id of shared.filter(id=>!own.includes(id))){
      const views=sites.map(c=>c.stops.find(s=>s.id===id));
      assert.equal(new Set(views.map(s=>s.w)).size,1,id+' width');
      assert.equal(new Set(views.map(s=>s.pl+':'+s.x+':'+s.y)).size,sites.length,id+' places')
    }
  }
  assert.deepEqual(new Set(cases.filter(c=>c.compareSite).map(c=>c.compareGroup)),new Set(['urothelial','desmoid']))
}
// Only tryptase is shared. The CD25 example is confined to systemic disease.
if(grouped){
  const skin=cases.filter(c=>c.compareGroup==='mastocytosis');
  assert.deepEqual(skin.map(c=>c.id),['sm','mastocytoma']);
  assert.deepEqual(skin.map(c=>c.stains),[['tryptase','cd25'],['tryptase']]);
  for(const id of ['flank-skin','pigmented-macule','dermal-mast-cells','dermal-tryptase']){
    const views=skin.map(c=>{const {x,y,w,h,pl}=c.stops.find(s=>s.id===id);return [x,y,w,h,pl]});
    assert.deepEqual(views[0],views[1],id)
  }
}
if(focused){
  console.log('Selected pathology passed for '+selected.length+' cases, '+fields+' fields, '+tiles+' H&E tiles and '+stainChecks+' stain checks');
  return
}
// Switch directly between independent cases in a single engine. Compare
// with normal at the same points, including the breast and axillary node
// after the other anatomy has been drawn.
const independent=['tonguescc','larynxscc','skinscc','ka','hgsc','mfs','lgfms','tb','giardia','hpylori','histoplasmosis','naegleria','hsv','pca','pdac','chl','nlphl','osteo','fl','gbm','med','lung','ftc','gct','idc','rcc','athero'];
for(const id of independent)for(const st of cases.find(c=>c.id===id).stops){
  if(st.id==='thigh-overview')continue; // either mass can extend across the center
  E.setPlane(st.pl);E.setSex(st.sex||0);
  const point=[st.x*1000,st.y*1000,0.5];
  E.setPathology('');const normal=E.identify(...point);
  E.setPathology(id);const lesion=E.identify(...point);
  for(const other of independent)if(other!==id){
    E.setPathology(other);
    const q=E.identify(...point);
    // The three lymphomas affect the same node. Check the newly selected
    // case and make sure the old label is gone.
    if(['chl','nlphl','fl'].includes(id)&&['chl','nlphl','fl'].includes(other)&&
       lesion.organ==='Level VB · Left supraclavicular node'){
      assert.equal(q.organ,lesion.organ);
      assert.notDeepEqual(q,normal,other+' missing from shared node');
      assert(!markers[id].test(q.part),id+' persisted in '+other)
    }else assert.deepEqual(q,normal,other+' leaked into '+st.t)
  }
  E.setPathology(id);assert.deepEqual(E.identify(...point),lesion,st.t+' on reactivation')
}
// A row of duodenal nuclei used to change phase partway across the
// epithelial thickness. Adjacent subpixel probes caught eight steps
// of over 80 red levels in this field, even within a single tubule.
E.setPlane(0);E.setSex(1);E.setPathology('fap');
for(const x of [-49790,-49760,-49700,-49670,-49610,-49530]){
  let prev;
  for(let y=704978;y<=705003;y+=1/32){
    const p=E.identify(x,y,0.25);
    if(prev&&prev.part===p.part)assert(Math.abs(prev.rgb[0]-p.rgb[0])<80,'torn duodenal row at '+x+', '+y);
    prev=p
  }
}
// In the stromal field, broad sheets should run across several cells
// without a capillary in between. Retain a richer vascular field too.
E.setPathology('vhl');
function stromalRows(x,y){
  let rows=0,red=0;
  for(let j=-96;j<96;j+=2){
    let run=0;
    for(let i=-96;i<96;i+=2){
      const {part}=E.identify(x+i,y+j,1);
      run=/ · (stromal cell|lipid vacuole)$/.test(part)?run+1:0;
      if(run===45)rows++;
      if(part.endsWith(' · red blood cell'))red++
    }
  }
  return {rows,red}
}
const sheet=stromalRows(-41130,124700);
assert(sheet.rows>30&&sheet.red>50&&stromalRows(-42003,124997).red>500);
// In the same two lower-lobe fields UIP destroys alveoli, whereas
// fibrotic NSIP widens the walls of a still-recognizable network.
function lungField(id,x,y,step){
  E.setPathology(id);
  const parts=new Map();
  for(let j=-48;j<48;j++)for(let i=-48;i<48;i++){
    const {part}=E.identify(x+i*step,y+j*step,1);
    parts.set(part,(parts.get(part)||0)+1)
  }
  return label=>parts.get(label)||0
}
for(const [x,y] of [[-131000,515000],[129700,539000]]){
  const u=lungField('uip',x,y,250),n=lungField('nsip',x,y,250);
  assert(u('Alveoli')>900&&u('UIP · honeycomb space')>850&&u('UIP · dense fibrosis')>1000);
  assert(n('Alveoli')>4500&&n('NSIP · fibrotic septum')>1000&&n('NSIP · interstitial lymphocyte')>70);
  assert.equal(n('UIP · honeycomb space'),0)
}
// A deeper focus without moving the residual air space or its lining.
E.setPathology('uip');
for(const [y,label] of [[537868,'residual air space'],[537873,'reactive type II pneumocytes'],
  [538003,'fibroblastic focus'],[538030,'dense fibrosis']])
  assert.equal(E.identify(-90739,y,0.25).part,'UIP · '+label);
const bud=lungField('uip',-90739,537919,5),wall=lungField('uip',-128300,511673,2);
for(const label of ['myofibroblast','reactive type II pneumocytes','fibroblastic focus','dense fibrosis'])
  assert(bud('UIP · '+label)>90,label);
for(const label of ['bronchiolar metaplasia','cilia','alveolar macrophage','lymphocyte','luminal mucus'])
  assert(wall('UIP · '+label)>100,label);
// The apices and the narrow spared NSIP rim retain the actual normal
// tissue. Neither case may replace a native bronchiole or artery.
for(const [x,y,step,ids,airway] of [
  [-107000,344000,10,['uip','nsip']],[-137500,520000,10,['nsip']],[-118000,513000,172,['uip','nsip'],true]
]){
  let tested=0;
  for(let i=-24;i<24;i++)for(let j=-24;j<24;j++){
    const pt=[x+step*i,y+step*j,1];
    E.setPathology('');const p=E.identify(...pt);
    if(airway&&!/Bronchiole|Pulmonary artery/.test(p.organ))continue;
    for(const id of ids){E.setPathology(id);assert.deepEqual(E.identify(...pt),p,id+' at '+pt)}
    tested++
  }
  assert(tested>100)
}
// The prostate glands abut the fascicle under a single sheath. A
// transect through a compressed gland still crosses a narrow lumen.
E.setPlane(0);E.setSex(1);E.setPathology('pca');
for(const [x,suffix] of [[12970,'nerve fascicle'],[12979,'perineural invasion'],
  [12988,'acinar lumen'],[12998,'perineural invasion'],[13012,'Perineurium']])
  assert(E.identify(x,908689,0.25).part.endsWith(suffix),'perineural profile at '+x);
// The left face of this pancreatic lumen angles sharply toward the right.
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology('pdac');
  const span=y=>{
    const lumen=[];
    for(let x=-21645;x<=-21535;x+=2)
      if(/luminal mucin|gland lumen/.test(E.identify(x,y,1).part))lumen.push(x);
    return [lumen[0],lumen.at(-1)]
  };
  const [a,b]=span(696524),[c,d]=span(696562);
  assert(c-a>20&&Math.abs(d-b)<9,'pancreatic gland taper')
}
// Metastases add bone around existing trabeculae. Both preserve the
// host cores, but the rib shows more sclerosis and smaller glands.
E.setPlane(0);E.setSex(1);
let iliacBone;
for(const [cx,cy,w,pattern] of [[115800,867800,3200,'cribriform growth'],[145500,514000,2800,'small acinus']]){
  const region=id=>{
    E.setPathology(id);
    const parts=[];
    for(let i=-22;i<=22;i++)for(let j=-22;j<=22;j++)
      parts.push(E.identify(cx+i*w/44,cy+j*w/44,1).part);
    return parts
  };
  const normal=region(''),lesion=region('pca');
  const count=part=>lesion.filter(p=>p==='Metastatic prostatic adenocarcinoma · '+part).length;
  assert(normal.filter(p=>p==='Trabecular bone').length>300);
  normal.forEach((p,i)=>{if(p==='Trabecular bone')assert.equal(lesion[i],p)});
  assert(count(pattern)>20&&count('osteoblastic rimming')>20&&count('osteoid seam')>30,pattern);
  const woven=count('reactive woven bone');
  assert(woven>300,'reactive bone');
  if(pattern==='cribriform growth')iliacBone=woven;
  else assert(woven>iliacBone,'more sclerosis in the rib')
}
assert.equal(E.identify(142000,514000,1).part,'Cortical bone');
for(const sex of [0,1]){
  E.setSex(sex);
  // Measure the open common bile duct above, through and below the mass.
  const lumen=(id,y)=>{
    E.setPathology(id);
    let width=0;
    for(let x=-38000;x< -26000;x+=100){
      const q=E.identify(x,y,1);
      if(q.organ.startsWith('Common bile duct')&&(q.part==='Lumen'||q.part==='Bile'))width+=100
    }
    return width
  };
  const upstream=lumen('',691000);
  assert(upstream>3000&&lumen('pdac',691000)>2*upstream,'proximal dilatation');
  assert(lumen('',699000)>3000&&lumen('pdac',699000)===0,'bile duct obstruction');
  assert(lumen('',703000)>3000&&lumen('pdac',703000)===lumen('',703000),'patent distal duct');
  E.setPathology('pdac');
  const duct=E.identify(-29000,708100,1);
  assert.equal(duct.organ,'Pancreatic duct');assert.equal(duct.part,'Lumen');
  assert(E.identify(-21452,696524,1).part.endsWith('malignant gland'));
  // Rare Hodgkin cells sit in a mixed inflammatory infiltrate.
  E.setPathology('chl');
  const parts=new Map();
  for(let x=64630;x<64970;x+=6)for(let y=286690;y<287030;y+=6){
    const part=E.identify(x,y,0.25).part;
    parts.set(part,1+(parts.get(part)||0))
  }
  for(const cell of ['Eosinophil','Histiocyte','Plasma cell','Hodgkin lymphoma · Reed–Sternberg cell'])
    assert(parts.get(cell)>10&&parts.get('Small lymphocyte')>3*parts.get(cell),cell)
}
// Neoplastic follicles extend deep into the node. Compare the same
// field in the normal medulla. In the marrow, lymphoma grows along
// intact bone without replacing the entire intertrabecular space.
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  E.setPathology('fl');
  const at=(x,y)=>E.identify(x,y,8).part;
  let follicles=0,between=0;
  for(let y=203100;y<204900;y+=42)for(let x=51300;x<53000;x+=42){
    const part=at(x,y);
    if(part.endsWith('neoplastic follicle'))follicles++;
    if(part.endsWith('interfollicular lymphocytes'))between++
  }
  assert(follicles>760&&between>180,'crowded deep follicles');
  for(const id of ['fl','']){
    E.setPathology(id);
    assert.equal(at(123700,858050),'Trabecular bone');
    assert.equal(at(123700,857960).includes('paratrabecular'),!!id);
    assert.equal(at(123700,857860),'Haematopoietic marrow')
  }
  assert.match(at(52170,204000),/^Medullary /)
}
// The dark rim of a necrotic focus must contain more intact nuclei than
// its centre. Sample the actual stain on each side in the same field.
E.setPlane(0);E.setPathology('gbm');
for(const sex of [0,1]){
  E.setSex(sex);
  let rim=0,core=0,dense=0,debris=0,red=0;
  for(let j=-48;j<=48;j++)for(let i=-48;i<=48;i++){
    const {part,rgb}=E.identify(-26810+3*i,46660+3*j,0.5);
    if(part.endsWith('pseudopalisading cells')){rim++;if(rgb[0]<136)dense++}
    if(part.endsWith('geographic necrosis')){core++;if(rgb[0]<136)debris++}
    const vessel=E.identify(-26321+i,46595+j,0.5);
    if(vessel.part.endsWith('microvascular proliferation')&&vessel.rgb[0]>190&&vessel.rgb[2]<135)red++
  }
  assert(rim>700&&core>700&&dense/rim>0.19+debris/core,'glioblastoma pseudopalisading');
  assert(red>75,'red cells within the vascular tuft')
}
// Trace a continuous path through the callosal white matter between both
// foci. The callosal sulcus, ventricles and septum must remain unchanged.
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  const path=[[-27,50],[-22,54],[-18,56.5],[-14,58.5],[0,58.2],[14,58.5],[18,56.5],[22,54],[24.9,51]],
    spared=[[0,55.5],[-10,56],[10,56],[-12,61.4],[12,61.4],[0,60.4],[0,60.1],[-14.1,49.6],[18.4,48.2]];
  for(const px of [0.5,4,16,64]){
    E.setPathology('');
    const normal=spared.map(([x,y])=>E.identify(x*1000,y*1000,px));
    E.setPathology('gbm');
    for(let k=1;k<path.length;k++)for(let j=0;j<=40;j++){
      const [a,b]=path[k-1],[c,d]=path[k],x=a+(c-a)*j/40,y=b+(d-b)*j/40;
      const q=E.identify(x*1000,y*1000,px);
      assert.match(q.part,/^Glioblastoma/,'interrupted callosal spread at '+x+', '+y);
      if(Math.abs(x)<=14)assert.equal(q.organ,'Corpus callosum')
    }
    spared.forEach(([x,y],i)=>assert.deepEqual(E.identify(x*1000,y*1000,px),normal[i]));
  }
}

// Zooming in used to introduce all the glioma nuclei in one step. A mean stain check missed it. In one viable 320 µm field,
// each view from farther off should look like the next closer one with its pixels averaged: the same tone, as much contrast,
// and the nuclei at the same sites.
{
  E.setSex(0);E.setPlane(0);E.setPathology('gbm');
  const spread=d=>{const mean=d.reduce((v,r)=>v+r,0)/d.length;return {mean,sd:Math.sqrt(d.reduce((v,r)=>v+(r-mean)**2,0)/d.length)}};
  function patch(px){
    const n=320/px,rgb=new Uint8ClampedArray(4*n*n);
    E.renderTile(-24465,46340,px,n,rgb);
    return Array.from({length:n*n},(_,i)=>rgb[4*i])
  }
  const halved=d=>{const m=Math.sqrt(d.length),n=m/2;return Array.from({length:n*n},(_,i)=>{const k=2*(Math.floor(i/n)*m+i%n);return (d[k]+d[k+1]+d[k+m]+d[k+m+1])/4})};
  const high=patch(4);let close=high;
  for(const px of [8,16]){
    close=halved(close);
    const view=patch(px),a=spread(view),b=spread(close);
    assert(a.sd>0.85*b.sd&&a.sd<1.25*b.sd,'glioma texture at '+px+' µm/px '+a.sd.toFixed(1)+', close view '+b.sd.toFixed(1));
    assert(Math.abs(a.mean-b.mean)<4,'glioma tone at '+px+' µm/px');
    const shared=view.reduce((v,r,i)=>v+(r-a.mean)*(close[i]-b.mean),0)/view.length/a.sd/b.sd;
    assert(shared>0.85,'nuclei shift during zoom at '+px+' µm/px')
  }
}

// Verify narrowing of the fourth ventricle and preservation of native
// granule cells at the opposite margin. Coordinates in micrometres.
E.setPlane(1);
for(const sex of [0,1]){
  E.setSex(sex);
  const medAt=(x,y,p=0.25)=>E.identify(x,y,p).part;
  E.setPathology('med');
  for(const p of [0.25,1,4,16,64]){
    assert.equal(medAt(26565,121550,p),'Fourth ventricle');
    assert.equal(medAt(27580,121550,p),'Medulloblastoma · small blue cells');
    assert.equal(medAt(52820,123550,p),'Medulloblastoma · cerebellar margin');
    // The surviving fold curves from the molecular into the granular
    // layer within the right half of the 1.59 mm margin field.
    assert.equal(medAt(53320,123550,p),'Molecular layer');
    assert.equal(medAt(53460,123550,p),'Granular layer')
  }
  for(const p of [0.25,0.5,1,2]){
    assert.equal(medAt(42050,126070,p),'Medulloblastoma · Homer Wright rosette');
    assert.equal(medAt(41979,126091,p),'Medulloblastoma · capillary');
    assert.equal(medAt(41907,126294,p),'Medulloblastoma · mitotic figure');
    assert.equal(medAt(41944,126296,p),'Medulloblastoma · mitotic figure');
    assert.equal(medAt(41896,126078,p),'Medulloblastoma · apoptosis')
  }
  // Sample outward from the neuropil core into its palisade of nuclei.
  let dark=0;
  for(let i=0;i<32;i++){
    const theta=i*Math.PI/16;
    for(let r=10;r<=17;r++){
      if(E.identify(42050+r*Math.cos(theta),126070+r*Math.sin(theta),0.25).rgb[0]<130){dark++;break}
    }
  }
  assert(dark>=22);
  assert(E.identify(42050,126070,0.25).rgb[0]>202);
  E.setPathology('');
  assert.equal(medAt(27580,121550),'Fourth ventricle');
  assert.equal(medAt(52820,123550),'Molecular layer');
  assert.equal(medAt(42050,126070),'White matter')
}

// Lepidic cells mantle the original septum. Invasive glands and papillae
// have different topologies when traced across a single profile.
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  const intact=[[-114102,346984],[-118533,349070],[-118293,349070],[-118405,348620],
    [-118280,348620],[-118260,348620],[-125381,351500],[-125398,351500]];
  for(const px of [0.25,1,4,16]){
    const sample=()=>intact.slice(px>10?1:0).map(([x,y])=>E.identify(x,y,px));
    E.setPathology('');const normal=sample();
    E.setPathology('lung');assert.deepEqual(sample(),normal)
  }
  const trace=(x,y,dx,dy,n)=>{
    const parts=[];
    for(let i=0;i<n;i++){
      const part=E.identify(x+i*dx,y+i*dy,0.25).part.replace('Lung adenocarcinoma · ','');
      if(part!==parts[parts.length-1])parts.push(part)
    }
    return parts.join('/')
  };
  assert.match(trace(-114102,346965,0,1,47),/Alveoli\/lepidic growth\/.*Alveolar septum\/.*lepidic growth\/Alveoli/);
  assert.match(trace(-112260,350444,2,0,320),/desmoplasia\/acinar growth\/gland lumen\/acinar growth\/desmoplasia/);
  assert.match(trace(-115710,351061,2,0,90),/papillary space\/papillary growth\/fibrovascular core\/papillary growth\/papillary space/)
}
E.setPathology('');

// Follicular thyroid carcinoma. Verify the unbroken tongues through
// the nodule capsule and into a vein, with fibrin and endothelium on
// the plug. The two deposits must actually replace trabecular bone.
E.setPlane(0);E.setPathology('ftc');
assert(E.identify(15200,270314,512).rgb.every(Number.isFinite));
for(const sex of [0,1]){
  E.setSex(sex);
  const controls=[[-24500,279000],[13000,262600],[-124000,849000],[116000,911000]],
    sample=([x,y])=>E.identify(x,y,0.5);
  E.setPathology('');
  const normal=controls.map(sample);
  E.setPathology('ftc');
  assert.deepEqual(controls.map(sample),normal);
  for(const px of [0.25,1,4,16]){
    const part=(x,y)=>E.identify(x,y,px).part;
    assert(part(21965.5,270012).endsWith(' · colloid'));
    assert(part(21988,270011.5).endsWith(' · follicular cells'));
    assert(part(28940,267000).endsWith('fibrous capsule'));
    for(let x=28100;x<=30950;x+=8){
      const p=part(x,269977);
      assert(p.startsWith('Follicular thyroid carcinoma')&&!/fibrous capsule|compressed stroma/.test(p));
      if(x>=29200)assert(p.includes('capsular invasion'))
    }
    assert(part(14968,270100).endsWith('capsular vein wall'));
    assert(part(15007,270100).endsWith('capsular vein lumen'));
    assert(part(15230,270053).endsWith('tumor thrombus · colloid'));
    for(let x=15230;x<=15750;x+=5)assert(!/capsule|vein wall|vein lumen/.test(part(x,270100)));
    assert(part(15206,270290).endsWith('endothelium over tumor thrombus'));
    assert(part(15200,270314).endsWith(' · fibrin'))
  }
  for(const [x,y,site] of [[-124000,858000,'Ilium'],[116000,924000,'Femoral neck']]){
    const field=()=>{
      const out=[];
      for(let i=-20;i<=20;i++)for(let j=-20;j<=20;j++)out.push(E.identify(x+i*100,y+j*100,1));
      return out
    };
    E.setPathology('');const before=field();
    assert(before.filter(q=>q.part==='Trabecular bone').length>70);
    E.setPathology('ftc');const after=field();
    assert(after.every(q=>q.organ===site&&q.part.startsWith('Metastatic follicular thyroid carcinoma')));
    assert(after.filter(q=>q.part.endsWith(' · colloid')&&q.rgb[1]<180).length>45);
    assert(after.filter(q=>q.part.endsWith(' · follicular cells')&&q.rgb[0]<150).length>60);
    E.setPathology('');assert.deepEqual(field(),before);
    E.setPathology('ftc');assert.deepEqual(field(),after)
  }
}
E.setPathology('');

// Follow the left osteosarcoma continuously from the marrow through
// the former cortex into muscle. Spare the opposite leg and the joint.
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const at=(x,y)=>E.identify(x,y,0.25),
    outside=()=>[at(-129000,1198000),at(118000,1263200),at(118000,1264700)],normal=outside();
  assert.equal(at(129000,1198000).part,'Cortical bone');
  assert.equal(at(134000,1198000).organ,'Vastus lateralis');
  E.setPathology('osteo');
  assert.deepEqual(outside(),normal);
  for(let x=118000;x<=135000;x+=200)assert.match(at(x,1198000).part,/^Osteosarcoma/);
  const pink=at(110163,1207978).rgb,mineral=at(110921,1206930).rgb;
  assert(pink[0]>pink[2]+40&&mineral[0]<mineral[2]&&mineral[0]<pink[0]-60);
  // Three groups of dark chromosomes around a pale center.
  assert(at(110192,1207984).rgb[0]>160);
  for(const [dx,dy] of [[0,-5],[-4,3],[4,3]]){
    let dark=0;
    for(let u=-1;u<=1;u+=0.5)for(let v=-1;v<=1;v+=0.5)
      if(at(110192+dx+u,1207984+dy+v).rgb[0]<85)dark++;
    assert(dark>=5,'tripolar figure at '+dx+','+dy)
  }
}

// Giant cell tumor occupies one distal femur. Preserve the articular
// surface. Separate blue nuclear profiles share a single pink cytoplasm.
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  const at=(x,y)=>E.identify(x,y,0.25);
  E.setPathology('');
  const outside=()=>[at(-81000,1263200),at(-81000,1264100),at(83000,1244000)],control=outside();
  assert.equal(control[0].part,'Subchondral bone');
  assert.equal(control[1].part,'Articular cartilage');
  E.setPathology('gct');
  assert.deepEqual(outside(),control);
  let runs=0,pink=0;
  for(const y of [1243979,1243985,1243991]){
    let blue=false;
    for(let x=-82994;x<=-82956;x++){
      const {part,rgb:[r,g,b]}=at(x,y);
      assert.equal(part,'Giant cell tumor · osteoclast-like giant cell');
      if(b>r+16&&!blue)runs++;
      blue=b>r+16;
      if(r>g+65)pink++
    }
  }
  assert(runs>=7&&pink>35,'multiple nuclei in shared cytoplasm');
  const pigment=at(-83507,1243555);
  assert(pigment.part.endsWith('hemosiderin')&&pigment.rgb[0]>pigment.rgb[2]+75);
}

// Compare the breast and ipsilateral node on the female slide. Check
// for whole ducts with retained myoepithelium beside the invasive tumor.
E.setSex(0);E.setPlane(0);E.setPathology('');
const opposite=E.identify(151000,398400,0.5);
assert.equal(opposite.organ,'Axillary lymph node');
assert.equal(E.identify(-151000,398400,0.5).organ,opposite.organ);
for(const [id,ducts] of [
  ['idc',['myoepithelial layer','cribriform lumen','cribriform growth']],
  ['idc-her2',['myoepithelial layer','solid growth','comedo necrosis','calcification']],
  ['idc-tnbc',[]],['ilc',[]]
]){
  E.setPathology(id);E.setPlane(0);
  assert.deepEqual(E.identify(151000,398400,0.5),opposite,id+' in the opposite node');
  assert.match(E.identify(-151000,398400,0.5).part,/Metastatic breast carcinoma/,id);
  E.setPlane(1);
  const ductParts=new Set();
  for(let x=-98900;x<=-97000;x+=2)for(let y=398600;y<=400300;y+=21)
    ductParts.add(E.identify(x,y,0.5).part);
  for(const feature of ducts)
    assert(ductParts.has('Ductal carcinoma in situ · '+feature),id+' '+feature);
  if(!ducts.length)assert(![...ductParts].some(p=>/Ductal carcinoma in situ/.test(p)),id)
}

// Test the whole course of the renal tumor thrombus in both anatomies.
E.setPathology('');
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  const at=(x,y)=>E.identify(1000*x,1000*y,4);
  const native=at(36,746.6);
  assert.equal(native.organ,'Renal vein');assert.equal(native.part,'Blood');
  E.setPathology('rcc');
  // Follow the centre of the mass through the hilum, round the bend
  // and into the native left renal vein. No intervening wall or clot.
  const route=[[70,713],[65,721.5],[63.5,727],[62,732],[61.1,736.5],
    [60,740.8],[57.4,744.1],[53,744.9],[46.7,745.6],[40,746.3],[30.8,746.6],[28.6,746.6]];
  for(let i=1;i<route.length;i++){
    const [x,y]=route[i-1],[a,b]=route[i],n=Math.ceil(Math.hypot(a-x,b-y)*25);
    for(let j=0;j<=n;j++){
      const v=y+(b-y)*j/n,r=at(x+(a-x)*j/n,v);
      assert.match(r.part,/Clear cell/);assert.equal(r.organ,v>726?'Renal vein':'Kidney')
    }
  }
  // One intraluminal tumour with residual blood on both sides in
  // cross-sections of the tributary, its bend and the main vein.
  for(const [x,y,u,v] of [[61,735,1,0],[60,739,1,0],[58,742,0.8,0.6],[53,745,0,1],[36,746.6,0,1]]){
    for(let sign of [-1,1]){
      let wall=false,blood=false;
      for(let j=0;j<300;j++){
        const d=sign*j/40,r=at(x+u*d,y+v*d);
        assert.equal(r.organ,'Renal vein');
        if(/Clear cell/.test(r.part))assert(!blood);
        else if(r.part==='Blood')blood=true;
        else if(r.part==='Tunica media'){wall=true;break}
      }
      assert(blood&&wall,'Expected patent rim and intact vein wall at '+x+','+y)
    }
  }
  assert.equal(at(27,746.6).part,'Blood');
  E.setPathology(null);assert.deepEqual(at(36,746.6),native)
}
// A cross-section through the right coronary artery must show one
// narrowed, eccentric channel of blood. The early circumflex lesion
// barely narrows its lumen. The media outside both stays in place.
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,advanced] of [[-34660,446560,true],[69300,441000,false]]){
    const chord=id=>{
      E.setPathology(id);
      const lumen=[],media=[];
      for(let u=-1620;u<=1620;u+=12){
        const q=E.identify(x+u,y,14);
        if(q.part==='Blood')lumen.push(u);
        if(q.part==='Tunica media')media.push(u)
      }
      return {lumen,media}
    };
    const normal=chord(''),plaque=chord('athero'),a=plaque.lumen;
    const ratio=a.length/normal.lumen.length;
    assert.deepEqual(plaque.media,normal.media);
    assert.equal(a.at(-1)-a[0],12*(a.length-1),'interrupted coronary lumen');
    if(advanced)assert(ratio>0.23&&ratio<0.5&&a[0]+a.at(-1)>640,'eccentric coronary stenosis');
    else assert(ratio>0.83&&ratio<0.99,'circumflex fatty streak');
  }
}
// The two adenomas have their own case, independent of both stages
// of carcinoma and the unrelated juvenile-type polyps.
for(const id of ['adenoma','earlycolon','colon','polyp'])for(const st of cases.find(c=>c.id===id).stops){
  E.setPlane(st.pl);
  const point=[st.x*1000,st.y*1000,0.5];
  E.setPathology('');const normal=E.identify(...point);
  for(const other of id==='adenoma'?['earlycolon','colon','polyp','cowden']:['adenoma']){
    E.setPathology(other);
    assert.deepEqual(E.identify(...point),normal,other+' leaked into '+st.t)
  }
}
// Compare viable tissue across the entire deposits, including the
// amount of pale open space in the stain. Do not count central necrosis.
E.setPlane(0);E.setPathology('colon');
for(const sex of [0,1]){
  E.setSex(sex);
  function liverDeposit(x,y,width){
    let viable=0,solid=0,open=0,fused=0;
    for(let i=-40;i<40;i++)for(let j=-40;j<40;j++){
      const {part,rgb}=E.identify(x+i*width/80,y+j*width/80,1);
      if(!part.startsWith('Metastatic adenocarcinoma')||part.endsWith('central necrosis'))continue;
      viable++;
      if(part.endsWith('poorly differentiated nest'))solid++;
      if(part.endsWith('cribriform growth'))fused++;
      if(rgb[1]>233)open++
    }
    assert(viable>3000&&fused>0.05*viable,'viable rim with fused glands');
    return {solid:solid/viable,open:open/viable}
  }
  const large=liverDeposit(-93000,578000,14000),small=liverDeposit(-118000,637000,12000);
  assert(small.solid>large.solid+0.12&&large.open>small.open+0.04,'liver differentiation')
}
// Follow both sides of the pedunculated adenoma from normal stalk
// crypts into dysplasia. Crypt pitch is 78 µm, and the section may pass
// beside the mouth of one crypt but never of two in a row, which would leave
// 223 µm. Near the neck the crypts lean. A frozen wall projection
// produced long, unbroken stain bands at the join instead of crypts.
E.setPathology('adenoma'); E.setPlane(0);
for(const sex of [0,1])for(const px of [0.5,3.11]){
  E.setSex(sex);
  for(const offset of [-690,-630,630,690]){
    let gap=0,widest=0,head=false;
    for(let x=121600;x<=122600;x+=2){
      const v=x-119880,y=745250-0.081*v-81*Math.sin(v/530)+offset,
        {part,rgb}=E.identify(x,y,px);
      if(part.endsWith('stalk mucosa')){
        assert(!head,'stalk mucosa reappeared in the head at '+x);
        gap=rgb[1]>230?0:gap+2;
        widest=Math.max(widest,gap)
      }else{
        assert(/^Tubular adenoma · (dysplastic gland|gland lumen|lamina propria)$/.test(part),'gap at stalk join '+x+' '+part);
        head=true
      }
    }
    assert(head&&widest>0&&widest<210,'crypt gap '+widest+' µm on stalk at offset '+offset)
  }
}
// Sample the field of polyps beyond the tour, on both walls in each
// segment. The standalone pair must leave these sites unaffected.
E.setPlane(0);
for(const sx of [0,1])for(const [x,y] of [
  [-130994,729716],[-134238,766703],[-114415,788224],[-115325,749837],
  [117107,710420],[120618,772704],[132769,784630],[133812,720511],
  [105803,844678],[106584,860584],[129804,824547]
]){
  E.setSex(sx);E.setPathology('fap');
  assert.match(E.identify(x,y,1).part,/^Tubular adenoma/);
  E.setPathology('');const normal=E.identify(x,y,1);
  E.setPathology('adenoma');assert.deepEqual(E.identify(x,y,1),normal)
}
// The pigment should retain its mean stain as individual granules fade.
// Sample just the altered epithelium, excluding the choroid and retina
// on either side, whose cells resolve at different magnifications.
E.setPlane(1);E.setPathology('fap');
let stain;
for(const px of [0.5,1,2,3,4,8]){
  const sum=[0,0,0];let n=0;
  for(let x=-72770;x<-72470;x+=2)for(let y=106995;y<107080;y+=2){
    const q=E.identify(x,y,px);
    if(!q.part.startsWith('Pigmented fundus lesion'))continue;
    q.rgb.forEach((v,i)=>sum[i]+=v);n++
  }
  assert(n>2500);
  const mean=sum.map(v=>v/n);
  if(stain)mean.forEach((v,i)=>assert(Math.abs(v-stain[i])<4,'pigment at '+px));
  stain=mean
}
// Related cases may share a primary site without sharing the spread.
const colonDeposits=['middle-colic-nodes','second-middle-colic-node','liver-metastasis','second-liver-metastasis','brain-metastasis'];
for(const [id,other,excluded] of [
  ['lfs','idc-her2',['right-axillary-node','nodal-deposit']],
  ['gorlin','med',['fourth-ventricular-extension','homer-wright-rosette']],
  ['earlycolon','colon',colonDeposits],['fap','colon',colonDeposits],
  ['vhl','rcc',['renal-vein-thrombus','viable-tumor-in-vein']],
  ['vhl','pdac',['biliary-obstruction','angulated-glands']]
])for(const sx of [0,1])for(const key of excluded){
  if(other==='idc-her2'&&sx===1)continue;
  const {x,y,pl}=cases.find(c=>c.id===other).stops.find(s=>s.id===key);
  E.setSex(sx);E.setPlane(pl);
  const at=c=>{E.setPathology(c);return E.identify(x*1000,y*1000,1)};
  const normal=at('');
  assert.notDeepEqual(at(other),normal,key);
  assert.deepEqual(at(id),normal,key+' leaked into '+id)
}
for(const syndrome of cases.filter(c=>c.members))for(const id of syndrome.members){
  const fields=cases.find(c=>c.id===id).stops;
  // Both plasma cell disorders involve marrow. Use a lytic lesion for isolation.
  const {x,y,pl}=id==='myeloma'?fields.find(s=>s.id==='osteoclast'):fields[0];E.setPlane(pl);
  E.setPathology('');const q=E.identify(x*1000,y*1000,1);
  for(const other of syndrome.members)if(other!==id){
    E.setPathology(other);assert.deepEqual(E.identify(x*1000,y*1000,1),q,other+' leaked into '+id)}
}
// At high power the space between injured cells should have the pink
// background of the basal row, without a pale rectangle around each cell.
E.setPathology('lupus');
for(const [pl,body,nucleus,vacuole,corners] of [
  [1,[-98980.7,120892.3],[-98981.3,120892.3],[-98985.1,120899],[[-98981.7,120889.5],[-98981.7,120896.5]]],
  [0,[271034,696025],[271033,696023],[271009,695987],[[271033,696019],[271039,696032]]]
]){
  E.setPlane(pl);
  for(const sex of [0,1])for(const px of [0.075,0.125,0.25,0.5]){
    E.setSex(sex);
    const at=(p,part)=>{
      const q=E.identify(...p,px);
      assert.equal(q.part,part,p+' at '+px+' µm/px');
      return q.rgb
    };
    const [red,green]=at(body,'Apoptotic keratinocyte');
    assert.ok(red-green>120&&at(nucleus,'Apoptotic keratinocyte')[0]<140,'pink body and dense nucleus');
    assert.ok(at(vacuole,'Basal vacuolar change')[1]>210,'clear vacuole');
    for(const p of corners){
      const g=at(p,'Stratum basale')[1];
      assert.ok(g>100&&g<180,'basal cytoplasm at '+p)
    }
  }
}
// Compare the regional node with the distant deposits. Require true
// subcapsular involvement with preserved capsule and a spared opposite
// node. At both distant sites the margin must end in the expected host.
for(const sex of [0,1]){
  E.setPlane(0);E.setSex(sex);
  function sample(id,x,y,px=0.25){
    E.setPathology(id);
    return E.identify(x*1000,y*1000,px)
  }
  for(const [x,y] of [[-150.8,394.942],[-153,400],[151,398],[-106.3,489.8],[-45.9,44.5]])
    assert.deepEqual(sample('mel',x,y),sample('',x,y));
  assert.equal(sample('mel',-150.8,394.942).part,'Capsule');
  assert.equal(sample('',-150.8,394.998,4).part,'Subcapsular sinus');
  assert.match(sample('mel',-150.8,394.998,4).part,/melanoma/i);
  for(const [x,y,organ] of [[-150.9,397.02,'Axillary lymph node'],[-106.3,493.5,'Right lung'],[-48.7,44.5,'Cerebrum']]){
    assert.equal(sample('',x,y).organ,organ);
    for(const px of [0.25,2,8,16,64]){
      const q=sample('mel',x,y,px);
      assert.equal(q.organ,organ);assert.match(q.part,/melanoma/i)
    }
  }
  assert.equal(sample('mel',-48.7,44.5).part,'Melanoma · hemorrhage');
  assert.equal(sample('mel',-150.8,395.09).part,'Melanoma · melanin');
}
// Both the breast primary and melanoma drain into the same node.
// Switch directly between them, as in a long-lived worker.
E.setSex(0);
const nodeAt=id=>{
  E.setPathology(id);
  return E.identify(-150034,396250,0.25)
};
const deposit=nodeAt('mel');
assert.match(deposit.part,/melanoma/i);
assert.match(nodeAt('idc').part,/Metastatic breast carcinoma/);
assert.deepEqual(nodeAt('mel'),deposit);
// Preserving the cell centre as pigment fades prevents a transient
// dark band between resolved nuclei and the far tone.
let previous;
for(const px of [2,4,6,8,10,16]){
  let red=0;
  for(let j=0;j<64;j++)for(let i=0;i<64;i++)
    red+=E.identify(-150884+i*2.625,395006+j*2.625,px).rgb[0]/4096;
  if(previous)assert(Math.abs(red-previous)<4,'nodal melanin tone at '+px);
  previous=red
}
// Cross the same lung septum in a cellular stretch and a bare one.
// Compare with the benign kidney cysts, where only the lining changes.
{
  E.setPlane(0);
  const lumen='cyst lumen',wall='fibrous septum',lining='respiratory lining',
    primitive='primitive subepithelial cells',hob='hobnail cell',flat='flattened lining';
  function cross(x,y,end,expected){
    const layers=[];
    for(;y<end;y++){
      const {part,rgb:[r,g]}=E.identify(x,y,0.25),name=part.split(' · ').pop();
      if(name==='cilia')continue;
      if(layers.at(-1)?.name!==name)layers.push({name,width:0,dark:0,pink:0});
      const layer=layers.at(-1);
      layer.width++;
      if(r<110)layer.dark++;
      if(r-g>80)layer.pink++
    }
    assert.deepEqual(layers.map(q=>q.name),expected,'cyst wall at x = '+x);
    return layers
  }
  for(const sex of [0,1]){
    E.setSex(sex);E.setPathology('dicer1');
    const band=cross(-127699,531500,531880,[lumen,lining,primitive,wall,primitive,lining,lumen]);
    assert(band[2].dark>=4&&band[4].dark>=4,'primitive nuclei beneath both surfaces');
    cross(-127399,531500,531880,[lumen,lining,wall,lining,lumen]);
    const muscle=cross(-129534,531450,531540,[wall,primitive,'rhabdomyoblast',primitive,lining,lumen]);
    assert(muscle[2].dark&&muscle[2].pink,'rhabdomyoblast nucleus and eosinophilic cytoplasm');
    const low=cross(88298,779550,779910,[lumen,flat,wall,flat,lumen]);
    const raised=cross(88367,779550,779910,[lumen,hob,wall,hob,lumen]);
    assert(raised[1].dark&&raised[1].width>1.5*low[1].width,'hobnail projecting into cyst');
    // Preserve the adjacent alveolar wall and the glomerulus abutting
    // the renal capsule. Check isolation at each lesion's cellular focus.
    for(const [id,other,x,y,u,v,label] of [
      ['ppb','cystic-nephroma',-129534,531484,-136465,525885,'Alveolar septum'],
      ['cystic-nephroma','ppb',88367,779634,88450,789280,'Glomerular capillary']
    ]){
      E.setPathology('');
      const normal=E.identify(x,y,0.25),adjacent=E.identify(u,v,0.25);
      assert.equal(adjacent.part,label);
      E.setPathology(other);assert.deepEqual(E.identify(x,y,0.25),normal);
      E.setPathology(id);assert.deepEqual(E.identify(u,v,0.25),adjacent);
      const lesion=E.identify(x,y,0.25);assert.notDeepEqual(lesion,normal);
      E.setPathology('dicer1');assert.deepEqual(E.identify(x,y,0.25),lesion);
      assert.deepEqual(E.identify(u,v,0.25),adjacent)
    }
  }
}
console.log('Pathology passed for '+cases.length+' selections, '+fields+' fields and '+tiles+' tiles');
