// Test the viewer against the real worker and the synchronous fallback.
// The engine itself is exercised across all cases by tools/pathology.js.
const {browser,ROOT,stops}=require('./lib.js'),assert=require('node:assert/strict');
(async()=>{
  const b=await browser();
  try{
    const errors=[],pg=await b.newPage({viewport:{width:980,height:700},reducedMotion:'reduce'});
    const url='http://localhost/index.html';
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.route('**/*',r=>r.request().url()===url?r.fulfill({path:ROOT+'/index.html'}):r.abort());
    await pg.addInitScript(()=>Object.defineProperty(navigator,'hardwareConcurrency',{value:3}));
    const load=async()=>{await pg.goto(url,{timeout:120000});await pg.waitForFunction(()=>!!window.histo)};
    const wait=async id=>{
      // A click changes the selected case immediately. Wait until the next
      // draw computes the missing tiles for that case, even on cache hits.
      await pg.evaluate(()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(()=>resolve()))));
      await pg.waitForFunction(id=>histo.pathology()===id&&!histo.flying()&&!histo.pending()&&histo.tiles(),id,{timeout:120000})
    };
    const buttons=pg.locator('#stops button'),search=pg.locator('#search');
    const visit=async q=>{await pg.click('#searchToggle');await search.fill(q);await search.press('Enter')};
    const allCases=async minHeight=>{
      const back=pg.getByRole('button',{name:'All cases',exact:true});
      const {width,height}=await back.boundingBox();
      assert.ok(width>=80&&height>=minHeight,'All cases target');
      assert.ok(await back.evaluate(el=>el.scrollWidth<=el.clientWidth),'All cases fits');
      await back.click();await pg.locator('#caseList').waitFor();
      assert.equal(await pg.evaluate(()=>histo.pathology()),'');
      assert.ok(await back.isHidden())
    };
    const field=()=>pg.evaluate(()=>{
      const c=document.querySelector('#view');
      return [...c.getContext('2d').getImageData(c.width/2-12,c.height/2-12,24,24).data]});
    await load();
    assert.equal(await buttons.count(),stops().filter(s=>s.basic).length);
    assert.equal(await pg.evaluate(()=>histo.workers()),2);
    for(const name of new Set(stops().map(s=>s.sys).filter(Boolean))){
      await pg.selectOption('#tourChoice',name);
      assert.deepEqual(await buttons.locator('.t').evaluateAll(es=>es.map(e=>e.firstChild.textContent)),
        stops().filter(s=>s.sys===name).map(s=>s.t))
    }
    await pg.click('#pathways');await pg.selectOption('#systemChoice','Endocrine');
    assert.deepEqual(await pg.locator('[data-case]').evaluateAll(es=>es.map(e=>e.dataset.case)),['ptc','fvptc','ftc','acc','gastrinoma','mtc','pannet','pitnet','pheochromocytoma','cmtc',
      'graves','parathyroid-hyperplasia','nodules','dicer1','lfs','cowden','vhl','fap','men1','men2a','men2b']);
    await pg.click('[data-case="ptc"]');await wait('ptc');
    const original=await field(),pos=await pg.evaluate(()=>histo.view());
    await pg.waitForFunction(()=>document.getElementById('crumb').textContent.includes('papillary'));
    await pg.click('#showNormal');await wait('');
    assert.deepEqual(await pg.evaluate(()=>histo.view()),pos);
    assert.notDeepEqual(await field(),original);
    await pg.waitForFunction(()=>document.getElementById('crumb').textContent.includes('Colloid'));
    await pg.click('#showCase');await wait('ptc');assert.deepEqual(await field(),original);
    await allCases(28);
    await pg.selectOption('#systemChoice','Digestive');
    const digestive=await pg.locator('[data-case]').evaluateAll(es=>es.map(e=>e.dataset.case));
    assert.equal(digestive[digestive.indexOf('colon')-1],'earlycolon');
    assert.deepEqual(digestive.sort(),['a1at','acetaminophen','adenoma','aih','bhca','celiac','cirrhosis','colon','cowden','crohn','duodenal-adenoma','earlycolon','ecca','fap','fnh','giardia','hca','hcc',
      'hemochromatosis','hepatitis-b','hepatitis-c','hpylori','icca','iha','mash','pbc','pdac','polyp','psc','serous-cystadenoma','uc','vhl']);
    await pg.click('[data-case="adenoma"]');await wait('adenoma');
    assert.ok(await buttons.count()>=3);
    await pg.waitForFunction(()=>document.getElementById('crumb').textContent.includes('Tubular adenoma'));
    await allCases(28);
    // Case search works even with a different system selected. A case
    // drawn on one anatomy must switch to it and return to it on comparison.
    for(const [query,id] of [['pancreatic ductal adenocarcinoma','pdac'],['classic Hodgkin lymphoma','chl'],
        ['NLP Hodgkin','nlphl'],['NLPBL','nlphl'],['popcorn cells','nlphl'],['systemic mastocytosis','sm'],['mastocytoma','mastocytoma'],['plasmablastic lymphoma','pbl'],
        ['osteoporosis','osteoporosis'],['marble bone disease','osteopetrosis'],['hip fracture','hip-fracture'],['monosodium urate','gout'],
        ['pseudogout','cppd'],['CPPD','cppd'],['calcium pyrophosphate','cppd'],
        ['infectious endocarditis','endocarditis'],['Gram stain','endocarditis'],['PFE','pfe'],['papillary fibroelastoma','pfe'],['atrial myxoma','myxoma'],
        ['multiple myeloma','myeloma'],['myeloma with AL amyloidosis','myeloma-al'],
        ['seminoma','seminoma'],['embryonal carcinoma','embryonal'],['yolk sac tumor','yst'],
        ['testicular Leydig cell tumor','leydig'],['mixed germ cell tumor','mixed-gct'],
        ['ovarian serous cystadenoma','ov-serous'],['mucinous cystadenoma','ov-mucinous'],
        ['serous borderline tumor','sbot'],['SBT','sbot'],['ovarian clear cell carcinoma','ov-clear'],
        ['ovarian endometrioid carcinoma','ov-endometrioid'],['dysgerminoma','dysgerminoma'],
        ['dermoid cyst','dermoid'],['adult granulosa cell tumor','agct'],
        ['ovarian cancer','hgsc'],['myxofibrosarcoma','mfs'],['low-grade fibromyxoid sarcoma','lgfms'],
        ['desmoid tumor','desmoid'],['aggressive fibromatosis','desmoid'],['mesenteric fibromatosis','desmoid-mesentery'],
        ['ALT','wdlps'],['WDLPS','wdlps'],['atypical lipomatous tumor','wdlps'],['well-differentiated liposarcoma','wdlps'],
        ['Polycythaemia','pv'],['Essential thrombocythemia','et'],['prefibrotic PMF','pre-pmf'],['prePMF','pre-pmf'],['PMF','pmf'],['BCR::ABL1','cml'],
        ['porokeratosis','porokeratosis'],['cornoid lamella','porokeratosis'],
        ['tongue SCC','tonguescc'],['larynx SCC','larynxscc'],['skin SCC','skinscc'],['keratoacanthoma','ka'],
        ['lichen sclerosus','lichen-sclerosus'],['alopecia areata','alopecia'],
        ['UC','uc'],['ulcerative colitis','uc'],["Crohn's",'crohn'],['Crohns','crohn'],
        ['celiac disease','celiac'],['Alzheimer disease','alzheimers'],["Parkinson's disease",'parkinson'],['Parkinson disease','parkinson'],['Lewy body dementia','dlb'],['DLB','dlb'],['CAA','caa'],['amyloid angiopathy','caa'],['lobar hemorrhage','caa'],
        ['stroke','acute-infarct'],['cerebral infarct','acute-infarct'],['MCA','acute-infarct'],['lines of Zahn','acute-infarct'],['subacute infarct','subacute-infarct'],['reactive gemistocytes','subacute-infarct'],['old infarct','old-infarct'],
        ['hypoxic ischemic','global-ischemia'],['HIE','global-ischemia'],['cardiac arrest','global-ischemia'],['CA1 neuronal necrosis','global-ischemia'],
        ['oligo','oligo'],['fried egg','oligo'],['1p/19q codeletion','oligo'],['IDH-mutant astrocytoma','astro2'],['gemistocytes','astro2'],['gemistocytic astrocytoma','astro2'],
        ['anaplastic astrocytoma','astro3'],['JPA','pilocytic'],['Rosenthal fibers','pilocytic'],['PXA','pxa'],['xanthoastrocytoma','pxa'],['SEGA','sega'],
        ['bacterial meningitis','bacterial-meningitis'],['pneumococcal meningitis','bacterial-meningitis'],['purulent meningitis','bacterial-meningitis'],
        ['DJD','oa'],['rheumatoid arthritis','ra'],['pannus','ra'],['rheumatoid nodule','ra'],
        ['psoriasis','psoriasis'],['psoriatic arthritis','psoriasis'],['Munro microabscess','psoriasis'],['PsA','psoriasis'],
        ['eczema','eczema'],['spongiotic dermatitis','eczema'],['spongiosis','eczema'],
        ['BCC','bcc'],['OKC','okc'],['ACC','acc'],['desmoplastic medulloblastoma','dnmb'],
        ['medulloblastoma','med'],['TP53','lfs'],['Li-Fraumeni','lfs'],['NBCCS','gorlin'],
        ['nevoid basal cell carcinoma syndrome','gorlin'],['PTCH1','gorlin'],['SUFU','gorlin'],
        ['MEN1','men1'],['MEN 2A','men2a'],['MEN2B','men2b'],['Sipple syndrome','men2a'],
        ['prolactinoma','pitnet'],['PRL','pitnet'],['gastrinoma','gastrinoma'],['Zollinger-Ellison','gastrinoma'],
        ['MTC','mtc'],['PitNET','pitnet'],['PanNET','pannet'],['mucosal neuromas','mucosal-neuroma'],
        ['DICER1 syndrome','dicer1'],['PPB','ppb'],['cystic nephroma','cystic-nephroma'],
        ['Sertoli-Leydig','slct'],['SLCT','slct'],
        ['von Recklinghausen','nf1'],['cafe au lait','cafe-au-lait'],['Lisch nodules','lisch'],
        ['plexiform neurofibroma','plexiform-neurofibroma'],['cutaneous neurofibroma','cutaneous-neurofibroma'],
        ['neurofibromatosis type 2','nf2'],['NF2-related schwannomatosis','nf2'],['merlin','nf2'],
        ['vestibular schwannoma','vestibular-schwannoma'],['meningioma','meningioma'],['dural tail','meningioma'],['ependymoma','ependymoma'],
        ['Giardia','giardia'],['H. pylori','hpylori'],['Helicobacter','hpylori'],['histoplasmosis','histoplasmosis'],
        ['Naegleria','naegleria'],['PAM','naegleria'],['HSV','hsv'],['herpes simplex','hsv'],['tuberculosis','tb'],['reactive node','reactive'],
        ['IPF','uip'],['UIP','uip'],['NSIP','nsip'],['osteosarcoma','osteo'],['follicular lymphoma','fl'],
        ['mantle cell lymphoma','mcl'],['MCL','mcl'],['small lymphocytic lymphoma','sll'],['CLL','sll'],['SLL','sll'],
        ['nodal marginal zone lymphoma','nmzl'],['NMZL','nmzl'],['lymphoplasmacytic lymphoma','lpl'],['LPL','lpl'],
        ['melanoma','mel'],['GBM','gbm'],['butterfly glioma','gbm'],['lung adenocarcinoma','lung'],
        ['Homer Wright rosette','med'],['FTC','ftc'],['FVPTC','fvptc'],['follicular variant','fvptc'],['NIFTP','fvptc'],['papillary thyroid carcinoma','ptc'],
        ['Graves disease','graves'],["Graves'",'graves'],['Basedow','graves'],['hyperthyroidism','graves'],['thyroid eye disease','graves'],
        ['aplastic anemia','aplastic'],['aplastic anaemia','aplastic'],['bone marrow failure','aplastic'],['CMTC','cmtc'],['cribriform morular','cmtc'],['GCTB','gct'],['ABC','abc'],
        ['tuberous sclerosis','tsc'],['TSC2','tsc'],['pheochromocytoma','pheochromocytoma'],['angiomyolipoma','aml-renal'],['facial angiofibromas','angiofibroma'],
        ['SCD','scd'],['HbSS','scd'],['sickle cell anaemia','scd'],
        ['aneurysmal bone cyst','abc'],['atherosclerosis','athero'],['ccRCC','rcc'],
        ['chromophobe RCC','chromophobe'],['oncocytoma','oncocytoma'],['PRCC','prcc'],
        ['TFE3 translocation','tfe3rcc'],['CCPRCT','ccprct'],['bladder cancer','uc-bladder'],['cystitis cystica','uc-bladder'],
        ['UTUC','uc-pelvis'],['ureteral carcinoma','uc-ureter'],['urethral carcinoma','uc-urethra']]){
      await visit(query);
      assert.equal(await pg.evaluate(()=>histo.pathology()),id,query)
    }
    await visit('RMC');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'scd');
    await pg.waitForFunction(()=>new URLSearchParams(location.hash.slice(1)).get('finding')==='renal-medullary-carcinoma');
    // The two precursor names should open their own fields in the skin case.
    for(const [query,finding] of [['actinic keratosis','actinic-keratosis'],['SCC in situ','scc-in-situ']]){
      await visit(query);
      assert.equal(await pg.evaluate(()=>histo.pathology()),'skinscc',query);
      await pg.waitForFunction(id=>new URLSearchParams(location.hash.slice(1)).get('finding')===id,finding)
    }
    await visit('advanced glottic SCC');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'glotticscc');
    await pg.waitForFunction(()=>!histo.flying());
    const glottis=await pg.evaluate(()=>histo.view());
    for(const [button,id] of [['showCase','larynxscc'],['showNormal',''],['showOther','glotticscc']]){
      await pg.click('#'+button);
      assert.equal(await pg.evaluate(()=>histo.pathology()),id);
      assert.deepEqual(await pg.evaluate(()=>histo.view()),glottis)
    }
    // An abbreviation should open the disease overview even if the
    // same letters occur in a more specific finding.
    for(const id of ['pv','et','pre-pmf','pmf','cml']){
      await visit(id.toUpperCase());
      assert.equal(await pg.evaluate(()=>histo.pathology()),id);
      assert.equal(await pg.locator('#stops [aria-current=true] .t').innerText(),'C2 marrow')
    }
    // Search goes straight to the teaching stain. Step back to H&E,
    // then let auto-play choose the stain at the next finding.
    const selectedStain=()=>pg.evaluate(()=>histo.stain());
    await visit('MDM2 FISH');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'wdlps');
    assert.equal(await selectedStain(),'mdm2-fish');
    await visit('Negative birefringence');
    assert.equal(await selectedStain(),'urate');
    await visit('Weak positive birefringence');
    assert.equal(await selectedStain(),'urate');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'cppd');
    await visit('Gram-positive cocci');
    assert.equal(await selectedStain(),'gram');
    await visit('Gram-positive diplococci');
    assert.equal(await selectedStain(),'gram');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'bacterial-meningitis');
    await visit('Apple-green birefringence');
    assert.equal(await selectedStain(),'polarized');
    await visit('Neurofibrillary tangle');
    assert.equal(await selectedStain(),'ptau');
    await visit('Acid-fast bacilli');
    assert.equal(await selectedStain(),'afb');
    await pg.click('#prev');
    assert.equal(await selectedStain(),'');
    await pg.click('#play');
    assert.equal(await selectedStain(),'afb');
    await pg.click('#play');
    await visit('prostate adenocarcinoma');await wait('pca');
    assert.deepEqual(await pg.evaluate(()=>histo.mode()),[1,0]);
    const prostate=await pg.evaluate(()=>histo.view());
    await pg.click('#sexsw [data-sex="0"]');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'');
    assert.equal(await pg.locator('#stops [aria-current="true"]').count(),0);
    await pg.click('#showCase');await wait('pca');
    assert.deepEqual(await pg.evaluate(()=>histo.mode()),[1,0]);
    assert.deepEqual(await pg.evaluate(()=>histo.view()),prostate);
    assert.equal(await buttons.first().getAttribute('aria-current'),'true');
    // Rib tiles usually share the same anatomy. A male-only metastasis
    // must reach the actual pixels, even at high power in this region.
    await buttons.filter({hasText:'Left rib metastasis'}).click();
    await pg.click('#obj [data-m="20"]');await wait('pca');
    const rib=await field();
    await pg.click('#showNormal');await wait('');
    assert.notDeepEqual(await field(),rib);
    await pg.click('#sexsw [data-sex="0"]');
    await pg.click('#showCase');
    assert.equal(await pg.locator('#stops [aria-current="true"]').count(),0);
    await visit('invasive ductal carcinoma');await wait('idc');
    assert.deepEqual(await pg.evaluate(()=>histo.mode()),[0,1]);
    const breast=await pg.evaluate(()=>histo.view()),mass=await field();
    await pg.click('#sexsw [data-sex="1"]');await wait('');
    assert.equal(await pg.getAttribute('#showNormal','aria-pressed'),'true');
    assert.notDeepEqual(await field(),mass);
    await pg.click('#showCase');await wait('idc');
    assert.deepEqual(await pg.evaluate(()=>histo.mode()),[0,1]);
    assert.deepEqual(await pg.evaluate(()=>histo.view()),breast);
    assert.deepEqual(await field(),mass);
    await visit('tubular adenoma');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'adenoma');
    // Both names should open the intended extent even though Early comes
    // first in the library. The old name still opens the advanced tumor.
    await visit('early colon adenocarcinoma');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'earlycolon');
    await visit('colon adenocarcinoma');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'colon');
    // Change case while work on other sections is still outstanding.
    await pg.keyboard.press('ArrowRight');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'colon');
    await visit('systemic lupus');await visit('AML');
    assert.equal(await pg.evaluate(()=>histo.pathology()),'aml');
    // The two ventricular stops frame a single blast. Advance through
    // the actual tour controls, preserving section and anatomy.
    let blood;
    for(let i=0;i<4;i++){
      if(i)await pg.click('#next');
      await wait('aml');
      assert.deepEqual(await pg.evaluate(()=>histo.mode()),[0,0]);
      const view=await pg.evaluate(()=>histo.view());
      if(i===2)blood=view;
      if(i===3){
        assert.ok(Math.hypot(view[0]-blood[0],view[1]-blood[1])<0.001);
        assert.ok(view[2]<blood[2])
      }
    }
    for(const id of ['vhl','tsc','fap','lfs','gorlin','dicer1','nf1','nf2']){
      await visit(id.toUpperCase());await wait(id);
      const first=await field();
      await pg.click('#showNormal');await wait('');assert.notDeepEqual(await field(),first);
      await pg.click('#showCase');await wait(id);assert.deepEqual(await field(),first)
    }
    await visit('Cowden');await wait('cowden');
    assert.ok(await buttons.count()>=5);
    await pg.click('#tours');await wait('');
    assert.equal(await pg.inputValue('#tourChoice'),[...new Set(stops().map(s=>s.sys).filter(Boolean))].at(-1));
    await pg.setViewportSize({width:360,height:640});
    await pg.addInitScript(()=>{window.Worker=function(){throw Error('no workers')}});
    await load();await pg.click('#hide');await pg.click('#pathways');
    // Lupus and amyloidosis can fall beyond the first page of Conditions.
    await pg.selectOption('#systemChoice','Multisystem');
    await pg.click('[data-case="lupus"]');await wait('lupus');
    assert.equal(await pg.evaluate(()=>histo.workers()),0);
    const diseased=await field();
    await pg.click('#quickCase');await wait('');assert.notDeepEqual(await field(),diseased);
    await pg.click('#next');await wait('lupus');
    await pg.click('#hide');await allCases(36);
    await pg.click('[data-case="amyloid"]');await wait('amyloid');
    assert.equal(await selectedStain(),'congo');
    const congo=await field();
    await pg.click('#quickStain');await pg.click('#quickStains [data-stain=polarized]');await wait('amyloid');
    assert.notDeepEqual(await field(),congo);
    const compare=async id=>{
      await pg.click('#quickCase');
      await pg.click('#quickChoices [data-compare="'+id+'"]');
      await wait(id)
    };
    await compare('');
    assert.equal(await selectedStain(),'polarized');
    // Keep the stain independent of the control tissue with no workers too.
    for(const stain of ['cd138','kappa','lambda']){
      await pg.click('#quickStain');await pg.click('#quickStains [data-stain='+stain+']');await wait('');
      assert.equal(await selectedStain(),stain)
    }
    await compare('amyloid');
    assert.equal(await selectedStain(),'lambda');
    assert.deepEqual(errors,[]);
    console.log('Tours, pathology navigation, worker tiles, labels and phone fallback passed.');
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
