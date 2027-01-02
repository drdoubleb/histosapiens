// Exercise public fragments through the built viewer, including a link copied
// on a desktop and opened in a fresh phone session at a different resolution.
const {browser,ROOT,engine}=require('./lib.js'),assert=require('node:assert/strict');
(async()=>{
  const b=await browser();
  try{
    const errors=[],url='http://localhost/slide/?class=1';
    async function page(mobile){
      const pg=await b.newPage({viewport:mobile?{width:360,height:640}:{width:1000,height:720},
        isMobile:mobile,hasTouch:mobile,reducedMotion:'reduce'});
      pg.on('pageerror',e=>errors.push(e.message));
      await pg.route('**/*',r=>r.request().url()===url?r.fulfill({path:ROOT+'/index.html'}):r.abort());
      await pg.addInitScript(phone=>{
        Object.defineProperty(navigator,'hardwareConcurrency',{value:3});
        Object.defineProperty(navigator,'clipboard',{value:{writeText:async text=>{
          if(window.denyCopy)throw Error('clipboard denied');
          window.copied=text
        }}});
        // Desktop navigation must work even with the first tiles outstanding.
        // The phone renders the copied link with the real slide workers.
        if(!phone)window.Worker=class{postMessage(){}}
      },mobile);
      return pg
    }
    const desktop=await page(false);
    const read=pg=>pg.evaluate(()=>histo.view());
    const near=(actual,expected)=>expected.forEach((n,i)=>
      assert.ok(Math.abs(actual[i]-n)<(i===2?0.0001:0.01),actual+' vs '+expected));
    const at=async(pg,id,position)=>{
      await pg.waitForFunction(id=>window.histo&&!histo.flying()&&histo.pathology()===id,id);
      // A new address is visible before the view follows it. On a busy
      // machine the old view can still be there, so give it time to move.
      await pg.waitForFunction(p=>!histo.flying()&&p.every((n,i)=>Math.abs(histo.view()[i]-n)<(i===2?0.0001:0.01)),
        position,{timeout:10000}).catch(()=>{});
      near(await read(pg),position)
    };
    const hash=async fragment=>{
      await desktop.evaluate(s=>new Promise(resolve=>{
        addEventListener('hashchange',()=>resolve(),{once:true});location.hash=s
      }),fragment)
    };
    const updated=expected=>desktop.waitForFunction(fields=>{
      const p=new URLSearchParams(location.hash.slice(1));
      return Object.entries(fields).every(([k,v])=>typeof v==='number'?+p.get(k)===v:p.get(k)===v)
    },expected);
    const selected=pg=>pg.locator('#stops [aria-current="true"] .t').textContent();

    await desktop.goto(url+'#case=gbm');
    await at(desktop,'gbm',[-2000,58200]);
    assert.equal(await selected(desktop),'Butterfly glioma');
    // Hiding the sidebar changes the available width, not the user's intent.
    await desktop.click('#close');
    await desktop.click('#copyLink');
    const overview=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(overview.hash,'#case=gbm&finding=butterfly-glioma');
    await desktop.click('#hide');
    await hash('case=med&finding=homer-wright-rosette');
    await at(desktop,'med',[42050,126070]);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,1]);
    assert.equal(await selected(desktop),'Homer Wright rosette');
    // The case determines the anatomy even for a named Normal link
    // that omits the optional sex field.
    await hash('case=pca&finding=peripheral-prostate&normal=1');
    await at(desktop,'',[10250,909250]);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[1,0]);
    await desktop.click('#showCase');
    await at(desktop,'pca',[10250,909250]);
    await updated({case:'pca',finding:'peripheral-prostate',sex:'male'});
    // A free view on the other anatomy still round-trips as shared.
    await hash('case=pca&normal=1&plane=coronal&x=7&y=900&zoom=2');
    await at(desktop,'',[7000,900000,5]);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,0]);
    // Paired diseases share the frame and a finding ID, but use the
    // active case's caption, itinerary and public link.
    const cases=engine().pathologies,uip=cases.find(c=>c.id==='uip'),nsip=cases.find(c=>c.id==='nsip');
    // A named field can open on the control tissue. Changing stain and
    // toggling pathology are independent, and both keep the same frame.
    const amy=cases.find(c=>c.id==='amyloid'),focus=amy.stops.find(s=>s.id==='interstitial-deposits');
    const fieldLink='case=amyloid&finding='+focus.id;
    await hash(fieldLink+'&normal=1&stain=polarized');
    await at(desktop,'',[focus.x*1000,focus.y*1000]);
    const normal=await read(desktop);
    assert.equal(await desktop.getAttribute('#stains [data-stain=polarized]','aria-pressed'),'true');
    await desktop.click('#comparison [data-compare=amyloid]');await at(desktop,'amyloid',normal);
    await updated({case:'amyloid',finding:focus.id,normal:null,stain:'polarized'});
    await desktop.click('#stains [data-stain=congo]');await at(desktop,'amyloid',normal);
    await desktop.click('#copyLink');
    const stained=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(stained.hash,'#'+fieldLink+'&stain=congo');
    await desktop.click('#next');
    await updated({case:'amyloid',finding:'pericapillary-deposits',stain:'polarized'});
    // A finding retained for navigation does not recolour a free view.
    await hash(fieldLink+'&plane=coronal&x=34&y=410&zoom=20');
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    await desktop.click('#stains [data-stain=polarized]');
    await at(desktop,'amyloid',[34000,410000,0.5]);
    await updated({case:'amyloid',stain:'polarized',x:34,y:410,zoom:20});
    await desktop.click('#showNormal');await desktop.click('#backCases');
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    await hash(fieldLink+'&stain=unknown');
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    // Compare a single field on a stable link. Changing cases should keep
    // the stain selected and preserve both the field and the guided stop.
    for(const [first,other,labels,findings,stain] of [
      ['oa','ra',['OA','RA','Normal'],['medial-compartment','eburnation'],null],
      ['psoriasis','eczema',['Psoriasis','Eczema','Normal'],['plaque','rete'],null],
      ['gout','cppd',['Gout','CPPD','Normal'],['tophi','clefts'],null],
      ['gout','cppd',['Gout','CPPD','Normal'],['urate-crystals'],'urate'],
      ['osteoporosis','osteopetrosis',['Osteoporosis','Osteopetrosis','Normal'],['superior-cortex','trabecular-bridge','lumbar-vertebra'],null],
      ['pfe','endocarditis',['IE','PFE','Normal'],['mitral-valve','attachment','mass-detail'],null],
      ['nlphl','chl',['cHL','NLPHL','Normal'],['supraclavicular-node','follicle-comparison','mixed-infiltrate','reed-sternberg-cell'],'pax5'],
      ['mastocytoma','sm',['Systemic','Mastocytoma','Normal'],['flank-skin','pigmented-macule','dermal-mast-cells','dermal-tryptase'],'tryptase']
    ])for(const finding of findings){
      await hash('case='+first+'&finding='+finding+(stain?'&stain='+stain:''));
      const frame=await read(desktop);
      const start=cases.find(c=>c.id===first).stops.find(st=>st.id===finding);
      assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),labels);
      for(const id of [other,first]){
        const c=cases.find(c=>c.id===id);
        const target=c.stops.find(st=>(st.compareId||st.id)===(start.compareId||start.id));
        await desktop.click('#comparison [data-compare='+id+']');
        await at(desktop,id,frame);
        assert.equal(await selected(desktop),target.t);
        await updated({case:id,finding:target.id,stain,x:null});
        assert.equal(await desktop.locator('#stains button:visible').count(),c.stains?c.stains.length+1:0)
      }
      await desktop.click('#showNormal');await at(desktop,'',frame);
      await updated({case:first,stain,normal:'1',finding});
    }
    // The node cases share two cameras and a core panel. Extra markers
    // are case-specific and should disappear on leaving that diagnosis.
    const nodes=['fl','mcl','sll','nmzl','lpl','reactive'];
    const buttonsFit=rows=>rows.every(button=>{
      const r=button.getBoundingClientRect(),p=button.parentElement.getBoundingClientRect();
      return button.scrollWidth<=button.clientWidth&&r.left>=Math.max(0,p.left)&&r.right<=Math.min(innerWidth,p.right)&&
        r.top>=0&&r.bottom<=innerHeight
    });
    const nodeControls=async pg=>{
      assert.deepEqual(await pg.locator('#comparison button:visible').allTextContents(),
        ['FL','MCL','CLL/SLL','NMZL','LPL','Reactive','Normal']);
      assert.ok(await pg.locator('#comparison button:visible,#stains button:visible').evaluateAll(buttonsFit));
      assert.ok(await pg.locator('#stops').evaluate(el=>el.clientHeight>=90))
    };
    for(const [finding,stain] of [['supraclavicular-node','bcl2'],['follicle-comparison','cyclind1']]){
      await hash('case=reactive&finding='+finding+'&stain='+stain);
      const frame=await read(desktop);
      for(const id of nodes){
        const c=cases.find(c=>c.id===id);
        await desktop.click('#comparison [data-compare='+id+']');await at(desktop,id,frame);
        await nodeControls(desktop);
        assert.equal(await selected(desktop),c.stops.find(s=>s.id===finding).t);
        assert.deepEqual(await desktop.locator('#stains button:visible').evaluateAll(rows=>rows.map(b=>b.dataset.stain)),['',...c.stains]);
        await updated({case:id,finding,stain,x:null})
      }
      await desktop.click('#showNormal');await at(desktop,'',frame);
      await updated({case:'reactive',finding,stain,normal:'1'})
    }
    // Three cases share this marrow site. The blood comparison below
    // uses a finding specific to CLL/SLL.
    await hash('case=sll&finding=iliac-marrow&stain=cd5');
    const iliac=await read(desktop);
    for(const id of ['fl','lpl','sll']){
      await desktop.click('#comparison [data-compare='+id+']');await at(desktop,id,iliac);
      await updated({case:id,finding:'iliac-marrow',stain:'cd5',x:null})
    }
    await hash('case=sll&finding=blood&stain=he');
    const cllBlood=await read(desktop);
    await desktop.click('#showNormal');await at(desktop,'',cllBlood);
    await updated({case:'sll',finding:'blood',stain:null,normal:'1'});
    await hash('case=lpl&finding=follicle-comparison&stain=kappa');
    const nodeFrame=await read(desktop);
    await desktop.click('#comparison [data-compare=fl]');await at(desktop,'fl',nodeFrame);
    await updated({case:'fl',finding:'follicle-comparison',stain:'he',x:null});
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    // Gram is available on the vegetation and its normal control. The
    // fibroelastoma keeps the matched mitral field and returns to H&E.
    const mitral='case=endocarditis&finding=mass-detail';
    await hash(mitral);
    const valveFrame=await read(desktop);
    assert.deepEqual(await desktop.locator('#stains button:visible').allTextContents(),['H&E','Gram']);
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    await desktop.click('#stains [data-stain=gram]');await at(desktop,'endocarditis',valveFrame);
    await desktop.click('#copyLink');
    const gramLink=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(gramLink.hash,'#'+mitral+'&stain=gram');
    await desktop.click('#showNormal');await at(desktop,'',valveFrame);
    await updated({case:'endocarditis',finding:'mass-detail',normal:'1',stain:'gram'});
    assert.equal(await desktop.evaluate(()=>histo.stain()),'gram');
    await hash(gramLink.hash.slice(1));await at(desktop,'endocarditis',valveFrame);
    assert.equal(await desktop.getAttribute('#stains [data-stain=gram]','aria-pressed'),'true');
    await desktop.click('#comparison [data-compare=pfe]');await at(desktop,'pfe',valveFrame);
    await updated({case:'pfe',finding:'mass-detail',stain:null,normal:null,x:null});
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    assert.ok(await desktop.locator('#stains').isHidden());
    await hash('case=pv&finding=megakaryocyte&stain=cd61');
    const marrowFrame=await read(desktop);
    assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['PV','ET','Pre-PMF','Overt PMF','CML','Normal']);
    for(const id of ['et','pre-pmf','pmf','cml','pv']){
      await desktop.click('#comparison [data-compare='+id+']');
      await at(desktop,id,marrowFrame);
      await updated({case:id,finding:'megakaryocyte',stain:'cd61',x:null})
    }
    await hash('case=pre-pmf&finding=giant-cells&stain=cd61');
    const cluster=await read(desktop);
    for(const id of ['et','pmf','pre-pmf']){
      await desktop.click('#comparison [data-compare='+id+']');
      await at(desktop,id,cluster);
      await updated({case:id,finding:'giant-cells',stain:'cd61',x:null})
    }
    await hash('case=mfs&finding=thigh-overview&stain=muc4');
    const thigh=await read(desktop);
    assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['MFS','LGFMS','ALT','Normal']);
    for(const id of ['lgfms','wdlps','mfs']){
      await desktop.click('#comparison [data-compare='+id+']');
      await at(desktop,id,thigh);
      await updated({case:id,finding:'thigh-overview',stain:'muc4',x:null})
    }
    for(const finding of ['muscle-interface','alternating-zones']){
      await hash('case=lgfms&finding='+finding+'&stain=muc4');
      const position=await read(desktop);
      for(const id of ['wdlps','lgfms']){
        const target=cases.find(c=>c.id===id).stops.find(s=>(s.compareId||s.id)===finding);
        await desktop.click('#comparison [data-compare='+id+']');await at(desktop,id,position);
        await updated({case:id,finding:target.id,stain:'muc4',x:null})
      }
    }
    // Only ALT has the amplification study. Share its normal comparison,
    // then verify that leaving ALT keeps the field and clears the probe.
    await hash('case=wdlps&finding=mdm2-fish');
    const fishFrame=await read(desktop);
    assert.equal(await desktop.evaluate(()=>histo.stain()),'mdm2-fish');
    await desktop.click('#showNormal');await at(desktop,'',fishFrame);
    await desktop.click('#copyLink');
    const fishLink=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(fishLink.hash,'#case=wdlps&finding=mdm2-fish&normal=1&stain=mdm2-fish');
    await desktop.click('#comparison [data-compare=lgfms]');await at(desktop,'lgfms',fishFrame);
    await updated({case:'lgfms',finding:null,normal:null,stain:null});
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    // Follow a public ccRCC link through all six tumors and back.
    await hash('case=rcc&finding=clear-cell-morphology&stain=caix');
    const pole=await read(desktop);
    for(const id of ['chromophobe','oncocytoma','prcc','tfe3rcc','ccprct','rcc']){
      await desktop.click('#comparison [data-compare='+id+']');
      await at(desktop,id,pole);
      await updated({case:id,finding:id==='rcc'?'clear-cell-morphology':'renal-cells',stain:'caix',x:null});
      assert.ok(await desktop.locator('#comparison button:visible,#stains button:visible').evaluateAll(buttonsFit))
    }
    await desktop.click('#showNormal');await at(desktop,'',pole);
    await updated({case:'rcc',finding:'clear-cell-morphology',normal:'1',stain:'caix'});
    // Shared positions keep the finding, camera and marker, even when
    // the new case has a different public name for the same field.
    for(const [start,finding,stain,chain] of [
      ['hgsc','cyst-wall','p53',['ov-serous','ov-mucinous','sbot','hgsc']],
      ['ov-endometrioid','ov-cells','er',['ov-clear','ov-endometrioid']],
      ['slct','sertoli-cords','inhibin',['agct','dysgerminoma','slct']],
      ['seminoma','testis-cells','oct4',['embryonal','mixed-gct','yst','leydig','seminoma']]
    ]){
      await hash('case='+start+'&finding='+finding+'&stain='+stain);
      const frame=await read(desktop);
      for(const id of chain){
        await desktop.click('#comparison [data-compare='+id+']');
        await at(desktop,id,frame);
        await updated({case:id,finding:id==='agct'?'call-exner':id==='dysgerminoma'?'germ-cells':finding,stain,x:null});
        assert.equal(await desktop.evaluate(()=>histo.stain()),stain);
        assert.ok(await desktop.locator('#comparison button:visible,#stains button:visible').evaluateAll(buttonsFit))
      }
    }
    // One carcinoma at four sites. A site button opens the same finding at its
    // own place, in its own section and at the same magnification. The stain
    // stays, and Normal shows that site without the tumor.
    await hash('case=uc-bladder&finding=uc-deep&stain=gata3');
    assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['Pelvis','Ureter','Bladder','Urethra','Normal']);
    const siteScale=(await read(desktop))[2],siteStop=(id,finding)=>{
      const st=cases.find(c=>c.id===id).stops.find(s=>s.id===finding);
      return {...st,frame:[1000*st.x,1000*st.y]}
    };
    for(const id of ['uc-pelvis','uc-urethra','uc-ureter','uc-bladder']){
      const st=siteStop(id,'uc-deep');
      await desktop.click('#comparison [data-compare='+id+']');
      await at(desktop,id,[...st.frame,siteScale]);
      assert.equal(await desktop.locator('#stops [aria-current="true"] .t').evaluate(el=>el.firstChild.textContent),st.t);
      assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[1,st.pl]);
      await updated({case:id,finding:'uc-deep',stain:'gata3',normal:null,x:null});
      assert.ok(await desktop.locator('#comparison button:visible,#stains button:visible').evaluateAll(buttonsFit));
      await desktop.click('#showNormal');await at(desktop,'',[...st.frame,siteScale]);
      await updated({case:id,finding:'uc-deep',stain:'gata3',normal:'1'})
    }
    // A finding that only one site has leads to the overview of the next.
    await hash('case=uc-bladder&finding=uc-denuded');
    await at(desktop,'uc-bladder',siteStop('uc-bladder','uc-denuded').frame);
    await desktop.click('#comparison [data-compare=uc-ureter]');
    await at(desktop,'uc-ureter',siteStop('uc-ureter','uc-overview').frame);
    await updated({case:'uc-ureter',finding:'uc-overview',normal:null});
    // The same for a desmoid tumor at two sites. FAP borrows the mesenteric one.
    await hash('case=desmoid&finding=trapped-muscle&stain=beta-catenin');
    assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['Abdominal wall','Mesentery','Normal']);
    const desmoidScale=(await read(desktop))[2];
    for(const id of ['desmoid-mesentery','desmoid']){
      const st=siteStop(id,'trapped-muscle');
      await desktop.click('#comparison [data-compare='+id+']');
      await at(desktop,id,[...st.frame,desmoidScale]);
      await updated({case:id,finding:'trapped-muscle',stain:'beta-catenin',normal:null,x:null});
      assert.ok(await desktop.locator('#comparison button:visible,#stains button:visible').evaluateAll(buttonsFit))
    }
    await hash('case=desmoid-mesentery&finding=keloid-like-collagen');
    await at(desktop,'desmoid-mesentery',siteStop('desmoid-mesentery','keloid-like-collagen').frame);
    await desktop.click('#comparison [data-compare=desmoid]');
    await at(desktop,'desmoid',siteStop('desmoid','desmoid-overview').frame);
    await updated({case:'desmoid',finding:'desmoid-overview',normal:null});
    // All three MEN tours open on the same neck section. The two
    // RET-associated cases also share the calcitonin field.
    await hash('case=men1&finding=men-neck');
    const neck=await read(desktop);
    for(const id of ['men2a','men2b','men1']){
      await desktop.click('#comparison [data-compare='+id+']');await at(desktop,id,neck);
      await updated({case:id,finding:'men-neck',x:null})
    }
    await hash('case=men2b&finding=mtc-calcitonin');
    const mtc=await read(desktop);
    await desktop.click('#comparison [data-compare=men2a]');await at(desktop,'men2a',mtc);
    await updated({case:'men2a',finding:'mtc-calcitonin',stain:'calcitonin'});
    await desktop.click('#comparison [data-compare=men1]');await at(desktop,'men1',mtc);
    await updated({case:'men1',finding:null,stain:null});
    // A named finding opens with its teaching stain, including on a shared link.
    for(const [id,finding,stain] of [
      ['sbot','cyst-p53','p53'],['ov-endometrioid','ov-er','er'],['ov-clear','ov-napsin','napsin-a'],
      ['dysgerminoma','dys-oct4','oct4'],['agct','inhibin-field','inhibin'],['seminoma','gcnis-oct4','oct4'],
      ['embryonal','nodal-oct4','oct4'],['embryonal','nodal-cd30','cd30'],['mixed-gct','mixed-embolus-oct4','oct4'],
      ['mixed-gct','mixed-cd30','cd30'],['yst','yolk-afp','afp'],['leydig','leydig-inhibin','inhibin'],
      ['chromophobe','renal-ck7','ck7'],['oncocytoma','renal-cd117','cd117'],
      ['prcc','renal-amacr','amacr'],['tfe3rcc','nuclear-tfe3','tfe3'],['ccprct','renal-caix','caix'],
      ['men1','pituitary-prolactin','prolactin'],['pitnet','pituitary-lactotrophs','prolactin'],
      ['men1','gastrinoma-gastrin','gastrin'],['gastrinoma','gastrinoma-second','gastrin'],
      ['men1','pituitary-reticulin','reticulin'],['men1','pannet-chromogranin','chga'],
      ['men2a','mtc-calcitonin','calcitonin'],['men2a','mtc-polarized','polarized'],['men2b','neuroma-s100','s100'],
      ['tsc','aml-hmb45','hmb45'],['aml-renal','aml-actin','sma'],
      ['vhl','pheo-chromogranin','chga'],['pheochromocytoma','pheo-sustentacular','s100'],
      ['cmtc','cmtc-beta-catenin','beta-catenin'],['fap','cmtc-beta-catenin','beta-catenin'],
      ['fap','adenoma-beta-catenin','beta-catenin'],['fap','front-beta-catenin','beta-catenin'],
      ['desmoid','nuclear-beta-catenin','beta-catenin'],['desmoid-mesentery','nuclear-beta-catenin','beta-catenin'],['fap','nuclear-beta-catenin','beta-catenin'],
      ['sm','marrow-tryptase','tryptase'],['sm','aberrant-cd25','cd25'],
      ['pbl','pbl-ki67','ki67'],['pbl','pbl-eber','eber'],
      ['nlphl','t-cell-rosette','pd1'],['nlphl','lp-cell-markers','pax5'],
      ['fl','follicle-comparison','bcl2'],['chl','follicle-comparison','cd30'],
      ['gorlin','internodular-reticulin','reticulin'],['dnmb','internodular-reticulin','reticulin'],
      ['pre-pmf','reticulin','reticulin'],['pmf','reticulin','reticulin'],['et','large-platelet','cd61'],
      ['celiac','cd3','cd3'],['alzheimers','neuritic-plaque','abeta'],['alzheimers','tangle','ptau'],
      ['dlb','cingulate-cortex','asyn'],['dlb','amyloid-plaques','abeta'],['parkinson','nigral-synuclein','asyn'],['caa','congo-red','congo'],['caa','birefringence','polarized'],
      ['caa','early-amyloid','abeta'],['subacute-infarct','macrophage-stain','cd163'],['bacterial-meningitis','gram-positive-diplococci','gram'],
      ['hgsc','stic-transition','p53'],['hgsc','omental-p53','p53'],['scd','ini1-loss','ini1'],
      ['endocarditis','gram-positive-cocci','gram'],['gout','urate-crystals','urate'],['cppd','positive-birefringence','urate'],
      ['lgfms','rosette-cuff','muc4'],['wdlps','mdm2','mdm2'],['wdlps','cdk4','cdk4'],
      ['tb','acid-fast-bacilli','afb'],['giardia','paired-nuclei','giemsa'],
      ['hpylori','warthin-starry','warthin-starry'],['histoplasmosis','adrenal-gms','gms'],
      ['naegleria','cribriform-plate','naegleria'],['hsv','cortex-ihc','hsv']]){
      await hash('case='+id+'&finding='+finding);
      const frame=await read(desktop);
      assert.equal(await desktop.evaluate(()=>histo.stain()),stain,id+' / '+finding);
      assert.equal(await desktop.getAttribute('#stains [data-stain='+stain+']','aria-pressed'),'true');
      await at(desktop,id,frame);
      await desktop.click('#showNormal');await at(desktop,'',frame);
      await updated({case:id,stain,finding,normal:'1'});
      await hash('case='+id+'&stain=p57');
      assert.equal(await desktop.evaluate(()=>histo.stain()),'')
    }
    // Inspect scattered native G cells and return to the duodenal tumor.
    await hash('case=men1&finding=gastrinoma-gastrin');
    const duodenum=await read(desktop),antrum=engine().stains.get('gastrin').example;
    await desktop.click('#stains .stainScope a');
    await updated({case:'men1',stain:'gastrin',finding:null,x:antrum.x,y:antrum.y});
    await at(desktop,'men1',[1000*antrum.x,1000*antrum.y,10/antrum.zoom]);
    await desktop.goBack();
    await updated({case:'men1',finding:'gastrinoma-gastrin',stain:'gastrin'});
    await at(desktop,'men1',duodenum);
    // A lesion leads to its syndromes and a syndrome to its lesions, including
    // the ones it borrows. Where both have the finding, the field, the stain
    // and the reader's settings stay, and Back returns.
    const lesions=desktop.locator('#stops .related a');
    const leads=()=>lesions.evaluateAll(a=>a.map(e=>e.dataset.related));
    for(const [id,found] of [['fap',['adenoma','duodenal-adenoma','cmtc','colon','desmoid-mesentery']],['desmoid-mesentery',['fap']],['desmoid',[]],['lfs',['acc','gbm','osteo','idc-her2']],
        ['men1',['parathyroid-hyperplasia','pannet','gastrinoma','pitnet']],['pheochromocytoma',['vhl','men2a','men2b']],['idc-her2',['lfs']],['idc',[]],['ptc',[]],['myeloma-al',[]]]){
      await hash('case='+id);assert.deepEqual(await leads(),found,id)
    }
    await hash('case=mtc&finding=mtc-calcitonin&stain=he&sex=male&labels=0');
    const cCells=await read(desktop);
    await lesions.filter({hasText:'MEN2B'}).click();
    await updated({case:'men2b',finding:'mtc-calcitonin',stain:'he',sex:'male',labels:'0',x:null});
    await at(desktop,'men2b',cCells);
    await desktop.click('#stains [data-stain=chga]');
    await lesions.filter({hasText:'MTC'}).click();
    await updated({case:'mtc',finding:'mtc-calcitonin',stain:'chga'});
    await at(desktop,'mtc',cCells);
    await desktop.goBack();
    await updated({case:'men2b',finding:'mtc-calcitonin',stain:'chga'});
    await at(desktop,'men2b',cCells);
    // MTC has no S100. The same finding opens in H&E there.
    await desktop.click('#stains [data-stain=s100]');
    await lesions.filter({hasText:'MTC'}).click();
    await updated({case:'mtc',finding:'mtc-calcitonin',stain:'he'});
    await at(desktop,'mtc',cCells);
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    await desktop.goBack();
    await updated({case:'men2b',stain:'s100'});
    await at(desktop,'men2b',cCells);
    // A lesion without the current finding opens at its own first one.
    await lesions.filter({hasText:'Pheochromocytoma'}).click();
    const adrenal=cases.find(c=>c.id==='pheochromocytoma').stops[0];
    await updated({case:'pheochromocytoma',finding:adrenal.id,stain:null});
    await at(desktop,'pheochromocytoma',[adrenal.x*1000,adrenal.y*1000]);
    assert.equal(await selected(desktop),adrenal.t);
    // Match the same renal and marrow fields across all three diagnoses.
    const mm=cases.find(c=>c.id==='myeloma'),both=cases.find(c=>c.id==='myeloma-al');
    for(const finding of ['marrow-clone','renal-comparison']){
      await hash('case=myeloma-al&finding='+finding+'&stain=lambda');
      const position=await read(desktop);
      assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['AL','Myeloma','Both','Normal']);
      for(const c of [mm,amy,both]){
        const stop=c.stops.find(s=>s.id===finding);
        await desktop.click('#comparison [data-compare="'+c.id+'"]');
        await at(desktop,c.id,position);
        near(position,[stop.x*1000,stop.y*1000]);
        assert.equal(await selected(desktop),stop.t);
        await updated({case:c.id,finding,stain:'lambda',x:null});
        assert.equal(await desktop.locator('#stains button:visible').count(),c===mm?4:7)
      }
    }
    await desktop.click('#stains [data-stain=kappa]');
    await desktop.click('#showNormal');
    await desktop.click('#copyLink');
    const kidney=new URL(await desktop.evaluate(()=>window.copied));
    await updated({case:'myeloma-al',finding:'renal-comparison',normal:'1',stain:'kappa'});
    // Myeloma alone has neither this finding nor the amyloid stain.
    await hash(fieldLink+'&stain=polarized');
    await desktop.click('#comparison [data-compare=myeloma]');
    await at(desktop,'myeloma',normal);
    await updated({case:'myeloma',finding:null,x:focus.x,y:focus.y,stain:null});
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    // The optional epithelial control preserves the comparison and stain.
    // It has an exact link and Back returns to the original named field.
    await hash('case=myeloma&finding=plasma-cell&stain=cd138&sex=male&normal=1');
    const marrow=await read(desktop),example=engine().stains.get('cd138').example;
    assert.match(await desktop.innerText('#stains .stainScope'),/squamous/);
    await desktop.click('#stains .stainScope a');
    await updated({finding:null,case:'myeloma',x:example.x,y:example.y,stain:'cd138',normal:'1',sex:'male'});
    await at(desktop,'',[1000*example.x,1000*example.y,10/example.zoom]);
    await desktop.goBack();
    await updated({finding:'plasma-cell',stain:'cd138',normal:'1'});
    await at(desktop,'',marrow);
    // A CD138 control opened from sagittal PBL must reach the same
    // coronal epithelium, then return to the original plane on Back.
    await hash('case=pbl&finding=pbl-cd138');
    const palate=await read(desktop);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,1]);
    await desktop.click('#stains .stainScope a');
    await updated({case:'pbl',stain:'cd138',plane:'coronal',x:example.x,y:example.y});
    await at(desktop,'pbl',[1000*example.x,1000*example.y,10/example.zoom]);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,0]);
    await desktop.goBack();
    await updated({case:'pbl',finding:'pbl-cd138'});
    await at(desktop,'pbl',palate);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,1]);
    await hash('case=uip&stain=congo');
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    assert.ok(await desktop.locator('#stains').isHidden());
    // The vulvar finding selects the female sagittal slide even when a
    // shared URL requests male anatomy. Normal keeps that exact field.
    await hash('case=lichen-sclerosus&finding=basal-injury&sex=male');
    const basal=cases.find(c=>c.id==='lichen-sclerosus').stops.find(s=>s.id==='basal-injury');
    await at(desktop,'lichen-sclerosus',[basal.x*1000,basal.y*1000]);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,1]);
    const vulva=await read(desktop);
    await desktop.click('#showNormal');await at(desktop,'',vulva);
    await desktop.click('#showCase');await at(desktop,'lichen-sclerosus',vulva);
    // The normal placenta is a reference for the case, not a disease
    // of its own in the address or the catalogue.
    const accreta=cases.find(c=>c.id==='accreta'),attachment=accreta.stops.find(s=>s.id==='direct-attachment');
    const bed=[attachment.x*1000,attachment.y*1000];
    const placentalControls=async(pg,labels=['Accreta','Increta','Percreta'])=>{
      const buttons=pg.locator('#comparison button:visible');
      assert.deepEqual(await buttons.allTextContents(),[...labels,'Normal placenta']);
      assert(await buttons.evaluateAll(rows=>rows.every(el=>{
        const r=el.getBoundingClientRect(),range=document.createRange();
        range.selectNodeContents(el);
        return range.getClientRects().length===1&&el.scrollWidth<=el.clientWidth&&
          r.left>=0&&r.right<=innerWidth&&r.top>=0&&r.bottom<=innerHeight
      })),'placenta comparison controls clipped or wrapped')
    };
    await hash('case=accreta&finding=direct-attachment');
    await at(desktop,'accreta',bed);
    const placentalFrame=await read(desktop);
    await placentalControls(desktop);
    await desktop.click('#showNormal');await at(desktop,'',placentalFrame);
    await desktop.click('#copyLink');
    const placenta=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(placenta.hash,'#case=accreta&finding=direct-attachment&normal=1');
    await desktop.click('#sexsw [data-sex="1"]');
    assert.equal(await desktop.textContent('#showNormal'),'Normal');
    await desktop.click('#sexsw [data-sex="0"]');
    assert.equal(await desktop.textContent('#showNormal'),'Normal placenta');
    await desktop.click('#showCase');await at(desktop,'accreta',placentalFrame);
    // At low power, frame both ends of the lesion with intact wall,
    // fat and placenta. The closer view straddles the upper transition.
    const regions={
      'wall-depth':[-84000,798000,-59000,834000],
      'placental-bed':[-78000,798000,-69000,806500]
    };
    const visibleBed=async(pg,id,finding,region=regions[finding])=>{
      const stop=cases.find(c=>c.id===id).stops.find(s=>s.id===finding);
      await at(pg,id,[stop.x*1000,stop.y*1000]);
      // Each corner must land on the slide, clear of the viewer panels.
      assert(await pg.evaluate(([left,top,right,bottom])=>{
        const [x,y,scale]=histo.view();
        return [left,right].every(u=>[top,bottom].every(v=>
          document.elementFromPoint(innerWidth/2+(u-x)/scale,innerHeight/2+(v-y)/scale)?.id==='view'))
      },region),finding+' clipped or obscured');
      return read(pg)
    };
    for(const finding of Object.keys(regions)){
      await hash('case=accreta&finding='+finding);
      const frame=await visibleBed(desktop,'accreta',finding);
      for(const id of ['increta','percreta','accreta']){
        await desktop.click('#comparison [data-compare='+id+']');await at(desktop,id,frame);
        await updated({case:id,finding,x:null});
        const stop=cases.find(c=>c.id===id).stops.find(s=>s.id===finding);
        assert.equal(await desktop.textContent('#stops [aria-current="true"] .s'),stop.s)
      }
    }
    // An exact field shared on the normal side retains the last comparison.
    const outerWall=[-79000,815860,0.5];
    await hash('case=increta&plane=sagittal&x=-79&y=815.86&zoom=20');
    await desktop.click('#comparison [data-compare=percreta]');await at(desktop,'percreta',outerWall);
    await desktop.click('#showNormal');await desktop.click('#copyLink');
    const exactBed=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(exactBed.hash,'#case=percreta&normal=1&plane=sagittal&x=-79&y=815.86&zoom=20');
    // A short diagnosis should find the case before its individual findings.
    const moles=['Complete','Partial','Invasive'],decidualControl=[-74844,782760,-74650,782910];
    await desktop.click('#searchToggle');
    for(const kind of moles){
      await desktop.fill('#search',kind+' mole');
      assert.equal(await desktop.textContent('#results [aria-selected=true] strong'),
        kind==='Invasive'?'Invasive mole':kind+' hydatidiform mole')
    }
    await desktop.press('#search','Enter');
    await updated({case:'invasive-mole',stain:null});
    await placentalControls(desktop,moles);
    assert.deepEqual(await desktop.locator('#stains button:visible').allTextContents(),['H&E','p57']);
    // Compare the same fields on H&E and p57, then share the stained
    // normal placenta with the partial mole selected for comparison.
    for(const finding of ['villous-pattern','implantation-site','myometrial-invasion','invasive-front','p57-control','p57-villus']){
      await hash('case=complete-mole&finding='+finding);
      const frame=await read(desktop),stain=finding.startsWith('p57-')?'p57':null;
      assert.equal(await desktop.evaluate(()=>histo.stain()),stain||'');
      // Keep the positive decidua at left clear of the open sidebar.
      if(finding==='p57-control')await visibleBed(desktop,'complete-mole',finding,decidualControl);
      for(const id of ['invasive-mole','partial-mole']){
        await desktop.click('#comparison [data-compare='+id+']');await at(desktop,id,frame);
        await updated({case:id,finding,stain,x:null})
      }
      await desktop.click('#showNormal');await at(desktop,'',frame);
      await updated({case:'partial-mole',finding,stain,normal:'1',x:null})
    }
    await desktop.click('#copyLink');
    const molar=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(molar.hash,'#case=partial-mole&finding=p57-villus&normal=1&stain=p57');
    // An explicit H&E choice on an immunostain stop survives a comparison
    // and Copy link. Moving to the next finding resumes the guide.
    await hash('case=complete-mole&finding=p57-control');
    await desktop.click('#stains [data-stain=""]');
    await desktop.click('#comparison [data-compare=partial-mole]');
    await desktop.click('#copyLink');
    const manual=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(manual.hash,'#case=partial-mole&finding=p57-control&stain=he');
    await desktop.click('#next');
    await updated({finding:'p57-villus',stain:'p57'});
    await hash(manual.hash);
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    await desktop.keyboard.press('ArrowLeft');
    await updated({finding:'invasive-front',stain:null});
    await desktop.keyboard.press('ArrowRight');
    await updated({finding:'p57-control',stain:'p57'});
    await desktop.keyboard.press('ArrowLeft');
    await updated({finding:'invasive-front',stain:null});
    await desktop.click('#backCases');
    assert.equal(await desktop.evaluate(()=>histo.stain()),'');
    // Both diseased and spared bowel are linked teaching sites.
    for(const finding of ['ulcer-depth','crypt-abscess','rectum']){
      await hash('case=uc&finding='+finding);
      const bowel=await read(desktop);
      assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['UC','Crohn’s','Normal']);
      await desktop.click('#showOther');await at(desktop,'crohn',bowel);
      await updated({case:'crohn',finding});
      await desktop.click('#showNormal');await at(desktop,'',bowel);
      await desktop.click('#showCase');await at(desktop,'uc',bowel);
      await updated({case:'uc',finding})
    }
    const paired=nsip.stops.filter(s=>uip.stops.some(t=>s.id===t.id));
    const frame=s=>[s.pl,s.x,s.y,s.w,s.h];
    for(const s of paired)assert.deepEqual(frame(s),frame(uip.stops.find(t=>s.id===t.id)),s.id);
    const base=paired[1]||paired[0];
    assert.ok(base,'missing paired lung finding');
    await hash('case=uip&finding='+base.id+'&sex=male');
    const lung=await read(desktop);
    assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['UIP','NSIP','Normal']);
    await desktop.click('#showOther');
    await at(desktop,'nsip',lung);
    assert.equal(await selected(desktop),base.t);
    assert.equal(await desktop.getAttribute('#showOther','aria-pressed'),'true');
    await updated({case:'nsip',finding:base.id,sex:'male'});
    assert.ok(!desktop.url().includes('zoom='));
    await desktop.click('#showNormal');await at(desktop,'',lung);
    await desktop.click('#showCase');await at(desktop,'uip',lung);
    await updated({case:'uip',finding:base.id,sex:'male'});
    // A manual zoom survives the switch, as does its exact-field link.
    await hash('case=nsip&finding='+base.id+'&plane=coronal&x=-131&y=515&zoom=20&sex=male');
    await desktop.click('#showCase');
    await at(desktop,'uip',[-131000,515000,0.5]);
    await updated({case:'uip',finding:base.id,x:-131,y:515,zoom:20,sex:'male'});
    const single=uip.stops.find(s=>!nsip.stops.some(t=>s.id===t.id));
    assert.ok(single,'missing UIP-specific finding');
    await hash('case=uip&finding='+single.id);
    const exact=await read(desktop);
    await desktop.click('#showOther');await at(desktop,'nsip',exact);
    await updated({case:'nsip',x:+single.x.toFixed(6),y:+single.y.toFixed(6)});
    assert.ok(!desktop.url().includes('finding='));
    assert.equal(await desktop.locator('#stops [aria-current="true"]').count(),0);
    // Shared stops keep the syndrome and the intended anatomy active.
    await hash('case=tsc&finding=displaced-ependyma');
    await at(desktop,'tsc',[-13350,62673]);
    await hash('case=tsc&finding=compressed-tubules');
    await at(desktop,'tsc',[-78400,703065]);
    await hash('case=tsc&finding=ectatic-vessels');
    await at(desktop,'tsc',[-109028,134802]);
    await hash('case=scd&finding=entrapped-duct&stain=ini1');
    await at(desktop,'scd',[-96782,752860]);
    await hash('case=vhl&finding=zellballen');
    await at(desktop,'vhl',[-61000,680000]);
    await hash('case=vhl&finding=capillary-endothelium');
    await at(desktop,'vhl',[-42003,124997]);
    assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['Pathology','Normal']);
    await hash('case=fap&finding=transverse-colon-primary');
    await at(desktop,'fap',[-57000,673000]);
    await hash('case=colon&finding=transverse-colon-primary');
    await at(desktop,'colon',[-57000,673000]);
    // Keep the original public link and the same sagittal field as the
    // user compares the two depths of invasion and the normal bowel wall.
    const colonView=await read(desktop);
    assert.deepEqual(await desktop.locator('#comparison button:visible').allTextContents(),['Early','Advanced','Normal']);
    assert.equal(await desktop.getAttribute('#showOther','aria-pressed'),'true');
    for(const [button,id] of [['showCase','earlycolon'],['showNormal',''],['showOther','colon']]){
      await desktop.click('#'+button);await at(desktop,id,colonView);
      assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,1]);
      await updated({case:id||'earlycolon',finding:'transverse-colon-primary',normal:id?null:'1',zoom:null})
    }
    await hash('case=earlycolon&finding=transverse-colon-primary');
    await at(desktop,'earlycolon',colonView);
    assert.equal(await desktop.getAttribute('#showCase','aria-pressed'),'true');
    // A distant metastasis is specific to the advanced case. Comparing
    // the same point in Early keeps the field without a metastasis link.
    await hash('case=colon&finding=liver-metastasis');
    const liverView=await read(desktop);
    await desktop.click('#showCase');await at(desktop,'earlycolon',liverView);
    await updated({case:'earlycolon',finding:null,plane:'coronal',x:-93,y:578});
    await hash('case=lfs&finding=spiculated-mass&sex=male');
    await at(desktop,'lfs',[-97000,409650]);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,1]);
    await hash('case=gorlin&finding=peripheral-palisading');
    await at(desktop,'gorlin',[-93140,77819]);
    await hash('case=dicer1&finding=nephroma-hobnails');
    await at(desktop,'dicer1',[90816.57,770439.66]);
    await hash('case=dicer1&finding=slct-goblet-cells&sex=male');
    await at(desktop,'dicer1',[-52026.31,834885.27]);
    assert.deepEqual(await desktop.evaluate(()=>histo.mode()),[0,0]);
    await hash('case=nf1&finding=iris-nodules');
    await at(desktop,'nf1',[-83010,114550]);
    assert.equal((await desktop.evaluate(()=>histo.mode()))[1],1);
    await hash('case=nf2&finding=dural-tail');
    await at(desktop,'nf2',[36850,14880]);
    await hash('case=meningioma&finding=dural-vessels');
    await at(desktop,'meningioma',[37034,14955.32]);
    await hash('case=nf2&finding=true-rosette');
    await at(desktop,'nf2',[58574.8,49318.7]);
    assert.equal((await desktop.evaluate(()=>histo.mode()))[1],2);
    await hash('case=cowden&finding=tongue-papules');
    await at(desktop,'cowden',[-60000,160000]);
    await hash('tour=extended&stop=one-more-thing');
    await at(desktop,'ptc',[-24500,279000]);
    await hash('tour=extended&stop=thyroid');
    await at(desktop,'',[-22000,270000]);
    assert.equal(await desktop.inputValue('#tourChoice'),'extended');
    await desktop.click('#next');
    await updated({tour:'extended',stop:'follicular-epithelium'});
    assert.equal(await selected(desktop),'Follicular epithelium');
    // With no reply to the find request yet, the old coordinates must
    // never override the destination in a link copied during navigation.
    await desktop.locator('#stops button').filter({hasText:'Purkinje cells'}).first().click();
    await desktop.click('#copyLink');
    const locating=new URL(await desktop.evaluate(()=>window.copied));
    assert.equal(locating.hash,'#tour=extended&stop=purkinje-cells');

    await hash('case=gbm&plane=coronal&x=-26.81&y=46.66&zoom=40');
    await at(desktop,'gbm',[-26810,46660,0.25]);
    await hash('case=gbm&finding=pseudopalisading');
    await at(desktop,'gbm',[-26810,46660]);
    assert.equal(await selected(desktop),'Pseudopalisading');
    const desktopScale=(await read(desktop))[2];
    await desktop.click('#sexsw [data-sex="1"]');
    await desktop.click('#labelToggle');
    await desktop.click('#showNormal');
    await updated({case:'gbm',finding:'pseudopalisading',sex:'male',labels:'0',normal:'1'});
    const length=await desktop.evaluate(()=>history.length);
    await desktop.click('#obj [data-m="40"]');
    await at(desktop,'',[-26810,46660,0.25]);
    await desktop.mouse.move(500,360);await desktop.mouse.down();
    await desktop.mouse.move(553,344);await desktop.mouse.up();
    const position=[-26823.25,46664,0.25];
    await at(desktop,'',position);
    await updated({x:-26.82325,y:46.664,zoom:40});
    assert.equal(await desktop.evaluate(()=>history.length),length);
    await desktop.click('#copyLink');
    const link=await desktop.evaluate(()=>window.copied);
    assert.equal(link,desktop.url());
    assert.ok(link.startsWith(url+'#'));
    await hash('case=unknown&finding=%E0&x=NaN&y=1e999&zoom=-1');
    assert.ok((await read(desktop)).every(Number.isFinite));
    await hash('plane=transverse&x=66&y=24&zoom=10');
    await at(desktop,'',[66000,24000,1]);
    assert.equal((await desktop.evaluate(()=>histo.mode()))[1],2);
    // A rejected clipboard write must leave a selectable link.
    await desktop.evaluate(()=>window.denyCopy=true);
    await desktop.click('#copyLink');
    const input=desktop.locator('#linkText');
    await input.waitFor();
    assert.ok(await input.evaluate(el=>el.readOnly));
    assert.equal(await input.inputValue(),desktop.url());
    await desktop.click('#linkDialog button');
    assert.ok(await input.isHidden());
    await desktop.close();

    const phone=await page(true);
    await phone.goto(link);
    await at(phone,'',position);
    assert.equal(await selected(phone),'Pseudopalisading');
    assert.deepEqual(await phone.evaluate(()=>histo.mode()),[1,0]);
    assert.ok(await phone.locator('#quickLabels').isHidden());
    assert.equal(await phone.getAttribute('#labelToggle','aria-pressed'),'false');
    assert.equal(await phone.getAttribute('#showNormal','aria-pressed'),'true');
    const field=async(id,radius=12)=>{
      // Allow a new draw to refresh the tile counters after a case switch.
      await phone.evaluate(()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve))));
      await phone.waitForFunction(id=>histo.pathology()===id&&!histo.pending()&&histo.tiles(),id,{timeout:120000});
      return phone.evaluate(r=>{
        const c=document.querySelector('#view');
        return [...c.getContext('2d').getImageData(c.width/2-r,c.height/2-r,2*r,2*r).data]
      },radius)
    };
    // Matched diagnoses offer the whole group and its normal reference.
    const choices=phone.locator('#quickChoices');
    const openChoices=async()=>{
      const current=await phone.evaluate(()=>histo.pathology());
      await phone.tap('#quickCase');
      await choices.waitFor();
      assert.equal(await phone.getAttribute('#quickCase','aria-expanded'),'true');
      assert.equal(await choices.locator('[aria-pressed=true]').getAttribute('data-compare'),current)
    };
    const choose=async(id,position)=>{
      await openChoices();
      await choices.locator('[data-compare="'+id+'"]').tap();
      assert.ok(await choices.isHidden());
      await at(phone,id,position)
    };
    const original=await field('');
    assert.equal(await phone.getAttribute('#quickCase','aria-expanded'),'false');
    await choose('gbm',position);
    assert.notDeepEqual(await field('gbm'),original);
    await phone.tap('#next');
    await at(phone,'gbm',[-26321,46595]);
    assert.equal(await selected(phone),'Microvascular proliferation');
    // A named finding should reframe its subject on a narrow screen.
    // The exact field above retained the desktop magnification.
    await phone.tap('#prev');
    await at(phone,'gbm',[-26810,46660]);
    assert.ok((await read(phone))[2]>desktopScale);
    await phone.tap('#copyLink');
    const named=new URLSearchParams(new URL(await phone.evaluate(()=>window.copied)).hash.slice(1));
    assert.equal(named.get('finding'),'pseudopalisading');
    assert.ok(!named.has('x')&&!named.has('y')&&!named.has('zoom'));
    // A case on its own needs only one tap to Normal and one back.
    await phone.goto(url+'#case=med&finding=homer-wright-rosette');
    await at(phone,'med',[42050,126070]);
    assert.equal(await phone.getAttribute('#quickCase','aria-expanded'),null);
    const rosette=await read(phone),tumor=await field('med');
    await phone.tap('#quickCase');await at(phone,'',rosette);
    assert.notDeepEqual(await field(''),tumor);
    await phone.tap('#quickCase');await at(phone,'med',rosette);
    assert.deepEqual(await field('med'),tumor);
    await phone.goto(url+'#case=uip&finding='+base.id);
    await at(phone,'uip',[base.x*1000,base.y*1000]);
    const chest=await read(phone);
    await phone.tap('#hide');await phone.tap('#showOther');
    await at(phone,'nsip',chest);
    await openChoices();
    await phone.keyboard.press('Escape');
    assert.ok(await choices.isHidden());
    await openChoices();
    await phone.touchscreen.tap(20,480);
    assert.ok(await choices.isHidden());
    await at(phone,'nsip',chest);
    await choose('',chest);
    await choose('nsip',chest);
    // A normal reference and the unselected slide both have no pathology.
    // Check the actual worker tiles and probes, including after leaving.
    await phone.goto(placenta.href);
    await at(phone,'',bed);
    assert.deepEqual(await phone.evaluate(()=>histo.mode()),[0,1]);
    const placentalView=await read(phone),decidua=await field('');
    await phone.waitForFunction(()=>document.getElementById('crumb').textContent.includes('Decidua basalis'));
    await choose('accreta',placentalView);
    const contact=await field('accreta');
    assert.notDeepEqual(contact,decidua);
    await phone.waitForFunction(()=>document.getElementById('crumb').textContent.includes('Accreta'));
    await choose('',placentalView);
    assert.deepEqual(await field(''),decidua);
    await phone.tap('#hide');await placentalControls(phone);
    await phone.tap('#comparison [data-compare=increta]');await at(phone,'increta',placentalView);
    assert.notDeepEqual(await field('increta'),contact);
    await choose('',placentalView);
    assert.deepEqual(await field(''),decidua);
    await phone.tap('#hide');await phone.tap('#backCases');
    assert.notDeepEqual(await field(''),decidua);
    for(const finding of Object.keys(regions)){
      await phone.goto(url+'#case=increta&finding='+finding);
      const frame=await visibleBed(phone,'increta',finding);
      await phone.tap('#hide');await phone.tap('#comparison [data-compare=percreta]');
      await at(phone,'percreta',frame);
      await choose('',frame);
    }
    await phone.goto(exactBed.href);
    await at(phone,'',outerWall);
    const serosa=await field('');
    await choose('percreta',outerWall);
    assert.notDeepEqual(await field('percreta'),serosa);
    await phone.tap('#hide');await phone.tap('#comparison [data-compare=increta]');
    await at(phone,'increta',outerWall);assert.deepEqual(await field('increta'),serosa);
    // Compare tissue at the same point in muscle before returning to the villi.
    await phone.goto(url+'#case=invasive-mole&finding=myometrial-invasion');
    const invasion=cases.find(c=>c.id==='invasive-mole').stops.find(s=>s.id==='myometrial-invasion');
    await at(phone,'invasive-mole',[invasion.x*1000,invasion.y*1000]);
    const muscleFrame=await read(phone),invaded=await field('invasive-mole');
    await choose('complete-mole',muscleFrame);
    assert.notDeepEqual(await field('complete-mole'),invaded);
    await choose('invasive-mole',muscleFrame);
    assert.deepEqual(await field('invasive-mole'),invaded);
    // Reopen the stained normal and compare all three moles at the same villus.
    await phone.goto(molar.href);
    const villus=cases.find(c=>c.id==='partial-mole').stops.find(s=>s.id==='p57-villus');
    await at(phone,'',[villus.x*1000,villus.y*1000]);
    // The central syncytial knot is negative in both specimens.
    // Include the adjacent cytotrophoblast nuclei when testing p57.
    const villousField=id=>field(id,48);
    const villusFrame=await read(phone),reference=await villousField('');
    assert.equal(await phone.getAttribute('#quickStains [data-stain=p57]','aria-pressed'),'true');
    await openChoices();
    assert.deepEqual(await choices.locator('[data-compare]').evaluateAll(rows=>rows.map(b=>b.dataset.compare)),
      ['complete-mole','partial-mole','invasive-mole','']);
    await choices.locator('[data-compare=partial-mole]').tap();
    await at(phone,'partial-mole',villusFrame);
    const partial=await villousField('partial-mole');
    await phone.tap('#hide');await placentalControls(phone,moles);
    assert.ok(await phone.locator('#stops').evaluate(el=>el.clientHeight>=90));
    await phone.tap('#close');
    await choose('invasive-mole',villusFrame);
    assert.equal(await phone.evaluate(()=>histo.stain()),'p57');
    await choose('complete-mole',villusFrame);
    assert.equal(await phone.evaluate(()=>histo.stain()),'p57');
    const complete=await villousField('complete-mole');
    assert.notDeepEqual(complete,partial);
    const stain=async(id,count)=>{
      await phone.tap('#quickStain');
      if(count)assert.equal(await phone.locator('#quickStains button:visible').count(),count);
      await phone.tap('#quickStains [data-stain="'+id+'"]');
      assert.ok(await phone.locator('#quickStains').isHidden());
      assert.equal(await phone.evaluate(()=>histo.stain()),id)
    };
    await stain('',2);await at(phone,'complete-mole',villusFrame);
    assert.notDeepEqual(await villousField('complete-mole'),complete);
    await stain('p57');
    await choose('',villusFrame);
    assert.deepEqual(await villousField(''),reference);
    await phone.tap('#hide');await phone.tap('#searchToggle');await phone.fill('#search','partial mole p57 control');
    await phone.press('#search','Enter');
    await visibleBed(phone,'partial-mole','p57-control',decidualControl);
    assert.equal(await phone.evaluate(()=>histo.stain()),'p57');
    await phone.goto(fishLink.href);
    await at(phone,'',fishFrame.slice(0,2));
    const fishView=await read(phone),fishControl=await field('',48);
    await choose('wdlps',fishView);
    assert.equal(await phone.evaluate(()=>histo.stain()),'mdm2-fish');
    assert.notDeepEqual(await field('wdlps',48),fishControl);
    await stain('',5);await at(phone,'wdlps',fishView);
    // Verify the rendered field changes with the stain on real workers.
    // Returning to a cached view must recover precisely the same pixels.
    await phone.goto(stained.href);
    await at(phone,'amyloid',[focus.x*1000,focus.y*1000]);
    const amyFrame=await read(phone),red=await field('amyloid');
    await stain('polarized');
    await at(phone,'amyloid',amyFrame);
    assert.notDeepEqual(await field('amyloid'),red);
    await stain('congo');
    assert.deepEqual(await field('amyloid'),red);
    await stain('kappa');
    const kappa=await field('amyloid');
    await stain('lambda');
    assert.notDeepEqual(await field('amyloid'),kappa);
    await phone.goto(kidney.href);
    const renal=both.stops.find(s=>s.id==='renal-comparison');
    await at(phone,'',[renal.x*1000,renal.y*1000]);
    const renalFrame=await read(phone);
    assert.equal(await phone.getAttribute('#quickStains [data-stain=kappa]','aria-pressed'),'true');
    await choose(both.id,renalFrame);
    assert.equal(await phone.evaluate(()=>histo.stain()),'kappa');
    await phone.tap('#hide');await phone.tap('#comparison [data-compare=myeloma]');
    await at(phone,mm.id,renalFrame);
    await stain('cd138',4);
    await phone.tap('#quickStain');
    assert.ok(await phone.locator('#quickStains .stainScope a').isVisible());
    await phone.tap('#quickStains .stainScope a');
    await at(phone,mm.id,[1000*example.x,1000*example.y,10/example.zoom]);
    assert.ok(await phone.locator('#quickStains').isHidden());
    await stain('');
    assert.ok(await phone.locator('#quickStains .stainScope').evaluate(el=>el.hidden));
    // AFB reveals a rod at the center of this field. Stationary probes
    // and slide labels must refresh when only the stain changes.
    await phone.goto(url+'#case=tb&finding=acid-fast-bacilli');
    await field('tb');
    const namesRod=()=>document.getElementById('crumb').textContent.includes('Acid-fast bacillus');
    await phone.waitForFunction(namesRod);
    await phone.waitForFunction(()=>document.getElementById('annotations').textContent.includes('Acid-fast bacillus'));
    await stain('');
    await phone.waitForFunction(()=>document.getElementById('crumb').textContent.includes('caseous necrosis'));
    await stain('afb');
    await phone.waitForFunction(namesRod);
    await phone.goto(url+'#case=chl&finding=follicle-comparison&stain=pax5');
    await at(phone,'chl',[67771,289423]);
    const lymph=await read(phone);
    await stain('pd1',10);
    await phone.tap('#hide');
    assert.ok(await phone.locator('#stops').evaluate(el=>el.clientHeight>=90));
    await phone.tap('#close');
    await choose('nlphl',lymph);
    assert.equal(await phone.evaluate(()=>histo.stain()),'pd1');
    await choose('chl',lymph);
    await phone.goto(url+'#case=reactive&finding=follicle-comparison&stain=ki67');
    await at(phone,'reactive',lymph);
    await choose('fl',lymph);
    assert.equal(await phone.evaluate(()=>histo.stain()),'ki67');
    await openChoices();
    assert.deepEqual(await choices.locator('[data-compare]').evaluateAll(rows=>rows.map(b=>b.dataset.compare)),[...nodes,'']);
    assert.ok(await choices.locator('button').evaluateAll(buttonsFit));
    await choices.locator('[data-compare=mcl]').tap();await at(phone,'mcl',lymph);
    await stain('cd5',10);await choose('sll',lymph);
    assert.equal(await phone.evaluate(()=>histo.stain()),'cd5');
    await stain('cd23');await choose('lpl',lymph);
    assert.equal(await phone.evaluate(()=>histo.stain()),'cd23');
    await stain('lambda',13);await choose('',lymph);
    assert.equal(await phone.evaluate(()=>histo.stain()),'lambda');
    await phone.tap('#hide');await nodeControls(phone);await phone.tap('#close');
    await choose('nmzl',lymph);
    assert.equal(await phone.evaluate(()=>histo.stain()),'');
    // Tapping a lesion of a syndrome closes the menu over the tissue.
    await phone.goto(url+'#case=nf2&finding=arachnoid-attachment');
    await at(phone,'nf2',[]);
    const dura=await read(phone);
    await phone.tap('#hide');
    await phone.locator('#stops .related').scrollIntoViewIfNeeded();
    assert.ok(await phone.locator('#stops .related a').evaluateAll(a=>a.every(e=>e.offsetHeight>=28&&e.getBoundingClientRect().right<=innerWidth)));
    await phone.tap('#stops [data-related=meningioma]');
    await at(phone,'meningioma',dura);
    assert.ok(await phone.locator('#side').isHidden());
    // The myeloid comparison list must still fit a narrow screen.
    await phone.goto(url+'#case=pv&finding=megakaryocyte');
    await at(phone,'pv',marrowFrame.slice(0,2));
    await openChoices();
    const buttons=choices.locator('[data-compare]');
    assert.deepEqual(await buttons.evaluateAll(rows=>rows.map(b=>b.dataset.compare)),
      ['pv','et','pre-pmf','pmf','cml','']);
    assert.ok(await buttons.evaluateAll(buttonsFit));
    assert.deepEqual(errors,[]);
    console.log('Share links passed for cases, findings, tours, exact fields and mobile comparison.');
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
