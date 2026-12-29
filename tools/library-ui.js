// Supplement the viewer catalogue in memory. The test opens real cases only.
// Also check how auto-play and the title card present a finding.
const assert=require('node:assert/strict'),fs=require('node:fs'),{browser,ROOT}=require('./lib.js');
const html=fs.readFileSync(ROOT+'/index.html','utf8').replace('initLibrary();',`
  for(let i=0;i<1000;i++)cases.push({
    id:'sample-'+i,name:'Specimen '+i,aliases:'zzarchive '+i,short:'Specimen '+i,
    type:'Practice',system:'Archive',stops:[{t:'ZZarchive finding '+i,s:'Test field'}]
  });
  initLibrary();`);
(async()=>{
  const b=await browser();
  try{
    const pg=await b.newPage({viewport:{width:980,height:700},reducedMotion:'reduce'}),errors=[];
    const url='http://localhost/index.html';
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.route('**/*',r=>r.request().url()===url?r.fulfill({body:html,contentType:'text/html'}):r.abort());
    await pg.addInitScript(()=>Object.defineProperty(navigator,'hardwareConcurrency',{value:3}));
    await pg.goto(url,{timeout:120000});await pg.waitForFunction(()=>!!window.histo);
    const rows=pg.locator('#caseList [data-case]'),filter=pg.locator('#caseQuery');
    await pg.click('#pathways');
    assert.ok(await rows.count()<200);
    assert.deepEqual(await pg.locator('#typeChoice option').allTextContents(),
      ['All categories','Tumors','Conditions','Infections','Syndromes','Practice']);
    // A syndrome is found under each system with one of its lesions, and a
    // lesion drawn for a syndrome stands with the others of its system.
    const ids=()=>rows.evaluateAll(a=>a.map(e=>e.dataset.case));
    await pg.selectOption('#typeChoice','Syndromes');
    for(const [system,found] of [['Eye',['nf1']],['Oral cavity',['gorlin','cowden','men2b']],['Breast',['lfs']],['Archive',[]]]){
      await pg.selectOption('#systemChoice',system);assert.deepEqual(await ids(),found,system)
    }
    await pg.click('#resetCases');await pg.selectOption('#typeChoice','Tumors');
    const first=await ids();assert.equal(first.indexOf('mtc'),first.indexOf('acc')+2);
    assert.ok(first.indexOf('cmtc')<first.indexOf('earlycolon'));
    await pg.click('#resetCases');
    await pg.selectOption('#typeChoice','Practice');
    const batch=await rows.count();assert.ok(batch>0&&batch<50);
    assert.equal(await pg.textContent('#caseCount'),'1000 cases');
    await pg.click('#caseList .more');
    assert.equal(await rows.count(),batch*2);
    assert.ok(await rows.nth(batch).evaluate(e=>e===document.activeElement));
    await filter.fill('zzarchive 999');
    assert.equal(await rows.count(),1);assert.equal(await rows.getAttribute('data-case'),'sample-999');
    await pg.selectOption('#systemChoice','Endocrine');
    assert.equal(await rows.count(),0);assert.ok(await pg.isVisible('#caseList .empty'));
    await pg.click('#resetCases');assert.equal(await filter.inputValue(),'');
    // Enter opens the case with the name that was typed, wherever it is listed.
    for(const [query,id] of [['Giant cell tumor of bone','gct'],['Leydig cell tumor','leydig'],['lung cancer','lung'],['medullary','mtc'],['VHL','vhl'],['MEN2A','men2a'],['Cowden','cowden']]){
      await filter.fill(query);await filter.press('Enter');
      assert.equal(await pg.evaluate(()=>histo.pathology()),id,query);
      await pg.click('#backCases')
    }
    await filter.fill('');
    await pg.selectOption('#systemChoice','Endocrine');await pg.selectOption('#typeChoice','Tumors');
    await filter.fill('ptc');await filter.press('Enter');
    await pg.waitForFunction(()=>histo.pathology()==='ptc');
    await pg.click('#backCases');
    // The exact match comes first, then the variant whose name contains it
    // and the cribriform-morular carcinoma, once called a variant (CMV-PTC).
    assert.deepEqual(await ids(),['ptc','fvptc','cmtc']);
    assert.equal(await pg.inputValue('#systemChoice'),'Endocrine');
    assert.equal(await pg.inputValue('#typeChoice'),'Tumors');
    // The global combobox sees both cases and individual findings, even
    // when the library is filtered. Page transitions keep ARIA in sync.
    const search=pg.locator('#search'),results=pg.locator('#results [role=option]');
    const position=()=>search.evaluate(e=>{
      const option=document.getElementById(e.getAttribute('aria-activedescendant'));
      return option?.getAttribute('aria-selected')==='true'?+option.getAttribute('aria-posinset'):0
    });
    await pg.click('#searchToggle');await search.fill('zzarchive');
    const size=await results.count();assert.ok(size>1&&size<50);
    assert.equal(await results.first().getAttribute('aria-setsize'),'2000');
    assert.equal(await position(),1);
    await pg.click('#nextResults');assert.equal(await position(),size+1);
    await search.press('ArrowUp');assert.equal(await position(),size);
    await search.press('ArrowDown');assert.equal(await position(),size+1);
    await pg.click('#prevResults');assert.equal(await position(),1);
    await search.press('ArrowUp');assert.equal(await position(),2000);
    assert.ok(await results.count()<=size);
    await search.press('ArrowDown');assert.equal(await position(),1);
    await search.fill('zzarchive 999');
    assert.equal(await results.count(),2);
    assert.equal(await results.filter({hasText:'Pathology case'}).count(),1);
    assert.equal(await results.filter({hasText:'Finding ·'}).count(),1);
    assert.ok(await pg.isHidden('#resultPages'));await search.press('Escape');
    await pg.setViewportSize({width:360,height:640});
    await pg.click('#resetCases');await filter.fill('tongue SCC');
    await filter.press('ArrowDown');assert.equal(await pg.getAttribute(':focus','data-case'),'tonguescc');
    await pg.keyboard.press('Enter');await pg.waitForFunction(()=>histo.pathology()==='tonguescc');
    // Auto-play stays 4 s longer on a finding than on an ordinary stop, with
    // the title card up for all of the extra time. The clock is simulated and
    // stands still between steps, so a busy machine cannot change either.
    const show=await b.newPage({viewport:{width:980,height:700},reducedMotion:'reduce'});
    show.on('pageerror',e=>errors.push(e.message));
    await show.route('**/*',r=>r.request().url()===url?r.fulfill({body:html,contentType:'text/html'}):r.abort());
    await show.addInitScript(()=>{window.Worker=class{postMessage(){}}});
    await show.clock.install({time:0});await show.clock.pauseAt(1000);
    const until=async wanted=>{
      for(let t=0;t<12000;t+=100){
        if(wanted(await show.evaluate(()=>[document.getElementById('title').classList.contains('on'),document.getElementById('count').textContent])))return t;
        await show.clock.runFor(100)
      }
      assert.fail('auto-play stalled')
    };
    for(const [hash,card,stay] of [['',3400,5200],['#case=mtc',7400,9200]]){
      await show.goto('about:blank');await show.goto(url+hash);
      await show.waitForFunction(()=>!!window.histo);await show.clock.runFor(200);
      await show.keyboard.press('p');await until(([on])=>on);
      const here=await show.textContent('#count');
      const up=await until(([on])=>!on),after=await until(([,count])=>count!==here);
      assert.ok(Math.abs(up-card)<=100,'title card up for '+up+' ms '+hash);
      assert.ok(Math.abs(up+after-stay)<=100,'moved on after '+(up+after)+' ms '+hash);
      await show.keyboard.press('p')
    }
    // The italic ampersand is hard to read in H&E. The card uses an upright one.
    await show.goto(url+'#case=mitochondrial-myopathy&finding=ragged-fibers');
    await show.waitForFunction(()=>histo.pathology()==='mitochondrial-myopathy');
    await show.keyboard.press('h');await show.keyboard.press('ArrowLeft');await show.clock.runFor(500);
    await show.keyboard.press('ArrowRight');await until(([on])=>on);
    assert.equal(await show.textContent('#title .t'),'Ragged red fibers on H&E');
    assert.deepEqual(await show.locator('#title .amp').evaluateAll(a=>a.map(e=>[e.textContent,getComputedStyle(e).fontStyle])),[['&','normal']]);
    assert.deepEqual(errors,[]);
    console.log('Library filters, paged search with 1,000 extra cases, auto-play timing and the title card passed.')
  }finally{await b.close()}
})();
