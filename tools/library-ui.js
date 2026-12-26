// Supplement the viewer catalogue in memory. The test opens real cases only.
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
    await pg.selectOption('#systemChoice','Endocrine');await pg.selectOption('#typeChoice','Tumors');
    await filter.fill('ptc');await filter.press('Enter');
    await pg.waitForFunction(()=>histo.pathology()==='ptc');
    await pg.click('#backCases');
    // The exact match comes first, then the variant whose name contains it.
    assert.deepEqual(await rows.evaluateAll(a=>a.map(e=>e.dataset.case)),['ptc','fvptc']);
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
    assert.deepEqual(errors,[]);
    console.log('Library filters and paged search passed with 1,000 extra cases.')
  }finally{await b.close()}
})();
