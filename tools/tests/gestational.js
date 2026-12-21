// CHROME=/path/to/chromium node tools/tests/gestational.js
// Exercise the real case controls, search and shared links before any tiles arrive.
const {browser,ROOT}=require('../lib.js'),assert=require('node:assert/strict');
(async()=>{
  const b=await browser(),url='http://localhost/index.html',errors=[];
  async function open(phone,link){
    const pg=await b.newPage({viewport:phone?{width:360,height:640}:{width:1100,height:720},
      isMobile:phone,hasTouch:phone,reducedMotion:'reduce'});
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.route('**/*',r=>r.request().url()===url?r.fulfill({path:ROOT+'/index.html'}):r.abort());
    await pg.addInitScript(()=>{
      Object.defineProperty(navigator,'clipboard',{value:{writeText:async text=>{window.copied=text}}});
      // Record the reference specimen sent to the rendering worker.
      window.Worker=class{postMessage(q){if(q.w)window.overview=q.path}}
    });
    await pg.goto(link);
    return pg
  }
  async function field(pg,id,stain='',expected){
    await pg.waitForFunction(id=>window.histo&&histo.pathology()===id&&!histo.flying(),id);
    assert.deepEqual(await pg.evaluate(()=>[histo.mode(),histo.stain()]),[[0,1],stain]);
    const view=await pg.evaluate(()=>histo.view());
    if(expected)assert.deepEqual(view,expected);
    return view
  }
  try{
    const chorio='chorioamnionitis',desktop=await open(false,url+'#case='+chorio);
    const membranes=await field(desktop,chorio);
    assert.equal(await desktop.textContent('#showNormal'),'Normal placenta');
    await desktop.click('#showNormal');await field(desktop,'','',membranes);
    assert.equal(await desktop.evaluate(()=>window.overview),'placenta');
    await desktop.click('#showCase');await field(desktop,chorio,'',membranes);
    for(const [query,id] of [['ETT','ett'],['PSTT','pstt'],['funisitis',chorio],
      ['PSN','psn'],['choriocarcinoma','choriocarcinoma'],['EPS','eps']]){
      await desktop.fill('#search',query);
      assert.match(await desktop.textContent('#results [aria-selected=true] .region'),/Pathology/,query);
      await desktop.press('#search','Enter');
      await field(desktop,id)
    }
    const buttons=desktop.locator('#comparison button:visible');
    assert.deepEqual(await buttons.allTextContents(),['EPS','PSTT','ETT','PSN','Choriocarcinoma','Normal']);
    assert.ok(await buttons.evaluateAll(bs=>{
      const panel=bs[0].parentElement;
      return panel.scrollWidth<=panel.clientWidth&&bs.every(b=>b.scrollWidth<=b.clientWidth)&&
        bs[0].offsetTop===bs[2].offsetTop&&bs[3].offsetTop===bs[5].offsetTop&&bs[2].offsetTop<bs[3].offsetTop
    }),'all six choices fit in two rows');
    for(const marker of ['hpl','ki67','hcg','p63']){
      await desktop.goto(url+'#case=eps&finding='+marker);
      await desktop.waitForFunction(m=>histo.stain()===m,marker);
      const frame=await field(desktop,'eps',marker);
      for(const id of ['pstt','psn','choriocarcinoma','ett','']){
        await desktop.click(id?'#comparison [data-compare='+id+']':'#showNormal');
        await field(desktop,id,marker,frame)
      }
    }
    // An explicit H&E override at a guided p63 finding must survive reopening
    // on the normal side, with the selected comparison and named field intact.
    await desktop.click('#stains [data-stain=""]');
    await desktop.click('#copyLink');
    const manual=await desktop.evaluate(()=>window.copied);
    assert.equal(new URL(manual).hash,'#case=ett&finding=p63&normal=1&stain=he');
    await desktop.close();
    const phone=await open(true,manual),frame=await field(phone,'');
    assert.equal(await phone.getAttribute('#quickStains [data-stain=""]','aria-pressed'),'true');
    let marker='';
    for(const id of ['ett','eps','pstt','psn','choriocarcinoma','','ett']){
      await phone.tap('#quickCase');
      assert.deepEqual(await phone.locator('#quickChoices button').evaluateAll(bs=>bs.map(b=>b.dataset.compare)),
        ['eps','pstt','ett','psn','choriocarcinoma','']);
      await phone.tap('#quickChoices [data-compare="'+id+'"]');
      await field(phone,id,marker,frame);
      if(!marker){await phone.tap('#quickStains [data-stain=p63]');marker='p63'}
    }
    // A fresh visit to that finding through the tour selects p63 again.
    await phone.tap('#quickStains [data-stain=""]');
    await phone.tap('#prev');await phone.tap('#next');
    await field(phone,'ett','p63',frame);
    await phone.tap('#hide');
    assert.ok(await phone.locator('#stops').evaluate(el=>{
      const list=el.getBoundingClientRect(),current=el.querySelector('[aria-current=true]').getBoundingClientRect();
      const middle=(current.top+current.bottom)/2;
      return el.clientHeight>=90&&list.top<=middle&&middle<=list.bottom
    }),'selected finding must be readable on a short phone screen');
    await phone.tap('#close');
    await phone.setViewportSize({width:320,height:568});
    await phone.goto(url+'#case=choriocarcinoma&finding=hcg');
    const hcg=await field(phone,'choriocarcinoma','hcg');
    assert.equal(await phone.getAttribute('#quickStains [data-stain=hcg]','aria-pressed'),'true');
    assert.ok(await phone.locator('#quickCase').evaluate(el=>{
      const r=el.getBoundingClientRect();
      return el.scrollWidth<=el.clientWidth&&r.right<=innerWidth&&r.bottom<=document.querySelector('#quickStains').getBoundingClientRect().top
    }),'the full diagnosis fits beside the phone controls');
    await phone.tap('#hide');
    assert.ok(await phone.locator('#stops').evaluate(el=>{
      const list=el.getBoundingClientRect(),title=el.querySelector('[aria-current=true] .t').getBoundingClientRect();
      return list.top-1<=title.top&&title.bottom<=list.bottom
    }),'a long finding opens at its title');
    await phone.tap('#close');
    await phone.tap('#quickCase');
    await phone.tap('#quickChoices [data-compare=psn]');
    await field(phone,'psn','hcg',hcg);
    // Run the old stain's delayed write after navigation starts, before
    // the browser delivers hashchange. It must leave the new link intact.
    const next='#case=choriocarcinoma&finding=ki67';
    assert.equal(await phone.evaluate(hash=>{
      const timer=window.setTimeout;
      let save;
      try{
        window.setTimeout=(fn,ms,...args)=>{
          if(ms===250){save=fn;return 0}
          return timer(fn,ms,...args)
        };
        document.querySelector('#quickStains [data-stain=""]').click()
      }finally{window.setTimeout=timer}
      location.hash=hash;
      save();
      return location.hash
    },next),next);
    await field(phone,'choriocarcinoma','ki67');
    assert.deepEqual(errors,[]);
    console.log('Gestational case search, normal placenta, matched fields, stains, links and phone comparisons passed.')
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
