// CHROME=/path/to/chromium node tools/tests/performance.js
// Drive the built viewer. Hold tiles to exercise a live change of worker pool.
const {browser,ROOT}=require('../lib.js'),assert=require('node:assert/strict'),path=require('node:path');
(async()=>{
  const b=await browser(),url='http://localhost/index.html',errors=[];
  async function open(cores,memory){
    const pg=await b.newPage({viewport:{width:1280,height:800},reducedMotion:'reduce'});
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.route('**/*',r=>r.request().url()===url?r.fulfill({path:path.join(ROOT,'index.html')}):r.abort());
    await pg.addInitScript(({cores,memory})=>{
      Object.defineProperties(navigator,{hardwareConcurrency:{value:cores},deviceMemory:{value:memory}});
      const mock=window.mock={pool:[],hold:false,held:[],retried:new Set()};
      window.Worker=class{
        constructor(){mock.pool.push(this)}
        terminate(){this.stopped=true}
        postMessage(q){
          if(this.stopped)throw Error('Work sent to a retired worker');
          const data={id:q.id,key:q.key},reply=()=>this.onmessage?.({data});
          if(q.warm!==undefined){if(!q.prepare)return;data.ready=true}
          else if(q.samples)data.samples=Array(q.samples.length/2).fill(['Glass','',true]);
          else if(q.find)data.loc=[q.x,q.y];
          else if(q.n||q.w)data.buf=new ArrayBuffer(4*(q.n?q.n*q.n:q.w*q.h));
          else data.organ='Placenta';
          if(q.n&&mock.hold){mock.held.push({worker:this,key:q.key,reply});return}
          if(q.n&&mock.held.some(j=>j.worker.stopped&&j.key===q.key))mock.retried.add(q.key);
          setTimeout(reply,1)
        }
      }
    },{cores,memory});
    await pg.goto(url+'#case=complete-mole&finding=p57-villus&stain=he');
    return pg
  }
  try{
    const pg=await open(12,8),toggle=pg.locator('#performance');
    const settled=()=>pg.waitForFunction(()=>histo.tiles()&&!histo.flying()&&!histo.pending()&&!histo.queued());
    const field=()=>pg.evaluate(()=>[histo.view(),histo.mode(),histo.pathology(),histo.stain()]);
    const mode=async on=>{
      assert.equal(await toggle.getAttribute('aria-checked'),String(on));
      assert.deepEqual(await pg.evaluate(()=>[histo.workers(),histo.room()[0],mock.pool.filter(w=>!w.stopped).length]),
        on?[6,600,6]:[3,240,3])
    };
    await settled();await mode(false);
    assert.equal(await toggle.getAttribute('role'),'switch');
    assert.equal(await toggle.getAttribute('aria-describedby'),'performanceHint');
    assert.match(await toggle.getAttribute('title'),/memory/i);
    assert.ok(await pg.locator('#performanceHint').isHidden());
    const he=await field();
    // Change back before the new workers finish loading the section.
    const preparing=await toggle.evaluate(el=>{
      el.click();const hint=document.getElementById('performanceHint').textContent;
      el.click();return hint
    });
    assert.match(preparing,/Preparing/);await mode(false);
    await toggle.click();await mode(true);
    await pg.waitForFunction(()=>document.getElementById('performanceHint').textContent==='6 workers · 150 MiB cache');
    assert.match(await toggle.getAttribute('title'),/6 workers · 150 MiB cache/);
    assert.ok(await pg.locator('#performanceHint').isHidden());
    assert.deepEqual(await field(),he);
    // Both sets of workers have unfinished p57 tiles when switching back.
    await pg.evaluate(()=>{mock.hold=true});
    await pg.click('#stains [data-stain=p57]');
    await pg.waitForFunction(()=>mock.held.length===6);
    const stained=await field();
    assert.deepEqual(stained.slice(2),['complete-mole','p57']);
    await toggle.press('Space');await mode(false);
    await pg.evaluate(()=>{
      // Even a late reply from a terminated worker must not claim the tile.
      mock.hold=false;
      for(const j of mock.held)if(j.worker.stopped)j.reply();
      for(const j of mock.held)if(!j.worker.stopped)j.reply()
    });
    await settled();
    assert.equal(await pg.evaluate(()=>mock.retried.size),3);
    assert.deepEqual(await field(),stained);
    await toggle.click();await mode(true);
    // Fill beyond the standard limit, then reclaim space without moving.
    const tiles=()=>pg.evaluate(()=>histo.tiles()-histo.room()[1]);
    for(const objective of [10,1,20]){
      await pg.click('#obj [data-m="'+objective+'"]');await settled();
      if(await tiles()>240)break
    }
    assert.ok(await tiles()>240);
    const zoomed=await field();
    await toggle.click();await mode(false);await settled();
    assert.ok(await tiles()<=240);
    assert.deepEqual(await field(),zoomed);
    await toggle.click();await mode(true);
    await pg.reload();await mode(false);
    // A long stain note on a short laptop screen must leave room for findings.
    await pg.setViewportSize({width:1024,height:580});
    await pg.evaluate(()=>{location.hash='case=myeloma-al&stain=congo'});
    await pg.waitForFunction(()=>histo.pathology()==='myeloma-al'&&histo.stain()==='congo');
    assert.ok(await pg.locator('#stops').evaluate(el=>el.clientHeight>=72));
    await toggle.click();await mode(true);
    await pg.setViewportSize({width:760,height:800});
    await toggle.waitFor({state:'hidden'});
    await pg.waitForFunction(()=>histo.workers()===3&&histo.room()[0]===200);
    await pg.close();
    for(const [cores,memory,limit] of [[5,8,4],[12,2,2]]){
      const limited=await open(cores,memory);
      await limited.click('#performance');
      assert.deepEqual(await limited.evaluate(()=>[histo.workers(),histo.room()[0]]),[limit,600]);
      await limited.close()
    }
    assert.deepEqual(errors,[]);
    console.log('Performance switch passed for held tiles, worker limits, preserved fields, reload and narrow screens.')
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
