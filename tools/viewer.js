// The built viewer, with distinguishable tiles and control over when they arrive.
// Run with CHROME=/path/to/chromium node tools/viewer.js after building.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT,stops}=require('./lib.js');
(async()=>{
  const b=await browser();
  try{
    const pg=await b.newPage({viewport:{width:1100,height:620},reducedMotion:'reduce'}),errors=[];
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.addInitScript(()=>{
      Object.defineProperties(navigator,{hardwareConcurrency:{value:12},deviceMemory:{value:2}});
      window.hold=-1;window.delayed=[];window.warms=[];
      // Pink or blue on the slide and overview. Hold the selected anatomy, including its label.
      window.Worker=class{
        postMessage(q){
          if(q.warm!==undefined){warms.push(q.warm);return}
          const reply=()=>{
            const data={id:q.id,key:q.key};
            if(q.find)data.loc=[q.x,q.y];
            else if(q.n||q.w){
              const pixels=new Uint32Array(q.n?q.n*q.n:q.w*q.h);
              pixels.fill(q.sex?0xffee4400:0xff0044ee);data.buf=pixels.buffer}
            else data.organ=q.sex?'Male tissue':'Female tissue';
            setTimeout(()=>this.onmessage({data}),4)};
          if(hold===q.sex)delayed.push(reply);else reply()}
      };
    });
    const url='http://localhost/index.html',tour=stops();
    await pg.route(url,r=>r.fulfill({path:path.join(ROOT,'index.html')}));
    await pg.goto(url);
    const frames=()=>pg.evaluate(()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r()))));
    const settled=async()=>{
      await pg.waitForFunction(()=>histo.tiles()>0&&!histo.flying()&&!histo.pending()&&!histo.queued());
      await frames()};
    const stop=async title=>{
      const i=tour.findIndex(s=>s.t===title);assert.ok(i>=0,title);
      await pg.locator('#stops button').nth(i).evaluate(b=>b.click());
      await pg.waitForFunction(()=>!histo.flying()&&!histo.pending())};
    const centre=()=>pg.evaluate(()=>{
      const c=document.getElementById('view');
      return [...c.getContext('2d').getImageData(c.width/2,c.height/2,1,1).data]});
    const release=()=>pg.evaluate(()=>{hold=-1;for(const reply of delayed.splice(0))reply()});
    const toggle=async sex=>{
      await pg.evaluate(n=>{hold=n},sex);
      await pg.keyboard.press('s');await frames()};
    const pink=[238,68,0,255],blue=[0,68,238,255];
    await settled();
    assert.equal(await pg.evaluate(()=>histo.workers()),2);
    await pg.locator('#plsw [data-pl="1"]').hover();
    await pg.waitForTimeout(350);
    assert.deepEqual(await pg.evaluate(()=>warms),[]);

    // Background arrivals must still advance the readout without repainting the tissue.
    await stop('Uterus');
    const [draws,done,queued]=await pg.evaluate(()=>[histo.drawn(),document.getElementById('done').textContent,histo.queued()]);
    assert.ok(queued>0);await settled();
    assert.equal(await pg.evaluate(()=>histo.drawn()),draws);
    assert.notEqual(await pg.textContent('#done'),done);
    assert.deepEqual(await centre(),pink);
    await toggle(1);
    assert.notDeepEqual(await centre(),pink);
    assert.doesNotMatch(await pg.textContent('#crumb'),/Female/);
    assert.equal(await pg.locator('#stops [aria-current="true"]').count(),0);
    assert.equal(await pg.isVisible('#mini'),false);
    assert.equal(await pg.isVisible('#switching'),true);
    // Switch back before the replies arrive. Late tiles, labels and overview must stay out.
    await pg.keyboard.press('s');await release();await settled();
    assert.deepEqual(await centre(),pink);
    await pg.waitForFunction(()=>document.getElementById('crumb').textContent==='Female tissue');
    assert.equal(await pg.isVisible('#switching'),false);
    await pg.keyboard.press('s');await settled();
    assert.deepEqual(await centre(),blue);
    assert.equal(await pg.isVisible('#mini'),true);
    await stop('Prostatic sinuses');await settled();
    assert.deepEqual(await centre(),blue);
    await toggle(0);assert.notDeepEqual(await centre(),blue);
    await release();await settled();assert.deepEqual(await centre(),pink);

    // A shared field can be shown immediately even with every male reply blocked.
    await stop('Thyroid');await settled();await toggle(1);
    assert.equal(await pg.evaluate(()=>histo.pending()),0);
    assert.deepEqual(await centre(),pink);
    await release();await settled();
    assert.deepEqual(errors,[]);
    console.log('Viewer passed for anatomy switches, late replies, shared tiles, background draws and low-memory workers');
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
