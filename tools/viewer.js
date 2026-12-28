// The built viewer, with distinguishable tiles and control over when they arrive.
// Run with CHROME=/path/to/chromium node tools/viewer.js after building.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT,stops,engine}=require('./lib.js');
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
            if(q.samples)data.samples=Array(q.samples.length/2).fill(['Glass','',true]);
            else if(q.find)data.loc=[q.x,q.y];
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
    await pg.evaluate(()=>{const menu=document.getElementById('tourChoice');menu.value='extended';menu.dispatchEvent(new Event('change'))});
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

    // Fit can put the screen centre on the stage. Check each initial objective
    // against the real tissue as well as the stub tiles that reach the screen.
    const E=engine(),objective=m=>pg.locator('#obj [data-m="'+m+'"]').click();
    const position=async()=>{
      await pg.waitForFunction(()=>!histo.flying()&&!histo.pending());
      return pg.evaluate(()=>histo.view())};
    const checkField=async(pl,part)=>{
      await objective(10);
      const [x,y,s]=await position();
      assert.ok(Math.abs(s-1)<1e-6);
      assert.deepEqual(await centre(),pink);
      E.setPlane(pl);
      for(const sex of [0,1]){E.setSex(sex);assert.equal(E.identify(x,y,s).part,part)}
      return [x,y]};
    const first=await checkField(0,'Islet of Langerhans');
    await pg.keyboard.press('ArrowLeft');
    assert.equal(await pg.textContent('#count'),tour.length+' / '+tour.length);
    await pg.keyboard.press('Space');
    assert.equal(await pg.textContent('#count'),'1 / '+tour.length);
    const fit=await position();
    // Compound key presses before the next frame, including a change of direction.
    await pg.evaluate(()=>{for(const key of ['+','=','-'])dispatchEvent(new KeyboardEvent('keydown',{key}))});
    const close=(v,w)=>v.forEach((n,i)=>assert.ok(Math.abs(n-w[i])<1e-4,v+' vs '+w));
    close(await position(),[...first,fit[2]/2]);
    const sagittal=pg.locator('#plsw [data-pl="1"]');
    await sagittal.focus();await pg.keyboard.press('Space');
    assert.deepEqual(await pg.evaluate(()=>histo.mode()),[0,1]);
    assert.ok(await sagittal.evaluate(b=>b===document.activeElement));
    await checkField(1,'Myocardium');
    await pg.keyboard.press('v');await checkField(2,'Transverse pontine fibres');
    // Change objective mid-flight to a chosen point. It must stay the target.
    const idx=tour.findIndex(s=>s.t==='Thyroid');
    await pg.evaluate(i=>{
      document.querySelectorAll('#stops button')[i].click();
      document.querySelector('#obj [data-m="40"]').click()},idx);
    close(await position(),[tour[idx].x*1000,tour[idx].y*1000,0.25]);
    await pg.mouse.move(550,310);await pg.mouse.down();await pg.mouse.move(650,310);await pg.mouse.up();
    await objective(20);
    close(await position(),[tour[idx].x*1000-25,tour[idx].y*1000,0.5]);

    // The line across the thigh on the coronal slide opens the muscle cut across, and the name of that section leads back. The levels of the
    // brainstem and cord are marked on the sagittal slide alone.
    const marks=()=>pg.evaluate(()=>[...document.querySelectorAll('#lv button')].filter(b=>!b.hidden).map(b=>b.textContent)),
      follow=async(name,plane,organ)=>{
        await pg.locator('#lv button',{hasText:new RegExp('^'+name+'$')}).evaluate(b=>b.click());
        const [x,y,s]=await position();assert.deepEqual(await pg.evaluate(()=>histo.mode()),[0,plane]);
        E.setSex(0);E.setPlane(plane);if(organ)assert.equal(E.identify(x,y,s).organ,organ)};
    await stop('Thigh muscles');await frames();assert.deepEqual(await marks(),['Vastus lateralis']);
    await follow('Vastus lateralis',2,'Vastus lateralis · cut across');
    // (The names show together on the whole slide.)
    const whole='Brainstem, cord and muscle, cut across';
    await stop(whole);await frames();assert.equal((await marks()).length,8);
    await follow('Muscle',0,'Vastus lateralis');
    await stop(whole);await frames();await follow('Pons',1);
    await frames();assert.ok((await marks()).includes('Pons')&&!(await marks()).includes('Vastus lateralis'));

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
    // The bottom bar must not cover the last tour button on a short screen.
    for(const [width,height] of [[320,568],[720,360]]){
      await pg.setViewportSize({width,height});
      if(!await pg.isVisible('#side'))await pg.click('#hide');
      await pg.locator('#stops button').last().click({timeout:3000});
      assert.equal(await pg.textContent('#count'),tour.length+' / '+tour.length)}
    // At 1.5 µm per CSS pixel on a 6K display, the finer candidate
    // used to request 888 visible tiles for a plan with only 675 slots.
    // Withhold tile replies to count the entire visible set.
    const wide=await b.newPage({viewport:{width:3072,height:1920},deviceScaleFactor:2,reducedMotion:'reduce'});
    await wide.addInitScript(()=>{
      Object.defineProperties(navigator,{hardwareConcurrency:{value:16},deviceMemory:{value:8}});
      window.pool=[];
      window.Worker=class{
        constructor(){pool.push(this)}
        postMessage(){}
        terminate(){this.stopped=true}
      }
    });
    await wide.route(url,r=>r.fulfill({path:path.join(ROOT,'index.html')}));
    await wide.goto(url);
    assert.equal(await wide.evaluate(()=>histo.workers()),3);
    await wide.selectOption('#tourChoice','extended');
    await wide.locator('#stops button').nth(tour.findIndex(s=>s.t==='Cortical layers')).evaluate(b=>b.click());
    await wide.waitForFunction(()=>!histo.flying()&&histo.pending()>0);
    const [need,limit]=await wide.evaluate(()=>[histo.pending(),Math.round(histo.room()[0]*0.75)]);
    assert.ok(need<=limit,need+' visible tiles for '+limit+' slots');
    // A failed worker releases its engine. The others stay available.
    assert.deepEqual(await wide.evaluate(()=>{
      pool[0].onerror();
      return [pool[0].stopped,histo.workers()]
    }),[true,2]);
    await wide.setViewportSize({width:960,height:540});
    await wide.waitForFunction(()=>histo.room()[0]===240);
    await wide.close();
    // A missing memory hint must not enable a worker per CPU. A later
    // constructor failure must not strand the workers that did start.
    const laptop=await b.newPage();
    await laptop.addInitScript(()=>{
      Object.defineProperties(navigator,{hardwareConcurrency:{value:32},deviceMemory:{value:undefined}});
      window.started=0;
      window.Worker=class{
        constructor(){if(++started===3&&location.hash==='#limited')throw Error('worker limit')}
        postMessage(){}
      }
    });
    await laptop.route(url,r=>r.fulfill({path:path.join(ROOT,'index.html')}));
    await laptop.goto(url);
    assert.equal(await laptop.evaluate(()=>histo.workers()),3);
    await laptop.goto(url+'#limited');
    await laptop.reload();
    assert.equal(await laptop.evaluate(()=>histo.workers()),2);
    await laptop.close();
    assert.deepEqual(errors,[]);
    console.log('Viewer passed for objectives, level markers, keyboard controls, anatomy switches, late replies, shared tiles, background draws and low-memory workers');
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
