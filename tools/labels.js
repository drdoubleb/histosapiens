// Delay only the tissue labels. A redraw of the same point must accept the outstanding reply.
// A move or a change of anatomy must discard it and ask for the latest point.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT,stops}=require('./lib.js');
(async()=>{
  const b=await browser();
  try{
    const phone={width:390,height:844};
    const pg=await b.newPage({viewport:phone,hasTouch:true,reducedMotion:'reduce'}),errors=[];
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.addInitScript(()=>{
      // The real viewer schedules the questions. Hold each one until the test chooses to answer it.
      window.questions=[];
      window.Worker=class{
        postMessage(q){
          if(q.x===undefined||q.find)return;
          const answer=(organ,part,projected)=>this.onmessage({data:{id:q.id,organ,part,projected}});
          if(!window.live)return questions.push({q,answer});
          // Distinct tissue on each side of the centre, with glass at the left edge.
          const [x,,s]=histo.view(),dx=(q.x-x)/s;
          if(dx<-300)answer('Glass');
          else if(dx>300)answer('Pons','Abducens nucleus','Abducens nucleus');
          else answer('Kidney',dx<0?'Glomerulus':'Proximal tubule')}
      };
    });
    const url='http://localhost/index.html';
    await pg.route(url,r=>r.fulfill({path:path.join(ROOT,'index.html')}));
    await pg.goto(url);
    await pg.evaluate(()=>{const menu=document.getElementById('tourChoice');menu.value='extended';menu.dispatchEvent(new Event('change'))});
    const tour=stops(),stop=async title=>{
      const index=tour.findIndex(s=>s.t===title);
      assert.ok(index>=0,title);
      await pg.evaluate(i=>document.querySelectorAll('#stops button')[i].click(),index);
      await pg.waitForFunction(()=>!histo.flying());
      return tour[index]};
    const pending=()=>pg.evaluate(()=>questions.map(a=>a.q));
    const answer=async label=>{
      await pg.evaluate(s=>questions.shift().answer(s),label);
      return pg.textContent('#crumb')};
    const kidney=await stop('Kidney');
    // The opening overview also has a question in flight.
    await answer('Overview');
    const [q]=await pending();
    assert.ok(Math.abs(q.x-kidney.x*1000)<1);
    // Repeated requests for the centre use the same 90 ms timer as incoming tiles.
    for(let i=0;i<2;i++)await pg.evaluate(()=>new Promise(resolve=>{
      document.querySelector('#view').dispatchEvent(new PointerEvent('pointerleave'));
      setTimeout(resolve,150)}));
    assert.equal(await answer('Kidney'),'Kidney');
    assert.equal((await pending()).length,0);
    await stop('Adrenal gland');
    const cortex=await stop('Adrenal cortex');
    assert.equal((await pending()).length,1);
    assert.notEqual(await answer('Previous stop'),'Previous stop');
    const [current]=await pending();
    assert.ok(Math.abs(current.x-cortex.x*1000)<1&&Math.abs(current.y-cortex.y*1000)<1);
    assert.equal(await answer('Cortex'),'Cortex');
    await stop('Uterus');
    await pg.evaluate(()=>document.querySelector('#sexsw [data-sex="1"]').click());
    assert.notEqual(await answer('Uterus'),'Uterus');
    assert.equal((await pending())[0].sex,1);
    assert.equal(await answer('Current anatomy'),'Current anatomy');

    const inspect=pg.locator('#inspect:not([hidden])'),pin=pg.locator('#inspect.pinned:not([hidden])');
    const expectName=async(el,name)=>el.filter({hasText:name}).waitFor({state:'attached',timeout:3000});
    const hidden=()=>inspect.waitFor({state:'detached',timeout:3000});
    const mouse=pg.mouse,key=k=>pg.keyboard.press(k);
    const resize=async size=>{
      await pg.setViewportSize(size);
      await pg.waitForFunction(w=>document.getElementById('view').width===w,size.width)};
    await resize({width:1100,height:720});
    // Hold the point selected by a click, switch anatomy, then deliver the stale reply.
    await mouse.click(700,280);
    await pg.waitForFunction(()=>questions.length);
    const [click]=await pending(),[x,y,s]=await pg.evaluate(()=>histo.view());
    assert.ok(Math.hypot(click.x-x-150*s,click.y-y+80*s)<0.01);
    await key('s');
    await pg.evaluate(()=>{window.live=true});
    assert.notEqual(await answer('Old point'),'Old point');
    await hidden();

    await mouse.move(400,280);await expectName(inspect,'Glomerulus');
    assert.equal(await pin.count(),0);
    assert.match(await pg.textContent('#crumb'),/Kidney.*Glomerulus/);
    // Pin the exact same point as the hover, without moving another pixel.
    await mouse.click(400,280);await expectName(pin,'Glomerulus');
    await mouse.move(710,340);await expectName(pin,'Glomerulus');
    await mouse.click(710,340);await expectName(pin,'Proximal tubule');
    // A pin moves with the tissue when the user drags the slide.
    await mouse.move(400,300);await mouse.down();await mouse.move(365,300);await mouse.up();
    await expectName(pin,'Proximal tubule');
    const marker=await pin.boundingBox();
    assert.ok(Math.abs(marker.x-675)<1&&Math.abs(marker.y-340)<1);
    await key('Escape');await hidden();
    // Do not let a delayed hover reply label the next click.
    await pg.evaluate(()=>{window.live=false});
    await mouse.move(421,230);
    await pg.waitForFunction(()=>questions.length);
    await mouse.click(715,370);
    await pg.evaluate(()=>{window.live=true});
    assert.notEqual(await answer('Old hover'),'Old hover');
    await expectName(pin,'Proximal tubule');
    await key('Escape');await hidden();
    await mouse.move(910,340);await expectName(inspect,'Abducens nucleus');
    assert.match(await inspect.textContent(),/projected/i);
    await mouse.click(110,310);await hidden();
    await key('a');
    await mouse.move(400,330);
    await expectName(pg.locator('#crumb'),'Glomerulus');
    assert.equal(await inspect.count(),0);
    await mouse.down();await mouse.move(470,330);await mouse.up();
    assert.equal(await pin.count(),0);

    // A real tap sends pointerleave after pointerup. The selected label must survive.
    await resize(phone);
    const tap=(x,y)=>pg.touchscreen.tap(x,y);
    const fits=()=>pg.evaluate(()=>{
      const a=document.getElementById('inspectCard').getBoundingClientRect();
      return a.left>=0&&a.right<=innerWidth&&a.top>=0&&a.bottom<=innerHeight&&
        ['hide','quickCase','quickStain','where'].every(id=>{
          const b=document.getElementById(id).getBoundingClientRect();
          return a.right<=b.left||a.left>=b.right||a.bottom<=b.top||a.top>=b.bottom
        })
    });
    await tap(24,100);await expectName(pin,'Glomerulus');
    assert.ok(await fits());
    await tap(359,650);await expectName(pin,'Proximal tubule');
    assert.ok(await fits());
    await pg.locator('#dismissInspect').tap();await hidden();
    await key('a');
    const scale=()=>pg.evaluate(()=>histo.view()[2]);
    const before=await scale();
    // The viewer requires the second tap within 360 ms. Keep real browser
    // taps, but keep the delay between Playwright commands out of the gesture.
    await pg.evaluate(()=>{
      const now=performance.now();
      performance.now=()=>now
    });
    try{
      await tap(105,350);
      await pg.evaluate(()=>{
        const next=performance.now()+120;
        performance.now=()=>next
      });
      await tap(105,350)
    }finally{await pg.evaluate(()=>{delete performance.now})}
    await pg.waitForFunction(s=>!histo.flying()&&histo.view()[2]<s,before);
    await hidden();
    // Neither the second finger nor the last finger up may create a selection.
    const zoom=await scale();
    await pg.evaluate(()=>{
      const send=(type,pointerId,clientX)=>document.getElementById('view').dispatchEvent(
        new PointerEvent('pointer'+type,{pointerType:'touch',pointerId,clientX,clientY:325}));
      send('down',21,100);send('down',22,240);send('move',22,300);send('up',22,300);send('up',21,100)
    });
    assert.ok(await scale()<zoom);
    assert.equal(await pin.count(),0);
    assert.deepEqual(errors,[]);
    console.log('Labels passed for stationary views, tour and anatomy changes, hover, clicks, taps and zoom gestures');
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
