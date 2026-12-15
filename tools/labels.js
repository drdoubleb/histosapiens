// Delay only the tissue labels. A redraw of the same point must accept the outstanding reply.
// A move or a change of anatomy must discard it and ask for the latest point.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT,stops}=require('./lib.js');
(async()=>{
  const b=await browser();
  try{
    const pg=await b.newPage({viewport:{width:390,height:844},reducedMotion:'reduce'}),errors=[];
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.addInitScript(()=>{
      // The real viewer schedules the questions. Hold each one until the test chooses to answer it.
      window.questions=[];
      window.Worker=class{
        postMessage(q){
          if(q.x!==undefined&&!q.find)questions.push({q,answer:organ=>this.onmessage({data:{id:q.id,organ}})})}
      };
    });
    const url='http://localhost/index.html';
    await pg.route(url,r=>r.fulfill({path:path.join(ROOT,'index.html')}));
    await pg.goto(url);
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
    assert.deepEqual(errors,[]);
    console.log('Labels passed for stationary views, tour changes and anatomy changes');
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
