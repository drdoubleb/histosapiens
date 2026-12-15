// The built page in a headless browser with web workers unavailable: it must fall back to drawing on the main thread and still fill the view.
//   node tools/noworker.js [throw|dead]     throw: creating a worker fails;  dead: workers start and then die
// Ends "noworker: missing 0" when every tile of the view was drawn; exits 1 otherwise. Needs playwright (see tools/README.md). About half a minute.
const {browser,PAGE}=require('./lib.js');
(async()=>{const mode=process.argv[2]||'throw',b=await browser(),cx=await b.newContext({viewport:{width:900,height:600}});
  if(mode==='throw')await cx.addInitScript(()=>{window.Worker=function(){throw new Error('workers blocked')}});
  if(mode==='dead')await cx.addInitScript(()=>{const W=window.Worker;window.Worker=function(){return new W('data:text/javascript,throw new Error("boom")')}});
  const pg=await cx.newPage(),errs=[];pg.on('pageerror',e=>errs.push(e.message));
  await pg.goto(PAGE);
  if(process.env.STYLE==='realistic')await pg.click('#stylesw [data-style="1"]');
  await pg.waitForTimeout(9000);
  const m0=await pg.evaluate(()=>histo.pending());
  console.log(mode,'| workers',await pg.evaluate(()=>histo.workers()),'| tiles',await pg.evaluate(()=>histo.tiles()),'| place',await pg.textContent('#crumb'),'| missing',m0);
  await pg.evaluate(()=>document.querySelectorAll('#stops button')[4].click());await pg.waitForTimeout(16000);   // the fifth stop searches for a structure by name
  const m1=await pg.evaluate(()=>histo.pending());
  console.log('after a tour stop | place',await pg.textContent('#crumb'),'| missing',m1);
  if(errs.length)console.log('PAGE ERRORS',errs.slice(0,4));await b.close();
  console.log('noworker: missing',m0+m1,'errors',errs.length);if(m0+m1||errs.length)process.exit(1)})();
