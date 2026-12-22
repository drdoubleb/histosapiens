// The built page in a headless browser with web workers unavailable: it must fall back to drawing on the main thread and still fill the view.
//   node tools/noworker.js [throw|dead]     throw: creating a worker fails;  dead: workers start and then die
// Ends "noworker: missing 0" when every tile of the view was drawn; exits 1 otherwise. Needs playwright (see tools/README.md). About half a minute.
const {browser,PAGE,ROOT}=require('./lib.js'),path=require('node:path');
// Some managed browsers only allow HTTP navigation. Serve the same built file to this page through Playwright.
async function loadSlide(pg){
  try{await pg.goto(PAGE)}
  catch(e){
    if(!e.message.includes('ERR_BLOCKED_BY_ADMINISTRATOR'))throw e;
    const url='http://localhost/index.html';
    await pg.route(url,r=>r.fulfill({path:path.join(ROOT,'index.html')}));
    await pg.goto(url,{waitUntil:'domcontentloaded',timeout:120000})}
}
// A slow machine may still be drawing the first tile after a fixed sleep. Require a filled view after the flight.
const filled=pg=>pg.waitForFunction(()=>histo.tiles()>0&&!histo.flying()&&histo.pending()===0,null,{timeout:180000});
(async()=>{const mode=process.argv[2]||'throw',b=await browser(),cx=await b.newContext({viewport:{width:900,height:600}});
  if(mode==='throw')await cx.addInitScript(()=>{window.Worker=function(){throw new Error('workers blocked')}});
  const crash='data:text/javascript,throw new Error("test-worker-crash")';
  if(mode==='dead')await cx.addInitScript(url=>{const W=window.Worker;window.Worker=function(){return new W(url)}},crash);
  const pg=await cx.newPage(),errs=[];let injected=0;
  pg.on('pageerror',e=>{
    // Chromium also reports the deliberately thrown worker errors here. Only the test script can account for these.
    if(mode==='dead'&&e.message==='test-worker-crash'&&e.stack?.includes(crash))injected++;
    else errs.push(e.message);
  });
  await loadSlide(pg);
  await filled(pg);
  const [m0,workers,tiles]=await pg.evaluate(()=>[histo.pending(),histo.workers(),histo.tiles()]);
  if(workers!==0||tiles===0)errs.push('main-thread fallback did not draw the slide');
  if(mode==='dead')console.log('Simulated worker errors reported by the browser',injected);
  console.log(mode,'| workers',workers,'| tiles',tiles,'| place',await pg.textContent('#crumb'),'| missing',m0);
  await pg.evaluate(()=>document.querySelectorAll('#stops button')[4].click());await filled(pg);
  const m1=await pg.evaluate(()=>histo.pending());
  console.log('after a tour stop | place',await pg.textContent('#crumb'),'| missing',m1);
  await pg.waitForFunction(()=>document.querySelector('#annotations text'),null,{timeout:20000});
  console.log('on-slide labels without workers',await pg.locator('#annotations text').allTextContents());
  await pg.locator('#searchToggle').click();
  await pg.locator('#search').fill('type 2 pneumocyte');
  await pg.keyboard.press('Enter');await filled(pg);
  await pg.locator('#annotations text').filter({hasText:'Type II pneumocyte'}).waitFor({timeout:20000});
  console.log('after a cell search',await pg.locator('#annotations text').allTextContents());
  if(errs.length)console.log('PAGE ERRORS',errs.slice(0,4));await b.close();
  console.log('noworker: missing',m0+m1,'errors',errs.length);if(m0+m1||errs.length)process.exit(1)})();
