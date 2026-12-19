// Screenshot of the built page in a headless browser, after a list of actions.
//   node tools/shot.js out.png W H [mobile] action ...
//   actions:  stop:N (go to tour stop N)   wait:ms   key:K   click:selector   tap:selector   shot (an extra picture here: out_0.png, out_1.png, ...)
//   node tools/shot.js out/fornix.png 1280 800 stop:12 wait:6000
// Prints the place shown, the stop counter, [sex, plane] and the number of live workers, then any console errors. Needs playwright.
const {browser,PAGE}=require('./lib.js');
(async()=>{const a=process.argv.slice(2),out=a[0],w=+a[1],h=+a[2],mobile=a[3]==='mobile',acts=a.slice(mobile?4:3);
  if(!(h>0)){console.log('usage: node tools/shot.js out.png W H [mobile] action ...');process.exit(1)}
  const b=await browser(),cx=await b.newContext(mobile?{viewport:{width:w,height:h},deviceScaleFactor:3,isMobile:true,hasTouch:true}:{viewport:{width:w,height:h}});
  const pg=await cx.newPage(),errs=[];pg.on('console',m=>{if(m.type()==='error')errs.push(m.text())});pg.on('pageerror',e=>errs.push('PAGE ERROR '+e.message));
  await pg.goto(PAGE);await pg.waitForTimeout(3500);let n=0;
  for(const act of acts){const i=act.indexOf(':'),k=i<0?act:act.slice(0,i),v=i<0?'':act.slice(i+1);
    if(k==='stop')await pg.evaluate(i=>{
      const menu=document.getElementById('tourChoice');
      menu.value='extended';menu.dispatchEvent(new Event('change'));
      document.querySelectorAll('#stops button')[i-1].click()},+v);
    else if(k==='wait')await pg.waitForTimeout(+v);else if(k==='key')await pg.keyboard.press(v);else if(k==='tap')await pg.tap(v);else if(k==='click')await pg.click(v);
    else if(k==='shot')await pg.screenshot({path:out.replace(/\.png$/,'_'+(n++)+'.png')})}
  await pg.screenshot({path:out});
  console.log('place:',await pg.textContent('#crumb'),'| stop:',await pg.textContent('#count'),'| [sex, plane]:',JSON.stringify(await pg.evaluate(()=>histo.mode())),'| workers:',await pg.evaluate(()=>histo.workers()));
  if(errs.length)console.log('ERRORS',errs.slice(0,5));await b.close()})();
