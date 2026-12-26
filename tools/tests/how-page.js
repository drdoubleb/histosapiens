// The page on how the tissue is drawn (src/how) and the way to it from the slide, in a browser. Run with node tools/tests/how-page.js.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT}=require('../lib.js');
const SITE='http://localhost/',FILES=['index.html','how-it-works.html'];
(async()=>{
  const b=await browser(),errors=[];
  async function visit(address,options,script){
    const pg=await (await b.newContext({viewport:{width:1100,height:720},reducedMotion:'reduce',...options})).newPage();
    pg.setDefaultTimeout(120000);
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.route('**/*',r=>{
      const name=new URL(r.request().url()).pathname.slice(1);
      return FILES.includes(name)?r.fulfill({path:path.join(ROOT,name)}):r.abort()
    });
    await pg.addInitScript(()=>{
      Object.defineProperty(navigator,'hardwareConcurrency',{value:3});
      Object.defineProperty(navigator,'clipboard',{value:{writeText:async text=>{if(window.blocked)throw Error('blocked');window.copied=text}}})
    });
    if(script)await pg.addInitScript(script);
    await pg.goto(SITE+address);
    return pg
  }
  const phone={viewport:{width:390,height:844},isMobile:true,hasTouch:true};
  // The stage once it is drawn, as one number
  async function drawn(pg){
    await pg.waitForFunction(()=>settledNow());
    return pg.evaluate(()=>{
      const d=ink.getImageData(0,0,W,H).data;let h=0;
      for(let i=0;i<d.length;i+=4)h=Math.imul(h^(d[i]<<16|d[i+1]<<8|d[i+2]),16777619);
      return h>>>0
    })
  }
  const colors=pg=>pg.evaluate(()=>{const d=ink.getImageData(0,0,W,H).data;return Array.from({length:d.length/28|0},(v,i)=>[d[28*i],d[28*i+1],d[28*i+2]])});
  const step=pg=>pg.textContent('#steps [aria-current=step] i');
  const type=(pg,text)=>pg.fill('#code',text);

  async function desktop(){
    const pg=await visit('how-it-works.html');
    const seeds=await drawn(pg);
    assert.equal(await pg.evaluate(()=>crew.length),2);
    assert.equal(await step(pg),'1');assert.ok(await pg.isDisabled('#prev'));
    assert.deepEqual(await pg.evaluate(()=>[$('leftName').textContent,$('rightName').textContent]),['1 · Scatter seeds','Finished']);
    // The steps, one after another, each with its own picture and with numbers beside its equations
    const pictures=new Set([seeds]),count=await pg.locator('#steps li').count();
    for(let k=2;k<=count;k++){
      await pg.click('#next');assert.equal(await step(pg),String(k));
      assert.ok(await pg.locator('#mirror b').count()>0);
      pictures.add(await drawn(pg))
    }
    // (With every stain in place the step before the last looks finished. The last one explains the colors.)
    assert.equal(pictures.size,count-1);assert.ok(await pg.isDisabled('#next'));assert.ok(await pg.isHidden('#wipe'));
    // A slider by keyboard. It moves off its normal value, and the wipe then has something to compare.
    await pg.click('#step3');await drawn(pg);
    await pg.press('#set-height','ArrowRight');
    assert.equal(await pg.textContent('.var[data-name=height] output'),'8.4 µm');
    assert.equal(await pg.textContent('#step3 em'),'1 change');
    await pg.click('#step7');
    assert.ok(await pg.isVisible('#wipe'));assert.equal(await pg.textContent('#rightName'),'Normal');
    {   // with a mouse, anywhere along the line
      const {x,width}=await pg.locator('#wipe').boundingBox();
      await pg.mouse.move(x+width/2,200);await pg.mouse.down();await pg.mouse.move(x+width/2-120,240,{steps:3});await pg.mouse.up();
      assert.ok(Math.abs((await pg.locator('#wipe').boundingBox()).x-(x-120))<2)
    }
    await pg.focus('#wipe');await pg.keyboard.press('Home');const normal=await drawn(pg);
    await pg.keyboard.press('End');assert.notEqual(await drawn(pg),normal);
    await pg.click('#reset');assert.equal(await drawn(pg),normal);assert.ok(await pg.isHidden('#wipe'));
    // A condition moves the sliders and can be found on the slide.
    await pg.click('#presets [data-id=nodule]');assert.notEqual(await drawn(pg),normal);
    assert.match(await pg.textContent('#about'),/6 numbers changed/);
    assert.equal(await pg.getAttribute('#about a','href'),'index.html#case=nodules&finding=thyroid-nodules');
    await pg.click('#presets [data-id=normal]');
    // An equation, wrong and then mended. The picture waits meanwhile.
    await pg.click('#step5');const before=await drawn(pg),text=await pg.inputValue('#code');
    await type(pg,text.replace('0.42 + 0.5*thick','0.42 + 0.5*thik'));
    assert.match(await pg.textContent('#hint'),/Nothing is called “thik”\. Did you mean “thick”\?/);
    assert.equal(await pg.textContent('#mirror .bad'),'thik');assert.equal(await drawn(pg),before);
    await pg.click('#step4');assert.equal(await pg.locator('.wrong').count(),0);   // it does not hold up the other steps
    await pg.click('#step5');assert.match(await pg.inputValue('#code'),/thik/);assert.equal(await pg.locator('.wrong').count(),1);
    await type(pg,text.replace('0.42 + 0.5*thick','1.2*wave(f.dist, 30)'));
    assert.equal(await pg.locator('.wrong').count(),0);assert.notEqual(await drawn(pg),before);
    await pg.click('#original');assert.equal(await pg.inputValue('#code'),text);assert.equal(await drawn(pg),before);
    // Any number in the text gets a slider.
    await pg.evaluate(()=>{area.focus();area.setSelectionRange(area.value.indexOf('0.66')+1,area.value.indexOf('0.66')+1)});
    const knob=pg.locator('.knob input');await knob.waitFor();
    await knob.press('ArrowRight');await pg.waitForFunction(()=>!state.loose);
    assert.equal(await pg.inputValue('#code'),text.replace('0.66','0.67'));assert.notEqual(await drawn(pg),before);
    await pg.click('#original');
    // A ready-made edit goes in and comes out.
    await pg.click('#step2');const plain=await drawn(pg),fold=pg.locator('.tries button').first();
    await fold.click();assert.equal(await fold.getAttribute('aria-pressed'),'true');assert.notEqual(await drawn(pg),plain);
    await fold.click();assert.equal(await fold.getAttribute('aria-pressed'),'false');assert.equal(await drawn(pg),plain);
    await fold.click();await pg.press('#set-corner','ArrowLeft');
    // The link brings back the tissue, the step, the sliders, the equations and the view.
    await pg.focus('#picture');await pg.keyboard.press('+');await pg.keyboard.press('ArrowRight');
    await drawn(pg);const mine=await colors(pg);
    await pg.click('#share');assert.equal(await pg.textContent('#message'),'Link copied');
    const link=await pg.evaluate(()=>window.copied);
    assert.match(link,/#tissue=thyroid&step=2&set=corner%3A50&eq2=/);
    const other=await visit(link.slice(SITE.length));
    await drawn(other);const theirs=await colors(other);
    assert.ok(mine.filter((c,i)=>c.some((v,k)=>Math.abs(v-theirs[i][k])>8)).length<mine.length/500,'the link opens another picture');
    assert.equal(await other.inputValue('#code'),await pg.inputValue('#code'));
    await other.waitForFunction(link=>location.href===link,link);
    // Where the clipboard is out of reach, the link is there to copy by hand.
    await other.evaluate(()=>{window.blocked=true});await other.click('#share');
    assert.equal(await other.inputValue('#linkText'),link);await other.keyboard.press('Escape');
    // A link with text that is no equation opens the original, and can do nothing else.
    await other.goto(SITE+'how-it-works.html#tissue=thyroid&step=5&eq5='+encodeURIComponent('H = window.alert(1)'));
    await other.reload();assert.match(await other.textContent('#message'),/does not work/);   // (it goes away after a while)
    await drawn(other);assert.equal(await other.inputValue('#code'),text)
  }

  // Every tissue in every condition, and the steps played through to the end
  async function gallery(){
    const pg=await visit('how-it-works.html#tissue=skin&step=5',{viewport:{width:900,height:400}}),seen=new Set();
    await pg.click('#play');assert.equal(await pg.getAttribute('#play','aria-pressed'),'true');assert.ok(await pg.isHidden('#wipe'));
    await pg.waitForFunction(()=>state.step===last()&&!playing);
    assert.equal(await pg.getAttribute('#play','aria-pressed'),'false');
    // An edit may take away the very thing that a step maps, or make the last step use a name from one before it.
    await pg.evaluate(()=>choose('bone',null,0));const map=await drawn(pg);
    await type(pg,(await pg.inputValue('#code')).replace('height = land(x, y)',''));assert.notEqual(await drawn(pg),map);
    await pg.click('#step7');await type(pg,(await pg.inputValue('#code')).replace('t = uneven(x, y)','t = 0*sinus'));
    await pg.click('#step3');await drawn(pg);assert.equal(await pg.evaluate(()=>crew.length),2);
    await pg.click('#step7');
    const all=await pg.evaluate(()=>RECIPES.flatMap(r=>r.presets.map(p=>[r.id,p.id])));
    for(const [id,preset] of all){
      await pg.click('#tissues [data-id='+id+']');await pg.click('#presets [data-id='+preset+']');
      assert.equal(await step(pg),String(await pg.locator('#steps li').count()));   // it stays on the finished tissue
      seen.add(await drawn(pg))
    }
    assert.equal(seen.size,all.length)
  }

  // From the slide to the page and back to the same place, on a desktop and on a phone
  async function between(options){
    const pg=await visit('index.html#tour=extended&stop=thyroid',options);
    await pg.waitForFunction(()=>window.histo&&!histo.flying());
    if(options.hasTouch)await pg.tap('#hide');   // the title is in the menu
    const [title,mark]=await pg.evaluate(()=>['h1','#how'].map(s=>{const r=document.querySelector(s).getBoundingClientRect();return {left:r.left,right:r.right,top:r.top,bottom:r.bottom}}));
    assert.ok(mark.left>=title.right&&mark.left<title.right+20&&mark.top>title.top-6&&mark.bottom<title.bottom+6,'the question mark stands beside the title');
    const was=await pg.evaluate(()=>[location.hash,JSON.stringify(histo.view())]);
    if(options.hasTouch)await pg.tap('#how');else await pg.click('#how');
    await pg.waitForURL('**/how-it-works.html**');await drawn(pg);
    assert.ok(await pg.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    if(options.hasTouch){
      // Two fingers zoom around the place between them, also across the wipe, and one moves the tissue.
      const cdp=await pg.context().newCDPSession(pg),view=()=>pg.evaluate(()=>({...look,ratio}));
      const fingers=(type,...points)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints:points.map(([x,y],id)=>({x,y,id}))});
      await cdp.send('Emulation.setTouchEmulationEnabled',{enabled:true,maxTouchPoints:2});
      const v0=await view(),top=await pg.evaluate(()=>$('stage').getBoundingClientRect().top);
      await fingers('touchStart',[145,top+100],[245,top+100]);await fingers('touchMove',[95,top+100],[295,top+100]);await fingers('touchEnd');
      const v1=await view();assert.ok(Math.abs(v0.s/v1.s-2)<0.01&&Math.abs(v1.x-v0.x)<1,'two fingers zoom');
      await fingers('touchStart',[200,top+100]);await fingers('touchMove',[180,top+100]);await fingers('touchMove',[100,top+100]);await fingers('touchEnd');
      const v2=await view();assert.ok(Math.abs((v2.x-v1.x)/(v1.s*v1.ratio)-100)<1&&v2.s===v1.s,'one finger moves the tissue');
      assert.equal(await pg.evaluate(()=>visualViewport.scale+scrollY),1);
      const handle=await pg.locator('#wipe span').boundingBox(),at=[handle.x+19,handle.y+19];
      await fingers('touchStart',at);await fingers('touchMove',[at[0]-90,at[1]]);await fingers('touchEnd');
      assert.ok(Math.abs(await pg.evaluate(()=>wipe*W/ratio)-(at[0]-90))<3,'a finger moves the wipe');
      // The tissue stays in sight above the equations.
      await pg.tap('#step3');await drawn(pg);
      await pg.evaluate(()=>document.querySelector('#code').scrollIntoView({block:'center'}));
      const [stage,code]=await pg.evaluate(()=>['#stage','#code'].map(s=>{const r=document.querySelector(s).getBoundingClientRect();return [r.top,r.bottom]}));
      assert.equal(stage[0],0);assert.ok(code[0]>=stage[1]&&code[0]<844,'the equations are hidden behind the tissue')
    }
    await pg.click('#back');await pg.waitForURL('**/index.html**');
    await pg.waitForFunction(()=>window.histo&&!histo.flying());
    assert.deepEqual(await pg.evaluate(()=>[location.hash,JSON.stringify(histo.view())]),was)
  }

  // The same picture with workers that cannot start, or that stop, as with ordinary ones
  async function alone(){
    const small={viewport:{width:900,height:480}},address='how-it-works.html#tissue=colon&step=4';
    const [usual,blocked,dead]=await Promise.all([
      visit(address,small),
      visit(address,small,()=>{window.Worker=function(){throw Error('no workers')}}),
      visit(address,small,()=>{const W=window.Worker;window.Worker=function(){return new W('data:text/javascript,onmessage=()=>{throw 0}')}})
    ].map(async v=>{const pg=await v;return [await drawn(pg),await pg.evaluate(()=>crew.length)]}));
    assert.equal(usual[1],2);assert.deepEqual([blocked,dead],[[usual[0],0],[usual[0],0]])
  }
  try{
    await Promise.all([desktop(),gallery(),between({}).then(()=>between(phone)),alone()]);
    assert.deepEqual(errors,[]);
    console.log('The page on how the tissue is drawn passed on a desktop and a phone, with and without workers.')
  }finally{await b.close()}
})();
