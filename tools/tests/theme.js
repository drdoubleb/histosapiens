// Light and dark mode on the slide and on the page that shows how it is drawn. Run with node tools/tests/theme.js.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT}=require('../lib.js');
const SITE='http://localhost/',SLIDE='index.html',PAGE='how-it-works.html';
const LIGHT=['light','rgb(225, 220, 232)','false','Switch to dark mode (D)'],DARK=['dark','rgb(20, 18, 25)','true','Switch to light mode (D)'];
(async()=>{
  const b=await browser(),errors=[];
  // A reader whose computer is set to dark. Plain pink tiles stand in for the tissue of the slide.
  async function reader(options,script){
    const c=await b.newContext({viewport:{width:1440,height:900},colorScheme:'dark',reducedMotion:'reduce',...options});
    c.setDefaultTimeout(60000);
    await c.route('**/*',r=>{
      const name=new URL(r.request().url()).pathname.slice(1);
      return name===SLIDE||name===PAGE?r.fulfill({path:path.join(ROOT,name)}):r.abort()
    });
    await c.addInitScript(slide=>{
      if(location.pathname.endsWith(slide))window.Worker=class{
        postMessage(q){
          const data={id:q.id,key:q.key};
          if(q.samples)data.samples=Array.from({length:q.samples.length/2},(v,i)=>['Organ '+i%5,'Part '+i%9,true,i%4?'':'Tract']);
          else if(q.find)data.loc=[q.x,q.y];
          else if(q.n||q.w)data.buf=new Uint32Array(q.n?q.n*q.n:q.w*q.h).fill(0xffd4a0ee).buffer;
          else data.organ='Organ › Part';
          setTimeout(()=>this.onmessage?.({data}),4)
        }
        terminate(){}
      }
    },SLIDE);
    if(script)await c.addInitScript(script);
    return c
  }
  async function visit(c,address){
    const pg=await c.newPage();
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.goto(SITE+address);await ready(pg);return pg
  }
  const ready=pg=>pg.waitForFunction(()=>window.histo?!histo.flying()&&!histo.pending():typeof settledNow!=='undefined'&&settledNow());
  const mode=pg=>pg.evaluate(()=>{
    const b=document.getElementById('theme');
    return [document.documentElement.dataset.theme,getComputedStyle(document.body).backgroundColor,b.getAttribute('aria-pressed'),b.title]});

  async function choice(){
    const c=await reader(),pg=await visit(c,SLIDE);
    assert.deepEqual(await mode(pg),LIGHT);
    // The mode changes the stage and leaves the slide alone.
    const drawing=()=>pg.evaluate(()=>{
      const v=document.getElementById('view'),at=(x,y)=>[...v.getContext('2d').getImageData(x,y,1,1).data];
      return [at(v.width/2-300,v.height-2),at(v.width/2+145,v.height/2)]});
    const slide=await drawing();assert.equal(slide[0][3],0);assert.equal(slide[1][3],255);
    await pg.click('#theme');assert.deepEqual(await mode(pg),DARK);assert.deepEqual(await drawing(),slide);
    assert.ok(await pg.evaluate(()=>document.activeElement===document.body),'Space would switch back');
    await pg.reload();await ready(pg);assert.deepEqual(await mode(pg),DARK);
    // Both pages share the choice, also when they are open side by side.
    const other=await visit(c,PAGE);
    assert.deepEqual(await mode(other),DARK);
    await other.click('#theme');assert.deepEqual(await mode(other),LIGHT);
    await pg.waitForFunction(()=>document.documentElement.dataset.theme==='light');assert.deepEqual(await mode(pg),LIGHT);
    // D is a letter where the reader types and a switch elsewhere.
    await pg.keyboard.press('d');assert.deepEqual(await mode(pg),DARK);
    await pg.keyboard.press('/');await pg.keyboard.type('dd');
    assert.equal(await pg.inputValue('#search'),'dd');assert.deepEqual(await mode(pg),DARK);
    await other.waitForFunction(()=>document.documentElement.dataset.theme==='dark');
    await other.focus('#code');await other.keyboard.type('d');assert.deepEqual(await mode(other),DARK);
    // A page kept behind the Back button catches up when it returns.
    await pg.evaluate(()=>{localStorage.setItem('histosapiens-theme','light');dispatchEvent(new PageTransitionEvent('pageshow',{persisted:true}))});
    assert.deepEqual(await mode(pg),LIGHT);
    // Without storage, the switch still works for this visit.
    const shut=await visit(await reader({},()=>Object.defineProperty(window,'localStorage',{get(){throw Error('no storage')}})),SLIDE);
    assert.deepEqual(await mode(shut),LIGHT);await shut.click('#theme');assert.deepEqual(await mode(shut),DARK)
  }

  // The switch stays in sight wherever the title makes way for a case or a small screen, and clear of the other controls.
  async function place(){
    for(const [size,address] of [[[1440,900],'#case=mcl'],[[1280,440],''],[[390,844],''],[[390,844],'#case=mcl'],[[320,568],'']]){
      const pg=await visit(await reader({viewport:{width:size[0],height:size[1]}}),SLIDE+address);
      if(await pg.isHidden('#side'))await pg.click('#hide');
      const over=await pg.evaluate(()=>{
        const at=s=>document.querySelector(s).getBoundingClientRect(),t=at('#theme'),side=at('#side');
        return [t.width>20&&t.left>side.left&&t.right<side.right,
          ...['#close','#labelToggle','#plsw','#home','#how'].filter(s=>{const r=at(s);return r.width&&r.left<t.right-1&&r.right>t.left+1&&r.top<t.bottom-2&&r.bottom>t.top+2})]});
      assert.deepEqual(over,[true],size+address);
      await pg.click('#theme');assert.deepEqual(await mode(pg),DARK,size+address)
    }
  }

  // Every text stands out from what lies under it: 4 to 1, or 3 to 1 for headings. Panels let a little of the tissue through.
  async function legible(dark){
    const c=await reader({},dark?()=>localStorage.setItem('histosapiens-theme','dark'):null),texts=new Set();
    const check=async(pg,name)=>{
      const [seen,faint]=await pg.evaluate(()=>{
        const color=s=>{const [r,g,b,a=1]=s.match(/[\d.]+/g).map(Number);return [r,g,b,a]};
        const over=(t,u)=>[0,1,2].map(i=>t[i]*t[3]+u[i]*(1-t[3]));
        const light=c=>{const [r,g,b]=c.map(v=>(v/=255)<=0.03928?v/12.92:((v+0.055)/1.055)**2.4);return 0.2126*r+0.7152*g+0.0722*b+0.05};
        const stage=color(getComputedStyle(document.body).backgroundColor),grounds=window.histo?[stage,[247,246,249],[176,90,148]]:[stage];
        const all=document.createTreeWalker(document.body,NodeFilter.SHOW_TEXT),seen=[],faint=[];
        while(all.nextNode()){
          const e=all.currentNode.parentElement,s=getComputedStyle(e),box=e.getBoundingClientRect(),text=all.currentNode.data.trim();
          if(!text||!box.width||s.visibility!=='visible'||e.closest('script,style,.quiet,:disabled,#lv .t'))continue;
          const sheets=[];
          for(let n=e;n!==document.body;n=n.parentElement){
            const tag=n.tagName==='g'&&n.querySelector('rect');
            sheets.unshift(color(tag?getComputedStyle(tag).fill:getComputedStyle(n).backgroundColor))
          }
          const ink=color(e.ownerSVGElement?s.fill:s.color),least=parseFloat(s.fontSize)>=24?3:4;
          const ratio=Math.min(...grounds.map(g=>{const under=sheets.reduce((u,t)=>over(t,u),g),a=light(over(ink,under)),b=light(under);return Math.max(a,b)/Math.min(a,b)}));
          seen.push(text);if(ratio<least)faint.push(text.slice(0,40)+' '+ratio.toFixed(2))
        }
        return [seen,[...new Set(faint)]]});
      seen.forEach(t=>texts.add(t));
      assert.deepEqual(faint,[],(dark?'dark ':'light ')+name)
    };
    const slide=await visit(c,SLIDE+'#case=wdlps&finding=thigh-overview&stain=mdm2-fish');
    await slide.waitForSelector('#annotations text');await check(slide,'case');
    await slide.click('#pathways');await check(slide,'library');
    await slide.click('#searchToggle');await slide.fill('#search','thyroid');await slide.waitForSelector('#results [aria-selected=true]');await check(slide,'search');
    await slide.goto(SITE+SLIDE+'#case=mcl&finding=cyclind1');await slide.reload();await ready(slide);
    await slide.click('#close');await slide.click('#quickCase');await check(slide,'comparison menu');
    await slide.goto(SITE+SLIDE+'#quiz=resident&include=pathology&type=name&area=endocrine');await slide.reload();await ready(slide);await check(slide,'quiz');
    await slide.click('#quizStart');await ready(slide);await slide.click('#quizHint');await slide.fill('#quizInput','carcinoma');await check(slide,'question');
    await slide.click('#quizNames0');await check(slide,'answer');await slide.click('#quizAnswer .end');await check(slide,'score');
    // A syndrome with its stains open, then something to click on, with a miss.
    const ask=async id=>{await slide.evaluate(id=>{location.hash='#quiz=resident&question='+id},id);await slide.waitForFunction(id=>histo.quiz()?.id===id,id);await ready(slide)};
    await ask('men1');await slide.click('#quizStain');await slide.click('#quizHint');await ready(slide);await check(slide,'syndrome');
    await ask('find-gbm-a-mitotic-figure');await slide.mouse.click(900,600);await slide.waitForFunction(()=>/^You clicked/.test(document.getElementById('quizNote').textContent));await check(slide,'something to find');
    await slide.click('#quizTop .share');await check(slide,'sheet with the code');await slide.click('#shareClose');
    // A list of one's own: while collecting, in the panel, with an answer to choose, and as a tour.
    await slide.goto(SITE+SLIDE+'#case=vhl');await slide.evaluate(()=>localStorage.removeItem('histosapiens-list'));await slide.reload();await ready(slide);
    await slide.click('#tours');await slide.click('#ownNew');await check(slide,'nothing collected');await slide.click('#stops .add >> nth=0');
    await slide.waitForFunction(()=>!location.hash.includes('vhl'));await slide.evaluate(()=>{location.hash='#case=vhl'});await slide.waitForSelector('#ownWhole:not([hidden])');await check(slide,'syndrome to collect');await slide.click('#ownWhole');await slide.click('#addView');await check(slide,'collecting');
    await slide.click('#ownOpen');await slide.locator('#ownItems select').nth(0).selectOption('choose');await slide.keyboard.type('thyroid');await check(slide,'list');
    await slide.click('#ownTour');await slide.mouse.move(900,500);await ready(slide);await check(slide,'own tour');
    const page=await visit(c,PAGE+'#tissue=thyroid&as=nodule&step=5');
    await page.fill('#code','# a note\nE += thik');await page.click('#words summary');await check(page,'equations');
    for(const t of ['ALT','CEP12 green','Papillary thyroid carcinoma','Coronal · Tour 2','Mantle cell lymphoma · Mantle zone pattern','What is the syndrome?','Prolactin','Click on a mitotic figure.','1 question for residents','My list · 0','+ Add the whole syndrome','✓','Added','Add more','Show as tour','# a note'])assert.ok(texts.has(t),t+' was not on the page')
  }

  try{
    await Promise.all([choice(),place(),legible(false),legible(true)]);
    assert.deepEqual(errors,[]);
    console.log('light by default, dark by choice, remembered and shared by both pages, readable in both: ok')
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
