// Tours and quizzes of one's own on the page: collecting, the list, its links and what others see
// of them. Plain tiles stand in for the tissue. tools/tests/lists.js checks what an entry can ask.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT}=require('../lib.js');
const SITE='http://localhost/',STORE='histosapiens-list';
(async()=>{
  const b=await browser(),errors=[];
  // hold: the tiles come only once the test lets them through.
  async function reader(address='',{list,hold=false,...options}={}){
    const c=await b.newContext({viewport:{width:1280,height:800},reducedMotion:'reduce',...options});
    c.setDefaultTimeout(8000);
    await c.route('**/*',r=>r.request().url().split('#')[0]===SITE?r.fulfill({path:path.join(ROOT,'index.html')}):r.abort());
    await c.addInitScript(([store,list,hold])=>{
      if(list&&!localStorage.getItem(store))localStorage.setItem(store,JSON.stringify(list));
      Object.defineProperty(navigator,'clipboard',{value:{writeText:async text=>{window.copied=text}}});
      window.Worker=class{
        postMessage(q){
          const data={id:q.id,key:q.key};
          if(q.samples)data.samples=Array.from({length:q.samples.length/2},()=>['Kidney',histo.quiz().parts?.[0]||'Tubule',false,null]);
          else if(q.find)data.loc=[q.x,q.y];
          else if(q.n||q.w)data.buf=new Uint32Array(q.n?q.n*q.n:q.w*q.h).fill(0xffd4a0ee).buffer;
          else Object.assign(data,{organ:q.path==='lupus'?'Glomerulus · cortex':'Kidney · cortex',part:'Renal tubule'});
          const send=()=>data.buf&&hold&&!window.tissue?setTimeout(send,10):this.onmessage?.({data});
          setTimeout(send,2)
        }
        terminate(){}
      }
    },[STORE,list,hold]);
    const pg=await c.newPage();pg.on('pageerror',e=>errors.push(address+' '+e.message));
    await pg.goto(SITE+address);if(!hold)await settled(pg);return pg
  }
  const settled=pg=>pg.waitForFunction(()=>window.histo&&!histo.flying()&&!histo.pending());
  const list=pg=>pg.evaluate(()=>histo.list().mine.entries),kept=pg=>pg.evaluate(k=>JSON.parse(localStorage.getItem(k)),STORE);
  const names=pg=>pg.locator('#ownItems .what').allTextContents(),asks=pg=>pg.locator('#ownItems select').evaluateAll(all=>all.map(s=>s.selectedOptions[0].textContent));
  const add=(pg,title)=>pg.locator('#stops li',{has:pg.locator('.t',{hasText:new RegExp('^'+title)})}).first().locator('.add');
  const open=async(pg,hash)=>{await pg.evaluate(h=>{location.hash=h},hash);await pg.waitForFunction(h=>location.hash.startsWith(h.split('&')[0]),hash);await settled(pg)};
  const hash=pg=>pg.evaluate(()=>location.hash),where=pg=>pg.evaluate(()=>[histo.pathology(),histo.stain(),...histo.view().map(v=>Math.round(v*10)/10)].join());

  // Before the reader asks for it, the page has one more button and one more line.
  async function quiet(){
    const pg=await reader(),extra='#ownBar,#ownWhole,#addView,#own,.add,#ownShare';
    const none=async why=>assert.equal(await pg.locator(extra).evaluateAll(all=>all.filter(e=>e.getClientRects().length).length),0,why);
    await none('on a tour');assert.ok(await pg.isVisible('#ownNew'));
    assert.equal(await pg.locator('#ownRoutes option').count(),0);
    await open(pg,'#case=vhl');await none('in a case');assert.ok(await pg.isHidden('#ownNew'));
    await pg.keyboard.press('t');assert.equal((await list(pg)).length,0);
    await pg.click('#pathways');if(await pg.isHidden('#caseList'))await pg.click('#backCases');await none('among the cases');
    await pg.click('#quizTab');await none('before a quiz');
    await pg.click('#quizOwn');assert.ok(await pg.isVisible('#ownBar')&&await pg.isVisible('#stops .add >> nth=0'));
    await pg.click('#ownDone');await none('afterwards');await pg.context().close()
  }

  // Collect from a tour, a case, a syndrome and the slide itself.
  async function collect(){
    const pg=await reader(),count=()=>pg.textContent('#ownCount'),button=()=>pg.textContent('#addView');
    await pg.click('#ownNew');assert.equal(await count(),'My list · 0');assert.ok(await pg.isVisible('#ownHelp'));
    await add(pg,'Thyroid').click();await add(pg,'Cerebellum').click();assert.equal(await count(),'My list · 2');assert.ok(await pg.isHidden('#ownHelp'));
    assert.equal(await add(pg,'Thyroid').getAttribute('aria-pressed'),'true');assert.equal(await add(pg,'Thyroid').getAttribute('aria-label'),'Take out Thyroid');
    // Pressing it again takes the stop out. The row itself still opens the stop.
    await add(pg,'Cerebellum').click();assert.deepEqual(await list(pg),[{at:'t/thyroid',ask:'here'}]);
    assert.equal(await pg.evaluate(()=>document.activeElement.className),'add','the button keeps the focus');
    await open(pg,'#case=lupus&finding=wire-loops');assert.equal(await button(),'+ Add this view');
    // On a finding, the view is that finding. Once the slide moves, it is a view of its own.
    await pg.click('#addView');assert.equal(await button(),'✓ Added');assert.equal(await add(pg,'Wire loops').getAttribute('aria-pressed'),'true');
    await pg.keyboard.press('=');await settled(pg);await pg.waitForFunction(()=>/this view/.test(document.getElementById('addView').textContent));
    await pg.keyboard.press('t');await pg.waitForFunction(()=>histo.list().mine.entries[2]?.title);
    const view=(await list(pg))[2];assert.deepEqual([view.title,view.view.path,view.view.stain,view.ask],['Renal tubule','lupus','','here']);
    assert.equal(await button(),'✓ Added');await pg.keyboard.press('t');assert.equal((await list(pg)).length,2);await pg.keyboard.press('t');
    // A link to a finding of the list shows that it is in there, and so do the arrows.
    await open(pg,'#case=ptc');await open(pg,'#case=lupus&finding=wire-loops');assert.equal(await button(),'✓ Added');
    await pg.click('#next');await settled(pg);await pg.waitForFunction(()=>/this view/.test(document.getElementById('addView').textContent));
    await pg.click('#prev');await settled(pg);await pg.waitForFunction(()=>/Added/.test(document.getElementById('addView').textContent));
    // The whole syndrome is one entry.
    await open(pg,'#case=vhl');assert.equal(await pg.textContent('#ownWhole'),'+ Add the whole syndrome');
    await pg.click('#ownWhole');assert.equal(await pg.textContent('#ownWhole'),'✓ In the list');
    await open(pg,'#case=ptc');assert.ok(await pg.isHidden('#ownWhole'));
    // Normal tissue, and the slide as a whole.
    await open(pg,'#plane=coronal&x=-100.3765&y=752.1415&zoom=20');await pg.click('#addView');
    await pg.click('#tours');await pg.keyboard.press('0');await settled(pg);await pg.waitForFunction(()=>/this view/.test(document.getElementById('addView').textContent));
    await pg.click('#addView');assert.equal((await list(pg)).at(-1).at,'t/whole-mount');
    await pg.waitForFunction(()=>histo.list().mine.entries[4].title);
    await pg.click('#ownOpen');assert.deepEqual(await names(pg),['Thyroid','Wire loops','Renal tubule','Von Hippel–Lindau syndrome','Renal tubule','Whole mount']);
    assert.deepEqual(await asks(pg),['Name it: Thyroid','Name it: Lupus nephritis','Name it: Lupus nephritis','Name it: Von Hippel–Lindau syndrome','Not in the quiz','Not in the quiz']);
    assert.equal(await pg.textContent('#ownQuiz'),'Ask 4 of 6 as quiz');
    // The list outlives a reload, and nothing of it shows until the reader goes on.
    await pg.reload();await settled(pg);assert.ok(await pg.isHidden('#own')&&await pg.isHidden('#ownBar'));assert.equal((await list(pg)).length,6);
    assert.deepEqual(await pg.locator('#ownRoutes option').allTextContents(),['My list · 9']);
    await pg.context().close()
  }

  const LIST={title:'',entries:[{at:'t/glomerulus',ask:'here'},{at:'lupus/wire-loops',ask:'here'},{at:'uc/crypt-abscess',ask:'q:find-uc-a-crypt-abscess'},
    {view:{x:-100.3765,y:752.1415,w:300,pl:0,sex:0,path:'',stain:''},title:'Renal tubule',auto:true,ask:''}]};
  // Name, order and questions of the entries.
  async function edit(){
    const pg=await reader('',{list:LIST});
    await pg.click('#ownNew');await pg.click('#ownOpen');
    await pg.fill('#ownTitle','Kidney <b>');assert.equal((await kept(pg)).title,'Kidney ‹b›');
    // By keyboard, the handle keeps the focus and moves its entry along.
    await pg.locator('.grip').nth(0).focus();await pg.keyboard.press('ArrowDown');await pg.keyboard.press('ArrowDown');
    assert.deepEqual(await names(pg),['Wire loops','Crypt abscess','Glomerulus','Renal tubule']);
    assert.equal(await pg.evaluate(()=>document.activeElement.getAttribute('aria-label')),'Move Glomerulus');
    for(let i=0;i<4;i++)await pg.keyboard.press('ArrowUp');assert.equal((await names(pg))[0],'Glomerulus');
    // By pointer, it goes where it is dropped.
    const grip=async i=>{const r=await pg.locator('.grip').nth(i).boundingBox();return [r.x+r.width/2,r.y+r.height/2]};
    const [x,y]=await grip(0),[,to]=await grip(2);
    await pg.mouse.move(x,y);await pg.mouse.down();await pg.mouse.move(x,y+30,{steps:3});await pg.mouse.move(x,to+30,{steps:6});await pg.mouse.up();
    assert.deepEqual((await kept(pg)).entries.map(e=>e.at||'view'),['lupus/wire-loops','uc/crypt-abscess','t/glomerulus','view']);
    // What an entry asks. Any name that the quiz knows can be the answer.
    const ask=i=>pg.locator('#ownItems select').nth(i),options=i=>ask(i).locator('option').allTextContents();
    assert.deepEqual(await options(0),['Name it: Lupus nephritis','Find it: a wire loop','Choose another answer…','Not in the quiz']);
    await ask(0).selectOption({label:'Find it: a wire loop'});assert.equal((await list(pg))[0].ask,'q:find-lupus-a-wire-loop');
    await ask(2).selectOption({label:'Not in the quiz'});assert.equal(await pg.textContent('#ownQuiz'),'Ask 2 of 4 as quiz');
    await ask(3).selectOption('choose');assert.equal(await pg.evaluate(()=>document.activeElement.placeholder),'Type the answer');
    await pg.keyboard.type('proximal tub');assert.equal(await pg.getAttribute('#ownNames0','aria-selected'),'true');await pg.keyboard.press('Enter');
    assert.equal((await list(pg))[3].ask,'name:Proximal convoluted tubule');assert.equal((await asks(pg))[3],'Name it: Proximal convoluted tubule');
    assert.match(await pg.textContent('#ownItems li >> nth=3'),/A ring will mark the middle of this view/);
    await ask(3).selectOption('choose');await pg.keyboard.type('qwerty');assert.match(await pg.textContent('.answer p'),/No answer by that name/);
    await ask(3).selectOption({label:'Name it: Proximal convoluted tubule'});assert.equal(await pg.locator('.answer').count(),0);
    // Whoever chooses by keyboard stays at the same entry.
    await ask(3).focus();assert.equal(await pg.evaluate(()=>document.activeElement.tagName),'SELECT');await ask(3).selectOption({label:'Not in the quiz'});
    assert.equal(await pg.evaluate(()=>[...document.querySelectorAll('#ownItems select')].indexOf(document.activeElement)),3);
    await pg.click('.rename');await pg.keyboard.type('My tubule');await pg.keyboard.press('Enter');
    assert.deepEqual([(await names(pg))[3],(await list(pg))[3].auto],['My tubule',undefined]);
    // A click on another button while typing a name counts, and the name is kept.
    await pg.click('.rename');await pg.keyboard.type('Tubule again');await pg.locator('.grip').nth(0).click();await pg.click('.rename');await pg.keyboard.type('My <i>tubule');await pg.click('#ownLevel [data-level=resident]');
    assert.equal(await pg.getAttribute('#ownLevel [data-level=resident]','aria-pressed'),'true');assert.deepEqual([(await names(pg))[3],(await kept(pg)).entries[3].title],['My ‹i›tubule','My ‹i›tubule']);
    // A code in the corner goes when the list changes.
    for(const button of ['#ownTourShare','#ownQuizShare']){
      await pg.click(button);await pg.click('#shareKeep');assert.ok(await pg.isVisible('#shareCorner'));
      await ask(1).selectOption({label:'Name it: Ulcerative colitis'});assert.equal(await pg.isVisible('#shareCorner'),button==='#ownTourShare','only the quiz has changed');
      await pg.locator('.grip').nth(0).focus();await pg.keyboard.press('ArrowDown');assert.ok(await pg.isHidden('#shareCorner'));await pg.keyboard.press('ArrowUp');
      await ask(1).selectOption({label:'Find it: a crypt abscess'})
    }
    // Another tab has added to the list.
    await pg.evaluate(k=>{const l=JSON.parse(localStorage.getItem(k));l.entries[3].title='My tubule';localStorage.setItem(k,JSON.stringify(l));dispatchEvent(new StorageEvent('storage',{key:k}))},STORE);assert.equal((await names(pg))[3],'My tubule');
    // An answer that a later version no longer knows leaves the quiz, not the list.
    const old=await reader('',{list:{title:'',entries:[{at:'t/glomerulus',ask:'name:Gone'},{at:'gone/finding',ask:'here'},{at:'lupus/wire-loops',ask:'q:gone'}]}});
    await old.click('#ownNew');await old.click('#ownOpen');assert.deepEqual([await names(old),await asks(old)],[['Glomerulus','Wire loops'],['Not in the quiz','Not in the quiz']]);
    assert.ok(await old.isDisabled('#ownQuiz'));await old.context().close();
    // Remove one, then all, with a second press to confirm.
    await pg.locator('.drop').nth(1).click();assert.deepEqual(await names(pg),['Wire loops','Glomerulus','My tubule']);
    await pg.click('#ownClear');assert.equal(await pg.textContent('#ownClear'),'Remove all 3? Press again');assert.equal((await names(pg)).length,3);
    await pg.click('#ownClear');assert.ok(await pg.isVisible('#ownEmpty')&&await pg.isDisabled('#ownTour')&&await pg.isDisabled('#ownQuiz')&&await pg.isHidden('#ownClear'));
    await pg.click('#ownBack');assert.ok(await pg.isVisible('#ownBar')&&await pg.isVisible('#stops'));assert.equal(await pg.locator('#ownRoutes option').count(),0);
    // The search and the other tabs leave the list.
    await pg.click('#ownOpen');await pg.keyboard.press('/');assert.ok(await pg.isHidden('#own')&&await pg.isVisible('#finder'));
    await pg.click('#ownOpen');assert.ok(await pg.isVisible('#own')&&await pg.isHidden('#finder'));
    await pg.evaluate(()=>{location.hash='#quiz=student&question=ptc'});await pg.waitForFunction(()=>histo.quiz()?.state==='ask');assert.ok(await pg.isHidden('#own')&&await pg.isVisible('#quizCard'));
    await pg.context().close()
  }

  // As a tour, here and on the phone of someone who scans the code.
  async function tour(){
    const mine={title:'Kidney & <i>more</i>',entries:[...LIST.entries,{at:'vhl',ask:''},{view:{x:-100.3765,y:752.1415,w:900,pl:0,sex:0,path:'amyloid',stain:'congo'},title:'Seen <img src=x onerror=alert(1)>',ask:''}]};
    const pg=await reader('',{list:mine});
    const total=4+4+1;assert.deepEqual(await pg.locator('#ownRoutes option').count(),1);
    await pg.click('#ownNew');await pg.click('#ownOpen');await pg.click('#ownTourShare');
    assert.equal(await pg.textContent('#shareTitle'),'Kidney & ‹i›more‹/i› · '+total+' stops');assert.match(await pg.getAttribute('#shareCode','src'),/^data:image\/png/);
    await pg.click('#shareCopy');const link=await pg.evaluate(()=>window.copied);await pg.click('#shareKeep');
    await pg.click('#ownTour');await settled(pg);assert.ok(await pg.isHidden('#own')&&await pg.isHidden('#ownBar')&&await pg.isVisible('#ownShare'));
    assert.ok(await pg.isVisible('#shareCorner'),'the code stays with its tour');
    const titles=()=>pg.locator('#stops .t').allTextContents();
    assert.deepEqual((await titles()).slice(0,4),['Glomerulus','Wire loops · Lupus','Crypt abscess · UC','Renal tubule']);assert.equal((await titles()).at(-1),'Seen ‹img src=x onerror=alert(1)›');
    assert.equal(await pg.textContent('#count'),'1 / '+total);
    // Each stop brings its own tissue and stain.
    const walk=async p=>{const out=[];for(let i=0;i<total;i++){out.push(await where(p));await p.evaluate(()=>document.getElementById('next').click());await settled(p)}return out};
    const seen=await walk(pg);assert.deepEqual(seen.map(s=>s.split(',').slice(0,2).join()).filter((s,i)=>i<4||i===total-1),[',','lupus,','uc,',',','amyloid,congo']);
    await pg.click('#stops button:not(.edit) >> nth=2');await settled(pg);await pg.waitForFunction(()=>location.hash.endsWith('&stop=3'));
    // A reload, and Back, return to the same stop of the reader's own tour.
    await pg.reload();await settled(pg);assert.equal(await pg.textContent('#count'),'3 / '+total);assert.match(await pg.textContent('#stops .intro'),/^Your own tour with 9 stops/);
    // Changing the list changes the tour on view, which stays at its stop.
    await pg.click('#stops .edit');await pg.locator('.drop').nth(0).click();await pg.click('#ownBack');
    assert.equal(await pg.textContent('#count'),'2 / '+(total-1));assert.equal((await titles())[0],'Wire loops · Lupus');
    // Even in flight to a stop that is just being taken out.
    const flying=await reader('',{list:{title:'',entries:LIST.entries.slice(0,3)},reducedMotion:'no-preference'});
    await flying.click('#ownNew');await flying.click('#ownOpen');await flying.locator('.what').nth(1).click();await settled(flying);
    await flying.evaluate(()=>document.querySelectorAll('.what')[2].click());await flying.waitForFunction(()=>histo.flying());await flying.evaluate(()=>document.querySelectorAll('.drop')[2].click());
    assert.ok(await flying.evaluate(()=>histo.flying()),'still in flight');await settled(flying);
    await flying.waitForFunction(()=>document.querySelectorAll('#stops .t').length===2);assert.equal(await flying.textContent('#count'),'–');await flying.context().close();
    // A change made in a case is there on the way back to the tour. An empty list has none.
    await pg.click('#pathways');await pg.click('#caseList [data-case=ptc]');await settled(pg);assert.ok(await pg.isHidden('#ownShare'));
    await pg.click('#stops .add >> nth=0');await pg.click('#tours');assert.equal((await titles()).length,total);assert.match((await titles()).at(-1),/ · Thyroid carcinoma$/);
    await pg.click('#pathways');await pg.click('#ownOpen');await pg.click('#ownClear');await pg.click('#ownClear');await pg.click('#ownBack');await pg.click('#tours');
    assert.equal(await pg.inputValue('#tourChoice'),'basic');assert.ok(await pg.isHidden('#ownShare')&&(await titles()).length>40);

    // Someone else opens the link. Nothing in it can become part of the page.
    const other=await reader('#'+link.split('#')[1],{viewport:{width:390,height:780},hasTouch:true,isMobile:true});
    assert.equal(await other.evaluate(()=>document.querySelectorAll('#stops i,#stops img,#title img,#title i').length),0);
    assert.equal(await other.textContent('#count'),'1 / '+total);assert.equal((await list(other)).length,0);
    assert.equal(await other.textContent('#title.on .t'),'Glomerulus','the first stop introduces itself');
    const same=await walk(other);assert.deepEqual(same.map(s=>s.split(',').slice(0,2).join()),seen.map(s=>s.split(',').slice(0,2).join()));
    same.forEach((s,i)=>{const [a,b]=[s,seen[i]].map(t=>t.split(',').slice(2,4).map(Number));if(i)assert.ok(Math.hypot(a[0]-b[0],a[1]-b[1])<2,'stop '+(i+1)+' is elsewhere')});
    await other.tap('#hide');assert.match(await other.textContent('#stops .intro'),/^A tour from a link with 9 stops/);
    assert.equal(await other.evaluate(()=>document.getElementById('tourChoice').selectedOptions[0].textContent),'Kidney & ‹i›more‹/i› · '+total);
    await other.tap('#stops .edit');assert.deepEqual((await list(other)).length,mine.entries.length);
    // Codes that have gone are left out. If all have gone, the ordinary tour opens.
    const gone=await reader('#tour=own&set=ZZZZZ'+link.split('set=')[1].slice(0,5)+'&stop=9');
    assert.match(await gone.textContent('#linkMessage'),/^One stop of this tour is no longer available/);assert.equal(await gone.textContent('#count'),'1 / 1');
    const none=await reader('#tour=own&set=ZZZZZ');assert.match(await none.textContent('#linkMessage'),/no longer available/);assert.ok(await none.locator('#stops button').count()>40);
    await Promise.all([pg,other,gone,none].map(p=>p.context().close()))
  }

  // On a slow phone, the card of the first stop waits until there is tissue to go with it. The test
  // lets the tissue come and the page takes the time, so it makes no difference how busy the machine is.
  async function intro(){
    const card=pg=>pg.waitForFunction(()=>window.histo?.pending()&&document.querySelector('#title.on'));
    const pg=await reader('#tour=own&set=9D5UH&stop=1',{hold:true});
    await card(pg);await pg.waitForTimeout(4500);   // (longer than it stays otherwise)
    assert.deepEqual(await pg.evaluate(()=>[document.querySelectorAll('#title.on .t').length,histo.pending()>0]),[1,true]);
    assert.equal(await pg.textContent('#title .t'),'Glomerulus');
    const stayed=await pg.evaluate(()=>new Promise(done=>{
      let from=0;window.tissue=true;
      const look=()=>{
        if(!from&&!histo.pending())from=performance.now();
        if(document.querySelector('#title.on'))setTimeout(look,20);else done(from?performance.now()-from:-1)};
      look()}));
    assert.ok(stayed>2500,'the card stays with its tissue for '+Math.round(stayed)+' ms');
    // Whoever moves the slide has seen enough.
    const quick=await reader('#tour=own&set=9D5UH',{hold:true});await card(quick);
    await quick.mouse.move(900,400);await quick.mouse.down();await quick.mouse.move(860,430,{steps:3});await quick.mouse.up();
    await quick.waitForFunction(()=>!document.querySelector('#title.on'));assert.ok(await quick.evaluate(()=>histo.pending()>0));
    await Promise.all([pg,quick].map(p=>p.context().close()))
  }

  // As a quiz, with the same questions for everyone.
  async function quiz(){
    const entries=[{at:'lupus/wire-loops',ask:'here'},{...LIST.entries[3],ask:'name:Proximal convoluted tubule'},{at:'uc/crypt-abscess',ask:'q:find-uc-a-crypt-abscess'},{at:'vhl',ask:'q:vhl'},{at:'t/glomerulus',ask:''},
      {view:{x:-100.3765,y:752.1415,w:900,pl:0,sex:0,path:'amyloid',stain:'congo'},title:'Mine',ask:'here'},{at:'lupus/wire-loops',ask:'here'}];
    const pg=await reader('',{list:{title:'Renal round',entries}});
    await pg.click('#ownNew');await pg.click('#ownOpen');await pg.click('#ownLevel [data-level=resident]');await pg.click('#ownQuizShare');
    assert.equal(await pg.textContent('#shareTitle'),'Renal round · 5 questions for residents');await pg.click('#shareCopy');
    const link=await pg.evaluate(()=>window.copied);await pg.click('#shareKeep');await pg.click('#ownQuiz');await settled(pg);
    assert.ok(await pg.isHidden('#own')&&await pg.isHidden('#ownBar')&&await pg.isHidden('#addView')&&await pg.isVisible('#shareCorner'));
    assert.equal(await hash(pg),'#'+link.split('#')[1]);assert.match(link,/#quiz=resident&set=[0-9A-Z]+$/);
    const other=await reader('#'+link.split('#')[1],{viewport:{width:390,height:780},hasTouch:true,isMobile:true});
    const right=['Lupus nephritis','Proximal convoluted tubule','Crypt abscess','Von Hippel–Lindau syndrome'];
    for(let i=0;i<5;i++){
      const [q,r]=await Promise.all([pg,other].map(p=>p.evaluate(()=>histo.quiz())));
      assert.deepEqual([r.id,r.name,r.field,r.round],[q.id,q.name,q.field,5]);if(right[i])assert.equal(q.name,right[i]);
      const text=await pg.evaluate(()=>document.getElementById('side').innerText+document.title);
      if(q.format==='name')assert.ok(!text.includes(q.name)&&!/Mine|Renal tubule/.test(text),q.name+' shows');
      assert.equal(await pg.isVisible('#quizRing'),i===1);
      // The view keeps its stain. Its answer opens the case without marking one of its findings.
      if(i===4){
        assert.deepEqual((await where(pg)).split(',').slice(0,2),['amyloid','congo']);
        const before=await where(pg);await pg.fill('#quizInput',q.name);await pg.press('#quizInput','Enter');
        assert.equal(await pg.textContent('#quizVerdict'),'Correct');assert.equal(await where(pg),before);
        assert.equal(await pg.locator('#stops [aria-current=true]').count(),0);assert.equal(await pg.textContent('#count'),'–');
        await pg.click('#next');await settled(pg);assert.equal((await pg.textContent('#count')).split(' ')[0],'1')
      }else await pg.click('#quizGiveUp');
      await other.evaluate(()=>document.getElementById('quizGiveUp').click());
      for(const p of [pg,other]){await p.evaluate(()=>document.getElementById('quizNext').click());await settled(p)}
    }
    assert.equal(await pg.textContent('#quizScore'),'1 of 5 correct');
    // Students get four choices, the same ones for everyone.
    const choices=async p=>{const out=[];for(let i=0;i<5;i++){out.push(await p.locator('#quizChoices button').allTextContents());await p.evaluate(()=>{document.getElementById('quizGiveUp').click();document.getElementById('quizNext').click()});await settled(p)}return out};
    for(const p of [pg,other]){await p.evaluate(h=>{location.hash=h},'#'+link.split('#')[1].replace('resident','student'));await p.waitForFunction(()=>histo.quiz()?.state==='ask'&&location.hash.includes('student'));await settled(p)}
    const [these,those]=await Promise.all([pg,other].map(choices));assert.deepEqual(those,these);
    assert.deepEqual(these.map(c=>c.length),[4,4,0,4,4]);these.forEach((c,i)=>assert.ok(i===2||i>3||c.includes(right[i])));
    assert.equal((await list(pg)).length,7,'the list is as it was');
    // In a case, a structure can be the answer too. Then neither the site nor the case may say so.
    const inside=await reader('',{list:{title:'',entries:['Glomerulus','Proximal convoluted tubule'].map((n,i)=>({view:{x:-100.3765+i/9,y:752.1415,w:300,pl:0,sex:0,path:'lupus',stain:''},title:'Mine',ask:'name:'+n}))}});
    await inside.click('#ownNew');await inside.click('#ownOpen');await inside.click('#ownQuiz');await settled(inside);
    for(const name of ['Glomerulus','Proximal convoluted tubule']){
      assert.deepEqual(await inside.evaluate(()=>[histo.quiz().name,histo.pathology()]),[name,'lupus']);await inside.waitForTimeout(200);
      const text=await inside.evaluate(()=>[...document.getElementById('quiz').querySelectorAll('h2,p,#quizSite')].filter(e=>e.getClientRects().length).map(e=>e.textContent).join(' | '));
      assert.ok(!text.includes(name)&&!/lupus|Finding the site/i.test(text),text);assert.equal(await inside.isVisible('#quizRing'),/ring/.test(text),text);assert.equal(/ring/.test(text),name!=='Glomerulus');
      await inside.click('#quizGiveUp');await settled(inside);assert.equal(await inside.isVisible('#quizRing'),name!=='Glomerulus');await inside.click('#quizNext');await settled(inside)
    }
    await inside.context().close();
    await Promise.all([pg.context().close(),other.context().close()])
  }

  // On a phone, everything is in reach of a finger and nothing runs over the edge.
  async function phone(){
    const pg=await reader('',{list:LIST,viewport:{width:360,height:640},hasTouch:true,isMobile:true});
    const fits=async(what,min=30)=>{
      const bad=await pg.evaluate(([what,min])=>[...document.querySelectorAll(what)].filter(e=>e.getClientRects().length).map(e=>[e.id||e.className,e.getBoundingClientRect()])
        .filter(([,r])=>r.left<0||r.right>innerWidth+.5||Math.min(r.height)<min).map(([n,r])=>n+' '+[r.left,r.right,r.height].map(Math.round)),[what,min]);
      assert.deepEqual(bad,[],'too small or over the edge')
    };
    if(await pg.isHidden('#side'))await pg.tap('#hide');
    await fits('#ownNew,#tourChoice',34);await pg.tap('#ownNew');await fits('#ownBar button,#addView,.add',34);
    assert.ok(await pg.isHidden('#bar'));
    // Collecting does not add a row to the bar below.
    const tall=()=>pg.evaluate(()=>document.getElementById('where').offsetHeight),before=await tall();
    await pg.evaluate(()=>{location.hash='#case=lupus&finding=wire-loops'});await settled(pg);
    await pg.tap('#addView');assert.equal(await pg.textContent('#linkMessage'),'Taken out of your list');assert.equal(await tall(),before);await pg.tap('#addView');
    await pg.tap('#hide');await pg.tap('#ownOpen');await fits('#ownBack,.grip,.drop,#own select,#ownTitle,.ownGo button,#ownLevel button',34);
    assert.notEqual(await pg.evaluate(()=>document.activeElement.tagName),'INPUT','no keyboard until the reader wants to type');
    // Dragging the handle moves the entry, not the list.
    const box=await pg.locator('.grip').nth(0).boundingBox(),to=await pg.locator('.grip').nth(1).boundingBox(),touch=await pg.context().newCDPSession(pg);
    const send=(type,y)=>touch.send('Input.dispatchTouchEvent',{type,touchPoints:type==='touchEnd'?[]:[{x:box.x+12,y}]});
    await send('touchStart',box.y+12);for(let i=1;i<=8;i++)await send('touchMove',box.y+12+(to.y-box.y+36)*i/8);await send('touchEnd');
    assert.deepEqual((await list(pg)).slice(0,2).map(e=>e.at),['uc/crypt-abscess','t/glomerulus']);
    await pg.tap('#ownDone, #ownBack');await pg.context().close()
  }
  const only=process.argv.slice(2),all={quiet,collect,edit,tour,intro,quiz,phone};
  await Promise.all(Object.entries(all).filter(([k])=>!only.length||only.includes(k)).map(([k,run])=>run().catch(e=>{e.message=k+': '+e.message;throw e})));
  assert.deepEqual(errors,[]);await b.close();
  console.log('Own tours and quizzes passed: collecting, the list, its tour and quiz, their links, and a phone')
})().catch(e=>{console.error(e);process.exit(1)});
