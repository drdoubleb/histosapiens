// The quiz on the page: what a reader sees, types and presses, on a desktop and a phone.
// Plain tiles stand in for the tissue. tools/tests/quiz.js checks the questions against the engine.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,engine,ROOT}=require('../lib.js');
const SITE='http://localhost/',cases=new Map(engine().pathologies.map(c=>[c.id,c]));
const plain=s=>s.toLowerCase().replace(/[^a-z0-9]+/g,' ').trim();
(async()=>{
  const b=await browser(),errors=[];
  async function reader(address='',options={}){
    const c=await b.newContext({viewport:{width:1280,height:800},reducedMotion:'reduce',...options});
    c.setDefaultTimeout(8000);
    await c.route('**/*',r=>r.request().url().split('#')[0]===SITE?r.fulfill({path:path.join(ROOT,'index.html')}):r.abort());
    await c.addInitScript(()=>{
      let seed=7;Math.random=()=>(seed=seed*48271%2147483647)/2147483647;
      window.Worker=class{
        postMessage(q){
          const data={id:q.id,key:q.key};
          if(q.samples)data.samples=Array.from({length:q.samples.length/2},()=>['Secret organ','Secret part',false,null]);
          else if(q.find)data.loc=[q.x,q.y];
          else if(q.n||q.w)data.buf=new Uint32Array(q.n?q.n*q.n:q.w*q.h).fill(0xffd4a0ee).buffer;
          else Object.assign(data,{organ:'Secret organ · level',part:'Secret part'});
          setTimeout(()=>this.onmessage?.({data}),2)
        }
        terminate(){}
      }
    });
    const pg=await c.newPage();pg.on('pageerror',e=>errors.push(address+' '+e.message));
    // A link to one question is for its author. The page takes its ID out of the address.
    await pg.goto(SITE+address);await pg.waitForFunction(()=>window.histo&&!histo.pending()&&!location.hash.includes('question'));
    return pg
  }
  const now=pg=>pg.evaluate(()=>histo.quiz()),view=pg=>pg.evaluate(()=>[...histo.view(),...histo.mode()]);
  const settled=pg=>pg.waitForFunction(()=>!histo.flying()&&!histo.pending());
  const hash=pg=>pg.evaluate(()=>location.hash);
  const start=async pg=>{await pg.click('#quizStart');await settled(pg)};
  // Everything a reader or a screen reader could come across, apart from the answers on offer.
  const shown=pg=>pg.evaluate(()=>{
    const out=[document.title,location.href];
    for(const e of document.querySelectorAll('body *')){
      if(e.closest('#quizChoices,#quizNames,script,style')||!e.getClientRects().length||getComputedStyle(e).visibility!=='visible')continue;
      for(const a of ['title','aria-label','placeholder'])if(e.hasAttribute(a))out.push(e.getAttribute(a));
      for(const n of e.childNodes)if(n.nodeType===3)out.push(n.data)
    }
    return out.join(' ')
  });
  async function secret(pg,q,when){
    const text=' '+plain(await shown(pg))+' ',c=cases.get(q.id.replace(/-\d$/,''));
    for(const name of [q.name,...c?[c.name,c.short]:[]])assert.ok(!text.includes(' '+plain(name)+' '),q.id+' '+when+' shows '+name);
    assert.ok(!text.includes('secret part'),q.id+' '+when+' names the tissue');
    // A diagnosis comes with its site. For a normal structure the site is a hint.
    if(c)await pg.waitForFunction(()=>/^(?!Finding)[A-Z]/.test(document.getElementById('quizSite').textContent));
    else assert.ok(!text.includes('secret organ'),q.id+' '+when+' names the site')
  }

  // Choose what to be asked. The address keeps the choice.
  async function setup(){
    const pg=await reader();
    await pg.click('#quizTab');
    await pg.waitForFunction(()=>location.hash==='#quiz=student');
    const number=async s=>Number((await pg.textContent(s)).match(/\d+/)[0]);
    const core=[await number('[data-kind=histology]'),await number('[data-kind=pathology]')];
    await pg.click('[data-level=resident]');
    const all=[await number('[data-kind=histology]'),await number('[data-kind=pathology]')];
    assert.ok(core[0]<all[0]&&core[1]<all[1]);
    await pg.click('[data-kind=histology]');await pg.click('[data-area="Oral cavity"]');await pg.click('[data-area=Breast]');
    await pg.waitForFunction(()=>location.hash==='#quiz=resident&include=pathology&area=oral-cavity&area=breast');
    const few=await number('[data-area="Oral cavity"]')+await number('[data-area=Breast]');
    assert.equal(await pg.textContent('#quizStart'),'Start '+Math.min(10,few)+' questions');
    // The last kind cannot be switched off, only exchanged.
    await pg.click('[data-kind=pathology]');
    assert.equal(await pg.getAttribute('[data-kind=histology]','aria-pressed'),'true');
    const kept=await reader('#quiz=resident&include=histology&area=skin');
    assert.equal(await kept.getAttribute('[data-area=Skin]','aria-pressed'),'true');
    assert.equal(await kept.getAttribute('[data-kind=pathology]','aria-pressed'),'false');
    assert.equal(await kept.getAttribute('[data-level=resident]','aria-pressed'),'true');
    // Another tab closes the quiz.
    await kept.click('#tours');assert.ok(await kept.isHidden('#quiz'));assert.ok(await kept.isVisible('#stops'));
    await kept.waitForFunction(()=>!location.hash.includes('quiz'));
    await Promise.all([pg.context().close(),kept.context().close()])
  }

  // Play whole rounds. Until the reader answers, nothing gives the answer away.
  async function rounds(address,seed){
    const pg=await reader(address);
    await pg.evaluate(n=>{for(let i=0;i<n;i++)Math.random()},seed);
    const asked=new Set();
    for(let round=0;round<2;round++){
      if(round)await pg.click('#quizAgain');
      await start(pg);
      const names=new Set();
      for(let i=0;i<10;i++){
        const q=await now(pg);
        assert.equal(q.state,'ask');assert.ok(!names.has(q.name),q.name+' came up twice');names.add(q.name);
        assert.ok(!asked.has(q.id),q.id+' came back in the next round');asked.add(q.id);
        assert.equal(await pg.textContent('#quizCount'),'Question '+(i+1)+' of 10');
        await secret(pg,q,'at first');
        const taken=i%4;
        for(let k=0;k<taken&&!await pg.isDisabled('#quizHint');k++){
          await pg.click('#quizHint');await settled(pg);await secret(pg,q,'after hint '+(k+1))
        }
        const right=i%3>0;
        if(await pg.isVisible('#quizTyped')){
          if(right){await pg.fill('#quizInput',q.name);assert.equal(await pg.getAttribute('#quizName0','aria-selected'),'true');await pg.press('#quizInput','Enter')}
          else await pg.click('#quizGiveUp')
        }else await pg.locator('#quizChoices button').evaluateAll((bs,[name,right])=>bs.find(b=>(b.textContent===name)===right).click(),[q.name,right]);
        assert.equal(await pg.getAttribute('#quizVerdict','data-right'),right?'1':await pg.textContent('#quizVerdict')==='The answer'?'':'0');
        assert.equal(await pg.textContent('#quizName'),q.name);
        const done=await now(pg);assert.equal(done.state,cases.has(q.id.replace(/-\d$/,''))?'case':'place');
        await pg.click('#quizNext');await settled(pg)
      }
      assert.equal((await now(pg)).state,'done');assert.equal(await pg.textContent('#quizScore'),'6 of 10 correct');
      assert.equal(await pg.locator('#quizReview button').count(),10);
    }
    await pg.context().close()
  }

  // The answer opens the case under the same camera, ready to compare.
  async function reveal(){
    const names={cin1:'Low-grade squamous intraepithelial lesion (CIN1)',cin3:'High-grade squamous intraepithelial lesion (CIN3)'};
    const pg=await reader('#quiz=resident&question=cin1&question=cin3');await settled(pg);
    assert.deepEqual((await now(pg)).round,2);
    const q=await now(pg),before=await view(pg);
    // Enter does not guess. It marks the first of several names, and takes a marked one.
    await pg.fill('#quizInput','squam');await pg.press('#quizInput','Enter');
    assert.equal((await now(pg)).state,'ask');assert.equal(await pg.getAttribute('#quizName0','aria-selected'),'true');
    await pg.press('#quizInput','ArrowDown');assert.equal(await pg.getAttribute('#quizName1','aria-selected'),'true');
    await pg.press('#quizInput','Escape');assert.ok(await pg.isHidden('#quizNames'));
    await pg.fill('#quizInput','qwerty');assert.match(await pg.textContent('#quizNote'),/No answer by that name/);
    // Normal tissue is there to compare and says nothing about the diagnosis.
    await pg.click('#quizNormal');assert.equal(await pg.evaluate(()=>histo.pathology()),'');
    await secret(pg,q,'beside normal tissue');
    const wrong=q.id==='cin1'?'cin3':'cin1';
    await pg.fill('#quizInput',names[wrong]);await pg.press('#quizInput','Enter');
    assert.equal(await pg.textContent('#quizVerdict'),'Not this time');
    assert.equal(await pg.evaluate(()=>histo.pathology()),q.id);assert.deepEqual(await view(pg),before);
    assert.ok(await pg.isVisible('#caseTitle')&&await pg.isVisible('#stops [aria-current=true]'));
    await pg.waitForFunction(id=>location.hash.startsWith('#case='+id+'&finding='),q.id);
    assert.ok(!(await hash(pg)).includes('zoom'),'an unmoved field keeps the short link');
    // See what was answered in the same field. The quiz waits meanwhile.
    await pg.click('#quizOther');assert.equal(await pg.evaluate(()=>histo.pathology()),wrong);assert.deepEqual(await view(pg),before);
    await pg.click('#showNormal');await pg.keyboard.press('ArrowRight');await settled(pg);
    assert.ok(await pg.isVisible('#quizNext'));
    await pg.click('#quizNext');await settled(pg);
    assert.equal((await now(pg)).id,wrong);await secret(pg,await now(pg),'after a related case');
    // End early. Only answered questions count, and each can be opened again.
    await pg.click('#quizTop .end');assert.equal(await pg.textContent('#quizScore'),'0 of 1 correct');
    assert.deepEqual((await view(pg)).slice(3),[0,0],'back to the section and anatomy from before');
    await pg.click('#quizReview button');assert.equal((await now(pg)).state,'case');
    assert.equal(await pg.textContent('#quizNext'),'See results');await pg.click('#quizNext');
    assert.equal((await now(pg)).state,'done');
    await pg.click('#quizRetry');await settled(pg);
    assert.deepEqual([(await now(pg)).id,(await now(pg)).round],[q.id,1]);
    await pg.click('#quizTop .end');assert.equal((await now(pg)).state,'setup','nothing to score');
    await pg.context().close()
  }

  // A question about a normal structure keeps the reader near its field and its ring on the spot.
  async function near(){
    const pg=await reader('#quiz=student&question=structure-paneth-cell-digestive');await settled(pg);
    const q=await now(pg),before=await view(pg);assert.equal(q.name,'Paneth cell');
    const back=async()=>{await settled(pg);(await view(pg)).forEach((v,i)=>assert.ok(Math.abs(v-before[i])<before[2],'back to the field'))};
    const ring=()=>pg.evaluate(()=>{const r=document.getElementById('quizRing').getBoundingClientRect();return [r.x+r.width/2,r.y+r.height/2]});
    const [x,y]=await ring(),panel=await pg.locator('#side').boundingBox();
    assert.ok(Math.abs(x-(panel.x+panel.width+1280)/2)<2,'the ring is centered beside the panel');
    // These keys would name the tissue, move to another section or leave the field.
    for(const key of ['a','l','s','v','p','0','Home','/','ArrowRight','PageDown',' '])await pg.keyboard.press(key);
    assert.deepEqual(await view(pg),before);assert.equal((await now(pg)).state,'ask');assert.ok(await pg.isHidden('#finder'));
    await pg.mouse.move(x+90,y+60);await pg.waitForTimeout(350);await secret(pg,q,'under the pointer');
    await pg.mouse.click(x+90,y+60);await pg.waitForTimeout(150);await secret(pg,q,'after a click');
    await pg.mouse.down();await pg.mouse.move(x+50,y+100,{steps:4});await pg.mouse.up();
    const moved=await ring();assert.ok(Math.hypot(moved[0]-x+40,moved[1]-y-40)<1.5,'the ring follows the tissue');
    await pg.click('#quizBack');await back();
    for(let i=0;i<12;i++)await pg.keyboard.press('-');await settled(pg);
    await pg.mouse.move(x,y);for(let i=0;i<25;i++)await pg.mouse.wheel(0,400);
    await pg.waitForTimeout(100);const far=await view(pg);
    assert.ok(far[2]>before[2]*3&&far[2]<=before[2]*4.01,'zoomed out by '+far[2]/before[2]);
    assert.ok(await pg.isHidden('#obj [data-m=fit]'));
    // The clue, the site, then a wider view.
    await pg.click('#quizBack');await back();
    for(let i=0;i<3;i++)await pg.click('#quizHint');
    await settled(pg);assert.ok(await pg.isDisabled('#quizHint'));
    const hints=await pg.locator('#quizHints li').allTextContents();
    assert.match(hints[0],/granules/);assert.match(hints[1],/^Area: Digestive$/);assert.match(hints[2],/^Wider view/);
    assert.ok((await view(pg))[2]>before[2]*2.5);await secret(pg,q,'in a wider view');
    // Number keys choose. The label then names the tissue in the ring.
    assert.equal(await pg.locator('#annotations text').count(),0);
    const at=await pg.locator('#quizChoices button').evaluateAll((bs,name)=>bs.findIndex(b=>b.textContent===name),q.name);
    await pg.keyboard.press(String(at+1));assert.equal(await pg.textContent('#quizVerdict'),'Correct, with 3 hints');
    await pg.waitForSelector('#inspect.pinned');assert.equal(await pg.textContent('#inspectPart'),'Secret part');
    assert.ok(await pg.isVisible('#quizWhy'));await pg.waitForFunction(()=>location.hash.includes('zoom='));
    await pg.waitForSelector('#annotations text',{state:'attached'});
    // An answer that is right as far as it goes gets a second try.
    const typed=await reader('#quiz=resident&question=structure-paneth-cell-digestive');await settled(typed);
    await typed.fill('#quizInput','small intestine');await typed.press('#quizInput','Enter');
    assert.equal((await now(typed)).state,'ask');assert.match(await typed.textContent('#quizNote'),/^Small intestine is close/);
    await typed.fill('#quizInput','paneth');await typed.press('#quizInput','Enter');
    assert.equal(await typed.textContent('#quizVerdict'),'Correct');
    await Promise.all([pg.context().close(),typed.context().close()])
  }

  // An address typed or followed in the middle of a question wins.
  async function leave(){
    const pg=await reader('#quiz=student&question=ptc');await settled(pg);
    await pg.evaluate(()=>{location.hash='#case=mcl'});await pg.waitForFunction(()=>histo.pathology()==='mcl');
    assert.equal(await now(pg),'');assert.ok(await pg.isVisible('#caseTitle')&&await pg.isVisible('#crumb'));
    assert.equal(await pg.textContent('#hide'),'Menu');
    // After an answer the quiz waits while the reader follows a link to a related syndrome.
    await pg.evaluate(()=>{location.hash='#quiz=student&question=mtc'});await pg.waitForFunction(()=>histo.quiz().state==='ask');
    await pg.click('#quizGiveUp');await pg.click('#stops [data-related]');
    await pg.waitForFunction(()=>/^men2/.test(histo.pathology()));assert.ok(await pg.isVisible('#quizNext'));
    await pg.click('#quizNext');assert.equal(await pg.textContent('#quizScore'),'0 of 1 correct');
    await pg.click('#pathways');assert.ok(await pg.isHidden('#quiz')&&await pg.isVisible('#caseList'));
    await pg.context().close()
  }

  // On a phone the question sits above the tissue, and the field in the space below it.
  async function phone(){
    const pg=await reader('#quiz=student&question=mcl&question=structure-paneth-cell-digestive',{viewport:{width:390,height:700},hasTouch:true,isMobile:true});await settled(pg);
    for(let i=0;i<2;i++){
      const q=await now(pg),side=await pg.locator('#side').boundingBox(),bar=await pg.locator('#where').boundingBox();
      assert.ok(side.height<700*.63&&side.y+side.height<bar.y-150,'the tissue has room');
      for(const box of await pg.locator('#quizCard button:visible').evaluateAll(bs=>bs.filter(b=>!b.matches('.end')).map(b=>b.getBoundingClientRect().height)))assert.ok(box>=36);
      await secret(pg,q,'on a phone');
      if(!i){
        await pg.locator('#quizChoices button').evaluateAll((bs,name)=>bs.find(b=>b.textContent!==name).click(),q.name);
        assert.ok(await pg.isVisible('#quizWhy')&&await pg.isHidden('#stops'));
        await pg.click('#showNormal');assert.ok(await pg.isVisible('#quizNext'),'comparing keeps the quiz open');
        await pg.click('#close');assert.equal(await pg.textContent('#hide'),'Quiz');assert.ok(await pg.isVisible('#quickCase'));
        await pg.click('#hide');await pg.click('#quizNext');await settled(pg)
      }else{
        await pg.click('#quizHint');await settled(pg);
        const ring=await pg.locator('#quizRing').boundingBox(),card=await pg.locator('#side').boundingBox();
        assert.ok(ring.y>card.y+card.height&&ring.y+ring.height<bar.y,'the ring is clear of the card');
        await pg.click('#close');assert.equal(await pg.textContent('#hide'),'Question');await secret(pg,q,'with the card put away')
      }
    }
    await pg.context().close()
  }

  try{
    await Promise.all([setup(),rounds('#quiz=student',0),rounds('#quiz=resident',11),rounds('#quiz=resident&include=pathology',23),reveal(),near(),leave(),phone()]);
    assert.deepEqual(errors,[]);
    console.log('quiz: setup, 60 questions without a giveaway, typed and chosen answers, hints, comparison, results, links, keys and phone passed')
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
