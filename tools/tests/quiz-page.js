// The quiz on the page: what a reader sees, types and presses, on a desktop and a phone.
// Plain tiles stand in for the tissue. tools/tests/quiz.js checks the questions against the engine.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{browser,engine,ROOT}=require('../lib.js');
const {shortCode,qrCode}=new Function(fs.readFileSync(path.join(ROOT,'src/viewer/codes.js'),'utf8')+';return {shortCode,qrCode}')();
const SITE='http://localhost/',cases=new Map(engine().pathologies.map(c=>[c.id,c]));
const onBiopsy=new Map(JSON.parse(fs.readFileSync(path.join(ROOT,'src/viewer/biopsies.json'),'utf8')).quiz.map(e=>['biopsy-'+(e.id||e.case),e.case]));
const plain=s=>s.toLowerCase().replace(/[^a-z0-9]+/g,' ').trim();
(async()=>{
  const b=await browser(),errors=[];
  async function reader(address='',options={}){
    const c=await b.newContext({viewport:{width:1280,height:800},reducedMotion:'reduce',...options});
    c.setDefaultTimeout(20000);c.setDefaultNavigationTimeout(60000);   // many pages open side by side
    await c.route('**/*',r=>r.request().url().split('#')[0]===SITE?r.fulfill({path:path.join(ROOT,'index.html')}):r.abort());
    await c.addInitScript(()=>{
      Object.defineProperty(navigator,'clipboard',{value:{writeText:async text=>{if(window.blocked)throw Error('blocked');window.copied=text}}});
      let seed=7;Math.random=()=>(seed=seed*48271%2147483647)/2147483647;
      window.Worker=class{
        postMessage(q){
          const data={id:q.id,key:q.key};
          // Tissue to click on lies within 3 px of its spot. Elsewhere there is another part.
          if(q.samples)data.samples=Array.from({length:q.samples.length/2},(_,i)=>{
            const {spot,parts}=histo.quiz(),[,,s]=histo.view(),hit=spot&&Math.hypot(q.samples[2*i]-spot[0],q.samples[2*i+1]-spot[1])<3*s;
            return window.glass?['Glass','',true,null]:['Secret organ',hit?parts?.[0]||'Secret part':'Other part',false,null]
          });
          else if(q.find)data.loc=[q.x,q.y];
          else if(q.n||q.w)data.buf=new Uint32Array(q.n?q.n*q.n:q.w*q.h).fill(0xffd4a0ee).buffer;
          else Object.assign(data,{organ:'Secret organ · level',part:'Secret part'});
          setTimeout(()=>this.onmessage?.({data}),q.samples&&window.slow||2)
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
  // A worker says what lies under a click, which takes longer than usual on a busy machine.
  const noted=pg=>pg.waitForFunction(()=>document.getElementById('quizNote').textContent);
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
    const text=' '+plain(await shown(pg))+' ',c=cases.get(onBiopsy.get(q.id)||q.id.replace(/-\d$/,''));
    assert.ok(!text.includes('secret part'),q.id+' '+when+' names the tissue');
    // A question that asks to find something says what, and in which disease.
    if(q.format==='find')return assert.ok(!text.includes('secret organ'),q.id+' '+when+' names the site');
    for(const name of [q.name,...c?[c.name,c.short]:[]])assert.ok(!text.includes(' '+plain(name)+' '),q.id+' '+when+' shows '+name);
    // A diagnosis comes with a history and its site, a syndrome with a site for each lesion.
    // For a normal structure the site is a hint.
    if(c){
      assert.match(await pg.textContent('#quizHistory'),/^A.*[.]$/,q.id);
      await pg.waitForFunction(()=>[...document.querySelectorAll('#quizLesions button')].map(b=>b.textContent.slice(4)).concat(document.querySelector('#quizLesions button')?[]:document.getElementById('quizSite').textContent).every(t=>/^(?!Finding)[A-Z]/.test(t)))
    }else assert.ok(!text.includes('secret organ')&&!await pg.textContent('#quizHistory'),q.id+' '+when+' names the site')
  }
  // Click on the slide, dx and dy px from the spot in question, and wait for the judgment.
  async function click(pg,dx=0,dy=0){
    const [x,y]=await pg.evaluate(()=>{const {spot:[x,y]}=histo.quiz(),[vx,vy,s]=histo.view();return [innerWidth/2+(x-vx)/s,innerHeight/2+(y-vy)/s]});
    await pg.mouse.click(x+dx,y+dy);await pg.waitForTimeout(550);return [x,y]
  }

  // Choose what to be asked. The address keeps the choice.
  async function setup(){
    const pg=await reader();
    await pg.click('#quizTab');
    await pg.waitForFunction(()=>location.hash==='#quiz=student');
    const number=async s=>Number((await pg.textContent(s)).match(/\d+/)[0]);
    const five=['[data-kind=histology]','[data-kind=pathology]','[data-format=name]','[data-format=find]','[data-format=biopsy]'];
    const totals=async()=>{const n=[];for(const s of five)n.push(await number(s));assert.equal(n[0]+n[1],n[2]+n[3]+n[4]);return n};
    const core=await totals();
    await pg.click('[data-level=resident]');
    const all=await totals();assert.ok(core.every((n,i)=>n<all[i]));
    await pg.click('[data-format=name]');await pg.waitForFunction(()=>location.hash==='#quiz=resident&type=find&type=biopsy');
    assert.deepEqual([await number('[data-area=""]+*')>0,await pg.getAttribute('[data-format=name]','aria-pressed')],[true,'false']);
    // Syndromes are only there to be named.
    assert.ok(await pg.isDisabled('[data-area=Syndromes]'));
    // One type alone. Pressing it again exchanges it for the other two.
    await pg.click('[data-format=find]');await pg.waitForFunction(()=>location.hash==='#quiz=resident&type=biopsy');
    assert.ok(await pg.isDisabled('[data-area="Oral cavity"]')&&await pg.isEnabled('[data-area=Digestive]'));
    // Normal tissue has no biopsies to ask about, whatever the area.
    await pg.click('[data-kind=pathology]');assert.deepEqual([await pg.textContent('#quizStart'),await pg.isDisabled('#quizStart')],['Choose another type',true]);await pg.click('[data-kind=pathology]');
    await pg.click('[data-format=biopsy]');for(const [type,on] of [['name','true'],['find','true'],['biopsy','false']])assert.equal(await pg.getAttribute('[data-format='+type+']','aria-pressed'),on);
    assert.equal(await number('[data-area=Syndromes]'),12);await pg.click('[data-format=biopsy]');
    await pg.click('[data-kind=histology]');await pg.click('[data-area="Oral cavity"]');await pg.click('[data-area=Breast]');
    await pg.waitForFunction(()=>location.hash==='#quiz=resident&include=pathology&area=oral-cavity&area=breast');
    assert.equal(await pg.textContent('#quizStart'),'Start 10 questions');
    // The last kind cannot be switched off, only exchanged.
    await pg.click('[data-kind=pathology]');
    assert.equal(await pg.getAttribute('[data-kind=histology]','aria-pressed'),'true');
    const kept=await reader('#quiz=resident&include=histology&type=name&area=skin');
    assert.equal(await kept.getAttribute('[data-area=Skin]','aria-pressed'),'true');
    assert.equal(await kept.getAttribute('[data-kind=pathology]','aria-pressed'),'false');
    assert.equal(await kept.getAttribute('[data-format=find]','aria-pressed'),'false');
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
        await secret(pg,q,'at first');const prompt=await pg.textContent('#quizPrompt');
        const taken=i%4,find=q.format==='find';
        for(let k=0;k<taken&&!await pg.isDisabled('#quizHint');k++){
          await pg.click('#quizHint');await settled(pg);await secret(pg,q,'after hint '+(k+1))
        }
        // A look at a stain says no more than its name.
        if(await pg.isVisible('#quizStain')){
          await pg.click('#quizStain');await pg.locator('#quizStains button').last().click();await settled(pg);
          await secret(pg,q,'in '+await pg.evaluate(()=>histo.stain()))
        }
        const right=i%3>0;
        if(find){
          assert.ok(await pg.isHidden('#quizTyped')&&await pg.isHidden('#quizChoices')&&await pg.isHidden('#quizStain')&&await pg.isHidden('#quizNormal'));
          if(right)await click(pg);
          else{
            await click(pg,70,50);await noted(pg);assert.equal(await pg.textContent('#quizNote'),'You clicked on “Other part.” Try once more.');
            await secret(pg,q,'after a miss');await click(pg,-70,50)
          }
          await pg.waitForFunction(()=>histo.quiz().state!=='ask')
        }else if(await pg.isVisible('#quizTyped')){
          if(right){await pg.fill('#quizInput',q.name);assert.equal(await pg.getAttribute('#quizNames0','aria-selected'),'true');await pg.press('#quizInput','Enter')}
          else await pg.click('#quizGiveUp')
        }else await pg.locator('#quizChoices button').evaluateAll((bs,[name,right])=>bs.find(b=>(b.textContent===name)===right).click(),[q.name,right]);
        assert.equal(await pg.getAttribute('#quizVerdict','data-right'),right?'1':await pg.textContent('#quizVerdict')==='The answer'?'':'0');
        assert.equal(await pg.textContent('#quizName'),q.name);
        const done=await now(pg);assert.equal(done.state,await pg.isVisible('#caseTitle')?'case':'place');
        assert.equal(await pg.isVisible('#quizRing'),find||/ring/.test(prompt),q.id+' shows or hides its ring');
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
    assert.equal((await now(pg)).state,'ask');assert.equal(await pg.getAttribute('#quizNames0','aria-selected'),'true');
    await pg.press('#quizInput','ArrowDown');assert.equal(await pg.getAttribute('#quizNames1','aria-selected'),'true');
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

  // A question on a biopsy says how it was taken. Its site stays hidden until the answer, and then a button leads there.
  async function biopsies(){
    const pg=await reader('#quiz=student&question=biopsy-pca&question=biopsy-prostate-missed&question=pca');await settled(pg);
    const plane=()=>pg.evaluate(()=>histo.mode()[1]),state=()=>pg.evaluate(()=>histo.biopsy());let told=0;
    for(let i=0;i<3;i++){
      const q=await now(pg),on=q.format==='biopsy';await secret(pg,q,'at first');
      if(!on){assert.equal(await plane(),0);assert.deepEqual([(await state()).text,(await state()).site],['',false],'the last biopsy is put away');await pg.click('#quizGiveUp');await settled(pg);assert.ok(await pg.isHidden('#biopsyBar'));await pg.click('#quizNext');continue}
      told++;const before=await view(pg),text=(await state()).text;assert.equal(await plane(),3);
      assert.equal((await state()).code,'','the label names the case');assert.equal(await pg.textContent('#quizSite'),'Prostate · 18-gauge core biopsy');assert.ok(await pg.isHidden('#biopsyBar')&&await pg.isHidden('#takeBiopsy'));
      for(const key of ['b','B','v','s'])await pg.keyboard.press(key);assert.deepEqual(await view(pg),before);
      assert.ok(await pg.isHidden('#quizNormal'),'Normal would show whether there is a lesion');await pg.click('#quizHint');await secret(pg,q,'after a hint');
      for(let k=0;k<5;k++)await pg.keyboard.press('=');await settled(pg);await pg.click('#quizBack');await settled(pg);(await view(pg)).forEach((v,k)=>assert.ok(Math.abs(v-before[k])<before[2],'back to the whole biopsy'));
      assert.ok((await pg.locator('#quizChoices button').allTextContents()).length===4);
      await pg.locator('#quizChoices button').evaluateAll((bs,name)=>bs.find(b=>b.textContent===name).click(),q.name);await settled(pg);
      assert.equal(await pg.textContent('#quizVerdict'),'Correct, with a hint');assert.ok(await pg.isVisible('#quizWhy')&&(await pg.textContent('#quizWhy')).length>20);
      assert.equal(await pg.evaluate(()=>histo.pathology()),'pca');assert.deepEqual([(await state()).text,await plane()],[text,3],'the biopsy stays for a closer look');assert.match((await state()).code,/#case=pca&.*biopsy=core18/);
      await pg.click('#biopsySite');await settled(pg);assert.deepEqual([await plane(),(await state()).site],[0,true]);assert.ok(await pg.isVisible('#quizNext'));
      await pg.click('#quizNext');await settled(pg)
    }
    assert.equal(told,2);assert.equal(await pg.textContent('#quizScore'),'2 of 3 correct');assert.deepEqual([(await view(pg)).slice(3),await pg.isHidden('#biopsyBar')],[[0,0],true]);
    await pg.click('#quizReview button >> nth=0');await settled(pg);assert.equal((await now(pg)).state,'case');await pg.click('#quizNext');await pg.context().close()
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
    // An answer that is right as far as it goes gets a second try. A resident goes from
    // the clue and the area straight to the choices.
    const typed=await reader('#quiz=resident&question=structure-paneth-cell-digestive');await settled(typed);
    await typed.click('#quizHint');await typed.click('#quizHint');assert.equal(await typed.textContent('#quizHint'),'Show choices');
    assert.ok(!(await typed.textContent('#quizHints')).includes('Wider'));
    await typed.fill('#quizInput','small intestine');await typed.press('#quizInput','Enter');
    assert.equal((await now(typed)).state,'ask');assert.match(await typed.textContent('#quizNote'),/^Small intestine is close/);
    await typed.fill('#quizInput','paneth');await typed.press('#quizInput','Enter');
    assert.equal(await typed.textContent('#quizVerdict'),'Correct, with 2 hints');
    await Promise.all([pg.context().close(),typed.context().close()])
  }

  // Find something by a click. A drag or a double-click only moves the slide.
  async function find(){
    const pg=await reader('#quiz=student&question=find-paneth-cell-digestive&question=find-chl-a-binucleate-reed-sternberg-cell');await settled(pg);
    if((await now(pg)).id!=='find-paneth-cell-digestive'){await pg.click('#quizGiveUp');await pg.click('#quizNext');await settled(pg)}
    const at=()=>pg.evaluate(()=>{const {spot:[x,y]}=histo.quiz(),[vx,vy,s]=histo.view();return [innerWidth/2+(x-vx)/s,innerHeight/2+(y-vy)/s]});
    // The marks follow the slide from one frame to the next.
    const middle=id=>pg.evaluate(async id=>{
      await new Promise(done=>requestAnimationFrame(()=>requestAnimationFrame(done)));
      const r=document.getElementById(id).getBoundingClientRect();return [r.x+r.width/2,r.y+r.height/2]
    },id);
    const close=(a,b,why)=>assert.ok(Math.hypot(a[0]-b[0],a[1]-b[1])<2.5,why+' '+a+' '+b);
    assert.equal(await pg.textContent('#quizPrompt'),'Click on a Paneth cell.');assert.ok(await pg.isHidden('#quizRing'));
    const side=await pg.locator('#side').boundingBox(),[x,y]=await at(),part=[(1280-side.x-side.width)/2,370];
    const off=Math.hypot((x-side.x-side.width-part[0])/part[0],(y-part[1])/part[1]);
    assert.ok(off>.3&&off<.75,'the spot lies off center, by '+off);
    const before=await view(pg);
    await pg.mouse.move(x+20,y);await pg.mouse.down();await pg.mouse.move(x-15,y+30,{steps:4});await pg.mouse.up();
    await pg.waitForTimeout(550);assert.equal((await now(pg)).state,'ask');
    await pg.click('#quizBack');await settled(pg);
    await pg.mouse.dblclick(...await at());await pg.waitForTimeout(550);await settled(pg);
    assert.equal((await now(pg)).state,'ask','a double-click is no answer');assert.ok((await view(pg))[2]<before[2]/2.5&&await pg.isHidden('#quizMark'));
    await pg.click('#quizBack');await settled(pg);
    // Empty glass costs nothing. A miss names the tissue and leaves one more try.
    await pg.evaluate(()=>{window.glass=true});await click(pg,60,40);await noted(pg);assert.equal(await pg.textContent('#quizNote'),'There is no tissue at that spot.');
    await pg.evaluate(()=>{window.glass=false});let from=await click(pg,60,40);close(await middle('quizMark'),[from[0]+60,from[1]+40],'the mark is where the reader clicked');
    assert.match(await pg.textContent('#quizNote'),/^You clicked on “Other part.” Try once more/);
    // The clue, then a closer view with the spot still in it.
    await pg.click('#quizHint');assert.match(await pg.textContent('#quizHints'),/granules/);await pg.click('#quizHint');await settled(pg);
    const near=await view(pg);assert.ok(Math.abs(before[2]/near[2]-2.5)<.01);from=await at();
    assert.ok(from[0]>side.x+side.width+20&&from[0]<1260&&from[1]>20&&from[1]<720,'the spot is in the closer view');assert.ok(await pg.isDisabled('#quizHint'));
    await click(pg);assert.equal(await pg.textContent('#quizVerdict'),'Correct on the second try, with 2 hints');
    assert.equal((await now(pg)).state,'place');close(await middle('quizRing'),await at(),'the ring is on the spot');assert.ok(await pg.isHidden('#quizMark'));
    await pg.waitForSelector('#inspect.pinned');assert.equal(await pg.textContent('#inspectPart'),'Secret part');
    await pg.click('#quizNext');await settled(pg);
    // In a case, two misses show the answer. Its ring stays until the reader moves on.
    // Of two clicks in a row, only the last one counts, even if the tissue is still being looked up.
    if((await now(pg)).state==='ask'){
      assert.equal(await pg.textContent('#quizSite'),'Classic Hodgkin lymphoma');
      await pg.evaluate(()=>{window.slow=400});await click(pg,60,40);await click(pg,70,40);await pg.waitForTimeout(400);
      assert.equal((await now(pg)).state,'ask');assert.match(await pg.textContent('#quizNote'),/Try once more/);
      await pg.evaluate(()=>{window.slow=0});await click(pg,-60,40);
      assert.equal(await pg.textContent('#quizVerdict'),'Not this time');assert.match(await pg.textContent('#quizGiven'),/^You clicked on “Other part.”$/);
      assert.equal(await pg.textContent('#quizName'),'Binucleate Reed–Sternberg cell');assert.equal((await now(pg)).state,'case');
      assert.ok(await pg.isVisible('#quizMark'));close(await middle('quizRing'),await at(),'the ring is on the answer');
      assert.equal(await pg.evaluate(()=>[histo.pathology(),histo.stain()].join()),'chl,');
      await pg.click('#next');await settled(pg);assert.ok(await pg.isHidden('#quizRing')&&await pg.isHidden('#quizMark'));
      await pg.click('#quizNext')
    }
    const rows=await pg.locator('#quizReview button').allTextContents();
    assert.ok(rows.some(t=>/Find: Paneth cell.*on the second try/.test(t)),rows.join(' | '));
    await pg.locator('#quizReview button',{hasText:'Paneth'}).click();await settled(pg);
    close(await middle('quizRing'),await at(),'the ring returns');await pg.context().close()
  }

  // A hint can open another finding. There is a way back to the one in question.
  async function back(){
    const pg=await reader('#quiz=resident&question=ptc');await settled(pg);
    const first=await view(pg),{field}=await now(pg),same=(a,b)=>a.every((v,i)=>Math.abs(v-b[i])<first[2]);
    for(let i=0;i<4&&(await now(pg)).field===field;i++){await pg.click('#quizHint');await settled(pg)}
    const other=await view(pg);assert.ok((await now(pg)).field!==field&&!same(other,first));
    await pg.click('#quizBack');await settled(pg);assert.equal((await now(pg)).field,field);assert.ok(same(await view(pg),first));
    await pg.click('#quizHints button');await settled(pg);assert.ok(same(await view(pg),other));
    await pg.context().close()
  }

  // Look at stains before answering. The answer keeps the one on view.
  async function stains(){
    const pg=await reader('#quiz=resident&question=chl&question=hpylori');await settled(pg);
    for(let i=0;i<2;i++){
      const q=await now(pg),names=()=>pg.locator('#quizStains button').allTextContents(),pressed=()=>pg.textContent('#quizStains [aria-pressed=true]');
      assert.ok(await pg.isHidden('#quizStains'));await pg.click('#quizStain');assert.equal(await pg.getAttribute('#quizStain','aria-expanded'),'true');
      if(q.id==='hpylori'){assert.ok(!(await names()).some(n=>/pylori/.test(n)));await pg.click('#quizGiveUp');await pg.click('#quizNext');await settled(pg);continue}
      assert.deepEqual([(await names()).slice(0,2),await pressed()],[['H&E','CD20'],'H&E']);
      const before=await view(pg);
      await pg.locator('#quizStains button',{hasText:'CD30'}).click();await settled(pg);
      assert.deepEqual([await pg.evaluate(()=>histo.stain()),await pressed(),await view(pg)],['cd30','CD30',before]);
      assert.match(await pg.textContent('#quizSite'),/ · CD30$/);await secret(pg,q,'in CD30');
      await pg.click('#quizNormal');assert.deepEqual(await pg.evaluate(()=>[histo.pathology(),histo.stain()]),['','cd30']);await pg.click('#quizNormal');
      await pg.fill('#quizInput',q.name);await pg.press('#quizInput','Enter');
      assert.equal(await pg.textContent('#quizVerdict'),'Correct');assert.equal(await pg.textContent('#quizGiven'),'Stains you looked at: CD30.');
      assert.equal(await pg.getAttribute('#stains [data-stain=cd30]','aria-pressed'),'true');assert.deepEqual(await view(pg),before);
      await pg.waitForFunction(()=>location.hash.includes('stain=cd30'));
      await pg.click('#quizNext');await settled(pg)
    }
    assert.ok((await pg.locator('#quizReview button').allTextContents()).some(t=>/Hodgkin.*with stains/.test(t)));
    await pg.context().close()
  }

  // A syndrome shows one lesion after another. The history sets the anatomy.
  async function syndrome(){
    const pg=await reader('#quiz=resident&question=men2b');await settled(pg);
    const q=await now(pg),lesion=i=>pg.locator('#quizLesions button').nth(i),named=()=>pg.locator('#quizHints li').allTextContents();
    assert.equal(await pg.textContent('#quizPrompt'),'What is the syndrome?');assert.match(await pg.textContent('#quizHistory'),/^A 16-year-old boy/);
    await secret(pg,q,'at first');assert.equal(await pg.locator('#quizLesions button').count(),3);
    const first=await view(pg);assert.deepEqual(first.slice(3),[1,0],'a boy, in the coronal section');
    // From one lesion to another, even in a different section. Hints begin with the one on view.
    await lesion(2).click();await settled(pg);assert.equal((await view(pg))[4],1);assert.equal(await lesion(2).getAttribute('aria-pressed'),'true');
    await pg.click('#quizHint');await settled(pg);assert.deepEqual(await named(),['3 · Mucosal neuroma']);
    await pg.click('#quizHint');await settled(pg);assert.equal((await named())[1],'1 · Medullary thyroid carcinoma');assert.deepEqual(await view(pg),first);
    await pg.click('#quizHint');assert.equal(await pg.textContent('#quizHint'),'Show choices');await secret(pg,q,'with every lesion named');
    await pg.click('#quizNormal');assert.equal(await pg.evaluate(()=>histo.pathology()),'');await pg.click('#quizNormal');
    // Only syndromes are suggested. One abbreviation is enough.
    await pg.fill('#quizInput','neurofibro');assert.deepEqual(await pg.locator('#quizNames div').allTextContents(),['Neurofibromatosis type 1','NF2-related schwannomatosis']);
    await pg.fill('#quizInput','men2b');await pg.press('#quizInput','Enter');
    assert.equal(await pg.textContent('#quizName'),'Multiple endocrine neoplasia type 2B');assert.equal(await pg.evaluate(()=>histo.pathology()),'men2b');
    await pg.click('#quizNext');assert.deepEqual((await view(pg)).slice(3),[0,0],'back to the anatomy from before');
    await pg.context().close()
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

  // A shared round is the same for everyone who opens the link or scans the code.
  async function share(){
    const pg=await reader();await pg.click('#quizTab');
    await pg.click('[data-size="20"]');assert.equal(await pg.textContent('#quizStart'),'Start 20 questions');
    assert.equal(await pg.getAttribute('[data-size="10"]','aria-pressed'),'false');await pg.waitForFunction(()=>location.hash==='#quiz=student&count=20');
    await pg.click('#quizGo .share');assert.equal(await pg.textContent('#shareTitle'),'20 questions for medical students');
    await pg.click('#shareCopy');assert.equal(await pg.textContent('#shareCopy'),'Copied');
    const link=await pg.evaluate(()=>window.copied);assert.match(link,/^http:\/\/localhost\/#quiz=student&set=[2-9A-HJ-NP-Z]{100}$/);
    // The picture holds this link, in black on white with a border of four squares.
    const code=id=>pg.evaluate(async([id,n])=>{
      const img=document.querySelector(id),c=document.createElement('canvas'),g=c.getContext('2d');await img.decode();
      c.width=img.naturalWidth;c.height=img.naturalHeight;g.drawImage(img,0,0);
      const px=c.width/(n+8),at=k=>Math.floor((k+4.5)*px);
      return Array.from({length:n+8},(_,y)=>Array.from({length:n+8},(_,x)=>g.getImageData(at(x-4),at(y-4),1,1).data[0]?0:1))
    },[id,qrCode(link).length]);
    const border=Array(4).fill(Array(qrCode(link).length+8).fill(0)),whole=[...border,...qrCode(link).map(r=>[0,0,0,0,...r,0,0,0,0]),...border];
    assert.deepEqual(await code('#shareCode'),whole);
    // Without a clipboard the link is there to copy by hand, above the sheet.
    await pg.evaluate(()=>{window.blocked=true});await pg.click('#shareCopy');
    assert.equal(await pg.inputValue('#linkText'),link);await pg.click('#linkDialog button');await pg.evaluate(()=>{window.blocked=false});
    // Keys do nothing behind the sheet. A click beside it or Escape closes it.
    const before=await view(pg);await pg.keyboard.press('ArrowRight');await pg.keyboard.press('+');assert.deepEqual(await view(pg),before);
    await pg.mouse.click(300,400);assert.ok(await pg.isHidden('#share'));await pg.click('#quizGo .share');await pg.keyboard.press('Escape');assert.ok(await pg.isHidden('#share')&&await pg.isHidden('#shareCorner'));
    // The small copy stays while the round is played, in place of the magnification.
    await pg.click('#quizGo .share');await pg.click('#shareKeep');assert.ok(await pg.isVisible('#shareCorner')&&await pg.isHidden('#hud'));
    assert.deepEqual(await code('#shareCorner img'),whole);
    const play=async pg=>{
      const seen=[];
      for(let i=0;i<20;i++){
        await settled(pg);const {id,field,spot,state}=await now(pg);assert.equal(state,'ask');
        assert.ok(link.endsWith(await hash(pg)),'the address holds the round');
        seen.push([id,field,spot,await pg.locator('#quizChoices button').allTextContents()]);
        await pg.click('#quizGiveUp');await pg.click('#quizNext')
      }
      assert.equal((await now(pg)).state,'done');return seen
    };
    await start(pg);const mine=await play(pg);
    assert.ok(await pg.isVisible('#shareCorner'));assert.ok(new Set(mine.map(q=>q[0])).size===20&&mine.some(q=>q[3].length===4)&&mine.some(q=>!q[3].length));
    await pg.click('#quizDone .share');assert.ok(await pg.isHidden('#shareCorner'));await pg.click('#shareCopy');assert.equal(await pg.evaluate(()=>window.copied),link);await pg.click('#shareClose');
    const theirs=await reader(link.slice(SITE.length),{viewport:{width:390,height:700},hasTouch:true,isMobile:true});
    assert.deepEqual(await play(theirs),mine);await theirs.context().close();
    // Other questions put the small code away.
    await pg.click('#quizDone .share');await pg.click('#shareKeep');assert.ok(await pg.isVisible('#shareCorner'));
    await pg.click('#quizAgain');assert.ok(await pg.isHidden('#shareCorner')&&await pg.isVisible('#hud'));
    await pg.click('#quizGo .share');await pg.click('#shareKeep');await pg.click('#tours');assert.ok(await pg.isHidden('#shareCorner'));
    await pg.context().close();
    // Questions that have gone since are left out, and small letters do no harm.
    const codes=mine.slice(0,3).map(q=>shortCode(q[0]));
    const some=await reader('#quiz=resident&set='+[codes[0],'ZZZZZ',codes[1],codes[1]].join('').toLowerCase());await settled(some);
    assert.deepEqual([(await now(some)).id,(await now(some)).round],[mine[0][0],2]);
    assert.equal(await some.textContent('#quizNote'),'One of these questions is no longer available.');
    await some.click('#quizTop .share');assert.equal(await some.textContent('#shareTitle'),'2 questions for residents');await some.context().close();
    const none=await reader('#quiz=student&set=ZZZZZYYYYY');
    assert.equal((await now(none)).state,'setup');assert.match(await none.textContent('#linkMessage'),/no longer available/);await none.context().close()
  }

  // On a phone the question sits above the tissue, and the field in the space below it.
  async function phone(){
    const touch={viewport:{width:390,height:700},hasTouch:true,isMobile:true};
    const tapped=await reader('#quiz=student&question=find-melanocyte-skin',touch);await settled(tapped);
    assert.equal(await tapped.textContent('#quizPrompt'),'Tap a melanocyte.');
    // A fingertip may land beside the cell. The answer opens the card if it was put away.
    await tapped.click('#close');const spot=await tapped.evaluate(()=>{const {spot:[x,y]}=histo.quiz(),[vx,vy,s]=histo.view();return [innerWidth/2+(x-vx)/s,innerHeight/2+(y-vy)/s]});
    await tapped.touchscreen.tap(spot[0]+13,spot[1]+1);await tapped.waitForFunction(()=>histo.quiz().state==='place');
    assert.ok(await tapped.isVisible('#quizNext'));await settled(tapped);
    const circle=await tapped.locator('#quizRing').boundingBox(),above=await tapped.locator('#side').boundingBox();
    assert.ok(circle.y>above.y+above.height-22,'the ring is clear of the card');await tapped.context().close();
    const pg=await reader('#quiz=student&question=mcl&question=structure-paneth-cell-digestive',touch);await settled(pg);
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
    await Promise.all([setup(),rounds('#quiz=student',0),rounds('#quiz=resident',11),rounds('#quiz=resident&include=pathology',23),reveal(),biopsies(),near(),find(),back(),stains(),syndrome(),share(),leave(),phone()]);
    assert.deepEqual(errors,[]);
    console.log('quiz: setup, 60 questions without a giveaway, typed, chosen and clicked answers, hints, stains, biopsies, syndromes, comparison, results, shared rounds, links, keys and phone passed')
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
