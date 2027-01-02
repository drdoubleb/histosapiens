// Taking a biopsy on the page: the instruments, the slide of the biopsy, its site, links, tours, lists and a phone.
// Plain tiles stand in for the tissue. tools/tests/biopsy.js checks the tissue itself.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{browser,ROOT}=require('../lib.js');
const qrCode=new Function(fs.readFileSync(path.join(ROOT,'src/viewer/codes.js'),'utf8')+';return qrCode')();
const SITE='http://localhost/';
(async()=>{
  const b=await browser(),errors=[];
  async function reader(address='',{motion=false,...options}={}){
    const c=await b.newContext({viewport:{width:1280,height:800},reducedMotion:motion?'no-preference':'reduce',...options});
    c.setDefaultTimeout(20000);c.setDefaultNavigationTimeout(60000);   // many pages open side by side
    await c.route('**/*',r=>r.request().url().split('#')[0]===SITE?r.fulfill({path:path.join(ROOT,'index.html')}):r.abort());
    await c.addInitScript(()=>{
      Object.defineProperty(navigator,'clipboard',{value:{writeText:async text=>{window.copied=text}}});
      // What the workers were asked. On the slide of a biopsy they get its samples, and the section to take them from.
      window.jobs=[];window.tissue=['Prostate','Gland'];
      window.Worker=class{
        postMessage(q){
          if(q.warm!==undefined)return;
          jobs.push(q);
          const data={id:q.id,key:q.key};
          if(q.touch)data.at=q.touch.map(([x,y])=>window.bare?null:q.skin?[x,y,x-1,y]:[x,y,x,y-1]);
          else if(q.samples)data.samples=Array.from({length:q.samples.length/2},()=>[...tissue,false,null]);
          else if(q.find)data.loc=[q.x,q.y];
          else if(q.n||q.w)data.buf=new Uint32Array(q.n?q.n*q.n:q.w*q.h).fill(q.biopsy?0xff88bb44:0xffd4a0ee).buffer;
          else Object.assign(data,{organ:tissue[0],part:tissue[1]});
          setTimeout(()=>this.onmessage?.({data}),2)
        }
        terminate(){}
      }
    });
    const pg=await c.newPage();pg.on('pageerror',e=>errors.push(address+' '+e.message));
    await pg.goto(SITE+address);await settled(pg);return pg
  }
  // The address follows the view after a moment, which takes longer on a busy machine.
  const addressed=pg=>pg.waitForFunction(()=>/[#&]site=1(?:&|$)/.test(location.hash));
  const settled=pg=>pg.waitForFunction(()=>window.histo&&!histo.flying()&&!histo.pending()&&!histo.biopsy().lifting);
  const now=pg=>pg.evaluate(()=>histo.biopsy()),view=pg=>pg.evaluate(()=>histo.view()),mode=pg=>pg.evaluate(()=>histo.mode()),hash=pg=>pg.evaluate(()=>location.hash);
  const params=async pg=>{await pg.waitForTimeout(330);return new URLSearchParams((await hash(pg)).slice(1))};
  const close=(v,w,d,why)=>v.forEach((n,i)=>assert.ok(Math.abs(n-w[i])<d,why+': '+v+' is not '+w));
  // Where a point of the section lies on the screen
  const at=async(pg,x,y)=>pg.evaluate(([x,y])=>{const [vx,vy,s]=histo.view();return [innerWidth/2+(x*1000-vx)/s,innerHeight/2+(y*1000-vy)/s]},[x,y]);
  async function drag(pg,from,to){await pg.mouse.move(...from);await pg.mouse.down();await pg.mouse.move((from[0]+to[0])/2,(from[1]+to[1])/2,{steps:3});await pg.mouse.move(...to,{steps:3})}
  const note=pg=>pg.textContent('#biopsyNote'),visible=(pg,s)=>pg.isVisible(s);

  // From the button to a core on its slide, to its site and back, a second one, and away with them.
  async function needle(){
    const pg=await reader('#case=pca&plane=coronal&sex=male&x=10&y=909&zoom=0.4');
    assert.ok(await visible(pg,'#takeBiopsy')&&!await visible(pg,'#biopsyBar'));
    await pg.click('#takeBiopsy');assert.deepEqual([(await now(pg)).kind,await pg.getAttribute('#takeBiopsy','aria-pressed')],['needle','true']);
    assert.match(await note(pg),/^Drag from where the needle goes in/);assert.ok(!await visible(pg,'#biopsyDo'));
    await pg.keyboard.press('Escape');assert.ok(!await visible(pg,'#biopsyBar'));await pg.keyboard.press('b');assert.ok((await now(pg)).armed);
    // The slide stays where it is while the pointer draws. Shift moves it as usual.
    const before=await view(pg),[x,y]=await at(pg,2,912);
    await drag(pg,[x,y],await at(pg,14,907));close(await view(pg),before,1e-9,'the slide moved');
    await pg.waitForFunction(()=>histo.biopsy().ghost);assert.equal((await now(pg)).ghost.tool,'core18','a prostate takes an 18-gauge needle');
    await pg.mouse.up();await pg.waitForFunction(()=>histo.mode()[1]===3);await settled(pg);
    let q=await now(pg);assert.match(q.text,/^core18_2(?:\.\d+)?_91[12](?:\.\d+)?_1[34](?:\.\d+)?_907/);assert.deepEqual([q.armed,q.site,await mode(pg)],[false,false,[1,3]]);
    await pg.waitForFunction(()=>/Prostate/.test(document.getElementById('biopsyNote').textContent));assert.equal(await note(pg),'18-gauge core biopsy · Prostate · 13 mm');
    // Every tile of it comes from the coronal section of a man, with the samples attached.
    const seen=await pg.evaluate(()=>{const t=jobs.filter(q=>q.key?.includes('~'));return [t.length>3,t.every(q=>q.plane===0&&q.sex===1&&q.path==='pca'&&q.biopsy.length===1),jobs.every(q=>q.plane!==3)]});assert.deepEqual(seen,[true,true,true]);
    let p=await params(pg);assert.deepEqual([p.get('case'),p.get('biopsy'),p.get('plane'),p.get('sex'),p.has('site')],['pca',q.text,'coronal','male',false]);
    for(const s of ['#sexsw','#plsw [aria-pressed=true]'])assert.ok(!await visible(pg,s),s);
    // The whole core fits beside the panel.
    const slide=await view(pg);assert.ok(slide[2]*900>12000&&slide[2]*900<24000,'the field is '+slide[2]*900);
    // Captions stand on the bare glass beside the core.
    await pg.waitForFunction(()=>document.querySelector('#annotations:not([hidden]) rect'));
    const over=await pg.evaluate(()=>{const [vx,vy,s]=histo.view(),on=histo.biopsy().pieces.map(([l,t,r,b])=>[innerWidth/2+(l*1000-vx)/s,innerHeight/2+(t*1000-vy)/s,innerWidth/2+(r*1000-vx)/s,innerHeight/2+(b*1000-vy)/s]);
      return [...document.querySelectorAll('#annotations rect')].filter(e=>{const r=e.getBoundingClientRect();return on.some(([a,b,c,d])=>r.left<c&&r.right>a&&r.top<d&&r.bottom>b)}).length});assert.equal(over,0,'a caption covers the tissue');
    await pg.click('#biopsySite');await settled(pg);await addressed(pg);assert.deepEqual([await mode(pg),(await now(pg)).site],[[1,0],true]);p=await params(pg);assert.deepEqual([p.get('site'),p.get('biopsy')],['1',q.text]);
    assert.equal(await pg.textContent('#biopsySite'),'Back to biopsy');close((await view(pg)).slice(0,2),[8000,909500],9000,'the site is elsewhere');
    await pg.click('#biopsySite');await settled(pg);close(await view(pg),slide,1e-6,'the slide lost its place');
    // B does the same. So does the small picture of the section.
    await pg.keyboard.press('b');await settled(pg);assert.equal((await mode(pg))[1],0);await pg.keyboard.press('b');await settled(pg);assert.equal((await mode(pg))[1],3);
    if(await visible(pg,'#mini')){await pg.click('#minic');await settled(pg);assert.ok((await now(pg)).site);await pg.keyboard.press('b');await settled(pg)}
    // One more from the other side. Both lie on one slide, and the first has not changed.
    await pg.click('#biopsyMore');await settled(pg);assert.deepEqual([(await now(pg)).armed,(await mode(pg))[1]],[true,0]);
    await drag(pg,await at(pg,-3,912),await at(pg,-13,907));await pg.mouse.up();await pg.waitForFunction(()=>histo.biopsy().text.includes('*'));await settled(pg);
    const two=await now(pg);assert.ok(two.text.startsWith(q.text+'*core18_-3'));assert.match(await note(pg),/^2 × 18-gauge core biopsy/);
    // Each has a number beside it, in the ink of the cuts.
    const inked=await pg.evaluate(()=>new Promise(done=>requestAnimationFrame(()=>{
      const [vx,vy,s]=histo.view(),g=document.getElementById('view').getContext('2d'),rows=new Map(histo.biopsy().pieces.map(p=>[Math.round(p[1]+p[3]),p]));
      const firsts=[...rows.values()].map(p=>histo.biopsy().pieces.filter(o=>Math.abs(o[1]+o[3]-p[1]-p[3])<2).sort((a,b)=>a[0]-b[0])[0]);
      done(new Set(firsts.map(([a,b,,d])=>[...g.getImageData(Math.round(innerWidth/2+(a*1000-vx)/s-21),Math.round(innerHeight/2+((b+d)*500-vy)/s),1,1).data].join())).size===1&&
        firsts.every(([a,b,,d])=>{const [r,,bl]=g.getImageData(Math.round(innerWidth/2+(a*1000-vx)/s-21),Math.round(innerHeight/2+((b+d)*500-vy)/s),1,1).data;return r<90&&bl>90}))})));
    assert.ok(inked,'the samples have no numbers');
    // The button itself starts a new slide at the same place.
    await pg.click('#takeBiopsy');await settled(pg);assert.deepEqual([(await now(pg)).armed,(await now(pg)).text,await mode(pg)],[true,'',[1,0]]);assert.ok(!(await params(pg)).has('biopsy'));
    await drag(pg,await at(pg,-3,912),await at(pg,-13,907));await pg.mouse.up();await pg.waitForFunction(()=>histo.mode()[1]===3);await settled(pg);assert.match((await now(pg)).text,/^core18_-3[^*]*$/);
    await pg.click('#biopsyClose');await settled(pg);assert.deepEqual([(await now(pg)).text,await mode(pg),await visible(pg,'#biopsyBar')],['',[1,0],false]);assert.ok(!(await params(pg)).has('biopsy'));
    // Too short a stroke takes nothing, and neither does one that ends beside the body.
    await pg.keyboard.press('b');const [u,v]=await at(pg,5,909);await drag(pg,[u,v],[u+30,v]);await pg.mouse.up();await pg.waitForFunction(()=>/Drag farther/.test(document.getElementById('biopsyNote').textContent));
    await pg.evaluate(()=>{window.tissue=['Glass','']});await drag(pg,[u,v],[u+300,v]);await pg.mouse.up();await pg.waitForTimeout(80);assert.deepEqual([(await now(pg)).armed,(await now(pg)).text],[true,'']);
    await pg.keyboard.down('Shift');await drag(pg,[u,v],[u+40,v]);await pg.mouse.up();await pg.keyboard.up('Shift');assert.notDeepEqual(await view(pg),before);assert.equal((await now(pg)).text,'');
    await pg.context().close()
  }

  // The tissue decides the needle. The other instruments look for a surface.
  async function instruments(){
    const pg=await reader('#plane=coronal&x=0&y=500&zoom=0.4'),tissue=(...t)=>pg.evaluate(t=>{window.tissue=t},t);
    let turn=0;
    const take=async(tool,from,to)=>{
      await pg.evaluate(n=>{location.hash='#plane=coronal&x=0&y=500&zoom=0.4&n='+n},++turn);await pg.waitForFunction(()=>histo.view()[2]===25);
      await pg.evaluate(()=>histo.biopsy().armed||document.getElementById('takeBiopsy').click());await pg.click('[data-tool='+tool+']');await settled(pg);
      const a=await at(pg,...from);if(to){await drag(pg,a,await at(pg,...to));await pg.mouse.up()}else await pg.mouse.click(...a);
      await pg.waitForFunction(()=>histo.biopsy().text||/^(?:There is|Both|Drag farther)/.test(document.getElementById('biopsyNote').textContent));await settled(pg);const q=(await now(pg)).text,said=await note(pg);if(q)await pg.click('#biopsyClose');await settled(pg);return q||said
    };
    for(const [organ,part,tool] of [['Liver','Hepatic parenchyma','core16'],['Breast','Fibrous stroma','core14'],['Cerebrum','White matter','stereotactic'],['Ilium','Bone marrow','trephine'],['Right lung','Alveoli','core18'],['Left supraclavicular node','Medullary cord','core16']]){
      await tissue(organ,part);assert.ok((await take('needle',[-6,500],[6,503])).startsWith(tool+'_'),organ)}
    await tissue('Skin','Reticular dermis');
    // The stand-in finds skin under the pointer, facing right. A punch goes in to the left, all the way or as far as bone.
    assert.match(await take('punch',[2,500]),/^punch_(?:1\.9\d|2(?:\.0\d)?)_\d+(?:\.\d+)?_-4\.[12]\d?_/);
    await tissue('Skull','Cortical bone');assert.match(await take('punch',[2,500]),/^punch_(?:1\.9\d|2(?:\.0\d)?)_\d+(?:\.\d+)?_0\.[45]\d?_/);
    // A shave has its tissue on the right of the stroke, whichever way the reader draws it.
    await tissue('Skin','Epidermis');const down=await take('shave',[1,495],[1,505]),up=await take('shave',[1,505],[1,495]);assert.equal(down.split('_')[0],'shave');
    for(const q of [down,up]){const [,x0,y0,x1,y1]=q.split('_').map(Number);assert.ok(y1>y0+9&&Math.abs(x1-x0)<.1,q)}
    for(const [organ,tool] of [['Ascending colon','forceps'],['Urinary bladder','cup'],['Vocal fold','cup'],['Cervix','cervical']]){await tissue(organ,'Lamina propria');assert.ok((await take('forceps',[0,500])).startsWith(tool+'_'),organ)}
    await tissue('Spleen','Red pulp');assert.match(await take('excision',[-6,495],[8,504]),/^excision_-6(?:\.\d+)?_49[45](?:\.\d+)?_[78]/);
    // Bare glass is nothing to take out.
    await tissue('Glass','');assert.match(await take('excision',[-6,495],[8,504]),/^Drag farther/);await tissue('Spleen','Red pulp');
    await pg.evaluate(()=>{window.bare=true});for(const [tool,said] of [['punch','There is no skin here.'],['forceps','There is no lining here.']])assert.equal(await take(tool,[0,500]),said);
    assert.equal(await take('shave',[1,495],[1,505]),'Both ends have to be on the skin.');await pg.evaluate(()=>{window.bare=false});
    // An excision stops growing at its greatest size.
    await pg.evaluate(()=>{location.hash='#plane=coronal&x=0&y=500&zoom=0.2'});await pg.waitForFunction(()=>histo.view()[2]===50);if(!(await now(pg)).armed)await pg.click('#takeBiopsy');await pg.click('[data-tool=excision]');
    await drag(pg,await at(pg,-12,486),await at(pg,30,512));await pg.mouse.up();await pg.waitForFunction(()=>histo.biopsy().text);await settled(pg);
    {const [x0,y0,x1,y1]=(await now(pg)).text.split('_').slice(1).map(Number);close([x1-x0,y1-y0],[34,19],.02,'too large a block')}await pg.click('#biopsyClose');await settled(pg);
    await pg.evaluate(()=>{location.hash='#plane=coronal&x=0&y=500&zoom=0.4'});await pg.waitForFunction(()=>histo.view()[2]===25);await pg.click('#takeBiopsy');
    // Two large blocks are too much for one slide.
    await pg.keyboard.press('Escape');await pg.keyboard.press('b');await pg.click('[data-tool=excision]');await settled(pg);
    await drag(pg,await at(pg,-16,491),await at(pg,17,509));await pg.mouse.up();await pg.waitForFunction(()=>histo.mode()[1]===3);await pg.click('#biopsyMore');await settled(pg);
    await drag(pg,await at(pg,-16,491),await at(pg,17,509));await pg.mouse.up();await pg.waitForFunction(()=>/no room/.test(document.getElementById('biopsyNote').textContent));assert.ok(!(await now(pg)).text.includes('*'));
    await pg.keyboard.press('Escape');await settled(pg);assert.equal((await mode(pg))[1],3,'Escape goes back to the biopsy');
    // From a cell, an instrument steps back to a fitting distance, around the same place.
    await pg.click('#biopsyClose');await settled(pg);await pg.click('#obj [data-m="40"]');await settled(pg);const near=await view(pg);await pg.keyboard.press('b');await settled(pg);
    const far=await view(pg);close(far.slice(0,2),near.slice(0,2),1,'another place');assert.ok(far[2]>20&&far[2]<60,'from '+near[2]+' to '+far[2]);await pg.context().close()
  }

  // The surroundings fade, the core turns and settles. The page waits for it, and the keys do too.
  async function lifting(){
    const pg=await reader('#case=pca&plane=coronal&sex=male&x=10&y=909&zoom=0.6',{motion:true});
    await pg.keyboard.press('b');await drag(pg,await at(pg,6,912),await at(pg,15,907));await pg.mouse.up();
    // All in one go, because the tissue leaves within half a second.
    const held=await (await pg.waitForFunction(()=>{
      if(!histo.biopsy().lifting||histo.mode()[1]!==0)return null;
      const before=histo.view(),bar=document.getElementById('biopsyBar').hidden,cv=document.getElementById('view'),fire=(type,x,y)=>cv.dispatchEvent(new PointerEvent(type,{clientX:x,clientY:y,button:0,buttons:type==='pointerup'?0:1,pointerId:1,pointerType:'mouse',bubbles:true}));
      document.body.dispatchEvent(new KeyboardEvent('keydown',{key:'b',bubbles:true}));fire('pointerdown',700,300);fire('pointermove',760,330);fire('pointerup',760,330);
      return {before,after:histo.view(),bar,still:histo.biopsy().lifting&&histo.mode()[1]===0}
    })).jsonValue();
    close(held.after,held.before,1e-6,'the slide moved under it');assert.ok(held.bar&&held.still,'the keys or the pointer got in its way');
    await pg.waitForFunction(()=>histo.biopsy().lifting&&histo.mode()[1]===3);await settled(pg);assert.ok(await visible(pg,'#biopsySite')&&(await now(pg)).text);
    // A link followed meanwhile wins.
    await pg.click('#takeBiopsy');await settled(pg);await drag(pg,await at(pg,7,911),await at(pg,14,907));await pg.mouse.up();await pg.waitForFunction(()=>histo.biopsy().lifting);
    await pg.evaluate(()=>{location.hash='#case=pca&plane=coronal&sex=male&biopsy=core18_-19.5_905.2_-6_913.5'});await pg.waitForFunction(()=>histo.biopsy().text==='core18_-19.5_905.2_-6_913.5');await pg.waitForTimeout(1800);
    assert.deepEqual([(await now(pg)).text,(await now(pg)).lifting,(await mode(pg))[1]],['core18_-19.5_905.2_-6_913.5',false,3]);
    // From the whole body it goes to the place first.
    await pg.click('#biopsyClose');await settled(pg);await pg.keyboard.press('0');await settled(pg);await pg.keyboard.press('b');const home=(await view(pg))[2];
    await drag(pg,await at(pg,60,870),await at(pg,5,909));await pg.mouse.up();await pg.waitForFunction(s=>histo.biopsy().lifting&&histo.mode()[1]===0&&histo.view()[2]<s/20,home);await settled(pg);assert.equal((await mode(pg))[1],3);
    await pg.context().close()
  }

  // Everything that works on a slide works here: the camera stays when the tissue changes, and leaving puts the biopsy away.
  async function slide(){
    const text='core16_-120_640_-104_627',pg=await reader('#case=hepatitis-c&plane=coronal&biopsy='+text),all=await view(pg);
    assert.deepEqual([(await now(pg)).text,await mode(pg),(await now(pg)).pieces.length],[text,[0,3],1]);
    for(let i=0;i<4;i++)await pg.keyboard.press('=');await settled(pg);const v=await view(pg);assert.ok(v[2]<all[2]/10);
    await pg.click('#showNormal');await settled(pg);assert.deepEqual([await pg.evaluate(()=>histo.pathology()),(await now(pg)).text],['',text]);close(await view(pg),v,1e-9,'Normal moved it');
    await pg.click('[data-compare=pbc]');await settled(pg);assert.deepEqual([await pg.evaluate(()=>histo.pathology()),(await now(pg)).text],['pbc',text]);close(await view(pg),v,1e-9,'another case moved it');
    await pg.click('#stains [data-stain=masson]');await settled(pg);const p=await params(pg);assert.deepEqual([p.get('case'),p.get('stain'),p.get('biopsy'),p.has('finding')],['pbc','masson',text,false]);close(await view(pg),v,1e-9,'a stain moved it');
    // A link to this very field
    const again=await reader(await hash(pg));close(await view(again),v,v[2],'the link leads elsewhere');assert.deepEqual([(await now(again)).text,await again.evaluate(()=>histo.stain())],[text,'masson']);
    // Fit shows the whole slide, with the label. From there an objective goes to the tissue.
    await again.keyboard.press('0');await settled(again);const fit=await view(again);assert.ok(fit[2]*1280>75000);assert.equal((await params(again)).get('fit'),'1');const fitted=await reader(await hash(again));close(await view(fitted),fit,1,'a link to the whole slide');
    await fitted.click('#obj [data-m="10"]');await settled(fitted);const [x,y,s]=await view(fitted);assert.ok(Math.abs(s-1)<1e-9);assert.ok(x>23000&&x<73000&&y>2000&&y<23000);await fitted.context().close();
    // V leads back to its section, and the next one on from there.
    await again.keyboard.press('s');assert.deepEqual(await mode(again),[0,3]);await again.keyboard.press('v');await settled(again);assert.deepEqual([await mode(again),(await now(again)).text],[[0,0],'']);assert.ok(!(await params(again)).has('biopsy'));await again.context().close();
    for(const [go,why] of [[p=>p.click('#next'),'the next finding'],[p=>p.click('#plsw [data-pl="1"]'),'another section'],[p=>p.click('#stops button >> nth=0'),'a finding'],[p=>p.evaluate(()=>{location.hash='#tour=basic&stop=thyroid'}),'a link']]){
      const r=await reader('#case=hepatitis-c&biopsy='+text+'&plane=coronal');await go(r);await r.waitForFunction(()=>histo.mode()[1]!==3);await settled(r);assert.deepEqual([(await now(r)).text,await visible(r,'#biopsyBar')],['',false],why+' keeps the biopsy');await r.context().close()}
    {const r=await reader('#plane=coronal&biopsy='+text+'&site=1');assert.ok((await now(r)).site);await r.evaluate(()=>{location.hash='#plane=coronal&x=0&y=500&zoom=1'});await r.waitForFunction(()=>histo.view()[2]===10);assert.equal((await now(r)).text,'','a link leaves the site');await r.context().close()}
    // A link that cannot be a biopsy opens the case as usual.
    for(const bad of ['core16_1_2_3','laser_1_2_30_4','x'])assert.equal((await now(await reader('#case=hepatitis-c&plane=coronal&biopsy='+bad))).text,'',bad);
    const site=await reader('#plane=sagittal&biopsy=shave_-94.47_80.31_-93.36_75.7&site=1');assert.deepEqual([await mode(site),(await now(site)).site,await site.textContent('#biopsySite')],[[0,1],true,'Back to biopsy']);
    await site.click('#biopsySite');await settled(site);assert.equal((await mode(site))[1],3);await Promise.all([pg.context().close(),site.context().close()])
  }

  // The code on the label opens the same slide on another device, with all of its tissue in view.
  async function label(){
    const pg=await reader('#tour=biopsies&stop=map-on-a-core'),code=async p=>(await now(p||pg)).code,all=await view(pg),{text}=await now(pg),first=await code();
    assert.equal(first,SITE+'#case=fnh&stain=glutamine-synthetase&plane=coronal&biopsy='+text);
    // It does not depend on the part that is on view.
    for(const key of ['=','=','b','b','0']){await pg.keyboard.press(key);await settled(pg);assert.equal(await code(),first,'after '+key)}
    // And this is what the label shows. Look at the middle of each square.
    const rows=qrCode(first),seen=await pg.evaluate(n=>new Promise(done=>requestAnimationFrame(()=>{
      const [x,y,s]=histo.view(),g=document.getElementById('view').getContext('2d'),at=(mm,v,size)=>Math.round(size/2+(mm*1000-v)/s-.5),side=11.4/n;
      done(Array.from({length:n},(_,j)=>Array.from({length:n},(_,i)=>g.getImageData(at(1.9+(i+.5)*side,x,innerWidth),at(11.75+(j+.5)*side,y,innerHeight),1,1).data[0]<128?1:0)))
    })),rows.length);
    assert.deepEqual(seen,rows,'the label has another code');
    const same=async(from,why)=>{
      const address=await code(from);assert.ok(address.startsWith(SITE+'#'),why);
      const guest=await reader(address.slice(SITE.length)),what=p=>p.evaluate(()=>[histo.mode(),histo.pathology(),histo.stain(),histo.biopsy().text,histo.biopsy().code]);
      assert.deepEqual(await what(guest),await what(from),why);const v=await view(guest);await guest.context().close();return v
    };
    close(await same(pg,'the same slide'),all,1,'another part of it');
    await pg.click('#showNormal');await settled(pg);assert.match(await code(),/&normal=1&/);await same(pg,'normal tissue');
    await pg.click('#stains [data-stain=""]');await settled(pg);assert.ok(!/stain=/.test(await code()));await same(pg,'H&E');await pg.context().close();
    for(const stop of ['two-prostate-cores','lobular-on-a-core']){const p=await reader('#tour=biopsies&stop='+stop);await same(p,stop);await p.context().close()}
    const own=await reader('#plane=sagittal&sex=male&biopsy=shave_-94.47_80.31_-93.36_75.7');assert.equal(await code(own),SITE+'#sex=male&plane=sagittal&biopsy=shave_-94.47_80.31_-93.36_75.7');await same(own,'normal tissue without a case');await own.context().close()
  }

  // The tour of biopsies, and biopsies among other stops in a list of the reader's own.
  async function touring(){
    const pg=await reader('#tour=biopsies&stop=missed-scar');const text=(await now(pg)).text;
    assert.deepEqual([await pg.textContent('#count'),(await mode(pg))[1],await pg.evaluate(()=>histo.pathology()),await pg.textContent('#stops .hd')],['3 / 19',3,'fnh','On biopsy']);
    assert.equal(await hash(pg),'#tour=biopsies&stop=missed-scar');await pg.click('#next');await settled(pg);
    assert.deepEqual([(await now(pg)).text,await pg.evaluate(()=>histo.stain())],[text,'glutamine-synthetase']);await pg.waitForFunction(()=>location.hash==='#tour=biopsies&stop=map-on-a-core&stain=glutamine-synthetase');
    await pg.click('#biopsySite');await settled(pg);await addressed(pg);assert.equal((await params(pg)).get('site'),'1');await pg.click('#next');await settled(pg);assert.deepEqual([await pg.textContent('#count'),(await mode(pg))[1]],['5 / 19',3]);
    // One with the other anatomy brings it along.
    await pg.click('#next');await settled(pg);assert.deepEqual(await mode(pg),[1,3]);assert.match((await now(pg)).text,/^core18.*\*core18/);
    await pg.keyboard.press('/');await pg.fill('#search','missed scar');await pg.keyboard.press('Enter');await settled(pg);assert.equal(await pg.textContent('#count'),'3 / 19');
    // Collect a stop, a biopsy of one's own, and an ordinary stop.
    await pg.click('#ownNew');await pg.click('#addView');await pg.keyboard.press('=');await settled(pg);await pg.waitForFunction(()=>/this view/.test(document.getElementById('addView').textContent));await pg.click('#addView');
    await pg.waitForFunction(()=>histo.list().mine.entries[1]?.title);const [a,own]=await pg.evaluate(()=>histo.list().mine.entries);
    assert.deepEqual([a.at,own.title,own.view.biopsy,own.view.pl,own.view.path,own.ask],['t/missed-scar','16-gauge core biopsy · Prostate',text,0,'fnh','here']);
    await pg.selectOption('#tourChoice','basic');await pg.locator('#stops li',{has:pg.locator('.t',{hasText:/^Thyroid/})}).first().locator('.add').click();
    await pg.click('#ownOpen');await pg.click('#ownTour');await settled(pg);assert.equal(await pg.textContent('#count'),'1 / 3');await pg.waitForFunction(()=>/^#tour=own&set=.+&stop=1\b/.test(location.hash));const first=await hash(pg);
    await pg.click('#next');await settled(pg);const there=await view(pg);assert.deepEqual([(await mode(pg))[1],(await now(pg)).text],[3,text]);await pg.click('#next');await settled(pg);assert.deepEqual([(await mode(pg))[1],(await now(pg)).text],[0,'']);
    const guest=await reader(first);await guest.click('#next');await settled(guest);assert.equal((await now(guest)).text,text);close(await view(guest),there,there[2]*2,'a guest sees another field');await guest.context().close();
    // Two questions share the path of one needle. The history of each sets the anatomy.
    const pair=await reader('#quiz=resident&question=biopsy-cirrhosis&question=biopsy-mash');
    for(let i=0;i<2;i++){const {id}=await pair.evaluate(()=>histo.quiz());assert.deepEqual(await mode(pair),[id==='biopsy-cirrhosis'?1:0,3],id);await pair.click('#quizGiveUp');await settled(pair);if(!i){await pair.click('#quizNext');await settled(pair)}}
    await pair.context().close();
    // The same list as a quiz. The biopsy is asked about in the reader's own field.
    await pg.locator('#stops .edit').click();await pg.click('#ownQuiz');await settled(pg);let asked=0;
    for(let i=0;i<3&&await pg.evaluate(()=>histo.quiz()?.state)==='ask';i++){const q=await pg.evaluate(()=>histo.quiz());if((await mode(pg))[1]===3){asked++;assert.equal(q.name,'Focal nodular hyperplasia');assert.ok(!await visible(pg,'#biopsyBar'))}await pg.click('#quizGiveUp');await settled(pg);await pg.click('#quizNext');await settled(pg)}
    assert.equal(asked,2);await pg.context().close()
  }

  // On a phone one finger draws and two move the slide. The strip stays clear of the bar.
  async function phone(){
    const pg=await reader('#case=pca&plane=coronal&sex=male&x=8&y=909&zoom=0.3',{viewport:{width:390,height:844},deviceScaleFactor:2,isMobile:true,hasTouch:true}),cdp=await pg.context().newCDPSession(pg);
    const touch=(type,...p)=>cdp.send('Input.dispatchTouchEvent',{type,touchPoints:p.map(([x,y],id)=>({x,y,id}))});
    await pg.tap('#takeBiopsy');assert.match(await note(pg),/^Drag/);
    const box=s=>pg.locator(s).boundingBox(),fits=async()=>{const s=await box('#biopsyBar'),w=await box('#where');assert.ok(s.x>=0&&s.x+s.width<=390&&s.y+s.height<=w.y,'the strip covers the bar');for(const e of await pg.locator('#biopsyBar button:visible').all()){const r=await e.boundingBox();assert.ok(r.height>=34&&r.x>=s.x&&r.x+r.width<=s.x+s.width)}};
    await fits();const v=await view(pg);
    // A second finger turns the stroke into a pinch.
    await touch('touchStart',[150,300]);await touch('touchMove',[190,330]);await touch('touchStart',[190,330],[260,400]);await touch('touchMove',[160,300],[300,440]);await touch('touchEnd');await pg.waitForTimeout(60);
    assert.ok((await view(pg))[2]<v[2]&&(await now(pg)).armed&&!(await now(pg)).text);
    const [x,y]=[50,330],[u,w]=[340,440];await touch('touchStart',[x,y]);for(let i=1;i<=5;i++)await touch('touchMove',[x+(u-x)*i/5,y+(w-y)*i/5]);await touch('touchEnd');
    await pg.waitForFunction(()=>histo.mode()[1]===3);await settled(pg);assert.match((await now(pg)).text,/^core18_/);await fits();
    await pg.tap('#biopsySite');await settled(pg);await fits();await pg.tap('#biopsyMore');await settled(pg);await pg.tap('[data-tool=forceps]');assert.match(await note(pg),/^Tap the lining/);await fits();
    await pg.evaluate(()=>{window.tissue=['Urinary bladder','Lamina propria']});await pg.touchscreen.tap(200,320);await pg.waitForFunction(()=>histo.biopsy().text.includes('*cup_'));await settled(pg);assert.match(await note(pg),/^2 samples/);
    await pg.tap('#biopsyClose');await settled(pg);assert.ok(!await visible(pg,'#biopsyBar'));await pg.context().close()
  }

  try{
    await Promise.all([needle(),instruments(),lifting(),slide(),label(),touring(),phone()]);
    assert.deepEqual(errors,[]);
    console.log('biopsy page: needles, punch, shave, forceps and excision, the slide and its site, comparison, stains, links, the code on the label, tour, own list and quiz, and a phone passed')
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
