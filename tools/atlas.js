// Search and on-slide labels in the built viewer. The worker supplies known
// tissue boundaries and lets us deliver an old field after the anatomy changes.
// CHROME=/path/to/chromium node tools/atlas.js
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT,stops}=require('./lib.js');
const [,details]=require('../src/viewer/landmarks.json');
(async()=>{
  const b=await browser();
  try{
    const pg=await b.newPage({viewport:{width:1280,height:780},reducedMotion:'reduce'}),errors=[];
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.addInitScript(()=>{
      Object.defineProperties(navigator,{hardwareConcurrency:{value:4},deviceMemory:{value:2}});
      window.batches=[];window.delayed=[];window.hold=false;
      window.Worker=class{
        postMessage(q){
          if(q.warm!==undefined)return;
          const data={id:q.id,key:q.key};
          const reply=()=>setTimeout(()=>this.onmessage({data}),4);
          if(q.samples){
            const {sex,plane,px,samples}=q,[cx,cy,scale]=histo.view();
            batches.push([sex,plane,px]);
            if(!(px>0&&samples.length&&samples.length%2===0&&samples.every(Number.isFinite)))throw Error('Invalid annotation batch');
            data.samples=[];window.sampled=[];
            for(let i=0;i<samples.length;i+=2){
              const x=samples[i],y=samples[i+1];
              // A tube reports its surrounding wall even within the lumen.
              // Other clear points can identify a named cavity or a pale profile.
              if(plane===1&&Math.hypot(cx-23800,cy-121000)<0.01){
                data.samples.push(['Pons','Abducens nucleus',false,'Abducens nucleus']);
              }else if(plane===1&&Math.hypot(cx-7500,cy-19000)<0.01){
                // Only the centre is CSF. The cingulate pin also expects
                // a groove, but this sample deliberately falls on cortex.
                data.samples.push(x===cx&&y===cy?['Cerebrum','Subarachnoid space',true]:['Cerebrum','Layer IV · internal granular',false]);
              }else if(Math.abs(cx-2300)<1&&Math.abs(cy-238300)<1){
                data.samples.push(x<cx?['Vocal fold','Lumen',true]:
                  y<cy?['Larynx','Vocalis muscle',true]:['Vocal fold','Vocal ligament',false]);
              }else if(px>100){
                const organ=['Brain','Lung','Liver','Kidney','Colon'][Math.floor(y/260000)];
                data.samples.push(x<0?['Larynx','Lumen',true]:
                  Math.abs(x)<220000&&organ?[organ,'Capillary',false]:['Glass','',true]);
              }else{
                const part=['Acinar cell','Intercalated duct','Centroacinar cell','Islet cell'][(x>cx)+2*(y>cy)];
                data.samples.push(sex?['Testis','Sertoli cell']:['Pancreas',part]);
              }
              sampled.push([innerWidth/2+(x-cx)/scale,innerHeight/2+(y-cy)/scale,data.samples.at(-1)]);
            }
            if(hold){delayed.push({sex,plane,reply});return}
          }else if(q.find)data.loc=[q.x,q.y];
          else if(q.n||q.w)data.buf=new ArrayBuffer(4*(q.n?q.n*q.n:q.w*q.h));
          else if(q.plane===1&&Math.hypot(q.x-23800,q.y-121000)<0.01)
            Object.assign(data,{organ:'Pons',part:'Abducens nucleus',projected:'Abducens nucleus'});
          else data.organ='Glass';
          reply()}
      };
    });
    const url='http://localhost/index.html',tour=stops(),press=k=>pg.keyboard.press(k);
    await pg.route(url,r=>r.fulfill({path:path.join(ROOT,'index.html')}));
    const frames=()=>pg.evaluate(()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>r()))));
    const settled=async()=>{
      await pg.waitForFunction(()=>histo.tiles()>0&&!histo.flying()&&!histo.pending()&&!histo.queued());
      await frames()};
    const open=pg.locator('#searchToggle'),search=pg.locator('#search'),results=pg.locator('#results'),options=results.getByRole('option');
    const toggle=pg.locator('#labelToggle'),labels=pg.locator('#annotations text');
    const state=()=>pg.evaluate(()=>[histo.mode(),histo.view(),document.body.className,!!document.fullscreenElement,
      ...['play','labelToggle'].map(id=>document.getElementById(id).getAttribute('aria-pressed')),document.getElementById('count').textContent]);
    const destination=async title=>{
      const st=tour.find(s=>s.t===title);
      await settled();
      const [mode,[x,y]]=await state();
      assert.deepEqual(mode,[st.sex|0,st.pl|0],title);
      assert.ok(Math.hypot(x-st.x*1000,y-st.y*1000)<1,'centred on '+title);
      assert.ok(await results.isHidden())};
    const geometry=async()=>{
      await labels.first().waitFor();
      const names=await labels.allTextContents();
      assert.equal(new Set(names).size,names.length);
      assert.ok(names.every(s=>s.trim()&&!/Glass/.test(s)));
      const issues=await pg.evaluate(()=>{
        const obstacles=[...document.querySelectorAll('.panel:not(#title),#title.on')].map(e=>e.getBoundingClientRect()).filter(r=>r.width&&r.height);
        const issues=[];
        const all=tag=>document.querySelectorAll('#annotations '+tag);
        for(const [i,el] of all('text').entries()){
          const pin=all('circle')[i].getBoundingClientRect(),box=all('rect')[i].getBoundingClientRect();
          const x=pin.left+pin.width/2,y=pin.top+pin.height/2;
          if(!sampled.some(([u,v,names])=>Math.hypot(u-x,v-y)<0.1&&names.includes(el.textContent)))
            issues.push('Pointer missed '+el.textContent);
          // Include each leader in the occupied area as well as its caption and pin.
          const left=Math.min(pin.left,box.left),top=Math.min(pin.top,box.top);
          const right=Math.max(pin.right,box.right),bottom=Math.max(pin.bottom,box.bottom);
          if(left<0||top<0||right>innerWidth||bottom>innerHeight||
             obstacles.some(o=>left<o.right&&top<o.bottom&&right>o.left&&bottom>o.top)||
             getComputedStyle(el).pointerEvents!=='none')issues.push(el.textContent);
          obstacles.push({left,top,right,bottom});
        }
        return issues});
      assert.deepEqual(issues,[]);
      return names};

    await pg.goto(url);await settled();
    assert.equal(await toggle.getAttribute('aria-pressed'),'true');
    assert.ok((await geometry()).length>1);
    // Pausing dismisses the same title as the auto-play timer. Catch even
    // a single blank frame before a fast worker could replace the labels.
    await press('p');await pg.locator('#title.on').waitFor();await settled();
    await labels.first().waitFor({state:'attached'});
    const count=await pg.evaluate(()=>{
      window.tourLabels=[...document.querySelectorAll('#annotations g')];
      return batches.length
    });
    assert.ok(await pg.evaluate(()=>{
      const title=document.getElementById('title').getBoundingClientRect();
      const visible=tourLabels.filter(g=>getComputedStyle(g).visibility==='visible');
      return visible.length>0&&visible.length<tourLabels.length&&visible.every(g=>{
        const r=g.getBoundingClientRect();
        return r.bottom<title.top||r.top>title.bottom||r.right<title.left||r.left>title.right
      })
    }),'the title masks only overlapping labels');
    await press('p');await frames();
    assert.ok(await pg.evaluate(()=>tourLabels.length&&tourLabels.every(g=>
      g.isConnected&&g.getClientRects().length&&getComputedStyle(g).visibility==='visible')),
      'the title must leave the current field and its labels in place');
    await pg.waitForTimeout(250);
    assert.equal(await pg.evaluate(()=>batches.length),count,'dismissing a title must not resample tissue');
    await geometry();
    await toggle.click();
    assert.equal(await toggle.getAttribute('aria-pressed'),'false');
    assert.equal(await labels.count(),0);
    await pg.evaluate(()=>{batches.length=0});
    assert.ok(await search.isHidden());
    assert.equal(await open.getAttribute('aria-expanded'),'false');
    assert.ok(await pg.evaluate(()=>{
      const [label,sex,icon,tours,path]=['labelToggle','sexsw','searchToggle','tours','pathways']
        .map(id=>document.getElementById(id).getBoundingClientRect());
      const sameRow=(a,b)=>a.top<b.bottom&&b.top<a.bottom&&(a.left>=b.right||a.right<=b.left);
      return sameRow(label,sex)&&sameRow(icon,tours)&&sameRow(icon,path)&&icon.left<tours.left
    }),'Labels and anatomy share a row. Search sits left of Tours and Pathology.');
    assert.equal(await search.getAttribute('role'),'combobox');
    assert.equal(await results.getAttribute('role'),'listbox');
    assert.ok(await results.isHidden());
    // Typing and moving the caret must not drive the microscope or the tour.
    const initial=await state(),query='a s v p h f l 0 +/-';
    await press('/');assert.ok(await search.evaluate(e=>e===document.activeElement));
    assert.equal(await open.getAttribute('aria-expanded'),'true');
    await pg.keyboard.type(query);await press('ArrowLeft');await press('ArrowRight');
    assert.equal(await search.inputValue(),query);
    assert.deepEqual(await state(),initial);
    assert.equal(await options.count(),0);
    await press('Escape');assert.ok(await results.isHidden());
    assert.equal(await search.inputValue(),'');
    assert.ok(await search.isHidden()&&await open.evaluate(e=>e===document.activeElement));

    await open.click();
    assert.ok(await search.evaluate(e=>e===document.activeElement));
    await search.fill('#'+(tour.findIndex(s=>s.t==='Eyelash')+1));
    assert.match(await options.first().textContent(),/Eyelash/);
    await pg.locator('#clearSearch').click();assert.ok(await results.isHidden());
    assert.ok(await search.isHidden()&&await open.evaluate(e=>e===document.activeElement));
    await open.click();
    for(const [query,title] of [['RBC','Erythrocyte'],['oesophagus','Esophagus'],['kidney glomerulus','Glomerulus'],['Congo red','Systemic AL amyloidosis'],['crypt of lieberkuhn','Crypt of Lieberkühn']]){
      await search.fill(query);
      assert.equal(await options.first().locator('strong').textContent(),title);
    }
    await search.fill('Purkinje');
    await options.nth(1).waitFor();
    const active=()=>search.evaluate(el=>document.getElementById(el.getAttribute('aria-activedescendant'))?.textContent);
    const first=await active();assert.ok(first);
    await press('ArrowDown');assert.ok(await active());assert.notEqual(await active(),first);
    await press('ArrowUp');assert.equal(await active(),first);
    await search.fill('prostatic sinuses');await press('Enter');await destination('Prostatic sinuses');
    await press('ArrowRight');await settled();
    const next=tour.findIndex(s=>s.t==='Prostatic sinuses')+1;
    assert.equal(await pg.locator('#stops button').nth(next).getAttribute('aria-current'),'true');
    await open.click();await search.fill('ovary');await options.first().click();await destination('Ovary');
    // A cell alias beyond the tour should land in the lung at cell scale.
    await open.click();await search.fill('type 2 pneumocyte');
    assert.match(await options.first().textContent(),/Type II pneumocyte/i);
    await press('Enter');await settled();
    const [,,cx,cy]=details.find(r=>r[0]==='Type II pneumocyte');
    const [mode,[x,y,px]]=await state();
    assert.deepEqual(mode,[0,0]);assert.ok(px<1&&Math.hypot(x-cx*1000,y-cy*1000)<1);
    assert.equal(await pg.locator('#stops [aria-current=true]').count(),0);
    assert.deepEqual(await pg.locator('#stops button .t').evaluateAll(es=>es.map(e=>e.firstChild.textContent)),tour.map(s=>s.t));
    await press('0');await settled();await pg.waitForTimeout(400);
    assert.deepEqual(await pg.evaluate(()=>batches),[],'no annotation work while off');

    await toggle.click();
    assert.equal(await toggle.getAttribute('aria-pressed'),'true');
    const organs=await geometry();
    assert.ok(organs.length>1&&organs.every(s=>/^(Brain|Lung|Liver|Kidney|Colon)$/.test(s)),organs.join(', '));
    await open.click();await search.fill('abducens nucleus');
    assert.equal(await options.first().locator('strong').textContent(),'Abducens nucleus');
    await search.fill('abducens projected');await press('Enter');await settled();
    await labels.filter({hasText:'Abducens nucleus Projected'}).first().waitFor();
    await pg.locator('#crumb small').waitFor();
    assert.equal(await pg.locator('#crumb').textContent(),'Projected Abducens nucleus');
    await open.click();await search.fill('Central sulcus');await press('Enter');await settled();
    await labels.filter({hasText:'Central sulcus'}).first().waitFor();
    assert.equal(await pg.locator('#crumb small').count(),0);
    assert.equal(await labels.filter({hasText:/Cingulate sulcus|Marginal sulcus/}).count(),0);
    assert.ok(await pg.evaluate(()=>{
      const pin=document.querySelector('#annotations circle').getBoundingClientRect();
      return document.querySelector('#annotations text').textContent==='Central sulcus'&&
        Math.hypot(pin.left+pin.width/2-innerWidth/2,pin.top+pin.height/2-innerHeight/2)<0.1
    }),'the named fold takes the centre pin after search');
    await open.click();await search.fill('Vocal fold');await press('Enter');await destination('Vocal fold');
    await labels.filter({hasText:'Vocal ligament'}).first().waitFor();
    assert.deepEqual(await geometry(),['Vocal ligament'],'no tissue callout over an empty airway');
    await press('0');await settled();
    await pg.locator('#obj [data-m="1"]').click();await settled();
    await labels.filter({hasText:'Intercalated duct'}).first().waitFor();
    assert.ok((await geometry()).every(s=>!s.includes('cell')),'hold cell names until high power');
    await pg.locator('#obj [data-m="40"]').click();await settled();
    await labels.filter({hasText:/cell|duct/i}).first().waitFor();await geometry();
    assert.deepEqual(await pg.evaluate(()=>batches.at(-1)),[0,0,0.25]);

    // Drag across many frames, hold the new field and change sex while it is in flight.
    const before=await pg.evaluate(()=>{hold=true;return batches.length});
    await pg.mouse.move(720,400);await pg.mouse.down();await pg.mouse.move(880,460,{steps:16});await pg.mouse.up();
    await pg.waitForFunction(()=>delayed.length);
    assert.ok(await pg.evaluate(()=>batches.length)-before<4,'coalesce drag events');
    await press('s');await frames();
    await pg.evaluate(()=>{for(const d of delayed.splice(0))if(d.sex)delayed.push(d);else d.reply()});
    await pg.waitForFunction(()=>delayed.some(d=>d.sex));await frames();
    assert.equal(await labels.count(),0,'stale anatomy');
    await pg.evaluate(()=>delayed.splice(0).forEach(d=>d.reply()));
    await labels.filter({hasText:'Sertoli cell'}).first().waitFor();
    await press('v');await pg.waitForFunction(()=>delayed.some(d=>d.plane===1));
    await press('a');assert.equal(await toggle.getAttribute('aria-pressed'),'false');
    await pg.evaluate(()=>delayed.splice(0).forEach(d=>d.reply()));await frames();
    assert.equal(await labels.count(),0,'reply after switch-off');

    // Reload now restores the settled link, including the last anatomy and
    // label switch. Open the plain address for the fresh phone defaults.
    await pg.waitForFunction(()=>{
      const p=new URLSearchParams(location.hash.slice(1));
      return p.get('sex')==='male'&&p.get('plane')==='sagittal'&&p.get('labels')==='0'
    });
    await pg.setViewportSize({width:390,height:844});await pg.reload();await settled();
    assert.ok(await pg.locator('#quickLabels').isHidden());
    assert.deepEqual(await pg.evaluate(()=>histo.mode()),[1,1]);
    assert.equal(await toggle.getAttribute('aria-pressed'),'false');
    await pg.goto(url);await settled();
    assert.deepEqual(await pg.evaluate(()=>histo.mode()),[0,0]);
    assert.equal(await toggle.getAttribute('aria-pressed'),'true');
    await geometry();
    await pg.locator('#hide').click();await toggle.click();
    assert.equal(await toggle.getAttribute('aria-pressed'),'false');
    assert.equal(await labels.count(),0);
    await pg.locator('#hide').click();await toggle.click();
    assert.ok(await pg.locator('#side').isHidden());await geometry();
    await pg.setViewportSize({width:390,height:340});  // limited room above the phone keyboard
    await pg.locator('#hide').click();await open.click();await search.fill('eyelash');await options.first().click();
    await destination('Eyelash');assert.ok(await pg.locator('#side').isHidden());
    assert.deepEqual(errors,[]);
    console.log('Search, tour navigation, adaptive labels, delayed replies and phone layout passed.');
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
