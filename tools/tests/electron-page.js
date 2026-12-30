// The electron microscope on the page: its scale and buttons, the stops in normal tissue, the comparison, links to a nanometer, the quiz and a list
// of the reader's own. Plain tiles stand in for the tissue. tools/tests/glomerular.js checks that.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT}=require('../lib.js');
const SITE='http://localhost/',LIGHT=0.11,FINEST=0.0013;
(async()=>{
  const b=await browser(),errors=[];
  async function reader(address,options={}){
    const c=await b.newContext({viewport:{width:1280,height:800},reducedMotion:'reduce',...options});
    c.setDefaultTimeout(8000);
    await c.route('**/*',r=>r.request().url().split('#')[0]===SITE?r.fulfill({path:path.join(ROOT,'index.html')}):r.abort());
    await c.addInitScript(()=>{
      Object.defineProperty(navigator,'clipboard',{value:{writeText:async text=>{window.copied=text}}});
      window.Worker=class{
        postMessage(q){
          const data={id:q.id,key:q.key};
          if(q.samples)data.samples=Array.from({length:q.samples.length/2},()=>['Kidney','Podocyte foot process',false,null]);
          else if(q.find)data.loc=[q.x,q.y];
          else if(q.n||q.w)data.buf=new Uint32Array(q.n?q.n*q.n:q.w*q.h).fill(0xffd0d0d0).buffer;
          else Object.assign(data,{organ:'Kidney',part:'Podocyte foot process'});
          setTimeout(()=>this.onmessage?.({data}),2)
        }
        terminate(){}
      }
    });
    const pg=await c.newPage();pg.on('pageerror',e=>errors.push(address+' '+e.message));
    await pg.goto(SITE+address);await pg.waitForFunction(()=>window.histo&&!histo.pending()&&!location.hash.includes('question'));
    return pg
  }
  const settled=pg=>pg.waitForFunction(()=>!histo.flying()&&!histo.pending());
  const now=async pg=>{
    await settled(pg);await pg.waitForTimeout(320);   // (the address follows the view after a moment)
    return pg.evaluate(()=>({view:histo.view(),stain:histo.stain(),path:histo.pathology(),hash:location.hash,title:document.getElementById('caseTitle').textContent,
      open:!document.getElementById('caseInfo').hidden,row:[...document.querySelectorAll('#obj button')].map(b=>b.textContent).join(' '),
      bar:document.getElementById('barlab').textContent,mag:document.getElementById('mag').textContent,
      at:document.querySelector('#stops [aria-current=true] .t')?.textContent}))
  };
  const fits=pg=>pg.locator('#comparison button:visible,#stains button:visible').evaluateAll(rows=>rows.length>=15&&rows.every(button=>{
    const r=button.getBoundingClientRect(),p=button.parentElement.getBoundingClientRect();
    return button.scrollWidth<=button.clientWidth&&r.left>=Math.max(0,p.left)&&r.right<=Math.min(innerWidth,p.right)}));
  const close=(p,q,um,what)=>assert.ok(Math.hypot(p[0]-q[0],p[1]-q[1])<um&&Math.abs(p[2]/q[2]-1)<0.006,what+': '+p+' and '+q);

  { // The stop in the Urinary tour shows normal tissue, with the stains and the comparison of the glomerular cases.
    const pg=await reader('#tour=urinary&stop=filtration-barrier'),first=await now(pg);
    assert.deepEqual([first.stain,first.path,first.title,first.at],['em','','Normal · Kidney','Filtration barrier']);
    assert.ok(first.view[2]<0.02&&/ nm$/.test(first.bar)&&/^\d\d,000×$/.test(first.mag),JSON.stringify(first));
    assert.equal(first.row,'Fit 1k× 3k× 10k× 30k× 100k×');
    assert.ok(await fits(pg),'nine buttons for the diagnoses and seven stains in the panel');
    // Another disease at the same wall, under the same microscope
    await pg.click('#comparison [data-compare=membranous]');const mn=await now(pg);
    assert.deepEqual([mn.stain,mn.path,mn.title,mn.at],['em','membranous','Membranous nephropathy · Kidney','Subepithelial deposits']);
    close(mn.view,first.view,0.001,'the comparison moves the slide');assert.match(mn.hash,/case=membranous&finding=capillary-wall/);
    await pg.click('#showNormal');const normal=await now(pg);assert.deepEqual([normal.stain,normal.path],['em','']);close(normal.view,first.view,0.001,'Normal');
    // Light cannot follow to this scale.
    await pg.click('#stains [data-stain=""]');const light=await now(pg);
    assert.equal(light.stain,'');assert.ok(Math.abs(light.view[2]-LIGHT)<1e-6&&/ µm$/.test(light.bar),light.view[2]+' '+light.bar);
    assert.equal(light.row,'Fit 1× 4× 10× 20× 40×');
    // Back to EM: a button sets the magnification of a print, and the wheel stops at the finest view.
    await pg.click('#stains [data-stain=em]');await pg.click('#obj [data-m="40"]');const deep=await now(pg);
    assert.ok(Math.abs(deep.view[2]-264.6/1e5)<1e-6&&deep.mag==='100,000×',deep.view[2]+' '+deep.mag);
    for(let i=0;i<4;i++){await pg.keyboard.press('+');await settled(pg)}
    assert.ok(Math.abs((await now(pg)).view[2]-FINEST)<1e-7);
    // The stops before and after it are H&E of the same tissue, with no case.
    await pg.goto(SITE+'#tour=urinary&stop=filtration-barrier');await settled(pg);
    await pg.click('#next');const after=await now(pg);assert.deepEqual([after.stain,after.path,after.open,after.at],['','',false,'Juxtaglomerular apparatus']);
    await pg.click('#prev');const back=await now(pg);assert.deepEqual([back.stain,back.at],['em','Filtration barrier']);close(back.view,first.view,0.001,'back at the stop')
  }

  { // The stop in cross-cut muscle, and a comparison with a case that has no EM
    const pg=await reader('#tour=musculoskeletal&stop=muscle-em'),first=await now(pg);
    assert.deepEqual([first.stain,first.path,first.at],['em','','Muscle on EM']);assert.ok(first.view[2]<0.06&&/^Normal · /.test(first.title),first.title);
    await pg.goto(SITE+'#case=mitochondrial-myopathy&finding=parking-lot');const mito=await now(pg);
    assert.deepEqual([mito.stain,mito.path,mito.at],['em','mitochondrial-myopathy','Parking-lot inclusions']);assert.ok(mito.view[2]<0.01);
    await pg.click('#comparison [data-compare=dmd]');const dmd=await now(pg);assert.deepEqual([dmd.stain,dmd.path],['','dmd']);assert.ok(dmd.view[2]>=LIGHT-1e-9,'light at '+dmd.view[2])
  }

  { // A free view keeps its place to a nanometer, on a phone as well.
    const pg=await reader('#case=pign&finding=capillary-wall');
    const box=await pg.locator('#view').boundingBox();
    await pg.mouse.move(box.x+800,box.y+400);await pg.mouse.down();await pg.mouse.move(box.x+733,box.y+341,{steps:4});await pg.mouse.up();
    const here=await now(pg);assert.match(here.hash,/stain=em/);assert.match(here.hash,/x=-100\.\d{5,6}&y=752\.\d{5,6}&zoom=/);
    const phone=await reader(here.hash,{viewport:{width:390,height:844},isMobile:true,hasTouch:true}),there=await now(phone);
    close(there.view,here.view,0.0021,'a link on a phone');assert.deepEqual([there.stain,there.path],['em','pign']);
    // The menus over the slide, and the panel behind the button
    assert.equal(await phone.textContent('#quickStain'),'EM');await phone.tap('#quickCase');assert.equal(await phone.locator('#quickChoices button').count(),9);
    await phone.tap('#quickChoices [data-compare=mcd]');assert.equal((await now(phone)).path,'mcd');
    await phone.tap('#hide');assert.ok(await fits(phone),'the buttons on a phone')
  }

  { // A question on a structure that only EM shows. It stays there for the answer and leaves with it.
    const pg=await reader('#quiz=student&question=structure-slit-diaphragm-urinary'),q=await now(pg);
    assert.equal(q.stain,'em');assert.ok(q.view[2]<0.005);assert.ok(await pg.isVisible('#quizRing'));assert.match(await pg.textContent('#quizSite'),/EM/);
    await pg.click('#quizChoices button:has-text("Slit diaphragm")');const told=await now(pg);
    assert.equal(told.stain,'em');close(told.view,q.view,0.001,'the answer');assert.match(await pg.textContent('#quizVerdict'),/Correct/);
    await pg.click('#quizNext');await pg.click('#tours');const out=await now(pg);assert.equal(out.stain,'');assert.ok(out.view[2]>=LIGHT-1e-9);
    // From a field on EM to one on H&E, without a flight in between
    const find=await reader('#quiz=student&question=find-foot-process-of-a-podocyte-urinary');assert.equal((await now(find)).stain,'em');
    await find.mouse.click(900,300);await find.waitForTimeout(600);assert.match(await find.textContent('#quizVerdict'),/Correct/)
  }

  { // A list of the reader's own holds the stop and a view beside it. The link gives both back.
    const pg=await reader('#tour=urinary&stop=filtration-barrier');
    await pg.click('#ownNew');await pg.keyboard.press('t');
    const box=await pg.locator('#view').boundingBox();
    await pg.mouse.move(box.x+800,box.y+400);await pg.mouse.down();await pg.mouse.move(box.x+871,box.y+447,{steps:4});await pg.mouse.up();await settled(pg);
    const seen=(await now(pg)).view;await pg.mouse.move(box.x+640,box.y+20);await pg.keyboard.press('t');
    const kept=await pg.evaluate(()=>histo.list().mine.entries);
    assert.equal(kept[0].at,'t/filtration-barrier');assert.deepEqual([kept[1].view.path,kept[1].view.stain,kept[1].view.normal],['mcd','em',true]);
    await pg.click('#ownOpen');await pg.click('#ownTour');await settled(pg);const own=await now(pg);
    const other=await reader(own.hash.replace(/stop=\d+/,'stop=2')),view=await now(other);
    assert.deepEqual([view.stain,view.path],['em','']);assert.ok(Math.hypot(view.view[0]-seen[0],view.view[1]-seen[1])<0.003,'a view in a list: '+view.view+' and '+seen)
  }
  await b.close();
  assert.deepEqual(errors,[]);
  console.log('Electron microscopy on the page: scale and buttons, a stop in normal tissue, eight diagnoses at one wall, muscle and a case without EM, links to a nanometer, a question and a list passed.')
})().catch(e=>{console.error(e);process.exit(1)});
