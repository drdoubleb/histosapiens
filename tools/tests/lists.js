// Lists of one's own: every finding, tour stop and syndrome as a stop and as a question, and the
// letters that name them in a link. Run after node build.js.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{ROOT,engine,stops,rng}=require('../lib');
const read=f=>fs.readFileSync(path.join(ROOT,'src/viewer',f),'utf8'),json=f=>JSON.parse(read(f));
const fold=new Function('return '+read('atlas.js').match(/function fold\(s\)\{[\s\S]*?\n\}/)[0])();
const {questionBank,answerChoices,questionHints,quizStains,siteName,shortCode,listTools,plainTitle,qrCode,readSamples,writeSamples,biopsyTools}=new Function(
  read('questions.js')+read('codes.js')+read('lists.js')+';return {questionBank,answerChoices,questionHints,quizStains,siteName,shortCode,listTools,plainTitle,qrCode,readSamples,writeSamples,biopsyTools}')();
for(const f of ['lists.js','codes.js'])assert.doesNotMatch(read(f),/\(\?<[=!]/,f+' uses a lookbehind');
const E=engine(),cases=E.pathologies,taken=json('biopsies.json'),tour=[...stops(),...taken.tour],bank=questionBank(cases,stops(),json('landmarks.json'),{...json('quiz.json'),biopsies:taken.quiz},fold);
const {placeOf,stopsFor,describe,options,usual,ringNote,questionFor,writeTour,writeQuiz,readTour,readQuiz}=listTools(cases,tour,bank,E.stains,fold);
const says=(text,name)=>(' '+fold(text||'')+' ').includes(' '+fold(name)+' ');

// Nothing that a link can name shares its letters with something else.
const places=[...tour.map(st=>'t/'+st.id),...cases.flatMap(c=>[...c.type==='Syndromes'?[c.id]:[],...c.stops.map(st=>c.id+'/'+st.id)])];
const names=Object.values(bank.names).flatMap(m=>[...m.keys()]);
for(const [what,list] of [['places',places],['answers',names.map(n=>'name/'+n)],['cases',cases.map(c=>'case/'+c.id)]]){
  const seen=new Map();
  for(const id of list){const code=shortCode(id);assert.ok(!seen.has(code),what+' share a code: '+id+' and '+seen.get(code));seen.set(code,id)}
}
for(const c of cases)assert.equal(new Set((c.stains||[]).map(id=>shortCode('stain/'+id).slice(0,3))).size,(c.stains||[]).length,'two stains of '+c.id+' share a code');
assert.equal(new Set(names.map(fold)).size,names.length,'an answer stands in two lists');

// Every place can be shown, and whatever it can be asked works as a question.
let asked=0,silent=0;const tally={};
for(const at of places){
  const p=placeOf({at}),shown=stopsFor({at}),said=describe({at}),choices=options({at});
  assert.ok(p&&said.title&&said.source,at);
  assert.ok(shown.length&&shown.every(st=>st.home||(st.biopsy?readSamples(st.biopsy):[st.x,st.y,st.w].every(Number.isFinite))&&st.t),at+' cannot be shown');
  if(p.whole)assert.ok(shown.length>=3&&choices.length===1&&choices[0].ask==='q:'+at);
  if(!choices.length){silent++;assert.equal(usual({at}),'');continue}
  assert.equal(usual({at}),choices[0].ask);assert.equal(new Set(choices.map(o=>o.text)).size,choices.length,at+' offers a question twice');
  for(const {ask,text} of choices){
    const q=questionFor({at,ask}),here=at+' asked as '+text;asked++;
    assert.match(text,/^(?:Name|Find) it: ./);assert.ok(q&&q.code,here);
    tally[ask.slice(0,4)]=(tally[ask.slice(0,4)]||0)+1;
    // The link brings back the same question, field and answer.
    const back=readQuiz(q.code);assert.equal(back.gone,0,here);assert.equal(back.list.length,1,here);
    const [r]=back.list;assert.deepEqual([r.id,r.name,r.code,r.fields.map(f=>[f.id,f.x,f.y])],[q.id,q.name,q.code,q.fields.map(f=>[f.id,f.x,f.y])],here);
    if(ask==='here'||ask.startsWith('q:'))assert.equal(ringNote({at,ask}),'',here+' has a remark');
    if(ask.startsWith('q:'))continue;   // tools/tests/quiz.js checks the questions of the quiz
    assert.ok(text.endsWith(': '+q.name));assert.equal(q.fields.length,1);if(p.st)assert.equal(q.fields[0].id,p.st.id,here+' opens somewhere else');
    assert.equal(new Set(answerChoices(q,rng(asked))).size,4,here);assert.ok(q.accept.includes(q.name)&&!q.wrong.some(n=>q.accept.includes(n)),here);
    const [f]=q.fields;
    if(q.c&&!f.biopsy){
      E.setPlane(f.pl|0);E.setSex((f.sex??q.sex)?1:0);E.setPathology(q.c.id);
      const site=q.site||siteName(E.identify(f.x*1000,f.y*1000,f.w/900).organ);
      for(const n of q.accept)assert.ok(!says(site,n),here+' states the site as '+site);
      for(const n of [...q.accept,...q.near,...q.wrong,q.c.short])assert.ok(!q.history||!says(q.history,n),here+' has a history that says '+n);
      for(const id of quizStains(q,cases,E.stains,fold))assert.ok(q.c.stains.includes(id),here)
    }
    for(const {title='',text:hint} of questionHints(q,f,cases,fold)){
      assert.ok(hint,here+' has an empty hint');
      for(const n of q.accept)assert.ok(!says(title,n)&&!says(hint,n),here+' has a hint that says '+n+': '+title+' '+hint)
    }
  }
}

// A field that was checked for the diagnosis asks for it. Otherwise a feature to click on comes first.
const first=at=>options({at})[0]?.text;
assert.deepEqual(['lupus/wire-loops','uc/crypt-abscess','vhl','vhl/zellballen','t/glomerulus','t/one-more-thing','psoriasis/enthesitis'].map(first),['Name it: Lupus nephritis','Find it: a crypt abscess',
  'Name it: Von Hippel–Lindau syndrome','Name it: Pheochromocytoma','Name it: Glomerulus','Name it: Papillary thyroid carcinoma','Name it: Psoriatic arthritis']);
assert.ok(options({at:'lupus/wire-loops'}).some(o=>o.text==='Find it: a wire loop')&&options({at:'t/glomerulus'}).some(o=>o.text==='Find it: a glomerulus'));
assert.ok(!options({at:'lupus/wire-loops'}).some(o=>/endocarditis/.test(o.text)),'the heart valve is far from this field');

// Any name can be the answer to any field, with three wrong ones from the same company.
const view={x:-100.37654,y:752.14152,w:431.7,pl:0,sex:0};
for(const name of names){
  const q=questionFor({view,ask:'name:'+name});assert.ok(q.wrong.length>=3&&!q.wrong.includes(name)&&q.accept.includes(name)&&q.prompt,name);
  assert.equal(q.c,null);assert.ok(!q.history);assert.equal(new Set(answerChoices(q,rng(3))).size,4,name);
  const [r]=readQuiz(q.code).list;assert.deepEqual([r.name,r.code],[name,q.code]);
  // A prompt that speaks of a ring has one, in a case as well, and the list says where it goes.
  for(const e of [{view},{view:{...view,path:'lupus',stain:''}},{at:'lupus/wire-loops'},{at:'t/glomerulus'}]){
    const ask='name:'+name,q=questionFor({...e,ask});assert.equal(/ring/.test(q.prompt),!!q.ring,name+' in '+(e.at||e.view.path));
    assert.equal(/^A ring/.test(ringNote({...e,ask})),!!q.ring,name+' in '+(e.at||e.view.path));
    assert.equal(q.names,Object.keys(bank.names).find(k=>bank.names[k].has(name)))
  }
}
// In a case the view asks for its diagnosis, with its history. Another answer goes without.
assert.equal(usual({view:{...view,path:'lupus',normal:true}}),'','normal tissue beside a case has no diagnosis');
const inCase={...view,path:'lupus',stain:''},own=questionFor({view:inCase,ask:'here'}),other=questionFor({view:inCase,ask:'name:Gout'});
assert.deepEqual([usual({view:inCase}),usual({view}),own.name,!!own.history,other.name,!!other.history,other.c.id],['here','','Lupus nephritis',true,'Gout',false,'lupus']);

// Views keep their place to a micrometer and their width to half a percent. Under the electron microscope a nanometer counts.
const rnd=rng(11);
for(let i=0;i<4000;i++){
  const c=rnd()<.6?cases[Math.floor(rnd()*cases.length)]:null,stain=c?.stains&&rnd()<.6?c.stains[Math.floor(rnd()*c.stains.length)]:'';
  const fine=stain==='em',v={x:rnd()*640-300,y:rnd()*1770-5,w:10**(fine?rnd()*6.4-.3:1.2+rnd()*5.2),pl:Math.floor(rnd()*3),sex:rnd()<.5?1:0,path:c?.id||'',stain,...c&&rnd()<.3?{normal:true}:{}};
  const text=writeTour([{view:v}]),{list,gone}=readTour(text),r=list[0]?.view;assert.equal(gone,0,text);assert.match(text,/^1[2-9A-HJ-NP-Z]{12,24}$/);
  const near=fine?1.6e-6:.0004;assert.ok(Math.abs(r.x-v.x)<near&&Math.abs(r.y-v.y)<near&&Math.abs(r.w/v.w-1)<.005,JSON.stringify([v,r]));
  assert.deepEqual([r.pl,r.sex,r.path||'',r.stain||'',!!r.normal],[v.pl,v.sex,v.path,v.stain,!!v.normal]);
  assert.equal(writeTour([{view:r}]),text,'a view changes when its link is shared again')
}
// A biopsy comes back with the very same samples, or its pieces would have other edges. Its place in the list of instruments is for good.
assert.deepEqual(biopsyTools.slice(0,11),['core14','core16','core18','stereotactic','trephine','punch','shave','forceps','cup','cervical','excision']);
assert.deepEqual(Object.keys(E.biopsy.tools),biopsyTools);
for(let i=0;i<1500;i++){
  const c=rnd()<.6?cases[Math.floor(rnd()*cases.length)]:null,at=()=>[+(rnd()*640-300).toFixed(2),+(rnd()*1770-5).toFixed(2)],n=1+Math.floor(rnd()*6);
  const biopsy=writeSamples(Array.from({length:n},()=>{const [x0,y0]=at(),[x1,y1]=at();return {tool:biopsyTools[Math.floor(rnd()*11)],x0,y0,x1,y1}}));
  const v={x:+(rnd()*75).toFixed(3),y:+(rnd()*25).toFixed(3),w:10**(1.2+rnd()*3.4),pl:Math.floor(rnd()*3),sex:rnd()<.5?1:0,path:c?.id||'',stain:c?.stains?.[0]||'',biopsy};
  const text=writeTour([{view:v}]),{list,gone}=readTour(text),r=list[0]?.view;assert.equal(gone,0,biopsy);assert.equal(text.length,14+(v.path?5:0)+(v.stain?3:0)+(v.stain==='em'?4:0)+15*n);
  assert.deepEqual([r.biopsy,r.pl,r.sex,r.path||'',r.stain||''],[biopsy,v.pl,v.sex,v.path,v.stain]);assert.ok(Math.abs(r.x-v.x)<.0004&&Math.abs(r.y-v.y)<.0004);
  const [st]=stopsFor({view:r});assert.deepEqual([st.biopsy,st.pl],[biopsy,v.pl]);
  for(const cut of [text.slice(0,-3),text.slice(0,-15)])assert.equal(readTour(cut).gone,1,'half a biopsy')
}
{ // In a case it asks for the diagnosis, like any other view, and never to click on something in the section.
  const core={x:48,y:12.5,w:16000,pl:0,sex:1,path:'pca',stain:'',biopsy:'core18_19.5_905.2_6.5_913.2'},e={view:core},q=questionFor({...e,ask:usual(e)});
  assert.deepEqual([usual(e),q.name,q.fields[0].biopsy,!!q.history],['here','Prostatic adenocarcinoma',core.biopsy,true]);assert.ok(options(e).every(o=>/^Name it/.test(o.text)));
  assert.deepEqual([options({view:{...core,path:''}}),describe({view:{...core,path:''}}).source],[[],'Normal · your own biopsy']);
  const missed=questionFor({...e,ask:'name:No lesion in this sample'});assert.ok(missed.wrong.includes('Prostatic adenocarcinoma'));
  assert.deepEqual([first('t/two-prostate-cores'),questionFor({at:'t/two-prostate-cores',ask:'here'}).fields[0].biopsy],['Name it: Prostatic adenocarcinoma',taken.tour.find(s=>s.id==='two-prostate-cores').biopsy]);
  for(const biopsy of ['core16_1_2_3','laser_1_2_3_4','<b>'])assert.equal(placeOf({view:{...core,biopsy}}),null)
}
// The normal glomerulus on EM: the tour stop is normal tissue, and so is a view of it beside a case.
{
  const at='t/filtration-barrier',beside={x:-100.4297,y:752.0986,w:6,pl:0,sex:0,path:'mcd',stain:'em',normal:true};
  assert.deepEqual([placeOf({at}).c,first(at),stopsFor({at})[0].normal,stopsFor({at})[0].stain],[null,'Name it: Glomerular basement membrane',true,'em']);
  assert.deepEqual([placeOf({view:beside}).c,placeOf({view:beside}).field.stain,placeOf({view:{...beside,stain:'pas'}}).field.stain],[null,'em',''])
}
// Whole lists. What has gone is left out and counted, and damage does no harm.
const list=['t/glomerulus','lupus/wire-loops','vhl','amyloid/congo-red-glomerulus'].filter(at=>placeOf({at})).map(at=>({at}));list.splice(2,0,{view:inCase});
const text=writeTour(list),back=readTour(text);assert.deepEqual(back.list.map(e=>e.at||'view'),list.map(e=>e.at||'view'));
assert.deepEqual(readTour('ZZZZZ'+text).gone,1);assert.deepEqual(readTour('ZZZZZ'+text).list[0],null);
for(let i=0;i<text.length;i++){readTour(text.slice(0,i));readTour(text.slice(i));readQuiz(text.slice(i))}
const quiz=list.map(e=>({...e,ask:usual(e)})),line=writeQuiz(quiz);assert.equal(readQuiz(line).list.length,quiz.length);assert.equal(readQuiz(line+line).list.length,quiz.length,'a question comes up twice');
for(const e of [{at:'gone/finding'},{at:'t/gone'},{at:'ptc'},{at:'nowhere'},{view:{...view,path:'gone'}},{view:{...view,path:'lupus',stain:'nowhere'}}])assert.deepEqual([placeOf(e),stopsFor(e),describe(e),options(e),questionFor({...e,ask:'here'}),writeTour([e])],[null,[],null,[],null,'']);
// Titles go into the page as they are. They must not hold a tag.
assert.equal(plainTitle(' <img src=x onerror=alert(1)>  H&E\n'),'‹img src=x onerror=alert(1)› H&E');assert.equal(plainTitle('x'.repeat(200)).length,80);assert.equal(plainTitle(null),'');
assert.equal(stopsFor({view,title:'<b>Tubule</b>'})[0].t,'‹b›Tubule‹/b›');
const size=n=>qrCode('https://www.drdoubleb.com/histosapiens/#quiz=resident&set='+writeQuiz(places.filter(at=>usual({at})==='here').slice(0,n).map(at=>({at,ask:'here'})))).length;
console.log('Lists passed: '+places.length+' places, '+asked+' questions about them ('+silent+' places ask nothing), '+names.length+' answers to choose. A quiz of 10, 30 or 50 own fields takes a code of '+[10,30,50].map(size).join(', ')+' squares.');
