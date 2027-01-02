// Every question of the quiz: its places, its answers and its hints. Run after node build.js.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{ROOT,engine,stops,rng}=require('../lib');
const read=f=>fs.readFileSync(path.join(ROOT,'src/viewer',f),'utf8'),json=f=>JSON.parse(read(f));
const fold=new Function('return '+read('atlas.js').match(/function fold\(s\)\{[\s\S]*?\n\}/)[0])();
const {questionBank,answerChoices,suggestNames,questionHints,quizRound,pickable,siteName,quizStains,aimPoints,aimScale,aimed}=
  new Function(read('questions.js')+';return {questionBank,answerChoices,suggestNames,questionHints,quizRound,pickable,siteName,quizStains,aimPoints,aimScale,aimed}')();
const E=engine(),cases=E.pathologies,data={...json('quiz.json'),biopsies:json('biopsies.json').quiz};
const {questions,names}=questionBank(cases,stops(),json('landmarks.json'),data,fold);
// Safari before 16.4 refuses a whole script over one lookbehind, and the slide with it.
for(const f of ['questions.js','quiz.js'])assert.doesNotMatch(read(f),/\(\?<[=!]/,f+' uses a lookbehind');
const says=(text,name)=>(' '+fold(text)+' ').includes(' '+fold(name)+' ');

// A new case brings its own question, or says that it has none.
const known=new Set(['ask','wrong','answer','accept','near','area','core','alone','clue','tells','site','history','stains','click']),ids=new Set(cases.map(c=>c.id));
const onClick=new Set(['id','find','at','xy','w','view','parts','reach','clue','core','name']);
for(const c of cases){
  assert.ok(c.quiz!==undefined,c.id+' needs a quiz entry beside its summary, or quiz:false');
  const syndrome=c.type==='Syndromes';
  for(const e of c.quiz?[].concat(c.quiz):[]){
    for(const key of Object.keys(e))assert.ok(known.has(key)&&!(syndrome&&key==='ask')||syndrome&&key==='show',c.id+' has an unknown quiz field '+key);
    if(syndrome)assert.ok(e.show?.length>=3,c.id+' needs findings to show, one from each lesion');
    else assert.ok(e.ask?.length,c.id+' needs a finding to ask about');
    for(const a of [...(e.ask||[]),...(e.click||[]).map(f=>f.at)]){
      const [id,mode]=a.split(':');
      assert.ok(c.stops.some(st=>st.id===id),c.id+' asks about an unknown finding '+id);
      assert.ok(mode===undefined||mode==='he',c.id+' '+a)
    }
    for(const a of e.show||[])assert.ok(c.stops.some(st=>st.id===a.split(':')[0]),c.id+' shows an unknown finding '+a);
    for(const id of e.stains||[])assert.ok(c.stains?.includes(id),c.id+' offers a stain it does not have, '+id);
    for(const f of e.click||[])for(const key of Object.keys(f))assert.ok(onClick.has(key),c.id+' has an unknown field '+key+' in '+f.find);
    // Every diagnosis comes with a history, which speaks of a patient of the right sex.
    assert.match(e.history||'',/^[A-Z].*\b(?:woman|girl|man|boy)\b.*[.]$/,c.id+' needs a history, such as "A 40-year-old man has ..."');
    const woman=/\b(?:woman|girl)\b/.test(e.history);
    assert.doesNotMatch(e.history,woman?/\b(?:his|he|him)\b/i:/\b(?:her|she)\b/i,c.id+' changes sex: '+e.history);
    if(c.sex!==undefined)assert.equal(woman?0:1,c.sex,c.id+' is not about this patient: '+e.history);
    assert.ok(e.history.length<190,c.id+' has a long history')
    // A single lowercase word is a case ID. Diagnoses with no case start with a capital.
    for(const n of [...(e.wrong||[]),...(e.accept||[]),...(e.near||[])])
      assert.ok(ids.has(n)||/^[A-Z]/.test(n),c.id+' refers to an unknown case '+n)
  }
}

// A diagnosis on a biopsy takes its answers from a case. tools/tests/biopsy.js looks at the tissue.
const onBiopsy=new Set(['case','of','id','biopsy','pl','sex','stain','missed','answer','near','wrong','core','history','site','clue','s']);
for(const e of data.biopsies){
  const at='the biopsy '+(e.id||e.case),c=cases.find(c=>c.id===e.case),woman=/\b(?:woman|girl)\b/.test(e.history);
  for(const key of Object.keys(e))assert.ok(onBiopsy.has(key),at+' has an unknown field '+key);
  assert.match(e.history,/^[A-Z].*\b(?:woman|girl|man|boy)\b.*[.]$/,at);assert.ok(e.history.length<190,at+' has a long history');
  assert.doesNotMatch(e.history,woman?/\b(?:his|he|him)\b/i:/\b(?:her|she)\b/i,at+' changes sex');
  if(c.sex!==undefined)assert.equal(woman?0:1,c.sex,at+' is not about this patient');
  assert.match(e.clue,/^[A-Z].*[.?]$/,at);assert.match(e.s,/^[A-Z].*[.]$/,at);
  assert.ok(e.site&&!/biopsy|core/i.test(e.site),at)
}
assert.equal(new Set(questions.map(q=>q.id)).size,questions.length,'question IDs repeat');
// Shared links name a question by five letters made from its ID.
const {shortCode}=new Function(read('codes.js')+';return {shortCode}')(),byCode=new Map();
for(const {id} of questions){
  const code=shortCode(id);
  assert.ok(!byCode.has(code),id+' has the same code in links as '+byCode.get(code)+'. Give the new one another ID');byCode.set(code,id)
}
for(const kind of Object.keys(names)){
  const seen=new Map();
  for(const name of names[kind].keys()){
    assert.ok(!seen.has(fold(name)),name+' and '+seen.get(fold(name))+' differ only in spelling');
    seen.set(fold(name),name);
    const {list,sure}=suggestNames(names[kind],name,fold);assert.ok(list[0]===name&&sure,'typing '+name)
  }
}
for(const [typed,name] of [['TB','Tuberculosis'],['ptc','Papillary thyroid carcinoma'],['DCIS','Ductal carcinoma in situ'],['CLL','Chronic lymphocytic leukemia / small lymphocytic lymphoma'],['wart','Verruca vulgaris']])
  assert.equal(suggestNames(names.pathology,typed,fold).list[0],name,typed);
// Enter takes a name at once if nothing else can be meant.
for(const [typed,name,clear,among='pathology'] of [['mcl','Mantle cell lymphoma',true],['ALS','Neurogenic atrophy',false],['nephritis','Acute interstitial nephritis',false],['MEN 2B','Multiple endocrine neoplasia type 2B',true,'syndrome']]){
  const {list,sure}=suggestNames(names[among],typed,fold);assert.deepEqual([list[0],sure],[name,clear],typed)
}
for(const [typed,name] of [['clara','Club cell'],['GEJ','Gastroesophageal junction'],['PCT','Proximal convoluted tubule'],['adenohypophysis','Anterior pituitary'],['aorta','Elastic artery']])
  assert.equal(suggestNames(names.histology,typed,fold).list[0],name,typed);

const areas=new Map();let hints=0,places=0;
// The site is stated with a question, so it must not name the disease.
function stateSite(q,f,at){
  E.setPlane(f.pl|0);E.setSex((f.sex??q.sex)?1:0);E.setPathology(q.c.id);
  const site=q.site||siteName(E.identify(f.x*1000,f.y*1000,f.w/900).organ);
  assert.ok(site&&site!=='Glass'&&!/oma\b|itis\b|osis\b|emia\b|tumor|cyst\b|lesion|disease/i.test(site),at+' states the site as '+site);
  for(const n of q.accept)assert.ok(!says(site,n),at+' states the site as '+site)
}
for(const q of questions){
  const at=q.id+' ('+q.name+')';
  if(!areas.has(q.area))areas.set(q.area,new Set());
  areas.get(q.area).add(q.kind);
  if(q.format==='find'){
    const [f]=q.fields,x=f.x*1000,y=f.y*1000,stain=E.stains.get(f.stain||'')?.reveals?f.stain:'';
    assert.ok([x,y,f.w].every(Number.isFinite)&&f.w>0,at+' has a place that does not exist');places++;
    assert.ok(!f.stop?.find,at+' needs a place of its own. The page has to search for this one');
    assert.match(q.clue||'',/^[A-Z].*[.]$/,at+' needs a clue');
    assert.doesNotMatch(q.clue,/\b(?:on the (?:left|right)|at the (?:top|bottom|center|upper|lower)|the ring)\b/i,at+' has a clue for another field: '+q.clue);
    for(const sx of (f.sex??q.sex)===undefined?[0,1]:[f.sex??q.sex]){
      E.setPlane(f.pl|0);E.setSex(sx?1:0);E.setPathology(q.c?.id||'');E.setStain(stain);
      const label=(u,v)=>{const r=E.identify(u,v,aimScale(f));return [r.organ,r.part]},spot=label(x,y),parts=q.parts||[spot[1]||spot[0]];
      assert.ok(aimed([spot],parts),at+' has its spot on '+spot.join(' / ')+', not on '+parts.join(' or '));
      if(f.view)assert.ok(Math.abs(f.view[0]*1000-x)<f.w*.45&&Math.abs(f.view[1]*1000-y)<f.w*.35,at+' lies outside its field');
      // In a field that it fills, any click would do. Once is enough where both anatomies share it.
      if(sx&&(f.sex??q.sex)===undefined)continue;
      let hit=0;const n=56,m=42,u0=f.view?f.view[0]*1000:x,v0=f.view?f.view[1]*1000:y;
      for(let j=0;j<m;j++)for(let i=0;i<n;i++){
        const found=label(u0+((i+.5)/n-.5)*f.w,v0+((j+.5)/m-.5)*f.w*m/n);
        if(aimed([found],parts))hit++;
        // Whatever has the name of the target must count.
        else assert.notEqual(fold(found[1].split(' · ').pop()),fold(q.name),at+' does not accept '+found[1])
      }
      assert.ok(hit<n*m*.45,at+' fills '+Math.round(hit/n/m*100)+'% of its field')
    }
    E.setStain('');continue
  }
  assert.ok(q.wrong.length>=3,at+' needs three wrong answers');
  assert.equal(new Set([...q.accept,...q.near,...q.wrong].map(fold)).size,q.accept.length+q.near.length+q.wrong.length,at+' lists an answer twice');
  for(let i=0;i<4;i++){
    const four=answerChoices(q,rng(i+1));
    assert.equal(new Set(four).size,4,at);assert.ok(four.includes(q.name)&&four.filter(n=>q.accept.includes(n)).length===1,at)
    if(q.format==='biopsy')assert.ok(four.includes('No lesion in this sample'),at+' shows that there is a lesion')
  }
  for(const f of q.fields){
    assert.ok(q.format==='biopsy'?f.biopsy:[f.x,f.y,f.w].every(Number.isFinite)&&f.w>0,at+' has a place that does not exist');
    E.setPlane(f.pl|0);places++;
    if(q.c){
      stateSite(q,f,at);
      if(q.every){
        hints++;assert.ok(f.lesion&&f.lesion!=='undefined',at+' needs a name for the lesion at '+f.finding);
        for(const n of [...q.accept,...q.near,...q.wrong])assert.ok(!says(f.lesion,n),at+' has a lesion named '+f.lesion);
        continue
      }
      const steps=questionHints(q,f,cases,fold);
      assert.ok(steps.length,at+' has no hint to give at '+f.finding+'. Add a clue');
      for(const {st,title='',text} of steps){
        hints++;stateSite(q,st,at+' at '+st.id);
        for(const n of [...q.accept,...q.near,...q.wrong,q.c.name,q.c.short])assert.ok(!says(title,n)&&!says(text,n),at+' has a hint that says '+n+': '+title+' '+text);
        for(const [,cells] of q.name.matchAll(/(\w+ cell)\b/gi))assert.ok(!says(title,cells)&&!says(text,cells)&&!says(text,cells+'s'),at+' has a hint that says '+cells);
        assert.doesNotMatch(text,/\b(?:Switch|Select|Choose|Change) (?!to Normal)/i,at+' has a hint that leads to another case or stain: '+text)
      }
    }else{
      E.setPathology('');E.setStain(f.stain||'');
      for(const sx of f.sex===undefined?[0,1]:[f.sex]){
        E.setSex(sx);
        const {organ,part}=E.identify(f.x*1000,f.y*1000,aimScale(f));
        if(q.ring)assert.ok(f.tissue&&[organ,part].includes(f.tissue),at+' should have its ring on '+f.tissue+', not '+organ+' / '+part)
      }
      E.setStain('');
    }
  }
  if(q.c){
    for(const n of [...q.accept,...q.near,...q.wrong,q.c.name,q.c.short])assert.ok(!says(q.history,n),at+' has a history that says '+n);
    // Nor does a stain on offer name the answer, unless related cases offer it too.
    for(const id of quizStains(q,cases,E.stains,fold)){
      const {name}=E.stains.get(id);
      for(const n of [...q.accept,q.c.short])assert.ok(!says(name,n)&&!says(n,name)||cases.some(d=>d!==q.c&&d.stains?.includes(id)&&d.compareGroup===q.c.compareGroup),at+' offers '+name)
    }
  }else{
    assert.ok(/^[A-Z].*[.]$/.test(q.clue||''),at+' needs a clue');
    for(const n of [...q.accept,...q.near,...q.wrong])assert.ok(!says(q.clue,n),at+' has a clue that says '+n)
  }
}
// Whoever has to name a syndrome chooses among syndromes.
for(const q of questions)if(q.every)for(const n of [...q.accept,...q.near,...q.wrong])assert.ok(names.syndrome.has(n));
assert.ok(!names.syndrome.has('Neurofibroma')&&!names.pathology.has('Neurofibromatosis type 1'));
// A misspelled area would stand by itself, with one kind of question.
for(const [area,kinds] of areas)if(area!=='Syndromes')assert.equal(kinds.size,2,'only '+[...kinds]+' questions in '+area);
const offered=id=>quizStains(questions.find(q=>q.id===id),cases,E.stains,fold);
assert.deepEqual(offered('hpylori'),['warthin-starry','giemsa']);assert.deepEqual(offered('naegleria'),['giemsa']);assert.deepEqual(offered('hsv'),[]);
assert.ok(offered('tfe3rcc').includes('tfe3')&&offered('rcc').includes('tfe3')&&offered('chl').includes('cd30'));

// A click may be off by a radius. Its own spot comes first and gives the label to state.
const around=aimPoints(10,20,5);assert.equal(around.length,42);assert.deepEqual(around.slice(0,2),[10,20]);
for(let i=0;i<42;i+=2)assert.ok(Math.hypot(around[i]-10,around[i+1]-20)<5.001);
assert.ok(aimed([['Kidney','Interstitium'],['Kidney','Macula densa']],['Macula densa'])&&aimed([['Midbrain','']],['Midbrain'])&&!aimed([['Kidney','Interstitium']],['Macula densa']));

// Rounds mix the two kinds, never repeat an answer and leave recent questions for later.
const both=new Set(['histology','pathology']),types=new Set(['name','find']),student=pickable(questions,{level:'student',kinds:both,formats:types,areas:new Set()});
assert.ok(student.every(q=>q.core)&&student.length<questions.length);
const asked=new Map(),used=new Set();
for(let i=0;i<20;i++){
  const round=quizRound(student,asked,10,rng(i+1));
  assert.equal(round.length,10);assert.equal(round.filter(q=>q.c).length,5);assert.equal(round.filter(q=>q.format==='find').length,4);
  const given=round.flatMap(q=>q.accept);assert.equal(new Set(given).size,given.length);
  // Click on a mitosis in this carcinoma, says one question. No other may ask for the carcinoma.
  for(const q of round)for(const n of q.gives)assert.ok(!round.some(o=>o!==q&&o.accept.includes(n)),q.id+' gives away '+n);
  for(const q of round){assert.ok(!used.has(q.id),q.id+' came up again too soon');used.add(q.id);asked.set(q.id,1)}
}
{ // With biopsies there is one in a round of ten, or two if it is about diagnoses alone. Only one of them can have missed.
  const all=new Set(['name','find','biopsy']),pool=kinds=>pickable(questions,{level:'student',kinds,formats:all,areas:new Set()}),taken=round=>round.filter(q=>q.format==='biopsy');
  for(let i=1;i<=12;i++){
    const mixed=quizRound(pool(both),new Map(),10,rng(i)),ill=quizRound(pool(new Set(['pathology'])),new Map(),10,rng(i));
    assert.deepEqual([mixed.length,taken(mixed).length,mixed.filter(q=>q.format==='find').length],[10,1,4]);assert.deepEqual([ill.length,taken(ill).length],[10,2]);
    assert.ok(taken(ill).filter(q=>q.missed).length<2)
  }
  const only=quizRound(pickable(questions,{level:'resident',kinds:both,formats:new Set(['biopsy']),areas:new Set()}),new Map(),50,rng(3));
  assert.ok(only.length>=45&&only.every(q=>q.format==='biopsy'),'a long round on biopsies has '+only.length);
  for(const q of questions)if(q.format==='biopsy')assert.ok(q.accept.concat(q.wrong).includes('No lesion in this sample'),q.id+' never offers that the lesion was missed')
}
for(const formats of [new Set(['name']),new Set(['find'])]){
  const few=pickable(questions,{level:'student',kinds:new Set(['pathology']),formats,areas:new Set(['Oral cavity'])}),round=quizRound(few,new Map(),10,rng(1));
  assert.equal(round.length,new Set(few.map(q=>q.name)).size);assert.ok(round.every(q=>formats.has(q.format)));
  assert.equal(quizRound(pickable(questions,{level:'resident',kinds:both,formats,areas:new Set()}),new Map(),10,rng(2)).length,10)
}
{ // Two dozen questions that share answers can still make ten, in whatever order they come.
  const small=pickable(questions,{level:'resident',kinds:new Set(['pathology']),formats:new Set(['name','find']),areas:new Set(['Oral cavity','Breast'])});
  for(let i=1;i<=60;i++)assert.equal(quizRound(small,new Map(),10,rng(i)).length,10,'a round from a small pool')
}

const count=(kind,format)=>questions.filter(q=>q.kind===kind&&q.format===format).length;
console.log('Quiz questions passed: '+count('pathology','name')+' diagnoses, '+count('pathology','biopsy')+' more on biopsies, and '+count('histology','name')+' normal structures to name, '+
  count('pathology','find')+' and '+count('histology','find')+' to find, at '+places+' places, '+hints+' hints, '+areas.size+' areas.');
