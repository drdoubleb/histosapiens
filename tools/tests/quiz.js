// Every question of the quiz: its places, its answers and its hints. Run after node build.js.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{ROOT,engine,stops,rng}=require('../lib');
const read=f=>fs.readFileSync(path.join(ROOT,'src/viewer',f),'utf8'),json=f=>JSON.parse(read(f));
const fold=new Function('return '+read('atlas.js').match(/function fold\(s\)\{[\s\S]*?\n\}/)[0])();
const {questionBank,answerChoices,suggestNames,questionHints,quizRound,pickable,siteName}=
  new Function(read('questions.js')+';return {questionBank,answerChoices,suggestNames,questionHints,quizRound,pickable,siteName}')();
const E=engine(),cases=E.pathologies,data=json('quiz.json');
const {questions,names}=questionBank(cases,stops(),json('landmarks.json'),data,fold);
// Safari before 16.4 refuses a whole script over one lookbehind, and the slide with it.
for(const f of ['questions.js','quiz.js'])assert.doesNotMatch(read(f),/\(\?<[=!]/,f+' uses a lookbehind');
const says=(text,name)=>(' '+fold(text)+' ').includes(' '+fold(name)+' ');

// A new case brings its own question, or says that it has none.
const known=new Set(['ask','wrong','answer','accept','near','area','core','alone','clue','tells','site']),ids=new Set(cases.map(c=>c.id));
for(const c of cases){
  if(c.type==='Syndromes'){assert.ok(!c.quiz,c.id+' is a syndrome. Its lesions carry the questions');continue}
  assert.ok(c.quiz!==undefined,c.id+' needs a quiz entry beside its summary, or quiz:false');
  for(const e of c.quiz?[].concat(c.quiz):[]){
    for(const key of Object.keys(e))assert.ok(known.has(key),c.id+' has an unknown quiz field '+key);
    assert.ok(e.ask?.length,c.id+' needs a finding to ask about');
    for(const a of e.ask){
      const [id,mode]=a.split(':');
      assert.ok(c.stops.some(st=>st.id===id),c.id+' asks about an unknown finding '+id);
      assert.ok(mode===undefined||mode==='he',c.id+' '+a)
    }
    // A single lowercase word is a case ID. Diagnoses with no case start with a capital.
    for(const n of [...(e.wrong||[]),...(e.accept||[]),...(e.near||[])])
      assert.ok(ids.has(n)||/^[A-Z]/.test(n),c.id+' refers to an unknown case '+n)
  }
}

assert.equal(new Set(questions.map(q=>q.id)).size,questions.length,'question IDs repeat');
for(const kind of ['pathology','histology']){
  const seen=new Map();
  for(const name of names[kind].keys()){
    assert.ok(!seen.has(fold(name)),name+' and '+seen.get(fold(name))+' differ only in spelling');
    seen.set(fold(name),name);
    assert.equal(suggestNames(names[kind],name,fold)[0],name,'typing '+name)
  }
}
for(const [typed,name] of [['TB','Tuberculosis'],['ptc','Papillary thyroid carcinoma'],['DCIS','Ductal carcinoma in situ'],['CLL','Chronic lymphocytic leukemia / small lymphocytic lymphoma'],['wart','Verruca vulgaris']])
  assert.equal(suggestNames(names.pathology,typed,fold)[0],name,typed);
for(const [typed,name] of [['clara','Club cell'],['GEJ','Gastroesophageal junction'],['PCT','Proximal convoluted tubule'],['adenohypophysis','Anterior pituitary'],['aorta','Elastic artery']])
  assert.equal(suggestNames(names.histology,typed,fold)[0],name,typed);

const areas=new Map();let hints=0,places=0;
for(const q of questions){
  const at=q.id+' ('+q.name+')';
  if(!areas.has(q.area))areas.set(q.area,new Set());
  areas.get(q.area).add(q.kind);
  assert.ok(q.wrong.length>=3,at+' needs three wrong answers');
  assert.equal(new Set([...q.accept,...q.near,...q.wrong].map(fold)).size,q.accept.length+q.near.length+q.wrong.length,at+' lists an answer twice');
  for(let i=0;i<4;i++){
    const four=answerChoices(q,rng(i+1));
    assert.equal(new Set(four).size,4,at);assert.ok(four.includes(q.name)&&four.filter(n=>q.accept.includes(n)).length===1,at)
  }
  for(const f of q.fields){
    assert.ok([f.x,f.y,f.w].every(Number.isFinite)&&f.w>0,at+' has a place that does not exist');
    E.setPlane(f.pl|0);places++;
    if(q.c){
      // The site is stated with the question, so it must not name the disease.
      E.setSex((f.sex??q.c.sex)?1:0);E.setPathology(q.c.id);
      const site=q.site||siteName(E.identify(f.x*1000,f.y*1000,f.w/900).organ);
      assert.ok(site&&site!=='Glass'&&!/oma\b|itis\b|osis\b|emia\b|tumor|cyst\b|lesion|disease/i.test(site),at+' states the site as '+site);
      for(const n of q.accept)assert.ok(!says(site,n),at+' states the site as '+site);
      const steps=questionHints(q,f,cases,fold);
      assert.ok(steps.length,at+' has no hint to give at '+f.finding+'. Add a clue');
      for(const {title='',text} of steps){
        hints++;
        for(const n of [...q.accept,...q.near,...q.wrong,q.c.name,q.c.short])assert.ok(!says(title,n)&&!says(text,n),at+' has a hint that says '+n+': '+title+' '+text);
        for(const [,cells] of q.name.matchAll(/(\w+ cell)\b/gi))assert.ok(!says(title,cells)&&!says(text,cells)&&!says(text,cells+'s'),at+' has a hint that says '+cells);
        assert.doesNotMatch(text,/\b(?:Switch|Select|Choose|Change) (?!to Normal)/i,at+' has a hint that leads to another case or stain: '+text)
      }
    }else{
      E.setPathology('');
      for(const sx of f.sex===undefined?[0,1]:[f.sex]){
        E.setSex(sx);
        const {organ,part}=E.identify(f.x*1000,f.y*1000,.5);
        if(q.ring)assert.ok(f.tissue&&[organ,part].includes(f.tissue),at+' should have its ring on '+f.tissue+', not '+organ+' / '+part)
      }
    }
  }
  if(!q.c){
    assert.ok(/^[A-Z].*[.]$/.test(q.clue||''),at+' needs a clue');
    for(const n of [...q.accept,...q.near,...q.wrong])assert.ok(!says(q.clue,n),at+' has a clue that says '+n)
  }
}
// A misspelled area would stand by itself, with one kind of question.
for(const [area,kinds] of areas)assert.equal(kinds.size,2,'only '+[...kinds]+' questions in '+area);

// Rounds mix the two kinds, never repeat an answer and leave recent questions for later.
const both=new Set(['histology','pathology']),student=pickable(questions,{level:'student',kinds:both,areas:new Set()});
assert.ok(student.every(q=>q.core)&&student.length<questions.length);
const asked=new Map(),used=new Set();
for(let i=0;i<20;i++){
  const round=quizRound(student,asked,10,rng(i+1));
  assert.equal(round.length,10);assert.equal(round.filter(q=>q.c).length,5);
  const given=round.flatMap(q=>q.accept);assert.equal(new Set(given).size,given.length);
  for(const q of round){assert.ok(!used.has(q.id),q.id+' came up again too soon');used.add(q.id);asked.set(q.id,1)}
}
const few=pickable(questions,{level:'student',kinds:new Set(['pathology']),areas:new Set(['Oral cavity'])});
assert.equal(quizRound(few,new Map(),10,rng(1)).length,new Set(few.map(q=>q.name)).size);

const count=kind=>questions.filter(q=>q.kind===kind).length;
console.log('Quiz questions passed: '+count('pathology')+' diagnoses and '+count('histology')+' normal structures at '+places+' places, '+hints+' hints, '+areas.size+' areas.');
