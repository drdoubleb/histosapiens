// The questions of the quiz. Nothing here touches the page, so that
// tools/tests/quiz.js can check every question without a browser.
//
// A case asks for its diagnosis through `quiz`, beside its summary:
//   ask     findings that show enough to make the diagnosis. A question opens
//           on one of them, in its teaching stain. ":he" after the ID opens H&E.
//   wrong   other answers to offer. Case IDs, or names of diagnoses with no case.
//           The cases it is compared with in the library are offered as well.
//   answer  the diagnosis, where it differs from the name of the case
//   accept  other case IDs or names that are also right
//   near    broader names, or close relatives that these fields cannot rule out.
//           Never a choice. A reader who types one gets a second try.
//   core    true for a topic that a medical student should know
//   area    where to list the question, if not under the system of the case
//   alone   true to leave out the cases it is compared with
//   clue    a hint to use in place of the caption of the first finding
//   tells   other words that would give the answer away in a hint
//   site    the site to state, if not the organ at the center of the field
// A list of these asks about several sites or lesions. false leaves the case out.
//
// quiz.json holds the normal structures in groups. Within a group no two names
// can be right for one place, so each serves as a wrong answer for the others.
//   at      a tour stop ID, "Region/Title" of a landmark, or a field of its own
//           [x and y in mm, width in um, plane, sex (-1 for either), tissue label]
//   ring    the question is about the point in the middle, which gets a ring
//   tissue  what the engine calls that point, at a ring on a tour stop
//   near    broader names, such as the organ. As above, they get a second try.
//   words   other names to find it by while typing
const quizAreas={'Blood & marrow':'Blood & lymphoid',Eye:'Special senses'};
function questionBank(cases,stops,landmarks,data,fold){
  const byId=new Map(cases.map(c=>[c.id,c])),tour=new Map(stops.map(st=>[st.id,st]));
  const entries=c=>c?.quiz?[].concat(c.quiz):[];
  const nameOf=id=>{const c=byId.get(id);return c?entries(c)[0]?.answer||c.name:id};
  // Every answer a reader can type. Its labels are short names such as PTC and
  // its words other names. The search words of a landmark, such as its organ,
  // find it as well, but come last.
  const names={pathology:new Map(),histology:new Map()};
  function learn(kind,name,words='',labels=[],around=''){
    const known=names[kind].get(name)||{labels:[],words:data.words[name]||'',around:''};
    names[kind].set(name,{labels:[...known.labels,...labels.filter(Boolean).map(fold)],words:known.words+' '+words,around:known.around+' '+around})
  }
  const questions=[];
  const partners=c=>cases.filter(d=>d!==c&&d.quiz&&(
    c.compareGroup&&!c.compareSite&&d.compareGroup===c.compareGroup||c.compareWith===d.id||d.compareWith===c.id));
  for(const c of cases)entries(c).forEach((e,i)=>{
    const name=e.answer||c.name,accept=[name,...(e.accept||[]).map(nameOf)],near=(e.near||[]).map(nameOf);
    const others=e.alone?[]:partners(c);
    const wrong=[...new Set([...(e.wrong||[]).map(nameOf),...others.map(d=>nameOf(d.id))])].filter(n=>!accept.includes(n)&&!near.includes(n));
    // The first entry carries the names of the case. A later one is about
    // another lesion, which the words for the whole case would only confuse.
    learn('pathology',name,...i?[]:[c.name+' '+c.aliases,[c.compareLabel,c.short]]);
    for(const n of [...accept,...near,...wrong])learn('pathology',n);
    questions.push({
      id:c.id+(i?'-'+(i+1):''),kind:'pathology',c,name,accept,near,wrong,core:!!e.core,
      area:e.area||quizAreas[c.system]||c.system,prompt:'What is the diagnosis?',
      fields:e.ask.map(a=>{
        const [id,mode]=a.split(':'),st=c.stops.find(st=>st.id===id);
        return {...st,finding:id,stain:mode==='he'?'':st.stain||''}
      }),
      // With several entries the other findings may belong to another lesion.
      clue:e.clue,tells:e.tells,site:e.site,more:entries(c).length>1?[]:c.stops
    })
  });
  const places=new Map(landmarks.flat().map(row=>[row[1]+'/'+row[0],row]));
  for(const g of data.structures)for(const e of g.items){
    const accept=[e.name,...(e.accept||[])],near=[...(e.near||[]),...(g.near||[])].filter(n=>!accept.includes(n));
    const wrong=[...g.items.map(o=>o.name),...(g.wrong||[])].filter(n=>!accept.includes(n)&&!near.includes(n));
    let around='';
    const listed=Array.isArray(e.at)?e.at:[e.at];
    const fields=listed.map(at=>{
      if(Array.isArray(at)){const [x,y,w,pl,sex,tissue]=at;return {x,y,w,pl,sex:sex<0?undefined:sex,tissue}}
      const st=tour.get(at);
      if(st)return {...st,stop:st,tissue:e.tissue};
      const [title,region,x,y,w,pl,sex,tissue,aliases]=places.get(at)||[];
      around+=' '+(aliases||'');
      return {title,region,x,y,w,pl,sex:sex<0?undefined:sex,tissue}
    });
    learn('histology',e.name,e.words,[],around);
    for(const n of [...accept,...wrong,...near])learn('histology',n);
    questions.push({
      id:'structure-'+fold(e.name).replace(/ /g,'-')+'-'+fold(g.area).replace(/ /g,'-'),kind:'histology',c:null,
      name:e.name,accept,near,wrong,core:!!e.core,area:g.area,
      prompt:g.ask||'What is at the ring?',ring:!!g.ring,fields,clue:e.clue,more:[]
    })
  }
  return {questions,names,nameOf}
}

// The site to state with a diagnosis, from the organ that the engine names in the
// middle of the field. "Level IV" of the neck is followed by the node itself.
function siteName(organ){
  const [first,second]=organ.split(' · ');
  return /^Level /.test(first)&&second?second:first
}

// Four answers in random order. rnd returns a number from 0 up to 1.
function shuffled(list,rnd=Math.random){
  const a=[...list];
  for(let i=a.length-1;i>0;i--){const j=Math.floor(rnd()*(i+1));[a[i],a[j]]=[a[j],a[i]]}
  return a
}
const answerChoices=(q,rnd)=>shuffled([q.name,...shuffled(q.wrong,rnd).slice(0,3)],rnd);

// A medical student gets the core topics. No area chosen means all of them.
const pickable=(questions,{level,kinds,areas})=>questions.filter(q=>
  (level!=='student'||q.core)&&kinds.has(q.kind)&&(!areas.size||areas.has(q.area)));
// A round has as many questions of each kind as the pool allows and never the
// same answer twice. Questions that have been asked least often come first.
function quizRound(pool,asked,size,rnd){
  const rows=shuffled(pool,rnd).sort((a,b)=>(asked.get(a.id)||0)-(asked.get(b.id)||0));
  const kinds=[...new Set(rows.map(q=>q.kind))],round=[],used=new Set();
  function take(kind){
    const q=rows.find(q=>(!kind||q.kind===kind)&&!q.accept.some(n=>used.has(n)));
    if(q){round.push(q);q.accept.forEach(n=>used.add(n))}
    return !!q
  }
  while(round.length<size&&(take(kinds[round.length%kinds.length])||take()));
  return shuffled(round,rnd)
}

// Suggestions while typing. An exact name or abbreviation comes first, then
// names that begin with the words, contain them or are known by them.
function suggestNames(names,text,fold){
  const typed=fold(text),terms=typed.split(' ').filter(Boolean);
  if(typed.length<2)return [];
  const hits=[];
  for(const [name,{labels,words,around}] of names){
    const own=' '+fold(name),other=' '+[...labels,fold(words)].join(' ')+' ',all=own+other+fold(around);
    if(!terms.every(t=>all.includes(' '+t)))continue;
    const rank=own===' '+typed||labels.includes(typed)?0:own.startsWith(' '+typed)?1:terms.every(t=>own.includes(' '+t))?2:
      other.includes(' '+typed+' ')?3:terms.every(t=>other.includes(' '+t))?4:5;
    hits.push([rank,name])
  }
  return hits.sort((a,b)=>a[0]-b[0]||(a[1]<b[1]?-1:1)).map(h=>h[1])
}

// A hint must not name the answer or remove one of the choices. The captions
// were written for readers who know the diagnosis, so leave out each sentence
// that does. Words such as papillary or clear describe what is seen and may
// stay, except beside the noun, as in papillary carcinoma, or in the clear cells
// of a clear cell carcinoma. Leave out advice to look at another stain or case
// as well. A question only offers Normal.
const plainWords=new Set(('acute advanced adult basal benign bilateral bone brain breast cardiac cell cerebellar cerebral cervix chronic classic clear '+
  'colon colonic colorectal common cutaneous cyst cystic disease duct ductal duodenal early endocrine fiber focal follicular giant global granular '+
  'grade heart high injury intraepithelial invasive kidney left lesion lobular low lung lymph lymphoid mantle marginal marrow mature mixed mucinous multiple muscle muscular nerve '+
  'nodal node nodular nodule old oral ovarian ovary pancreatic papillary pituitary placenta placental plexiform primary prostate prostatic pulmonary reactive renal right serous site skin '+
  'small soft spinal squamous subacute superficial systemic testicular thyroid tissue tongue tubular type uterus viral zone').split(' '));
const plainNouns=new Set(('adenocarcinoma adenoma arthritis atrophy carcinoma colitis cystadenoma dermatitis dysplasia encephalitis endocarditis esophagitis gastritis hyperplasia infarct '+
  'leukemia lymphoma melanoma meningitis myositis neoplasm nephritis nephropathy nevus pneumonia polyp sarcoma teratoma thyroiditis tumor').split(' '));
const joiningWords=new Set('a and at by for from in of on or the to with'.split(' '));
const diseaseWord=/(?:oma|osis|asis|itis|emia)$/,commonWord=/^(?:necrosis|fibrosis|sclerosis|stroma)$/;
const advice=/\b(?:switch|select|choose|change)\b(?! to normal)|\bexamples?\b|\bprevious stop\b/i,stainNames=/\b[Cc]ompare\b.*(?:[A-Z]{2}|H&E|Kappa)/;
const lookingBack=/\b(?:it|its|they|their|them|these|those|both|others|the two|therefore)\b/i;
function hintFilter(q,cases,fold){
  const bare=w=>w.length>4&&!/(?:ss|us|is)$/.test(w)?w.replace(/s$/,''):w,stem=w=>w.length>6?w.slice(0,6):w;
  const split=text=>fold(text).split(' ').map(bare).filter(w=>w&&!joiningWords.has(w));
  const related=q.c?cases.filter(d=>d!==q.c&&(q.c.compareGroup&&d.compareGroup===q.c.compareGroup||q.c.compareWith===d.id||d.compareWith===q.c.id)):[];
  const answers=[...q.accept,...q.c?[q.c.name,q.c.short]:[]].map(split);
  const others=[...q.wrong,...q.near,...related.flatMap(d=>[d.name,d.short,d.detail||''])].map(split);
  const cells=answers.flatMap(a=>a.filter((w,i)=>a[i+1]==='cell').map(w=>[w,'cell']));
  const phrases=[...answers,...others,...cells].map(a=>' '+a.join(' ')+' ').filter(p=>p.length>4);
  // Labels such as PV and Late only count as they are written on the buttons.
  const labels=[q.c,...related].map(c=>c?.compareLabel).filter(Boolean)
    .map(l=>new RegExp('(?:^|\\W)'+l.replace(/[^\w ]/g,'\\$&')+'(?!\\w)'));
  const telling=new Set([...answers.flat().filter(w=>w.length>2&&!plainWords.has(w)&&!plainNouns.has(w)),...split(q.tells||'')].map(stem));
  const named=new Set(others.flat().filter(w=>diseaseWord.test(w)&&!commonWord.test(w)&&!plainNouns.has(w)));
  // An adjective beside its noun, as in "papillary carcinoma" for any thyroid case.
  const pairs=others.flatMap(a=>[...a.filter(w=>plainNouns.has(w)),'tumor'].flatMap(n=>a.filter(w=>w!==n&&w!=='cell').map(w=>' '+w+' '+n+' ')));
  return sentence=>{
    const words=split(sentence),text=' '+words.join(' ')+' ';
    return phrases.some(p=>text.includes(p))||pairs.some(p=>text.includes(p))||labels.some(l=>l.test(sentence))||
      words.some(w=>telling.has(stem(w))||named.has(w))||
      answers.some(a=>words.some(w=>plainNouns.has(w)&&a.includes(w))&&words.some(w=>!plainNouns.has(w)&&w!=='cell'&&a.includes(w)))
  }
}
function hintText(text,tells){
  let lost=false;
  return text.replace(/([.!?])\s+(?=[A-Z“"(])/g,'$1\n').split('\n').filter(t=>{
    // After a gap, "They" or "its" may no longer refer to anything.
    lost=advice.test(t.replace(/\bthis example\b/gi,''))||stainNames.test(t)||tells(t)||lost&&lookingBack.test(t);
    return !lost
  }).join(' ')
}
// The next thing to look at. This field comes first, then others that can open
// the question, then further findings in the order of the case.
function questionHints(q,opening,cases,fold){
  if(!q.c)return [{text:q.clue}];
  const tells=hintFilter(q,cases,fold),hints=[];
  for(const st of [opening,...q.fields,...q.more].filter((st,i,a)=>a.findIndex(o=>o.id===st.id)===i)){
    const own=q.clue&&st.id===q.fields[0].id,text=own?q.clue:hintText(st.s,tells);
    if(text)hints.push({st,title:own||tells(st.t)?'':st.t,text});
    if(hints.length===3)break
  }
  return hints
}
