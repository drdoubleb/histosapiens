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
//   history what the clinician wrote. "woman" or "boy" also sets the anatomy.
//   stains  the stains to offer before the answer, if not all those of the case
//   click   features to find on the slide. See below.
// A list of these asks about several sites or lesions. false leaves the case out.
// A syndrome has `show` in place of `ask`: one finding from each lesion. All of them
// belong to the question. A hint names the lesion by the case it comes from, or by
// the words after a colon.
//
// quiz.json holds the normal structures in groups. Within a group no two names
// can be right for one place, so each serves as a wrong answer for the others.
//   at      a tour stop ID, "Region/Title" of a landmark, or a field of its own
//           [x and y in mm, width in um, plane, sex (-1 for either), tissue label, stain]
//   ring    the question is about the point in the middle, which gets a ring
//   tissue  what the engine calls that point, at a ring on a tour stop
//   near    broader names, such as the organ. As above, they get a second try.
//   words   other names to find it by while typing
//
// A question can also ask the reader to click on something. `clicks` in quiz.json
// holds the normal structures by area, and `click` in a case its own features.
//   find    what to click on, with its article: "a Paneth cell"
//   at      the place, as above. In a case, one of its findings, with ":he" for H&E
//   xy      the spot, where it is not in the middle of that finding
//   w       width of the field in um, if not that of the place
//   view    the middle of the field, for a section shown whole. Without it the
//           field opens with the spot somewhere off center.
//   parts   every tissue label that counts, if not just the one at the spot
//   reach   how far from such a label a click still counts, in um
//   clue    a hint. A normal structure can take it from its other question,
//           under the same name or the one given in `name`.
//
// biopsies.json holds diagnoses to make on a biopsy. Each takes its answers from a case:
//   case    its ID, with of: 2 for its second entry
//   biopsy  the samples, as in a link, with pl and sex for the section
//   missed  true if the needle went past the lesion. The answer is then that there is none
//   answer  a diagnosis other than that of the case, with its own near and wrong answers
//   stain   the stain it opens with, if not H&E
//   history, site, clue and core, as above
//   s       what to say after the answer
//
// Shared links name a question by its ID, which comes from the ID of the case, the
// name of the structure or the words in `find`. When these words change, give the
// ID it had before as `id`.
const quizAreas={'Blood & marrow':'Blood & lymphoid',Eye:'Special senses'};
// "a Paneth cell" becomes Paneth cell in a list of answers.
function clickName(find){const name=find.replace(/^(?:an?|the) /,'');return name[0].toUpperCase()+name.slice(1)}
const historySex=text=>/\b(?:woman|girl)\b/.test(text)?0:/\b(?:man|boy)\b/.test(text)?1:undefined;
function questionBank(cases,stops,landmarks,data,fold){
  const byId=new Map(cases.map(c=>[c.id,c])),tour=new Map(stops.map(st=>[st.id,st]));
  const entries=c=>c?.quiz?[].concat(c.quiz):[];
  const nameOf=id=>{const c=byId.get(id);return c?entries(c)[0]?.answer||c.name:id};
  // Every answer a reader can type, in a list for each kind of question. Its labels are
  // short names such as PTC and its words other names. The search words of a landmark,
  // such as its organ, find it as well, but come last.
  const names={pathology:new Map(),syndrome:new Map(),histology:new Map()};
  function learn(list,name,words='',labels=[],around=''){
    const known=names[list].get(name)||{labels:[],words:data.words[name]||'',around:''};
    names[list].set(name,{...known,labels:[...known.labels,...labels.filter(Boolean).map(fold)],words:known.words+' '+words,around:known.around+' '+around})
  }
  const questions=[];
  // A question about a feature of a case names its diagnosis, and one about a syndrome
  // can name its lesions. gives lists these names, which no other question in the round
  // may ask for.
  function ask(q){questions.push({format:'name',names:q.kind,accept:[q.name],near:[],wrong:[],more:[],gives:[],...q})}
  function askToFind(e,q){ask({...q,format:'find',name:e.name||clickName(e.find),find:e.find,core:!!e.core,parts:e.parts,reach:e.reach||0})}
  const partners=c=>cases.filter(d=>d!==c&&d.quiz&&(
    c.compareGroup&&!c.compareSite&&d.compareGroup===c.compareGroup||c.compareWith===d.id||d.compareWith===c.id));
  for(const c of cases)entries(c).forEach((e,i)=>{
    const name=e.answer||c.name,accept=[name,...(e.accept||[]).map(nameOf)],near=(e.near||[]).map(nameOf);
    const others=e.alone?[]:partners(c);
    const wrong=[...new Set([...(e.wrong||[]).map(nameOf),...others.map(d=>nameOf(d.id))])].filter(n=>!accept.includes(n)&&!near.includes(n));
    // The first entry carries the names of the case. A later one is about
    // another lesion, which the words for the whole case would only confuse.
    const list=e.show?'syndrome':'pathology';
    learn(list,name,...i?[]:[c.name+' '+c.aliases,[c.compareLabel,c.short]]);
    if(entries(c).some(o=>o.answer!==e.answer))names[list].get(name).several=true;
    for(const n of [...accept,...near,...wrong])learn(list,n);
    const finding=a=>{
      const [id,mode]=a.split(':'),st=c.stops.find(st=>st.id===id);
      return {...st,finding:id,stain:mode==='he'?'':st.stain||''}
    };
    const area=e.show?'Syndromes':e.area||quizAreas[c.system]||c.system;
    const fields=e.show?e.show.map(a=>{
      const [id,lesion]=a.split(':'),st=c.stops.find(st=>st.id===id);
      return {...finding(id),lesion:lesion||nameOf(cases.find(d=>!d.members&&d!==c&&d.stops.includes(st))?.id)}
    }):e.ask.map(finding);
    ask({
      id:c.id+(i?'-'+(i+1):''),kind:'pathology',names:list,c,name,accept,near,wrong,core:!!e.core,area,
      prompt:e.show?'What is the syndrome?':'What is the diagnosis?',every:!!e.show,
      history:e.history,sex:c.sex??historySex(e.history),stains:e.stains,fields,
      gives:e.show?fields.map(f=>f.lesion):[],
      // With several entries the other findings may belong to another lesion.
      clue:e.clue,tells:e.tells,site:e.site,more:entries(c).length>1?[]:c.stops
    });
    for(const f of e.click||[]){
      const st=finding(f.at),[x,y]=f.xy||[st.x,st.y];
      askToFind(f,{id:f.id||'find-'+c.id+'-'+fold(f.find).replace(/ /g,'-'),kind:'pathology',c,area,clue:f.clue,sex:c.sex,
        gives:entries(c).map(e=>e.answer||c.name),fields:[{...st,x,y,w:f.w||st.w,h:f.w?0:st.h,view:f.view}]})
    }
  });
  const none=noLesion;
  if(data.biopsies?.length)learn('pathology',none,'normal benign negative missed nondiagnostic not diagnostic inadequate insufficient unremarkable representative sampling error');
  for(const e of data.biopsies||[]){
    const c=byId.get(e.case),i=(e.of||1)-1,base=questions.find(q=>q.id===c.id+(i?'-'+(i+1):'')),{accept,near,wrong}=base;
    const answers=e.missed?{name:none,accept:[none],near:[],wrong:[base.name,...wrong]}:
      e.answer?{name:e.answer,accept:[e.answer],near:(e.near||[]).map(nameOf),wrong:[none,...e.wrong.map(nameOf)]}:{accept,near,wrong:[none,...wrong]};
    for(const n of [...answers.accept,...answers.near,...answers.wrong])learn('pathology',n);
    ask({
      ...base,id:'biopsy-'+(e.id||c.id),format:'biopsy',...answers,
      core:!!e.core,sex:e.sex??c.sex??historySex(e.history),history:e.history,site:e.site,clue:e.clue,more:[],missed:!!e.missed,
      fields:[{id:'biopsy-'+(e.id||c.id),biopsy:e.biopsy,pl:e.pl|0,stain:e.stain||'',t:'',s:e.s||''}]
    })
  }
  const places=new Map(landmarks.flat().map(row=>[row[1]+'/'+row[0],row])),clues=new Map();
  const slug=name=>fold(name).replace(/ /g,'-');
  // A place on the slide: a field of its own, a tour stop or a landmark.
  function place(at){
    if(Array.isArray(at)){const [x,y,w,pl,sex,tissue,stain]=at;return {x,y,w,pl,sex:sex<0?undefined:sex,tissue,stain}}
    const st=tour.get(at);
    if(st)return {...st,stop:st};
    const [title,region,x,y,w,pl,sex,tissue,aliases]=places.get(at)||[];
    return {title,region,x,y,w,pl,sex:sex<0?undefined:sex,tissue,aliases}
  }
  for(const g of data.structures)for(const e of g.items){
    const accept=[e.name,...(e.accept||[])],near=[...(e.near||[]),...(g.near||[])].filter(n=>!accept.includes(n));
    const wrong=[...g.items.map(o=>o.name),...(g.wrong||[])].filter(n=>!accept.includes(n)&&!near.includes(n));
    let around='';
    const fields=(Array.isArray(e.at)?e.at:[e.at]).map(at=>{
      const f=place(at);
      if(f.stop)f.tissue=e.tissue;
      around+=' '+(f.aliases||'');
      return f
    });
    learn('histology',e.name,e.words,[],around);
    for(const n of [...accept,...wrong,...near])learn('histology',n);
    clues.set(g.area+'/'+e.name,e.clue);
    ask({
      id:e.id||'structure-'+slug(e.name)+'-'+slug(g.area),kind:'histology',c:null,
      name:e.name,accept,near,wrong,core:!!e.core,area:g.area,
      prompt:g.ask||'What is at the ring?',ring:!!g.ring,fields,clue:e.clue
    })
  }
  for(const g of data.clicks)for(const e of g.items){
    const f=place(e.at);
    askToFind(e,{id:e.id||'find-'+slug(clickName(e.find))+'-'+slug(g.area),kind:'histology',c:null,area:g.area,
      clue:e.clue||clues.get(g.area+'/'+(e.name||clickName(e.find))),fields:[{...f,w:e.w||f.w,h:0,view:e.view}]})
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
// On a biopsy, one of them is always that it holds no lesion. Otherwise seeing that choice would give it away.
const noLesion='No lesion in this sample';
const answerChoices=(q,rnd)=>{
  const wrong=shuffled(q.wrong,rnd),always=q.fields[0].biopsy&&q.names==='pathology'&&q.name!==noLesion?[noLesion]:[];
  return shuffled([q.name,...always,...wrong.filter(n=>!always.includes(n))].slice(0,4),rnd)
};

// A medical student gets the core topics. No area chosen means all of them.
const pickable=(questions,{level,kinds,formats,areas})=>questions.filter(q=>
  (level!=='student'||q.core)&&kinds.has(q.kind)&&formats.has(q.format)&&(!areas.size||areas.has(q.area)));
// A round has as many questions of each kind as the pool allows and never the
// same answer twice. About a third of them ask to find something, and about one in
// six about a diagnosis does so on a biopsy. Questions that
// have been asked least often come first.
function drawRound(pool,asked,size,rnd){
  const rows=shuffled(pool,rnd).sort((a,b)=>(asked.get(a.id)||0)-(asked.get(b.id)||0));
  const kinds=[...new Set(rows.map(q=>q.kind))],round=[],answers=new Set(),given=new Set();
  const fits=q=>!q.accept.some(n=>answers.has(n)||given.has(n))&&!q.gives.some(n=>answers.has(n));
  function take(kind,format){
    const q=rows.find(q=>(!kind||q.kind===kind)&&(!format||q.format===format)&&fits(q));
    if(q){round.push(q);q.accept.forEach(n=>answers.add(n));q.gives.forEach(n=>given.add(n))}
    return !!q
  }
  while(round.length<size){
    const kind=kinds[round.length%kinds.length],turn=Math.floor(round.length/kinds.length);
    if(!(take(kind,turn%6===3?'biopsy':turn%3===1?'find':'name')||take(kind,'name')||take(kind)||take()))break
  }
  return shuffled(round,rnd)
}
// In a small pool the order of the draw can use up answers that other questions need.
// Draw again a few times if the round comes out short, and keep the longest.
function quizRound(pool,asked,size,rnd){
  let best=[];
  for(let n=0;n<8&&best.length<Math.min(size,pool.length);n++){
    const round=drawRound(pool,asked,size,rnd);
    if(round.length>best.length)best=round
  }
  return best
}

// Suggestions while typing. An exact name or abbreviation comes first, then
// names that begin with the words, contain them or are known by them. The first
// one is sure if it alone fits, has that very name or alone has that abbreviation.
// The abbreviation of a case with several answers may stand for any of them.
function suggestNames(names,text,fold){
  const typed=fold(text),terms=typed.split(' ').filter(Boolean),hits=[];
  if(typed.length<2)return {list:[],sure:false};
  // MEN 2B is also written MEN2B.
  const same=label=>label.replace(/ /g,'')===typed.replace(/ /g,'');
  for(const [name,{labels,words,around}] of names){
    const own=' '+fold(name),other=' '+[...labels,fold(words)].join(' ')+' ',all=own+other+fold(around);
    if(!labels.some(same)&&!terms.every(t=>all.includes(' '+t)))continue;
    const rank=own===' '+typed||labels.some(same)?0:own.startsWith(' '+typed)?1:terms.every(t=>own.includes(' '+t))?2:
      other.includes(' '+typed+' ')?3:terms.every(t=>other.includes(' '+t))?4:5;
    hits.push([rank,name])
  }
  hits.sort((a,b)=>a[0]-b[0]||(a[1]<b[1]?-1:1));
  const [first,second]=hits;
  return {list:hits.map(h=>h[1]),sure:!!first&&(!second||fold(first[1])===typed||!first[0]&&second[0]>0&&!names.get(first[1]).several)}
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
  if(q.format==='find')return [{text:q.clue},{closer:true}];
  if(q.every)return q.fields.map(()=>({lesion:true}));
  if(!q.c)return q.clue?[{text:q.clue}]:[];
  const tells=hintFilter(q,cases,fold),hints=[];
  for(const st of [opening,...q.fields,...q.more].filter((st,i,a)=>a.findIndex(o=>o.id===st.id)===i)){
    const own=q.clue&&st.id===q.fields[0].id,text=own?q.clue:hintText(st.s,tells);
    if(text)hints.push({st,title:own||tells(st.t)?'':st.t,text});
    if(hints.length===3)break
  }
  return hints
}

// The stains to offer before the answer. Leave out one that names the answer, such as
// H. pylori. When related cases share the panel, as with TFE3, its name says nothing.
function quizStains(q,cases,stains,fold){
  if(!q.c?.stains||q.format==='find')return [];
  if(q.stains)return q.stains;
  const {c}=q,tells=hintFilter(q,cases,fold);
  const shared=id=>cases.some(d=>d!==c&&d.stains?.includes(id)&&(c.compareGroup&&d.compareGroup===c.compareGroup||c.compareWith===d.id||d.compareWith===c.id));
  return c.stains.filter(id=>shared(id)||!tells(stains.get(id).name))
}

// A click counts when one of these points is on an accepted label: the click itself
// and two rings around it, out to a radius r in um.
function aimPoints(x,y,r){
  const at=[x,y];
  for(const [n,k] of [[8,.5],[12,1]])for(let i=0;i<n;i++)at.push(x+r*k*Math.cos(2*Math.PI*i/n),y+r*k*Math.sin(2*Math.PI*i/n));
  return at
}
// The labels are read at half a micrometer per pixel, or finely enough for a field under the electron microscope.
const aimScale=f=>f.stain==='em'?f.w/900:.5;
const aimed=(samples,parts)=>samples.some(([organ,part])=>parts.includes(part)||parts.includes(organ));
