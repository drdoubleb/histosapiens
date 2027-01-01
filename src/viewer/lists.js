// ---------- lists of one's own ----------
// What a reader's list can hold, what each entry can ask, and how it is written in a
// link. Nothing here touches the page. tools/tests/lists.js checks it for every finding
// and tour stop.
//
// An entry is a place and a question about it:
//   at     "lupus/wire-loops" is a finding, "t/glomerulus" a tour stop and "vhl" a
//          whole syndrome
//   view   in place of `at`, any field the reader saved: x and y in mm, width w in um,
//          pl, sex, path (the case on view), stain, and normal for the case's Normal.
//          For a biopsy, its samples as in a link. x, y and w are then on its own slide
//   title  the name of such a view, and middle, what the slide calls the tissue there
//   ask    "here" is the usual question about what this field shows, and "name:Gout"
//          the same with an answer that the reader chose. "q:tb" is a question of the
//          quiz, in its own field. Empty leaves the entry out of the quiz.
//
// In a link each finding, tour stop and question takes five letters. A digit or letter
// that these codes never use comes before anything longer:
//   0  the usual question at a place            O  ... with a chosen answer after it
//   1  a view, in a quiz the usual question     I  ... with a chosen answer after it
// A link names the instrument of a biopsy by its place in this list, so a new one goes to the end.
const biopsyTools=['core14','core16','core18','stereotactic','trephine','punch','shave','forceps','cup','cervical','excision'];
// The samples of a biopsy as text, each with its instrument and the two ends of the stroke in mm, as in core16_-120_640_-104_627. An asterisk stands
// between two samples. Reading gives null for anything that cannot be a biopsy.
function writeSamples(samples){return samples.map(q=>[q.tool,q.x0,q.y0,q.x1,q.y1].join('_')).join('*')}
function readSamples(text){
  const list=String(text||'').split('*').map(part=>{
    const [tool,...at]=part.split('_'),[x0,y0,x1,y1]=at.map(Number);
    return biopsyTools.includes(tool)&&at.length===4&&at.every(v=>/^-?\d+(?:\.\d+)?$/.test(v))&&x0>-400&&x1>-400&&x0<900&&x1<900&&y0>-60&&y1>-60&&y0<2500&&y1<2500&&Math.hypot(x1-x0,y1-y0)>=.1?
      {tool,x0,y0,x1,y1}:null
  });
  return list.length<=6&&list.every(Boolean)?list:null
}
function listTools(cases,stops,bank,stains,fold){
  const {questions,names}=bank,naming=questions.filter(q=>q.format==='name');
  const caseOf=new Map(cases.map(c=>[c.id,c])),stopOf=new Map(stops.map(st=>[st.id,st])),questionOf=new Map(questions.map(q=>[q.id,q]));
  const whole=c=>c?.type==='Syndromes'&&!!questionOf.get(c.id);
  // The lesion that a finding of a syndrome belongs to has a question of its own.
  const lesionOf=(c,st)=>c?.type!=='Syndromes'?c:cases.find(d=>!d.members&&d.stops.includes(st))||null;

  // Where an entry is: the case on view, the finding or stop, and the field to show.
  function placeOf(e){
    if(e.view){
      const {x,y,w,path,stain,normal,biopsy}=e.view,c=caseOf.get(path);
      if(path&&!c||biopsy&&!readSamples(biopsy)||stain&&!c?.stains?.includes(stain)||![x,y,w].every(Number.isFinite))return null;
      // Beside a case, its normal tissue counts as normal. A field for the electron microscope stays one.
      return {c:!normal&&c||null,field:{...e.view,id:'view',t:'',s:'',stain:normal&&stain!=='em'?'':stain||''}}
    }
    const [id,...rest]=e.at.split('/'),name=rest.join('/');
    if(!name)return whole(caseOf.get(id))?{c:caseOf.get(id),whole:true}:null;
    const c=id==='t'?null:caseOf.get(id),st=id==='t'?stopOf.get(name):c?.stops.find(st=>st.id===name);
    if(!st)return null;
    return {c:c||!st.normal&&caseOf.get(st.path)||null,st,field:{...st,finding:st.id,stain:st.stain||'',...c?{}:{stop:st}}}
  }
  // The stops of a tour. A syndrome brings one finding from each lesion.
  function stopsFor(e){
    const p=placeOf(e);if(!p)return [];
    const inCase=st=>({...st,path:p.c.id,t:st.t+' · '+p.c.short});
    if(p.whole)return questionOf.get(p.c.id).fields.map(f=>inCase(p.c.stops.find(st=>st.id===f.finding)));
    if(e.view)return [{...e.view,id:'view',t:plainTitle(e.title)||p.c?.short||'A view of normal tissue',s:p.c?.name||'',unnamed:!e.title}];
    return [p.c&&!p.st.path?inCase(p.st):{...p.st}]
  }
  function describe(e){
    const p=placeOf(e);if(!p)return null;
    if(p.whole)return {title:p.c.name,source:questionOf.get(p.c.id).fields.length+' lesions'};
    if(e.view)return {title:e.title||p.c?.name||'Normal tissue',source:(p.c?p.c.name:'Normal')+' · your own '+(e.view.biopsy?'biopsy':'view')};
    return {title:p.st.t,source:p.c?p.c.name:'Normal'}
  }

  // What an entry can ask. The first is the one that was checked for this very field.
  // "Name it" and "Find it" are the words of the quiz settings.
  // For a biopsy, the end of its first sample is the place to measure from.
  const spotOf=f=>f.biopsy?f.biopsy.split('*')[0].split('_').slice(3).map(Number):[f.x,f.y];
  const away=(q,p)=>{const [x,y]=spotOf(p.field);return Math.min(...q.fields.map(f=>(f.pl|0)===(p.field.pl|0)?Math.hypot(f.x-x,f.y-y)*1000:Infinity))};
  const nameIt=(ask,name)=>({ask,text:'Name it: '+name}),findIt=q=>({ask:'q:'+q.id,text:'Find it: '+q.find});
  function options(e){
    const p=placeOf(e);if(!p)return [];
    if(p.whole)return [nameIt('q:'+p.c.id,questionOf.get(p.c.id).name)];
    const lesion=lesionOf(p.c,p.st)||(e.view?p.c:null);
    if(p.c){
      const opens=q=>!!p.st&&q.fields.some(f=>f.finding===p.st.id);
      const named=naming.filter(q=>q.c&&(q.c===lesion||e.view&&q.c===p.c)&&!q.every).sort((a,b)=>opens(b)-opens(a)||away(a,p)-away(b,p));
      // Another lesion of the same case counts if it is in reach of this field.
      const asked=named.filter((q,i)=>!i||q.name!==named[0].name&&away(q,p)<Math.max(p.field.w*3,2000)).map((q,i)=>nameIt(i?'name:'+q.name:'here',q.name));
      const found=p.field.biopsy?[]:questions.filter(q=>q.format==='find'&&q.c===lesion&&(p.st?q.fields[0].finding===p.st.id:away(q,p)<p.field.w*.35)).map(findIt);
      return named.length&&(e.view||opens(named[0]))?[...asked,...found]:[...found,...asked]
    }
    if(p.field.biopsy)return [];
    // In normal tissue a question belongs to a stop, or to a place in the middle of the field.
    const own=naming.filter(q=>p.st&&q.fields.some(f=>f.stop?.id===p.st.id));
    // The page finds the exact spot of some stops itself, within a radius r in mm.
    const reach=p.field.w*.12+(p.st?.find?p.st.r*1000:0),alike=q=>own.some(o=>o.name===q.name);
    const close=questions.filter(q=>!q.c&&!own.includes(q)&&away(q,p)<reach&&(alike(q)||q.fields.some(f=>f.w<p.field.w*4&&f.w>p.field.w/4)))
      .sort((a,b)=>alike(b)-alike(a)||away(a,p)-away(b,p)).slice(0,6);
    return [...own.map((q,i)=>nameIt(i?'name:'+q.name:'here',q.name)),...close.map(q=>q.format==='find'?findIt(q):nameIt('q:'+q.id,q.name))]
  }
  // A view of normal tissue could mean many things. Leave it to the reader.
  const usual=e=>{const [first]=options(e),p=placeOf(e);return first&&!(e.view&&!p.c)?first.ask:''};
  // A small structure is asked about with a ring. Whoever makes the list should know where
  // it will be. Whether a field shows enough for its question is up to them.
  function ringNote(e){
    const q=questionFor(e);
    if(!q?.ring||e.ask.startsWith('q:')||!e.view&&e.ask==='here')return '';
    return 'A ring will mark the middle of this '+(e.view?'view'+(e.middle?', now '+e.middle:''):'field')+'.'
  }

  // Every name comes with the wrong answers of its question, or else with those it
  // stands beside in the questions that mention it.
  function wrongFor(name){
    const out=new Set(),about=list=>list.filter(q=>[...q.accept,...q.near,...q.wrong].includes(name)),found=about(naming);
    // That there is no lesion is an answer that only the questions on biopsies know.
    for(const q of found.length?found:about(questions.filter(q=>q.format==='biopsy')))if([...q.accept,...q.near,...q.wrong].includes(name))for(const n of [...q.accept,...q.wrong])if(n!==name)out.add(n);
    return [...out]
  }
  const listOf=name=>Object.keys(names).find(k=>names[k].has(name));
  // The question that an entry asks, or null. `code` is how a link names it.
  function questionFor(e){
    const ask=e.ask,p=ask&&placeOf(e);if(!p)return null;
    if(ask.startsWith('q:')){const q=questionOf.get(ask.slice(2));return q?{...q,code:shortCode(q.id)}:null}
    if(p.whole)return null;
    const usualOne=options(e).find(o=>o.ask==='here');
    const name=ask==='here'?usualOne?.text.slice(9):ask.slice(5),list=name&&listOf(name);
    if(!list)return null;
    const c=lesionOf(p.c,p.st)||p.c,base=naming.find(q=>q.name===name&&q.c===c&&(q.fields.some(f=>f.finding===p.st?.id)||ask!=='here'))||
      naming.find(q=>q.name===name&&q.c===c)||naming.find(q=>q.name===name),same=base&&base.c===c?base:null;
    const place=e.view?writeView(e.view):shortCode(e.at),chosen=ask==='here'?'':shortCode('name/'+name);
    const code=(e.view?chosen?'I':'1':chosen?'O':'0')+place+chosen,first=!!same&&!!p.st&&same.fields[0].finding===p.st.id;
    return {
      ...base,id:'own-'+code,code,format:'name',every:false,kind:list==='histology'?'histology':'pathology',names:list,c,name,
      accept:base?.accept||[name],near:base?.near||[],wrong:base?.wrong||wrongFor(name),gives:[],core:true,area:base?.area||(list==='histology'?'Histology':'Pathology'),
      prompt:base?.prompt||(list==='histology'?'What is this?':list==='syndrome'?'What is the syndrome?':'What is the diagnosis?'),ring:!!base?.ring,
      // The history and the hints of a case belong to its own diagnosis.
      history:same?.history,sex:same?same.sex:c?.sex,stains:same?.stains,tells:same?.tells,site:same?.site,
      more:c&&same&&same.more.length?c.stops:[],clue:c?first?same.clue:undefined:base?.clue,fields:[p.field]
    }
  }

  // A view as letters: its section and anatomy, x, y and width, then the case and stain if
  // it has them. Positions keep half a micrometer, and the width one part in 250. A view
  // under the electron microscope adds four letters that take its place to a nanometer
  // and let it be narrower.
  const bits=(value,n)=>Array.from({length:n},(_,i)=>Math.floor(value/2**(n-1-i))%2);
  const toLetters=b=>{let out='';for(let i=0;i<b.length;i+=5)out+=codeLetters[parseInt(b.slice(i,i+5).join(''),2)];return out};
  const clamp=(v,top)=>Math.max(0,Math.min(top-1,Math.round(v)));
  function writeView({x,y,w,pl=0,sex=0,path='',stain='',normal=false,biopsy=''}){
    const fine=stain==='em',k=fine?2**9:1,X=clamp((x+400)/800*2**21*k,2**21*k),Y=clamp((y+60)/2000*2**22*k,2**22*k);
    const wide=fine?clamp(Math.log2(w/.3)*100,2**13):clamp(Math.log2(w/5)*100,2**11);
    return toLetters([...bits(biopsy?3:pl|0,2),sex?1:0,path?1:0,stain?1:0,
      ...bits(Math.floor(X/k),21),...bits(Math.floor(Y/k),22),...bits(wide%2**11,11),normal?1:0])+
      (path?shortCode('case/'+path):'')+(stain?stainCode(stain):'')+(fine?toLetters([...bits(X%k,9),...bits(Y%k,9),...bits(Math.floor(wide/2**11),2)]):'')+(biopsy?writeTaken(pl,biopsy):'')
  }
  // A biopsy adds one letter for its section and number of samples, and fifteen for each: the instrument and the two ends
  // of the stroke to a hundredth of a millimeter, as they stand in `biopsy`.
  function writeTaken(pl,text){
    const samples=text.split('*').map(q=>q.split('_'));
    return toLetters([...bits(pl|0,2),...bits(samples.length-1,3)])+samples.map(([tool,...at])=>toLetters([...bits(biopsyTools.indexOf(tool),5),
      ...at.flatMap((v,i)=>i%2?bits(clamp((v*1+60)*100,2**18),18):bits(clamp((v*1+400)*100,2**17),17))])).join('')
  }
  function readTaken(text,from){
    const read=(i,n)=>[...text.slice(i,i+n)].flatMap(c=>bits(codeLetters.indexOf(c),5)),value=b=>b.reduce((v,d)=>v*2+d,0);
    const head=read(from,1),n=value(head.slice(2))+1,list=[];
    for(let i=0;i<n;i++){
      const d=read(from+1+i*15,15),tool=biopsyTools[value(d.slice(0,5))],v=(a,k,c)=>+(value(d.slice(a,a+k))/100-c).toFixed(2);
      list.push(tool&&d.length===75?[tool,v(5,17,400),v(22,18,60),v(40,17,400),v(57,18,60)].join('_'):'')
    }
    return {pl:value(head.slice(0,2)),text:list.join('*'),end:from+1+n*15}   // placeOf() refuses a text with a gap
  }
  const stainCode=id=>shortCode('stain/'+id).slice(0,3);
  // Read a view at `from`. The first letter says how long it is.
  function readView(text,from){
    const digits=[...text.slice(from,from+12)].flatMap(c=>bits(codeLetters.indexOf(c),5)),n=(a,k)=>digits.slice(a,a+k).reduce((v,b)=>v*2+b,0);
    let end=from+12;
    const view={x:+(n(5,21)/2**21*800-400).toFixed(4),y:+(n(26,22)/2**22*2000-60).toFixed(4),w:+(5*2**(n(48,11)/100)).toPrecision(4),pl:n(0,2),sex:digits[2]};
    if(digits[59])view.normal=true;
    if(digits[3]){const code=text.slice(end,end+=5);view.path=cases.find(c=>shortCode('case/'+c.id)===code)?.id}
    if(digits[4]){const code=text.slice(end,end+=3);view.stain=[...stains.keys()].find(id=>id&&stainCode(id)===code)}
    if(view.stain==='em'){
      const more=[...text.slice(end,end+=4)].flatMap(c=>bits(codeLetters.indexOf(c),5)),m=(a,k)=>more.slice(a,a+k).reduce((v,b)=>v*2+b,0);
      view.x=+((n(5,21)+m(0,9)/2**9)/2**21*800-400).toFixed(7);view.y=+((n(26,22)+m(9,9)/2**9)/2**22*2000-60).toFixed(7);
      view.w=+(.3*2**((n(48,11)+m(18,2)*2**11)/100)).toPrecision(4)
    }
    if(view.pl===3){const taken=readTaken(text,end);view.pl=taken.pl;view.biopsy=taken.text||'-';end=taken.end}
    const ok=end<=text.length&&view.pl<3&&(!digits[3]||view.path)&&(!digits[4]||view.stain)&&(!view.normal||view.path)&&placeOf({view});
    return {view:ok?view:null,end}
  }
  let atOf=null,nameOf=null;
  const places=()=>atOf??=new Map([...stops.map(st=>'t/'+st.id),...cases.flatMap(c=>[...whole(c)?[c.id]:[],...c.stops.map(st=>c.id+'/'+st.id)])].map(at=>[shortCode(at),at]));
  const nameFor=code=>(nameOf??=new Map(Object.values(names).flatMap(m=>[...m.keys()]).map(n=>[shortCode('name/'+n),n]))).get(code);

  const writeTour=list=>list.filter(placeOf).map(e=>e.view?'1'+writeView(e.view):shortCode(e.at)).join('');
  const writeQuiz=list=>list.map(questionFor).filter(Boolean).map(q=>q.code).join('');
  // Entries or questions that no longer exist are left out and counted.
  function readTour(text){
    const list=[];let gone=0;
    for(let i=0;i<text.length;){
      let e=null;
      if(text[i]==='1'){const r=readView(text,i+1);i=r.end;if(r.view)e={view:r.view}}
      else{const at=places().get(text.slice(i,i+5));i+=5;if(at)e={at}}
      if(e)list.push({...e,ask:usual(e)});else{list.push(null);gone++}
    }
    return {list,gone}
  }
  function readQuiz(text){
    const list=[],codes=new Map(questions.map(q=>[shortCode(q.id),q])),had=new Set();let gone=0;
    for(let i=0;i<text.length;){
      const kind=text[i];let q=null,e=null;
      if('01OI'.includes(kind)){
        if(kind==='1'||kind==='I'){const r=readView(text,i+1);i=r.end;if(r.view)e={view:r.view}}
        else{const at=places().get(text.slice(i+1,i+6));i+=6;if(at)e={at}}
        if(kind==='O'||kind==='I'){const name=nameFor(text.slice(i,i+5));i+=5;if(e&&name)e.ask='name:'+name;else e=null}else if(e)e.ask='here';
        if(e)q=questionFor(e)
      }else{q=codes.get(text.slice(i,i+5));if(q)q={...q,code:shortCode(q.id)};i+=5}
      if(!q)gone++;else if(!had.has(q.code)){had.add(q.code);list.push(q)}
    }
    return {list,gone}
  }
  return {placeOf,stopsFor,describe,options,usual,ringNote,questionFor,writeTour,writeQuiz,readTour,readQuiz}
}
// Stops write their titles into the page as they are. A title can come from a link, so
// it must not be able to hold a tag.
function plainTitle(text){return String(text||'').replace(/</g,'‹').replace(/>/g,'›').replace(/\s+/g,' ').trim().slice(0,80)}
