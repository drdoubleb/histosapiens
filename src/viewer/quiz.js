// ---------- quiz ----------
// Shows a field with every name put away and asks what it is. questions.js
// supplies the questions. This part holds the panel and the steps of a round:
//   setup   choose the level, the kinds of question and the areas
//   ask     a question is open
//   case    the answer to a diagnosis, above the panel of that case
//   place   the answer to a normal structure
//   done    the score, with each question to look at again
const quiz=(()=>{
  const box=$('quiz'),ring=$('quizRing'),input=$('quizInput'),names=$('quizNames');
  const menuTitle=$('hide').title,roundSize=10,kinds={histology:'Histology',pathology:'Pathology'};
  let state='',level='student',chosen=new Set(Object.keys(kinds)),areas=new Set();
  let bank=null,round=[],at=0,item=null,field=null,placed=null,options=[],picked=-1,reviewing=false;
  // Questions already asked during this visit wait until the others have had a turn.
  const asked=new Map();
  let came=[0,0];           // the anatomy and section on view before the round
  const questions=()=>(bank??=questionBank(cases,STOPS,landmarks,quizData,fold)).questions;
  const text=(id,value)=>{$(id).textContent=value};
  function make(tag,parent,content='',fields={}){
    const el=Object.assign(document.createElement(tag),fields);
    el.textContent=content;parent.append(el);return el
  }
  function setState(next){
    state=next;asking=next==='ask';
    if(next)document.body.dataset.quiz=next;else delete document.body.dataset.quiz;
    box.hidden=!next;
    $('quizTab').setAttribute('aria-pressed',String(!!next));
    if(next)for(const id of ['tours','pathways'])$(id).setAttribute('aria-pressed','false');
    text('hide',next==='ask'?'Question':next?'Quiz':'Menu');
    $('hide').title=next?'Show the quiz (H)':menuTitle;
    if(!asking)quizBounds=null;
    if(next!=='ask'&&next!=='place')ring.hidden=true;
    dirty=true
  }

  // ---- setup ----
  const count=(group,area)=>pickable(questions(),{level,kinds:group?new Set([group]):chosen,areas:area?new Set([area]):areas}).length;
  function showSetup(){
    setState('');selectRoute(false);setState('setup');
    for(const b of $('quizLevel').children)b.setAttribute('aria-pressed',String(b.dataset.level===level));
    text('quizLevelNote',level==='student'?'Core topics, each with four choices.':'All topics. Type the answer, or ask for choices.');
    for(const b of $('quizKind').children){
      const kind=b.dataset.kind;
      b.textContent=kinds[kind]+' ';make('small',b,count(kind));
      b.setAttribute('aria-pressed',String(chosen.has(kind)))
    }
    const list=$('quizAreas');list.replaceChildren();
    const all=make('button',list,'All');all.dataset.area='';all.setAttribute('aria-pressed',String(!areas.size));
    for(const area of [...new Set(questions().map(q=>q.area))].sort()){
      const n=count('',area),b=make('button',list,area+' ');
      make('small',b,n);b.dataset.area=area;b.disabled=!n;
      b.setAttribute('aria-pressed',String(areas.has(area)&&!!n))
    }
    const n=count();
    $('quizStart').disabled=!n;
    text('quizStart',n?'Start '+Math.min(n,roundSize)+(n===1?' question':' questions'):'Choose another area');
    scheduleLink()
  }
  $('quizTab').onclick=()=>{if(state!=='setup')showSetup()};
  box.addEventListener('click',e=>{
    const b=e.target.closest('#quizSetup button');if(!b)return;
    const {level:to,kind,area}=b.dataset;
    if(to)level=to;
    else if(kind){
      if(chosen.has(kind)&&chosen.size>1)chosen.delete(kind);
      else if(chosen.has(kind))chosen=new Set(Object.keys(kinds).filter(k=>k!==kind));
      else chosen.add(kind)
    }else if(area==='')areas.clear();
    else if(area){if(!areas.delete(area))areas.add(area)}
    else return start(quizRound(pickable(questions(),{level,kinds:chosen,areas}),asked,roundSize));
    const key=to?'level':kind?'kind':'area',value=b.dataset[key];
    showSetup();
    box.querySelector('['+'data-'+key+'="'+value+'"]').focus({preventScroll:true})
  });

  // ---- questions ----
  function start(list){
    came=[sex,plane];
    round=list.map(q=>{
      const opening=shuffled(q.fields)[0];
      // Tour stops with a structure to find are located by a worker. Ask early.
      for(const f of q.fields)if(f.stop?.find)locate(f.stop);
      const hints=questionHints(q,opening,cases,fold);
      if(!q.c)hints.push({where:true},{wider:true});
      if(level==='resident')hints.push({choices:true});
      return {q,opening,hints,site:q.site,used:0,choices:answerChoices(q),offered:level==='student',normal:false,given:null,right:false,answered:false}
    });
    pose(0)
  }
  function pose(i){
    at=i;item=round[i];
    const {q}=item;
    asked.set(q.id,(asked.get(q.id)||0)+1);
    hideTitle();clearInspection();closeQuickChoices();if(!finder.hidden)clearSearch();
    stopFlight();
    // Nothing to step through until the answer opens the case.
    tour=[];cur=-1;caseView=null;browsing=true;nextUp=null;ol.replaceChildren();
    setState('ask');updateLink();
    document.body.classList.remove('bare');
    text('quizCount','Question '+(at+1)+' of '+round.length);
    text('quizPrompt',q.prompt);
    text('quizSite','');
    text('quizNote','');
    $('quizHints').replaceChildren();
    input.value='';suggest();
    $('quizNormal').hidden=!q.c;
    showAnswers();showTools();
    box.scrollTop=0;
    place(item.opening);
    if(q.c&&!item.site)nameSite();
    // On a phone the keyboard would cover the tissue.
    if(!item.offered&&!small())input.focus({preventScroll:true});
    else $('quizPrompt').focus({preventScroll:true})
  }
  function nameSite(){
    const waiting=item,{q,opening:f}=item;
    ask({x:f.x*1000,y:f.y*1000,px:f.w/900,sex:f.sex??q.c.sex??sex,plane:f.pl|0,path:q.c.id,stain:''}).then(r=>{
      waiting.site=siteName(r.organ);if(item===waiting&&asking)showSite()
    })
  }
  function showSite(){
    const {q,site='Finding the site…'}=item,stain=field.stain&&!item.normal?eng.stains.get(field.stain):null;
    const method=!stain?'':hintFilter(q,cases,fold)(stain.name)?'Special stain':stain.name;
    text('quizSite',site+(method&&' · '+method))
  }
  // Fit the field into the part of the window that the panel leaves free.
  function frame(f){
    const r=$('side').getBoundingClientRect(),low=$('where').getBoundingClientRect().top;
    const left=bare()||small()?0:r.right,top=bare()||!small()?0:r.bottom;
    const s=Math.max(SMIN,stopScale(f),(f.h||0)/(low-top)),{x,y}=point(f);
    return {x:x-((left+W)/2-W/2)*s,y:y-((top+low)/2-H/2)*s,s,fit:false}
  }
  // Jump to a new question. A flight would show which part of the body it is.
  // From there, a hint or the way back can take a short flight.
  function place(f,fly=false){
    field=f;
    const {q}=item,st=f.stop;
    if(st?.find&&st.fx===undefined){
      $('switching').textContent='Loading…';$('switching').hidden=false;
      const waiting=item;
      locate(st).then(()=>{if(item===waiting&&field===f&&asking)place(f)});return
    }
    const sx=f.sex??q.c?.sex??sex,pl=f.pl|0,near=fly&&sx===sex&&pl===plane;
    stopFlight();quizBounds=null;
    if(!near){
      restoringLink=true;setMode(sx,pl);restoringLink=false;
      if(!warmed.has(plane)){warmed.add(plane);setTimeout(locateAll,2500,plane)}
    }
    showTissue();
    const v=frame(f);
    placed=v;
    if(near){flyTo(v.x,v.y,v.s);shortFlight()}
    else{Object.assign(view,v);setPins();wanted=[]}
    const {x,y}=point(f);
    if(!q.c){
      const reach=v.s*Math.min(W,H)*(item.wide?4:1.5);
      quizBounds={x,y,r:reach,s:v.s*(q.ring?4:2)*(item.wide?3:1)}
    }
    if(q.c)showSite();
    ring.hidden=!q.ring;ring.x=x/1000;ring.y=y/1000;
    dirty=true
  }
  // Whether the reader has left the field where it was put.
  const unmoved=()=>placed&&Math.hypot(view.x-placed.x,view.y-placed.y)<view.s&&Math.abs(view.s/placed.s-1)<.001;
  const point=f=>({x:(f.stop?.fx??f.x)*1000,y:(f.stop?.fy??f.y)*1000});
  function showTissue(){
    const {q,normal}=item,c=q.c;
    if(!c)return setTissue('','','');
    setTissue(normal?'':c.id,normal?normalPath(c):c.id,field.stain||'')
  }

  // ---- answers ----
  function showAnswers(){
    $('quizTyped').hidden=item.offered;
    const list=$('quizChoices');list.hidden=!item.offered;list.replaceChildren();
    if(item.offered)item.choices.forEach((name,i)=>{
      make('button',list,name,{onclick:()=>answer(name)}).dataset.key=i+1
    })
  }
  function suggest(){
    options=input.value.trim()?suggestNames(bank.names[item.q.kind],input.value,fold).slice(0,40):[];
    picked=-1;names.replaceChildren();
    options.forEach((name,i)=>{
      const el=make('div',names,name,{id:'quizName'+i,onclick:()=>answer(name)});
      el.setAttribute('role','option');el.setAttribute('aria-selected','false')
    });
    // Enter takes the marked name. Mark the first one only when it is a clear match.
    if(options.length===1||options.length&&fold(options[0])===fold(input.value))pick(0);
    names.hidden=!options.length;names.scrollTop=0;
    input.setAttribute('aria-expanded',String(!!options.length));
    text('quizNote',input.value.trim().length>1&&!options.length?'No answer by that name. Try another word.':'')
  }
  function pick(i){
    names.children[picked]?.setAttribute('aria-selected','false');
    picked=i;const el=names.children[i];
    if(el){el.setAttribute('aria-selected','true');input.setAttribute('aria-activedescendant',el.id);el.scrollIntoView({block:'nearest'})}
    else input.removeAttribute('aria-activedescendant')
  }
  input.addEventListener('input',suggest);
  input.addEventListener('keydown',e=>{
    if(e.isComposing)return;
    const n=options.length;
    if(e.key==='Enter'){e.preventDefault();if(picked>=0)answer(options[picked]);else if(n)pick(0)}
    else if(n&&(e.key==='ArrowDown'||e.key==='ArrowUp')){
      e.preventDefault();pick(picked<0?(e.key==='ArrowDown'?0:n-1):(picked+(e.key==='ArrowDown'?1:-1)+n)%n)}
    else if(e.key==='Escape'){e.preventDefault();input.value='';suggest()}
  });
  function answer(name){
    const {q}=item;
    if(name&&q.near.includes(name)){
      text('quizNote',name+' is close. Look for an answer that fits better.');
      input.select();names.hidden=true;return
    }
    item.given=name;item.right=q.accept.includes(name);item.answered=true;
    tell()
  }
  // Open what was asked. For a diagnosis that is the ordinary case at the same
  // finding, so the reader can compare, change the stain and read on.
  function tell(){
    const {q,used,given,right}=item;
    if(dest)Object.assign(view,dest);   // on the way to the field of a hint
    const still=unmoved();
    setState(q.c?'case':'place');
    text('quizVerdict',right?used?'Correct, with '+(used===1?'a hint':used+' hints'):'Correct':given?'Not this time':'The answer');
    $('quizVerdict').dataset.right=given?Number(right):'';
    text('quizName',q.name);
    text('quizGiven',given&&!right?'You answered '+given+'.':'');
    text('quizWhy',q.c?field.s:q.clue);
    // A wrong answer can be seen in the same field if that case has a finding there.
    const other=given&&!right&&!bySite(q.c)&&comparisonGroups.get(q.c)?.find(c=>c!==q.c&&bank.nameOf(c.id)===given&&
      c.stops.some(st=>st.x===field.x&&st.y===field.y&&(st.pl|0)===(field.pl|0)));
    $('quizOther').hidden=!other;
    if(other){text('quizOther','Show '+(other.compareLabel||other.short)+' here');$('quizOther').onclick=()=>compare(true,other)}
    text('quizNext',reviewing||round.every(r=>r.answered)?'See results':'Next question');
    selectRoute(false,q.c);
    if(q.c){
      cur=Math.max(0,tour.findIndex(st=>st.id===field.id));
      setSlideCase(q.c.id,field.stain||'');markStop();
      if(still)rememberStop();
      atStop=true
    }else if(q.ring){const p=point(field);spot=[p.x,p.y]}
    box.scrollTop=$('side').scrollTop=0;
    buildMini();where(true);scheduleLink();
    $('quizNext').focus({preventScroll:true})
  }
  $('quizNext').onclick=()=>{
    const next=reviewing?-1:round.findIndex(r=>!r.answered);
    if(next<0)finish();else pose(next)
  };
  $('quizGiveUp').onclick=()=>answer(null);
  $('quizBack').onclick=()=>{item.normal=false;place(item.opening,true);showTools()};
  $('quizNormal').onclick=()=>{
    item.normal=!item.normal;
    $('quizNormal').setAttribute('aria-pressed',String(item.normal));
    showTissue();showSite()
  };

  // ---- hints ----
  function showTools(){
    const next=item.hints[item.used],b=$('quizHint');
    b.disabled=!next;b.textContent=next?.choices?'Show choices':item.used?'Another hint':'Hint';
    $('quizNormal').setAttribute('aria-pressed',String(item.normal))
  }
  $('quizHint').onclick=()=>{
    const hint=item.hints[item.used++],list=$('quizHints'),{q}=item,still=!flight&&unmoved();
    const add=(title,note)=>{
      const li=make('li',list);
      if(title)make('b',li,title);
      li.append((title?' ':'')+note);return li
    };
    if(hint.choices){item.offered=true;showAnswers()}
    else if(hint.where){
      // The region of a landmark, unless it is the answer.
      const site=field.region?.split(' · ')[0],tells=hintFilter(q,cases,fold);
      if(site&&!tells(site)&&!q.near.includes(site))add('Site:',site);else add('Area:',q.area)
    }else if(hint.wider){
      item.wide=true;add('Wider view.','Look at what surrounds it.');
      const {x,y}=point(field),v=frame(field),k=q.ring?3:2;
      quizBounds={x,y,r:v.s*Math.min(W,H)*4,s:v.s*(q.ring?12:6)};
      flyTo(x+(v.x-x)*k,y+(v.y-y)*k,v.s*k);shortFlight()
    }else{
      const other=hint.st&&hint.st.id!==item.opening.id;
      const title=hint.title||(other?'Another field':''),li=add(title&&title+'.',hint.text);
      if(other){
        make('button',li,'Show this field',{onclick:()=>place(hint.st,true)});
        place(hint.st,true)
      }
    }
    showTools();
    list.lastElementChild?.scrollIntoView({block:'nearest'});
    // The card grows downward on a phone. Keep the field in what is left.
    if(small()&&still&&!flight&&field===item.opening)place(field)
  };

  // ---- results ----
  function finish(){
    const done=round.filter(r=>r.answered);
    if(!done.length)return showSetup();
    round=done;reviewing=false;item=null;
    setState('');selectRoute(false);setState('done');
    stopFlight();setMode(...came);home();
    document.body.classList.remove('bare');
    const right=done.filter(r=>r.right),helped=right.filter(r=>r.used).length,missed=done.length-right.length;
    text('quizScore',right.length+' of '+done.length+' correct');
    text('quizScoreNote',(helped?helped+' with hints. ':'')+'Choose a question to look at it again.');
    const list=$('quizReview');list.replaceChildren();
    done.forEach((r,i)=>{
      const b=make('button',make('li',list),'',{onclick:()=>review(i)});
      b.dataset.right=Number(r.right);
      const mark=make('i',b,r.right?'✓':'✕');mark.setAttribute('role','img');mark.setAttribute('aria-label',r.right?'Correct':'Missed');
      make('span',b,r.q.name);
      make('small',b,[r.q.area,!r.right&&r.given?'you answered '+r.given:'',r.right&&r.used?'with hints':''].filter(Boolean).join(' · '))
    });
    $('quizRetry').hidden=!missed;
    text('quizRetry',missed===1?'Retry the missed one':'Retry the '+missed+' missed');
    box.scrollTop=0;
    $('quizScore').focus({preventScroll:true})
  }
  function review(i){
    at=i;item=round[i];reviewing=true;item.normal=false;
    setState('ask');place(item.opening);tell()
  }
  $('quizRetry').onclick=()=>start(shuffled(round.filter(r=>!r.right).map(r=>r.q)));
  $('quizAgain').onclick=showSetup;
  for(const b of box.querySelectorAll('.end'))b.onclick=finish;

  return {
    // Follow the point in question while the slide moves under it.
    draw(X,Y){if(!ring.hidden)ring.style.transform='translate('+X(ring.x)/dpr+'px,'+Y(ring.y)/dpr+'px)'},
    // Choosing a tour or a case ends the quiz, except while its answer is on view.
    leave(){if(state==='setup'||state==='ask'||state==='done')setState('')},
    fragment(){
      if(!state||state==='case'||state==='place')return '';
      const p=new URLSearchParams({quiz:level});
      if(chosen.size===1)p.set('include',[...chosen][0]);
      for(const area of areas)p.append('area',routeKey(area));
      return '#'+p
    },
    restore(p){
      level=p.get('quiz')==='resident'?'resident':'student';
      const kind=p.get('include'),wanted=p.getAll('area');
      chosen=new Set(kinds[kind]?[kind]:Object.keys(kinds));
      areas=new Set(questions().map(q=>q.area).filter(a=>wanted.includes(routeKey(a))));
      showSetup();
      document.body.classList.remove('bare');
      // For whoever writes the questions: #quiz=resident&question=ptc opens that one.
      const named=questions().filter(q=>p.getAll('question').includes(q.id));
      if(named.length)start(named)
    },
    // While a question is open, 1 to 4 choose. The keys that zoom still work.
    // Those that lead elsewhere, or that name the tissue, wait for the answer.
    key(e){
      if(state==='place')return /^(?:Arrow(?:Left|Right)|Page(?:Up|Down)| )$/.test(e.key);
      if(state!=='ask')return false;
      const choice=item.offered&&!bare()&&item.choices[Number(e.key)-1];
      if(choice){e.preventDefault();answer(choice);return true}
      return !/^(?:[-+=_hf]|Escape)$/i.test(e.key)
    },
    now:()=>state&&{state,id:item?.q.id,name:item?.q.name,field:field?.id,round:round.length,at}
  }
})();
