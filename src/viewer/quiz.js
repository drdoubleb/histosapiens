// ---------- quiz ----------
// Shows a field with every name put away and asks what it is, or asks the reader to
// click on something in it. questions.js supplies the questions. This part holds the
// panel and the steps of a round:
//   setup   choose the level, the kinds of question and the areas
//   ask     a question is open
//   case    the answer to a diagnosis, above the panel of that case
//   place   the answer to a normal structure
//   done    the score, with each question to look at again
// A text box that lists matching names while the reader types. Enter takes the marked
// one. The first is marked at once only when it is a clear match, such as the only
// name with that abbreviation.
function nameBox(input,list,{search,choose,say}){
  let options=[],marked=-1;
  function mark(i){
    list.children[marked]?.setAttribute('aria-selected','false');
    marked=i;const el=list.children[i];
    if(el){el.setAttribute('aria-selected','true');input.setAttribute('aria-activedescendant',el.id);el.scrollIntoView({block:'nearest'})}
    else input.removeAttribute('aria-activedescendant')
  }
  function suggest(){
    const {list:found,sure}=search(input.value);
    options=found.slice(0,40);
    mark(-1);list.replaceChildren(...options.map((name,i)=>{
      const el=document.createElement('div');
      el.id=list.id+i;el.textContent=name;el.onclick=()=>choose(name);
      el.setAttribute('role','option');el.setAttribute('aria-selected','false');return el
    }));
    if(sure)mark(0);
    list.hidden=!options.length;list.scrollTop=0;
    input.setAttribute('aria-expanded',String(!!options.length));
    say(input.value.trim().length>1&&!options.length)
  }
  input.addEventListener('input',suggest);
  input.addEventListener('keydown',e=>{
    if(e.isComposing)return;
    const n=options.length;
    if(e.key==='Enter'){e.preventDefault();if(marked>=0)choose(options[marked]);else if(n)mark(0)}
    else if(n&&(e.key==='ArrowDown'||e.key==='ArrowUp')){
      e.preventDefault();mark(marked<0?(e.key==='ArrowDown'?0:n-1):(marked+(e.key==='ArrowDown'?1:-1)+n)%n)}
    else if(e.key==='Escape'){e.preventDefault();input.value='';suggest()}
  });
  return {clear(){input.value='';suggest()}}
}

const quiz=(()=>{
  const box=$('quiz'),ring=$('quizRing'),mark=$('quizMark'),input=$('quizInput'),names=$('quizNames');
  const menuTitle=$('hide').title,kinds={histology:'Histology',pathology:'Pathology'};
  const formats={name:'Name it',find:'Find it',biopsy:'Biopsy'},touch=matchMedia('(hover:none)').matches,clicked=touch?'tapped':'clicked on';
  let state='',level='student',size=10,chosen=new Set(Object.keys(kinds)),types=new Set(Object.keys(formats)),areas=new Set();
  let bank=null,round=[],at=0,item=null,field=null,placed=null,reviewing=false;
  let ready=[];             // the round that Start plays
  let key='',many=0;        // short codes of the round, for its link, and its number of questions
  let clicking=0,told=-1;   // a click that waits for its judgment, and the finding on view with the answer
  // Questions already asked during this visit wait until the others have had a turn.
  const asked=new Map();
  let came=[0,0];           // the anatomy and section on view before the round
  const questions=()=>(bank??=questionBank(cases,STOPS,landmarks,{...quizData,biopsies:biopsyQuiz},fold)).questions;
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
    mark.hidden=true;clearTimeout(clicking);clicking=0;
    biopsies.refresh();dirty=true
  }

  // ---- sharing ----
  // Everyone who opens the link gets the same questions, fields and choices.
  const keyOf=list=>list.map(q=>q.code||shortCode(q.id)).join('');
  const roundLink=()=>'#'+new URLSearchParams({quiz:level,set:key});
  const share=title=>sharing.open((title?title+' · ':'')+many+(many===1?' question':' questions')+' for '+(level==='student'?'medical students':'residents'),
    roundLink(),'Everyone gets the same questions in the same order.');
  for(const b of box.querySelectorAll('.share'))b.onclick=()=>share();

  // ---- setup ----
  const count=only=>pickable(questions(),{level,kinds:chosen,formats:types,areas,...only}).length;
  // Two buttons that work together. The last one cannot be switched off, only exchanged.
  function flip(set,all,value){
    if(!set.delete(value))set.add(value);
    else if(!set.size)for(const other of Object.keys(all))if(other!==value)set.add(other)
  }
  function showSetup(){
    setState('');selectRoute(false);setState('setup');
    for(const b of $('quizLevel').children)b.setAttribute('aria-pressed',String(b.dataset.level===level));
    text('quizLevelNote',level==='student'?'Core topics. Pick each name from four choices.':'All topics. Type the name, or ask for choices.');
    for(const b of $('quizKind').children){
      const {kind}=b.dataset;
      b.textContent=kinds[kind]+' ';make('small',b,count({kinds:new Set([kind])}));
      b.setAttribute('aria-pressed',String(chosen.has(kind)))
    }
    for(const b of $('quizFormat').children){
      const {format}=b.dataset;
      b.textContent=formats[format]+' ';make('small',b,count({formats:new Set([format])}));
      b.setAttribute('aria-pressed',String(types.has(format)))
    }
    for(const b of $('quizSize').children)b.setAttribute('aria-pressed',String(Number(b.dataset.size)===size));
    const list=$('quizAreas');list.replaceChildren();
    const all=make('button',list,'All');all.dataset.area='';all.setAttribute('aria-pressed',String(!areas.size));
    for(const area of [...new Set(questions().map(q=>q.area))].sort()){
      const n=count({areas:new Set([area])}),b=make('button',list,area+' ');
      make('small',b,n);b.dataset.area=area;b.disabled=!n;
      b.setAttribute('aria-pressed',String(areas.has(area)&&!!n))
    }
    ready=quizRound(pickable(questions(),{level,kinds:chosen,formats:types,areas}),asked,size);
    key=keyOf(ready);many=ready.length;sharing.clear();
    const n=ready.length;
    $('quizStart').disabled=$('quizGo').lastElementChild.disabled=!n;
    text('quizStart',n?'Start '+n+(n===1?' question':' questions'):'Choose another '+(count({areas:new Set()})?'area':'type'));
    scheduleLink()
  }
  $('quizTab').onclick=()=>{if(state!=='setup')showSetup()};
  box.addEventListener('click',e=>{
    const b=e.target.closest('#quizSetup button:not(.share,#quizOwn)');if(!b)return;
    const {level:to,kind,format,size:n,area}=b.dataset;
    if(to)level=to;
    else if(kind)flip(chosen,kinds,kind);
    else if(format)flip(types,formats,format);
    else if(n)size=Number(n);
    else if(area==='')areas.clear();
    else if(area){if(!areas.delete(area))areas.add(area)}
    else return start(ready);
    const [name,value]=Object.entries(b.dataset)[0];
    showSetup();
    box.querySelector('[data-'+name+'="'+value+'"]').focus({preventScroll:true})
  });

  // ---- questions ----
  function start(list){
    came=[sex,section()];
    key=keyOf(list);many=list.length;sharing.match(roundLink());
    round=list.map((q,i)=>{
      // Draw lots in the same way on every device that opens this round.
      const rnd=seeded(key+i),find=q.format==='find',opening=q.every?q.fields[0]:shuffled(q.fields,rnd)[0];
      // Tour stops with a structure to find are located by a worker. Ask early.
      for(const f of q.fields)if(f.stop?.find)locate(f.stop);
      // What to click on lies off center, in another direction each time.
      const turn=2*Math.PI*rnd(),off=.4+.25*rnd();
      return {
        q,opening,home:opening,shift:find?[off*Math.cos(turn),off*Math.sin(turn)]:null,
        used:0,named:new Set(),sites:new Map(),
        choices:find?[]:answerChoices(q,rnd),offered:!find&&level==='student',tries:0,
        stain:'',looked:new Set(),
        normal:false,given:null,right:false,answered:false
      }
    });
    pose(0)
  }
  function helpWith({q,opening}){
    const hints=questionHints(q,opening,cases,fold),find=q.format==='find',resident=level==='resident';
    if(!q.c&&!find){hints.push({where:true});if(!resident)hints.push({wider:true})}
    if(resident&&!find)hints.push({choices:true});
    return {hints,stains:quizStains(q,cases,eng.stains,fold)}
  }
  function pose(i){
    at=i;item=round[i];
    const {q}=item,find=q.format==='find';
    Object.assign(item,helpWith(item));
    asked.set(q.id,(asked.get(q.id)||0)+1);
    hideTitle();clearInspection();closeQuickChoices();if(!finder.hidden)clearSearch();
    stopFlight();
    // Nothing to step through until the answer opens the case.
    tour=[];cur=-1;caseView=null;browsing=true;nextUp=null;ol.replaceChildren();
    setState('ask');updateLink();
    document.body.classList.remove('bare');
    text('quizCount','Question '+(at+1)+' of '+round.length);
    text('quizPrompt',find?(touch?'Tap ':'Click on ')+q.find+'.':q.prompt);
    text('quizHistory',q.history||'');
    text('quizSite','');
    text('quizNote','');
    $('quizHints').replaceChildren();
    typing.clear();
    // On a biopsy, Normal would settle whether there is a lesion at all.
    $('quizNormal').hidden=!q.c||find||!!q.fields[0].biopsy;
    $('quizStains').hidden=true;$('quizLesions').hidden=!q.every;$('quizLesions').replaceChildren();
    showAnswers();showTools();
    box.scrollTop=0;
    place(item.opening);
    if(q.every)for(const f of q.fields)nameSite(item,f);
    // On a phone the keyboard would cover the tissue.
    if(!item.offered&&!find&&!small())input.focus({preventScroll:true});
    else $('quizPrompt').focus({preventScroll:true})
  }
  function nameSite(it,f){
    const {q,sites}=it;
    if(sites.has(f.id))return;
    sites.set(f.id,q.site||'');
    // For a biopsy, also how it was taken
    if(f.biopsy){
      const b=biopsyOf(f,f.sex??q.sex??sex),name=' · '+biopsyNames[b.samples[0].tool],[x,y]=toSection(b,(b.box[0]+b.box[2])/2,(b.box[1]+b.box[3])/2);
      if(q.site)sites.set(f.id,q.site+name);
      else ask({x:x*1000,y:y*1000,px:4,sex:b.sex,plane:b.pl,path:q.c?.id||'',stain:''}).then(r=>{sites.set(f.id,siteName(r.organ)+name);if(item===it&&asking)showSite()});
      return
    }
    if(!q.site)ask({x:f.x*1000,y:f.y*1000,px:f.w/900,sex:f.sex??q.sex??sex,plane:f.pl|0,path:q.c.id,stain:''}).then(r=>{
      sites.set(f.id,siteName(r.organ));if(item===it&&asking)showSite()
    })
  }
  // A stain whose name would be the answer goes by another one until then.
  const stainName=id=>!id?'H&E':item.stains.includes(id)||!hintFilter(item.q,cases,fold)(eng.stains.get(id).name)?eng.stains.get(id).name:'Special stain';
  function showSite(){
    const {q,sites,stain}=item,find=q.format==='find',list=$('quizLesions');
    // In a list of the reader's own, a case can ask for a normal structure. Its site would say too much.
    const quiet=q.every||!find&&q.names==='histology';
    if(q.c&&!find&&!quiet)nameSite(item,field);
    text('quizSite',[find?q.c?.name:quiet?'':sites.get(field.id)||'Finding the site…',stain&&stainName(stain)].filter(Boolean).join(' · '));
    // A syndrome shows several lesions. Each has a button with its site.
    if(q.every)q.fields.forEach((f,i)=>{
      const b=list.children[i]||make('button',list,'',{onclick:()=>place(f,true)});
      b.textContent=(i+1)+' · '+(sites.get(f.id)||'…');b.setAttribute('aria-pressed',String(f===field))
    })
  }
  // The stains of the case, and the one that this field came with.
  function offerStains(){
    const {q,stains,stain}=item,list=$('quizStains'),own=field.stain;
    const offer=q.c&&q.format!=='find'?['',...stains,...own&&!stains.includes(own)?[own]:[]]:[''];
    $('quizStain').hidden=offer.length<2;
    list.replaceChildren();
    for(const id of offer){
      const name=stainName(id),b=make('button',list,eng.stains.get(id).name===name&&eng.stains.get(id).label||name,{onclick:()=>{
        item.stain=id;
        if(id&&id!==item.opening.stain)item.looked.add(name);
        showTissue();showSite();
        for(const o of list.children)o.setAttribute('aria-pressed',String(o===b))
      }});
      b.setAttribute('aria-label',name);b.setAttribute('aria-pressed',String(id===stain))
    }
  }
  // The part of the window that the panel leaves free: its middle, from the middle of
  // the window, and half its width and height.
  function free(){
    const r=$('side').getBoundingClientRect(),low=$('where').getBoundingClientRect().top;
    const left=bare()||small()?0:r.right,top=bare()||!small()?0:r.bottom;
    return {x:left/2,y:(top+low-H)/2,w:(W-left)/2,h:(low-top)/2}
  }
  // Fit the field into that part. A section shown whole keeps its own middle.
  function frame(f){
    const part=free();
    if(f.biopsy&&!f.w)return stopFrame(f,part);
    const s=Math.max(finest(),stopScale(f),(f.h||0)/2/part.h),{x,y}=f.view?{x:f.view[0]*1000,y:f.view[1]*1000}:point(f);
    const [dx,dy]=!f.view&&item.shift||[0,0];
    return {x:x-(part.x+dx*part.w)*s,y:y-(part.y+dy*part.h)*s,s,fit:false}
  }
  // Jump to a new question. A flight would show which part of the body it is.
  // From there, a hint or the way back can take a short flight.
  function place(f,fly=false){
    const {q}=item,st=f.stop,find=q.format==='find';
    field=f;item.stain=f.stain||'';
    if(q.every)item.home=f;   // every lesion of a syndrome belongs to the question
    if(st?.find&&st.fx===undefined){
      $('switching').textContent='Loading…';$('switching').hidden=false;
      const waiting=item;
      locate(st).then(()=>{if(item===waiting&&field===f&&asking)place(f)});return
    }
    const sx=f.sex??q.sex??sex,near=fly&&sx===sex&&planeOf(f)===plane&&(!f.biopsy||f.biopsy===biopsy.text);
    stopFlight();quizBounds=null;
    if(!near){
      restoringLink=true;if(f.biopsy)openStop({...f,sex:sx});else{setMode(sx,f.pl|0);biopsies.drop()}restoringLink=false;
      if(!warmed.has(section())){warmed.add(section());setTimeout(locateAll,2500,section())}
    }
    // Leaving the electron microscope starts a flight back to the scale of light.
    showTissue();stopFlight();
    const v=frame(f);
    placed=v;
    if(near){flyTo(v.x,v.y,v.s);shortFlight()}
    else{Object.assign(view,v);setPins();wanted=[]}
    const {x,y}=point(f);
    if(find)quizBounds={x:v.x,y:v.y,r:v.s*Math.min(W,H)*1.5,s:v.s*4};
    else if(!q.c){
      const reach=v.s*Math.min(W,H)*(item.wide?4:1.5);
      quizBounds={x,y,r:reach,s:v.s*(q.ring?4:2)*(item.wide?3:1)}
    }
    // The labels that count are known, or are read off the spot itself.
    if(find)item.parts??=q.parts?Promise.resolve(q.parts):ask({x,y,px:aimScale(f),sex,plane,stain:labelStain}).then(r=>[r.part||r.organ]);
    if(q.c||item.stain)showSite();
    offerStains();
    ring.hidden=!q.ring;circle(ring,x,y);
    dirty=true
  }
  function circle(el,x,y){el.x=x/1000;el.y=y/1000}
  // Whether the reader has left the field where it was put.
  const unmoved=()=>placed&&Math.hypot(view.x-placed.x,view.y-placed.y)<view.s&&Math.abs(view.s/placed.s-1)<.001;
  const point=f=>f.biopsy&&!f.w?{x:(biopsy.box[0]+biopsy.box[2])*500,y:(biopsy.box[1]+biopsy.box[3])*500}:{x:(f.stop?.fx??f.x)*1000,y:(f.stop?.fy??f.y)*1000};
  function showTissue(){
    const {q,normal}=item,c=q.c;
    if(!c)return setTissue('','',item.stain);
    setTissue(normal?'':c.id,normal?normalPath(c):c.id,item.stain)
  }

  // ---- answers ----
  function showAnswers(){
    $('quizTyped').hidden=item.offered||item.q.format==='find';
    const list=$('quizChoices');list.hidden=!item.offered;list.replaceChildren();
    if(item.offered)item.choices.forEach((name,i)=>{
      make('button',list,name,{onclick:()=>answer(name)}).dataset.key=i+1
    })
  }
  const typing=nameBox(input,names,{
    search:text=>suggestNames(bank.names[item.q.names],text,fold),choose:name=>answer(name),
    say:none=>text('quizNote',none?'No answer by that name. Try another word.':'')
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
  // A click on the slide answers a question that asks to find something. Wait a
  // moment first. It may be the first half of a double-click, which only zooms.
  function click(X,Y){
    if(state!=='ask'||item.q.format!=='find')return;
    const [x,y]=slidePoint(X,Y),{x:vx,y:vy,s}=view;
    circle(mark,x,y);mark.hidden=false;dirty=true;
    clearTimeout(clicking);
    const id=clicking=setTimeout(async()=>{
      if(flight||view.x!==vx||view.y!==vy||view.s!==s){mark.hidden=true;return}
      // A fingertip is less exact than a mouse.
      const near=Math.max((touch?14:8)*s,item.q.reach);
      const [parts,{samples}]=await Promise.all([item.parts,ask({samples:aimPoints(x,y,near),px:aimScale(field),sex,plane,stain:labelStain})]);
      if(id!==clicking)return;
      if(bare())togglePanel();
      if(aimed(samples,parts)){item.hit=[x,y];return answer(item.q.name)}
      // Labels in a case begin with the disease, which the question has named already.
      const [organ,part]=samples[0],same=parts[0].split(' · ')[0]+' · ',full=part||organ;
      const label=full.startsWith(same)?full[same.length].toUpperCase()+full.slice(same.length+1):full;
      if(!organ||organ==='Glass')return text('quizNote','There is no tissue at that spot.');
      item.miss=[x,y];
      if(++item.tries<2)text('quizNote','You '+clicked+' “'+label+'.” Try once more.');
      else answer(label)
    },380)
  }
  // Open what was asked. For a diagnosis that is the ordinary case at the same
  // finding, so the reader can compare, change the stain and read on.
  function tell(){
    const {q,used,given,right,looked}=item,find=q.format==='find';
    if(dest)Object.assign(view,dest);   // on the way to the field of a hint
    const still=unmoved();
    setState(q.c?'case':'place');
    text('quizVerdict',right?'Correct'+(item.tries?' on the second try':'')+(used?', with '+(used===1?'a hint':used+' hints'):''):given?'Not this time':'The answer');
    $('quizVerdict').dataset.right=given?Number(right):'';
    text('quizName',q.name);
    text('quizGiven',[given&&!right&&(find?'You '+clicked+' “'+given+'.”':'You answered '+given+'.'),
      looked.size&&'Stains you looked at: '+[...looked].join(', ')+'.'].filter(Boolean).join(' '));
    text('quizWhy',!q.c?q.clue:q.every?q.c.summary:field.s);
    // The panel of the case says nothing about the biopsy.
    $('quizWhy').classList.toggle('told',q.format==='biopsy');
    // A wrong answer can be seen in the same field if that case has a finding there.
    const other=given&&!right&&!find&&!bySite(q.c)&&comparisonGroups.get(q.c)?.find(c=>c!==q.c&&bank.nameOf(c.id)===given&&
      c.stops.some(st=>st.x===field.x&&st.y===field.y&&(st.pl|0)===(field.pl|0)));
    $('quizOther').hidden=!other;
    if(other){text('quizOther','Show '+(other.compareLabel||other.short)+' here');$('quizOther').onclick=()=>compare(true,other)}
    text('quizNext',reviewing||round.every(r=>r.answered)?'See results':'Next question');
    // Normal tissue keeps its stain, for a structure seen with the electron microscope.
    restoringLink=!q.c;selectRoute(false,q.c);restoringLink=false;
    if(!q.c)setTissue('','',item.stain);
    if(q.c){
      // A field of the reader's own stands beside the findings of its case.
      const known=tour.findIndex(st=>st.id===field.id);
      cur=known;
      setSlideCase(q.c.id,item.stain);
      if(known>=0){markStop();atStop=true;if(still)rememberStop()}
    }
    told=cur;
    box.scrollTop=$('side').scrollTop=0;
    if(q.ring||find){
      // Ring what the reader found, or else the spot that was meant. Bring it into view.
      const {x,y}=point(field),p=right&&item.hit||[x,y],part=free();
      ring.hidden=false;circle(ring,...p);
      if(item.miss&&!right){mark.hidden=false;circle(mark,...item.miss)}
      const out=Math.abs((p[0]-view.x)/view.s-part.x)>part.w-30||Math.abs((p[1]-view.y)/view.s-part.y)>part.h-30;
      if(find&&out){flyTo(p[0]-part.x*view.s,p[1]-part.y*view.s,view.s,()=>{spot=p;where(true)});shortFlight()}
      else spot=p
    }
    buildMini();where(true);scheduleLink();
    $('quizNext').focus({preventScroll:true})
  }
  $('quizNext').onclick=()=>{
    const next=reviewing?-1:round.findIndex(r=>!r.answered);
    if(next<0)finish();else pose(next)
  };
  $('quizGiveUp').onclick=()=>answer(null);
  $('quizBack').onclick=()=>{item.normal=false;place(item.home,true);showTools()};
  $('quizStain').onclick=()=>{
    const list=$('quizStains');list.hidden=!list.hidden;showTools();
    if(!list.hidden)list.scrollIntoView({block:'nearest'})
  };
  $('quizNormal').onclick=()=>{
    item.normal=!item.normal;
    $('quizNormal').setAttribute('aria-pressed',String(item.normal));
    showTissue();showSite()
  };

  // ---- hints ----
  function showTools(){
    const next=item.hints[item.used],b=$('quizHint');
    b.disabled=!next;b.textContent=next?.choices?'Show choices':item.used?'Another hint':'Hint';
    $('quizNormal').setAttribute('aria-pressed',String(item.normal));
    $('quizStain').setAttribute('aria-expanded',String(!$('quizStains').hidden))
  }
  $('quizHint').onclick=()=>{
    const hint=item.hints[item.used++],list=$('quizHints'),{q}=item,still=!flight&&unmoved();
    const add=(title,note)=>{
      const li=make('li',list);
      if(title)make('b',li,title);
      li.append((title?' ':'')+note);return li
    };
    if(hint.choices){item.offered=true;showAnswers()}
    else if(hint.lesion){
      // Name the lesion on view, then the others.
      const f=[field,...q.fields].find(f=>!item.named.has(f));
      item.named.add(f);
      add((q.fields.indexOf(f)+1)+' ·',f.lesion);
      if(f!==field)place(f,true)
    }else if(hint.closer){
      // The spot moves toward the middle, but not into it.
      const part=free(),s=Math.max(finest(),placed.s/2.5),{x,y}=point(field);
      const from=(p,v,mid)=>p-(mid+.6*((p-v)/placed.s-mid))*s;
      add('Closer view.','It is somewhere in this part of the field.');
      flyTo(from(x,placed.x,part.x),from(y,placed.y,part.y),s);shortFlight()
    }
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
    if(small()&&still&&!flight&&field===item.home)place(field)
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
      const find=r.q.format==='find';
      make('span',b,(find?'Find: ':'')+r.q.name);
      make('small',b,[r.q.area,!r.right&&r.given&&'you '+(find?clicked:'answered')+' '+r.given,
        r.right&&r.used&&'with hints',r.right&&r.tries&&'on the second try',r.looked.size&&'with stains'].filter(Boolean).join(' · '))
    });
    $('quizRetry').hidden=!missed;
    text('quizRetry',missed===1?'Retry the missed one':'Retry the '+missed+' missed');
    box.scrollTop=0;
    $('quizScore').focus({preventScroll:true})
  }
  function review(i){
    at=i;item=round[i];reviewing=true;item.normal=false;
    setState('ask');place(item.home);tell()
  }
  $('quizRetry').onclick=()=>start(shuffled(round.filter(r=>!r.right).map(r=>r.q)));
  $('quizAgain').onclick=showSetup;
  for(const b of box.querySelectorAll('.end'))b.onclick=finish;

  return {
    // Follow the point in question while the slide moves under it. With an answer on
    // view, let go of it once the reader opens another finding.
    draw(X,Y){
      if(state==='case'&&cur!==told)ring.hidden=mark.hidden=true;
      for(const el of [ring,mark])if(!el.hidden)el.style.transform='translate('+X(el.x)/dpr+'px,'+Y(el.y)/dpr+'px)'
    },
    click,
    // For a list of the reader's own.
    bank(){questions();return bank},level:()=>level,
    play(list,to){level=to;document.body.classList.remove('bare');start(list)},
    share(list,to,title){level=to;key=keyOf(list);many=list.length;share(title)},
    // Choosing a tour or a case ends the quiz, except while its answer is on view.
    leave(){if(state==='setup'||state==='ask'||state==='done'){setState('');sharing.clear()}},
    fragment(){
      if(!state||state==='case'||state==='place')return '';
      if(state!=='setup')return roundLink();
      const p=new URLSearchParams({quiz:level});
      if(size!==10)p.set('count',size);
      if(chosen.size===1)p.set('include',[...chosen][0]);
      if(types.size<Object.keys(formats).length)for(const type of types)p.append('type',type);
      for(const area of areas)p.append('area',routeKey(area));
      return '#'+p
    },
    restore(p){
      level=p.get('quiz')==='resident'?'resident':'student';
      const kind=p.get('include'),type=p.getAll('type').filter(t=>formats[t]),wanted=p.getAll('area');
      chosen=new Set(kinds[kind]?[kind]:Object.keys(kinds));
      types=new Set(type.length?type:Object.keys(formats));
      areas=new Set(questions().map(q=>q.area).filter(a=>wanted.includes(routeKey(a))));
      size=[...$('quizSize').children].map(b=>Number(b.dataset.size)).find(n=>n===Number(p.get('count')))||10;
      showSetup();
      document.body.classList.remove('bare');
      // A shared round. Leave out what has gone from the catalogue since.
      const {list,gone}=own.tools().readQuiz((p.get('set')||'').toUpperCase());
      if(list.length){
        start(list);
        if(gone)text('quizNote',gone===1?'One of these questions is no longer available.':gone+' of these questions are no longer available.');
        return
      }
      if(gone)notice('These questions are no longer available.');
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
    // For the tests.
    now:()=>state&&{state,id:item?.q.id,name:item?.q.name,format:item?.q.format,field:field?.id,round:round.length,at,
      spot:item&&field&&[point(field).x,point(field).y],parts:item?.q.parts}
  }
})();
