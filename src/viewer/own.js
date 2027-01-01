// ---------- tours and quizzes of one's own ----------
// While the reader collects, the numbers in the lists of stops and findings turn into
// + and ✓, and the bottom bar can add whatever is on the screen. The list can then be
// shown as a tour, asked as a quiz and shared. At other times none of this shows.
// lists.js knows what an entry can be. The list stays in this browser. A tour from a
// link stands beside it in the menu of tours.
const own=(()=>{
  const panel=$('own'),rows=$('ownItems'),store='histosapiens-list',most=100;
  let known=null;
  const tools=()=>known??=listTools(cases,[...STOPS,...biopsyStops],quiz.bank(),eng.stains,fold);
  // The reader's list, and the tour that came with a link.
  const lists={mine:{title:'',entries:[],stops:0},shared:null};
  let collecting=false,coded='';   // coded: what the code shown last is for: mine, shared or quiz
  const touch=matchMedia('(hover:none)').matches;
  function make(tag,parent,content='',fields={}){
    const el=Object.assign(document.createElement(tag),fields);
    if(content)el.textContent=content;
    parent.append(el);return el
  }
  const plural=(n,one)=>n+' '+one+(n===1?'':'s');

  // ---- the list ----
  function load(){
    try{
      const {title,entries,stops}=JSON.parse(localStorage.getItem(store));
      lists.mine={title:plainTitle(title),stops:Number(stops)||entries.length,
        entries:entries.filter(e=>e&&(typeof e.at==='string'||e.view)).slice(0,most).map(e=>e.title?{...e,title:plainTitle(e.title)}:e)}
    }catch{}
  }
  load();
  const entries=()=>lists.mine.entries;
  const stopsOf=k=>lists[k].entries.flatMap(e=>tools().stopsFor(e).map(st=>({...st,entry:e})));
  function save(){
    lists.mine.stops=stopsOf('mine').length;
    try{localStorage.setItem(store,JSON.stringify(lists.mine))}catch{}
    current();offer();refresh()
  }
  function keep(){save();show()}
  // A code that stays in the corner is only good for the list as it was.
  function current(){
    if(coded)sharing.match('#'+(coded==='quiz'?new URLSearchParams({quiz:level,set:asked().map(q=>q.code).join('')}):params(coded)))
  }
  // Another tab has changed the list. Go on from there.
  addEventListener('storage',e=>{if(e.key===store){load();offer();refresh();show()}});
  const key=e=>e.view?tools().writeTour([{view:e.view}]):e.at;
  const place=e=>{const k=key(e);return entries().findIndex(o=>key(o)===k)};
  function add(e){
    if(entries().length>=most)return notice('A list holds '+most+' entries.');
    entries().push({...e,ask:tools().usual(e)});keep();
    notice('Added. '+entries().length+' in your list')
  }
  function toggle(e){
    const i=place(e);
    if(i<0)add(e);else{entries().splice(i,1);keep();notice('Taken out of your list')}
  }
  // What a row of the list on view stands for.
  function entryOf(st){
    const e=st.entry;
    if(e)return e.view?{view:e.view,title:e.title}:{at:e.at.includes('/')?e.at:e.at+'/'+st.id};
    return {at:(caseView?caseView.id:'t')+'/'+st.id}
  }
  // What the screen shows: a stop as it was meant, or else this very view.
  function onScreen(){
    const st=tour[cur],v=dest||view,all=v.fit&&!pathology&&STOPS.find(s=>s.home&&(s.pl|0)===plane);
    if(all)return {at:'t/'+all.id};
    const as=normal=>pathology===(normal?'':st.path||'')&&stain===(st.stain||'');
    if(st&&planeOf(st)===plane&&(st.sex===undefined||st.sex===sex)&&(plane!==3||st.biopsy===biopsy.text)&&framed(st,v)&&as(st.normal))return entryOf(st);
    const c=caseView||caseLinks.get(st?.path),beside=!pathology&&c&&(stain||normalPath(c))?c.id:'';
    const fine=stain==='em'?6:4;
    return {view:{x:+(v.x/1000).toFixed(fine),y:+(v.y/1000).toFixed(fine),w:+(v.s*Math.min(W,H*1.25)).toPrecision(5),pl:section(),sex,...plane===3?{biopsy:biopsy.text}:{},
      path:pathology||beside,stain,...beside?{normal:true}:{}}}
  }
  // A view takes the name of the tissue in its middle until the reader finds a better one.
  // A biopsy takes that of its instrument and organ.
  const nameOf=({x,y,w,pl,sex:sx,biopsy:text})=>{
    const b=text&&biopsyOf({biopsy:text,pl,sex:sx}),at=b?toSection(b,x,y):[x,y];
    return ask({x:at[0]*1000,y:at[1]*1000,px:b?4:w/900,sex:sx,plane:pl,stain:labelStain}).then(r=>b?biopsyNames[b.samples[0].tool]+(r.organ&&r.organ!=='Glass'?' · '+siteName(r.organ):''):
    !r.organ||r.organ==='Glass'?'':r.part&&r.part!==r.organ?r.part:r.organ.split(' · ')[0])
  };
  function addView(){
    const e=onScreen(),had=place(e)>=0;
    toggle(e);
    if(e.view&&!had)nameOf(e.view).then(name=>{
      const i=place(e);if(!name||i<0)return;
      Object.assign(entries()[i],{title:plainTitle(name),middle:plainTitle(name),auto:true});keep()
    })
  }

  // ---- collecting ----
  // The + or ✓ over the number of a row. Its circle is drawn by the style sheet.
  function mark(st){
    const li=st.el?.parentElement;if(!li)return;
    const e=entryOf(st),on=place(e)>=0;
    const b=li.querySelector('.add')||make('button',li,'',{className:'add',onclick(){toggle(e)}});
    b.setAttribute('aria-pressed',String(on));
    b.setAttribute('aria-label',(on?'Take out ':'Add ')+st.t)
  }
  function show(){
    document.body.classList.toggle('collecting',collecting);
    if(collecting){
      tour.forEach(mark);
      $('ownCount').textContent='My list · '+entries().length;
      $('ownHelp').hidden=!!entries().length;
      const c=caseView,whole=c&&tools().placeOf({at:c.id})?.whole;
      $('ownWhole').hidden=!whole;
      if(whole){const on=place({at:c.id})>=0;$('ownWhole').textContent=(on?'✓ In the list':'+ Add the whole syndrome');$('ownWhole').setAttribute('aria-pressed',String(on))}
      follow()
    }else for(const b of ol.querySelectorAll('.add'))b.remove();
    if(open())fill()
  }
  // The button follows what is on the screen.
  let last='';
  function follow(){
    if(late)refresh();
    if(!collecting)return;
    const e=onScreen(),now=key(e)+entries().length;
    if(now===last)return;
    last=now;const on=place(e)>=0,b=$('addView');
    b.replaceChildren(on?'✓ ':'+ ',on?'Added':'Add');if(!on)make('span',b,' this view');
    b.setAttribute('aria-pressed',String(on))
  }
  function collect(on){
    collecting=on;last='';if(on)level=quiz.level();
    if(on&&['setup','ask','done'].includes(quiz.now()?.state))selectRoute(false);
    if(!on)shut();
    show()
  }
  $('ownNew').onclick=$('quizOwn').onclick=()=>{collect(true);$('ownOpen').focus({preventScroll:true})};
  $('ownDone').onclick=()=>{collect(false);$('ownNew').focus({preventScroll:true})};
  $('ownOpen').onclick=()=>{if(!finder.hidden)clearSearch();panel.hidden=false;document.body.classList.add('listing');fill();rows.scrollTop=0;$('ownBack').focus({preventScroll:true})};
  $('ownWhole').onclick=()=>toggle({at:caseView.id});
  $('addView').onclick=addView;
  const open=()=>!panel.hidden;
  function shut(){panel.hidden=true;document.body.classList.remove('listing')}
  $('ownBack').onclick=()=>{shut();$('ownOpen').focus({preventScroll:true})};
  // Another tab or a search leaves the panel.
  for(const id of ['tours','pathways','quizTab'])$(id).addEventListener('click',shut);

  // ---- the panel ----
  let picking=null;   // the entry whose answer the reader is choosing
  function fill(){
    const {title}=lists.mine,T=tools();
    if(document.activeElement!==$('ownTitle'))$('ownTitle').value=title;
    // Entries of an earlier version of the slide may have gone, or their question.
    lists.mine.entries=entries().filter(e=>T.describe(e));
    for(const e of entries())if(e.ask&&!T.questionFor(e))e.ask='';
    rows.replaceChildren(...entries().map((e,i)=>row(e,i)));
    const n=entries().length,ready=asked().length;
    $('ownEmpty').hidden=!!n;
    $('ownTour').disabled=$('ownTourShare').disabled=!n;
    $('ownQuiz').disabled=$('ownQuizShare').disabled=!ready;
    $('ownQuiz').textContent=ready&&ready<n?'Ask '+ready+' of '+n+' as quiz':'Ask as quiz';
    for(const b of $('ownLevel').children)b.setAttribute('aria-pressed',String(b.dataset.level===level));
    $('ownLevel').hidden=!ready;$('ownClear').hidden=!n;$('ownClear').textContent='Remove all'
  }
  let level=quiz.level();
  $('ownLevel').onclick=e=>{const to=e.target.dataset.level;if(to){level=to;current();fill()}};
  // Two entries can ask the same question, for example a finding of a syndrome and of
  // its lesion. The quiz asks it once.
  const alike=q=>q&&[q.format,q.name,...q.fields.flatMap(f=>[f.x,f.y,f.w,f.stain])].join();
  const asked=()=>entries().map(e=>tools().questionFor(e)).filter((q,i,all)=>q&&all.findIndex(o=>alike(o)===alike(q))===i);
  // The rows are made anew after a change. Whoever works by keyboard goes on where they were.
  const again=i=>{if(!touch)rows.children[i]?.querySelector('select').focus({preventScroll:true})};
  function row(e,i){
    const li=document.createElement('li'),{title,source}=tools().describe(e),name=e.view&&e.title||title;
    const grip=make('button',li,'≡',{className:'grip',title:'Drag, or use ↑ and ↓'});
    grip.setAttribute('aria-label','Move '+name);
    grip.onpointerdown=ev=>drag(ev,li);
    grip.onkeydown=ev=>{
      const to=i+(ev.key==='ArrowUp'?-1:ev.key==='ArrowDown'?1:0);
      if(to===i)return;
      ev.preventDefault();ev.stopPropagation();
      if(to<0||to>=entries().length)return;
      entries().splice(to,0,...entries().splice(i,1));keep();rows.children[to].firstElementChild.focus()
    };
    const box=make('div',li);
    const what=make('button',box,name,{className:'what',title:'Show this',onclick(){visit(i)}});
    if(e.view){
      const b=make('button',box,'Rename',{className:'rename',onclick(){
        const input=make('input',box,'',{value:e.title||'',maxLength:80});input.setAttribute('aria-label','Name of this view');
        what.replaceWith(input);b.hidden=true;input.focus();input.select();
        // Leave the other rows alone. The reader may be on the way to one of their buttons.
        input.onblur=()=>{
          const t=plainTitle(input.value);
          if(t&&t!==e.title){e.title=t;delete e.auto;save()}
          what.textContent=e.title||title;b.hidden=false;if(input.isConnected)input.replaceWith(what)
        };
        input.onkeydown=ev=>{if(ev.key==='Enter'){ev.preventDefault();input.blur();b.focus()}}
      }})
    }
    make('small',box,source);
    // What it asks. One entry can choose any name that the quiz knows.
    const choices=tools().options(e),select=make('select',box);
    select.setAttribute('aria-label','What '+name+' asks in a quiz');
    if(e.ask&&!choices.some(o=>o.ask===e.ask))choices.unshift({ask:e.ask,text:'Name it: '+e.ask.slice(5)});
    for(const o of choices)select.add(new Option(o.text,o.ask));
    if(!e.at||e.at.includes('/'))select.add(new Option(choices.length?'Choose another answer…':'Choose an answer…','choose'));
    select.add(new Option('Not in the quiz',''));
    select.value=e.ask||'';select.classList.toggle('off',!e.ask);
    select.onchange=()=>{
      if(select.value==='choose'){picking=e;fill();rows.children[i].querySelector('.answer input').focus()}
      else{picking=null;e.ask=select.value;keep();again(i)}
    };
    const note=picking!==e&&tools().ringNote(e);
    if(note)make('small',box,note);
    if(picking===e){
      select.value='choose';
      const at=make('div',box,'',{className:'answer'}),input=make('input',at,'',{placeholder:'Type the answer',autocomplete:'off',spellcheck:false});
      const list=make('div',at,'',{id:'ownNames',className:'names',hidden:true}),none=make('p',at);
      for(const [k,v] of Object.entries({role:'combobox','aria-label':'The answer for '+name,'aria-controls':'ownNames','aria-autocomplete':'list','aria-expanded':'false'}))input.setAttribute(k,v);
      list.setAttribute('role','listbox');list.setAttribute('aria-label','Matching answers');
      const {names}=quiz.bank(),p=tools().placeOf(e),order=p.c?['pathology','syndrome','histology']:['histology','pathology','syndrome'];
      nameBox(input,list,{
        search(text){
          const found=order.map(k=>suggestNames(names[k],text,fold)),all=found.flatMap(f=>f.list);
          return {list:all,sure:all.length===1||found[0].sure}
        },
        choose(answer){picking=null;e.ask='name:'+answer;keep();again(i)},
        say(missing){none.textContent=missing?'No answer by that name. Try another word.':''}
      })
    }
    make('button',li,'×',{className:'drop',title:'Remove',onclick(){entries().splice(i,1);keep();(rows.children[Math.min(i,rows.children.length-1)]?.lastElementChild||$('ownBack')).focus()}}).setAttribute('aria-label','Remove '+name);
    return li
  }
  // Drag a row by its handle. The others make room as it passes their middle.
  function drag(e,li){
    if(e.button)return;
    // Take the focus, so that a name being typed is kept before the rows change.
    e.preventDefault();li.firstElementChild.focus({preventScroll:true});li.classList.add('held');
    const from=[...rows.children].indexOf(li);
    const move=ev=>{
      const edge=rows.getBoundingClientRect();
      rows.scrollTop+=ev.clientY<edge.top+30?-9:ev.clientY>edge.bottom-30?9:0;
      const next=[...rows.children].find(o=>{if(o===li)return false;const r=o.getBoundingClientRect();return ev.clientY<r.top+r.height/2});
      if(next!==li.nextElementSibling)rows.insertBefore(li,next||null)
    };
    const end=()=>{
      removeEventListener('pointermove',move);removeEventListener('pointerup',end);removeEventListener('pointercancel',end);
      li.classList.remove('held');
      const to=[...rows.children].indexOf(li);
      if(to!==from){entries().splice(to,0,...entries().splice(from,1));keep()}
    };
    addEventListener('pointermove',move);addEventListener('pointerup',end);addEventListener('pointercancel',end)
  }
  $('ownTitle').oninput=()=>{lists.mine.title=plainTitle($('ownTitle').value);save()};
  // Ask once more before the whole list goes.
  $('ownClear').onclick=()=>{
    if($('ownClear').textContent==='Remove all'){$('ownClear').textContent='Remove '+(entries().length===1?'it':'all '+entries().length)+'? Press again';return}
    lists.mine={title:'',entries:[],stops:0};keep();$('ownTitle').value='';$('ownBack').focus()
  };

  // ---- as a tour ----
  const routeOf={mine:'own',shared:'shared'};
  const touring=()=>!caseView&&!browsing?Object.keys(routeOf).find(k=>routeOf[k]===tourChoice.value&&lists[k]):undefined;
  const label=k=>lists[k].title||(k==='mine'?'My list':'Shared tour');
  // The menu of tours offers the lists there are. Each keeps the number of its stops.
  function offer(){
    for(const k of Object.keys(routeOf)){
      let option=[...tourChoice.options].find(o=>o.value===routeOf[k]);
      if(!lists[k]?.entries.length){if(tourChoice.value!==routeOf[k])option?.remove();continue}
      if(!option)$('ownRoutes').append(option=new Option('',routeOf[k]));
      option.textContent=label(k)+' · '+lists[k].stops
    }
    $('ownRoutes').hidden=!$('ownRoutes').children.length
  }
  // A tour opens. Make one of these from its list as it is now.
  function choose(){
    const k=Object.keys(routeOf).find(k=>routeOf[k]===tourChoice.value);
    if(!k)return;
    if(lists[k]?.entries.length)routes.set(routeOf[k],stopsOf(k));
    else{tourChoice.value='basic';offer()}
  }
  // The tour on view follows changes to the list, and stays where it is if it can. On the
  // way to a stop it waits for the arrival.
  let late=false;
  function refresh(){
    const route=routeOf.mine;late=false;
    if(tour!==routes.get(route))return;
    if(guidedVisit===goN&&!atStop){late=true;return}
    if(!entries().length)return selectRoute(false);
    const st=tour[cur];
    choose();tour=routes.get(route);
    cur=tour.findIndex(s=>s.entry===st?.entry&&s.id===st.id);renderStops();opened();
    if(cur>=0)markStop();else $('count').textContent='–'
  }
  function begin(k,i=0){
    if(!lists[k]?.entries.length)return;
    offer();tourChoice.value=routeOf[k];selectRoute(false);
    const first=lists[k].entries.slice(0,i).flatMap(e=>tools().stopsFor(e)).length;
    if(small())document.body.classList.add('bare');
    go(first,null,false,true)
  }
  const visit=i=>begin('mine',i);
  $('ownTour').onclick=()=>{collect(false);begin('mine')};
  // A view that came without a name gets one when the reader arrives.
  function arrived(st){
    if(st?.unnamed&&!st.entry.title)nameOf(st).then(name=>{
      if(!name)return;
      st.unnamed=false;st.t=plainTitle(name);st.entry.title=st.t;st.entry.auto=true;
      st.el.querySelector('.t').textContent=st.t;
      if(tour[cur]===st&&titleEl.classList.contains('on'))showTitle(cur)
    })
  }
  // Another route or case is on view. A tour of one's own has a button for its code and
  // one to go on with it.
  function opened(){
    const k=touring();
    if(collecting)show();
    $('ownShare').hidden=!k;
    if(coded&&!k){coded='';sharing.clear()}
    if(!k)return;
    const li=document.createElement('li');li.className='intro';ol.prepend(li);
    li.append((k==='mine'?'Your own tour':'A tour from a link')+' with '+plural(tour.length,'stop')+'. ');
    make('button',li,k==='mine'?'Edit':'Copy to my list',{className:'edit',onclick(){
      if(k==='shared'){
        for(const e of lists.shared.entries)if(place(e)<0&&entries().length<most)entries().push({...e,ask:tools().usual(e)});
        lists.mine.title||=lists.shared.title;keep()
      }
      collect(true);$('ownOpen').click()
    }})
  }

  // ---- links ----
  // Only names that the reader typed go into a link. The page finds the others itself.
  function params(k){
    const p=new URLSearchParams({tour:'own'}),{title,entries:list}=lists[k];
    if(title)p.set('title',title);
    list.forEach((e,i)=>{if(e.view&&e.title&&!e.auto)p.set('t'+(i+1),e.title)});
    p.set('set',tools().writeTour(list));return p
  }
  function shareTour(k){
    coded=k;sharing.open(label(k)+' · '+plural(stopsOf(k).length,'stop'),'#'+params(k),'Everyone can move through the tour at their own pace.')
  }
  $('ownShare').onclick=()=>shareTour(touring());
  $('ownTourShare').onclick=()=>shareTour('mine');
  $('ownQuiz').onclick=()=>{const list=asked();coded='';collect(false);quiz.play(list,level)};
  $('ownQuizShare').onclick=()=>{coded='quiz';quiz.share(asked(),level,lists.mine.title)};
  // A tour from a link, as the name of its route. Stops that have gone are left out, and
  // the reader is told. After a reload, the reader's own tour is still their own.
  function read(p){
    const {list,gone}=tools().readTour((p.get('set')||'').toUpperCase());
    list.forEach((e,i)=>{const t=e?.view&&plainTitle(p.get('t'+(i+1)));if(t)e.title=t});
    const found=list.filter(Boolean).slice(0,most);
    if(!found.length){notice('This tour is no longer available.');return ''}
    let k='mine';
    if(tools().writeTour(found)!==tools().writeTour(entries())){
      k='shared';lists.shared={title:plainTitle(p.get('title')),entries:found};
      lists.shared.stops=stopsOf(k).length
    }
    offer();
    if(gone)notice(gone===1?'One stop of this tour is no longer available.':gone+' stops of this tour are no longer available.');
    return routeOf[k]
  }
  return {
    tools,follow,opened,arrived,read,touring,offer,choose,shut,
    collecting:()=>collecting,add:addView,params:()=>params(touring()),
    // For the tests.
    now:()=>({collecting,open:open(),mine:lists.mine,shared:lists.shared,here:collecting&&place(onScreen())>=0})
  }
})();
