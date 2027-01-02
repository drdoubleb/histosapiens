// The original tour remains the canonical numbering for # searches.
// Per-system routes reuse those stops. Each case supplies a route of its own.
const tourChoice=$('tourChoice'),systemChoice=$('systemChoice'),typeChoice=$('typeChoice');
const caseQuery=$('caseQuery'),caseList=$('caseList'),caseGroups=new Map(),caseWords=new Map();
const quickCase=$('quickCase'),quickChoices=$('quickChoices');
const quickStain=$('quickStain'),quickStains=$('stains').cloneNode(true);
let quickMenu=null,bestCase=null;
const comparisonGroups=new Map(),comparisonButtons=[$('showCase'),$('showOther')];
const routes=new Map([['basic',STOPS.filter(s=>s.basic)],['extended',STOPS],['biopsies',biopsyStops]]);
// A syndrome and a lesion belong together when they share a finding, whether
// the syndrome lists the lesion as a member or borrows a few of its fields.
// List the lesions in the order in which the syndrome's findings visit them.
const related=new Map(cases.map(c=>[c,[]]));
for(const s of cases)if(s.type==='Syndromes')for(const st of s.stops){
  const c=cases.find(c=>!c.members&&c.stops.includes(st));
  if(c&&!related.get(s).includes(c)){related.get(s).push(c);related.get(c).push(s)}
}
// Choosing Endocrine should find MEN1 as well as its parathyroids.
const inSystem=(c,name)=>c.system===name||c.type==='Syndromes'&&related.get(c).some(v=>v.system===name);
const systemNames=rows=>[...new Set(rows.filter(Boolean))].sort();
function initLibrary(){
  const add=(menu,key,title)=>menu.appendChild(new Option(title+' · '+routes.get(key).length,key));
  add(tourChoice,'basic','Basic tour');
  add(tourChoice,'extended','Extended tour');
  add(tourChoice,'biopsies','Biopsies');
  const group=document.createElement('optgroup');group.label='By system';
  for(const name of systemNames(STOPS.map(st=>st.sys))){
    routes.set(name,STOPS.filter(st=>st.sys===name));add(group,name,name)}
  tourChoice.appendChild(group);
  const mine=document.createElement('optgroup');mine.id='ownRoutes';mine.label='Custom tours';tourChoice.appendChild(mine);own.offer();
  for(const name of systemNames(cases.map(c=>c.system)))systemChoice.appendChild(new Option(name,name));
  for(const c of cases){
    if(!caseGroups.has(c.type)){
      caseGroups.set(c.type,[]);typeChoice.appendChild(new Option(c.type,c.type))}
    caseGroups.get(c.type).push(c)
  }
  // A lesion drawn later, for a syndrome or otherwise, joins the others of
  // its system. The systems stay in the order the catalogue introduces them.
  const order=[...new Set(cases.map(c=>c.system))];
  for(const rows of caseGroups.values())rows.sort((a,b)=>order.indexOf(a.system)-order.indexOf(b.system));
  for(const id of ['tours','pathways'])$(id).onclick=()=>{
    if($(id).getAttribute('aria-pressed')==='false')selectRoute(id==='pathways')};
  tourChoice.onchange=()=>selectRoute(false);
  systemChoice.onchange=typeChoice.onchange=caseQuery.oninput=listCases;
  caseQuery.onkeydown=e=>{
    if(e.isComposing)return;
    if(e.key==='Enter'){e.preventDefault();if(bestCase)openCase(bestCase)}
    if(e.key==='ArrowDown'){e.preventDefault();caseList.querySelector('[data-case]')?.focus()}
  };
  $('resetCases').onclick=()=>{
    systemChoice.value=typeChoice.value=caseQuery.value='';listCases();caseQuery.focus()
  };
  $('backCases').onclick=()=>{selectRoute(true);systemChoice.focus()};
  // Keep buttons in catalogue order, independent of the active case.
  const groups=new Map();
  for(const c of cases){
    if(c.compareWith){
      const pair=[c,caseLinks.get(c.compareWith)];
      for(const member of pair)comparisonGroups.set(member,pair)
    }
    if(c.compareGroup){
      if(!groups.has(c.compareGroup))groups.set(c.compareGroup,[]);
      const group=groups.get(c.compareGroup);
      group.push(c);comparisonGroups.set(c,group);
      if(group.length>comparisonButtons.length){
        const button=document.createElement('button');
        $('showNormal').before(button);comparisonButtons.push(button)
      }
    }
  }
  $('showNormal').onclick=()=>compare(false);
  // A tour can show a case as well. Its own button stays in the tour, another opens that case.
  comparisonButtons.forEach((b,i)=>b.onclick=()=>{
    const c=caseView||caseLinks.get(tour[cur]?.path),other=comparisonGroups.get(c)?.[i];
    compare(true,!caseView&&other===c?undefined:other)
  });
  quickCase.onclick=()=>toggleQuickChoices(quickCase);
  quickStain.onclick=()=>toggleQuickChoices(quickStain);
  for(const event of ['pointerdown','focusin'])addEventListener(event,e=>{
    if(quickMenu&&!quickMenu.trigger.contains(e.target)&&!quickMenu.panel.contains(e.target))closeQuickChoices()
  });
  // The collapsed desktop palette doubles as the phone's stain menu.
  quickStains.id='quickStains';quickStains.classList.add('panel');
  quickChoices.after(quickStains);
  for(const panel of [$('stains'),quickStains])panel.onclick=e=>{
    const button=e.target.closest('button[data-stain]');
    if(quickMenu?.panel===panel&&(button||e.target.closest('a'))){
      closeQuickChoices();quickStain.focus({preventScroll:true})
    }
    if(!button)return;
    const value=button.dataset.stain;
    if(value===stain)return;
    stopFlight();setSlideCase(pathology,value);
    tuckPanel()
  };
  selectRoute(false)
}

// Filter across all cases, including ones beyond the first page of a category.
// A matching finding here leads to the case. Slide search can open it directly.
function listCases(){
  const system=systemChoice.value,type=typeChoice.value,query=fold(caseQuery.value),terms=searchTerms(query);
  const accepts=c=>{
    if(system&&!inSystem(c,system))return false;
    if(!terms.length)return true;
    if(!caseWords.has(c))caseWords.set(c,' '+fold([c.name,c.short,c.aliases,c.system,c.detail,c.type,
      ...c.stops.map(st=>st.t)].join(' ')));
    return terms.every(t=>caseWords.get(c).includes(' '+t))
  };
  // A case with the words in its own name comes before one that mentions them.
  // Enter opens the best match, so VHL leads to the syndrome in the last group.
  const rank=c=>{
    const names=[c.name,c.short].map(fold),all=' '+names.join(' ');
    return names.includes(query)?2:terms.every(t=>all.includes(' '+t))?1:0
  };
  bestCase=null;
  caseList.replaceChildren();caseList.scrollTop=0;
  let total=0;
  for(const [category,group] of caseGroups){
    if(type&&category!==type)continue;
    const rows=group.filter(accepts);
    if(!rows.length)continue;
    if(terms.length)rows.sort((a,b)=>rank(b)-rank(a));
    if(!bestCase||rank(rows[0])>rank(bestCase))bestCase=rows[0];
    total+=rows.length;
    const section=document.createElement('section'),heading=document.createElement('h2');
    heading.textContent=category+' · '+rows.length;section.appendChild(heading);
    caseList.appendChild(section);
    let shown=0;
    const more=document.createElement('button');more.className='more';
    function page(){
      const end=Math.min(shown+24,rows.length),start=shown;
      more.remove();
      for(;shown<end;shown++){
        const c=rows[shown],button=document.createElement('button'),sub=document.createElement('small');
        button.dataset.case=c.id;button.textContent=c.name;
        sub.textContent=[c.system,c.detail,c.sex===undefined?'':c.sex?'Male':'Female'].filter(Boolean).join(' · ');
        button.appendChild(sub);button.onclick=()=>openCase(c);section.appendChild(button)
      }
      if(shown<rows.length){
        more.textContent='Show more '+category.toLowerCase()+' ('+(rows.length-shown)+' left)';
        section.appendChild(more)
      }
      if(start)section.children[start+1].focus()
    }
    more.onclick=page;page()
  }
  $('caseCount').textContent=total+' case'+(total===1?'':'s');
  $('resetCases').hidden=!system&&!type&&!caseQuery.value;
  if(!total){
    const tip=document.createElement('div');tip.className='empty';
    tip.textContent='No cases match. Try a different name or clear a filter.';caseList.appendChild(tip)
  }
}

// Lead from a lesion to its syndromes, and from a syndrome to each of its
// lesions, at the same finding and stain where the other case has them.
function listRelated(){
  const found=related.get(caseView);
  if(!found?.length)return;
  const row=document.createElement('li');row.className='intro related';
  row.append(caseView.type==='Syndromes'?'Lesions in this syndrome':'Also part of');
  for(const c of found){
    const a=document.createElement('a');
    a.dataset.related=c.id;a.textContent=c.short;a.title=c.name;
    linkWithin(a,()=>{
      const st=tour[cur],shared=c.stops.some(s=>s.id===st?.id);
      const value=shared&&(stain||st.stain)&&(c.stains?.includes(stain)?stain:'he');
      return {case:c.id,finding:shared?st.id:c.stops[0].id,...(value?{stain:value}:{})}
    });
    row.append(' ',a)
  }
  ol.appendChild(row)
}

function selectRoute(picking,c=null){
  quiz.leave();stopFlight();cur=-1;nextUp=null;$('count').textContent='–';
  browsing=picking;caseView=c;
  const inPathology=picking||!!c;
  $('tours').setAttribute('aria-pressed',String(!inPathology));
  $('pathways').setAttribute('aria-pressed',String(inPathology));
  $('tourPick').hidden=inPathology;$('caseFilters').hidden=!picking;
  $('backCases').hidden=!c;$('caseList').hidden=!picking;
  $('tourhead').hidden=ol.hidden=$('nav').hidden=picking;
  $('listTitle').textContent=c?'Findings':'Tour';
  if(!inPathology)own.choose();
  tour=picking?[]:c?c.stops.map(st=>({...st,path:c.id})):routes.get(tourChoice.value);
  $('side').scrollTop=0;
  if(picking)listCases();
  renderStops();own.opened();
  if(!c)setSlideCase('')
}
function openCase(c,index=0){
  selectRoute(false,c);
  if(small())document.body.classList.add('bare');
  go(index,null,false,true);
  if(!bare()&&document.activeElement===document.body)$('backCases').focus({preventScroll:true})
}

// Change the tissue without moving the camera. Related cases share finding
// IDs at matched fields. A compareId can pair different public links.
// A one-sided finding becomes an exact view. A group compared by site shows
// one disease in several organs, so there the camera goes to the same finding
// in the other organ, or to its first, and the stain stays.
const bySite=c=>!!c?.compareSite;
// On a phone the panel makes way for the tissue. The short panel of the quiz can stay.
function tuckPanel(){if(small()&&!bare()&&!quiz.now())togglePanel()}
function compare(show,c=caseView){
  const id=show?c?.id||tour[cur]?.path:'';
  if(id===undefined||pathology===id)return;
  if(c!==caseView){
    const old=tour[cur],match=old?.compareId||old?.id;
    selectRoute(false,c);
    if(bySite(c)){
      const method=stain;
      tuckPanel();
      go(Math.max(0,tour.findIndex(st=>(st.compareId||st.id)===match)));
      return setSlideCase(id,method)
    }
    cur=plane===3?-1:tour.findIndex(st=>(st.compareId||st.id)===match&&st.pl===plane);
    if(cur>=0){
      markStop();
      const next=tour[cur];
      if(framed(old,view)&&old.x===next.x&&old.y===next.y&&old.w===next.w&&old.h===next.h)rememberStop()
    }
  }else stopFlight();
  if(show&&c?.sex!==undefined)setMode(c.sex,plane);
  setSlideCase(id);
  tuckPanel()
}
// In the collapsed view keep a one-tap toggle for a single diagnosis.
// Larger comparisons use the sidebar's catalogue order and compare(),
// so that both controls treat the field in the same way.
function closeQuickChoices(){
  if(!quickMenu)return;
  const {trigger,panel}=quickMenu;
  quickMenu=null;
  trigger.setAttribute('aria-expanded','false');
  panel.removeAttribute('style');
  if(panel===quickChoices){panel.hidden=true;panel.replaceChildren()}
}
function buildQuickChoices(choices){
  for(const c of [...choices,null]){
    const b=document.createElement('button');
    b.dataset.compare=c?.id||'';
    b.textContent=!c?$('showNormal').textContent:bySite(c)?c.compareSite:c.name+(c.detail?' · '+c.detail:'');
    b.setAttribute('aria-pressed',String(pathology===b.dataset.compare));
    b.onclick=()=>{
      closeQuickChoices();
      compare(!!c,c||caseView);
      quickCase.focus({preventScroll:true})
    };
    quickChoices.append(b)
  }
  quickChoices.hidden=false;
}
function toggleQuickChoices(trigger){
  if(quickMenu?.trigger===trigger)return closeQuickChoices();
  closeQuickChoices();
  const panel=trigger===quickCase?quickChoices:quickStains;
  if(panel===quickChoices){
    const choices=comparisonGroups.get(caseView);
    if(!choices||choices.length<2)return compare(!pathology);
    buildQuickChoices(choices)
  }
  stopFlight();
  quickMenu={trigger,panel};
  trigger.setAttribute('aria-expanded','true');
  const r=trigger.getBoundingClientRect(),top=r.bottom+6;
  panel.style.top=top+'px';
  panel.style.left=Math.min(r.left,innerWidth-panel.offsetWidth-8)+'px';
  panel.style.maxHeight=Math.max(44,innerHeight-top-8)+'px';
  panel.querySelector('[aria-pressed=true]').focus()
}
function choiceKey(e){
  const {key}=e,{trigger,panel}=quickMenu;
  if(key==='Escape'){
    closeQuickChoices();trigger.focus({preventScroll:true})
  }else if(['ArrowDown','ArrowUp','ArrowLeft','ArrowRight','Home','End'].includes(key)){
    const buttons=Array.from(panel.querySelectorAll('button')),i=buttons.indexOf(document.activeElement),n=buttons.length;
    const step=key==='ArrowDown'||key==='ArrowRight'?1:-1;
    buttons[key==='Home'?0:key==='End'?n-1:(i+n+step)%n].focus()
  }else return false;
  e.preventDefault();return true
}

// Build just the active case's panel, even with a large stain catalogue.
// Keep the modeled targets visible on both desktop and touch screens.
function showStains(panel,c,id,value){
  const modes=c?.stains;
  panel.hidden=!modes;
  if(!modes)return;
  const note=panel.querySelector('.stainScope');
  if(panel.modes!==modes){
    panel.modes=modes;
    panel.classList.toggle('pairs',modes.length===1||modes.length===3);
    // A matched normal reference takes a second row above the stains
    // in the sidebar. Reserve room for the findings on short screens.
    const matched=panel.id==='stains'&&!!c.normalCase;
    panel.classList.toggle('expanded',matched||modes.length>5||comparisonGroups.get(c)?.length>=3);
    panel.replaceChildren(note);
    for(const key of ['',...modes]){
      const {name,label,title,symbol,ihc}=eng.stains.get(key),b=document.createElement('button');
      b.dataset.stain=key;b.title=title;
      if(ihc)b.className='immunostain';
      if(label)b.setAttribute('aria-label',name);
      if(symbol){
        const el=document.createElement('span');
        el.setAttribute('aria-hidden','true');el.textContent=symbol;b.append(el)
      }
      b.append(label||name);note.before(b)
    }
  }
  for(const b of panel.querySelectorAll('button'))b.setAttribute('aria-pressed',String(b.dataset.stain===value));
  const {scope,example,channels}=eng.stains.get(value);
  note.hidden=!scope;note.textContent=scope||'';
  if(channels){
    const key=document.createElement('strong');
    key.className='probeKey';
    for(const [label,color] of channels){
      const item=document.createElement('b');
      item.dataset.color=color;item.textContent=label+' '+color;
      key.append(item)
    }
    note.prepend(key)
  }
  if(example){
    // An optional control is an exact view, separate from the disease tour.
    // It may be in another plane, e.g. the coronal esophagus reached from
    // a sagittal view of the hard palate.
    const a=document.createElement('a'),{label,x,y,zoom}=example;
    a.textContent='View '+label;
    linkWithin(a,()=>({case:c.id,stain:value,plane:PLN[example.pl??0].toLowerCase(),x,y,zoom,...(id?{}:{normal:'1'})}));
    note.append(' ',a)
  }
}
// A matched normal specimen belongs to the same anatomy and section
// as the case. Leaving the library restores the ordinary slide.
function normalPath(c){
  return c?.normalCase&&(c.sex===undefined||c.sex===sex)&&c.stops.some(st=>(st.pl|0)===section())?c.normalCase:''
}
function setSlideCase(id,value=stain){
  const c=caseView||caseLinks.get(tour[cur]?.path);
  const matched=!!normalPath(c),path=id||normalPath(c),normal=matched?c.normalLabel:'Normal';
  closeQuickChoices();
  $('caseInfo').hidden=quickCase.hidden=!c;
  if(!c?.stains?.includes(value))value='';
  showStains($('stains'),c,id,value);
  showStains(quickStains,c,id,value);
  quickStain.hidden=quickStains.hidden;
  if(!quickStain.hidden){
    const {label,name}=eng.stains.get(value);
    quickStain.textContent=label||name;
    quickStain.setAttribute('aria-label','Choose stain, currently '+name)
  }
  if(c){
    // The panel is narrow. A very long word may break where its parts join.
    $('caseTitle').textContent=(caseView||id?c.name.replace(/[a-z]{6,}?o(?=[a-z]{10})/gi,'$&\u00AD'):normal)+(c.detail?' · '+c.detail:'');
    const choices=comparisonGroups.get(c)||[c],sites=bySite(c);
    $('comparison').classList.toggle('multi',choices.length>2||c.compareGroup==='bone-density');
    $('comparison').classList.toggle('matched',(sites||!!c.normalCase)&&choices.length>1);
    for(const el of [$('comparison'),quickChoices])el.setAttribute('aria-label',sites?'Compare sites':'Compare the same field');
    comparisonButtons.forEach((b,i)=>{
      const item=choices[i];
      b.hidden=!item;
      b.dataset.compare=item?.id||'';
      b.textContent=!item?'':choices.length===1&&!c.normalCase?'Pathology':item.compareLabel||item.short;
      b.title=!item?'':item.name;
      b.setAttribute('aria-pressed',String(id===item?.id))
    });
    $('showNormal').textContent=normal;
    $('showNormal').setAttribute('aria-pressed',String(!id));
    const current=id?c.short:normal;
    if(choices.length>1){
      quickCase.setAttribute('aria-controls',quickChoices.id);
      quickCase.setAttribute('aria-expanded','false');
      quickCase.textContent=current;
      quickCase.title='Compare '+(sites?'sites':'diagnoses')+', currently '+current
    }else{
      quickCase.removeAttribute('aria-controls');
      quickCase.removeAttribute('aria-expanded');
      quickCase.textContent=current+' ⇄';
      quickCase.title=id?'Compare with '+(matched?normal.toLowerCase():'normal tissue'):'Show '+c.name
    }
    quickCase.setAttribute('aria-label',quickCase.title)
  }
  setTissue(id,path,value)
}
// Change what the workers draw. The quiz comes here directly, with no case open.
function setTissue(id,path,value){
  const different=renderPath!==path;
  if(!different&&stain===value)return;
  const {name:method,reveals}=eng.stains.get(value);
  cv.setAttribute('aria-label','Virtual slide: human whole mount, '+method);
  $('model').textContent=value?'Simulated '+method+'.':'H&E teaching model.';
  stain=value;pathology=id;renderPath=path;wanted=[];nextUp=null;
  const probe=reveals?value:'';
  if(different){lastPoint=null;clearInspection()}
  else if(labelStain!==probe)pauseInspection();
  labelStain=probe;
  setPins();dirty=true;
  for(const b of document.querySelectorAll('#obj [data-m]'))if(+b.dataset.m)b.textContent=value==='em'?PRINTS[b.dataset.m]/1000+'k×':b.dataset.m+'×';
  if(restoringLink)return;
  // Light cannot follow to the scale of the electron microscope.
  if(view.s<finest())flyTo(view.x,view.y,finest());
  if(different)buildMini();
  $('switching').textContent='Loading'+(asking?'':' '+(!different?method:id?'pathology':'normal tissue'))+'…';
  $('switching').hidden=false;
  where(true)
}
