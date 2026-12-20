// The original tour remains the canonical numbering for # searches.
// Per-system routes reuse those stops. Each case supplies a route of its own.
const tourChoice=$('tourChoice'),systemChoice=$('systemChoice');
const comparisonPairs=new Map();
const routes=new Map([['basic',STOPS.filter(s=>s.basic)],['extended',STOPS]]);
const systemNames=rows=>[...new Set(rows.filter(Boolean))].sort();
function initLibrary(){
  const add=(menu,key,title)=>menu.appendChild(new Option(title+' · '+routes.get(key).length,key));
  add(tourChoice,'basic','Basic tour');
  add(tourChoice,'extended','Extended tour');
  const group=document.createElement('optgroup');group.label='By system';
  for(const name of systemNames(STOPS.map(st=>st.sys))){
    routes.set(name,STOPS.filter(st=>st.sys===name));add(group,name,name)}
  tourChoice.appendChild(group);
  for(const name of systemNames(cases.map(c=>c.system)))systemChoice.appendChild(new Option(name,name));
  for(const id of ['tours','pathways'])$(id).onclick=()=>{
    if($(id).getAttribute('aria-pressed')==='false')selectRoute(id==='pathways')};
  tourChoice.onchange=()=>selectRoute(false);
  systemChoice.onchange=listCases;
  $('backCases').onclick=()=>{selectRoute(true);systemChoice.focus()};
  // Keep the same left-to-right order whichever case is active.
  for(const c of cases)if(c.compareWith){
    const pair=[c,caseLinks.get(c.compareWith)];
    for(const member of pair)comparisonPairs.set(member,pair)
  }
  $('showNormal').onclick=()=>compare(false);
  $('showCase').onclick=()=>compare(true,comparisonPairs.get(caseView)?.[0]);
  $('showOther').onclick=()=>compare(true,comparisonPairs.get(caseView)?.[1]);
  $('quickCase').onclick=()=>compare(!pathology);
  // The same three controls remain within reach when the panel is hidden.
  const quick=$('stains').cloneNode(true);
  quick.id='quickStains';quick.classList.add('panel');
  $('quickCase').after(quick);
  for(const button of document.querySelectorAll('.stains button'))button.onclick=()=>{
    const value=button.dataset.stain;
    if(value===stain)return;
    stopFlight();setSlideCase(pathology,value);
    if(small()&&!bare())togglePanel()
  };
  selectRoute(false)
}

function listCases(){
  const root=$('caseList'),filter=systemChoice.value;
  const matching=cases.filter(c=>!filter||c.system===filter);
  root.replaceChildren();root.scrollTop=0;
  for(const type of new Set(cases.map(c=>c.type))){
    const rows=matching.filter(c=>c.type===type);
    if(!rows.length)continue;
    const heading=document.createElement('h2');heading.textContent=type;root.appendChild(heading);
    for(const c of rows){
      const button=document.createElement('button'),sub=document.createElement('small');
      button.dataset.case=c.id;button.textContent=c.name;
      sub.textContent=[c.system,c.detail,c.sex===undefined?'':c.sex?'Male':'Female'].filter(Boolean).join(' · ');
      button.appendChild(sub);button.onclick=()=>openCase(c);root.appendChild(button)}
  }
}

function selectRoute(picking,c=null){
  stopFlight();cur=-1;nextUp=null;$('count').textContent='–';
  browsing=picking;caseView=c;
  const inPathology=picking||!!c;
  $('tours').setAttribute('aria-pressed',String(!inPathology));
  $('pathways').setAttribute('aria-pressed',String(inPathology));
  tourChoice.hidden=inPathology;systemChoice.hidden=!picking;
  $('backCases').hidden=!c;$('caseList').hidden=!picking;
  $('tourhead').hidden=ol.hidden=$('nav').hidden=picking;
  $('listTitle').textContent=c?'Findings':'Tour';
  tour=picking?[]:c?c.stops.map(st=>({...st,path:c.id})):routes.get(tourChoice.value);
  $('side').scrollTop=0;
  if(picking)listCases();
  renderStops();
  if(!c)setSlideCase('')
}
function openCase(c,index=0){
  selectRoute(false,c);
  if(small())document.body.classList.add('bare');
  go(index,null,false,true);
  if(!bare()&&document.activeElement===document.body)$('backCases').focus({preventScroll:true})
}

// Change the tissue without moving the camera. A pair shares finding
// IDs at matched fields. A one-sided finding becomes an exact view.
function compare(show,c=caseView){
  const id=show?c?.id||tour[cur]?.path:'';
  if(id===undefined||pathology===id)return;
  if(c!==caseView){
    const old=tour[cur];
    selectRoute(false,c);
    cur=tour.findIndex(st=>st.id===old?.id&&st.pl===plane);
    if(cur>=0){
      markStop();
      if(framed(old,view))rememberStop()
    }
  }else stopFlight();
  if(show&&c?.sex!==undefined)setMode(c.sex,plane);
  setSlideCase(id);
  if(small()&&!bare())togglePanel()
}
function setSlideCase(id,value=stain){
  const c=caseView||caseLinks.get(tour[cur]?.path);
  $('caseInfo').hidden=$('quickCase').hidden=!c;
  $('stains').hidden=$('quickStains').hidden=!c?.stains;
  if(!c?.stains||value!=='congo'&&value!=='polarized')value='';
  if(c?.stains)for(const b of document.querySelectorAll('.stains button'))
    b.setAttribute('aria-pressed',String(b.dataset.stain===value));
  if(c){
    $('caseTitle').textContent=c.name+(c.detail?' · '+c.detail:'');
    const [first,other]=comparisonPairs.get(caseView)||[];
    $('showCase').textContent=first?.short||'Pathology';
    $('showCase').setAttribute('aria-pressed',String(id===(first||c).id));
    $('showOther').hidden=!other;
    $('showOther').textContent=other?.short||'';
    $('showOther').setAttribute('aria-pressed',String(id===other?.id));
    $('showNormal').setAttribute('aria-pressed',String(!id));
    $('quickCase').textContent=id?c.short+' ⇄':'Normal ⇄';
    $('quickCase').title=id?'Compare with normal tissue':'Show '+c.name;
    $('quickCase').setAttribute('aria-label',$('quickCase').title)}
  const different=pathology!==id;
  if(!different&&stain===value)return;
  const method=value==='polarized'?'polarized Congo red':value?'Congo red':'H&E';
  cv.setAttribute('aria-label','Virtual slide: human whole mount, '+method);
  $('model').textContent=value?'Simulated '+method+'.':'H&E teaching model.';
  stain=value;pathology=id;wanted=[];nextUp=null;
  if(different){lastPoint=null;clearInspection()}
  setPins();dirty=true;
  if(restoringLink)return;
  if(different)buildMini();
  $('switching').textContent='Loading '+(!different?method:id?'pathology':'normal tissue')+'…';
  $('switching').hidden=false;
  where(true)
}
