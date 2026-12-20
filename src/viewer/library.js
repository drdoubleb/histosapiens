// The original tour remains the canonical numbering for # searches.
// Per-system routes reuse those stops. Each case supplies a route of its own.
const tourChoice=$('tourChoice'),systemChoice=$('systemChoice');
const comparisonGroups=new Map(),comparisonButtons=[$('showCase'),$('showOther')];
const stainNames={'':'H&E',congo:'Congo red',polarized:'Polarized Congo red',cd138:'CD138',kappa:'Kappa',lambda:'Lambda'};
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
  comparisonButtons.forEach((b,i)=>b.onclick=()=>compare(true,comparisonGroups.get(caseView)?.[i]));
  $('quickCase').onclick=()=>compare(!pathology);
  // Duplicate the available stains for the collapsed panel.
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

// Change the tissue without moving the camera. Related cases share finding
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
      const next=tour[cur];
      if(framed(old,view)&&old.x===next.x&&old.y===next.y&&old.w===next.w&&old.h===next.h)rememberStop()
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
  if(!c?.stains?.includes(value))value='';
  if(c?.stains)for(const b of document.querySelectorAll('.stains button')){
    const key=b.dataset.stain;
    b.hidden=!!key&&!c.stains.includes(key);
    b.setAttribute('aria-pressed',String(key===value))
  }
  if(c){
    $('caseTitle').textContent=c.name+(c.detail?' · '+c.detail:'');
    const choices=comparisonGroups.get(c)||[c];
    $('comparison').classList.toggle('multi',choices.length>2);
    comparisonButtons.forEach((b,i)=>{
      const item=choices[i];
      b.hidden=!item;
      b.dataset.compare=item?.id||'';
      b.textContent=!item?'':choices.length===1?'Pathology':item.compareLabel||item.short;
      b.title=item?.name||'';
      b.setAttribute('aria-pressed',String(id===item?.id))
    });
    $('showNormal').setAttribute('aria-pressed',String(!id));
    $('quickCase').textContent=id?c.short+' ⇄':'Normal ⇄';
    $('quickCase').title=id?'Compare with normal tissue':'Show '+c.name;
    $('quickCase').setAttribute('aria-label',$('quickCase').title)}
  const different=pathology!==id;
  if(!different&&stain===value)return;
  const method=stainNames[value];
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
