// Public links use the case and finding (or tour and stop) as their durable
// address. A free view adds a centre in mm and an objective, never device
// pixels. Keep the route when exploring so that Next and Normal still work.
const caseLinks=new Map(cases.map(c=>[c.id,c]));
const routeLinks=new Map();
function routeKey(name){return name.toLowerCase().replace(/[^a-z0-9]+/g,'-')}
let restoringLink=false,linkTimer=0,noticeTimer=0;
function notice(text){
  clearTimeout(noticeTimer);$('linkMessage').textContent=text;
  noticeTimer=setTimeout(()=>{$('linkMessage').textContent=''},2600)
}
// A stop is shareable even while a worker is locating it. Remember its
// actual framing on arrival. Opening the panel or comparing normal tissue
// must not turn a named stop into an exact field on a different screen.
let guidedVisit=-1,guidedFrame=null;
function rememberStop(){guidedFrame={st:tour[cur],...view}}
function framed(st,v){
  if(guidedVisit===goN)return true;
  if(st.home)return v.fit;
  const f=guidedFrame;
  return f?.st===st&&f.x===v.x&&f.y===v.y&&f.s===v.s
}
function viewFragment(){
  if(quiz.fragment())return quiz.fragment();
  const p=new URLSearchParams(),v=dest||view,st=tour[cur];
  const current=st&&planeOf(st)===plane&&(st.sex===undefined||st.sex===sex)&&(plane!==3||st.biopsy===biopsy.text);
  const guided=current&&framed(st,v);
  if(caseView){
    p.set('case',caseView.id);
    if(current)p.set('finding',st.id)
  }else if(own.touring()){
    for(const [key,value] of own.params())p.set(key,value);
    if(current)p.set('stop',cur+1)
  }else if(!browsing&&(current||tourChoice.value!=='basic')){
    p.set('tour',routeKey(tourChoice.value));
    if(current)p.set('stop',st.id)
  }
  if((caseView||current&&st.path)&&!pathology)p.set('normal','1');
  // An explicit H&E choice must survive reopening a stain-led finding.
  if(stain)p.set('stain',stain);
  else if(guided&&st.stain)p.set('stain','he');
  if(sex)p.set('sex','male');
  if(!labelsOn)p.set('labels','0');
  if(!lvOn)p.set('levels','0');
  if(!guided){
    if(plane||!v.fit||caseView||current)p.set('plane',PLN[section()].toLowerCase());
    if(biopsy){p.set('biopsy',biopsy.text);if(plane!==3)p.set('site','1')}
    if(v.fit){
      if(caseView||current)p.set('fit','1')
    }else{
      p.set('x',+((v.x/1000).toFixed(6)));
      p.set('y',+((v.y/1000).toFixed(6)));
      p.set('zoom',+((10/v.s).toPrecision(10)))
    }
  }
  const query=p.toString();
  return query?'#'+query:''
}
// The slide of a biopsy as a whole, whatever part of it is on view and whichever tour led there. The code on its label opens it.
function slideFragment(){
  const p=new URLSearchParams(),st=tour[cur],id=caseView?.id||pathology||(st?.biopsy===biopsy.text?st.path:'');
  if(id){p.set('case',id);if(!pathology)p.set('normal','1')}
  if(stain)p.set('stain',stain);
  if(biopsy.sex)p.set('sex','male');
  p.set('plane',PLN[biopsy.pl].toLowerCase());p.set('biopsy',biopsy.text);
  return '#'+p
}
// One history entry per page visit, even over a long tour or a pinch.
// Browsers may restrict replaceState for a local file or a sandboxed frame.
function updateLink(){
  own.follow();
  const hash=viewFragment();
  if(location.hash!==hash){
    try{history.replaceState(history.state,'',location.href.split('#')[0]+hash)}catch{}
  }
  return hash
}
// A link from one part of the slide to another takes the reader's settings
// along. Save the current field first so that Back returns to it.
function linkWithin(a,fields){
  const href=()=>{
    const p=new URLSearchParams(fields());
    if(sex)p.set('sex','male');
    if(!labelsOn)p.set('labels','0');
    if(!lvOn)p.set('levels','0');
    return '#'+p
  };
  a.href=href();
  a.onclick=()=>{stopFlight();updateLink();a.href=href()}
}
function scheduleLink(){
  if(restoringLink)return;
  clearTimeout(linkTimer);
  // A new fragment is visible before its hashchange event runs. A pending
  // write from the last stain or view must leave that navigation alone.
  const from=location.hash;
  linkTimer=setTimeout(()=>{if(!flight&&!pts.size&&location.hash===from)updateLink()},250)
}
function shareAddress(url,hash){
  // Never put a private file path on the clipboard.
  const base=url.protocol==='file:'?'https://www.drdoubleb.com/histosapiens/':url.href.split('#')[0];
  return base+hash
}
// Where the browser blocks the clipboard, select the link for copying by hand.
async function copyAddress(url){
  try{await navigator.clipboard.writeText(url);return true}
  catch{
    const input=$('linkText');input.value=url;
    $('linkDialog').showModal();input.focus();input.select();return false
  }
}
$('copyLink').onclick=async()=>{
  if(await copyAddress(shareAddress(location,updateLink())))notice('Link copied')
};

// Resolve through the same catalogue and routes used by search. Hash values
// can only select known entries. Apply the destination before requesting any
// tiles, so a sagittal link need not initialize the entire coronal anatomy.
function restoreLink(){
  clearTimeout(linkTimer);
  const p=new URLSearchParams(location.hash.slice(1)),c=caseLinks.get(p.get('case'));
  const coords=['x','y','zoom'],hasField=coords.every(key=>p.get(key)?.trim());
  const x=Number(p.get('x')),y=Number(p.get('y')),z=Number(p.get('zoom'));
  const field=hasField&&[x,y,z].every(Number.isFinite)&&z>0;
  const fit=p.get('fit')==='1',id=p.get(c?'finding':'stop'),taken=readSamples(p.get('biopsy'));
  restoringLink=true;
  clearInspection();clearSearch();own.shut();
  if(small())document.body.classList.add('bare');
  // A tour of the reader's own holds its stops in the link and counts them from 1.
  const listed=!c&&p.get('tour')==='own'?own.read(p):'';
  tourChoice.value=listed||routeLinks.get(p.get('tour'))||(id&&!c?'extended':'basic');
  selectRoute(false,c);
  const i=listed?Math.min(tour.length,Math.max(1,parseInt(id)||1))-1:id?tour.findIndex(st=>st.id===id):-1;
  // A case by itself opens at the first finding. Exact coordinates can
  // stand alone, or keep a selected finding as context for navigation.
  const k=i<0&&c&&!field&&!fit&&!taken?0:i,st=tour[k],guided=st&&!field&&!fit&&!taken;
  const path=c?.id||st?.path||'',normal=p.has('normal')||!guided||!st.normal?p.get('normal')==='1':true;
  const pl=PLN.indexOf((p.get('plane')||'').toUpperCase());
  const sx=p.get('sex')==='male'?1:0,required=st?.sex??c?.sex;
  const from=guided||pl<0?(st?.pl??c?.stops[0].pl??0):pl;
  // A named comparison uses the anatomy of its finding. An exact
  // normal view can also have been shared after a manual anatomy change.
  // A biopsy lies on a slide of its own. With site=1 the section shows where it was taken.
  const samples=guided?readSamples(st.biopsy):taken,anatomy=normal&&(!guided||p.has('sex'))?sx:(required??sx);
  biopsies.drop();setMode(anatomy,from);
  if(samples){
    biopsy=makeBiopsy(samples,from,anatomy);
    if(p.get('site')!=='1')biopsies.open(biopsy,null);else biopsies.refresh()
  }
  // A named finding supplies its stain only when the link leaves it
  // unspecified. Exact fields, including those kept for Next, stand alone.
  const mode=p.get('stain')??(guided?st.stain:'');
  cur=k;setSlideCase(normal?'':path,mode==='he'?'':mode||'');
  if(st)markStop();
  if(labelsOn!==(p.get('labels')!=='0'))toggleLabels();
  lvOn=p.get('levels')!=='0';
  const generation=goN;
  guidedFrame=null;
  if(guided)guidedVisit=generation;
  if(field){
    Object.assign(view,{x:x*1000,y:y*1000,s:10/z,fit:false});clampView()
  }else if(samples&&!fit){
    Object.assign(view,plane!==3?biopsies.siteFrame(biopsy):guided?stopFrame(st):biopsies.frame(biopsy));
    if(guided)rememberStop()
  }else if(guided&&!st.home){
    const center=()=>{
      if(generation!==goN)return;
      Object.assign(view,{x:(st.fx??st.x)*1000,y:(st.fy??st.y)*1000,s:Math.max(finest(),stopScale(st)),fit:false});
      rememberStop();dirty=true
    };
    center();
    if(st.find&&st.fx===undefined)locate(st).then(center)
  }else fitNow();
  atStop=!!guided;
  restoringLink=false;
  if(!warmed.has(section())){warmed.add(section());setTimeout(locateAll,2500,section())}
  setPins();wanted=[];buildMini();where(true);dirty=true;own.follow();biopsies.refresh();
  // Whoever scans the code of a tour should see what the first stop is about.
  if(listed&&guided){own.arrived(st);showTitle(k);holdTitle()}
  if(p.has('case')&&!c)notice('Unknown case. Showing normal tissue.');
  else if(id&&i<0)notice(c?'Finding unavailable in this case.':'Tour stop unavailable.');
  else if(!field&&coords.some(key=>p.has(key)))notice('Invalid view coordinates ignored.');
  if(p.has('quiz'))quiz.restore(p)
}
addEventListener('hashchange',restoreLink);
