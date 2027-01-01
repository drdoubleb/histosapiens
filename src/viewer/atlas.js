// ---------- slide search ----------
// Two sets of additional destinations. Each row holds the name, region, x and y in mm,
// field width in µm, plane, sex (-1 for either), expected organ or part, and other names.
// tools/landmarks.js checks these against the same engine used by the slide.
const [organs,details]=landmarks;
const folds=organs.filter(row=>row[1]==='Cerebral cortex');
// A chord or nodal artery is much narrower than the field that shows
// what it connects. Probe these pins across the usual change of scale.
const smallCardiac=organs.filter(r=>r[0]==='Sinus node artery'||r[0]==='Bundle of His');
const regionalPart=/^(?:Papillary muscle|Chorda tendinea|Supraventricular crest|Aortomitral curtain|Central fibrous body|Taenia coli|Pyloric sphincter|Peyer.s patch)$/;
const regionalDetails=details.filter(r=>regionalPart.test(r[7]));
const search=$('search'),finder=$('finder'),results=$('results'),panel=$('side');
const resultPageSize=24;
let index,matches=[],active=-1,pageStart=0;

function fold(s){
  return s.toLowerCase().normalize('NFD').replace(/[\u0300-\u036f]/g,'')
    .replace(/(?:œ|oe)(?=sophag|liac|dema)/g,'e').replace(/(?:æ|ae)(?=m|c|t)/g,'e')
    .replace(/fibres?/g,'fiber').replace(/centre/g,'center').replace(/tumour/g,'tumor').replace(/grey/g,'gray').replace(/'s\b|’s\b/g,'')
    .replace(/[^a-z0-9]+/g,' ').trim()
}
// The short tour captions often assume the reader knows the parent organ.
const keywords={
  'Whole mount':'whole body overview',
  'Follicular epithelium':'thyroid follicle thyrocytes follicular cells',
  'Purkinje cells':'cerebellum neuron brain',
  'Cerebral cortex':'brain grey matter CNS', 'Cortical layers':'cerebral cortex brain',
  'Organ of Corti':'ear cochlea hearing',
  'Pharyngeal tonsil':'adenoid adenoids nasopharynx Waldeyer ring', 'Lingual tonsil':'tongue base Waldeyer ring',
  'Respiratory epithelium':'trachea cilia pseudostratified columnar',
  'Alveolar septum':'lung alveoli gas exchange', 'Bronchial tree':'lungs airway',
  'Sinoatrial node':'SA node sinus node pacemaker right atrium cardiac conduction heart',
  'Atrioventricular node':'AV node AVN atrioventricular conduction compact node heart',
  'Left ventricular outflow tract':'LVOT sagittal heart mitral valve aortic root aortomitral continuity',
  'Myocardium':'heart muscle cardiomyocytes cardiac muscle',
  'Muscular artery':'blood vessel tunica media', 'Femoral artery and vein':'blood vessels',
  'Glomerulus':'kidney nephron renal corpuscle glomeruli',
  'Kidney':'renal cortex renal pelvis renal medulla',
  'Glomerulus on EM':'electron microscopy ultrastructure podocyte foot processes kidney',
  'Filtration barrier':'glomerulus electron microscopy EM ultrastructure kidney glomerular basement membrane GBM podocyte foot process pedicel slit diaphragm fenestrated endothelium fenestrae',
  'Urinary pole':'kidney nephron glomerulus', 'Juxtaglomerular apparatus':'kidney nephron JGA',
  'Loop of Henle':'kidney nephron renal medulla', 'Renal papilla':'kidney collecting ducts',
  'Portal triad':'liver hepatic portal tract venule arteriole bile duct',
  'Pancreas':'endocrine islets of Langerhans acini exocrine',
  'Pylorus':'pyloroduodenal junction pyloric canal gastric outlet sphincter',
  "Peyer's patch":'Peyer patches aggregated lymphoid follicles GALT terminal ileum',
  'Visceral branches of the aorta':'celiac trunk coeliac artery mesenteric arteries',
  'Superior mesenteric artery':'SMA midgut origin',
  'Transverse colon':'taeniae coli teniae mesocolon longitudinal muscle',
  'Hepatocytes':'liver cells hepatic', 'Villus at high power':'small intestine enterocytes',
  'Paneth cells':'small intestine crypts', 'Colon':'large intestine bowel',
  'Ureteropelvic junction':'UPJ PUJ pelviureteric junction kidney renal pelvis',
  'Iliac bifurcation':'pelvis external internal iliac arteries pelvic brim',
  'Pelvic floor':'pelvic diaphragm levator ani ischiorectal fossa',
  'Growing ovarian follicles':'folliculogenesis primordial primary preantral ovary',
  'Spermatic cord':'pampiniform plexus testicular artery cremaster',
  'Bulbourethral gland':'Cowper glands duct bulbo urethral',
  'Cervical squamocolumnar junction':'SCJ transformation zone ectocervix endocervix external os',
  'Female urethra':'striated muscle sphincter urinary meatus',
  'Oocyte':'ovary egg', 'Spermatogenesis':'testis testes', 'Spermiogenesis':'testis sperm',
  'Muscle spindle':'skeletal muscle proprioceptor intrafusal nuclear bag chain fibres',
  'Skeletal muscle':'striation striated muscle myofiber quadriceps vastus lateralis',
  'Skeletal muscle, cut across':'cross section transverse striated myofiber quadriceps vastus lateralis thigh muscle biopsy epimysium',
  'Muscle fascicle':'fasciculus perimysium skeletal muscle vastus lateralis cross section',
  'Muscle fibers, cut across':'myofiber polygonal endomysium capillaries myonuclei skeletal muscle cross section',
  'Muscle spindle, cut across':'skeletal muscle proprioceptor intrafusal nuclear bag chain fibers cross section',
  'Leg muscles':'calf peroneus fibularis soleus',
  'Radial nerve':'upper arm peripheral nerve radial collateral artery',
  'Thigh muscles':'quadriceps femoris adductor magnus',
  'Proximal tibiofibular joint':'knee articulation fibular head',
  'Fused sacrum':'sacral spine vertebrae',
  'Pubic symphysis':'symphysis pubis pelvis',
  'Retina':'eye rods cones', 'Lens':'eye', 'Cornea':'eye', 'Ciliary body':'eye',
  'Optic disc':'eye retina blind spot', 'Eyelash':'eyelid hair follicle',
  'Ventral horn':'spinal cord anterior horn grey matter', 'Spinal cord':'CNS',
  "Hassall's corpuscle":'thymus', 'Hair bulb':'skin hair follicle',
  'Skin':'integument epidermis dermis keratinocyte thin skin',
  'Scalp':'pilosebaceous unit terminal hair follicle',
  'Sebaceous gland':'skin sebocyte holocrine secretion',
  'Granular layer':'skin thick epidermis stratum granulosum lucidum',
  'Eccrine gland in thin skin':'sweat duct merocrine acrosyringium',
  'Apocrine duct':'skin sweat gland axilla axillary',
  'Meissner corpuscle':'skin tactile mechanoreceptor light touch sensory receptor',
  'Pacinian corpuscle':'skin lamellated corpuscle mechanoreceptor vibration pressure sensory receptor',
  'Cutaneous nerve':'skin subcutaneous fat subcutis hypodermis',
  'Gastroesophageal junction':'esophagus stomach GEJ'
};
function searchTerms(q){
  return q?q.split(' ').map(w=>w.length>3?w.replace(/s$/,''):w):[]
}
function catalogue(){
  const entries=[];
  function add(t,s,pl,sx,aliases,stop,kind,row,disease,site){
    const section=['Coronal','Sagittal','Transverse'][pl]+(sx===-1?'':' · '+(sx?'Male':'Female'));
    const name=fold(t),other=fold(aliases);
    entries.push({t,s,section,pl,sx,stop,row,disease,site,kind,name,other,words:' '+fold([t,s,aliases,section,kind].join(' '))})
  }
  STOPS.forEach((st,i)=>add(st.t,st.s,st.pl|0,st.sex??-1,(st.find||'')+' '+(keywords[st.t]||''),i,'Tour '+(i+1)));
  for(const set of [organs,details])for(const row of set){
    const [t,s,x,y,w,pl,sx,part,aliases]=row;
    add(t,s,pl,sx,part+' '+aliases,null,set===organs?'Anatomy':'Histology',row)
  }
  biopsyStops.forEach((st,i)=>{add(st.t,st.s,st.pl|0,st.sex??-1,'biopsy specimen '+biopsyNames[st.biopsy.split('_')[0]]+' '+(caseLinks.get(st.path)?.name||''),null,'Biopsy',null);entries.at(-1).taken=i});
  for(const c of cases){
    const first=c.stops[0];
    add(c.name,c.summary||c.detail||c.system,first.pl|0,first.sex??-1,c.aliases,null,'Pathology',null,c,0);
    c.stops.forEach((st,i)=>add(st.t,st.s,st.pl|0,st.sex??-1,c.name+' '+c.short,null,c.short,null,c,i))
  }
  return entries
}
function findEntries(value){
  if(!index)index=catalogue();
  if(/^#?\d+$/.test(value))return index.filter(e=>e.stop!==null&&e.stop+1===Number(value.replace('#','')));
  const q=fold(value);
  if(!q)return [];
  const terms=searchTerms(q),hits=[];
  const has=(s,t)=>(' '+s).includes(' '+t);
  for(const entry of index){
    const {name,other,words,pl,sx,stop}=entry;
    // Match whole words and prefixes, so "male" cannot match "female".
    if(!terms.every(t=>words.includes(' '+t)))continue;
    const whole=s=>(' '+s+' ').includes(' '+q+' ');
    let score=name===q?100:whole(name)?85:whole(other)?70:name.startsWith(q)?65:
      has(name,q)?60:terms.every(t=>has(name,t))?55:has(other,q)?45:0;
    for(const term of terms)score+=has(name,term)?5:has(other,term)?3:0;
    if(pl===plane)score+=2;
    if(sx===-1||sx===sex)score++;
    if(stop!==null)score+=0.5;
    // An exact abbreviation (PMF) outranks one inside a longer alias (pre-PMF).
    if(entry.kind==='Pathology')score+=fold(entry.disease.short||'')===q?8:4;
    // Rank a named syndrome ahead of its components, but prefer the
    // standalone lesion when the same finding appears on both routes.
    if(entry.disease?.members)score+=entry.kind==='Pathology'?3:-0.5;
    hits.push({entry,score})
  }
  return hits.sort((a,b)=>b.score-a.score).map(hit=>hit.entry)
}
// Keep only one page of options mounted. Selection and ARIA positions use
// absolute indices so the arrow keys can cross a page boundary or wrap.
function resultPage(start){
  pageStart=start;results.replaceChildren();
  const end=Math.min(matches.length,start+resultPageSize);
  const paged=matches.length>resultPageSize;
  $('resultPages').hidden=!paged;
  $('prevResults').disabled=start===0;$('nextResults').disabled=end===matches.length;
  $('listTitle').textContent=(paged?(start+1)+'–'+end+' of ':'')+matches.length+' result'+(matches.length===1?'':'s');
  for(let i=start;i<end;i++){
    const {t,s,section,kind,disease}=matches[i];
    const el=document.createElement('div');el.id='hit'+i;el.setAttribute('role','option');
    el.setAttribute('aria-selected','false');
    el.setAttribute('aria-posinset',i+1);el.setAttribute('aria-setsize',matches.length);
    const name=document.createElement('strong'),region=document.createElement('small'),note=document.createElement('small');
    name.textContent=t;region.className='region';
    region.textContent=section+' · '+(!disease?kind:kind==='Pathology'?'Pathology case':'Finding · '+kind);
    note.textContent=t.endsWith(' (projected)')?s+' · Shown from beside the midline. See the transverse section for its position.':s;
    el.append(name,region,note);results.appendChild(el);
    el.addEventListener('click',()=>visit(i))
  }
  results.scrollTop=0
}
function selectMatch(i){
  if(active>=0)results.children[active-pageStart].setAttribute('aria-selected','false');
  const start=Math.floor(i/resultPageSize)*resultPageSize;
  if(start!==pageStart)resultPage(start);
  active=i;
  const el=results.children[i-pageStart];
  el.setAttribute('aria-selected','true');
  search.setAttribute('aria-activedescendant',el.id);
  el.scrollIntoView({block:'nearest'})
}
function listMatches(){
  const query=search.value.trim();
  matches=query?findEntries(query):[];
  active=-1;search.removeAttribute('aria-activedescendant');
  results.hidden=!query;
  panel.classList.toggle('searching',!!query);
  search.setAttribute('aria-expanded',String(!!query));
  $('tourhead').hidden=!query&&browsing;
  resultPage(0);
  if(!query)$('listTitle').textContent=caseView?'Findings':'Tour';
  else if(matches.length)selectMatch(0);
  else{
    const tip=document.createElement('div');tip.className='empty';
    tip.textContent='No matches. Try an organ, tissue or cell, such as kidney, aorta or goblet cell.';
    results.appendChild(tip)
  }
}
$('prevResults').onclick=()=>{selectMatch(pageStart-resultPageSize);search.focus()};
$('nextResults').onclick=()=>{selectMatch(pageStart+resultPageSize);search.focus()};
function openSearch(){
  own.shut();
  if(bare())togglePanel();
  $('sections').hidden=true;finder.hidden=false;
  $('searchToggle').setAttribute('aria-expanded','true');
  search.focus();search.select()
}
function clearSearch(){
  search.value='';listMatches();
  finder.hidden=true;$('sections').hidden=false;
  $('searchToggle').setAttribute('aria-expanded','false')
}
function closeSearch(){clearSearch();$('searchToggle').focus()}
$('searchToggle').addEventListener('click',openSearch);
function shortFlight(){if(flight)flight.ms=Math.min(flight.ms,1200)}
// A fine ring makes even a single cell easy to find when annotations are off.
// Wait for its field to arrive, then leave the centre unobstructed.
let focusPending=false,focusTimer=0;
function resetFocus(){
  if(search.placeholder==='Search the slide')return;
  focusPending=false;clearTimeout(focusTimer);$('target').hidden=true;
  search.placeholder='Search the slide'
}
function markFocus(){
  focusPending=false;$('target').hidden=false;
  focusTimer=setTimeout(()=>{$('target').hidden=true},2200)
}
function visit(i){
  const hit=matches[i];if(!hit)return;
  stopFlight();search.blur();clearSearch();
  if(small())document.body.classList.add('bare');
  if(hit.disease){openCase(hit.disease,hit.site);return}
  if(hit.taken!==undefined){tourChoice.value='biopsies';selectRoute(false);go(hit.taken,null,false,true);return}
  let target=hit.row;
  if(hit.stop!==null){
    const st=STOPS[hit.stop];
    if(!caseView||st.path||st.home){
      tourChoice.value='extended';selectRoute(false);
      go(hit.stop,null,false,true);return}
    // Looking up an organ during a case keeps the disease active.
    // A normal cell may have been replaced, so use its usual location.
    target=[st.t,st.s,st.fx??st.x,st.fy??st.y,st.w,st.pl|0,st.sex??-1]
  }
  if(browsing)selectRoute(false);
  // A free-standing landmark does not become a new stop in the numbered tour.
  if(cur>=0)tour[cur].el.setAttribute('aria-current','false');
  cur=-1;nextUp=null;$('count').textContent='–';
  if(!caseView)setSlideCase('');
  const [,,x,y,w,pl,sx]=target;
  setMode(sx===-1?sex:sx,pl);
  search.placeholder=hit.t;
  flyTo(x*1000,y*1000,stopScale({w}),()=>{where(true);focusPending=true});shortFlight()
}
search.addEventListener('focus',()=>{clearInspection();setPlay(false)});
search.addEventListener('input',listMatches);
search.addEventListener('keydown',e=>{
  if(e.isComposing)return;
  if(e.key==='Escape'){e.preventDefault();closeSearch()}
  else if(matches.length){
    if(e.key==='Enter'){e.preventDefault();visit(active)}
    else if(e.key==='PageDown'||e.key==='PageUp'){
      e.preventDefault();selectMatch(Math.max(0,Math.min(matches.length-1,active+(e.key==='PageDown'?resultPageSize:-resultPageSize))))}
    else if(e.key==='ArrowDown'||e.key==='ArrowUp'){
      e.preventDefault();selectMatch((active+(e.key==='ArrowDown'?1:-1)+matches.length)%matches.length)}
  }
});
$('clearSearch').addEventListener('click',closeSearch);
// Keep results within reach when the on-screen keyboard shrinks the visual viewport.
if(window.visualViewport){
  const available=()=>{
    panel.style.setProperty('--available',Math.max(0,visualViewport.height-18)+'px');
    panel.classList.toggle('compact',visualViewport.height<500)
  };
  visualViewport.addEventListener('resize',available);available()
}

// ---------- tissue at one point ----------
// Hover follows the mouse in screen pixels. A pin stays on the same tissue
// in slide coordinates while the user pans or changes scale.
const inspect=$('inspect'),card=$('inspectCard');
let previewTimer=0,previewReady=false;
function slidePoint(x,y){return [view.x+(x-W/2)*view.s,view.y+(y-H/2)*view.s]}
function pauseInspection(){
  clearTimeout(previewTimer);previewReady=false;hover=null;
  if(!inspect.hidden){inspect.hidden=true;maskAnnotations()}
}
function clearInspection(){spot=null;pauseInspection();whereSoon()}
$('dismissInspect').addEventListener('click',clearInspection);
function previewAt(x,y){
  pauseInspection();hover=[x,y];whereSoon();
  if(labelsOn)previewTimer=setTimeout(()=>{previewReady=true;where()},150)
}
function pinAt(x,y){
  if(asking)return quiz.click(x,y);
  const p=slidePoint(x,y);
  if(spot&&Math.hypot(p[0]-spot[0],p[1]-spot[1])<=5*view.s){clearInspection();return}
  spot=p;where(true)
}
const overlaps=(a,b)=>a.left<b.right+5&&a.right>b.left-5&&a.top<b.bottom+5&&a.bottom>b.top-5;
// Keep the layout steady. The inspection card and tour title only mask
// overlapping labels, even while the title is fading out.
function maskAnnotations(){
  if(!annotations.childElementCount)return;
  let box,title;
  if(!inspect.hidden){
    const {left:x,top:y}=inspect.getBoundingClientRect(),r=card.getBoundingClientRect();
    box={left:Math.min(r.left,x-6),right:Math.max(r.right,x+6),top:Math.min(r.top,y-6),bottom:Math.max(r.bottom,y+6)}
  }
  if(titleEl.classList.contains('on')||+getComputedStyle(titleEl).opacity){
    // Cover the full 10 px of travel, independent of the current transform.
    const {offsetLeft:x,offsetTop:y,offsetWidth:w,offsetHeight:h}=titleEl;
    title={left:x,right:x+w,top:y-10,bottom:y+h}
  }
  for(const g of annotations.children){
    const r=(box||title)&&g.getBoundingClientRect();
    const hide=title&&overlaps(title,r)||box&&(g.textContent===$('inspectPart').textContent||overlaps(box,r));
    g.style.visibility=hide?'hidden':''
  }
}
const labelObstacles='#side,#hide,#quickLabels,#quickCase,#quickStain,#quickStains,#hud,#shareCorner,#mini,#where,#biopsyBar,#title.on,#lv button:not([hidden])';
function captionPosition(x,y,w,h){
  const controls=[...document.querySelectorAll(labelObstacles)]
    .map(el=>el.getBoundingClientRect()).filter(r=>r.width&&r.height);
  // Prefer a short leader above the point, clear of the fingertip. In a
  // crowded field also try the edges of the surrounding controls.
  const gap=spot?36:24;
  const cols=[x-w/2,x+gap,x-w-gap],rows=[y-gap-h,y+gap,y-h/2,8,H-h-8];
  for(const r of controls){
    cols.push(r.right+8,r.left-w-8);
    rows.push(r.bottom+8,r.top-h-8)
  }
  let best=Infinity,fit;
  for(const t of rows)for(const l of cols){
    const left=Math.max(8,Math.min(W-w-8,l)),top=Math.max(8,Math.min(H-h-8,t));
    const dx=Math.abs(x-left-w/2),dy=Math.abs(y-top-h/2);
    if(dx<w/2+12&&dy<h/2+12)continue;
    const cost=dx+dy+(dy<h/2+gap?80:0)+(top>y?12:0);
    if(cost<best&&!controls.some(r=>overlaps(r,{left,top,right:left+w,bottom:top+h}))){
      best=cost;fit=[left-x,top-y]
    }
  }
  return fit
}
function showInspection(parent,part,projected){
  const [x,y]=spot?[W/2+(spot[0]-view.x)/view.s,H/2+(spot[1]-view.y)/view.s]:hover;
  if(document.elementFromPoint(x,y)!==cv){clearInspection();return}
  inspect.classList.toggle('pinned',!!spot);
  card.setAttribute('aria-live',spot?'polite':'off');
  $('inspectOrgan').textContent=[projected?'Projected':'',part?parent:''].filter(Boolean).join(' · ');
  $('inspectPart').textContent=part||parent;
  inspect.style.left=x+'px';inspect.style.top=y+'px';inspect.hidden=false;
  const w=card.offsetWidth,h=card.offsetHeight;
  const fit=captionPosition(x,y,w,h);
  if(!fit){inspect.hidden=true;spot=null;return}
  const [dx,dy]=fit,clamp=(v,limit)=>Math.max(8,Math.min(limit-8,v));
  card.style.left=dx+'px';card.style.top=dy+'px';
  const u=dx+clamp(-dx,w),v=dy+clamp(-dy,h),a=6/Math.hypot(u,v);
  $('leader').setAttribute('d','M'+u*a+' '+v*a+' L'+u+' '+v);
  maskAnnotations()
}

// ---------- on-slide labels ----------
const annotations=$('annotations');
let labelsOn=$('labelToggle').getAttribute('aria-pressed')==='true',labelView='',labelTimer=0,labelGeneration=0;
function toggleLabels(){
  labelsOn=!labelsOn;
  clearInspection();
  for(const id of ['labelToggle','quickLabels'])$(id).setAttribute('aria-pressed',String(labelsOn));
  if(small()&&!bare())togglePanel();
  updateAnnotations();scheduleLink()
}
for(const id of ['labelToggle','quickLabels'])$(id).addEventListener('click',toggleLabels);
function updateAnnotations(){
  if(focusPending&&!missing)markFocus();
  if(!labelsOn&&!labelView)return;
  // Wait for a stationary field and its tiles. A new field invalidates both queued work
  // and a worker reply already in transit, even on a round trip to the same position.
  const ready=labelsOn&&!asking&&!flight&&!pts.size&&!missing&&(!small()||bare())&&!biopsies.armed()&&!biopsies.lifting()&&
    !(lvOn&&atStop&&tour[cur].nodes);
  const key=ready?[view.x,view.y,view.s,dpr,W,H,plane===3?biopsy.text:plane,sex,renderPath,labelStain,bare(),lvOn].join('/'):'';
  if(key===labelView)return;
  labelView=key;
  const generation=++labelGeneration;
  clearTimeout(labelTimer);annotations.setAttribute('hidden','');annotations.replaceChildren();
  if(ready)labelTimer=setTimeout(()=>sampleField(generation),160)
}
// With reduced motion the class change is the entire transition.
new MutationObserver(maskAnnotations).observe(titleEl,{attributes:true,attributeFilter:['class']});
for(const event of ['transitionend','transitioncancel'])titleEl.addEventListener(event,e=>{
  if(e.propertyName==='opacity')maskAnnotations()
});

// Probe inside the glass, including tiny features which a regular grid can miss.
// Identify tissue at the displayed tile resolution. Only the mapped folds
// also carry a regional name, checked against the tissue before placement.
async function sampleField(generation){
  const s=view.s,px=P0/2**levelFor(s/dpr,0),points=[],samples=[];
  const left=Math.max(8,W/2+((plane===3?20.5:SL.x0)*1000-view.x)/s),right=Math.min(W-8,W/2+(SL.x1*1000-view.x)/s);
  const top=Math.max(8,H/2+((plane===3?SL.y0:SL.y0+250*labelScale())*1000-view.y)/s),bottom=Math.min(H-8,H/2+(SL.y1*1000-view.y)/s);
  if(left>=right||top>=bottom)return;
  function add(x,y,priority=0,foldName,finding){
    const u=W/2+(x-view.x)/s,v=H/2+(y-view.y)/s;
    if(u<left||u>right||v<top||v>bottom)return;
    // A search can put this landmark exactly at the centre. Sample once
    // so that a generic organ pin cannot cover the named fold.
    if(foldName&&points[0]?.priority===3&&Math.hypot(x-view.x,y-view.y)<0.01){
      points[0].foldName=foldName;return
    }
    points.push({x:u,y:v,priority,foldName,finding});samples.push(x,y)
  }
  add(view.x,view.y,view.fit?0:3);
  // A fold is identifiable at its mapped point, not from the layer alone.
  // Keep these pins off the whole mount and out of cellular fields.
  if(s>=9&&s<=175)for(const [name,,x,y,,pl] of folds){
    if(pl===plane)add(x*1000,y*1000,2,name)
  }
  for(const [,region,x,y,w,pl,sx] of s>35?organs:details){
    if(region==='Cerebral cortex')continue;
    if(pl===plane&&(sx===-1||sx===sex)&&w>=s*8)add(x*1000,y*1000,2)
  }
  if(s>=3&&s<=100)for(const [,,x,y,w,pl] of s>35?regionalDetails:smallCardiac){
    if(pl===plane&&w>=s*8)add(x*1000,y*1000,2)
  }
  if(s<=100)for(const st of STOPS){
    if(!st.home&&(st.pl|0)===plane&&(st.sex===undefined||st.sex===sex)&&st.w>s*15)
      add((st.fx??st.x)*1000,(st.fy??st.y)*1000,1)
  }
  const specimen=pathology?caseLinks.get(pathology):renderPath?caseView:null;
  if(specimen)for(let st of specimen.stops){
    if((st.pl|0)!==section()||st.sex!==undefined&&st.sex!==sex)continue;
    // On a biopsy, only the findings that it holds
    if(plane===3){const at=toSlide(biopsy,...st.at||[st.x,st.y]);if(!at)continue;st={...st,x:at[0],y:at[1],at:null}}
    // At low power use the coordinates of the finding, even when the
    // affected cells are too small for the organ rendering to show them.
    // The label can point at a structure to one side of the view.
    if(pathology&&s>=15&&st.site){const [x,y]=st.at||[st.x,st.y];add(x*1000,y*1000,4,null,st.site)}
    else if(st.w>s*4)add(st.x*1000,st.y*1000,2)
  }
  const cols=small()?13:21,rows=small()?17:16;
  for(let i=0;i<rows;i++)for(let j=0;j<cols;j++){
    const x=left+(j+(i%2?0.7:0.3))*(right-left)/cols,y=top+(i+0.5)*(bottom-top)/rows;
    add(view.x+(x-W/2)*s,view.y+(y-H/2)*s)
  }
  if(!samples.length)return;
  // No workers available? Yield between small batches on the main thread.
  const tissues=[],step=workers.some(w=>!w.dead)?samples.length:64;
  for(let i=0;i<samples.length;i+=step){
    if(i)await new Promise(resolve=>setTimeout(resolve,0));
    if(generation!==labelGeneration)return;
    const reply=await ask({samples:step===samples.length?samples:samples.slice(i,i+step),px,sex,plane,stain:labelStain});
    if(generation!==labelGeneration)return;
    tissues.push(...reply.samples)
  }
  drawAnnotations(points,tissues,s)
}

// Some named regions span millimetres and are already clear in the organ view.
const largeRegion=/^(?:Renal (?:cortex|medulla|pelvis|papilla)|Minor calyx|Vitreous body|(?:Anterior|Posterior) chamber|Myocardium|White matter|Grey matter|Corpus callosum|Cerebellar cortex|Adrenal (?:cortex|medulla))\b/;
const principal=/^(Cerebrum|Cerebellum|Brain|Heart|Liver|Kidney|Spleen|Stomach|(?:Left |Right )?lung|Uterus|Placenta|Femur|Tibia|Humerus|Urinary bladder|Spinal cord|Eye|Pancreas|Pons|Medulla oblongata|Midbrain)$/i;
const generic=/^(?:Glass|Background|Lumen|Blood|Stroma|Fat|Adipose tissue|Loose connective tissue|Connective tissue|Skeletal muscle|Body wall|Skin|Subcutis|Fascia|White matter|Grey matter)$/i;
// A pin can name a space itself. Its surrounding organ, epithelium or cells
// must be pinned to visible tissue instead, even at overview magnifications.
const namedSpace=/\b(?:lumen|cavity|space|fissure|ventricle|chamber|alveoli|gastric pit|renal pelvis|calyx)\b/i;
function candidates(points,tissues,s){
  const groups=new Map(),overview=s>100,close=s<=3;
  const focus=points[0]?.priority===3?tissues[0][0].split(' · ')[0]:'';
  for(let i=0;i<points.length;i++){
    const [organ,part,clear,projected]=tissues[i],p=points[i];
    // Reject a generic lumen before a fallback can rename it after its wall.
    if(p.finding){
      groups.set(p.finding,{name:p.finding,pts:[p],x:p.x,y:p.y,best:4,local:true,finding:true});
      continue
    }
    if(!organ||organ==='Glass'||part==='Lumen')continue;
    const root=organ.split(' · ')[0];
    // Between whole organs and cells, prefer named regions and layers. Do not call
    // out individual cells when their profiles are only a pixel or two across.
    const region=part&&!generic.test(part)&&!/(cell|cyte|blast|nucle(us|i)|capillary|leukocyte|macrophage|neuron)\b/i.test(part);
    const local=root===focus;
    const usePart=part&&!(part==='Blood'&&root==='Pulmonary artery')&&
      (close||region&&(s<15||s<=100&&(plane===2||regionalPart.test(part)))||local&&s<320&&largeRegion.test(part));
    // Keep the valve and atrium pins on native tissue. At low power
    // the mass already has its own finding pin at the teaching site.
    if(!usePart&&/^(?:Fibroelastoma|Infective endocarditis|Cardiac myxoma) · /.test(part))continue;
    if(p.foldName){
      // Only label the groove over CSF and the gyrus over cortex.
      const groove=/sulcus|fissure/i.test(p.foldName);
      if(organ!=='Cerebrum'||(groove?part!=='Subarachnoid space':clear||!/^Layer |^Stripe of Gennari/.test(part)))continue
    }else if((clear||part==='Subarachnoid space')&&(!usePart||!namedSpace.test(part)))continue;
    // At regional scale the projected nucleus is the landmark. Keep
    // close-up cell names, with context supplied by the pointer readout.
    const pin=projected&&!overview&&(!close||part===projected);
    let name=pin?projected:p.foldName||(usePart?part:overview?root:organ);
    if(name.startsWith('Eye · '))name=name[6].toUpperCase()+name.slice(7);
    // Leave room for a leader to the central colony on a phone.
    if(small()&&name==='Infective endocarditis · bacterial colonies')name='Bacteria';
    if(!name||name==='Glass'||overview&&!usePart&&generic.test(name))continue;
    let group=groups.get(name);
    if(group?.finding)continue;
    if(!group){
      group={name,pts:[],x:0,y:0,best:0,local,projected:pin||projected===name};groups.set(name,group)}
    group.pts.push(p);group.x+=p.x;group.y+=p.y;
    group.best=Math.max(group.best,p.priority)
  }
  const rank=[];
  for(const group of groups.values()){
    const {name,pts,best}=group,n=pts.length;
    if(overview&&!best&&n<2)continue;
    // Choose a real point near the middle of the matches. The mean itself can
    // lie in empty space, e.g. between two kidneys or in the lumen of a duct.
    const cx=group.x/n,cy=group.y/n;
    for(const p of pts)p.cost=p.priority===3?-Infinity:Math.hypot(p.x-cx,p.y-cy)-p.priority*80;
    pts.sort((a,b)=>a.cost-b.cost);
    const major=overview&&principal.test(name);
    group.score=(group.finding?55:best===3?30:best*2)+Math.log2(n+1)+(major?9:0)
      +(overview&&/^(Cerebrum|Heart|Liver)$/.test(name)?5:0)+(group.local&&s>15?6:0)
      +(close&&/cell|cyte|blast|neuron|nucle/i.test(name)?3:0)-(generic.test(name)?6:0);
    // In a portal triad, prioritise the three profiles over the surrounding stroma.
    if(close&&group.local&&focus==='Liver'&&best===2&&/^(Bile duct|Hepatic arteriole|Portal venule)$/.test(name))group.score+=6;
    // At the sagittal aorta, make room for the short visceral origins.
    if(plane===1&&s>35&&s<=380&&focus==='Abdominal aorta'&&/^(Coeliac trunk|Superior mesenteric artery|Inferior mesenteric artery)$/.test(name))group.score+=18;
    rank.push(group)
  }
  return rank.sort((a,b)=>b.score-a.score)
}

function drawAnnotations(points,tissues,s){
  const boxes=[],pins=[],names=[];
  const mid=W/2+((SL.x0+SL.x1)*500-view.x)/s,slideTop=H/2+(SL.y0*1000-view.y)/s;
  const k=labelScale()*1000/s;
  if(plane===3)boxes.push({left:W/2-view.x/s,right:W/2+(20000-view.x)/s,top:slideTop,bottom:slideTop+25000/s},
    ...biopsies.badges().map(({x,y})=>({left:x-10,right:x+10,top:y-10,bottom:y+10})));
  else boxes.push({left:mid-300*k,right:mid+300*k,top:slideTop+20*k,bottom:slideTop+245*k});
  for(const [x,y] of biopsies.cutPoints())boxes.push({left:x-2,right:x+2,top:y-2,bottom:y+2});
  for(const el of document.querySelectorAll(labelObstacles)){
    if(el===titleEl)continue;
    const r=el.getBoundingClientRect();
    if(!r.width||!r.height)continue;
    // The pointer readout can grow and wrap after a new tissue name arrives.
    if(el.id==='where')boxes.push({left:0,right:W,top:Math.min(r.top,H-(small()?92:96)),bottom:H});
    else boxes.push(r)
  }
  const free=(l,t,r,b)=>l>6&&r<W-6&&t>6&&b<H-6&&
    !boxes.some(o=>o.left<r+6&&o.right>l-6&&o.top<b+6&&o.bottom>t-6);
  const limit=small()?3:s<=3?4:6;
  let balance=0;
  // Beside a biopsy there is bare glass. Captions go there if they can, and the tissue stays clear.
  const pieces=plane===3?biopsy.pieces.map(({seen:[l,t,r,b]})=>({left:W/2+(l*1000-view.x)/s,right:W/2+(r*1000-view.x)/s,top:H/2+(t*1000-view.y)/s,bottom:H/2+(b*1000-view.y)/s})):[];
  const svg=(tag,attrs,parent=annotations)=>{
    const el=document.createElementNS('http://www.w3.org/2000/svg',tag);
    for(const k in attrs)el.setAttribute(k,attrs[k]);
    parent.appendChild(el);return el
  };
  function place(name,width,{x,y},projected,finding){
    if(!free(x-5,y-5,x+5,y+5)||pins.some(p=>Math.hypot(p.x-x,p.y-y)<(small()?42:55)))return false;
    // Project outwards. Reserve the entire leader as well as its caption,
    // so another callout cannot cross it or hide its point of origin.
    const axis=view.fit?mid:W/2+(bare()?0:145);
    const piece=pieces.find(o=>x>o.left&&x<o.right&&y>o.top&&y<o.bottom);
    const dir=view.fit&&balance&&Math.abs(x-axis)<15?-Math.sign(balance):x<axis?-1:1,up=(piece?y-piece.top<piece.bottom-y:y<H/2)?-1:1;
    for(const beside of piece?[true,false]:[false])for(const side of [dir,-dir])for(const slope of [up,-up,0]){
      // On the whole mount, align captions just outside the glass when there is room.
      let end=x+side*(small()?(projected?22:38):58);
      if(view.fit&&!small()&&plane<2){
        const edge=mid+side*((SL.x1-SL.x0)*500/s+12);
        if((edge-end)*side>0&&Math.abs(edge-x)<180&&edge>width+10&&edge<W-width-10)end=edge
      }
      const height=projected?40:26,clear=beside&&(slope<0?piece.top:piece.bottom)+slope*(height/2+9);
      if(beside&&(!slope||Math.abs(clear-y)>150))continue;
      const cy=Math.round(beside?clear:y+slope*(small()?31:42)),left=Math.round(end-(side<0?width:0)),top=cy-height/2;
      if(beside&&pieces.some(o=>o.left<left+width&&o.right>left&&o.top<top+height&&o.bottom>top))continue;
      const box={left:Math.min(x-5,left),right:Math.max(x+5,left+width),top:Math.min(y-5,top),bottom:Math.max(y+5,top+height)};
      if(!free(box.left,box.top,box.right,box.bottom))continue;
      if(left<W/2+28&&left+width>W/2-28&&Math.abs(cy-H/2)<39)continue;
      const d='M'+x+' '+y+' L'+(end-side*13)+' '+cy+' H'+end;
      const group=svg('g',finding?{class:'finding'}:{});
      svg('path',{d,class:'halo'},group);svg('path',{d},group);
      svg('circle',{cx:x,cy:y,r:s<=3?2.6:3.5},group);
      svg('rect',{x:left,y:top,width,height,rx:7},group);
      const text=svg('text',{x:left+10,y:top+17.5},group);text.textContent=name;
      if(projected){
        svg('tspan',{x:left+10,dy:14,'font-size':11,class:'projected'},text).textContent=' Projected';
        name+=' (projected)'
      }
      boxes.push(box);pins.push({x,y});names.push(name);balance+=side;return true
    }
    return false
  }
  ctx.save();ctx.font='500 13px '+getComputedStyle(document.body).fontFamily;
  for(const {name,pts,projected,finding} of candidates(points,tissues,s)){
    // One lung is enough to orient a reader looking at the whole mount.
    if(s>500&&/ lung$/.test(name)&&names.some(n=>/ lung$/.test(n)))continue;
    // For paired structures, favour a pin on the less crowded side.
    if(view.fit&&balance)pts.sort((a,b)=>Math.sign(balance)*(Math.sign(a.x-mid)-Math.sign(b.x-mid)));
    const width=Math.ceil(ctx.measureText(name).width)+20;
    for(const p of pts)if(place(name,width,p,projected,finding))break;
    if(names.length===limit)break
  }
  ctx.restore();
  annotations.setAttribute('aria-label',names.join(', '));annotations.toggleAttribute('hidden',!names.length);
  maskAnnotations()
}
