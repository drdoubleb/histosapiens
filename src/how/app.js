// ===== the page =====
// What the reader has chosen and changed. `values` are the sliders, and `codes` the text of each step as it stands in the
// editor. `good` is the last text that worked: it keeps drawing while an equation is half typed.
const state={recipe:null,preset:null,step:0,values:{},codes:[],good:[],drafts:{},error:null,dice:0,loose:null};
let shown={};                       // the slider values on screen, which glide from one condition to the next
const split={build:0.6,compare:0.5};// where the wipe stands while building, and beside the normal tissue at the end
let point=null,over=false;          // the place whose numbers the equations show, in µm
let playing=0,area=null;

const LONGEST_STEP=4000;            // characters
const last=()=>state.recipe.steps.length-1;
const el=(tag,props={},...kids)=>{const e=Object.assign(document.createElement(tag),props);e.append(...kids);return e};
const minus=s=>String(s).replace('-','−');

// ----- the recipes, made ready -----
for(const r of RECIPES){
  r.codes=r.steps.map(s=>s.code);
  r.normal={};r.about={};
  r.steps.forEach((s,step)=>{for(const n in s.sliders){
    const [value,min,max,by,label,unit]=s.sliders[n];
    r.normal[n]=value;r.about[n]={value,min,max,by,label,unit:unit||'',step}
  }});
  r.base=r.presets.find(p=>!p.set);
  r.patterns={...compile({steps:r.codes,sliders:r.normal,field:r.field}).sites,...r.sites}
}
// Another throw of the dice looks at a place far away in the same endless tissue.
const field=()=>({x:state.recipe.field.x+state.dice*76130,y:state.recipe.field.y+state.dice*41190});
function patterns(){
  const r=state.recipe,out={...r.patterns};
  for(const k in out)if(out[k].size)out[k]={...out[k],x:out[k].x+state.dice*76130,y:out[k].y+state.dice*41190};
  return out
}

// ----- from equations to pictures -----
const programs=new Map();
let serial=0;
function program(options){
  const id=JSON.stringify([state.recipe.id,state.dice,options]);
  if(!programs.has(id)){
    if(programs.size>300)programs.clear();
    const p=compile({sliders:state.recipe.normal,field:field(),sites:patterns(),...options});
    programs.set(id,{...p,key:++serial})
  }
  return programs.get(id)
}
const numbers=(p,values)=>p.names.map(n=>n===''?state.loose.value:values[n]);
// The picture after step k: what that step maps, or whatever has been stained so far in its final colors
function afterStep(k,values,codes,loose){
  // (A step drawn as a map gives way to the stained picture once the reader puts some stain in it.)
  const r=state.recipe;
  let show=/^\s*[HER]\s*[-+*/]?=/m.test(codes[k])?null:r.steps[k].show;
  const some=show?[...Array(k+1).keys()]:[...Array(Math.min(k,last()-1)+1).keys(),last()];
  let p;
  try{p=program({steps:codes,run:some,show,loose})}
  catch(e){   // An edit can take away what the map shows, or make the last step lean on one in between. Draw the finished tissue.
    if(!(e instanceof RecipeError))throw e;
    show=null;p=program({steps:codes,loose})
  }
  return {key:p.key,source:p.source,P:numbers(p,values),field:field(),show,kind:r.id+(show?'map':'')+some.length}
}
const changed=()=>state.good.some((c,k)=>c!==state.recipe.codes[k])||Object.keys(shown).some(n=>shown[n]!==state.recipe.normal[n])||!!state.loose;
let drawn=['',''];
function draw(fade){
  const k=state.step,end=k===last(),l=state.loose&&{step:state.loose.step,at:state.loose.at};
  const two=[afterStep(k,shown,state.good,l),end?afterStep(k,state.recipe.normal,state.recipe.codes):afterStep(last(),shown,state.good,l)];
  two.forEach((spec,i)=>{
    const id=spec.key+JSON.stringify([spec.P,spec.field]);
    if(id!==drawn[i]){drawn[i]=id;put(sides[i],spec,fade&&!i)}
  });
  divide();readout()
}
// The wipe. On the last step it compares a changed tissue with the normal one, if there is anything to compare.
function divide(){
  const end=state.step===last(),two=!end||changed(),at=playing?1:split[end?'compare':'build'],r=state.recipe,now=two?at:1;
  if(wipe!==now){wipe=now;compose();pump()}
  $('wipe').hidden=!two||!!playing;$('wipe').style.left=100*wipe+'%';
  $('wipe').setAttribute('aria-valuenow',Math.round(100*wipe));
  $('wipe').setAttribute('aria-label',end?'Divide between this version and '+r.base.name:'Divide between this step and the finished tissue');
  const mine=state.preset.name+(edits()?', changed':'');
  $('leftName').textContent=end?(two?mine:r.name+' · '+state.preset.name):state.step+1+' · '+r.steps[state.step].name;
  $('rightName').textContent=end?r.base.name:'Finished';
  $('rightName').hidden=!two||!!playing||wipe>0.93;
  $('leftName').hidden=wipe<0.07
}
const edits=()=>{
  const r=state.recipe,to={...r.normal,...state.preset.set};
  return Object.keys(to).filter(n=>state.values[n]!==to[n]).length+state.codes.filter((c,k)=>c!==r.codes[k]).length
};

// ----- numbers at a point -----
const short=v=>{
  if(!Number.isFinite(v))return '—';
  const a=Math.abs(v);
  return minus(a>=100?v.toFixed(0):a>=10?v.toFixed(1):a<0.005?'0':v.toFixed(2))
};
let probed=null;
function readout(){
  if(!area||!W)return;
  const k=state.step,rows=$('mirror').children;
  for(const r of rows)r.querySelector('b')?.remove();
  if(state.error)return;
  const at=point||home;
  let p;
  try{p=program({steps:state.good,run:[...Array(k+1).keys()],probe:true,loose:state.loose&&{step:state.loose.step,at:state.loose.at}})}catch{return}
  probed=kit.read(kit.runner(p),numbers(p,shown),field(),at.x,at.y,look.s,p.lines.length);
  p.lines.forEach((l,i)=>{
    if(l.step!==k)return;
    const row=rows[state.good[k].slice(0,l.at).split('\n').length-1],b=el('b');
    if(!row)return;
    if(l.kind==='cells'){
      const c=kit.tint(probed[i]);
      b.append(el('span',{style:'background:rgb('+c+')'}));b.title='The cell at this point'
    }else if(l.kind==='added'){b.textContent=(probed[i]>=0?'+':'')+short(probed[i]);b.className='added'}
    else b.textContent=short(probed[i]);
    row.prepend(b)
  })
}
function crosshair(){
  const c=$('cross'),at=point||home,x=(W/2+(at.x-look.x)/look.s)/ratio,y=(H/2+(at.y-look.y)/look.s)/ratio;
  c.hidden=over||!!playing||x<0||y<0||x>W/ratio||y>H/ratio;
  c.style.left=x+'px';c.style.top=y+'px'
}

// ----- the panel -----
function choose(id,preset,step){
  const r=RECIPES.find(r=>r.id===id)||RECIPES[0],other=r!==state.recipe;
  Object.assign(state,{recipe:r,preset:r.presets.find(p=>p.id===preset)||r.base,step:Math.min(step??state.step,r.steps.length-1),
    codes:[...r.codes],good:[...r.codes],drafts:{},error:null,loose:null,dice:other?0:state.dice});
  state.values={...r.normal,...state.preset.set};shown={...state.values};
  if(other){point=null;for(const s of sides)s.old=null}
  $('tissues').querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',b.dataset.id===r.id));
  $('presets').replaceChildren(...r.presets.map(p=>{
    const b=el('button',{className:'pill',textContent:p.name,onclick:()=>condition(p)});
    b.dataset.id=p.id;return b
  }));
  listSteps();
  if(other)view(frame(r));
  update(true)
}
// Everything that follows from the state
function update(fade){marks();draw(fade);save()}
function condition(p){
  const r=state.recipe,to={...r.normal,...p.set};
  halt();
  Object.assign(state,{preset:p,codes:[...r.codes],good:[...r.codes],drafts:{},error:null,loose:null,values:to});
  openBody();marks();save();
  morph(to)
}
let morphing=0;
function morph(to){
  cancelAnimationFrame(morphing);
  const from={...shown},since=performance.now(),span=calm.matches?0:650;
  const tick=()=>{
    const t=span?Math.min(1,(performance.now()-since)/span):1,k=t*t*(3-2*t);
    for(const n in to)shown[n]=t===1?to[n]:from[n]+(to[n]-from[n])*k;
    for(const n in to)dial(n);
    draw();
    if(t<1)morphing=requestAnimationFrame(tick)
  };
  tick()
}
function marks(){
  const r=state.recipe,n=edits(),p=state.preset;
  $('presets').querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',b.dataset.id===p.id));
  const about=[p.text+' '],count=Object.keys(p.set||{}).length;
  if(count)about.push('It is the same recipe with '+count+' numbers changed. ');
  if(p.link)about.push(el('a',{href:'index.html#'+p.link,textContent:p.exact&&!state.dice?'See the same field on the slide':'See it on the slide'}));
  else about.push('The slide does not have this one yet.');
  $('about').replaceChildren(...about);
  $('reset').hidden=!n&&!state.dice;
  $('reset').textContent=n?'Undo '+(n===1?'the change':'all '+n+' changes'):'Back to the first field';
  r.steps.forEach((s,k)=>{
    const li=$('steps').children[k],mine=Object.keys(s.sliders).filter(n=>state.values[n]!==r.normal[n]).length+(state.codes[k]!==r.codes[k]?1:0);
    li.querySelector('em').textContent=mine?(mine===1?'1 change':mine+' changes'):''
  })
}
function listSteps(){
  $('steps').replaceChildren(...state.recipe.steps.map((s,k)=>{
    const head=el('button',{className:'head',onclick:()=>{halt();go(k)}},el('i',{textContent:k+1}),el('span',{textContent:s.name}),el('em'));
    head.id='step'+(k+1);
    const body=el('div',{className:'body',hidden:true,id:'body'+(k+1)});
    head.setAttribute('aria-controls',body.id);
    return el('li',{},el('h2',{},head),body)
  }));
  openBody()
}
function go(k,quiet){
  k=Math.max(0,Math.min(last(),k));
  settle();
  // An equation that does not work yet waits in its own step and does not hold up the others.
  if(state.error){state.drafts[state.step]=state.codes[state.step];state.codes=[...state.good];state.error=null}
  state.step=k;openBody();update(true);
  if(!quiet)$('steps').children[k].scrollIntoView({block:'nearest',behavior:calm.matches?'auto':'smooth'})
}
// The open step: its explanation, its sliders and its equations
function openBody(){
  const r=state.recipe,k=state.step,s=r.steps[k];
  area=null;
  r.steps.forEach((x,i)=>{
    const head=$('step'+(i+1)),body=$('body'+(i+1));
    head.setAttribute('aria-expanded',i===k);
    if(i===k)head.setAttribute('aria-current','step');else head.removeAttribute('aria-current');
    body.hidden=i!==k;if(i!==k)body.replaceChildren()
  });
  $('prev').disabled=!k;$('next').disabled=k===last();
  const code=el('div',{className:'code'},el('pre',{id:'mirror'}));
  code.querySelector('pre').setAttribute('aria-hidden','true');
  area=el('textarea',{id:'code',spellcheck:false,value:state.codes[k],autocomplete:'off',maxLength:LONGEST_STEP});
  area.setAttribute('autocapitalize','off');area.setAttribute('autocorrect','off');area.setAttribute('aria-describedby','hint');
  area.oninput=()=>{settle();state.codes[k]=area.value;tryOut();caret()};
  area.onkeydown=e=>{
    if(e.key==='Escape')area.blur();
    else if(e.key==='Tab'&&!e.shiftKey&&!e.altKey&&!e.ctrlKey&&area.selectionStart===area.selectionEnd&&/\n$|^$/.test(area.value.slice(0,area.selectionStart))){
      e.preventDefault();area.setRangeText('  ',area.selectionStart,area.selectionEnd,'end');area.dispatchEvent(new Event('input'))
    }
  };
  code.append(area);
  const draft=state.drafts[k];
  if(draft!==undefined){delete state.drafts[k];state.codes[k]=area.value=draft}
  const parts=[el('p',{textContent:s.text}),...Object.keys(s.sliders).map(slider)];
  parts.push(el('div',{className:'bar'},el('label',{htmlFor:'code',textContent:'Equations'}),
    el('span',{textContent:'values at the cross'}),el('button',{id:'original',className:'text',textContent:'Restore',onclick:restore})),code,
    el('div',{id:'hint',className:'hint'}));
  if(s.tries?.length)parts.push(el('div',{className:'tries'},'Try: ',...s.tries.map(t=>{
    const b=el('button',{className:'pill',textContent:t[0],onclick:()=>attempt(t)});b.want=edited(s.code,t);return b
  })));
  $('body'+(k+1)).replaceChildren(...parts);
  if(draft===undefined)colorIn();else tryOut();
  caret()
}

// ----- sliders -----
const places=by=>Math.max(0,-Math.floor(Math.log10(by)+1e-9));
function slider(n){
  const a=state.recipe.about[n],id='set-'+n;
  const input=el('input',{type:'range',id,min:a.min,max:a.max,step:a.by});
  input.dataset.name=n;
  const row=el('div',{className:'var'},el('label',{htmlFor:id},a.label,el('code',{textContent:n})),el('output',{htmlFor:id}),
    el('div',{className:'rail'},input));
  row.dataset.name=n;row.style.setProperty('--at',(a.value-a.min)/(a.max-a.min));
  let held=false;
  input.onpointerdown=()=>{held=true};input.onpointerup=input.onpointercancel=()=>{held=false};
  input.oninput=()=>{
    cancelAnimationFrame(morphing);halt();settle();
    // The normal value is easy to come back to with a pointer. The arrow keys move one step at a time.
    let v=+input.value;
    if(held&&Math.abs(v-a.value)<(a.max-a.min)*0.012)v=a.value;
    state.values[n]=v;shown={...state.values};
    dial(n);update()
  };
  row.onpointerenter=()=>light(n);row.onpointerleave=()=>light();
  input.onfocus=()=>light(n);input.onblur=()=>light();
  queueMicrotask(()=>dial(n));
  return row
}
function dial(n){
  const input=$('set-'+n);
  if(!input)return;
  const a=state.recipe.about[n],row=input.closest('.var'),v=shown[n],d=places(a.by);
  if(document.activeElement!==input||+input.value!==v)input.value=v;
  input.style.setProperty('--fill',100*(v-a.min)/(a.max-a.min)+'%');
  const text=minus(v.toFixed(d))+(a.unit?' '+a.unit:'');
  row.querySelector('output').textContent=text;
  input.setAttribute('aria-valuetext',text+(v===a.value?', normal':''));
  row.classList.toggle('moved',v!==a.value)
}
function light(n){
  $('mirror')?.querySelectorAll('.s').forEach(u=>u.classList.toggle('lit',u.textContent===n))
}

// ----- the equations -----
const wordClass=t=>{
  if(t.t==='note')return 'note';
  if(t.t==='number')return 'n';
  if(t.t!=='name')return '';
  if(Object.hasOwn(STAINS,t.v))return t.v;
  if(Object.hasOwn(state.recipe.normal,t.v))return 's';
  return Object.hasOwn(FUNCTIONS,t.v)||t.v==='and'||t.v==='or'?'f':''
};
// The colored copy under the text area, one element to a line, so that it wraps in the same places
function colorIn(){
  const text=area.value,e=state.error?.step===state.step?state.error:null;
  let list;
  try{list=tokens(text)}catch{list=[]}
  const rows=[el('span',{className:'row'})];
  const add=(s,cls)=>s.split('\n').forEach((part,i)=>{
    if(i)rows.push(el('span',{className:'row'}));
    if(part)rows[rows.length-1].append(cls?el('u',{className:cls,textContent:part}):part)
  });
  let at=0;
  for(const t of [...list,{t:'end',at:text.length,to:text.length}]){
    if(t.at<at)continue;
    add(text.slice(at,t.at),e&&at<=e.at&&t.at>e.at&&!list.length?'bad':'');
    const bad=e&&t.at<e.to&&t.to>e.at;
    if(t.t==='line')add(text.slice(t.at,t.to));
    else if(t.to>t.at)add(text.slice(t.at,t.to),(wordClass(t)+(bad?' bad':'')).trim());
    at=t.to
  }
  for(const r of rows)if(!r.childNodes.length)r.append('\u200b');
  $('mirror').replaceChildren(...rows);
  area.parentNode.classList.toggle('wrong',!!e);
  $('original').hidden=state.codes[state.step]===state.recipe.codes[state.step];
  document.querySelectorAll('.tries button').forEach(b=>b.setAttribute('aria-pressed',b.want===area.value));
}
// Draw with the new text if it works, and say what is wrong with it if not.
function tryOut(){
  try{
    program({steps:state.codes});
    state.good=[...state.codes];state.error=null
  }catch(e){
    if(!(e instanceof RecipeError))throw e;
    state.error=e
  }
  colorIn();marks();
  if(state.error)return divide();
  draw();save()
}
function restore(){
  settle();state.codes[state.step]=state.recipe.codes[state.step];
  area.value=state.codes[state.step];tryOut();caret()
}
function edited(code,t){for(let i=1;i<t.length;i+=2)code=code.replace(t[i],()=>t[i+1]);return code}
function attempt(t){
  const k=state.step,to=edited(state.recipe.codes[k],t);
  halt();settle();
  state.codes[k]=area.value=state.codes[k]===to?state.recipe.codes[k]:to;
  tryOut();caret()
}

// What the cursor is on: any number gets a slider, any function its meaning.
let knobAt=-1;
function caret(){
  const hint=$('hint'),e=state.error;
  hint.classList.toggle('error',!!e);
  if(e){
    knobAt=-1;
    hint.textContent=(e.step!==state.step?'Step '+(e.step+1)+': ':'')+e.message+(/[?.]$/.test(e.message)?' ':'. ')+'Until this is fixed, the picture shows the last version that worked.';
    return
  }
  let t=null;
  if(document.activeElement===area){
    const at=area.selectionStart;
    try{t=tokens(area.value).find(t=>t.at<=at&&t.to>=at&&(t.t==='number'||t.t==='name'))}catch{}
  }
  if(t?.t==='number'&&/\d/.test(area.value[t.at])){
    if(knobAt!==t.at||!hint.querySelector('input'))knob(t);
    return
  }
  if(hint.contains(document.activeElement))return;
  knobAt=-1;
  const known=list=>t&&Object.hasOwn(list,t.v)?list[t.v]:null,a=known(state.recipe.about),f=known(FUNCTIONS);
  if(f)hint.replaceChildren(el('code',{textContent:f[3]}),' '+f[4]+'.');
  else if(a)hint.replaceChildren(el('code',{textContent:t.v}),' '+a.label+', a slider'+(a.step===state.step?' above.':' in step '+(a.step+1)+'.'));
  else if(known(GIVEN))hint.replaceChildren(el('code',{textContent:t.v}),' '+GIVEN[t.v]+'.');
  else if(known(STAINS))hint.replaceChildren(el('code',{textContent:t.v}),' The '+STAINS[t.v]+' so far.');
  else hint.textContent='Type to change an equation, or '+(touch.matches?'tap':'click')+' a number to get a slider for it.'
}
function knob(t){
  const text=area.value.slice(t.at,t.to),v=+text,d0=(text.split('.')[1]||'').length;
  const whole=!d0&&v>=10,by=whole?1:10**-Math.max(d0,v?1-Math.floor(Math.log10(v)):2),d=places(by);
  const max=v?+(v*(whole?2:2.5)).toFixed(d):1;
  knobAt=t.at;
  const out=el('output',{textContent:text}),input=el('input',{type:'range',min:0,max,step:by,value:v});
  input.setAttribute('aria-label','The number '+text+' in the equation');
  input.style.setProperty('--fill',100*v/max+'%');
  let end=t.to;
  input.oninput=()=>{
    const s=String(+(+input.value).toFixed(d));
    halt();
    state.loose||={step:state.step,at:t.at,value:v};
    state.loose.value=+s;
    area.setRangeText(s,t.at,end,'end');end=t.at+s.length;
    state.codes[state.step]=area.value;
    out.textContent=s;input.style.setProperty('--fill',100*input.value/max+'%');
    colorIn();draw()
  };
  input.onchange=()=>{settle();marks();draw();save()};
  $('hint').replaceChildren(el('div',{className:'knob'},out,input))
}
// While a number is dragged the program takes it as one more slider. Write it into the text for good when it is let go.
function settle(){
  if(!state.loose)return;
  state.loose=null;state.good=[...state.codes]
}

// ----- playing the steps -----
function halt(){
  if(!playing)return;
  clearTimeout(playing);playing=0;
  $('play').setAttribute('aria-pressed',false);$('play').setAttribute('aria-label','Play all steps');$('playIcon').setAttribute('d','M6 4v12l10-6z');
  divide();crosshair()
}
function play(){
  if(playing)return halt();
  const beat=k=>{
    if(k>last())return halt();
    playing=setTimeout(()=>beat(k+1),k===last()?1200:2400);
    go(k,true)
  };
  playing=1;
  $('play').setAttribute('aria-pressed',true);$('play').setAttribute('aria-label','Pause');$('playIcon').setAttribute('d','M6.5 4v12M13.5 4v12');
  beat(state.step===last()?0:state.step);crosshair()
}

// ----- links -----
const round=v=>String(+v.toFixed(5));
function address(){
  const r=state.recipe,q=new URLSearchParams({tissue:r.id}),to={...r.normal,...state.preset.set};
  if(state.preset!==r.base)q.set('as',state.preset.id);
  q.set('step',state.step+1);
  const moved=Object.keys(to).filter(n=>state.values[n]!==to[n]);
  if(moved.length)q.set('set',moved.map(n=>n+':'+round(state.values[n])).join(','));
  state.good.forEach((c,k)=>{if(c!==r.codes[k])q.set('eq'+(k+1),c)});
  if(state.dice)q.set('field',state.dice);
  if(look.x!==home.x||look.y!==home.y||Math.abs(look.s*ratio/home.s-1)>0.001)q.set('at',[look.x.toFixed(2),look.y.toFixed(2),(look.s*ratio).toPrecision(8)].map(Number).join(','));
  return q.toString()
}
let saving=0;
function save(){
  clearTimeout(saving);
  saving=setTimeout(()=>{if(!state.loose)try{history.replaceState(history.state,'','#'+address())}catch{}},250)
}
function open(hash){
  const q=new URLSearchParams(hash.replace(/^#/,'')),r=RECIPES.find(r=>r.id===q.get('tissue'))||RECIPES[0];
  state.recipe=null;
  state.dice=0;
  choose(r.id,q.get('as'),Math.max(0,(parseInt(q.get('step'),10)||1)-1));
  for(const pair of (q.get('set')||'').split(',')){
    const [n,v]=pair.split(':'),a=Object.hasOwn(r.about,n)?r.about[n]:null;
    if(a&&Number.isFinite(parseFloat(v)))state.values[n]=Math.min(a.max,Math.max(a.min,parseFloat(v)))
  }
  shown={...state.values};
  state.dice=Math.min(999,Math.max(0,parseInt(q.get('field'),10)||0));
  const codes=r.codes.map((c,k)=>(q.get('eq'+(k+1))||c).slice(0,LONGEST_STEP));
  try{program({steps:codes});state.codes=codes;state.good=[...codes]}
  catch(e){if(!(e instanceof RecipeError))throw e;say('This link has an equation that does not work. It opened with the original ones.')}
  const at=(q.get('at')||'').split(',').map(Number);
  if(at.length===3&&at.every(Number.isFinite)&&at[2]>0)view({x:at[0],y:at[1],s:at[2]/ratio});
  openBody();update();
  if(state.step)$('steps').children[state.step].scrollIntoView({block:'nearest'});
  const card=$('tissues').querySelector('[aria-pressed=true]');
  $('tissues').scrollLeft=card.offsetLeft-$('tissues').offsetLeft-14
}
async function share(){
  const base=/^https?:$/.test(location.protocol)?location.href.split('#')[0]:'https://www.drdoubleb.com/histosapiens/how-it-works.html',url=base+'#'+address();
  try{await navigator.clipboard.writeText(url);say('Link copied')}
  catch{$('linkText').value=url;$('linkBox').showModal();$('linkText').select()}
}
let hush=0;
function say(text){clearTimeout(hush);$('message').textContent=text;hush=setTimeout(()=>{$('message').textContent=''},2500+70*text.length)}   // time to read it

// ----- controls -----
moved=()=>{
  crosshair();
  const css=look.s*ratio,top=Math.min(110,0.2*W/ratio)*css,p=10**Math.floor(Math.log10(top)),n=[5,2,1].find(k=>k*p<=top)*p;
  $('scale').querySelector('i').style.width=n/css+'px';
  $('scale').querySelector('span').textContent=n>=1000?n/1000+' mm':n+' µm';
  $('scale').setAttribute('aria-label','Scale: the bar is '+(n>=1000?n/1000+' millimeters':n+' microns'));
  if(state.recipe){readout();save()}
};
$('prev').onclick=()=>{halt();go(state.step-1)};
$('next').onclick=()=>{halt();go(state.step+1)};
$('play').onclick=play;
$('zoomIn').onclick=()=>zoomGently(2);$('zoomOut').onclick=()=>zoomGently(0.5);
$('dice').onclick=()=>{halt();state.dice=state.dice%999+1;update(true)};
$('share').onclick=share;
$('reset').onclick=()=>{state.dice=0;condition(state.preset)};
document.addEventListener('selectionchange',()=>{if(document.activeElement===area)caret()});
document.addEventListener('focusout',()=>setTimeout(()=>{if(area&&document.activeElement!==area)caret()}));
addEventListener('hashchange',()=>open(location.hash));
// Back to the slide as it was left, where the browser can still show it
$('back').onclick=e=>{
  if(e.button||e.metaKey||e.ctrlKey||e.shiftKey||e.altKey||history.length<2||!/\/(index\.html)?$/.test(document.referrer.split(/[?#]/)[0])||
    new URL(document.referrer).host!==location.host)return;
  e.preventDefault();history.back()
};

const touches=new Map();
let spread=null,dragged=0;
const pointerAt=e=>{const b=picture.getBoundingClientRect();return [e.clientX-b.left,e.clientY-b.top]};
// How far apart two fingers are, and the middle between them
const pinch=()=>{const [a,b]=touches.values();return b?{d:Math.hypot(a[0]-b[0],a[1]-b[1]),m:[(a[0]+b[0])/2,(a[1]+b[1])/2]}:null};
picture.onpointerdown=e=>{
  if(e.button)return;
  picture.setPointerCapture(e.pointerId);cancelAnimationFrame(glide);
  touches.set(e.pointerId,pointerAt(e));dragged=0;spread=pinch()
};
picture.onpointermove=e=>{
  const [x,y]=pointerAt(e),was=touches.get(e.pointerId);
  if(!was){
    if(e.pointerType==='mouse'){over=true;point=spot(x,y);crosshair();readout()}
    return
  }
  dragged+=Math.hypot(x-was[0],y-was[1]);
  touches.set(e.pointerId,[x,y]);
  if(touches.size===2){
    const {d,m}=pinch();
    if(d>0&&spread?.d>0)zoom(d/spread.d,...spread.m);
    if(spread)view({x:look.x-(m[0]-spread.m[0])*ratio*look.s,y:look.y-(m[1]-spread.m[1])*ratio*look.s,s:look.s});
    spread={d,m}
  }else if(dragged>4){
    picture.classList.add('drag');
    view({x:look.x-(x-was[0])*ratio*look.s,y:look.y-(y-was[1])*ratio*look.s,s:look.s})
  }
};
picture.onpointerup=picture.onpointercancel=e=>{
  if(!touches.delete(e.pointerId))return;
  spread=null;picture.classList.remove('drag');
  if(e.type==='pointerup'&&dragged<=4&&!touches.size){point=spot(...pointerAt(e));crosshair();readout()}
};
picture.onpointerleave=()=>{over=false;crosshair()};
picture.ondblclick=e=>zoomGently(2,...pointerAt(e));
picture.addEventListener('wheel',e=>{
  e.preventDefault();cancelAnimationFrame(glide);
  const by=e.deltaY*(e.deltaMode===1?18:e.deltaMode?400:1);
  zoom(Math.exp(-Math.max(-160,Math.min(160,by))*(e.ctrlKey?0.01:0.0022)),...pointerAt(e))
},{passive:false});
picture.onkeydown=e=>{
  const step=0.12*W*look.s,by={ArrowLeft:[-step,0],ArrowRight:[step,0],ArrowUp:[0,-step],ArrowDown:[0,step]}[e.key];
  if(e.metaKey||e.ctrlKey||e.altKey)return;
  if(by)view({x:look.x+by[0],y:look.y+by[1],s:look.s});
  else if(e.key==='+'||e.key==='=')zoomGently(1.6);
  else if(e.key==='-')zoomGently(1/1.6);
  else if(e.key==='0'||e.key==='Home')view(frame(state.recipe));
  else return;
  e.preventDefault()
};
const slide=v=>{split[state.step===last()?'compare':'build']=Math.min(1,Math.max(0,v));divide()};
$('wipe').onpointerdown=e=>{
  if(e.button)return;
  $('wipe').setPointerCapture(e.pointerId);
  $('wipe').onpointermove=e=>{const b=picture.getBoundingClientRect();slide((e.clientX-b.left)/b.width)}
};
$('wipe').onpointerup=$('wipe').onpointercancel=()=>{$('wipe').onpointermove=null};
$('wipe').onkeydown=e=>{
  const to={ArrowLeft:wipe-0.04,ArrowRight:wipe+0.04,Home:0,End:1}[e.key];
  if(to===undefined)return;
  e.preventDefault();slide(to)
};

// ----- begin -----
if(/iP(hone|ad|od)/.test(navigator.userAgent))   // no zooming in on the text area each time it is tapped
  document.querySelector('meta[name=viewport]').content+=',maximum-scale=1';
$('words').querySelector('dl').append(...Object.values(FUNCTIONS).flatMap(f=>[el('dt',{textContent:f[3]}),el('dd',{textContent:f[4]+'.'})]));
for(const r of RECIPES){
  const c=el('canvas',{width:240,height:96}),b=el('button',{onclick:()=>{   // from one finished tissue to the next, or from the beginning
    halt();if(state.recipe!==r)choose(r.id,null,state.step===last()?r.steps.length-1:0)
  }},
    c,el('span',{textContent:r.name}),el('small',{textContent:r.idea}));
  c.setAttribute('aria-hidden','true');b.dataset.id=r.id;r.thumb=c;$('tissues').append(b)
}
hire();size();
new ResizeObserver(size).observe($('stage'));
open(location.hash);
{ // a small finished picture of each
  const now=state.recipe,dice=state.dice;state.dice=0;
  for(const r of RECIPES){
    state.recipe=r;
    const p=program({steps:r.codes}),w=r.field.w*0.62;
    thumbnail(r.thumb,{key:p.key,source:p.source,P:p.names.map(n=>r.normal[n]),field:field(),show:null,kind:r.id+'small'},{x:r.view?.x||0,y:r.view?.y?w*0.17:0},w)
  }
  state.recipe=now;state.dice=dice
}
