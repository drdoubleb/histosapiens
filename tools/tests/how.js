// The recipes of how-it-works.html and the language they are written in (src/how). Run with node tools/tests/how.js.
const assert=require('node:assert/strict'),{engine,raster,fitHE,stops,rng}=require('../lib.js'),how=require('../../src/how/assemble.cjs');
const {kit,compile,RECIPES,FUNCTIONS,GIVEN,STAINS,RecipeError}=new Function(how.kit+how.recipes+'\nreturn {kit,compile,RECIPES,FUNCTIONS,GIVEN,STAINS,RecipeError}')();
const here={x:0,y:0};

// ----- the language -----
// What the last line of a text comes to at (3, 5), with a slider s at 2
function value(text){
  const p=compile({steps:[text],sliders:{s:2},field:here,probe:true});
  return kit.read(kit.build(p.source),[2],here,3,5,1,p.lines.length).at(-1)
}
for(const [text,want] of [
  ['v = 2 + 3*4',14],['v = 7 - 2 - 1',4],['v = 12/3/2',2],['v = 2^3^2',512],['v = -2^2',-4],['v = 2*-3',-6],['v = (1 + 2)*3 - 4/8',8.5],['v = .5e1',5],
  ['v = x + 2*y',13],['v = x - s*y',-7],['v = 1 < 2',1],['v = 1 < 2 and 3 < 2',0],['v = 1 > 2 or 3 >= 3',1],['v = 1 > 2 ? 5 : 6',6],['v = if(2 > 1, 5, 6)',5],
  ['a = 4; a *= 3',12],['a = 4\na += 3',3],['a = 4\na -= 3',-3],['a = 4\na += 3\nb = a',7],['a = 1\nb = 2*a\na = 5\nc = b',2],
  ['g(u, v) = u*v\nw = g(2, 3) + g(1, s)',8],['g(u) = u + 1\nh(u) = 2*g(u)\nw = h(3)',8],['v = 1\n  + 2\n  *3',7],['v = max(1,\n  2)',2],['v = 2  # two\n',2],
  ['v = 3 × 4 − 2²',8],['v = 6 ÷ 2',3],['v = cos(2*pi)',1],['v = sin(tau/4)',1],['v = px',1],
  ['v = smooth(0, 10, 5)',0.5],['v = smooth(10, 0, 10)',0],['v = mix(2, 4, 0.5)',3],['v = clamp(-3)',0],['v = clamp(7)',1],['v = abs(-3)',3],['v = fold(23, 10)',3],['v = fold(27, 10)',3],
  ['v = length(3, 4)',5],['v = angle(0, 2)',Math.PI/2],['v = round(2.6)',3],['v = floor(-0.5)',-1],['v = sqrt(9)',3],['v = sqrt(-9)',0],['v = log(exp(2))',2],['v = not(3 > 2)',0],
  ['v = min(4, 2, 3)',2],['v = inside(5)',1],['v = inside(-5)',0],['v = band(15, 10, 20)',1],['v = band(5, 10, 20)',0],['v = line(0, 3)',1],['v = line(9, 3)',0]
])assert.ok(Math.abs(value(text)-want)<1e-9,text+' gave '+value(text)+', not '+want);

function refusal(steps){
  try{compile({steps:[].concat(steps),sliders:{s:2},field:here,probe:true})}catch(e){if(e instanceof RecipeError)return e;throw e}
  assert.fail('Accepted '+steps)
}
for(const [text,message] of [
  ['v =','The line stops before a number'],['v = 2 +','The line stops before'],['v = (1 + 2','The line stops before “)”'],['v = max(1, 2','a comma or “)”'],['v = 1 2','Expected the end of the line'],
  ['= 3','Expected a name at the start'],['v 3','Expected “=” or “+=”'],['v = 3 $ 4','“$” means nothing here'],['v = 1..2','Expected'],
  ['v = sine(2)','Did you mean “sin”'],['v = random(2)','Did you mean “chance”'],['v = nois(x, y, 9)','Did you mean “noise”'],['v = S','Nothing is called “S”'],
  ['v = sin','“sin” is a function. Write it as “sin(v)”'],['v = max(1)','Write it as “max(a, b)”'],['v = s(2)','To multiply, write s * (…)'],
  ['x = 3','“x” is given'],['s = 3','“s” is a slider'],['sin = 3','“sin” is already a function'],['v += 3','Nothing is called “v”'],
  ['f = cells(x, y, 9, 1)\nv = f','“f” is a whole cell'],['f = cells(x, y, 9, 1)\nv = f.wide','A cell has no “wide”'],['f = cells(x, y, 9, 1)\nf = 2','“f” is already in use'],
  ['v = cells(x, y, 9, 1) + 1','a name on a line of their own'],['v = 2\nw = around(v, 6)','has to be the name of some cells'],['v = 2.edge','Expected'],
  ['g(u) = u + x\nv = g(2)','A function sees only what it is given'],['g(u) = u\nv = g(1, 2)','Write it as “g(u)”'],['g(u) = g(u)','Nothing is called “g”'],
  // Nothing outside the language can be reached.
  ...['window','constructor','__proto__','toString','P','o'].flatMap(n=>[['v = '+n,'Nothing is called'],['v = '+n+'(1)','Nothing is called']]),
  ['v = x.constructor','has to be the name of some cells'],['f = cells(x, y, 9, 1)\nv = f.constructor','A cell has no “constructor”'],['v = "a"','means nothing here'],['v = x[0]','means nothing here'],['v = `x`','means nothing here'],
  // And nothing can be written that would take too long or be nested too deeply.
  ['v = '+'('.repeat(900)+'1'+')'.repeat(900),'too long'],['v = '+'1 + '.repeat(290)+'1','too long'],['v = '+'-'.repeat(550)+'1','too long'],
  ['g0(u) = noise(u, u, 9)\n'+Array.from({length:40},(v,i)=>`g${i+1}(u) = g${i}(u) + g${i}(u + 1)`).join('\n')+'\nv = g40(x)','too much to work out']
]){
  const e=refusal(text);
  assert.ok(e.message.includes(message),text.slice(0,80)+' gave “'+e.message+'”, not “'+message+'”');
  assert.ok(e.at>=0&&e.to>e.at&&e.at<=text.length)
}
{ // an error names its step, and a name from further on says where it comes from
  const e=refusal(['a = 1','b = later','later = 2']);
  assert.equal(e.step,1);assert.match(e.message,/only worked out later, in step 3/)
}
// Every function works as the page describes it.
const PART={cells:'edge',around:'off',along:'off'};
for(const [name,f] of Object.entries(FUNCTIONS))for(const n of new Set([f[0],f[1]])){
  const cell=['around','chance','overlap','rounded','capillary'].includes(name),args=Array.from({length:n},(v,i)=>i?String(i+1.5):cell?'f':'x');
  const call=name+'('+args.join(', ')+')',text='f = cells(x, y, 40, 0.8, 3)\n'+(PART[name]?'c = '+call+'\nv = c.'+PART[name]:'v = '+call);
  assert.ok(Number.isFinite(value(text)),text);
  assert.ok(f[3].startsWith(name+'(')&&f[4],name+' is not described')
}

// ----- the recipes -----
const E=engine(),cases=new Map(E.pathologies.map(c=>[c.id,c])),tour=new Map(stops().map(s=>[s.id,s]));
const PLANE={coronal:0,sagittal:1};
for(const r of RECIPES){
  r.codes=r.steps.map(s=>s.code);r.normal={};r.about={};
  for(const s of r.steps)for(const n in s.sliders){
    assert.ok(!(n in r.normal),r.id+' has two sliders called '+n);
    r.normal[n]=s.sliders[n][0];r.about[n]=s.sliders[n]
  }
  r.sites={...compile({steps:r.codes,sliders:r.normal,field:r.field}).sites,...r.sites}
}
// The three colors of n × n points, as numbers that have not been rounded. `wide` is the width of the view in µm.
function paint(r,{values,codes=r.codes,run,wide=r.field.w,n=110,field=r.field,x=r.view?.x||0,y=r.view?.y||0}={}){
  const p=compile({steps:codes,sliders:r.normal,field,sites:r.sites,run}),go=kit.build(p.source),set={...r.normal,...values},P=p.names.map(k=>set[k]);
  const px=wide/n,out=new Float64Array(n*n*4);
  kit.draw(go,P,field,null,0,0,px,1,1,px);   // sets the place on the slide and the level of detail
  go(P,x-wide/2,y-wide/2,px,n,n,out,null,null);
  for(let q=0;q<out.length;q++)if(!Number.isFinite(out[q]))assert.fail(r.id+' gives no color with '+JSON.stringify(values||run||''));
  return out
}
// The share of points where two pictures plainly differ
function change(a,b){
  let n=0;
  for(let q=0;q<a.length;q+=4)if(Math.max(Math.abs(a[q]-b[q]),Math.abs(a[q+1]-b[q+1]),Math.abs(a[q+2]-b[q+2]))>4)n++;
  return 4*n/a.length
}
// A slider or an edit counts if it shows in the opening view or close up, with some condition of the tissue.
const looks=new Map();
function shows(r,edit){
  for(const preset of r.presets)for(const zoom of [1,6]){
    const key=r.id+preset.id+zoom,wide=r.field.w/zoom,values=preset.set||{};
    if(!looks.has(key))looks.set(key,paint(r,{values,wide}));
    if(change(looks.get(key),paint(r,{wide,values:{...values,...edit.values},codes:edit.codes}))>0.004)return true
  }
  return false
}
let sliders=0,edits=0;
for(const r of RECIPES){
  const last=r.steps.length-1,normal=paint(r);
  assert.equal(r.presets.filter(p=>!p.set).length,1,r.id+' needs one preset with the values of its own steps');
  for(const p of r.presets){
    for(const n in p.set||{}){
      const [value,min,max]=r.about[n]||assert.fail(p.id+' sets '+n+', which is no slider');
      assert.ok(p.set[n]>=min&&p.set[n]<=max&&p.set[n]!==value,p.id+' sets '+n+' to '+p.set[n])
    }
    if(p.set)assert.ok(change(normal,paint(r,{values:p.set}))>0.2,p.id+' looks like '+r.name);
    // The link opens a finding, a tour stop or a field that the slide has.
    if(!p.link)continue;
    const q=new URLSearchParams(p.link),id=q.get('finding')||q.get('stop');
    if(q.has('case'))assert.ok(cases.get(q.get('case'))?.stops.some(s=>s.id===id),p.link);
    else if(q.has('tour'))assert.ok(tour.has(id),p.link);
    else assert.ok(PLANE[q.get('plane')]>=0&&+q.get('x')*1000===r.field.x&&+q.get('y')*1000===r.field.y,p.link)
  }
  let was=null;
  r.steps.forEach((s,k)=>{
    assert.ok(s.name&&s.text&&s.code.length<4000);
    for(const line of s.code.split('\n'))assert.ok(line.length<=45,'Too long for the panel: '+line);
    if(s.show){   // a map has to have some relief
      const p=compile({steps:r.codes,sliders:r.normal,field:r.field,sites:r.sites,run:[...Array(k+1).keys()],show:s.show}),px=r.field.w/60;
      const map=kit.draw(kit.build(p.source),p.names.map(n=>r.normal[n]),r.field,s.show,-30*px,-30*px,px,60,60,px),colors=new Set();
      for(let q=0;q<map.length;q+=4)colors.add(map[q]<<16|map[q+1]<<8|map[q+2]);
      assert.ok(colors.size>40,r.id+', step '+(k+1))
    }else if(k<last){
      const now=paint(r,{run:[...Array(k+1).keys(),last]});
      if(was)assert.ok(change(was,now)>0.004,r.id+', step '+(k+1)+' adds nothing');
      was=now
    }
    for(const n in s.sliders){
      const [value,min,max,by,label]=s.sliders[n],steps=(value-min)/by;
      assert.ok(min<=value&&value<=max&&min<max&&label&&Math.abs(steps-Math.round(steps))<1e-6,r.id+' '+n);
      for(const to of [min,max])if(to!==value)paint(r,{values:{[n]:to},n:40});
      assert.ok([min,max].some(to=>to!==value&&shows(r,{values:{[n]:to}})),r.id+': '+n+' changes nothing');
      sliders++
    }
    for(const [name,...pairs] of s.tries||[]){
      let code=s.code;
      for(let i=0;i<pairs.length;i+=2){
        assert.equal(code.split(pairs[i]).length,2,name+' looks for '+pairs[i]);
        code=code.replace(pairs[i],()=>pairs[i+1])
      }
      assert.ok(shows(r,{codes:r.codes.map((c,i)=>i===k?code:c)}),name+' changes nothing');
      edits++
    }
  });
  // Another field of the same tissue
  assert.ok(change(normal,paint(r,{field:{x:r.field.x+76130,y:r.field.y+41190}}))>0.1)
}

// ----- whatever is typed either draws or is refused with a message -----
let drew=0,refused=0;
{
  const random=rng(11),pick=list=>list[Math.floor(random()*list.length)];
  const BITS=['+','-','*','/','^','<','=','+=','(',')',',','.','\n',' ','?',':','#','0','1','-1','1e9','.5','x','y','px','H','E','red','and','f','f.edge','f.inner','n','c.wide','u',
    ...Object.values(FUNCTIONS).map(f=>f[3]),'f = cells(x, y, 9, 1)','g(a) = a + 1'];
  for(let i=0;i<3000;i++){
    const r=pick(RECIPES),k=Math.floor(random()*r.steps.length),codes=[...r.codes];
    for(let n=1+Math.floor(3*random());n>0;n--){
      const words=codes[k].split(/(\w+|\s+|\W)/).filter(Boolean),at=Math.floor(random()*words.length),how=random();
      if(how<0.25)words.splice(at,1);
      else if(how<0.55)words[at]=pick(BITS);
      else if(how<0.75)words.splice(at,0,pick(BITS));
      else if(how<0.9){const to=Math.floor(random()*words.length);[words[at],words[to]]=[words[to],words[at]]}
      else words.splice(words.lastIndexOf('\n',at)+1,words.includes('\n',at)?words.indexOf('\n',at)-words.lastIndexOf('\n',at):words.length);
      codes[k]=words.join('')
    }
    const show=r.steps[k].show,P=names=>names.map(n=>r.normal[n]);
    for(const options of [{},{probe:true},...show?[{show,run:[...Array(k+1).keys()]}]:[]]){
      let p;
      try{p=compile({steps:codes,sliders:r.normal,field:r.field,sites:r.sites,...options})}
      catch(e){
        assert.ok(e instanceof RecipeError&&/^[A-Z“].{8,}/.test(e.message)&&!/undefined|NaN/.test(e.message)&&e.step>=0||options.show,'A poor answer to '+JSON.stringify(codes[k])+': '+e.stack);
        refused++;break
      }
      const go=kit.build(p.source),x=600*(random()-0.5),y=600*random()-200,from=performance.now();
      if(options.probe)kit.read(go,P(p.names),r.field,x,y,1,p.lines.length);
      else kit.draw(go,P(p.names),r.field,options.show,x,y,3,3,3,3);
      assert.ok(performance.now()-from<500,'Too slow: '+JSON.stringify(codes[k]));
      drew++
    }
  }
  assert.ok(drew>500&&refused>500)
}

// ----- the same cells as on the slide -----
const match=(a,b)=>{
  const mean=v=>v.reduce((s,x)=>s+x,0)/v.length,ma=mean(a),mb=mean(b);let ab=0,aa=0,bb=0;
  a.forEach((v,i)=>{const u=v-ma,w=b[i]-mb;ab+=u*w;aa+=u*u;bb+=w*w});
  return ab/Math.sqrt(aa*bb)
};
const dyes=(rgb)=>{
  const H=[],Eo=[];
  for(let q=0;q<rgb.length;q+=4){const f=fitHE([0,1,2].map(k=>Math.max(1,rgb[q+k])));H.push(f.H);Eo.push(f.E)}
  return {H,E:Eo}
};
const agree=[];
for(const [id,plane,wide,least] of [['thyroid',0,300,{H:0.75,E:0.8}],['bone',1,800,{H:0.2,E:0.85}]]){
  const r=RECIPES.find(r=>r.id===id),n=240;
  assert.ok(r.presets[0].exact);
  E.setPathology('');E.setPlane(plane);
  const slide=dyes(raster(E,r.field.x/1000,r.field.y/1000,wide,n)),here=dyes(paint(r,{wide,n})),beside=dyes(paint(r,{wide,n,x:37,y:53}));
  for(const dye of ['H','E']){
    const m=match(slide[dye],here[dye]);
    agree.push(m.toFixed(2));
    assert.ok(m>least[dye],id+' no longer matches the slide ('+dye+' '+m.toFixed(2)+'). Bring its recipe in src/how/recipes.js into line')
  }
  assert.ok(Math.abs(match(slide.H,beside.H))<0.15,'and does not match it elsewhere')
}

// ----- the marrow is as cellular as its slider says -----
{
  const r=RECIPES.find(r=>r.id==='bone'),p=compile({steps:r.codes,sliders:r.normal,field:r.field,sites:r.sites,run:[0,1,2,3],probe:true}),go=kit.build(p.source);
  const at=name=>p.lines.findIndex(l=>r.codes[l.step].slice(l.at).startsWith(name+' = '));
  const [bone,isfat,rim]=['bone','isfat','rim'].map(at);
  assert.ok(Math.min(bone,isfat,rim)>=0);
  for(const cellularity of [0.2,0.4,0.6,0.8]){
    let marrow=0,fat=0;
    for(let i=0;i<6400;i++){
      const V=kit.read(go,p.names.map(n=>n==='cellularity'?cellularity:r.normal[n]),r.field,(i%80-40)*47.3,(Math.floor(i/80)-40)*47.3,1,p.lines.length);
      if(V[bone]<0.5){marrow++;if(V[isfat]&&V[rim]>0)fat++}
    }
    assert.ok(Math.abs(1-fat/marrow-cellularity)<0.05,'Cellularity '+cellularity+' came out as '+(1-fat/marrow).toFixed(2))
  }
}
console.log(RECIPES.length+' recipes with '+sliders+' sliders and '+edits+' ready-made edits passed. Of the random edits '+drew+' drew and '+refused+' were refused. Match with the slide (H, E): thyroid '+agree.slice(0,2).join(', ')+', bone '+agree.slice(2).join(', ')+'.');
