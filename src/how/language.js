// ===== the recipe language =====
// The equations on the page are the program that draws the picture. A step is a few lines, each one of
//   name = expression        name(u, v) = expression        H += expression
// and this turns the steps into JavaScript that fills one tile.
// It is a language of its own, and not JavaScript, for two reasons. Only the functions in FUNCTIONS can be called,
// so a recipe opened from somebody else's link can do nothing except draw. And there is no way to write a loop, and a limit
// on how much one point may ask for, so whatever a reader types either draws or is refused with a message: it cannot hang the page.

const LONGEST=600,DEEPEST=120,BUSIEST=4000;   // tokens to a line, expressions inside one another, and calls to a point
class RecipeError extends Error{
  constructor(message,at,to){super(message);this.at=at||0;this.to=to===undefined?this.at+1:to}   // at, to: characters within the step's text
}

// ----- text to tokens -----
// Pasted equations often carry typographic signs. Read them as the plain ones.
const SIGNS={'×':'*','·':'*','⋅':'*','÷':'/','−':'-','–':'-','≤':'<=','≥':'>=','≠':'!=','π':'pi','τ':'tau','²':'^2','³':'^3'};
function tokens(text){
  const out=[];
  for(let i=0;i<text.length;){
    const rest=text.slice(i);let m;
    if(m=/^\n/.exec(rest))out.push({t:'line',at:i,to:i+1});
    else if(m=/^[^\S\n]+/.exec(rest));
    else if(m=/^#[^\n]*/.exec(rest))out.push({t:'note',at:i,to:i+m[0].length});
    else if(m=/^(\d+\.?\d*|\.\d+)(e[-+]?\d+)?/i.exec(rest))out.push({t:'number',v:Number(m[0]),at:i,to:i+m[0].length});
    else if(m=/^[A-Za-z_]\w*/.exec(rest))out.push({t:'name',v:m[0],at:i,to:i+m[0].length});
    else if(m=/^([-+*/]=|[<>!=]=|[-+*/^(),.<>=;?:])/.exec(rest))out.push(m[0]===';'?{t:'line',at:i,to:i+1}:{t:m[0],at:i,to:i+m[0].length});
    else if(SIGNS[text[i]]){
      m=[text[i]];const s=SIGNS[text[i]],at=i,to=i+1;
      if(s[0]==='^')out.push({t:'^',at,to},{t:'number',v:+s[1],at,to});
      else out.push(/^\w/.test(s)?{t:'name',v:s,at,to}:{t:s,at,to})
    }else throw new RecipeError('“'+text[i]+'” means nothing here',i);
    i+=m[0].length
  }
  return out
}

// ----- tokens to a tree -----
const BINARY={or:1,and:2,'<':3,'>':3,'<=':3,'>=':3,'==':3,'!=':3,'+':4,'-':4,'*':5,'/':5};
function parse(text){
  const all=tokens(text).filter(k=>k.t!=='note'),lines=[];
  let list=[],depth=0;
  // A line runs on while a bracket is open, or if the next one starts with an operator.
  all.forEach((k,i)=>{
    if(k.t==='('||k.t===')')depth+=k.t==='('?1:-1;
    if(k.t!=='line'){list.push(k);return}
    const next=all.slice(i+1).find(n=>n.t!=='line');
    if(depth>0||next&&(BINARY[next.t]||next.t==='^'||next.t==='?'||next.t===':'))return;
    if(list.length)lines.push(list);
    list=[]
  });
  if(list.length)lines.push(list);
  return lines.map(list=>statement(list,text))
}
function statement(list,text){
  let i=0;
  if(list.length>LONGEST)throw new RecipeError('This line is too long. Split it in two',list[LONGEST].at,list[LONGEST].to);
  const end={t:'end',at:list[list.length-1].to,to:list[list.length-1].to+1};
  const peek=()=>list[i]||end,op=()=>{const k=peek();return k.t==='name'?k.v:k.t};
  const wrong=(k,want)=>{throw new RecipeError(k.t==='end'?'The line stops before '+want:'Expected '+want+' but found “'+text.slice(k.at,k.to)+'”',k.at,k.to)};
  const take=(t,want)=>{const k=peek();if(k.t!==t)wrong(k,want||'“'+t+'”');i++;return k};
  function expression(least){
    let a=unary();
    for(;;){
      const o=op(),p=BINARY[o];
      if(!p||p<least)break;
      const k=list[i++];
      a={t:'two',op:o,a,b:expression(p+1),at:k.at,to:k.to}
    }
    if(least===0&&peek().t==='?'){   // condition ? this : that
      const k=list[i++],yes=expression(0);take(':');
      a={t:'call',f:'if',args:[a,yes,expression(0)],at:k.at,to:k.to}
    }
    return a
  }
  function unary(){
    const k=peek();
    if(k.t==='-'||k.t==='+'){i++;const a=unary();return k.t==='-'?{t:'minus',a,at:k.at,to:k.to}:a}
    const a=primary();
    if(peek().t!=='^')return a;
    const p=list[i++];
    return {t:'two',op:'^',a,b:unary(),at:p.at,to:p.to}   // 2^3^2 is 2^(3^2), and -x^2 is -(x^2)
  }
  function primary(){
    const k=peek();let a;
    if(k.t==='number'){i++;a={t:'number',v:k.v,at:k.at,to:k.to}}
    else if(k.t==='('){i++;a=expression(0);take(')')}
    else if(k.t==='name'){
      i++;
      if(peek().t==='('){
        i++;const args=[];
        if(peek().t!==')')do args.push(expression(0));while(peek().t===','&&++i);
        a={t:'call',f:k.v,args,at:k.at,to:take(')','a comma or “)”').to}
      }else a={t:'name',v:k.v,at:k.at,to:k.to}
    }else wrong(k,'a number, a name or “(”');
    while(peek().t==='.'){i++;const m=take('name','a name after the point');a={t:'part',of:a,v:m.v,at:a.at,to:m.to}}
    return a
  }
  const name=take('name','a name at the start of the line'),line={name:name.v,at:name.at,to:end.at,nameTo:name.to};
  if(peek().t==='('){   // name(u, v) = ...
    i++;line.args=[];
    if(peek().t!==')')do line.args.push(take('name','a name'));while(peek().t===','&&++i);
    take(')')
  }
  const o=peek();
  if(!/^[-+*/]?=$/.test(o.t))wrong(o,'“=” or “+=”');
  if(line.args&&o.t!=='=')wrong(o,'“=”');
  i++;line.op=o.t;line.value=expression(0);
  if(i<list.length)wrong(peek(),'the end of the line');
  return line
}

// ----- the tree to JavaScript -----
// cells(), around() and along() give several numbers at once. They are kept together in the array S (kit.js), SLOT places
// for each, and these are the parts a recipe can ask for: a place in the slot, or JavaScript in which @ is the slot's start.
const {SLOT,MOST}=kit;
const PARTS={
  cells:{dx:0,dy:1,dist:2,edge:5,x:8,y:9,inner:'inner(@)',angle:'atan2(S[@+1],S[@])'},
  row:{mid:0,wide:1,off:'S[@]*S[@+1]',edge:'(0.5-abs(S[@]))*S[@+1]'}
};
// name: [fewest arguments, most, JavaScript, how it is written, what it gives]. $1, $2 ... are the arguments and $* all of them.
// Where there is no JavaScript the compiler deals with the call itself, below.
const FUNCTIONS={
  cells:[4,5,'','cells(x, y, size, irregular, seed)','Shares the tissue out among scattered seeds. Has .edge, .dist, .inner, .angle, .dx, .dy, .x and .y'],
  around:[2,2,'','around(f, n)','Cuts the ring around f into n equal cells. Has .mid, .off, .wide and .edge'],
  along:[2,3,'','along(s, width, id)','Cuts a sheet into cells of this width. Has .mid, .off, .wide and .edge'],
  chance:[2,2,'','chance(f, number)','A random number from 0 to 1 that always belongs to f'],
  overlap:[2,2,'','overlap(f, value)','Works out the value for f and for its neighbor and keeps the larger, so that nuclei can overlap'],
  rounded:[2,2,'','rounded(f, radius)','µm inside f, with its corners rounded off'],
  capillary:[2,3,'','capillary(f, width, share)','Red cells in single file along the border of f'],
  noise:[3,4,'','noise(x, y, size, seed)','A smooth random landscape from 0 to 1, with hills about this size'],
  nucleus:[4,7,'nucleus($*,px)','nucleus(u, v, long, wide, dark, open, turn)','Hematoxylin of an oval nucleus. u and v are the distances from its center'],
  redcells:[2,3,'redCells($*,px)','redcells(x, y, share)','Red blood cells lying free'],
  band:[3,3,'bandC($*,px)','band(v, a, b)','1 where v is between a and b, 0 elsewhere'],
  inside:[1,1,'aa($1,px)','inside(v)','1 where v is above 0, 0 elsewhere'],
  line:[2,2,'line(abs($1),$2,px)','line(v, w)','1 within w of v = 0, 0 elsewhere'],
  smooth:[3,3,'sstep($*)','smooth(a, b, v)','Rises from 0 to 1 as v goes from a to b'],
  mix:[3,3,'mix($*)','mix(a, b, t)','a when t is 0, b when t is 1'],
  wave:[2,2,'wave($*,px)','wave(v, period)','A sine wave from -1 to 1. It fades out where a pixel is too coarse to show it'],
  fold:[2,2,'fold($*)','fold(v, period)','Distance from v to the nearest multiple of the period, so that a shape repeats'],
  fibers:[2,2,'fibers($*)','fibers(x, y)','The weave of collagen, 0 to 1'],
  fiberturn:[2,2,'fiberTurn($*)','fiberturn(x, y)','The direction the fibers run in'],
  grain:[2,2,'speck($*)','grain(u, v)','Fine irregular texture, -1 to 1'],
  uneven:[2,2,'uneven($*)','uneven(x, y)','How unevenly a real section takes up stain, around 0'],
  if:[3,3,'($1?$2:$3)','if(test, a, b)','a where the test holds, b elsewhere'],
  not:[1,1,'($1?0:1)','not(test)','1 where the test fails'],
  min:[2,4,'min($*)','min(a, b)','The smaller'],
  max:[2,4,'max($*)','max(a, b)','The larger'],
  clamp:[1,1,'c01($1)','clamp(v)','v kept between 0 and 1'],
  abs:[1,1,'abs($1)','abs(v)','v without its sign'],
  sqrt:[1,1,'sqrt(max(0,$1))','sqrt(v)','Square root'],
  exp:[1,1,'exp($1)','exp(v)','e to the power v'],
  log:[1,1,'log(max(1e-9,$1))','log(v)','Natural logarithm'],
  sin:[1,1,'sin($1)','sin(v)','Sine, in radians'],
  cos:[1,1,'cos($1)','cos(v)','Cosine, in radians'],
  angle:[2,2,'atan2($2,$1)','angle(u, v)','The direction of the point (u, v)'],
  length:[2,2,'hyp($*)','length(u, v)','The distance of the point (u, v) from 0'],
  floor:[1,1,'floor($1)','floor(v)','The whole number below'],
  round:[1,1,'floor($1+0.5)','round(v)','The nearest whole number']
};
const LEFTOUT={nucleus:['','','','','1.8','0.4','0'],redcells:['','','0.6']};   // for the arguments that may be left out
const STAINS={H:'hematoxylin',E:'eosin',R:'red cells'};
const GIVEN={x:'µm across from the center of the field',y:'µm down from the center of the field',px:'µm in a pixel',pi:'3.14159',tau:'twice pi'};
const LIGHT=['red','green','blue'];
const quote=s=>'“'+s+'”';

// What other languages call some of them
const ALSO={random:'chance',rand:'chance',lerp:'mix',smoothstep:'smooth',hypot:'length',atan:'angle',atan2:'angle',ln:'log',voronoi:'cells',
  perlin:'noise',sine:'sin',cosine:'cos'};
// The nearest known name to one that is not known, or ''. Of two that are as near, the one that comes first in the list.
function similar(name,known){
  let best=Object.hasOwn(ALSO,name)?ALSO[name]:'',least=best?0:3;
  for(const k of known){
    const row=Array.from(k,(c,i)=>i+1);
    for(let i=0;i<name.length;i++){
      let left=i+1,corner=i;
      for(let j=0;j<k.length;j++){
        const v=Math.min(left+1,row[j]+1,corner+(name[i].toLowerCase()===k[j].toLowerCase()?0:1));
        corner=row[j];row[j]=left=v
      }
    }
    const d=row[k.length-1]+(name[0].toLowerCase()===k[0].toLowerCase()?0:0.5);
    if(d<least&&d<0.6*Math.max(name.length,k.length)){least=d;best=k}
  }
  return best
}
// The value of an expression made only of numbers and sliders, or NaN.
function settled(n,sliders){
  if(n.t==='number')return n.v;
  if(n.t==='name')return Object.hasOwn(sliders,n.v)?sliders[n.v]:NaN;
  if(n.t==='minus')return -settled(n.a,sliders);
  if(n.t!=='two')return NaN;
  const a=settled(n.a,sliders),b=settled(n.b,sliders);
  return n.op==='+'?a+b:n.op==='-'?a-b:n.op==='*'?a*b:n.op==='/'?a/b:n.op==='^'?a**b:NaN
}

// Compiles the steps of a recipe, each a text, into the source of one function that fills a tile (see `build` in kit.js).
//   sliders  {name: normal value}
//   field    {x,y} the place on the slide the recipe reproduces, in µm
//   run      which steps to run, in order (all of them if left out)
//   show     {cells:'f'} or {map:'edge'} to give those numbers for a map, in place of a color
//   probe    record what each line gives, for reading the numbers under the pointer
//   sites    how large each pattern is at the normal settings, from compiling the unedited recipe (see `anchor`)
//   loose    {step, at} one number in the text to take from the end of the list of slider values, so that it can be dragged
function compile({steps,sliders,field,run=steps.map((s,i)=>i),show,probe,sites={},loose}){
  const names=[...Object.keys(sliders),...loose?['']:[]],scope=new Map(),out=[],shared=[],lines=[],lazy=[],found={},seen={},borders=new Set(),seconds=new Set();
  let slots=0,temps=0,step=0,now=null,local=null,again=-1,fresh=null,work=0,deep=0;
  for(const n in sliders)scope.set(n,{kind:'number',js:'p_'+n,slider:true,everywhere:true});
  for(const n of Object.keys(GIVEN))scope.set(n,{kind:'number',js:n==='pi'?'PI':n==='tau'?'TAU':n,given:true,everywhere:n!=='x'&&n!=='y'});
  for(const n of Object.keys(STAINS))scope.set(n,{kind:'number',js:n});

  const fail=(text,n)=>{throw new RecipeError(text,n.at,n.to)};
  function unknown(name,n,called){
    const later=steps.findIndex((s,i)=>i>step&&new RegExp('^\\s*'+name+'\\s*(\\([^)]*\\))?\\s*=','m').test(s));
    if(later>=0)fail(quote(name)+' is only worked out later, in step '+(later+1),n);
    const own=[...scope.keys()],guess=similar(name,called?[...Object.keys(FUNCTIONS),...own]:[...own,...Object.keys(FUNCTIONS)]);
    const e=new RecipeError('Nothing is called '+quote(name)+(guess?'. Did you mean '+quote(guess)+'?':''),n.at,n.to);
    e.missing=name;throw e
  }
  function find(name,n){
    if(local?.has(name))return local.get(name);
    const v=scope.get(name);
    if(!v&&Object.hasOwn(FUNCTIONS,name))fail(quote(name)+' is a function. Write it as '+quote(FUNCTIONS[name][3]),n);
    if(!v)unknown(name,n);
    if(local&&!v.everywhere)fail('A function sees only what it is given and the sliders, and not '+quote(name),n);
    return v
  }
  // An argument that has to be the name of some cells.
  function cellsOf(n){
    const v=n.t==='name'?find(n.v,n):null;
    if(!v||!v.at&&v.at!==0)fail('This has to be the name of some cells, such as f in “f = cells(…)”',n);
    return v
  }
  // Making the follicles larger should make this one swell, not send it off the screen. So a pattern is laid out from the
  // center of the field, starting from whichever seed lies there on the slide when every slider is at its normal value.
  function anchor(size,what){
    const n=seen[step+what]=(seen[step+what]||0)+1,key=step+what+n,s=settled(size,sliders);
    found[key]=s>0?s:100;
    const at=sites[key]||found[key];   // (or a place of its own, for a pattern laid out on turned axes)
    return at.size?at.x/at.size+','+at.y/at.size:field.x/at+','+field.y/at
  }

  // A name inside “overlap” that depends on the cell, worked out once more for the neighbor.
  function afresh(name,value){
    if(!fresh.has(name)){
      const js=emit(value),t='t'+temps++;
      fresh.set(name,t);fresh.list.push(t+'='+js)
    }
    return fresh.get(name)
  }

  function emit(n){
    if(++deep>DEEPEST)fail('This line is too long. Split it in two',n);
    const js=emitted(n);
    deep--;
    return js
  }
  function emitted(n){
    if(n.t==='number')return loose&&loose.step===step&&loose.at===n.at?'p_':String(n.v);
    if(n.t==='minus')return '(-'+emit(n.a)+')';
    if(n.t==='name'){
      const v=find(n.v,n);
      if(v.kind==='function')fail(quote(n.v)+' is a function. Write it as '+quote(v.use),n);
      if(v.kind!=='number')fail(quote(n.v)+' is a whole cell. Use one of its parts: '+Object.keys(PARTS[v.kind]).map(p=>n.v+'.'+p).join(', '),n);
      return again>=0&&v.from?.has(again)&&v.value?afresh(n.v,v.value):v.js
    }
    if(n.t==='part'){
      const v=cellsOf(n.of),p=Object.hasOwn(PARTS[v.kind],n.v)?PARTS[v.kind][n.v]:null;
      if(p===null)fail('A cell has no '+quote(n.v)+'. It has '+Object.keys(PARTS[v.kind]).join(', '),n);
      if(v.kind==='cells'&&n.v==='edge')borders.add(v.at);
      return '('+need(v)+(typeof p==='number'?'S['+(v.at+p)+']':p.replace(/@\+1/g,v.at+1).replace(/@/g,v.at))+')'
    }
    if(n.t==='two'){
      const a=emit(n.a),b=emit(n.b),o=n.op;
      if(o==='^')return n.b.t==='number'&&n.b.v===2?'sq('+a+')':'pow('+a+','+b+')';
      if(BINARY[o]<4)return '('+a+(o==='and'?'&&':o==='or'?'||':o)+b+'?1:0)';
      // Most of a recipe is one mask times some detail. Where the mask is 0, do not work out the detail.
      if(o==='*'&&/[a-z]\w*\(/i.test(b)&&!/^[\d.]+$/.test(a)){
        const t='t'+temps++;
        return '(('+t+'='+a+')&&'+t+'*'+b+')'
      }
      return '('+a+o+b+')'
    }
    const own=scope.get(n.f);
    if((work+=1+(own?.work||0))>BUSIEST)fail('This is too much to work out for every point',n);
    if(own?.kind==='function'){
      if(n.args.length!==own.count)fail('Write it as '+quote(own.use),n);
      return own.js+'('+n.args.map(emit).join(',')+')'
    }
    const f=Object.hasOwn(FUNCTIONS,n.f)?FUNCTIONS[n.f]:null,name={at:n.at,to:n.at+n.f.length},args=n.args;
    if(!f&&(own||local?.has(n.f)))fail(quote(n.f)+' is a number. To multiply, write '+n.f+' * (…)',name);
    if(!f)unknown(n.f,name,true);
    if(args.length<f[0]||args.length>f[1])fail('Write it as '+quote(f[3]),n);
    if(f[2]){
      const list=args.map(emit);
      if(LEFTOUT[n.f])list.push(...LEFTOUT[n.f].slice(list.length));
      return f[2].replace(/\$(\*|\d)/g,(m,k)=>k==='*'?list.join(','):list[k-1])
    }
    if(n.f==='noise')return 'landscape('+args.slice(0,3).map(emit).join(',')+','+(args[3]?emit(args[3]):'1')+','+anchor(args[2],'n')+')';
    if(n.f==='chance'){
      const v=args[0].t==='name'?find(args[0].v,args[0]):null;
      return v&&v.at>=0?'('+need(v)+'h2(S['+(v.at+3)+'],S['+(v.at+4)+'],'+emit(args[1])+'))':'h2('+emit(args[0])+',0,'+emit(args[1])+')'
    }
    if(n.f==='overlap'){
      // For the neighbor, work out afresh every name that depends on which cell it is.
      const was=again,v=cellsOf(args[0]),t='t'+temps++,mine=emit(args[1]);
      if(v.kind==='cells')seconds.add(v.at);
      if(was>=0)fail('One “overlap” cannot stand inside another',n);
      again=v.at;fresh=new Map();fresh.list=[];
      const other=emit(args[1]),first=fresh.list.map(s=>s+',').join('');
      again=-1;
      return '('+need(v)+t+'='+mine+',neighbor('+v.at+'),'+first+t+'=max('+t+','+other+'),neighbor('+v.at+'),'+t+')'
    }
    if(n.f==='rounded'||n.f==='capillary'){
      const v=cellsOf(args[0]);
      if(v.kind!=='cells')fail(quote(n.f)+' needs cells made by “cells(…)”',args[0]);
      borders.add(v.at);
      return '('+need(v)+n.f+'('+v.at+','+args.slice(1).map(emit).join(',')+(n.f==='rounded'?'))':(args[2]?'':',0.45')+',px))')
    }
    fail('Give these cells a name on a line of their own, as in “f = '+f[3]+'”',n)
  }

  // The sets of cells that an expression depends on, directly or through other names.
  function sources(n,into=new Set()){
    if(n.t==='name'){
      const v=scope.get(n.v);
      if(v?.at>=0)into.add(v.at);
      v?.from?.forEach(at=>into.add(at))
    }
    for(const k of ['a','b','of'])if(n[k])sources(n[k],into);
    n.args?.forEach(a=>sources(a,into));
    return into
  }

  // Cells are found at most once for each pixel, and only when a line that matters there first asks about them. (Under the
  // surface of the skin nothing asks about the cornified layer.) What to look for besides the nearest seed (the border, the
  // second nearest) depends on what the whole recipe asks, so that part is written at the end.
  function newCells(l,call){
    const f=FUNCTIONS[call.f],a=call.args,at=SLOT*slots++;
    if(a.length<f[0]||a.length>f[1])fail('Write it as '+quote(f[3]),call);
    if(slots>MOST)fail('One recipe can hold only '+MOST+' sets of cells',l);
    if(call.f==='cells'){
      const k=at/SLOT,given=[0,1,2,3,4].map(i=>{out.push('c'+k+'_'+i+'='+(a[i]?emit(a[i]):'1')+';');return 'c'+k+'_'+i});
      lazy.push({at,k,call:'cells('+given.join(',')+','+anchor(a[2],'c')+','+at+','})
    }else if(call.f==='around'){
      const v=cellsOf(a[0]);
      if(v.kind!=='cells')fail('“around” needs cells made by “cells(…)”',a[0]);
      out.push(need(v).replace(/,$/,';')+'around('+v.at+','+emit(a[1])+','+at+');')
    }else out.push('along('+emit(a[0])+','+emit(a[1])+','+(a[2]?emit(a[2]):'0')+','+at+');');
    scope.set(l.name,{kind:call.f==='cells'?'cells':'row',at});
    note('('+need({at,kind:scope.get(l.name).kind})+'h2(S['+(at+3)+'],S['+(at+4)+'],7))','cells')
  }
  const need=v=>v.kind==='cells'?'c'+v.at/SLOT+'===o||g'+v.at/SLOT+'(),':'';
  function line(l){
    const known=scope.get(l.name),word={at:l.at,to:l.nameTo},call=l.value.t==='call'?l.value.f:'';
    if(Object.hasOwn(FUNCTIONS,l.name))fail(quote(l.name)+' is already a function. Use another name',word);
    if(known?.slider)fail(quote(l.name)+' is a slider. Use another name on the left',word);
    if(known?.given)fail(quote(l.name)+' is given ('+GIVEN[l.name]+'). Use another name on the left',word);
    if(l.args){
      if(known)fail(quote(l.name)+' is already in use',word);
      const js='f_'+l.name,before=work;
      local=new Map(l.args.map(a=>[a.v,{kind:'number',js:'a_'+a.v}]));
      const body=emit(l.value),each=work-before;
      local=null;work=before;
      shared.push('const '+js+'=('+l.args.map(a=>'a_'+a.v).join(',')+')=>'+body+';');
      scope.set(l.name,{kind:'function',js,work:each,count:l.args.length,use:l.name+'('+l.args.map(a=>a.v).join(', ')+')',everywhere:true});
      return
    }
    if(known&&known.kind!=='number')fail(quote(l.name)+' is already in use',word);
    if(call==='cells'||call==='around'||call==='along'){
      if(known||l.op!=='=')fail('Give these cells a new name, followed by “=”',word);
      return newCells(l,l.value)
    }
    const js=emit(l.value);
    if(known)known.value=null;   // no longer the one expression it was set to
    if(!known){
      if(l.op!=='=')unknown(l.name,word);
      out.push('let v_'+l.name+'='+js+';');
      scope.set(l.name,{kind:'number',js:'v_'+l.name,value:l.value,from:sources(l.value)});
      note('v_'+l.name,'value')
    }else if(l.op==='+='||l.op==='-='){   // what this line adds is of more interest than the total so far
      out.push('t='+js+';'+known.js+l.op+'t;');
      note(l.op==='-='?'-t':'t','added')
    }else{
      out.push(known.js+l.op+js+';');
      note(known.js,'value')
    }
  }
  function note(js,kind){
    if(!probe||!now)return;
    out.push('V['+lines.length+']='+js+';');
    lines.push({step,at:now.at,kind})
  }
  for(step of run){
    try{for(now of parse(steps[step]))line(now)}
    catch(e){if(e instanceof RecipeError)e.step=step;throw e}
  }
  now=null;
  let end='';
  if(show){
    const n=statement(tokens('shown='+(show.map||show.cells)),show.map||show.cells).value;
    if(show.map)end='F[o]='+emit(n)+';';
    else{const v=cellsOf(n);borders.add(v.at);end=need(v).replace(/,$/,';')+'F[o]=h2(S['+(v.at+3)+'],S['+(v.at+4)+'],7);F[o+1]=S['+(v.at+5)+'];F[o+2]=S['+(v.at+2)+'];'}
  }else if(!probe){
    const lost=LIGHT.find(n=>scope.get(n)?.kind!=='number');
    if(lost)throw Object.assign(new RecipeError('The last step has to work out '+LIGHT.map(quote).join(', ')),{step:run[run.length-1]});
    end=LIGHT.map((n,k)=>'D[q'+(k?'+'+k:'')+']='+scope.get(n).js+';').join('')
  }
  const source=[
    names.map((n,i)=>'const p_'+n+'=P['+i+'];').join(''),
    ...shared,
    'let o=0,q=0,t=0'+Array.from({length:temps},(v,i)=>',t'+i+'=0').join('')+';',
    ...lazy.map(({at,k,call})=>'let c'+k+'=-1,'+[0,1,2,3,4].map(i=>'c'+k+'_'+i+'=0').join(',')+';const g'+k+'=()=>{c'+k+'=o;'+
      call+((borders.has(at)?1:0)+(seconds.has(at)?2:0))+')};'),
    'for(let j=0;j<h;j++)for(let i=0;i<w;i++,o+='+(show?.cells?3:1)+',q+=4){',
    'const x=x0+(i+0.5)*px,y=y0+(j+0.5)*px;let H=0,E=0,R=0;point(x,y);',
    ...out,
    end,'}'
  ].join('\n');
  return {source,names,lines,sites:found}
}
