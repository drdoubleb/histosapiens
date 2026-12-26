const $=id=>document.getElementById(id);
const canvas=$('field'),formula=$('formula'),part=$('part');
let example,params,stage,zoom,playTimer,frame,refine,inspect,lastValid;
// The fragment describes the visitor's place on the full slide.
for(const link of document.querySelectorAll('#back,.brand'))link.hash=location.hash;
const defaults=ex=>Object.fromEntries(ex.controls.map(([key,,,value])=>[key,value]));

// One section sample, using the H&E transmission coefficients from 09_api.js.
// Intermediate drawings show selected components without the section grain.
function raster(draw,step,width,height,span){
  const image=new ImageData(width,height),data=image.data,px=span/width;
  sectionLevel(px);
  function sample(x,y){
    gX=(x+0.5-width/2)*px;gY=(y+0.5-height/2)*px;gP=px;
    oH=oE=oR=oY=0;gLab='';
    draw(gX,gY,px,step)
  }
  let row=0;
  return {
    image,
    label(x,y){sample(floor(x*width),floor(y*height));return gLab},
    rows(n){
      const end=mn(height,row+n);
      let offset=4*row*width;
      for(;row<end;row++)for(let x=0;x<width;x++){
        sample(x,row);
        if(step===4)sectionStain(gX,gY);
        data[offset++]=250*exp(-(0.65*oH+0.045*oE+0.06*oR+0.10*oY));
        data[offset++]=248*exp(-(0.70*oH+0.85*oE+0.82*oR+0.35*oY));
        data[offset++]=250*exp(-(0.29*oH+0.47*oE+0.70*oR+0.85*oY));
        data[offset++]=255
      }
      return row===height
    }
  }
}
function paint(target,image){
  target.width=image.width;target.height=image.height;
  target.getContext('2d').putImageData(image,0,0)
}
// A partial edit must not freeze step, zoom or slider changes. If the last
// good expression also fails with the new inputs, use this example's default.
function drawing(){
  const make=text=>example.field(params,compileExpression(text,example.variables));
  let draw;
  try{
    draw=make(formula.value);
    lastValid=formula.value;
    $('error').hidden=true
  }catch(error){
    try{draw=make(lastValid)}
    catch{lastValid=example.formula;draw=make(lastValid)}
    $('error').textContent=error.message+' Using '+lastValid+'.';
    $('error').hidden=false
  }
  formula.setAttribute('aria-invalid',!$('error').hidden);
  return draw
}

// Show a small rendering while a slider is moving. Draw the full resolution
// in short batches, swapping it in only when the whole field is ready.
function redraw(){
  cancelAnimationFrame(frame);
  clearTimeout(refine);
  canvas.setAttribute('aria-busy','true');
  part.hidden=true;inspect=null;
  frame=requestAnimationFrame(()=>{
    const draw=drawing(),span=example.width/zoom,ratio=canvas.clientHeight/canvas.clientWidth;
    const preview=raster(draw,stage,256,Math.round(256*ratio),span);
    preview.rows(preview.image.height);
    paint(canvas,preview.image);
    const length=[1,2,5,10,20,50,100,200].filter(n=>n<=span*0.16).pop();
    $('length').textContent=length+' µm';
    $('bar').style.width=(length/span*canvas.clientWidth)+'px';

    const width=mn(1280,Math.ceil(canvas.clientWidth*mx(devicePixelRatio,1.3)));
    const full=raster(draw,stage,width,Math.round(width*ratio),span);
    function batch(){
      const start=performance.now();
      while(!full.rows(8)){
        if(performance.now()-start>10){refine=setTimeout(batch,0);return}
      }
      paint(canvas,full.image);
      inspect=full.label;
      canvas.setAttribute('aria-busy','false')
    }
    refine=setTimeout(batch,80)
  })
}
function identify(event){
  if(!inspect)return;
  const rect=canvas.getBoundingClientRect();
  part.textContent=inspect((event.clientX-rect.left)/rect.width,(event.clientY-rect.top)/rect.height);
  part.hidden=!part.textContent
}
canvas.onpointermove=identify;
canvas.onclick=identify;
canvas.onpointerleave=()=>part.hidden=true;

function pause(){
  clearTimeout(playTimer);playTimer=null;
  $('play').setAttribute('aria-pressed','false');
  $('play').setAttribute('aria-label','Play steps');
  $('play').querySelector('span').textContent='Play'
}
function showStep(n){
  stage=n;
  const [name,caption]=example.steps[n-1];
  $('caption').textContent=caption;
  canvas.setAttribute('aria-label',example.name+' · '+name+'. '+caption);
  $('steps').querySelectorAll('button').forEach((button,i)=>button.setAttribute('aria-pressed',i===n-1));
  redraw()
}
function advance(){
  showStep(stage===4?1:stage+1);
  if(stage===4)pause();
  else playTimer=setTimeout(advance,3500)
}
$('play').onclick=()=>{
  if(playTimer)return pause();
  $('play').setAttribute('aria-pressed','true');
  $('play').setAttribute('aria-label','Pause steps');
  $('play').querySelector('span').textContent='Pause';
  advance()
};
function magnify(z){
  zoom=z;
  $('zoom').textContent=z+'×';
  $('out').disabled=z===0.5;
  $('in').disabled=z===4
}
$('in').onclick=()=>{magnify(zoom*2);redraw()};
$('out').onclick=()=>{magnify(zoom/2);redraw()};
$('zoom').onclick=()=>{magnify(1);redraw()};
function updateFormula(){
  pause();
  $('suggest').lastChild.textContent=formula.value===example.formula?'Try another':'Restore';
  showStep(mx(stage,example.from))
}
formula.oninput=updateFormula;
$('suggest').onclick=()=>{
  formula.value=formula.value===example.formula?example.try:example.formula;
  updateFormula()
};

function control([key,name,unit,value,min,max,step,from]){
  const label=document.createElement('label'),row=document.createElement('span');
  const output=document.createElement('span'),input=document.createElement('input');
  output.className='value';
  row.className='row';row.textContent=name;
  input.type='range';input.min=min;input.max=max;input.step=step;input.value=value;
  input.setAttribute('aria-label',name);
  row.append(output);label.append(row,input);$('variables').append(label);
  function reflect(){
    const n=input.valueAsNumber;
    input.style.setProperty('--pos',100*(n-min)/(max-min)+'%');
    output.textContent=n+(unit==='µm'?' ':'')+unit;
    input.setAttribute('aria-valuetext',output.textContent);
    params[key]=n
  }
  input.oninput=()=>{pause();reflect();showStep(mx(stage,from))};
  reflect()
}
function select(ex){
  pause();example=ex;params=defaults(ex);magnify(1);
  [...$('examples').children].forEach((button,i)=>button.setAttribute('aria-pressed',examples[i]===ex));
  $('steps').replaceChildren();
  ex.steps.forEach(([name],i)=>{
    const button=document.createElement('button'),num=document.createElement('span');
    num.textContent=i+1;
    button.append(num,name);
    button.onclick=()=>{pause();showStep(i+1)};
    if(i)$('steps').append(document.createElement('i'));
    $('steps').append(button)
  });
  $('variables').replaceChildren();
  ex.controls.forEach(control);
  $('target').textContent=ex.target;
  $('hint').replaceChildren();
  for(const word of ex.hint.split(/(\b[a-z]+\b)/)){
    if(!ex.variables.includes(word))$('hint').append(word);
    else{
      const code=document.createElement('code');
      code.textContent=word;$('hint').append(code)
    }
  }
  $('suggest').lastChild.textContent='Try another';
  formula.value=lastValid=ex.formula;
  $('slide').href='index.html#'+ex.link;
  showStep(4)
}
$('reset').onclick=()=>select(example);
for(const ex of examples){
  const button=document.createElement('button'),thumb=document.createElement('canvas');
  const draw=ex.field(defaults(ex),compileExpression(ex.formula,ex.variables));
  const field=raster(draw,4,84,84,ex.width*0.55);
  field.rows(84);paint(thumb,field.image);
  thumb.setAttribute('aria-hidden','true');
  button.append(thumb,ex.name);
  button.onclick=()=>select(ex);
  $('examples').append(button)
}
select(examples[0]);
new ResizeObserver(redraw).observe(canvas);
