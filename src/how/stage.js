// ===== the stage =====
// Two pictures share the stage, one on each side of the wipe: the step that is open and the finished tissue. Workers fill
// them in tiles. A rough picture comes first and always finishes, so that it follows a moving slider. The sharper passes
// after it give way as soon as anything changes.
const $=id=>document.getElementById(id);
const GLASS='#faf8fa',TILE=128;
const calm=matchMedia('(prefers-reduced-motion:reduce)'),touch=matchMedia('(pointer:coarse)');

// ----- workers -----
function workerMain(kit){
  const made=new Map();
  onmessage=({data:m})=>{
    if(m.forget)made.clear();
    if(m.source)made.set(m.key,kit.build(m.source));
    const from=performance.now(),out=kit.draw(made.get(m.key),m.P,m.field,m.show,m.x,m.y,m.px,m.w,m.h,m.unit);
    postMessage({buffer:out.buffer,ms:performance.now()-from},[out.buffer])
  }
}
const crew=[],built=new Map();
let queue=[],local=0;
function hire(){
  const n=Math.min(touch.matches?4:8,Math.max(1,(navigator.hardwareConcurrency||4)-1));
  let url;
  try{
    url=URL.createObjectURL(new Blob([RecipeKit.toString()+';('+workerMain.toString()+')(RecipeKit());'],{type:'text/javascript'}));
    for(let i=0;i<n;i++){
      const w=new Worker(url);
      w.known=new Set();w.task=null;
      w.onmessage=e=>{const t=w.task;w.task=null;finish(t,new Uint8ClampedArray(e.data.buffer),e.data.ms);pump()};
      w.onerror=()=>{const t=w.task;crew.splice(crew.indexOf(w),1);w.terminate();if(t)queue.push(t);pump()};
      crew.push(w)
    }
  }catch(e){ /* Go on with the workers there are, or without any. */ }
  finally{if(url)URL.revokeObjectURL(url)}
}
function pump(){
  if(!crew.length){   // no workers here: draw a tile at a time between events
    if(!local&&queue.length)local=setTimeout(()=>{
      local=0;
      const t=take(),s=t.spec,from=performance.now();
      if(!built.has(s.key)){if(built.size>30)built.clear();built.set(s.key,kit.build(s.source))}
      finish(t,kit.draw(built.get(s.key),s.P,s.field,s.show,t.x0,t.y0,t.px,t.nx,t.ny,t.unit),performance.now()-from);
      pump()
    });
    return
  }
  for(const w of crew)if(!w.task){
    const t=take();
    if(!t)return;
    const s=t.spec,fresh=!w.known.has(s.key),forget=fresh&&w.known.size>40;
    if(forget)w.known.clear();
    w.known.add(s.key);w.task=t;
    w.postMessage({key:s.key,source:fresh?s.source:null,forget,P:s.P,field:s.field,show:s.show,x:t.x0,y:t.y0,px:t.px,w:t.nx,h:t.ny,unit:t.unit})
  }
}
// What can be seen goes first, then the thumbnails, then what the wipe hides.
function take(){
  let best=-1,least=1e9;
  queue.forEach((t,i)=>{const p=t.thumb?2:seen(t)?t.first?0:3:t.first?1:9;if(p<least){least=p;best=i}});
  return best<0?null:queue.splice(best,1)[0]
}

// ----- the two pictures -----
const picture=$('picture'),ink=picture.getContext('2d',{alpha:false});
let W=0,H=0,ratio=1;              // the stage in device pixels, and how many of them there are to a CSS pixel
const look={x:0,y:0,s:1};         // the middle of the view in µm, and µm to a device pixel
let wipe=1,runs=0,waiting=0;
const cost=new Map();             // µs to draw one point, for each kind of picture
const sides=[0,1].map(right=>({right,canvas:null,spare:null,view:null,spec:null,stale:false,run:0,passes:[],left:0,old:null}));
const cut=()=>Math.round(W*wipe);
const seen=t=>t.side&&(t.side.right?t.x+t.w>cut():t.x<cut());

function put(side,spec,fade){
  const other=!side.spec||side.spec.key!==spec.key;
  side.spec=spec;
  if(fade&&other&&side.canvas&&W&&!calm.matches){   // a different step or tissue: do not wait for what the last one still owes
    side.old={canvas:side.canvas,view:side.view,from:0};
    side.canvas=side.spare=null;
    start(side)
  }else refresh(side)
}
function refresh(side){
  side.stale=true;
  if(side.spec&&W&&!rough(side))start(side)
}
// Tiles of the rough picture that are still to come and can be seen
function rough(side){
  const mine=t=>t&&t.side===side&&t.run===side.run&&t.first&&seen(t);
  return queue.some(mine)||crew.some(w=>mine(w.task))
}
function start(side){
  side.stale=false;side.run=++runs;
  queue=queue.filter(t=>t.side!==side);
  carry(side);
  // As rough as it has to be to come within about a twentieth of a second
  const each=cost.get(side.spec.kind)||4,f=Math.sqrt(W*H*each/(50000*Math.max(1,crew.length)));
  const first=f<1.2?1:f<2.2?2:f<4.4?4:8;
  side.passes=[8,4,2,1].filter(f=>f<=first);
  pass(side,true)
}
function pass(side,first){
  const f=side.passes.shift(),v=side.view,T=f>2?TILE*2:TILE;
  for(let y=0;y<H;y+=T)for(let x=0;x<W;x+=T){
    const w=Math.min(T,W-x),h=Math.min(T,H-y);
    side.left++;
    queue.push({side,run:side.run,first,f,x,y,w,h,nx:Math.ceil(w/f),ny:Math.ceil(h/f),spec:side.spec,
      px:v.s*f,x0:v.x+(x-W/2)*v.s,y0:v.y+(y-H/2)*v.s,unit:v.s*ratio})
  }
  pump()
}
// Takes the picture so far along to the new view, to look at until the new one is drawn.
function carry(side){
  const v=side.view;
  side.left=0;
  if(side.canvas&&side.canvas.width===W&&side.canvas.height===H&&v.x===look.x&&v.y===look.y&&v.s===look.s)return;
  const c=side.spare||document.createElement('canvas');
  c.width=W;c.height=H;
  const g=c.getContext('2d',{alpha:false}),from=side.canvas?side:side.old;
  g.fillStyle=GLASS;g.fillRect(0,0,W,H);
  if(from)place(g,from,look);
  side.spare=side.canvas;side.canvas=c;side.view={...look}
}
function place(g,from,v){
  const c=from.canvas,k=from.view.s/v.s;
  g.drawImage(c,W/2+(from.view.x-v.x)/v.s-c.width*k/2,H/2+(from.view.y-v.y)/v.s-c.height*k/2,c.width*k,c.height*k)
}
const scrap=document.createElement('canvas');
function finish(t,data,ms){
  const n=t.nx*t.ny,kind=t.spec.kind,was=cost.get(kind);
  if(n>900)cost.set(kind,was?was*0.8+0.2*ms*1000/n:ms*1000/n);
  const image=new ImageData(data,t.nx,t.ny);
  if(t.thumb){
    if(t.thumb.want===t.spec)t.thumb.getContext('2d').putImageData(image,0,0);
    return
  }
  const side=t.side;
  if(t.run!==side.run)return;
  const g=side.canvas.getContext('2d');
  if(t.f===1)g.putImageData(image,t.x,t.y);
  else{
    scrap.width=t.nx;scrap.height=t.ny;
    scrap.getContext('2d').putImageData(image,0,0);
    g.drawImage(scrap,t.x,t.y,t.nx*t.f,t.ny*t.f)
  }
  side.left--;
  if(side.old&&!side.old.from&&!rough(side))side.old.from=performance.now();
  compose();
  if(side.stale){if(!rough(side))start(side)}
  else if(!side.left&&side.passes.length)pass(side)
}
function compose(){waiting||=requestAnimationFrame(paint)}
function paint(now){
  waiting=0;
  if(!W)return;
  ink.fillStyle=GLASS;ink.fillRect(0,0,W,H);
  const c=cut();
  for(const side of sides){
    const a=side.right?c:0,b=side.right?W:c;
    if(b<=a||!(side.canvas||side.old))continue;
    ink.save();ink.beginPath();ink.rect(a,0,b-a,H);ink.clip();
    if(side.canvas)place(ink,side,look);
    if(side.old){
      const t=side.old.from?(now-side.old.from)/320:0;
      if(t>=1)side.old=null;
      else{ink.globalAlpha=1-Math.max(0,t);place(ink,side.old,look);ink.globalAlpha=1;if(side.old.from)compose()}
    }
    ink.restore()
  }
}
function thumbnail(canvas,spec,view,wide){
  canvas.want=spec;
  const s=wide/canvas.width;
  queue=queue.filter(t=>t.thumb!==canvas);
  queue.push({thumb:canvas,spec,f:1,nx:canvas.width,ny:canvas.height,px:s,unit:s,x0:view.x-wide/2,y0:view.y-s*canvas.height/2});
  pump()
}
// True once both sides are drawn as finely as they are going to be (the browser tests wait for it).
const settledNow=()=>!queue.length&&!crew.some(w=>w.task)&&!local&&!waiting&&sides.every(s=>!s.stale&&!s.passes.length&&!s.old);

// ----- looking around -----
let home={x:0,y:0,s:1},moved=()=>{};
function size(){
  const box=$('stage').getBoundingClientRect(),r=Math.min(2,devicePixelRatio||1),w=Math.round(box.width*r),h=Math.round(box.height*r);
  if(!w||!h||w===W&&h===H&&r===ratio)return;
  look.s*=ratio/r;
  W=w;H=h;ratio=r;picture.width=W;picture.height=H;
  view(look)
}
function view(v){
  look.s=Math.min(home.s*4/ratio,Math.max(0.03/ratio,v.s));look.x=v.x;look.y=v.y;
  sides.forEach(refresh);compose();moved()
}
// The opening view: the width of the field, but never with nuclei too small to see on a phone.
function frame(recipe){
  const css=$('stage').clientWidth||800,w=recipe.field.w;
  home={x:recipe.view?.x||0,y:recipe.view?.y||0,s:Math.min(w/620,Math.max(w/1250,w/css))};
  return {x:home.x,y:home.y,s:home.s/ratio}
}
// A point of the stage (CSS pixels) in µm
const spot=(cx,cy)=>({x:look.x+(cx*ratio-W/2)*look.s,y:look.y+(cy*ratio-H/2)*look.s});
function zoom(by,cx=W/2/ratio,cy=H/2/ratio){
  const p=spot(cx,cy),s=Math.min(home.s*4/ratio,Math.max(0.03/ratio,look.s/by));
  view({x:p.x-(cx*ratio-W/2)*s,y:p.y-(cy*ratio-H/2)*s,s})
}
let glide=0;
function zoomGently(by,cx,cy){
  if(calm.matches)return zoom(by,cx,cy);
  cancelAnimationFrame(glide);
  let left=Math.log(by);
  const step=()=>{const d=Math.abs(left)<0.01?left:left*0.22;left-=d;zoom(Math.exp(d),cx,cy);if(left)glide=requestAnimationFrame(step)};
  step()
}
