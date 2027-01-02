// ---------- biopsies ----------
// The reader chooses an instrument and takes a sample from the section on view. The
// samples go onto a slide of their own, which the page treats as a fourth plane (3).
// Everything else there works as on the other slides: stains, labels, comparisons and
// links. `biopsy` is the one there is:
//   samples, text   what was taken, and the same as it stands in a link and a tile key
//   pl, sex         the section it came from
//   pieces          where its tissue lies on the glass and in the section
// src/08z_biopsy.js cuts and draws it, and knows the sizes of the instruments.

function makeBiopsy(samples,pl,sx){
  const pieces=eng.biopsy.lay(samples),box=[0,1,2,3].map(i=>Math[i<2?'min':'max'](...pieces.map(p=>p.seen[i])));
  return {samples,text:writeSamples(samples),pl,sex:sx?1:0,pieces,box,cuts:null}
}
// Where a point of the glass lies in the section, in mm, or the nearest piece if it is beside them all.
function toSection(b,X,Y){
  let best=null,d=Infinity;
  for(const p of b.pieces){
    const at=eng.biopsy.into(p,X,Y);if(at)return at;
    const q=Math.hypot(Math.max(p.seen[0]-X,0,X-p.seen[2]),Math.max(p.seen[1]-Y,0,Y-p.seen[3]));if(q<d){d=q;best=p}
  }
  const [a,c,e,f]=best.seen,mid=eng.biopsy.into(best,Math.max(a,Math.min(e,X)),(c+f)/2);
  return mid||[best.x,best.y]
}
function toSlide(b,x,y){for(const p of b.pieces){const at=eng.biopsy.out(p,x,y);if(at)return at}return null}
// A question about the slide of a biopsy is one about the section beneath it.
function fromSection(msg,b=biopsy){return msg.plane===3?{...msg,plane:b.pl,sex:b.sex,biopsy:b.samples}:msg}
const biopsyNames={core14:'14-gauge core biopsy',core16:'16-gauge core biopsy',core18:'18-gauge core biopsy',stereotactic:'Stereotactic biopsy',trephine:'Bone marrow trephine',
  punch:'4 mm punch biopsy',shave:'Shave biopsy',forceps:'Forceps biopsy',cup:'Forceps biopsy',cervical:'Cervical biopsy',excision:'Excision'};
// A tour stop or a question can be a biopsy. It has the samples as in a link, and pl and sex for the section they come from. A view that the reader
// saved also has x, y and w on the glass. Otherwise all of the tissue is shown.
function biopsyOf(st,sx=sex){
  const pl=st.pl|0,own=(st.sex??sx)?1:0;
  return biopsy?.text===st.biopsy&&biopsy.pl===pl&&biopsy.sex===own?biopsy:makeBiopsy(readSamples(st.biopsy),pl,own)
}
function openStop(st){
  const b=biopsyOf(st),same=plane===3&&b===biopsy;
  biopsies.open(b,null);if(!same)fitNow()
}
const stopFrame=(st,part)=>st.w?{x:st.x*1000,y:st.y*1000,s:Math.max(finest(st.stain||''),stopScale(st)),fit:false}:biopsies.frame(biopsy,part);
// The part of the window between the panel, the minimap and the bars: its middle, from the middle of the window, and half its width and height.
function freePart(low){
  const r=$('side').getBoundingClientRect(),left=bare()||small()?0:r.right,right=small()?W:W-130,top=small()?bare()?58:r.bottom:0;
  return {x:(left+right-W)/2,y:(top+low-H)/2,w:(right-left)/2,h:(low-top)/2}
}

const biopsies=(()=>{
  const bar=$('biopsyBar'),tools=$('biopsyTools'),note=$('biopsyNote'),button=$('takeBiopsy'),most=6;
  const touch=matchMedia('(hover:none)').matches;
  // `far` is the widest stroke in mm, for a first look from a fitting distance. `line` is drawn from one point to another. The others touch down at one.
  const kinds={
    needle:{line:true,far:26,hint:'Drag from where the needle goes in to its tip. It keeps the last 2 cm.'},
    punch:{skin:true,far:16,hint:(touch?'Tap':'Click on')+' the skin.',none:'There is no skin here.'},
    shave:{line:true,skin:true,far:18,hint:'Drag along the skin.',none:'Both ends have to be on the skin.'},
    forceps:{far:9,hint:(touch?'Tap':'Click on')+' the lining of a hollow organ, such as the colon or the bladder.',none:'There is no lining here.'},
    excision:{line:true,far:40,hint:'Drag across the tissue to take out, up to 3.4 by 1.9 cm.'}
  };
  let kind='needle',armed=false;
  let stroke=null,ghost=null,looking=false,again=null;   // the stroke of the pointer, what it would take, and a question to a worker about it
  let lift=null,slideView=null;

  // ---- instruments ----
  // What lies along a needle decides which one it is.
  const brain=/^(?:Cerebr|Cerebell|Thalamus|Hypothal|Putamen|Caudate|Globus|Hippocamp|Internal capsule|Corpus callosum|Midbrain|Pons|Medulla|Substantia|Septum pell|Fornix|Inferior olive)/;
  const bone=/\b(?:bone|marrow|trabecul|osteon|osteo(?:cyte|blast|clast)|cortex of)/i,firm=/\b(?:bone|osteon|periost|pericran|galea|cartilage|tendon|aponeuro|nail plate)/i;
  function needle(found){
    const tissue=found.filter(([organ])=>organ&&organ!=='Glass'),part=test=>tissue.filter(test).length/(tissue.length||1);
    return part(([,p])=>bone.test(p))>.35?'trephine':part(([o])=>brain.test(o))>.5?'stereotactic':part(([o])=>/^(?:Breast|Nipple)/.test(o))>.4?'core14':
      part(([o])=>/Prostat|lung|Thyroid|Parathyroid/.test(o))>.4?'core18':'core16'
  }
  const bite=organ=>/Cervix|Vagina|Vulva/.test(organ)?'cervical':/bladder|Larynx|Vocal|pharynx|Oral|Tongue|palate|Gingiva|lip\b|Nasal|turbinate/i.test(organ)?'cup':'forceps';
  const round=v=>+v.toFixed(2);
  const sampleOf=(tool,x0,y0,x1,y1)=>({tool,x0:round(x0),y0:round(y0),x1:round(x1),y1:round(y1)});
  const here=()=>({sex,plane,path:renderPath,stain:''});
  // What the instrument would take with this stroke [x0,y0,x1,y1] in mm, or null.
  async function aim([a,b,c,d]){
    const k=kinds[kind],size=Math.hypot(c-a,d-b);
    if(kind==='needle'){
      if(size<3)return null;
      const len=Math.min(size,20),at=[];
      for(let i=0;i<=14;i++){const t=1-len/size*(i+.5)/15;at.push((a+(c-a)*t)*1000,(b+(d-b)*t)*1000)}
      const {samples}=await ask({samples:at,px:16,...here()});
      if(samples.every(([organ])=>organ==='Glass'))return null;
      return sampleOf(needle(samples),a,b,c,d)
    }
    if(kind==='excision'){
      // It grows from the first corner up to its greatest size.
      const {w,len}=eng.biopsy.tools.excision,x=Math.max(-w,Math.min(w,c-a)),y=Math.max(-len,Math.min(len,d-b)),at=[];
      if(Math.abs(x)<1.5||Math.abs(y)<1.5)return null;
      for(let i=0;i<36;i++)at.push((a+x*(i%6+.5)/6)*1000,(b+y*(Math.floor(i/6)+.5)/6)*1000);
      const {samples}=await ask({samples:at,px:16,...here()});
      return samples.every(([organ])=>organ==='Glass')?null:sampleOf('excision',a,b,a+x,b+y)
    }
    const reach=Math.min(12,Math.max(2,18*view.s/1000)),{at}=await ask({touch:k.line?[[a,b],[c,d]]:[[a,b]],skin:!!k.skin,reach,...here()});
    if(!at.every(Boolean))return null;
    const [[x,y,u,v]]=at;
    if(k.line){
      // The tissue lies to the right of the stroke. Turn it round if need be.
      const [,[e,f]]=at;
      if(Math.hypot(e-x,f-y)<2)return null;
      return (e-x)*(v-y)-(f-y)*(u-x)>0?sampleOf('shave',x,y,e,f):sampleOf('shave',e,f,x,y)
    }
    if(k.skin){
      // A punch goes down into the fat, and stops above bone, cartilage or a tendon.
      const at=[],deepest=eng.biopsy.tools.punch.len;
      for(let d=1;d<=deepest+.01;d+=.2)at.push((x+(u-x)*d)*1000,(y+(v-y)*d)*1000);
      const {samples}=await ask({samples:at,px:8,...here()}),hard=samples.findIndex(([,part])=>firm.test(part)),depth=hard<0?deepest:Math.max(1.5,.8+hard*.2-.3);
      return sampleOf('punch',x,y,x+(u-x)*depth,y+(v-y)*depth)
    }
    const {organ}=await ask({x:(x+(u-x)*.3)*1000,y:(y+(v-y)*.3)*1000,px:4,...here()});
    return sampleOf(bite(organ),x,y,u,v)
  }
  // While the pointer moves, look at where it is now and skip what it has left.
  function look(at){
    again=at;if(looking)return;
    looking=true;again=null;const k=kind;
    aim(at).then(q=>{
      looking=false;
      if(!armed||k!==kind)return;
      ghost=q;dirty=true;if(again)look(again)
    })
  }

  // ---- the strip of controls ----
  function describe(b){
    const [q]=b.samples,n=b.samples.length,cores=b.pieces.every(p=>p.kind==='core');
    const mm=Math.round(b.pieces.reduce((sum,p)=>sum+p.u1-p.u0,0));
    return {name:b.samples.some(o=>o.tool!==q.tool)?n+' samples':(n>1?n+' × ':'')+biopsyNames[q.tool],size:cores?mm+' mm':''}
  }
  function refresh(){
    const on=plane===3,quiet=asking||!armed&&!biopsy;
    bar.hidden=quiet||!!lift;
    document.body.classList.toggle('cutting',armed&&!asking);
    button.setAttribute('aria-pressed',String(armed));
    tools.hidden=!armed;$('biopsyDo').hidden=armed&&!biopsy;
    for(const b of tools.children)b.setAttribute('aria-pressed',String(b.dataset.tool===kind));
    if(armed)note.textContent=kinds[kind].hint;
    else if(biopsy){
      const {name,size}=describe(biopsy);
      note.replaceChildren(Object.assign(document.createElement('b'),{textContent:name}),[biopsy.organ?.trim(),size].filter(Boolean).map(t=>' · '+t).join(''));
      if(!biopsy.organ)nameOrgan(biopsy)
    }
    $('biopsySite').textContent=on?'Show site':'Back to biopsy';
    $('biopsySite').title=on?'Show where it was taken (B)':'Show the slide of the biopsy (B)';
    $('biopsyMore').hidden=armed||biopsy?.samples.length>=most;
    place()
  }
  // Above the bar at the bottom, whose height depends on the width of the window.
  function place(){if(!bar.hidden)bar.style.bottom=Math.round(H-$('where').getBoundingClientRect().top+8)+'px'}
  if(window.ResizeObserver)new ResizeObserver(place).observe($('where'));
  // The organ that most of the tissue belongs to.
  function nameOrgan(b){
    const at=[];
    for(const p of b.pieces)for(let i=0;i<9;i++){const t=(i+.5)/9,[a,c,e,f]=p.seen,w=eng.biopsy.into(p,a+(e-a)*t,c+(f-c)*(p.kind==='core'?.5:.35+.3*t));if(w)at.push(w[0]*1000,w[1]*1000)}
    b.organ=' ';
    if(at.length)ask({samples:at,px:8,sex:b.sex,plane:b.pl,path:renderPath,stain:''}).then(({samples})=>{
      const count=new Map();
      for(const [organ] of samples){const name=organ&&organ!=='Glass'&&siteName(organ);if(name)count.set(name,(count.get(name)||0)+1)}
      // Fat and muscle on the way count only if there is nothing else.
      const weight=([name,n])=>/^(?:Subcutis|.*fat|Skeletal muscle|Mesentery|Deep fascia)$/i.test(name)?n/20:n;
      b.organ=[...count].sort((p,q)=>weight(q)-weight(p))[0]?.[0]||' ';if(biopsy===b)refresh()
    })
  }

  // ---- taking a sample ----
  function arm(on,next=kind){
    if(on&&(asking||biopsy?.samples.length>=most))return;
    kind=next;armed=on;stroke=ghost=again=null;
    if(on){
      setPlay(false);clearInspection();hideTitle();
      if(small()&&!bare())togglePanel();
      if(plane===3)site();
      // Too close for the instrument: step back around the same point.
      const s=kinds[kind].far*1000/Math.min(W,H*1.25);
      if((dest||view).s<s*.45){const v=dest||view;stopFlight();flyTo(v.x,v.y,s);shortFlight()}
    }
    refresh();dirty=true
  }
  function take(q){
    const b=makeBiopsy([...(biopsy?.samples||[]),q],plane,sex);
    armed=false;stroke=ghost=null;biopsy=b;refresh();
    const fresh=b.pieces.filter(p=>p.n===b.samples.length-1);
    if(matchMedia('(prefers-reduced-motion:reduce)').matches)return open(b);
    lift={b,fresh,cuts:fresh.map(p=>eng.biopsy.cut(p)),step:'near',t0:performance.now()};
    bar.hidden=true;
    // From afar, go to the place first.
    const v=siteFrame(b,fresh);
    if(view.s>v.s*1.7||Math.abs(v.x-view.x)>W*view.s*.35||Math.abs(v.y-view.y)>H*view.s*.35){flyTo(v.x,v.y,v.s);shortFlight()}
    dirty=true
  }
  // ---- the two views ----
  const lowest=()=>$('where').getBoundingClientRect().top-(small()?98:56);
  const fitting=(x0,y0,x1,y1,wide,tall,part=freePart(lowest()))=>{
    const s=Math.max((x1-x0)*1000/(2*part.w*wide),(y1-y0)*1000/(2*part.h*tall),finest(''));
    return {x:(x0+x1)*500-part.x*s,y:(y0+y1)*500-part.y*s,s,fit:false}
  };
  // Several samples leave room for their numbers on the left.
  const frame=(b,part)=>fitting(...b.box,(small()?.9:.93)-(b.samples.length<2?0:small()?.08:.02),.74,part);
  function siteFrame(b,pieces=b.pieces){
    const P=pieces.flatMap(p=>eng.biopsy.cut(p).filter(q=>!q[2])),xs=P.map(p=>p[0]),ys=P.map(p=>p[1]);
    // A sample takes up half of the field. A bite gets more of its surroundings, and samples far apart less.
    let wide=Math.max(b.pieces[0].kind==='bite'?.27:.5,Math.min(.72,Math.max(Math.max(...xs)-Math.min(...xs),Math.max(...ys)-Math.min(...ys))/40));
    // If all the findings of the case lie outside, go back far enough to take in the nearest one.
    if(pathology&&pieces===b.pieces){
      const away=([x,y])=>Math.hypot(Math.max(Math.min(...xs)-x,0,x-Math.max(...xs)),Math.max(Math.min(...ys)-y,0,y-Math.max(...ys)));
      const [near]=caseLinks.get(pathology).stops.filter(st=>(st.pl|0)===b.pl&&(st.sex===undefined||st.sex===b.sex)).map(st=>[st.x,st.y]).sort((p,q)=>away(p)-away(q));
      if(near&&away(near)>1&&away(near)<45){xs.push(near[0]-3,near[0]+3);ys.push(near[1]-3,near[1]+3);wide=.72}
    }
    return fitting(Math.min(...xs),Math.min(...ys),Math.max(...xs),Math.max(...ys),wide,wide)
  }
  function open(b,v=frame(b)){
    biopsy=b;armed=false;stroke=ghost=null;
    if(lift?.b!==b)lift=null;   // another one was opened while this was on its way
    if(plane!==3||sex!==b.sex)setMode(b.sex,3,true);else{setPins();lastPoint=null;if(!restoringLink){buildMini();where(true)}}
    wanted=[];
    if(v)Object.assign(view,v,{fit:!!v.fit});
    refresh();dirty=true;if(!restoringLink)scheduleLink()
  }
  // Back to the section, with the cut drawn in it. The slide keeps its place for the return.
  function site(move=true){
    if(!biopsy||plane!==3)return;
    slideView={b:biopsy,v:{...view}};
    const b=biopsy,v=siteFrame(b);
    stopFlight();setMode(b.sex,b.pl,true);
    Object.assign(view,v);
    if(move&&!matchMedia('(prefers-reduced-motion:reduce)').matches){view.s*=2.2;flyTo(v.x,v.y,v.s);shortFlight()}
    refresh();dirty=true;scheduleLink()
  }
  function back(){stopFlight();open(biopsy,slideView?.b===biopsy?slideView.v:undefined)}
  function drop(){if(biopsy||armed||lift){biopsy=null;lift=null;armed=false;stroke=ghost=null;slideView=null;refresh();dirty=true}}
  function close(){
    if(plane===3)site(false);
    biopsy=null;armed=false;stroke=ghost=null;refresh();dirty=true;scheduleLink();button.focus({preventScroll:true})
  }

  // ---- drawing ----
  const ink='#41206b';
  function line(points,X,Y,width,color,dash=[]){
    ctx.beginPath();points.forEach((p,i)=>i?ctx.lineTo(X(p[0]),Y(p[1])):ctx.moveTo(X(p[0]),Y(p[1])));
    ctx.setLineDash(dash.map(v=>v*dpr));ctx.lineWidth=width*dpr;ctx.strokeStyle=color;ctx.stroke()
  }
  const twice=(points,X,Y,width,dash)=>{line(points,X,Y,width+2.6,'#fffd');line(points,X,Y,width,ink,dash)};
  // A plain outline for the sample under the pointer. Its real edge appears once it is taken.
  function outline(q){
    const t=eng.biopsy.tools[q.tool],l=Math.hypot(q.x1-q.x0,q.y1-q.y0)||1,c=(q.x1-q.x0)/l,s=(q.y1-q.y0)/l,at=(u,v)=>[q.x0+u*c-v*s,q.y0+u*s+v*c],w=t.w/2,out=[];
    if(t.kind==='core'){const a=Math.max(0,l-t.len);return {track:a?[at(0,0),at(a,0)]:null,cut:[at(a,-w),at(l,-w),at(l,w),at(a,w),at(a,-w)]}}
    if(t.kind==='punch')return {cut:[at(-.6,-w),at(l,-w),at(l,w),at(-.6,w)]};
    if(t.kind==='block')return {cut:[[q.x0,q.y0],[q.x1,q.y0],[q.x1,q.y1],[q.x0,q.y1],[q.x0,q.y0]]};
    for(let i=0;i<=24;i++){
      if(t.kind==='shave'){const u=i/24;out.push(at(u*l,t.w*(1-Math.abs(2*u-1)**2.4)**.75))}
      else{const a=Math.PI*i/24;out.push(at(t.len*Math.sin(a),w*Math.cos(a)))}
    }
    return {cut:out}
  }
  function polygon(path,points,X,Y){points.forEach((p,i)=>i?path.lineTo(X(p[0]),Y(p[1])):path.moveTo(X(p[0]),Y(p[1])));path.closePath()}
  const smooth=t=>{t=Math.max(0,Math.min(1,t));return t*t*(3-2*t)};
  const turnOf=p=>{const a=p.turn-Math.atan2(p.s,p.c);return a-2*Math.PI*Math.round(a/2/Math.PI)};
  // The tissue leaves the section: what surrounds it fades to clear glass, then each piece turns and settles on the new slide.
  function drawLift(X,Y,glass){
    const now=performance.now(),t=now-lift.t0;
    dirty=true;
    if(lift.step==='near'){
      for(const c of lift.cuts)drawCut(c,X,Y);
      if(!flight&&(!missing||t>2600)){lift.step='fade';lift.t0=now}
    }else if(lift.step==='fade'){
      const k=smooth(t/520),path=new Path2D();path.rect(0,0,cv.width,cv.height);
      for(const c of lift.cuts)polygon(path,c,X,Y);
      // Take the picture of each piece before anything is drawn over it.
      if(t>=520)lift.shots=lift.fresh.map((p,i)=>shot(p,lift.cuts[i],X,Y));
      ctx.save();ctx.globalAlpha=k;ctx.fillStyle=glass;ctx.fill(path,'evenodd');ctx.restore();
      if(lift.shots){lift.s=view.s;lift.step='move';lift.t0=now;open(lift.b)}
    }else{
      const k=smooth(t/950),done=t>=950;
      if(done&&lift.step==='move'&&(!missing||t>5000)){lift.step='settle';lift.t0=now}
      const fade=lift.step==='settle'?1-smooth((now-lift.t0)/260):1;
      for(const {p,image,x,y,ox,oy} of lift.shots){
        const m=[p.X,p.Y],cx=x+(X(m[0])-x)*k,cy=y+(Y(m[1])-y)*k,z=(lift.s/view.s)**k;
        ctx.save();ctx.globalAlpha=fade;ctx.translate(cx,cy);ctx.rotate(turnOf(p)*k);ctx.scale(z,z);ctx.drawImage(image,-ox,-oy);ctx.restore()
      }
      if(lift.step==='settle'&&fade<=0){lift=null;refresh();updateLink()}
    }
  }
  function shot(p,cut,X,Y){
    const xs=cut.map(q=>X(q[0])),ys=cut.map(q=>Y(q[1])),x0=Math.floor(Math.min(...xs))-2,y0=Math.floor(Math.min(...ys))-2;
    const image=document.createElement('canvas'),g=image.getContext('2d');
    image.width=Math.max(1,Math.min(4096,Math.ceil(Math.max(...xs))+2-x0));image.height=Math.max(1,Math.min(4096,Math.ceil(Math.max(...ys))+2-y0));
    const path=new Path2D();polygon(path,cut,v=>X(v)-x0,v=>Y(v)-y0);g.clip(path);g.drawImage(cv,-x0,-y0);
    // Its middle on the glass is this point of the section.
    const mx=p.x+p.mu*p.c-p.mv*p.s,my=p.y+p.mu*p.s+p.mv*p.c;
    return {p,image,x:X(mx),y:Y(my),ox:X(mx)-x0,oy:Y(my)-y0}
  }
  function drawCut(cut,X,Y){
    // The line stays open where the instrument came in from outside.
    let run=[];const runs=[run];
    for(const q of [...cut,cut[0]]){if(q[2]){if(run.length)runs.push(run=[])}else run.push(q)}
    for(const r of runs)if(r.length>1)twice(r,X,Y,1.7)
  }
  function drawSite(X,Y){
    const b=biopsy;
    b.cuts??=b.pieces.map(p=>eng.biopsy.cut(p));
    b.pieces.forEach((p,i)=>{
      const q=b.samples[p.n],l=Math.hypot(q.x1-q.x0,q.y1-q.y0);
      if(p.kind==='core'&&!p.part&&p.u0>.5)twice([[q.x0,q.y0],[q.x0+(q.x1-q.x0)*p.u0/l,q.y0+(q.y1-q.y0)*p.u0/l]],X,Y,1.5,[5,5]);
      drawCut(b.cuts[i],X,Y);
      if(b.samples.length>1&&!p.part)number(p.n+1,X(b.cuts[i][0][0]),Y(b.cuts[i][0][1]))
    })
  }
  // On the slide, the numbers stand to the left of the samples. In pixels of the page
  function badges(){
    return biopsy.samples.length<2?[]:biopsy.pieces.filter(p=>!p.part).map(({n,seen:[a,b,,d]})=>({n:n+1,x:W/2+(a*1000-view.x)/view.s-15,y:H/2+((b+d)*500-view.y)/view.s}))
  }
  // The cut in the section, as points in pixels of the page, for captions to keep clear of
  const cutPoints=()=>plane===3?[]:(biopsy?.cuts||[]).flat().filter(q=>!q[2]).map(([x,y])=>[W/2+(x*1000-view.x)/view.s,H/2+(y*1000-view.y)/view.s]);
  function number(n,x,y){
    ctx.save();ctx.translate(x,y);ctx.scale(dpr,dpr);ctx.beginPath();ctx.arc(0,0,9,0,7);ctx.fillStyle=ink;ctx.fill();ctx.lineWidth=1.5;ctx.strokeStyle='#fffd';ctx.stroke();
    ctx.fillStyle='#fff';ctx.font='600 11px "IBM Plex Mono",Menlo,monospace';ctx.textAlign='center';ctx.textBaseline='middle';ctx.fillText(n,0,.5);ctx.restore()
  }
  function draw(X,Y,glass){
    ctx.save();ctx.setTransform(1,0,0,1,0,0);ctx.lineCap=ctx.lineJoin='round';
    if(lift)drawLift(X,Y,glass);
    else if(plane===3)for(const {n,x,y} of badges())number(n,x*dpr,y*dpr);
    else if(!asking){
      if(biopsy)drawSite(X,Y);
      if(armed){
        if(ghost){const {track,cut}=outline(ghost);if(track)twice(track,X,Y,1.5,[5,5]);twice(cut,X,Y,1.7)}
        else if(stroke&&kinds[kind].line){const [a,b,c,d]=stroke.at;twice(kind==='excision'?[[a,b],[c,b],[c,d],[a,d],[a,b]]:[[a,b],[c,d]],X,Y,1.5,[4,5])}
      }
    }
    ctx.restore()
  }
  // While the tissue is on its way, its place on the new slide stays empty.
  function hold(X,Y){
    if(!lift?.shots||lift.step==='settle')return;
    const path=new Path2D();path.rect(0,0,cv.width,cv.height);
    for(const {box:[a,b,c,d]} of lift.fresh)path.rect(X(a),Y(b),X(c)-X(a),Y(d)-Y(b));
    ctx.clip(path,'evenodd')
  }

  // ---- pointer and keys ----
  const mm=e=>slidePoint(e.clientX,e.clientY).map(v=>v/1000);
  // Returns true where the pointer belongs to the instrument. Shift moves the slide as usual, and so do two fingers.
  function down(e){
    if(lift)return true;
    if(!armed||e.button!==0||e.shiftKey||pts.size)return false;
    if(stroke){
      // A second finger. Hand the first one over, and let the two move and zoom.
      if(stroke.touch){pts.set(stroke.id,[stroke.px,stroke.py]);stroke=ghost=null;dirty=true;return false}
      return true
    }
    stopFlight();
    const [x,y]=mm(e);
    stroke={id:e.pointerId,touch:e.pointerType==='touch',at:[x,y,x,y],px:e.clientX,py:e.clientY};
    try{cv.setPointerCapture(e.pointerId)}catch{}
    if(!kinds[kind].line)look(stroke.at);
    dirty=true;return true
  }
  function move(e){
    if(lift)return true;
    if(!armed||pts.size)return false;
    const [x,y]=mm(e);
    if(stroke){
      if(e.pointerId!==stroke.id)return true;
      stroke.px=e.clientX;stroke.py=e.clientY;
      stroke.at=kinds[kind].line?[stroke.at[0],stroke.at[1],x,y]:[x,y,x,y];look(stroke.at);dirty=true;return true
    }
    if(e.pointerType==='touch'||e.buttons)return false;
    hover=[e.clientX,e.clientY];whereSoon();
    if(!kinds[kind].line)look([x,y,x,y]);
    return true
  }
  async function up(e){
    const {at}=stroke,k=kind;stroke.id=null;
    const q=await aim(at);
    stroke=again=null;dirty=true;
    if(!armed||k!==kind)return;
    if(q&&eng.biopsy.fits(eng.biopsy.lay([...(biopsy?.samples||[]),q])))return take(q);
    ghost=null;
    note.textContent=q?'There is no room for it on this slide.':kinds[k].none||(k==='needle'?'Drag farther, and end in the tissue.':'Drag farther across the tissue.')
  }
  const end=e=>{
    if(!stroke||e.pointerId!==stroke.id)return false;
    if(e.type==='pointerup')up(e);else if(e.type==='pointercancel'){stroke=ghost=null;dirty=true}
    return true
  };
  // B goes from the section to the instruments, and between a biopsy and its site.
  function key(k){
    if(k==='b'||k==='B'){if(lift)return true;if(plane===3)site();else if(armed)arm(false);else if(biopsy)back();else arm(true);return true}
    if(k==='Escape'&&armed){arm(false);if(biopsy)back();return true}
    return false
  }
  // The button starts a new slide. "Add another" keeps the one there is.
  button.onclick=()=>{
    if(lift)return;
    button.blur();
    if(armed)return arm(false);
    if(plane===3)site();
    biopsy=slideView=null;arm(true);scheduleLink()
  };
  tools.onclick=e=>{const b=e.target.closest('[data-tool]');if(b)arm(true,b.dataset.tool)};
  $('biopsySite').onclick=()=>{if(plane===3)site();else{armed=false;back()}};
  $('biopsyMore').onclick=()=>arm(true);
  $('biopsyClose').onclick=()=>{if(armed&&biopsy){arm(false);back()}else if(armed)arm(false);else close()};

  return {
    draw,hold,down,move,end,key,open,drop,refresh,place,frame,siteFrame,badges,cutPoints,
    armed:()=>armed,lifting:()=>!!lift,
    now:()=>({armed,kind:armed?kind:null,text:biopsy?.text||'',code:biopsy?slideAddress():'',organ:biopsy?.organ?.trim()||'',site:!!biopsy&&plane!==3,lifting:!!lift,ghost,pieces:biopsy?.pieces.map(p=>p.seen)||[]})
  }
})();
