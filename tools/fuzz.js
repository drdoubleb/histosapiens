// Random samples around every tour stop and a few other places, at random magnifications: every sample must have a colour.
//   node tools/fuzz.js [samples_per_place=6000]      ends "... bad 0"; exits 1 otherwise
// Catches NaN colours, exceptions and endless loops in tissue code. About a minute.
const {engine,BUILD,BOX,places,rng}=require('./lib.js');
const N=+process.argv[2]||6000,E=engine(BUILD),rnd=rng(99),t0=Date.now();
const P=places();
let bad=0,n=0;const labels=new Set();
for(const [cx,cy,w,pl,sx,name] of P){E.setPlane(pl);E.setSex(sx);
  for(let i=0;i<N;i++){const ww=Math.max(w,800),x=cx*1000+(rnd()-0.5)*ww*1.5,y=cy*1000+(rnd()-0.5)*ww*1.5,px=Math.pow(2,rnd()*9-2.5);
    try{const q=E.identify(x,y,px);n++;labels.add(q.organ+'|'+q.part);if(!q.rgb||q.rgb.some(v=>!(v>=0&&v<=255))){bad++;if(bad<8)console.log('BAD',name,pl,sx,x,y,px,JSON.stringify(q))}}
    catch(e){bad++;if(bad<8)console.log('ERR',name,pl,sx,x,y,px,e.stack.split('\n').slice(0,3).join(' | '))}}}
// A new worker may be asked for the overview of a case before its first tile, so nothing may wait for a closer view.
// Draw it as the page does, 92 pixels wide.
for(const [id,pl] of [['ett',1],['lch',0]]){const F=engine(BUILD),[x0,y0,x1,y1]=BOX[pl],px=Math.max((x1-x0)/92,(y1-y0)/258)*1000,t=new Uint8ClampedArray(64*64*4);F.setPlane(pl);F.setSex(0);F.setPathology(id);n++;
  try{for(let y=y0*1000;y<y1*1000;y+=64*px)for(let x=(x0+x1)*500-46*px;x<x1*1000;x+=64*px)F.renderTile(x,y,px,64,t)}
  catch(e){bad++;console.log('ERR first overview',id,pl,e.stack.split('\n').slice(0,3).join(' | '))}}
console.log('fuzz: places',P.length,'samples',n,'bad',bad,'labels',labels.size,'ms',Date.now()-t0);if(bad)process.exit(1);
