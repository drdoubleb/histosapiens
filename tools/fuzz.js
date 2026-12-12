// Random samples around every tour stop and a few other places, at random magnifications: every sample must have a colour.
//   node tools/fuzz.js [samples_per_place=6000]      ends "... bad 0"; exits 1 otherwise
// Catches NaN colours, exceptions and endless loops in tissue code. About a minute.
const {engine,BUILD,stops,rng}=require('./lib.js');
const N=+process.argv[2]||6000,E=engine(BUILD),rnd=rng(99),t0=Date.now();
// [x_mm, y_mm, width_um, plane, sex, name]
const P=stops().filter(s=>!s.home&&s.w).map(s=>[s.x,s.y,s.w,s.pl|0,s.sex|0,s.t]);
P.push([152,396.5,6000,0,0,'lymph node'],[58,922,6000,0,0,'inguinal node'],[-104,431,30000,1,0,'breast'],[11.5,958,20000,0,1,'testis'],[12,938.6,6000,0,1,'epididymis'],
  [-34.7,300,8000,1,0,'trachea'],[-60,690,20000,0,0,'adrenal'],[130,628,30000,0,0,'spleen'],[-100,730,60000,0,0,'kidney'],[36,120,40000,0,0,'cerebellum'],[20,700,30000,0,0,'pancreas'],[168,1060,12000,0,0,'body wall']);
let bad=0,n=0;const labels=new Set();
for(const [cx,cy,w,pl,sx,name] of P){E.setPlane(pl);E.setSex(sx);
  for(let i=0;i<N;i++){const ww=Math.max(w,800),x=cx*1000+(rnd()-0.5)*ww*1.5,y=cy*1000+(rnd()-0.5)*ww*1.5,px=Math.pow(2,rnd()*9-2.5);
    try{const q=E.identify(x,y,px);n++;labels.add(q.organ+'|'+q.part);if(!q.rgb||q.rgb.some(v=>!(v>=0&&v<=255))){bad++;if(bad<8)console.log('BAD',name,pl,sx,x,y,px,JSON.stringify(q))}}
    catch(e){bad++;if(bad<8)console.log('ERR',name,pl,sx,x,y,px,e.stack.split('\n').slice(0,3).join(' | '))}}}
console.log('fuzz: places',P.length,'samples',n,'bad',bad,'labels',labels.size,'ms',Date.now()-t0);if(bad)process.exit(1);
