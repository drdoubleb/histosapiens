// Speed. Milliseconds per 64-pixel tile at given places, reference build and working build; or the time and memory to set a plane up.
//   node tools/time.js plane sex "name cx_mm cy_mm" ...   tile time at 1, 4, 20 and 65 um per pixel at these places
//                                                         ("name cx cy cx2 [cy2]": a place that the change moved; the working build is timed at cx2, cy2)
//   node tools/time.js tour [plane sex]                   the same at ten tour stops spread over the plane: what a change costs everywhere else
//   node tools/time.js setup                              each plane: ms until the first sample, and megabytes of typed arrays it keeps
// Every figure comes from three rounds (ROUNDS=n for more). In each round each build runs in a process of its own, the two taking turns to go
// first, so neither is timed in the state the other left the JavaScript engine in. Before anything is timed the engine makes a tour of the plane
// (sixty of its stops, and the places asked for, at the four pixel sizes): a browser's worker has seen the whole slide by the time speed matters, and
// an engine that has only ever drawn one tissue is up to a quarter faster at it than it will be in use. The tile time printed is each build's
// best round (each round the best of six passes over 36 tiles: on a shared machine whatever else is running only ever adds time), reference ->
// working, then the change in each round, per cent. Tile time is processor time, not time by the clock, which also counts the time others
// were running. Set-up is given by the clock (the median of the rounds: it is what the reader waits for) and its change, round by round, in
// processor time.
// Believe a difference that keeps its sign over the rounds and is larger than their spread; identical builds differ by a few per cent.
const {engine,BUILD,REF,hasRef,BOX,PLANES,stops}=require('./lib.js'),{execFileSync}=require('child_process');
const a=process.argv.slice(2),ROUNDS=Math.max(1,+process.env.ROUNDS||3),PXS=[1,4,20,65];
const cpu=()=>{const u=process.cpuUsage();return (u.user+u.system)/1000};   // ms of processor time this process has used: on a shared machine the clock on the wall also counts the time others were running
const med=v=>{const s=v.slice().sort((p,q)=>p-q);return s.length%2?s[s.length>>1]:(s[s.length/2-1]+s[s.length/2])/2};
// n stops of the tour spread over the plane (those of the other sex left out), as [name, x_mm, y_mm]: ten to time, sixty to warm the engine with.
// Sixty and not ten: the JavaScript engine compiles one function into another only within a budget, and whether it does so for the functions
// every sample passes through depends on what it has drawn so far. After ten stops two builds could be left on different sides of that, and a
// build that had only reached the settled state sooner read 2 to 5% slower all over the slide at low power: reviews of two pull requests
// reported a cost that was not there. After sixty stops builds that draw alike time alike.
function tour(pl,sx,nmax){const S=stops().filter(s=>!s.home&&s.w&&(s.pl|0)===pl&&(s.sex===undefined||(s.sex|0)===sx)),n=Math.min(nmax||10,S.length),T=[];
  for(let i=0;i<n;i++){const s=S[Math.floor((i+0.5)*S.length/n)];T.push([String(s.t).replace(/\s+/g,'_').slice(0,22),s.x,s.y])}return T}

if(a[0]==='_setup'){const t0=process.hrtime.bigint(),c0=cpu(),pl=+a[2],E=engine(a[1],pl,0),b=BOX[pl];E.identify((b[0]+b[2])*500,(b[1]+b[3])*500,2);
  const ms=Number(process.hrtime.bigint()-t0)/1e6,cm=cpu()-c0;if(global.gc){global.gc();global.gc()}   // (what is kept, not what setting up left lying about)
  console.log(JSON.stringify([ms,process.memoryUsage().arrayBuffers/1048576,cm]));process.exit(0)}
if(a[0]==='_tiles'){const pl=+a[2],sx=+a[3],P=JSON.parse(a[4]),E=engine(a[1],pl,sx),t=new Uint8ClampedArray(64*64*4);E.identify(0,0,100);
  for(const [,cx,cy] of tour(pl,sx,60).concat(P))for(const px of PXS)for(let j=-1;j<1;j++)for(let i=-1;i<1;i++)E.renderTile(cx*1000+i*64*px,cy*1000+j*64*px,px,64,t);   // the tour
  const R=P.map(([,cx,cy])=>PXS.map(px=>{let best=1e9;
    for(let rep=0;rep<6;rep++){const t0=cpu();for(let j=-3;j<3;j++)for(let i=-3;i<3;i++)E.renderTile(cx*1000+i*64*px,cy*1000+j*64*px,px,64,t);
      const ms=(cpu()-t0)/36;if(ms<best)best=ms}return best}));
  console.log(JSON.stringify(R));process.exit(0)}

const dirs=hasRef()?[REF,BUILD]:[BUILD],child=(args,gc)=>JSON.parse(execFileSync(process.execPath,(gc?['--expose-gc']:[]).concat([__filename],args),{encoding:'utf8',maxBuffer:1<<26}));
const rounds=f=>{const out=[];for(let r=0;r<ROUNDS;r++){const res=[];for(const k of (r%2?[1,0]:[0,1]))if(dirs[k])res[k]=f(dirs[k],k);out.push(res)}return out};   // out[round][build]
const pct=(p,q)=>{const v=Math.round((q/p-1)*100);return (v>0?'+':'')+v};

if(a[0]==='setup'){for(const pl of [0,1,2]){const R=rounds(d=>child(['_setup',d,String(pl)],true)),f=k=>med(R.map(r=>r[k][0])).toFixed(0)+' ms, '+med(R.map(r=>r[k][1])).toFixed(1)+' MB';
    console.log(PLANES[pl].padEnd(11),dirs.length>1?'reference '+f(0)+'  |  working '+f(1)+'  |  processor time by round '+R.map(r=>pct(r[0][2],r[1][2])).join(' / ')+'%':'working '+f(0))}process.exit(0)}

let pl,sx,P;
if(a[0]==='tour'){pl=+a[1]||0;sx=+a[2]||0;P=tour(pl,sx)}
else if(a.length>=3){pl=+a[0];sx=+a[1];P=a.slice(2).map(p=>{const [nm,cx,cy,c2,d2]=p.trim().split(/\s+/);return c2===undefined?[nm,+cx,+cy]:[nm,+cx,+cy,+c2,d2===undefined?+cy:+d2]})}
else{console.log('usage: node tools/time.js plane sex "name cx cy" ...   |   node tools/time.js tour [plane sex]   |   node tools/time.js setup');process.exit(1)}
const R=rounds((d,k)=>child(['_tiles',d,String(pl),String(sx),JSON.stringify(P.map(p=>k&&p.length>3?[p[0],p[3],p[4]]:p.slice(0,3)))])),two=dirs.length>1,w=Math.max(14,...P.map(p=>p[0].length));
console.log(PLANES[pl]+(sx?' male':' female')+': ms per 64-pixel tile, '+(two?'reference -> working (the best round of each), and the change in each of '+ROUNDS+' rounds (%)':'working build, best of '+ROUNDS+' rounds'));
const sum=PXS.map(()=>[]);
P.forEach((p,i)=>{let s=p[0].padEnd(w);PXS.forEach((px,k)=>{const v=b=>Math.min(...R.map(r=>r[b][i][k]));
    s+=' | '+px+' um '+(two?v(0).toFixed(2)+' -> '+v(1).toFixed(2)+'  '+R.map(r=>pct(r[0][i][k],r[1][i][k])).join('/'):v(0).toFixed(2));if(two)sum[k].push(...R.map(r=>r[1][i][k]/r[0][i][k]))});
  console.log(s)});
if(two&&P.length>1)console.log('all places'.padEnd(w)+PXS.map((px,k)=>' | '+px+' um median change '+pct(1,med(sum[k]))+'%').join(''));
