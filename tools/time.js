// Speed. Milliseconds per 64-pixel tile at given places, reference build then working build; or the time and memory to set a plane up.
//   node tools/time.js plane sex "name cx_mm cy_mm" ...     tile time at 1, 4, 20 and 65 um per pixel
//   node tools/time.js setup                                each plane: ms until the first sample, and megabytes of typed arrays
// Each figure is the best of six runs, the builds taking turns. Even so, two identical builds can differ by a tenth on a shared machine:
// repeat, and believe only a difference that keeps its direction. Without a reference build only the working build is timed.
const {engine,BUILD,REF,hasRef,BOX,PLANES}=require('./lib.js'),{execFileSync}=require('child_process');
const a=process.argv.slice(2);
if(a[0]==='_setup'){const t0=process.hrtime.bigint(),pl=+a[2],E=engine(a[1],pl,0),b=BOX[pl];E.identify((b[0]+b[2])*500,(b[1]+b[3])*500,2);
  const ms=Number(process.hrtime.bigint()-t0)/1e6;console.log(ms.toFixed(0)+' ms, '+(process.memoryUsage().arrayBuffers/1048576).toFixed(1)+' MB');process.exit(0)}
if(a[0]==='setup'){for(const pl of [0,1,2]){const one=d=>execFileSync(process.execPath,[__filename,'_setup',d,String(pl)],{encoding:'utf8'}).trim();
    console.log(PLANES[pl].padEnd(11),hasRef()?'reference '+one(REF)+'  |  ':'','working '+one(BUILD))}process.exit(0)}
if(a.length<3){console.log('usage: node tools/time.js plane sex "name cx cy" ...   |   node tools/time.js setup');process.exit(1)}
const [pl,sx,...P]=a,mk=d=>{const E=engine(d,+pl,+sx);E.identify(0,0,100);return E},L=hasRef()?[mk(REF),mk(BUILD)]:[mk(BUILD)],t=new Uint8ClampedArray(64*64*4);
for(const p of P){const [nm,cx,cy]=p.trim().split(/\s+/);let s=nm.padEnd(14);
  for(const px of [1,4,20,65]){const best=L.map(()=>1e9);
    for(let rep=0;rep<6;rep++)L.forEach((E,e)=>{const t0=process.hrtime.bigint();   // builds take turns, and each keeps its best of six: the first runs are slow while the engine warms up
      for(let j=-3;j<3;j++)for(let i=-3;i<3;i++)E.renderTile(cx*1000+i*64*px,cy*1000+j*64*px,px,64,t);const ms=Number(process.hrtime.bigint()-t0)/1e6/36;if(ms<best[e])best[e]=ms});
    s+=' | '+px+' um '+best.map(v=>v.toFixed(2)).join(' -> ')}
  console.log(s)}
