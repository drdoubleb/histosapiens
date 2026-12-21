// Measure a dedicated Chromium instance as a real slide opens and zooms.
// CHROME=/usr/bin/chromium node tools/memory.js [build/ref/index.html]
// Linux PSS includes the workers' native and JavaScript allocations. Sum all
// Chromium processes separately to include the GPU, helpers and browser.
const fs=require('node:fs'),path=require('node:path'),{browser,ROOT}=require('./lib');
const file=path.resolve(process.argv[2]||path.join(ROOT,'index.html'));
const width=Number(process.env.WIDTH||1536),height=Number(process.env.HEIGHT||864);
const deviceScaleFactor=Number(process.env.DPR||1.25),cores=Number(process.env.CORES||12),memory=Number(process.env.GIB||8);
const mib=kb=>Math.round(kb/1024);
(async()=>{
  if(!fs.existsSync('/proc/self/smaps_rollup'))throw Error('This measurement needs Linux /proc with smaps_rollup');
  const b=await browser();
  let timer;
  try{
    const pg=await b.newPage({viewport:{width,height},deviceScaleFactor,reducedMotion:'reduce'}),url='http://localhost/index.html';
    const cdp=await b.newBrowserCDPSession(),errors=[];
    pg.on('pageerror',e=>errors.push(e.message));
    pg.on('crash',()=>console.error('Page crashed'));
    await pg.route('**/*',r=>r.request().url()===url?r.fulfill({path:file}):r.abort());
    await pg.addInitScript(({cores,memory})=>Object.defineProperties(navigator,{
      hardwareConcurrency:{value:cores},deviceMemory:{value:memory||undefined}
    }),{cores,memory});
    console.log(b.version(),file,width+'x'+height+' @ '+deviceScaleFactor,cores+' cores',memory?memory+' GiB hint':'no memory hint');
    let peak=0,rendererPeak=0;
    async function sample(){
      let total=0,renderer=0;
      for(const {type,id} of (await cdp.send('SystemInfo.getProcessInfo')).processInfo){
        let data;
        try{data=fs.readFileSync('/proc/'+id+'/smaps_rollup','utf8')}
        catch(e){if(['ENOENT','ESRCH'].includes(e.code))continue;throw e}
        const size=Number(data.match(/^Pss:\s+(\d+)/m)[1]);
        total+=size;if(type==='renderer')renderer+=size
      }
      if(!renderer)throw Error('Missing renderer memory data');
      peak=Math.max(total,peak);rendererPeak=Math.max(renderer,rendererPeak);
      return {rendererMiB:mib(renderer),browserMiB:mib(total)}
    }
    console.log('blank',await sample());
    let measuring=false;
    timer=setInterval(async()=>{
      if(measuring)return;
      measuring=true;
      try{await sample()}catch(e){errors.push(e.message)}finally{measuring=false}
    },500);
    const start=Date.now();
    await pg.goto(url,{timeout:180000});
    for(let step=0;step<=3;step++){
      if(step)await pg.keyboard.press('+');
      await pg.waitForFunction(()=>window.histo&&histo.tiles()>0&&!histo.flying()&&!histo.pending()&&!histo.queued(),null,{timeout:240000});
      await pg.waitForTimeout(300);
      const state=await pg.evaluate(()=>({workers:histo.workers(),tiles:histo.tiles(),room:histo.room(),scale:histo.view()[2]}));
      console.log('zoom '+2**step+'x',JSON.stringify({...state,...await sample(),elapsedMs:Date.now()-start}))
    }
    console.log('peak MiB',JSON.stringify({renderer:mib(rendererPeak),browser:mib(peak)}));
    if(errors.length)throw Error(errors.join('\n'))
  }finally{clearInterval(timer);await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
