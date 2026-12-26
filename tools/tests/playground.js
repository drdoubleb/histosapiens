// After node build.js, run CHROME=/path/to/chromium node tools/tests/playground.js.
const assert=require('node:assert/strict'),path=require('node:path'),{browser,ROOT}=require('../lib.js');
const PAGE='http://localhost/slide/index.html';
(async()=>{
  const b=await browser(),errors=[],url=new URL('playground.html',PAGE).href;
  async function open(options){
    const pg=await b.newPage({...options,reducedMotion:'reduce'});
    pg.on('pageerror',e=>errors.push(e.message));
    await pg.route(/^https?:/,r=>r.abort());
    await pg.route(PAGE,r=>r.fulfill({path:path.join(ROOT,'index.html')}));
    await pg.route(url,r=>r.fulfill({path:path.join(ROOT,'playground.html')}));
    return pg
  }
  try{
    // Hold the slide workers. The companion page must draw independently
    // and preserve a visitor's existing view for the return trip.
    const pg=await open({viewport:{width:980,height:720}});
    await pg.addInitScript(()=>{window.Worker=class{postMessage(){}}});
    const hash='#case=scd&finding=sickled-cells';
    await pg.goto(PAGE+hash);
    await pg.click('#sections .playground');
    await pg.waitForURL(url+hash);
    assert.equal(await pg.locator('#back').evaluate(a=>a.href),PAGE+hash);
    const examples=pg.locator('#examples button'),steps=pg.locator('#steps button');
    const sliders=pg.locator('#variables input[type=range]'),formula=pg.locator('#formula');
    assert.equal(await examples.count(),4);
    assert.equal(await steps.count(),4);
    // Compare the completed canvas, allowing for a delayed render after editing.
    const pixels=async previous=>(await pg.waitForFunction(old=>{
      const c=document.querySelector('#field[aria-busy=false]');
      if(!c)return false;
      const data=c.getContext('2d').getImageData(0,0,c.width,c.height).data;
      let hash=1;
      for(let i=0;i<data.length;i++)hash=Math.imul(hash^data[i],16777619);
      return String(hash)!==old&&String(hash)
    },previous)).jsonValue();
    const links=new Set();
    for(let i=0;i<4;i++){
      if(i)await examples.nth(i).click();
      assert.equal(await examples.nth(i).getAttribute('aria-pressed'),'true');
      assert.equal(await steps.last().getAttribute('aria-pressed'),'true');
      const link=await pg.getAttribute('#slide','href');
      assert.match(link,/^index\.html#.+/);
      links.add(link);
      const initial=await pixels(),frames=[];
      for(let j=0;j<4;j++){
        await steps.nth(j).click();
        assert.equal(await steps.nth(j).getAttribute('aria-pressed'),'true');
        frames.push(await pixels())
      }
      assert.equal(new Set(frames).size,4,'Four distinct steps');
      assert.equal(frames[3],initial,'Repeatable final field');
      assert.equal(await sliders.count(),3);
      let changed=initial;
      for(const input of await sliders.all()){
        await input.press('End');
        changed=await pixels(changed)
      }
      await pg.click('#reset');
      assert.equal(await pixels(changed),initial);
      await pg.click('#suggest');
      const alternative=await pixels(initial);
      await pg.click('#suggest');
      assert.equal(await pixels(alternative),initial)
    }
    assert.equal(links.size,4);
    const original=await formula.inputValue(),before=await pixels();
    for(const input of ['window.ran=1','1 / 0']){
      await formula.fill(input);
      await pg.locator('#error').waitFor({state:'visible'});
      assert.equal(await pg.evaluate(()=>window.ran),undefined);
      if(input==='1 / 0'){
        await pg.click('#in');
        const enlarged=await pixels(before);
        await pg.click('#zoom');
        assert.equal(await pixels(enlarged),before)
      }
      await formula.fill(original);
      await pg.locator('#error').waitFor({state:'hidden'})
    }
    await formula.fill('('+original+') / 2');
    await pixels(before);
    await pg.click('#play');
    await pg.waitForFunction(()=>document.querySelectorAll('#steps button')[1].getAttribute('aria-pressed')==='true');
    await pg.click('#play');
    await pg.goto(PAGE);
    await pg.waitForSelector('#playground');
    assert.equal(await pg.getAttribute('#playground','href'),'playground.html');
    await pg.close();
    const phone=await open({viewport:{width:360,height:640},isMobile:true,hasTouch:true});
    await phone.goto(url);
    await phone.locator('#examples button').last().tap();
    await phone.locator('#suggest').tap();
    await phone.waitForSelector('#field[aria-busy=false]');
    assert.ok(await phone.evaluate(()=>document.documentElement.scrollWidth<=innerWidth));
    const field=await phone.locator('#field').boundingBox(),input=await phone.locator('#formula').boundingBox();
    assert.ok(field.y>=0&&field.y+field.height<input.y);
    assert.deepEqual(errors,[]);
    console.log('Offline playground navigation, redraws, equations, step playback and phone layout passed.')
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
