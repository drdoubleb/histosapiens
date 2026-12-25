// The two deep sarcomas replace the same part of the left vastus
// lateralis. Check the outline against LGFMS and its contents against
// the native muscle in both anatomies. Distances in µm.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px),brown=({rgb:[r,g,b]})=>r>b+25&&r>g+15;
const stop=(id,c='wdlps')=>E.pathologies.find(v=>v.id===c).stops.find(s=>s.id===id);
const camera=({x,y,pl,w,h})=>[x,y,pl,w,h];
assert.deepEqual(camera(stop('muscle-interface')),camera(stop('muscle-interface','lgfms')));
assert.equal(stop('fatty-lobules').compareId,'alternating-zones');
assert.deepEqual(camera(stop('fatty-lobules')),camera(stop('alternating-zones','lgfms')));
function outline(id,prefix){
  E.setPathology(id);
  const points=[];
  for(let x=131000;x<=159000;x+=1000)for(let y=1045000;y<=1118000;y+=1000)
    if(at(x,y,4).part.startsWith(prefix))points.push([x,y]);
  return points
}
// Count separate fluorescent foci in a 12 µm square. A cluster of
// overlapping red signals may resolve to just one focus. Check each
// signal against the nuclear profile drawn in H&E at that position.
function signals(cx,cy,label){
  // An empty border keeps neighboring rows separate in the flood fill.
  const n=51,mask=new Uint8Array(n*n),counts=[0,0,0];
  let blue=0;
  E.setStain('mdm2-fish');
  for(let i=1;i<n-1;i++)for(let j=1;j<n-1;j++){
    const u=cx+(i-25)/4,v=cy+(j-25)/4,{part,rgb:[r,g,b]}=at(u,v);
    if(part===label&&b>Math.max(r,g)+45)blue++;
    if(Math.abs(r-g)<=90)continue;
    E.setStain();
    assert.equal(at(u,v).part,label,'probe outside the nucleus');
    E.setStain('mdm2-fish');
    mask[j*n+i]=r>g?1:2
  }
  assert(blue>100,label+' DAPI');
  function clear(k,color){
    if(mask[k]!==color)return 0;
    mask[k]=0;
    return 1+clear(k-n,color)+clear(k+n,color)+clear(k-1,color)+clear(k+1,color)
  }
  for(let k=0;k<mask.length;k++){
    const color=mask[k];
    if(color&&clear(k,color)>1)counts[color]++
  }
  return counts.slice(1)
}
const fish=stop('mdm2-fish'),x=fish.x*1000,y=fish.y*1000;
// A direct link can request an overview before a worker has rendered
// any high-power tiles or initialized the fine section textures.
function overview(){
  const tile=new Uint8ClampedArray(64*64*4);
  E.renderTile(116000,1040000,1024,64,tile);
  return tile
}
E.setPathology('wdlps');E.setStain('mdm2-fish');
const cold=overview();
at(x,y);
assert.deepEqual(overview(),cold);
const atypical='ALT · atypical stromal cell',bland='ALT · bland stromal cell';
for(const marker of ['mdm2','cdk4','mdm2-fish']){
  const s=stop(marker);
  assert.equal(s.stain,marker);
  assert.deepEqual([s.x,s.y],[fish.x,fish.y])
}
for(const sex of [0,1]){
  E.setSex(sex);E.setStain();
  const mass=outline('wdlps','ALT · ');
  assert(mass.length>1000);
  assert.deepEqual(mass,outline('lgfms','LGFMS · '));
  E.setPathology('');
  for(const [u,v] of mass)assert(['Vastus lateralis','Muscle spindle'].includes(at(u,v,4).organ));
  const nearby=()=>[130000,134500,157000,159500,164000,-145000].map(u=>at(u,1080000));
  const original=nearby(),muscle=at(x,y);
  E.setPathology('wdlps');
  assert.deepEqual(nearby(),original,'femur, muscle, fascia, subcutis and opposite thigh');
  const edge=[];
  for(let u=135400;u<135900;u+=3){
    const {part}=at(u,1080000);
    if(part.startsWith('ALT · ')&&part!==edge.at(-1))edge.push(part)
  }
  assert.deepEqual(edge,['ALT · compressed muscle','ALT · fibrous rim','ALT · adipocytes']);
  assert.equal(at(x,y).part,atypical);
  assert.equal(at(x-30,y-21).part,bland);
  const positive=[];
  for(const marker of ['mdm2','cdk4']){
    E.setStain(marker);
    assert(brown(at(x,y))&&!brown(at(x-30,y-21)),marker);
    let count=0;
    for(let i=-120;i<=120;i+=3)for(let j=-120;j<=120;j+=3){
      const q=at(x+i,y+j);
      if(brown(q)){assert.equal(q.part,atypical);count++}
    }
    positive.push(count)
  }
  assert(positive[1]>positive[0]&&positive[0]>0,'CDK4 labels more nuclei than MDM2 here');
  const [red,green]=signals(x,y,atypical);
  assert(green===2&&red>2*green,'amplified MDM2 relative to CEP12');
  assert.deepEqual(signals(x-30,y-21,bland),[2,2],'balanced neighboring nucleus');
  // LGFMS shows MUC4 in spindle cell cytoplasm. ALT remains negative
  // across the same patch and in the enlarged stromal nucleus.
  E.setStain('muc4');
  assert(!brown(at(x,y)));
  for(const id of ['wdlps','lgfms']){
    E.setPathology(id);
    let positive=0;
    for(let u=145930;u<146070;u+=3)for(let v=1080950;v<1081090;v+=3)
      if(brown(at(u,v)))positive++;
    if(id==='wdlps')assert.equal(positive,0);
    else assert(positive>100)
  }
  E.setStain();E.setPathology('');
  assert.deepEqual(at(x,y),muscle)
}
console.log('Deep thigh ALT, muscle interface, nuclear markers and MDM2 FISH passed.');
