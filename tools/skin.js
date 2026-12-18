// Trace the visible layers in the built slide. Run node build.js, then node tools/skin.js.
const assert=require('node:assert/strict'),{engine,BUILD,stops,fitHEY}=require('./lib.js'),E=engine(BUILD);
// A melanocyte belongs to the basal row when tracing the layers.
function layer(x,y,px){
  const {part}=E.identify(x,y,px);
  return part==='Melanocyte'?'Stratum basale':part
}
const sites=[ // plane, name, start (mm), inward direction, length (um), thick skin
  [0,'scalp',-6,-0.02,0,1,190],
  [0,'thigh',171.04,1060.2,-1,0,240],
  [0,'trunk',-154.18,597.5,1,0,230],
  [0,'palm',328.7,857,-1,0,760,true],
  [0,'heel',94.883,1753.12,0,-1,850,true],
  [1,'eyelid',-85.95,110.6,1,0,130]
];
function layers([pl,name,x,y,dx,dy,length,thick],px=0.5){
  E.setPlane(pl);
  const labels=[],order=['Stratum corneum','Stratum granulosum','Stratum spinosum','Stratum basale','Papillary dermis'];
  if(thick)order.splice(1,0,'Stratum lucidum');
  let keratin=0,total=0;
  for(let d=0;d<length;d+=0.5){
    const part=layer(x*1000+d*dx,y*1000+d*dy,px);
    if(!labels.length&&part!=='Stratum corneum')continue;
    if(part!==labels.at(-1))labels.push(part);
    if(part==='Papillary dermis')break;
    if(part==='Stratum corneum')keratin+=0.5;
    total+=0.5
  }
  assert.deepEqual(labels,order,name+' at '+px+' um per pixel');
  return {keratin,total}
}

// Trace four millimetres of trunk. Omit hair canals and never count a gap across one.
function ridges(){
  E.setPlane(0);
  const depth=[],gaps=[],peaks=[];
  for(let y=595500;y<=599500;y+=5){
    let start,thickness=0;
    for(let x=-154400;x<-153800;x+=2){
      const part=layer(x,y,1);
      if(start===undefined){if(part==='Stratum corneum')start=x;continue}
      if(part==='Papillary dermis'){thickness=x-start;break}
      if(!part.startsWith('Stratum '))break
    }
    depth.push(thickness)
  }
  let last;
  for(let i=6;i<depth.length-6;i++){
    const d=depth[i],near=depth.slice(i-6,i+7);
    // Local maximum over 60 um, with at least 6 um of relief.
    if(near.includes(0)||d!==Math.max(...near)||d<=depth[i-1]||Math.min(near[0],near.at(-1))>d-6)continue;
    if(last!==undefined&&depth.slice(last,i).every(Boolean))gaps.push((i-last)*5);
    last=i;peaks.push(d)
  }
  const span=a=>Math.max(...a)-Math.min(...a);
  assert.ok(gaps.length>=12&&span(gaps)>45,'ridge spacing along the trunk');
  assert.ok(span(peaks)>30,'ridge depths along the trunk');
  console.log(peaks.length,'ridges, spacing',Math.min(...gaps),'to',Math.max(...gaps),'um')
}
function melanocyte(){
  const stop=stops().find(s=>s.t==='Melanocyte');
  E.setPlane(stop.pl||0);
  const at=(dx,dy,px=0.16)=>E.identify(stop.x*1000+dx,stop.y*1000+dy,px);
  for(const px of [0.12,0.5,1,2.5])assert.equal(at(0,0,px).part,'Melanocyte');
  assert.equal(at(0,0,5).part,'Stratum basale');
  assert.ok(at(2,2).rgb[1]>at(0,0).rgb[1]+50,'pale cytoplasm around the nucleus');
  // At this stop the surface is down and to the right. Sample the two poles of
  // the neighbouring keratinocyte and compare the brown pigment component.
  const above=at(7.2,-2.2),below=at(2.4,-7);
  for(const p of [above,below])assert.equal(p.part,'Stratum basale');
  assert.ok(fitHEY(above.rgb).Y>fitHEY(below.rgb).Y+0.25,'supranuclear cap towards the surface')
}
// Trace the granular layer along the heel. Count isolated dark profiles
// at most 1 um across, much shorter than the flattened nuclear profiles.
// The granules should blur into one band with the same mean colour.
function keratohyalin(){
  E.setPlane(0);
  function strip(px){
    const sum=[0,0,0];let n=0,tiny=0;
    for(let y=1752722;y<=1752724;y+=0.5){
      let run=0;
      for(let x=94823;x<94943;x+=0.125){
        const {organ,part,rgb}=E.identify(x,y,px);
        assert.equal(organ,'Skin');assert.equal(part,'Stratum granulosum');
        if(rgb[0]<105)run++;
        else{if(run&&run<=8)tiny++;run=0}
        for(let i=0;i<3;i++)sum[i]+=rgb[i];
        n++
      }
    }
    return {tiny,mean:sum.map(v=>v/n)}
  }
  const fine=strip(0.125),coarse=strip(3);
  assert.ok(fine.tiny>80&&coarse.tiny===0,'resolved keratohyalin granules');
  for(let i=0;i<3;i++)assert.ok(Math.abs(fine.mean[i]-coarse.mean[i])<4,'granular layer tone')
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const site of sites)for(const px of [0.125,1,4,16])layers(site,px);
  const m=Object.fromEntries(sites.map(site=>[site[1],layers(site)]));
  assert.ok(m.eyelid.total<m.thigh.total&&m.scalp.total<m.trunk.total);
  assert.ok(m.eyelid.keratin<m.thigh.keratin&&m.thigh.keratin<35);
  assert.ok(m.palm.keratin>100&&m.heel.keratin>m.palm.keratin+60);
  E.setPlane(0);
  const heel=y=>E.identify(94883,y,2).part;
  assert.equal(heel(1752610),'Papillary dermis');
  assert.equal(heel(1752536),'Meissner corpuscle');
  assert.equal(E.identify(92726,1750939,2).part,'Pacinian corpuscle');
  assert.equal(E.identify(95780,1750543,2).part,'Eccrine sweat gland');
  ridges();melanocyte();keratohyalin()
}
console.log('Skin layers, ridge variation, heel landmarks, melanocytes and keratohyalin passed in both sexes')
