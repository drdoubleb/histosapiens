// Run after node build.js. Same splenic red pulp in both MPNs.
const assert=require('node:assert/strict'),{engine,rng,raster}=require('./lib');
const E=engine(),at=(x,y,p=.25)=>E.identify(x,y,p);
const mx=129172.5,my=626138.4;

for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');E.setStain('');
  const map=[];
  for(let x=108000;x<144000;x+=1000)for(let y=562000;y<686000;y+=1000)map.push([x,y,at(x,y,31).organ]);
  const normal=map.filter(q=>q[2].startsWith('Spleen')).length;
  const tile=raster(E,129.26,625.3968,2610,96);
  for(const id of ['pmf','pv','cml','pre-pmf','et','']){
    E.setPathology(id);
    const expanded=id==='pmf'||id==='cml';
    let area=0;
    for(const [x,y,org] of map){
      const here=at(x,y,31).organ.startsWith('Spleen');
      if(here)area++;
      if(here!==org.startsWith('Spleen'))assert.ok(expanded&&here&&org==='Mesentery',[id,x,y,org].join(' '))
    }
    if(expanded){
      assert.ok(area>1.8*normal&&area<2.1*normal);
      assert.equal(at(124510,572010).organ,'Spleen');
      for(const [x,y] of [[130000,625000],[129260,625396.8],[mx,my],[130131.2,625031.6]]){
        const q=at(x,y);
        assert.equal(q.organ,'Spleen');
        assert.ok(q.part.startsWith(id.toUpperCase()+' · '),q.part)
      }
    }else{
      assert.equal(at(124510,572010).organ,'Mesentery');
      assert.equal(at(mx,my).part,'Splenic cord');
      if(!id)assert.deepEqual(raster(E,129.26,625.3968,2610,96),tile)
    }
  }
}
function redPulp(id){
  E.setPathology(id);E.setStain('');
  const rand=rng(8400);
  let erythroid=0,myeloid=0;
  for(let k=0;k<6500;k++){
    const part=at(128000+rand()*4000,623000+rand()*4000).part;
    if(part.endsWith('splenic erythroblast'))erythroid++;
    if(/splenic (myeloid precursor|metamyelocyte|band form|segmented granulocyte)$/.test(part))myeloid++
  }
  assert.match(at(mx,my).part,/splenic megakaryocyte$/);
  E.setStain('cd61');
  let area=0;
  for(let x=-30;x<=30;x++)for(let y=-30;y<=30;y++){
    const {rgb:[r,g,b],part}=at(mx+x,my+y);
    if(r>g+20&&g>b+9&&part.endsWith('megakaryocyte'))area++
  }
  assert.ok(area>90);
  return{erythroid,myeloid,area}
}
const pmf=redPulp('pmf'),cml=redPulp('cml');
assert.ok(pmf.erythroid>2*cml.erythroid&&pmf.myeloid>500&&cml.myeloid>pmf.myeloid*1.3);
assert.ok(pmf.area>2*cml.area);
console.log('MPN spleen anatomy, lineage sampling and CD61-positive area (µm²)',{pmf,cml});
