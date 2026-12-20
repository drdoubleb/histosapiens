// Circulating profiles in the myeloproliferative neoplasms.
// Run node tools/mpn-blood.js after node build.js.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib');
const E=engine(),at=(x,y,px=0.25)=>E.identify(x,y,px),
  dab=([r,g,b])=>r-g>12&&g-b>10&&b<115;
const fields={
  pv:[[45814.2,477874.1,'erythrocyte'],[45758.9,477838.5,'platelet']],
  et:[[45874.1,477775.4,'platelet'],[45868.6,477742.7,'large platelet']],
  'pre-pmf':[[45885.2,477761.9,'neutrophil'],[45868.6,477742.7,'large platelet']],
  pmf:[[45866.9,477949.6,'teardrop cell'],[45839,477842.6,'nucleated red cell'],[45656.3,477996.7,'myelocyte']],
  cml:[[45835.7,477841.8,'myelocyte'],[45771.6,477844.3,'basophil'],[45882.7,477739.7,'metamyelocyte'],
    [45796.8,477774.8,'band neutrophil'],[45815.4,477840.1,'neutrophil']]
};
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [id,details] of Object.entries(fields)){
    E.setPathology(id);
    const label=(id==='pre-pmf'?'Pre-PMF':id.toUpperCase())+' · ';
    assert(at(45806,477831).part.startsWith(label),id);
    assert(at(-14994,548023.5).part.startsWith(label),id+' in the vena cava');
    for(const [x,y,part] of details){
      E.setStain();
      const base=at(x,y);
      assert.equal(base.part,label+part);
      E.setStain('cd61');
      assert.equal(at(x,y).part,base.part);
      assert.equal(dab(at(x,y).rgb),part.includes('platelet'),base.part);
      E.setStain();
      assert.deepEqual(at(x,y),base)
    }
  }
  E.setPathology('');E.setStain('cd61');
  assert.equal(at(45936.42,478274.58).part,'Platelet');
  assert(dab(at(45936.42,478274.58).rgb));
  E.setStain()
}

// Measure the relative areas of profiles over a different, much wider
// field. These fractions are deliberately not counts per blood volume.
E.setSex(0);
const r=rng(8349),points=Array.from({length:7200},()=>[45806+1600*(r()-0.5),477831+1400*(r()-0.5)]),
  area={};
let max=0;
for(const id of Object.keys(fields)){
  E.setPathology(id);
  const a=area[id]={red:0,tear:0,platelet:0,gran:0,neut:0,young:0};
  for(const stain of ['','cd61']){
    E.setStain(stain);
    let prev;
    for(const px of [0.25,1,2,3,4,8,32]){
      const mean=[0,0,0];
      for(const [x,y] of points){
        const {part,rgb}=at(x,y,px);
        for(let i=0;i<3;i++)mean[i]+=rgb[i]/points.length;
        if(!stain&&px===0.25){
          if(part.endsWith('erythrocyte'))a.red++;
          if(part.endsWith('teardrop cell'))a.tear++;
          if(part.endsWith('platelet'))a.platelet++;
          if(part.endsWith('neutrophil'))a.neut++;
          if(/nucleated red cell|myelocyte/.test(part))a.young++;
          if(/neutrophil|myelocyte|basophil|eosinophil/.test(part))a.gran++
        }
      }
      if(prev)for(let i=0;i<3;i++)max=Math.max(max,Math.abs(mean[i]-prev[i]));
      prev=mean
    }
  }
}
const {pv,et,'pre-pmf':pre,pmf,cml}=area;
assert(pv.red>et.red+0.08*points.length,'erythrocytosis');
assert(et.platelet>2*Math.max(pv.platelet,pmf.platelet,cml.platelet),'thrombocytosis');
assert(pre.platelet>0.6*et.platelet&&pre.platelet>2*pmf.platelet,'thrombocytosis in pre-PMF');
assert(pre.neut>1.5*et.neut&&pre.gran<cml.gran,'mature neutrophilia in pre-PMF');
assert(!pre.tear&&!pre.young&&pmf.young>0,'leukoerythroblastosis confined to overt PMF in the pair');
assert(pmf.tear>0.02*points.length&&pmf.red+pmf.tear<et.red,'dacrocytes and anemia');
assert(cml.gran>3*Math.max(pv.gran,et.gran,pmf.gran),'granulocytosis');
assert(max<6,'largest step in field mean '+max);
console.log('MPN blood profiles and CD61 passed. Largest step in mean RGB '+max.toFixed(2));
