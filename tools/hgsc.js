// Follow the ovarian mass and the peritoneal implants. The STIC and
// adjacent tubal epithelium have their own checks in stic.js.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib.js');
const E=engine(),hg=E.pathologies.find(c=>c.id==='hgsc'),rand=rng(15976);
assert.equal(hg.sex,0);
assert.deepEqual(hg.stains,['p53']);
E.setPathology(hg.id);
const at=(x,y)=>E.identify(x,y,0.25);
for(const [id,label] of [
  ['cyst-wall','papillary growth'],['papillary-cores','capillary'],
  ['slit-like-spaces','solid growth'],['necrotic-edge','tumor necrosis'],
  ['nuclear-atypia','pleomorphic nucleus'],['atypical-mitosis','atypical mitosis'],
  ['omental-p53','pleomorphic nucleus']
]){
  const s=hg.stops.find(st=>st.id===id);
  E.setPlane(s.pl);
  assert(at(s.x*1000,s.y*1000).part.endsWith(' · '+label),id)
}
// Check the actual tissue displaced, including the satellites. No iliac
// vessels, bowel or liver parenchyma should disappear under an implant.
for(const [plane,name,x0,y0,x1,y1,allowed] of [
  [0,'Right ovary',-67000,818000,-36000,851000,/^(Ovary|Mesentery)/],
  [0,'Left ovary',45000,836500,55000,846500,/^(Ovary|Mesentery)/],
  [0,'Liver surface',-60000,549000,-38000,553500,/^Mesentery$/],
  [1,'Greater omentum',-83500,703000,-76500,764000,/^Greater omentum$/],
  [1,'Rectouterine pouch',6400,875000,12200,878000,/^(Sigmoid mesocolon|Extraperitoneal fat)$/]
]){
  E.setPlane(plane);E.setPathology(hg.id);E.setStain();
  const sites=[],parts=new Set();
  for(let i=0;i<6000;i++){
    const x=x0+rand()*(x1-x0),y=y0+rand()*(y1-y0),q=at(x,y);
    if(!q.part.includes('serous carcinoma · '))continue;
    assert.equal(q.organ,name);
    sites.push([x,y,q.part]);parts.add(q.part.split(' · ')[1])
  }
  assert(sites.length>850,name);
  for(const part of ['papillary growth','fibrovascular core','slit-like space','solid growth'])
    assert(parts.has(part),name+' / '+part);
  E.setStain('p53');
  let nuclei=0,positive=0;
  for(const [x,y,part] of sites){
    const q=at(x,y),[r,,b]=q.rgb;
    assert.equal(q.part,part);
    if(/nucleus$/.test(part)){
      nuclei++;if(r>b+30)positive++
    }else if(/core$|desmoplasia$|necrosis$/.test(part))assert(r<b+15,part)
  }
  assert(nuclei>45&&positive>0.80*nuclei,name+' p53 '+positive+'/'+nuclei);
  E.setPathology('');E.setStain();
  for(const [x,y] of sites)assert.match(at(x,y).organ,allowed,name)
}
// Trace the contact between tumor, mesothelium and intact capsule. Test
// both sides at exactly the same locations with the case switched off.
E.setPlane(0);
for(const stain of ['','p53']){
  E.setStain(stain);E.setPathology('');
  const profile=()=>[551586,551590,551620,551890].map(y=>at(-45500,y));
  const liver=profile();
  assert.equal(liver[0].part,'Mesothelium');
  assert.equal(liver[1].part,"Glisson's capsule");
  assert.equal(liver[3].part,'Hepatic parenchyma');
  E.setPathology('hgsc');
  assert.equal(at(-45500,551580).organ,'Liver surface');
  assert.deepEqual(profile(),liver)
}
console.log('HGSC passed for both ovaries, omental and pelvic disease, capsular implants and p53.')
