// Follow tissue boundaries in the combined cases. All distances are in µm.
const assert=require('node:assert/strict'),{engine}=require('./lib.js'),E=engine();
function layers(x,y,dx,dy,n,px){
  const out=[];
  for(let i=0;i<n;i++){
    const part=E.identify(x+i*dx,y+i*dy,px).part.split(' · ').at(-1);
    if(part!==out.at(-1))out.push(part)
  }
  return out
}

E.setPathology('lfs');
// Three parallel cuts from adrenal tumor towards the perirenal fat.
// Only the middle cut should pass through the breach in the capsule.
const rim=y=>layers(-45400,y,20,0,95,60);
for(const y of [662950,665200])
  assert.deepEqual(rim(y),['Adrenocortical carcinoma','fibrous capsule','Adipose tissue'],'intact adrenal capsule at '+y);
assert.deepEqual(rim(664050),['Adrenocortical carcinoma','capsular invasion'],'continuous tongue of adrenal tumor');

E.setPathology('gorlin');
E.setStain('reticulin');
// Count black silver deposits independently of the blue counterstain.
// Sample both compartments in the same field of the cerebellar mass.
let islands=0,between=0,insideSilver=0,outsideSilver=0;
for(let y=125333;y<126667;y+=13)for(let x=-38667;x<-37333;x+=13){
  const {part,rgb}=E.identify(x,y,0.5),black=Math.max(...rgb)<90;
  if(/pale nodule|differentiating cell/.test(part)){islands++;if(black)insideSilver++}
  if(part.endsWith('internodular tumor')){between++;if(black)outsideSilver++}
}
assert(islands>1000&&between>3000,'pale nodules and cellular bands in the same field');
assert(insideSilver<0.01*islands,'reticulin spares the nodules');
assert(outsideSilver>0.05*between&&outsideSilver<0.25*between,'fine reticulin mesh between nodules');

E.setStain('');
E.setPlane(1);
assert.deepEqual(layers(-82360,212805,0,1,121,1),
  ['lumen','corrugated parakeratin','squamous lining','palisaded basal cells','fibrous wall'],
  'odontogenic keratocyst from lumen to wall');

// Two connections on the nodular carcinoma and four superficial buds.
// Across each neck, the tumor replaces the basal row. Between and beyond
// the necks, the basal cells should look exactly as they do on Normal.
const necks=[[-93819,77730],[-93946,78310],
  [-95142,84170],[-95171,84430],[-95204,84700],[-95274,84920]];
const sides=[[-93782,77550],[-93884,78000],[-93984,78470],
  [-95132,84060],[-95168,84290],[-95208,84590],[-95248,84810],[-95288,85050]];
for(const sex of [0,1]){
  E.setSex(sex);
  E.setPathology('');
  const sample=([x,y])=>E.identify(x,y,0.5),normal=sides.map(sample),basal=necks.map(sample);
  for(const q of [...normal,...basal])assert.equal(q.part,'Stratum basale');
  for(const id of ['bcc','gorlin']){
    E.setPathology(id);
    assert.deepEqual(sides.map(sample),normal,id+' preserved basal cells');
    necks.forEach((p,i)=>{
      const q=sample(p);
      assert.equal(q.part,'Basal cell carcinoma · basaloid nest',id+' attachment at '+p);
      assert.notDeepEqual(q.rgb,basal[i].rgb,id+' replaces the basal cell at '+p)
    });
    for(const [x,y] of necks)for(const dy of [-12,0,12])for(const px of [0.5,4])
      assert.deepEqual(layers(x-14,y+dy,1,0,36,px),['Stratum spinosum','basaloid nest'],
        id+' epidermal connection '+[x,y+dy]+' at '+px+' µm/px');
    assert.deepEqual(layers(-93840,77730,2,0,362,6),
      ['Stratum spinosum','basaloid nest','peripheral palisading','retraction cleft','mucinous stroma'],
      id+' cleft outside the palisade at the epidermal connection finding')
  }
}

// NF1 preserves the height of the epidermis, the melanocyte spacing,
// and the back of the iris. NF2 spares the facial nerves on both sides.
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology('');
  const at=(x,y)=>E.identify(x,y,0.25);
  const skin=Array.from({length:151},(_,i)=>at(105000,291350+i));
  const facial=[at(-32000,145400),at(35000,145700)];
  for(const q of facial)assert.match(q.organ,/Facial nerve/);
  E.setPathology('nf1');
  let basal=0;
  skin.forEach((q,i)=>{
    const r=at(105000,291350+i);
    if(q.part==='Stratum basale'){
      assert(r.rgb[2]<q.rgb[2]-20);basal++
    }else{
      assert.equal(r.part,q.part);
      if(q.part!=='Stratum spinosum')assert.deepEqual(r.rgb,q.rgb)
    }
  });
  assert(basal>=7);
  assert.deepEqual(layers(67734,1085410,1,0,100,0.25),['interfascicular epineurium','perineurium','expanded fascicle']);
  E.setPlane(1);
  assert.deepEqual(layers(-83200,114550,1,0,410,0.25),['Anterior chamber (aqueous)','melanocytic hamartoma','Iris stroma']);
  const posterior=at(-82460,114550);
  assert.equal(posterior.part,'Iris pigment epithelium');
  E.setPathology('');assert.deepEqual(at(-82460,114550),posterior);
  E.setPlane(0);E.setPathology('nf2');
  assert.deepEqual([at(-32000,145400),at(35000,145700)],facial);
  for(const [x,y] of [[-32000,146400],[35000,147200]])assert.match(at(x,y).part,/Vestibular schwannoma/);
  assert.deepEqual(layers(25284.2,15747.5,1,0,95,0.25),['psammoma body','whorl','meningothelial cells']);
  E.setPlane(2);
  assert.deepEqual(layers(57665.3,49718.1,1,0,67,0.25),['central vessel','perivascular pseudorosette','tumor cells']);
  assert.deepEqual(layers(58574.8,49318.7,1,0,32,0.25),['rosette lumen','true rosette','tumor cells']);
  assert.equal(at(58500,52070).part,'Anterior median fissure');
  assert.match(at(58500,51000).part,/Ependymoma/);
  E.setPathology('');assert.equal(at(58500,51000).part,'Central canal')
}
// At the same physical distance from each centre the perivascular
// cuff is fibrillary, while the small true rosette already has nuclei.
E.setPathology('nf2');
function blueFraction(x,y,lo,hi){
  let blue=0,total=0;
  for(let j=-hi;j<=hi;j++)for(let i=-hi;i<=hi;i++){
    const r=Math.hypot(i,j);
    if(r>=lo&&r<hi){
      const [red,,b]=E.identify(x+i,y+j,0.25).rgb;
      if(red<142&&b>red)blue++;
      total++
    }
  }
  return blue/total
}
assert(blueFraction(57665.3,49718.1,10,18)<0.01,'nuclear-free perivascular zone');
assert(blueFraction(57665.3,49718.1,30,42)>0.12,'outer cuff of tumor nuclei');
assert(blueFraction(58574.8,49318.7,10,18)>0.27,'true rosette has a compact nuclear row');
console.log('Li-Fraumeni, Gorlin, NF1 and NF2 tissue boundaries passed.');
