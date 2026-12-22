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
console.log('Li-Fraumeni and Gorlin syndrome checks passed for adrenal invasion, reticulin, BCC and jaw cyst layers.');
