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
assert.deepEqual(layers(-93840,77730,2,0,362,6),
  ['Stratum spinosum','Stratum basale','basaloid nest','peripheral palisading','retraction cleft','mucinous stroma'],
  'BCC connects to the epidermis and clefts outside the palisade');
assert.deepEqual(layers(-82360,212805,0,1,121,1),
  ['lumen','corrugated parakeratin','squamous lining','palisaded basal cells','fibrous wall'],
  'odontogenic keratocyst from lumen to wall');
console.log('Li-Fraumeni and Gorlin syndrome checks passed for adrenal invasion, reticulin, BCC and jaw cyst layers.');
