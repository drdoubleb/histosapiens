// Follow tissue boundaries in the combined cases. All distances are in µm.
const assert=require('node:assert/strict'),{engine,space}=require('./lib.js'),E=engine();
function layers(x,y,dx,dy,n,px){
  const out=[];
  for(let i=0;i<n;i++){
    const part=E.identify(x+i*dx,y+i*dy,px).part.split(' · ').at(-1);
    if(part!==out.at(-1))out.push(part)
  }
  return out
}

// A worker can receive only overview tiles. The detail texture has
// not been allocated yet. The first sample must match a warmed worker.
const overview=()=>{
  E.setPathology('');
  const strand=E.identify(17000,11478,512);
  E.setPathology('nf2');
  const body=E.identify(25284.2,15747.5,512),vessel=E.identify(37034,14955,512);
  E.setPathology('dicer1');
  return [strand,body,vessel,E.identify(-51000,834200,512)]
};
const first=overview();
assert.equal(first[0].part,'Arachnoid trabecula');
assert.equal(first[1].part,'Meningioma · psammoma body');
E.identify(-52026.31,834885.27,0.25);
assert.deepEqual(overview(),first);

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

// In the ovarian mass compare the two sides of one Sertoli tubule,
// a solid cord, a Leydig cell nest and the wall of a mucinous gland.
{
  E.setPlane(0);E.setSex(0);E.setPathology('slct');
  const tissue=(x,y)=>E.identify(x,y,0.25);
  function sample(x,y,label){
    const {organ,part,rgb}=tissue(x,y);
    assert.equal(organ,'Right ovary');
    assert.equal(part,'Sertoli–Leydig cell tumor · '+label);
    return rgb
  }
  for(const y of [834824,834845])assert(sample(-53115,y,'Sertoli tubule')[0]<130,'opposing nuclei');
  assert(sample(-53115,834834,'tubular lumen')[1]>210,'open lumen');
  for(let y=834770;y<=834790;y++)sample(-53108,y,'Sertoli cord');
  assert(sample(-53055,834818,'Leydig cell')[0]<130,'Leydig nucleus');
  const [r,g]=sample(-53055,834809,'Leydig cell');
  assert(r-g>80,'eosinophilic cytoplasm');
  assert(sample(-52026.31,834875,'intestinal-type gland')[0]<130,'basal nucleus');
  assert(sample(-52026.31,834885,'goblet cell')[1]>170,'pale apical mucin');
  assert(sample(-52026.31,834899,'luminal mucin')[1]>210);
  // The medullary vessel next to the capsule, the antral follicle
  // and the opposite ovary are undisturbed in both modes.
  for(const sex of [0,1]){
    E.setSex(sex);E.setPathology('');
    const outside=()=>[tissue(-39411.586,845256.547),tissue(-36400,846200),tissue(40000,846000)],
      adjacent=outside(),normal=tissue(-52026.31,834885);
    if(!sex)assert.deepEqual(adjacent.map(z=>z.part),['Blood','Antrum (follicular fluid)','Theca externa']);
    E.setPathology('slct');assert.deepEqual(outside(),adjacent);
    const focus=tissue(-52026.31,834885);
    if(sex)assert.deepEqual(focus,normal);else assert.notDeepEqual(focus,normal);
    E.setPathology('dicer1');assert.deepEqual(outside(),adjacent);
    assert.deepEqual(tissue(-52026.31,834885),focus)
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
  // In the normal meninges the cells at the dome of the villus are
  // rounder than those in the thin barrier between dura and CSF.
  assert.equal(at(-11270,10190).part,'Arachnoid cap cells');
  E.setPlane(0);
  assert.deepEqual(layers(16950,11390,0,1,90,0.5),['Dense connective tissue','Arachnoid mater','Subarachnoid space']);
  const villus=at(16635,11317);
  assert.equal(villus.part,'Arachnoid cap cells');
  assert.equal(at(22260,11463).part,'Arachnoid cap cells');
  const distal=at(42500,17654);
  assert.equal(distal.part,'Arachnoid mater');
  assert.equal(at(37034,14955).part,'Subarachnoid space');
  // The reactive extension narrows beneath intact outer dura. Follow it
  // to the normal arachnoid without encountering a second tumor focus.
  for(const id of ['meningioma','nf2']){
    E.setPathology(id);
    let width=Infinity;
    for(const [x,y] of [[35000,13740],[36850,14496],[39000,15530],[41000,16664]]){
      let d=0;
      while(d<1600&&at(x,y+d).part.startsWith('Dural tail · '))d+=4;
      assert(d>0&&d<width,id+' taper at '+x);
      assert.equal(at(x,y+d).part,'Arachnoid mater');
      width=d
    }
    assert.deepEqual(at(42500,17654),distal);
    assert.deepEqual(layers(36950,14955,1,0,168,0.5),
      ['thickened dura','congested vessel','thickened dura']);
    const [red,green]=at(37034,14955).rgb;
    assert(red-green>100,'erythrocytes in the distended vessel')
  }
  assert.deepEqual(at(16635,11317),villus);
  assert.equal(at(22260,11480).part,'Meningioma · dural attachment');
  // The arachnoid turns onto the free side. No second band of dura
  // should intervene between the tumor and the subarachnoid space.
  for(const px of [0.5,4,16])assert.deepEqual(layers(17250,11375,0,1,184,px),
    ['Dense connective tissue','dural attachment','meningothelial cells','fibrous margin',
      'Arachnoid mater','Arachnoid trabecula','Subarachnoid space']);
  assert.deepEqual([at(-32000,145400),at(35000,145700)],facial);
  for(const [x,y] of [[-32000,146400],[35000,147200]])assert.match(at(x,y).part,/Vestibular schwannoma/);
  assert.deepEqual(layers(25103.5,14234.4,1,0,100,0.25),['whorl','meningothelial cells']);
  assert.deepEqual(layers(25284.2,15747.5,1,0,95,0.25),['psammoma body','whorl','meningothelial cells']);
  E.setPlane(2);
  assert.deepEqual(layers(57665.3,49718.1,1,0,67,0.25),['central vessel','perivascular pseudorosette','tumor cells']);
  assert.deepEqual(layers(58574.8,49318.7,1,0,32,0.25),['rosette lumen','true rosette','tumor cells']);
  assert.equal(at(58500,52070).part,'Anterior median fissure');
  assert.match(at(58500,51000).part,/Ependymoma/);
  assert.deepEqual(layers(55000,49390,20,0,56,16),
    ['Lateral corticospinal tract','Lateral funiculus','Dorsal horn','reactive gliosis','tumor cells']);
  assert.equal(at(55910,50240).part,'Ependymoma · reactive astrocyte');
  assert.equal(at(51685,51000).part,'Pia mater');
  assert.equal(at(51850,51000).part,'Lateral funiculus');
  assert.equal(at(58500,51750).part,'Grey commissure');
  assert.equal(at(58500,51893).part,'Anterior white commissure');
  const roots=[at(54600,46550),at(63000,54580)];
  E.setPathology('');assert.equal(at(58500,51000).part,'Central canal');
  assert.equal(at(55550,49390).part,'Lateral corticospinal tract');
  assert.equal(at(51850,51000).organ,'Glass');
  assert.deepEqual([at(54600,46550),at(63000,54580)],roots);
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

// Look for repeating rings of dark nuclei in a large angiomyolipoma
// vessel. Express depth as a fraction of the local wall thickness so
// that folds and variations in calibre do not hide regular rows.
E.setPlane(0);E.setPathology('tsc');
const depths=[];
for(let i=0;i<72;i++){
  const a=i*Math.PI/36,dx=Math.cos(a),dy=Math.sin(a),ray=[];
  for(let r=0;r<262;r++){
    const p=E.identify(-83870+r*dx,706590+r*dy,0.5);
    if(p.part.endsWith('thick vessel wall'))ray.push(p.rgb[0]<145)
  }
  assert(ray.length>30);
  ray.forEach((dark,j)=>{if(dark)depths.push((j+0.5)/ray.length)})
}
assert(depths.length>150);
for(let rows=3;rows<=20;rows++){
  let u=0,v=0;
  for(const d of depths){const t=2*Math.PI*rows*d;u+=Math.cos(t);v+=Math.sin(t)}
  assert(Math.hypot(u,v)/depths.length<0.4,'regular rows in the vessel wall')
}

// Compare the tissue moved by each lesion with controls beyond its reach.
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setStain('');
  const at=(x,y)=>E.identify(x,y,0.25);
  const spared=()=>[at(-13350,62580),at(-78400,702043),at(-56300,688000),at(-69000,693000),at(76000,680000)];
  E.setPathology('');
  const control=spared();
  assert.equal(space(at(-17000,12560)).part,'Subarachnoid space');
  assert.equal(at(-13350,62673).part,'Lateral ventricle');
  assert.equal(at(-78290,702885).part,'Proximal tubule');
  assert.equal(at(-62001,683800).part,'Adrenal medulla');
  assert.equal(at(-61000,672890).part,'Adipose tissue');

  E.setPathology('tsc');
  assert.deepEqual(spared(),control);
  assert.equal(at(-17000,12560).part,'Pia mater');
  assert.equal(at(-17000,12950).part,'Cortical tuber · disorganized cortex');
  assert.equal(at(-13350,62673).part,'Subependymal nodule · displaced ependyma');
  // The small nodule on the left has given way to a giant cell astrocytoma.
  assert.match(at(14250,62500).part,/^Subependymal giant cell astrocytoma · /);
  E.setPathology('subependymal-nodule');assert.equal(at(14250,62500).part,'Subependymal nodule · glial cells');E.setPathology('tsc');
  assert.match(at(-78290,702885).part,/^(?:Mesangium|Glomerular capillary(?: wall)?|Podocyte)$/);
  assert.deepEqual([-77840,-77800,-77740,-77725,-77700].map(x=>at(x,710800).part.split(' · ').at(-1)),
    ['mature fat','smooth muscle','thick vessel wall','endothelium','vascular lumen']);

  // Cross two eccentric vessels in the upper pole. Both sides retain
  // their thin lining, through to the surrounding muscle bundles.
  for(const [y,xs] of [
    [706590,[-84060,-84010,-83970,-83870,-83725,-83695,-83640]],
    [706880,[-84595,-84545,-84523,-84433,-84381,-84340,-84270]]
  ])for(const px of [0.25,4,16]){
    assert.deepEqual(xs.map(x=>E.identify(x,y,px).part.split(' · ').at(-1)),
      ['smooth muscle','thick vessel wall','endothelium','vascular lumen','endothelium','thick vessel wall','smooth muscle'])
  }

  // The adrenal mass displaces the cortex while the vein, distal limb
  // and contralateral adrenal remain unchanged in the combined case.
  E.setPathology('vhl');
  assert.deepEqual(spared().slice(2),control.slice(2));
  assert.equal(at(-61000,672890).part,'Zona fasciculata');
  assert.equal(at(-61030,673250).part,'Pheochromocytoma · capsular vessel');
  assert.equal(at(-62001,683800).part,'Pheochromocytoma · zellballen');
  assert.equal(at(-61300,679500).part,'Pheochromocytoma · capillary');

  // Measure cytoplasm away from the nuclei and the intervening vessels.
  // The two fields should remain distinct as individual cells fade.
  for(const px of [0.25,4,16]){
    const tone=(x,y)=>{
      let red=0,blue=0,n=0;
      for(let i=-100;i<=100;i+=8)for(let j=-100;j<=100;j+=8){
        const {part,rgb}=E.identify(x+i,y+j,px);
        if(part.endsWith('zellballen')||part.endsWith('clear cytoplasm')){
          red+=rgb[0];blue+=rgb[2];n++
        }
      }
      assert(n>200);
      return [red/n,blue/n]
    };
    const [red,blue]=tone(-61006,680004),[clear]=tone(-61288,679507);
    assert(clear-red>30&&red-blue<22,'mauve nests and focal clearing at '+px)
  }

  E.setPlane(1);
  const face=()=>[at(-109350,134682),at(-108841,134635),at(-104000,128200),at(-108930,134756)],flat=face();
  assert.equal(flat[0].organ,'Glass');
  assert.equal(flat[1].part,'Follicular canal');
  E.setPathology('tsc');
  const raised=face();
  assert.equal(raised[0].part,'Facial angiofibroma · dilated vessel');
  assert.equal(raised[1].part,'Facial angiofibroma · dilated vessel');
  assert.equal(raised[3].part,'Facial angiofibroma · stellate fibroblast');
  assert.deepEqual(raised[2],flat[2]);
  // At the waist of the bent follicle, the sheaths and shaft are still
  // continuous between two bands of fibrosis. Its duct stays patent.
  assert.deepEqual(layers(-109250,134062,0,1,84,0.25),
    ['perifollicular fibrosis','Connective tissue sheath','Outer root sheath','Inner root sheath','Hair shaft',
     'Inner root sheath','Outer root sheath','Connective tissue sheath','perifollicular fibrosis']);
  assert.equal(at(-109400,134105).part,'Hair shaft');
  assert.equal(at(-109332,134156).part,'Sebum');
  assert.equal(at(-109200,134139).part,'Hair shaft');
  assert.equal(at(-109250,134166).part,'Sebocyte');
  E.setPathology('angiofibroma');assert.deepEqual(face(),raised);
  E.setPathology('');assert.deepEqual(face(),flat)
}

// The stain changes the color at a specific cell, not its location. Check
// positive cytoplasm, brown or blue nuclei, and nearby negative controls.
function panel(ids,stains,points){
  for(const id of ids){
    E.setPathology(id);
    for(const [x,y,part,expected] of points){
      E.setStain('');
      const he=E.identify(x,y,0.25);
      assert.equal(he.part.split(' · ').at(-1),part);
      stains.forEach((stain,i)=>{
        E.setStain(stain);
        const p=E.identify(x,y,0.25),[r,g,b]=p.rgb;
        assert.equal(p.part,he.part);
        const actual=r-b>32&&r>g&&g>b?'brown':b-r>40?'blue':'pale';
        assert.equal(actual,expected[i],[id,stain,part,x,y].join(' '))
      })
    }
  }
  E.setStain('')
}
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  panel(['vhl','pheochromocytoma'],['chga','s100'],[
    [-62001,683801,'zellballen',['brown','pale']],
    [-62001,683799,'chromaffin tumor cell',['blue','blue']],
    [-61993,683783,'sustentacular cell',['pale','brown']],
    [-61986,683784,'sustentacular cell',['blue','brown']],
    [-62007,683779,'endothelium',['blue','blue']],
    [-62001,683778,'capillary',['pale','pale']],
    [-61000,672890,'Zona fasciculata',['pale','pale']]
  ]);
  panel([''],['chga'],[[-62001,683801,'Adrenal medulla',['brown']]]);
  panel(['tsc','aml-renal'],['hmb45','sma'],[
    [-77768,710803,'smooth muscle',['brown','brown']],
    [-77769,710803,'smooth muscle',['blue','blue']],
    [-77754,710798,'thick vessel wall',['pale','brown']],
    [-77840,710800,'mature fat',['pale','pale']],
    [-77725,710800,'endothelium',['pale','pale']],
    [-77700,710800,'vascular lumen',['pale','pale']]
  ]);
  panel(['','tsc','aml-renal'],['hmb45','sma'],[
    [-100272,752193,'Afferent arteriole',['pale','brown']],
    [-100272,752185,'Afferent arteriole',['pale','pale']]
  ]);
  panel([''],['beta-catenin'],[
    [-22093,269919,'Follicular epithelium',['brown']],
    [-22081,269940,'Follicular epithelium',['blue']],
    [-22039.18,269936.93,'Colloid',['pale']]
  ]);
  const spared=()=>[E.identify(-22000,255000,0.25),E.identify(-22100,258800,0.25)],normal=spared();
  for(const id of ['cmtc','fap']){
    E.setPathology(id);
    assert.deepEqual(spared(),normal);
    for(const [x,y] of [[-22100,270000],[-20100,288500],[22000,257000],[23300,280000],[18500,270800]])
      assert.match(E.identify(x,y,0.25).part,/^CMTC · /)
  }
  panel(['cmtc','fap'],['beta-catenin'],[
    [-22092,260625,'compressed follicle',['brown']],
    [-22100,260642,'compressed follicle',['blue']],
    [-22100,260694,'compressed follicle',['pale']],
    [-22100,260840,'fibrous capsule',['pale']],
    [-22100,260970,'cribriform growth',['brown']],
    [-22115,260965,'cribriform growth',['brown']],
    [-22190,270054,'squamoid morule',['brown']],
    [-22188,270076,'nuclear clearing',['brown']],
    [-22193,270012,'cribriform space',['pale']],
    [-22128,269903,'fibrovascular stroma',['pale']]
  ])
}
console.log('Li-Fraumeni, Gorlin, DICER1, NF1, NF2, TSC, VHL and FAP tissue boundaries and stain controls passed.');
