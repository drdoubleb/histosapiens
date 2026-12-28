// Squamous tumours. Test the architecture around the guided fields and
// the normal structures replaced by each invasive lesion.
const assert=require('node:assert/strict'),{engine}=require('./lib.js'),E=engine();
const stops=id=>E.pathologies.find(c=>c.id===id).stops;
const skin=stops('skinscc'),overview=skin[0];
// A case link may open at low power before any fine texture is available.
// Sample the muscle and stroma on both sides of the deepest tongue nest.
E.setPlane(1);E.setPathology('tonguescc');
const coarse=()=>Array.from({length:21},(_,i)=>E.identify(-60400,162460+i*10,512));
const first=coarse();
E.identify(-60400,162560,0.25);
assert.deepEqual(coarse(),first);
assert.equal(overview.id,'forearm-field');
let last=0;
for(const id of ['actinic-keratosis','scc-in-situ','dermal-invasion','keratin-pearl']){
  const i=skin.findIndex(s=>s.id===id);
  assert(i>last,id+' out of sequence');last=i;
  const s=skin[i];
  assert.equal(s.pl,overview.pl);
  assert(Math.abs(s.x-overview.x)*2000<overview.w&&Math.abs(s.y-overview.y)*2000<overview.h,
    id+' outside the forearm overview')
}

// In this cut x increases towards the surface. Compare the deepest and
// most superficial thirds of the living epidermis, excluding scale.
function epidermis(x,y,label){
  let deep=0,top=0,n=0;
  for(let j=-80;j<=80;j+=7){
    const red=[];
    for(let i=-200;i<160;i++){
      const q=E.identify(x+i,y+j,0.25);
      if(q.part.startsWith(label))red.push(q.rgb[0])
    }
    assert(red.length>55,label+' missing at y = '+(y+j));
    for(let i=0;i<red.length/3;i++){
      deep+=red[i];top+=red[red.length-1-i];n++
    }
  }
  return (top-deep)/n
}
function plug(x,y){
  let depth=0,cells=0;
  for(let j=-1800;j<1500;j+=4){
    const {part}=E.identify(x,y+j,1);
    if(part.endsWith('keratin plug'))depth+=4;
    if(part.endsWith('glassy keratinocytes'))cells+=4
  }
  assert(cells>50,'missing glassy keratinocytes at '+x);
  return depth
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology('ka');
  // Compare the full crater with the thin remnant in the second lesion.
  const full=plug(127305,294622),remnant=plug(-139270,297050);
  assert(full>1400&&remnant>80&&remnant<full/3,'plug depths '+[full,remnant]);
  const lip=()=>E.identify(126564,293214.9,0.25);
  assert.match(lip().part,/Keratoacanthoma/);
  E.setPathology('skinscc');
  assert.equal(lip().organ,'Glass','keratoacanthoma lip persisted in the skin SCC case');
  // In the actinic keratosis, nuclei thin out towards the surface. In
  // the in situ lesion, dark crowded nuclei extend to the top.
  const ak=epidermis(267221,670721,'Actinic keratosis'),situ=epidermis(267415,671941,'SCC in situ');
  assert(ak>15&&Math.abs(situ)<10,'changes in epidermal red level '+[ak,situ]);

  // The early and advanced cases share a surface. Only the latter reaches
  // the ligament, muscle and loose tissue lateral to the ventricular fold.
  const advanced=stops('glotticscc');
  for(const [id,part] of [['vocal-ligament','Vocal ligament'],['vocalis','Vocalis muscle'],
    ['inferior-front','Thyroarytenoid muscle'],['ventricle','Thyroarytenoid muscle'],
    ['paraglottic-space','Loose connective tissue']]){
    const s=advanced.find(t=>t.id===id);
    const at=path=>{E.setPathology(path);return E.identify(1000*s.x,1000*s.y,0.4)};
    const normal=at('');
    assert.equal(normal.part,part);
    assert.deepEqual(at('larynxscc'),normal);
    assert.match(at('glotticscc').part,/^Squamous cell carcinoma/);
    assert.deepEqual(at('larynxscc'),normal);
    assert.deepEqual(at(''),normal)
  }

  // Each guided pearl lies inside a nest in a different compartment.
  // Check that the pink core is enclosed by cells, even at low power.
  for(const [id,normal] of [
    ['skinscc','Reticular dermis'],['larynxscc',"Reinke's space"],['tonguescc','Skeletal muscle|Perimysium']
  ])for(const px of [0.25,8]){
    const s=stops(id).find(t=>t.id==='keratin-pearl'),x=s.x*1000,y=s.y*1000;
    E.setPlane(s.pl);E.setPathology('');
    assert.match(E.identify(x,y,px).part,new RegExp('^(?:'+normal+')$'),id);
    const ligament=id==='larynxscc'&&E.identify(2700,238800,px);
    E.setPathology(id);
    if(ligament){
      assert.equal(ligament.part,'Vocal ligament');
      assert.deepEqual(E.identify(2700,238800,px),ligament)
    }
    const {part,rgb:[r,g]}=E.identify(x,y,px);
    assert(part.endsWith('keratin pearl')&&r-g>75,id+' pearl at '+px);
    for(const [dx,dy] of [[1,0],[0,1],[-1,0],[0,-1]]){
      let d=0;
      const at=()=>E.identify(x+d*dx,y+d*dy,px).part;
      while(d<100&&at().endsWith('keratin pearl'))d+=2;
      assert(d>=14&&at().endsWith('invasive nest'),id+' pearl edge '+[dx,dy,d])
    }
  }
}
console.log('Squamous carcinomas passed for epidermal maturation, keratin pearls and invasion. Both keratoacanthoma craters passed.');
