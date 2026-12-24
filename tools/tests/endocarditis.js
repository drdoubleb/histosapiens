// Native mitral valve. Follow the vegetation into the leaflet and
// check structures beyond the advancing inflammation.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px),label='Infective endocarditis · ';
function field(x,y){
  let total=0,dark=0,colonies=0,neutrophils=0;
  for(let i=-100;i<=100;i+=3)for(let j=-100;j<=100;j+=3){
    const {part,rgb}=at(x+i,y+j);
    if(rgb[2]-rgb[0]>22)dark++;
    if(part===label+'bacterial colonies')colonies++;
    if(part===label+'neutrophil')neutrophils++;
    total++
  }
  return {dark:dark/total,colonies:colonies/total,neutrophils:neutrophils/total}
}
function tissueGram(){
  // At the fraying edge, scan across a colony, blood and pale fibrin.
  // Gram should pick out small dots within the H&E clump.
  const edge=()=>{
    const points=[];
    for(let x=41930;x<41966;x+=0.5)for(let y=453675;y<453703;y+=0.5)points.push(at(x,y));
    return points
  };
  const he=edge(),violet=({rgb:[r,g,b]})=>b-r>23&&b-g>32;
  E.setStain('gram');
  const gram=edge(),positive=gram.filter(violet);
  assert.deepEqual(gram.map(p=>p.part),he.map(p=>p.part));
  for(const part of ['Blood',label+'fibrin'])assert(gram.filter(p=>p.part===part).length>500,part);
  assert(positive.length>50&&positive.length<gram.filter(p=>p.part===label+'bacterial colonies').length/2);
  assert(positive.every(p=>p.part===label+'bacterial colonies'));
  for(const px of [0.125,0.25,1,4,16]){
    const p=at(41945,453692,px);
    assert.equal(p.part,label+'bacterial colonies');
    assert(p.rgb[2]>p.rgb[0]&&p.rgb[2]>p.rgb[1]);
    if(px<=0.25)assert(violet(p))
  }
  // A lobulated nucleus beside the colony still takes the red counterstain.
  let lobes=0;
  for(let x=41987;x<=41999;x+=0.5)for(let y=453658;y<=453670;y+=0.5){
    const p=at(x,y);
    assert(!violet(p));
    if(p.part===label+'neutrophil'&&p.rgb[0]-p.rgb[1]>60)lobes++
  }
  assert(lobes>30,'neutrophil at the free edge');
  for(const id of ['','pfe']){
    E.setPathology(id);
    assert(!edge().some(violet),'no Gram reaction in '+(id||'Normal'))
  }
  E.setPathology('endocarditis');E.setStain('');
  assert.deepEqual(edge(),he,'original H&E after Gram and comparison')
}
for(const sex of [0,1]){
  E.setPlane(0);E.setSex(sex);E.setPathology('');
  const controls=()=>[at(41480,455910),at(42850,458570),at(49000,452440),at(41360,453600)];
  const spared=controls(),lining=at(42010,455790),middle=at(41820,455820);
  assert.deepEqual(spared.map(p=>p.part),['Fibrosa','Spongiosa','Fibrosa','Blood']);
  assert.equal(lining.part,'Endothelium');
  assert.equal(middle.part,'Spongiosa');
  assert.equal(at(41700,455910).part,'Fibrosa');
  assert.equal(at(44360,455015).part,'Blood');
  E.setPathology('endocarditis');
  assert.deepEqual(controls(),spared,'deep fibrosa, tip, posterior leaflet and lumen');
  assert.equal(at(42010,455790).part,label+'valve injury');
  assert.equal(at(41700,455910).part,label+'valve injury');
  const bed=field(41820,455820),surface=field(44360,455015);
  assert(bed.neutrophils>0.2&&bed.neutrophils<0.6&&bed.dark>0.08,'acute valvulitis');
  assert(surface.colonies>0.25&&surface.dark>2*bed.dark&&surface.neutrophils>0.05,'basophilic colonies with neutrophils');
  tissueGram();
  for(const px of [0.25,1,4,16]){
    assert.equal(at(42110,455720,px).part,label+'fibrin');
    assert.equal(at(44360,455015,px).part,label+'bacterial colonies')
  }
  // The other two cases with mitral involvement spare the spongiosa here.
  const colony=at(44360,455015);
  E.setPathology('pfe');
  assert.equal(at(42110,455720).part,'Fibroelastoma · stalk');
  assert.deepEqual(at(41820,455820),middle);
  E.setPathology('lupus');
  assert.equal(at(42110,455720).part,'Libman–Sacks vegetation');
  assert.deepEqual(at(41820,455820),middle);
  E.setPathology('endocarditis');
  assert.deepEqual(at(44360,455015),colony);
  E.setPathology('');
  assert.deepEqual(at(42010,455790),lining)
}
console.log('Infective endocarditis, Gram-positive cocci, valve injury and spared mitral structures passed.');
