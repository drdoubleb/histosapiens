// Run after node build.js. Check the left medial knee against the same
// joint in Normal, in one worker switching repeatedly between cases.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const c=E.pathologies.find(c=>c.id==='oa'),prefix='Osteoarthritis · ';
const expected={
  'medial-compartment':'narrowed joint space',fissures:'cartilage fissure',
  fibrillation:'fibrillation',clusters:'chondrocyte cluster','duplicated-tidemark':'duplicated tidemark',
  eburnation:'eburnation',sclerosis:'subchondral sclerosis',geode:'subchondral cyst',
  'cyst-wall':'fibrous cyst wall',osteophyte:'marginal osteophyte','cartilage-cap':'osteophyte cartilage cap'
};
const N=36;
function tile(x,y,px){
  const out=new Uint8ClampedArray(4*N*N);
  E.renderTile(x-px*N/2,y-px*N/2,px,N,out);
  return out
}
const controls=[
  [-81000,1264850], // opposite knee
  [119000,1265000], // lateral compartment of this knee
  [64200,1263000],  // medial collateral ligament
  [73000,1265250],  // medial meniscus
  [91150,1264000]   // between the condyles
];
function untouched(){
  return controls.map(([x,y])=>[E.identify(x,y,0.25),tile(x,y,1)])
}
// Depth profile across the weight-bearing surfaces in µm. Test actual
// loss of both cartilage layers and thickening of both bone plates.
function profile(){
  const parts=new Map();
  for(let y=1262000;y<=1270000;y+=10){
    const key=E.identify(81000,y,1).part;
    parts.set(key,(parts.get(key)||0)+10)
  }
  return name=>parts.get(name)||0
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const normal=profile(),outside=untouched();
  assert(normal('Articular cartilage')>3800);
  const before=c.stops.map(({x,y})=>tile(x*1000,y*1000,4));
  E.setPathology('oa');
  const joint=profile();
  assert.equal(joint('Articular cartilage')+joint(prefix+'depleted cartilage matrix'),0);
  assert(joint(prefix+'eburnation')>150);
  assert(joint(prefix+'subchondral sclerosis')>2*normal('Subchondral bone'));
  assert(joint(prefix+'narrowed joint space')<normal('Joint cavity'));
  assert.deepEqual(untouched(),outside);
  assert.deepEqual(new Set(c.stops.map(v=>v.id)),new Set(Object.keys(expected)));
  for(const [k,st] of c.stops.entries()){
    assert.equal(st.pl,0);
    const x=st.x*1000,y=st.y*1000;
    assert.equal(E.identify(x,y,0.25).part,prefix+expected[st.id],st.id);
    // Compare an overlapping piece drawn in two differently placed tiles.
    for(const px of [1,4,16]){
      const a=tile(x,y,px),b=tile(x+8*px,y+5*px,px);
      if(px===4)assert(a.some((v,i)=>v!==before[k][i]),st.id);
      for(let j=0;j<N-5;j++){
        const u=4*((j+5)*N+8),v=4*j*N,len=4*(N-8);
        assert.deepEqual(a.subarray(u,u+len),b.subarray(v,v+len),st.id+' '+px+' µm/px')
      }
    }
  }
  E.setPathology('');
  assert.deepEqual(c.stops.map(({x,y})=>tile(x*1000,y*1000,4)),before)
}
console.log('Osteoarthritis passed at '+c.stops.length+' findings, both anatomies');
