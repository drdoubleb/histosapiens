// Check the visible cell profiles, including the motor cortex tour field.
// Coordinates in micrometres. Use the built renderer for labels and colour.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib');
const E=engine(BUILD,0,0),stop=stops().find(s=>s.t==='Motor cortex'),X=stop.x*1000,Y=stop.y*1000;
function field(pl,x,y){
  E.setPlane(pl);
  const parts=new Set();
  for(let i=-180;i<=180;i+=3)for(let j=-180;j<=180;j+=3)parts.add(E.identify(x+i,y+j,0.77).part);
  return parts}
function betz(){
  // At this crown the pia is above the cell. A tapered apex extends
  // further towards it than the base extends into the white matter.
  const at=(u,v)=>E.identify(X+u,Y+v,0.27);
  assert.equal(at(0,0).part,'Betz cell');
  assert.match(E.identify(X,Y,16).part,/^Layer V ·/);
  const width=v=>{
    let n=0;
    for(let u=-16;u<=16;u++)if(at(u,v).part==='Betz cell')n++;
    return n};
  assert.ok(width(0)>24&&width(-22)>0&&width(-22)<width(0)/2&&width(22)===0);
  // The nucleolus is dark within an open nucleus.
  const centre=at(0,0).rgb[0];
  for(const u of [-4,4])assert.ok(at(u,0).rgb[0]>centre+55);
  return at(0,0).rgb}
for(const sex of [0,1]){
  E.setSex(sex);
  const motor=field(0,X,Y),c=betz();
  for(const label of ['Betz cell','Pyramidal neuron','Neuron'])assert.ok(motor.has(label),label);
  const deep=field(0,42630,71910),stripe=field(1,54200,71700);
  assert.ok(deep.has('Layer VI · multiform')&&stripe.has('Stripe of Gennari'));
  for(const f of [deep,stripe])assert.ok(f.has('Neuron')&&!f.has('Pyramidal neuron')&&!f.has('Betz cell'));
  for(const f of [field(1,54060,72000),field(0,40500,24000),field(0,43300,71980)])
    assert.ok(f.has('Pyramidal neuron')&&!f.has('Betz cell'));
  assert.deepEqual(betz(),c,'cortical appearance after changing planes')}
console.log('Cortical layers, motor cell profile and plane changes passed in both anatomies.');
