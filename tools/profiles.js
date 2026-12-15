// Regression field with four crowded cortical profiles. A near neighbour used to pull the
// opening and the nuclear row into one corner. These are tolerances for these four sections
// only. Oblique cuts in general can have eccentric or entirely absent lumens.
//   node tools/profiles.js
const assert=require('node:assert/strict');
const {engine,BUILD}=require('./lib.js');
const E=engine(BUILD,0,0);
E.setRealistic(true);
const cx=101586.91,cy=733430.38,px=0.4;
function offsets(x0,y0,part){
  // Flood the connected profile, including its opening. Use transmitted light for the
  // opening and dark blue pixels for the nuclear row. No knowledge of the fitted contour.
  const n=400,seen=new Uint8Array(n*n),stack=[(n/2+y0/px)*n+n/2+x0/px];
  const all=[0,0,0],clear=[0,0,0],dark=[0,0,0];
  function add(s,x,y){s[0]++;s[1]+=x;s[2]+=y}
  while(stack.length){
    const k=stack.pop();
    if(seen[k])continue;
    seen[k]=1;
    const i=k%n,j=Math.floor(k/n),x=(i-n/2)*px,y=(j-n/2)*px;
    const p=E.identify(cx+x,cy+y,px);
    if(p.part!==part)continue;
    assert(i>0&&i<n-1&&j>0&&j<n-1,'field no longer contains the whole profile');
    const [r,g,b]=p.rgb;
    add(all,x,y);
    if(g>206&&r>228)add(clear,x,y);
    if(r<175&&b>0.965*r)add(dark,x,y);
    stack.push(k-1,k+1,k-n,k+n);
  }
  assert(all[0]>1000&&clear[0]>30&&dark[0]>30,'could not locate tissue, lumen and nuclei in '+part);
  const distance=a=>Math.hypot(a[1]/a[0]-all[1]/all[0],a[2]/a[0]-all[2]/all[0]);
  const opening=distance(clear),row=distance(dark),radius=px*Math.sqrt(all[0]/Math.PI);
  console.log(part,x0,y0,'µm from profile centre, lumen',opening.toFixed(2),'nuclei',row.toFixed(2));
  return Math.max(opening,row)/radius;
}
const drift=[offsets(-18,-24,'Collecting duct'),offsets(18,-24,'Proximal tubule'),
  offsets(-18,24,'Proximal tubule'),offsets(18,24,'Distal tubule')];
assert(Math.max(...drift)<0.3,'a lumen or nuclear row has drifted close to a wall');

// Exercise the same worker across fields, planes, magnifications and both styles.
// Draw a wider renal field at 8 µm/px to evict entries before revisiting each field.
const fields=[[cx,cy,0],[-95200,752000,0],[-80000,620050,0],[19195,701202,0],
  [48000,178000,0],[31000,213000,0],[-85400,106050,1],[-73500,205000,1]];
function draw([x,y,p],step,real){
  E.setPlane(p);E.setRealistic(real);
  const a=new Uint8ClampedArray(64*64*4);
  E.renderTile(x-32*step,y-32*step,step,64,a);
  return a;
}
for(const step of [0.125,0.5,1,2,4,8,16]){
  const before=fields.map(f=>draw(f,step,true));
  fields.forEach((f,i)=>{
    const classic=draw(f,step,false);
    if(step===16)assert.deepEqual(before[i],classic);
    draw(fields[0],8,true);
    assert.deepEqual(draw(f,step,true),before[i]);
    assert.deepEqual(draw(f,step,false),classic);
  });
}
console.log('profiles: passed');
