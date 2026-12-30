// After node build.js, follow three open stretches of lumen on the coronal
// slide. Test the rendered labels and transmitted light in both anatomies.
const assert=require('node:assert/strict'),{engine}=require('./lib.js'),E=engine();
function traceTurn(x,y,z,deep){
  // Flood the lumen from a thin descending limb. An adjacent clear duct or
  // a gap in the interstitium should never bridge the bend for this test.
  const allowed=new Set(['Thin descending limb','Loop of Henle',deep?'Thin ascending limb':'Thick ascending limb']);
  const n=208,start=63*n+19,end=start+(z-y)*n,seen=new Uint8Array(n*n),todo=[start],parts=new Set();
  while(todo.length){
    const k=todo.pop(),i=k%n,j=Math.floor(k/n);
    if(seen[k]||i<1||i>=n-1||j<1||j>=n-1)continue;
    seen[k]=1;
    const q=E.identify(x+i-19,y+j-63,0.5);
    if(!allowed.has(q.part)||q.rgb[1]<195)continue;
    seen[k]=2;parts.add(q.part);
    todo.push(k+n,k-n,k+1,k-1)}
  assert.deepEqual(parts,allowed);
  assert.equal(seen[end],2,'lumen through the bend at '+x)}
// Two cuts through the cortex. Follow each ray out to the capsule and back
// to the tuft. Urinary space separates the two, and clefts notch the tuft.
function contour(x,y){
  const rim=[],capsule=[];
  const n=90;
  for(let a=0;a<n;a++){
    const c=Math.cos(a*2*Math.PI/n),s=Math.sin(a*2*Math.PI/n);
    let r=30;
    const label=()=>E.identify(x+c*r,y+s*r,1).part;
    while(r<130&&label()!=="Bowman's capsule")r++;
    assert.ok(r<130,'capsule at '+a);
    capsule.push(r--);
    assert.equal(label(),'Urinary space');
    while(label()==='Urinary space')r--;
    rim.push(r)}
  // A cleft lies between two loops that reach farther out.
  const clefts=rim.filter((r,i)=>r+4<Math.min(Math.max(rim[(i+1)%n],rim[(i+2)%n]),Math.max(rim[(i+n-1)%n],rim[(i+n-2)%n])));
  assert.ok(clefts.length>=6,'lobulated tuft '+clefts.length);
  return Math.max(...capsule)-Math.min(...capsule)}
for(const sex of [0,1]){
  E.setSex(sex);
  // Two adjacent vasa recta in a long section. The red-cell area should
  // remain similar without synchronised rows every 8.48 µm along the axis.
  // Project the red pixels onto the vessel direction and measure how
  // strongly their phases agree at the old spacing (1 for perfect rows).
  const n=320,rgba=new Uint8ClampedArray(n*n*4);
  E.renderTile(-75946,710795,0.5,n,rgba);
  let red=0,s=0,c=0;
  for(let y=0;y<n;y++)for(let x=0;x<n;x++){
    const j=4*(y*n+x);
    if(rgba[j]-rgba[j+2]>55&&rgba[j+1]<175){
      const a=(0.24*x+0.97*y)*0.5*2*Math.PI/8.48;
      red++;s+=Math.sin(a);c+=Math.cos(a)
    }
  }
  assert.ok(red>0.2*n*n&&red<0.29*n*n,'vasa recta filling');
  assert.ok(Math.hypot(s,c)/red<0.17,'regular rows of red cells');
  assert.ok(contour(-104748,753626)>7);
  assert.ok(contour(-105180,751905)>13);

  for(const px of [0.5,1,4]){
    const trace=[];
    for(let x=-100483;x>=-100523;x--){
      const {part,rgb}=E.identify(x,752122,px);
      if(trace.at(-1)!==part)trace.push(part);
      assert.ok(rgb[1]>195,'obstruction at urinary pole '+x)}
    assert.deepEqual(trace,['Urinary space','Urinary pole','Proximal tubule']);
    for(const [x,y,label] of [[-94104,752727,'Proximal straight tubule'],[-94050,752720,'Thin descending limb'],
      [-87770,752127,'Thin ascending limb'],[-87850,752145,'Thick ascending limb']]){
      assert.equal(E.identify(x,y,px).part,label)}}
  traceTurn(-81960,751465,751498,true);
  traceTurn(-90281,754398,754434,false);
}
console.log('Lobulation, urinary pole, proximal straight tubule, thin and thick limbs and both turns passed in both anatomies');
