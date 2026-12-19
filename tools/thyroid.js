// Normal follicles and the existing incidental papillary focus. Coordinates in µm.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib');
const E=engine(),epi='Optically clear, overlapping nuclei',core='Fibrovascular core';
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,part] of [
    [-22039.18,269936.93,'Colloid'],[-22081,269940,'Follicular epithelium'],
    [-22083.87,269976.75,'Interfollicular stroma'],[-22108.85,269949.27,'Capillary'],
    [-22115.87,269897.6,'Capillary endothelium'],[-24497.8,278955,epi],[-24483.4,278955,core]
  ])for(const p of [0.25,0.5,1,2])assert.equal(E.identify(x,y,p).part,part);
  // Across the lobe surface and its reflection around the parathyroid,
  // the capsule should meet stroma rather than cut across colloid.
  for(const [x,y,step] of [[32000,270000,1],[15000,262500,-1]]){
    let seen=false;
    for(let j=0;j<1000;j++){
      const part=E.identify(x+step*j,y,1).part;
      if(part!=='Thyroid capsule')continue;
      seen=true;
      assert.equal(E.identify(x+step*(j-1),y,1).part,'Interfollicular stroma');
      break
    }
    assert(seen,'thyroid capsule')
  }
  // Reuse the same cell cache after a change of field, zoom and tile origin.
  for(const [x,y] of [[-22081,269940],[-24500,279000]])for(const p of [0.25,1,4,16]){
    const a=new Uint8ClampedArray(4*32*32),b=new Uint8ClampedArray(a.length);
    E.renderTile(x,y,p,32,a);
    E.renderTile(-25100,278800,1,32,b);
    E.renderTile(x+5*p,y+3*p,p,32,b);
    for(let i=0;i<29;i++)assert.deepEqual(b.subarray(128*i,128*i+108),a.subarray(128*(i+3)+20,128*(i+4)))
  }
}
// Crossing the lining should usually find a sliver of cytoplasm before
// reaching dark chromatin. Check both the luminal and vascular sides and
// guard against a false pass from losing nuclei or obscuring the core.
let edges=0,dark=0,lining=0,nuclei=0,axis=0,red=0;
for(let j=0;j<110;j++){
  let prev;
  for(let i=0;i<550;i++){
    const q=E.identify(-24555+i*0.2,278955+j*0.8,0.25);
    if(prev&&(q.part===epi)!==(prev.part===epi)){
      edges++;
      if((q.part===epi?q:prev).rgb[0]<175)dark++
    }
    if(q.part===epi){lining++;if(q.rgb[0]<175)nuclei++}
    if(q.part===core){axis++;if(q.rgb[0]>q.rgb[2]+50)red++}
    prev=q
  }
}
assert(edges>300&&dark<edges*0.05,JSON.stringify({edges,dark}));
assert(lining>10000&&nuclei>lining*0.25&&axis>6000&&red>400,JSON.stringify({lining,nuclei,axis,red}));
// Sample the same positions at consecutive levels in each field.
for(const [x,y,width] of [[-22000,270000,4000],[-24500,279000,1700]]){
  const random=rng(3),powers=[0.5,1,2,4,8,16,32,64,128,256],means=powers.map(()=>[0,0,0]);
  for(let j=0;j<6000;j++){
    const a=x+width*(random()-0.5),b=y+width*(random()-0.5);
    powers.forEach((p,k)=>E.identify(a,b,p).rgb.forEach((v,c)=>means[k][c]+=v/6000))
  }
  means.slice(1).forEach((m,i)=>m.forEach((v,c)=>assert(Math.abs(v-means[i][c])<4,'zoom step at '+powers[i+1])))
}
console.log('thyroid: follicular lining, capillary, papillary core and nuclear margins, shifted tiles and zoom passed ('+dark+'/'+edges+' dark edge samples)');
