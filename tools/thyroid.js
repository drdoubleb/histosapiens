// Normal follicles and papillary carcinoma with cervical nodal spread. Coordinates in µm.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib');
const E=engine(),epi='Optically clear, overlapping nuclei',core='Fibrovascular core';
const deposits=[[-13050,296910,'Level VI · Right paratracheal node'],[-53590,267720,'Level IV · Right lower jugular node']];
// Follow one arm of the septum from the fork in the right lobe. It bends
// and tapers, with stroma on both sides and the same banks at each power.
{
  const mid=[],width=[];
  for(let x=-20940;x<=-20180;x+=40){
    const y=280225+Math.round(0.23*(x+21060)),band=[];
    for(let j=y-90;j<=y+90;j++){
      const inside=p=>E.identify(x,j,p).part==='Interlobular septum';
      const fine=inside(0.5);if(fine)band.push(j);
      assert.equal(inside(16),fine)
    }
    assert(band.length>9&&band.at(-1)-band[0]+1===band.length,'continuous septum at '+x);
    for(const j of [band[0]-1,band.at(-1)+1])assert.equal(E.identify(x,j,0.5).part,'Interfollicular stroma');
    mid.push((band[0]+band.at(-1))/2-y);width.push(band.length)
  }
  assert(Math.max(...mid)-Math.min(...mid)>24&&Math.max(...width)-Math.min(...width)>10,'septal bend and taper')
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,part] of [
    [-22039.18,269936.93,'Colloid'],[-22081,269940,'Follicular epithelium'],
    [-22083.87,269976.75,'Interfollicular stroma'],[-22108.85,269949.27,'Capillary'],
    [-22115.87,269897.6,'Capillary endothelium'],[-24500,279000,'Colloid']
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
  // The primary and deposits appear together. Compare both opposite
  // nodes and the residual lymphoid tissue with the unaltered slide.
  const controls=[[13050,296910],[53590,267720],[-13040,298510],[-53850,270128]];
  const sample=([x,y])=>E.identify(x,y,1);
  const before=controls.map(sample),normal=deposits.map(sample);
  deposits.forEach((site,i)=>assert.equal(normal[i].organ,site[2]));
  E.setPathology('ptc');
  assert.deepEqual(controls.map(sample),before);
  for(const p of [0.25,0.5,1,2,4,16]){
    assert.equal(E.identify(-24471,278976,p).part,epi);
    assert.equal(E.identify(-24260,278983,p).part,'Psammoma body');
    // A broad vascular stalk just beneath the grooved nuclei.
    for(let i=0;i<28;i++)assert.equal(E.identify(-24471,278985+i,p).part,core);
    for(const [x,y,name] of deposits){
      const n=E.identify(x,y,p);
      assert.equal(n.organ,name+' · metastatic papillary thyroid carcinoma');
      assert.equal(n.part,epi);
      assert.equal(E.identify(x,y+55,p).part,core)
    }
  }
  // Reuse the same cell cache after a change of field, zoom and tile origin.
  for(const [x,y] of [[-22081,269940],[-24500,279000],...deposits])for(const p of [0.25,1,4,16]){
    const a=new Uint8ClampedArray(4*32*32),b=new Uint8ClampedArray(a.length);
    E.renderTile(x,y,p,32,a);
    E.renderTile(-25100,278800,1,32,b);
    E.renderTile(x+5*p,y+3*p,p,32,b);
    for(let i=0;i<29;i++)assert.deepEqual(b.subarray(128*i,128*i+108),a.subarray(128*(i+3)+20,128*(i+4)))
  }
  E.setPathology('');
  assert.deepEqual(deposits.map(sample),normal);
  assert.equal(E.identify(-24500,279000,1).part,'Colloid')
}
E.setPathology('ptc');
// The same crowded lining covers both the primary and the deposits.
// Keep space between the fronds and a relatively delicate vascular core.
for(const [x,y] of [[-24500,279000],...deposits]){
  let cells=0,stalk=0,gaps=0;
  for(let j=-340;j<340;j+=5)for(let i=-340;i<340;i+=5){
    const part=E.identify(x+i,y+j,1).part;
    if(part===epi)cells++;
    if(part===core)stalk++;
    if(part==='Papillary carcinoma')gaps++
  }
  const n=cells+stalk+gaps;
  assert(gaps>0.15*n&&gaps<0.4*n&&cells>1.5*stalk&&stalk>0.14*n,JSON.stringify({x,y,cells,stalk,gaps}))
}
// Crossing the lining should usually find a sliver of cytoplasm before
// reaching dark chromatin. Check both the luminal and vascular sides and
// guard against a false pass from losing nuclei or obscuring the core.
let edges=0,dark=0,lining=0,nuclei=0,axis=0,red=0;
for(let j=0;j<110;j++){
  let prev;
  for(let i=0;i<1100;i++){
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
assert(lining>10000&&nuclei>lining*0.25&&axis>30000&&red>1200,JSON.stringify({lining,nuclei,axis,red}));
// Sample the same positions at consecutive levels in each field.
for(const [x,y,width] of [[-22000,270000,4000],[-24500,279000,1700],[-13050,296910,1050],[-53590,267720,700]]){
  const random=rng(3),powers=[0.5,1,2,4,8,16,32,64,128,256],means=powers.map(()=>[0,0,0]);
  for(let j=0;j<6000;j++){
    const a=x+width*(random()-0.5),b=y+width*(random()-0.5);
    powers.forEach((p,k)=>E.identify(a,b,p).rgb.forEach((v,c)=>means[k][c]+=v/6000))
  }
  means.slice(1).forEach((m,i)=>m.forEach((v,c)=>assert(Math.abs(v-means[i][c])<4,'zoom step at '+powers[i+1])))
}
console.log('thyroid: bending septum, follicular lining, capillary, papillary core and nuclear margins, nodal deposits and reset, shifted tiles and zoom passed ('+dark+'/'+edges+' dark edge samples)');
