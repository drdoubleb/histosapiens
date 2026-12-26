// The follicular variant of papillary carcinoma beside follicular carcinoma.
// Both have the same nodule, capsule and tongue of invasion. The nuclei, the
// colloid and the capsular vein tell them apart. Coordinates in um.
const {engine,rng}=require('../lib.js'),assert=require('node:assert/strict');
const E=engine(),at=(id,x,y,px=0.5)=>{E.setPathology(id);return E.identify(x,y,px)};
const name='Papillary carcinoma, follicular variant · ',tail=q=>q.part.replace(/^.* · /,'');
const kind=q=>/fibrous capsule|compressed stroma/.test(q.part)?'capsule':/vein/.test(q.part)?'vein':/arcinoma/.test(q.part)?'tumor':'outside';
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  // Every ray from the middle meets the capsule at the same depth in both,
  // and the normal gland beyond it is untouched.
  for(let k=0;k<72;k++){
    const c=Math.cos(k*Math.PI/36),s=Math.sin(k*Math.PI/36);
    for(let r=3000;r<14000;r+=190){
      const x=21965+c*r,y=270012+s*r;
      if(x<16300&&Math.abs(y-270100)<900)continue;   // the vein is compared below
      const [fv,ftc,normal]=['fvptc','ftc',''].map(id=>at(id,x,y,1));
      assert.equal(kind(fv),kind(ftc),[x,y].join(', '));
      if(kind(fv)==='outside')assert.deepEqual(fv,ftc);
      if(r>13000)assert.deepEqual(fv,normal)}
  }
  for(const px of [0.25,1,4,16]){
    // Tumor crosses the capsule here without a break, but not further up.
    for(let x=28100;x<=30950;x+=25)assert.equal(kind(at('fvptc',x,269977,px)),'tumor');
    assert(at('fvptc',30000,269977,px).part.startsWith(name+'capsular invasion'));
    assert.equal(at('fvptc',28940,267000,px).part,name+'fibrous capsule');
    // The vein holds blood alone. Follicular carcinoma fills the same point.
    for(let x=15030;x<=15440;x+=10)assert.equal(at('fvptc',x,270100,px).part,name+'capsular vein lumen');
    assert(at('ftc',15230,270053,px).part.includes('tumor thrombus'));
    assert.equal(at('fvptc',21988,270011.5,Math.min(px,1)).part,name+'large, clear, overlapping nuclei')
  }
  // No distant spread, and the other lobe and its nodes stay normal.
  for(const [x,y] of [[-24500,279000],[-13050,296910],[-53590,267720],[-124000,858000],[116000,924000]])
    assert.deepEqual(at('fvptc',x,y),at('',x,y))
}
E.setSex(0);
// Nuclei are paler than in follicular carcinoma and take up much more of the
// epithelium. In the variant they have a label of their own. In follicular
// carcinoma they are the blue part of the follicular cells.
const nuclei=id=>{
  let green=0,n=0,cells=0;
  for(const [x0,y0] of [[21700,269800],[20300,272200]])for(let j=0;j<400;j+=4)for(let i=0;i<800;i+=3){
    const q=at(id,x0+i,y0+j,0.25);
    if(!/nuclei|follicular cells/.test(q.part))continue;
    cells++;
    if(id==='fvptc'?q.part.endsWith('nuclei'):q.rgb[2]>q.rgb[0]+12){n++;green+=q.rgb[1]}}
  return {cover:n/cells,green:green/n}
};
{
  const fv=nuclei('fvptc'),ftc=nuclei('ftc'),say=JSON.stringify({fv,ftc});
  assert(fv.cover>1.5*ftc.cover&&fv.green>ftc.green+35,say)
}
// Dense colloid with scalloped edges, and not one papilla in the nodule.
{
  const count=new Map(),green={},random=rng(8);let n=0;
  for(const id of ['fvptc','ftc',''])for(let k=0;k<9000;k++){
    const x=(id?17500:-27000)+9000*random(),y=(id?262500:262000)+(id?16000:20000)*random(),q=at(id,x,y),part=tail(q);
    if(id==='fvptc'){n++;count.set(part,(count.get(part)||0)+1)}
    if(/colloid$/i.test(part)){const g=green[id]??=[0,0];g[0]+=q.rgb[1];g[1]++}}
  const mean=id=>green[id][0]/green[id][1];
  assert(mean('fvptc')<mean('ftc')-22&&mean('fvptc')<mean('')-20,[mean('fvptc'),mean('ftc'),mean('')].join(', '));
  assert(![...count.keys()].some(k=>/papill|fibrovascular|psammoma/i.test(k)),[...count.keys()].join(', '));
  assert(count.get('dense colloid')>0.15*n&&count.get('large, clear, overlapping nuclei')>0.1*n)
}
// The same light at each magnification in small and larger follicles.
E.setPathology('fvptc');
for(const [x,y,w] of [[21965,270012,1500],[20700,272600,1400]]){
  const random=rng(6),powers=[0.5,1,2,4,8,16,32,64,128],means=powers.map(()=>0),n=6000;
  for(let k=0;k<n;k++){const a=x+w*(random()-0.5),b=y+w*(random()-0.5);powers.forEach((p,i)=>means[i]+=E.identify(a,b,p).rgb[1]/n)}
  means.forEach((m,i)=>assert(Math.abs(m-means[0])<9&&(!i||Math.abs(m-means[i-1])<5),powers[i]+' um/px: '+means.map(v=>v.toFixed(0))))
}
// Its cells share a cache with follicular carcinoma. Switching between the
// two, and drawing a shifted tile, must not change either.
{
  const N=24,a=new Uint8ClampedArray(4*N*N),b=new Uint8ClampedArray(4*N*N);
  for(const id of ['fvptc','ftc'])for(const [x,y] of [[21988,270011.5],[20700,272600],[29259,269977],[15230,270053]])for(const px of [0.25,1,4]){
    E.setPathology(id);E.renderTile(x,y,px,N,a);
    E.setPathology(id==='ftc'?'fvptc':'ftc');E.renderTile(x-9*px,y,px,N,b);
    E.setPathology(id);E.renderTile(x+4*px,y+3*px,px,N,b);
    for(let j=0;j<N-3;j++)assert.deepEqual(b.subarray(4*N*j,4*N*j+4*(N-4)),a.subarray(4*(N*(j+3)+4),4*N*(j+4)),id+' '+[x,y,px])
  }
}
console.log('Shared capsule and invasion, vein free of tumor, large pale nuclei, dense colloid, no papillae, tone and case switching passed.')
