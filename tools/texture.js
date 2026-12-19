// A mean colour can stay level even if a whole field turns flat in a
// single step. Measure local contrast too, at consecutive viewer levels
// over the same physical field. Run with --ref to check against main.
const assert=require('node:assert/strict'),{engine,BUILD,REF}=require('./lib');
const E=engine(BUILD),A=process.argv.includes('--ref')?engine(REF):null,N=88;
function field(e,x,y,px,n){
  const out=new Uint8ClampedArray(n*n*4);
  e.renderTile(x-px*n/2,y-px*n/2,px,n,out);
  return out}
function stats(p,n){
  const sum=[0,0,0];let d=0;
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){
    const k=(j*n+i)*4;
    for(let c=0;c<3;c++)sum[c]+=p[k+c];
    if(i)d+=Math.abs(p[k+1]-p[k-3]);
    if(j)d+=Math.abs(p[k+1]-p[k+1-4*n])}
  return {mean:sum.map(v=>v/(n*n)),contrast:d/(2*n*(n-1))}}

// Each pair straddles a former large step. A little contrast should
// already be present before the finer structures resolve.
const sites=[
  ['Myocardium',70,480,16],['Muscle',70,1080,32],['Liver',-80,620,16],
  ['Cortex',15.34,14.67,16],['White matter',42.16,71.54,8],
  ['Spleen',130,628,8],['Node',152,399,8],['Adrenal',70.3,679.8,8],
  ['Blood',46,478,4],['Stomach',113,612,32],['Testis',11.5,958,128,1],
  ['Epididymis',12,938.6,128,1],['Heart sagittal',-28,393,16,0,1]];
let drift=0;
for(const [name,X,Y,px,sx=0,pl=0] of sites){
  const x=X*1000,y=Y*1000;
  for(const e of [E,A])if(e){e.setPlane(pl);e.setSex(sx)}
  const pair=e=>[1,2].map(k=>stats(field(e,x,y,px/k,N*k),N*k));
  const now=pair(E),[lo,hi]=now.map(s=>s.contrast);
  let was='';
  if(A){
    const old=pair(A);
    was=old.map(s=>s.contrast.toFixed(1)).join(' → ')+'   |   ';
    // Muscle was recalibrated against resolved fibres. Compare its two
    // coarse levels to the same field at 1 µm, keeping the pixel test below.
    const remodelled=name==='Node'||name==='Adrenal';
    if(name==='Spleen'||remodelled){
      // A sinus, cord or arteriole can occupy a different part of the
      // crop after a change in geometry. Hold the physical field fixed.
      // Check each scale against the stain of the resolved tissue.
      const fine=stats(field(E,x,y,1,N*px),N*px);
      for(const level of now)for(let c=0;c<3;c++)
        assert.ok(Math.abs(level.mean[c]-fine.mean[c])<4,name+' vs resolved cells '+level.mean+' / '+fine.mean)
    }else if(name==='Muscle'){
      const fine=stats(field(A,x,y,1,N*px),N*px);
      for(const level of now)for(let c=0;c<3;c++)
        assert.ok(Math.abs(level.mean[c]-fine.mean[c])<3,'muscle vs resolved fibres')
    }else for(let i=0;i<2;i++)for(let c=0;c<3;c++)
      drift=Math.max(drift,Math.abs(now[i].mean[c]-old[i].mean[c]));
    for(const p of [px,px/2,2,1]){
      const a=A.identify(x,y,p),b=E.identify(x,y,p);
      // The rounded medullary cords now leave a sinus under the centre.
      if(name==='Node')assert.deepEqual([b.organ,b.part],['Axillary lymph node','Medullary sinus']);
      else assert.deepEqual([a.organ,a.part],[b.organ,b.part],name+' label at '+p);
      if(p<=2){
        const fine=field(A,x,y,p,N),fresh=field(E,x,y,p,N);
        if(remodelled||['Liver','Spleen','Stomach','Blood'].includes(name)){
          // These fields gained cells. Check stain and local contrast, then
          // require exact pixel equality in the overlap of a shifted redraw.
          const a=stats(fine,N),b=stats(fresh,N);
          if(remodelled){
            // The new central sinus is much paler than the old solid cord,
            // but fine cells must still be distinct from its background.
            const range=name==='Node'?[8,20]:[14,23];
            assert.ok(b.contrast>range[0]&&b.contrast<range[1],name+' fine contrast '+b.contrast)
          }else{
            assert.ok(Math.abs(b.contrast/a.contrast-1)<0.15,name+' fine contrast');
            if(name!=='Spleen')for(let c=0;c<3;c++)
              assert.ok(Math.abs(a.mean[c]-b.mean[c])<2,name+' fine mean')}
          E.identify(11500,958000,32);
          const pan=field(E,x+9*p,y+7*p,p,N);
          for(let j=7;j<N;j++)for(let i=9;i<N;i++)for(let c=0;c<3;c++)
            assert.equal(fresh[(j*N+i)*4+c],pan[((j-7)*N+i-9)*4+c],name+' fine pan')
        }else assert.ok(fresh.every((v,i)=>v===fine[i]),name+' high power')}}}
  console.log(name.padEnd(15),px,was+lo.toFixed(1)+' → '+hi.toFixed(1));
  assert.ok(lo>1.5&&lo>0.14*hi&&lo<1.5*hi,name+' low-power contrast')}
if(A){console.log('Largest mean channel change',drift.toFixed(2));assert.ok(drift<2)}

// Exact pan overlap, including four samples per pixel. Visit another
// level in between so stale weights or per-tile caches show up here.
E.setPlane(0);E.setSex(1);
for(const px of [4,8,16,32,64,128,256,512]){
  const a=field(E,70000,480000,px,N);
  E.identify(11500,958000,1);
  const b=field(E,70000+px*11,480000+px*7,px,N);
  for(let j=7;j<N;j++)for(let i=11;i<N;i++)for(let c=0;c<3;c++)
    assert.equal(a[(j*N+i)*4+c],b[((j-7)*N+i-11)*4+c],'pan at '+px);
  for(const [x,y] of [[20000,700000],[109000,612000]]){
    const q=E.identify(x,y,px);
    assert.equal(q.part,'Lumen');assert.deepEqual(q.rgb,[250,248,250])}}
console.log('texture: passed');
