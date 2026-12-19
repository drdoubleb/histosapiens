// Check what the viewer draws at high power. Run node build.js, then node tools/prostate.js.
const assert=require('node:assert/strict'),{engine,BUILD,raster}=require('./lib.js'),E=engine(BUILD,1,1);
const W=600,H=400,S=W+2,px=0.25,steps=[-1,1,-S,S,-S-1,-S+1,S-1,S+1];

// In a 150 by 100 µm field only the haematoxylin of nuclei takes red below 175.
// Measure each connected patch of stain, ignoring those crossing the frame.
function field(name,pl,x,y,rim=false){
  E.setPlane(pl);
  const rgb=raster(E,x,y,W*px,W,H),mask=new Uint8Array(S*(H+2));
  for(let j=0;j<H;j++)for(let i=0;i<W;i++)if(rgb[4*(j*W+i)]<175)mask[(j+1)*S+i+1]=1;
  let basal=0,secretory=0,spindles=0;
  for(let p=0;p<mask.length;p++)if(mask[p]){
    const q=[p];mask[p]=0;let edge=false;
    for(let k=0;k<q.length;k++){
      const t=q[k];
      if(t%S===1||t%S===W||t<2*S||t>=H*S)edge=true;
      for(const d of steps)if(mask[t+d]){mask[t+d]=0;q.push(t+d)}}
    if(edge)continue;
    const t=q[q.length>>1],u=x*1000+(t%S-0.5-W/2)*px,v=y*1000+(Math.floor(t/S)-0.5-H/2)*px;
    const part=E.identify(u,v,px).part,area=q.length*px*px;
    const where=name+' at '+u+', '+v+' µm, '+part+', '+area+' µm²';
    // Basal nuclei occupy about 10 µm² and secretory nuclei about 21 µm².
    if(part==='Glandular epithelium'||part==='Ductal epithelium'){
      assert(area>=5&&area<=28,where);
      if(area<14)basal++;else secretory++}
    else if(rim&&part==='Fibromuscular stroma'){
      assert(area>=17&&area<=40,where);spindles++}}
  assert(basal>=6&&secretory>=12&&(!rim||spindles>=6),name+' missing nuclei');
  console.log(name,basal,'basal,',secretory,'secretory'+(rim?', '+spindles+' stromal':''))}

field('Sagittal fold',1,-41.976,886.451,true);
field('Sagittal angle wrap',1,-42.16343,886.3616);
field('Small acinus',1,-42.49758,887.59727);
field('Coronal angle wrap',0,7.13322,903.93889);
field('Coronal fold',0,6.92102,904.42861);
field('Acinar neck',0,10.25,904.486);
field('Coronal branch',0,7.45,905.574);
field('Sagittal fork',1,-38.59,896.743);

// At the edges of the sparse branch grid, distant extensions of a
// curved duct once replaced normal tissue with rectangular lumen.
for(const [pl,x,y,part] of [[0,10.44,907.675,'Fibromuscular stroma'],[0,10.6,907.67,'Corpus amylaceum'],
    [1,-36.64,897.497,'Fibromuscular stroma'],[0,10,908.06,'Lumen'],[1,-38.61,896.623,'Lumen']]){
  E.setPlane(pl);
  for(const p of [1,4,16]){
    const a=E.identify(x*1000,y*1000,p);
    assert.equal(a.organ,part==='Lumen'?'Prostatic duct':'Prostate');
    assert.equal(a.part,part,'duct boundary at '+x+', '+y+' ('+p+' µm/px)')}}

// Pan away, visit other glands, then put the same fold on different tile boundaries.
for(const [pl,x,y] of [[1,-41.948,886.46],[0,10.25,904.486],[1,-38.59,896.743]]){
  E.setPlane(pl);
  const fold=n=>raster(E,x,y,n/8,n,n),a=fold(128);
  raster(E,pl?-40.61:7.45,pl?899.91:905.49,2400,600,600);
  const b=fold(192);
  for(let j=0;j<128;j++){
    const start=4*((j+32)*192+32);
    assert.deepEqual(a.subarray(j*512,(j+1)*512),b.subarray(start,start+512),'fold changed after panning at '+x+', '+y)}}
console.log('prostate: passed');
