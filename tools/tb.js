// Run after node build.js. Check the guided fields and the distribution of
// acid-fast material, including after a change of slide or stain.
const assert=require('node:assert/strict'),{engine,raster}=require('./lib.js');
const E=engine(),tb=E.pathologies.find(c=>c.id==='tb');
assert(tb.stains.includes('afb'));
const targets={
  'upper-lobe-cluster':'caseous necrosis',
  'satellite-granuloma':'epithelioid histiocytes',
  'caseation':'caseous necrosis',
  'lymphocytic-cuff':'lymphocytic cuff',
  'epithelioid-histiocytes':'epithelioid histiocytes',
  'langhans-giant-cell':'Langhans giant cell',
  'acid-fast-bacilli':'caseous necrosis'
};
const stop=id=>tb.stops.find(s=>s.id===id);
const red=(r,g,b)=>r>g+90&&r>b+50&&g<85;
function redArea(x,y){
  const rgba=raster(E,x,y,70,280);
  let n=0;
  for(let i=0;i<rgba.length;i+=4)if(red(rgba[i],rgba[i+1],rgba[i+2]))n++;
  return n
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology('tb');
  for(const [id,part] of Object.entries(targets)){
    const s=stop(id);
    assert.equal(s.pl,0,id);
    for(const stain of ['afb','']){
      E.setStain(stain);
      const q=E.identify(s.x*1000,s.y*1000,s.w/1150);
      assert.equal(q.organ,'Right lung');
      const target=stain==='afb'&&id==='acid-fast-bacilli'?'Acid-fast bacillus':'Tuberculosis · '+part;
      assert.equal(q.part,target,id)
    }
  }
  // In the guided giant cell, the arc of nuclei is open to the left.
  const g=stop('langhans-giant-cell');
  let left=0,right=0;
  for(let i=-31;i<=31;i++)for(let j=-29;j<=29;j++){
    const q=E.identify(g.x*1000+i,g.y*1000+j,0.25);
    if(q.part.endsWith('Langhans giant cell')&&q.rgb[2]>q.rgb[0]+20){
      if(i< -11)left++;
      if(i>11)right++
    }
  }
  assert(right>80&&left<right/5,'nuclear arc');
  const {x,y}=stop('acid-fast-bacilli');
  assert.equal(redArea(x,y),0);
  E.setStain('afb');
  assert(red(...E.identify(x*1000,y*1000,0.25).rgb));
  const beside=E.identify(x*1000+4,y*1000,0.25),[r,,b]=beside.rgb;
  assert.equal(beside.part,'Tuberculosis · caseous necrosis');
  assert(b>r+20,'counterstain');
  const area=redArea(x,y);
  assert(area>35&&area<135,'sparse rods');
  assert.equal(redArea(-95.1,331.95),0,'central caseum');
  // Each granuloma replaces lung. AFB stays negative at the same point
  // after switching back to the underlying anatomy.
  const sites=[];
  for(let i=-99000;i<=-91200;i+=109)for(let j=328040;j<=335740;j+=109)
    if(E.identify(i,j,0.25).part.startsWith('Tuberculosis · '))sites.push([i,j]);
  assert(sites.length>900&&sites.length<1300);
  E.setPathology('');
  assert.equal(redArea(x,y),0);
  for(const [i,j] of sites)assert.equal(E.identify(i,j,0.25).organ,'Right lung');
  E.setStain()
}
console.log('Pulmonary tuberculosis and AFB checks passed for both anatomies.')
