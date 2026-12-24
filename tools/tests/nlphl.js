// The LP and Reed–Sternberg cells are deliberately centred at the same
// coordinates. Check localization on both sides of the comparison.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y)=>E.identify(x,y,0.25);
function score(mode,x,y){
  E.setStain(mode);
  const [r,,b]=at(x,y).rgb;
  return r-b
}
// Follow the CD20 reaction around the large cell. A single point may
// fall on a faint arc of membrane or miss a tangential profile.
function membrane(x,y){
  E.setStain('cd20');
  const peaks=[];
  for(let i=0;i<64;i++){
    const a=i*Math.PI/32;
    let peak=0;
    for(let r=6;r<=12.5;r+=0.25){
      const {part,rgb:[red,,blue]}=at(x+r*Math.cos(a),y+r*Math.sin(a));
      if(part==='NLPHL · LP cell')peak=Math.max(peak,red-blue)
    }
    peaks.push(peak)
  }
  peaks.sort((a,b)=>a-b);
  assert(peaks[16]>45&&peaks[32]>55,'strong CD20 over most of the LP cell membrane');
  assert(peaks[56]-peaks[8]>17,'both pale and strong arcs of membrane')
}
function fraction(mode,x,y,ring=false){
  E.setStain(mode);
  let n=0,positive=0;
  for(let i=-54;i<=54;i++)for(let j=-54;j<=54;j++){
    const d=Math.hypot(i,j);
    if(ring&&(d<11||d>18))continue;
    const [r,,b]=at(x+i,y+j).rgb;
    if(r-b>24)positive++;
    n++
  }
  return positive/n
}
for(const sex of [0,1]){
  E.setPlane(0);E.setSex(sex);E.setPathology('');E.setStain();
  const far=()=>[at(68100,281712),at(56000,282904),at(54936,285928),at(15000,320751)];
  const normal=far(),muscle=at(56000,283614);
  assert.equal(at(68100,282258).organ,'Subcutis');
  E.setPathology('nlphl');
  assert.deepEqual(far(),normal);
  assert.equal(at(68100,282258).part,'NLPHL · capsule');
  assert.equal(at(56000,283614).organ,muscle.organ);
  assert.notDeepEqual(at(56000,283614),muscle);
  assert.equal(at(63547,291856).part,'Efferent lymphatic vessel');
  const nucleus=[64900.6,286899],rim=[64893.5,286891.5],rosette=[64997.79,286780.79];
  assert.equal(at(...nucleus).part,'NLPHL · LP cell');
  assert.equal(at(...rim).part,at(...nucleus).part);
  membrane(...nucleus);
  assert(score('cd20',...nucleus)<-25);
  assert(score('pax5',...nucleus)>55&&score('pax5',...rim)<12);
  for(const mode of ['cd3','pd1','cd30','cd15','cd10']){
    assert(score(mode,...rim)<12&&score(mode,...nucleus)<-25,mode+' on LP cell')
  }
  // CD20 outlines the nodules. The internodular population is T-rich.
  const zone=[64400,286600];
  assert(fraction('cd20',...nucleus)>2*fraction('cd3',...nucleus));
  assert(fraction('cd3',...zone)>2*fraction('cd20',...zone));
  assert(fraction('pd1',...rosette,true)>4*fraction('pd1',...rosette));
  assert(fraction('pd1',...rosette)<fraction('cd3',...rosette));
  const t=[65010.5,286788];
  assert(score('pd1',...t)>45&&score('cd3',...t)>45&&score('cd20',...t)<10);
  E.setStain();E.setPathology('chl');
  assert.equal(at(...nucleus).part,'Hodgkin lymphoma · Reed–Sternberg cell');
  assert(score('cd30',64901.75,286905.25)>48);
  E.setPathology('nlphl');
  assert(score('cd30',64901.75,286905.25)<12);
  assert.equal(at(...nucleus).part,'NLPHL · LP cell')
}
console.log('LP cell markers, T-cell rosettes, B-cell nodules, nodal margin and cHL comparison passed.');
