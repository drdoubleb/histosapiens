// Follow a complete scalp follicle from its ostium to the papillary stalk,
// and compare it with a grazing section missing both shaft and papilla.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib.js'),E=engine(BUILD);
function trace(x0,x1,y,px){
  const parts=[];
  for(let x=x0;x<=x1;x++){
    const {part,organ}=E.identify(x,y,px);
    assert.equal(organ,'Skin');
    if(part!==parts.at(-1))parts.push(part)
  }
  return parts
}
const shaft='Hair shaft',inner='Inner root sheath',outer='Outer root sheath',coat='Connective tissue sheath',
  wall='Infundibulum',canal='Follicular canal',matrix='Hair matrix',papilla='Dermal papilla';
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const px of [0.25,1,2.1,3,4,5,8,11.99]){
    for(const y of [6,20,60,100,200]){
      const x=Math.round(-5675+0.27*y);
      assert.deepEqual(trace(x-68,x+68,y,px),[wall,canal,shaft,canal,wall])
    }
    assert.deepEqual(trace(-5502,-5302,1000,px),[coat,outer,inner,shaft,inner,outer,coat]);
    assert.deepEqual(trace(-5467,-5380,1250,px),['Arrector pili muscle',coat,outer,inner]);
    assert.deepEqual(trace(-5327,-5058,1818,px),[coat,matrix,papilla,matrix,coat]);
    // A cut alongside the shaft. At this height the plane misses the taper
    // of the inner sheath too. At bulb level it sees matrix throughout.
    assert.deepEqual(trace(-4023,-3867,1000,px),[coat,outer,coat]);
    assert.deepEqual(trace(-3826,-3582,1818,px),[coat,matrix,coat])
  }
  // The cut just grazes the basal sheet here. Scan perpendicular to
  // the shaft for the old artefact of nuclei stretched across the chord.
  for(const id of ['','alopecia']){
    E.setPathology(id);
    let longest=0,dark=0;
    for(let a=-60;a<=60;a++){
      let run=0;
      for(let r=-21;r<=21;r+=0.5){
        const p=E.identify(-1452+0.941*r+0.341*a,1175-0.341*r+0.941*a,0.25);
        assert.equal(p.part,outer);
        if(p.rgb[0]<127){run+=0.5;dark++;longest=Math.max(longest,run)}
        else run=0
      }
    }
    assert.ok(dark>1500&&longest<8,'individual nuclei in the tangential outer sheath')
  }
  E.setPathology('');
  // Test the vascular loop and the gain in nuclear density in matrix.
  let red=0,dark=0;
  for(let y=1785;y<=1825;y++)for(let x=-5215;x<=-5160;x++){
    const p=E.identify(x,y,0.5);
    if(p.part===papilla&&p.rgb[0]-p.rgb[2]>85)red++;
    const m=E.identify(x-72,y,0.5);
    if(m.part===matrix&&m.rgb[0]<120)dark++
  }
  assert.ok(red>35&&dark>515,'vascular papilla and crowded matrix');
  for(const px of [12,16,32,55.99])assert.equal(E.identify(-5404,1000,px).part,'Hair follicle');
  E.setPlane(1);
  for(const px of [0.25,1,4,11.99])assert.deepEqual(trace(-2942,-2760,1000,px),[coat,outer,inner,shaft,inner,outer,coat]);
}
console.log('hair: scalp ostium, sheaths, arrector, bulb and grazing cuts in both sexes')
