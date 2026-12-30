// Follow a complete scalp follicle from its ostium to the papillary stalk, and
// compare it with one that the plane crosses at a slant, one at rest and one
// rooted in the fat. Coordinates in µm.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib.js'),E=engine(BUILD);
function trace(x0,x1,y,px,where='Skin'){
  const parts=[];
  for(let x=x0;x<=x1;x++){
    const {part,organ}=E.identify(x,y,px);
    assert.equal(organ,where);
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
    // The plane crosses this follicle at a slant: at first only its outer sheath, further down the shaft as well.
    assert.deepEqual(trace(17374,17458,980,px),[coat,outer,coat]);
    assert.deepEqual(trace(17026,17216,2180,px),[coat,outer,inner,shaft,inner,outer,coat]);
    // A bulb in the fat, in its own sheath between whole fat cells.
    if(px<5){
      const fat=[];for(const [x0,x1] of [[3150,3175],[3478,3500]])fat.push(...trace(x0,x1,2801,px,'Subcutis'));
      assert.ok(fat.every(part=>part==='Adipose tissue'),'fat beside the bulb');
      assert.deepEqual(trace(3187,3466,2801,px),[coat,matrix,papilla,matrix,coat])
    }
  }
  // The cut just grazes the basal sheet here. Scan perpendicular to
  // the shaft for the old artefact of nuclei stretched across the chord.
  for(const id of ['','alopecia']){
    E.setPathology(id);
    let longest=0,dark=0;
    for(let a=-60;a<=60;a++){
      let run=0;
      for(let r=-21;r<=21;r+=0.5){
        const p=E.identify(17413-0.957*r-0.291*a,998-0.291*r+0.957*a,0.25);
        assert.equal(p.part,outer);
        if(p.rgb[0]<127){run+=0.5;dark++;longest=Math.max(longest,run)}
        else run=0
      }
    }
    assert.ok(dark>1500&&longest<8,'individual nuclei in the tangential outer sheath')
  }
  E.setPathology('');
  // A resting hair ends in a club, held by keratin in a sac of the outer sheath. The germ, the papilla and the streamer follow below it.
  for(const px of [0.25,1,3]){
    const down=[];
    for(let y=1097;y<=1660;y++){
      const part=E.identify(2937+(y-1097)*29/793,y,px).part;
      if(part!==down.at(-1))down.push(part)
    }
    assert.deepEqual(down,[shaft,'Club hair','Trichilemmal keratin',outer,'Secondary hair germ',papilla,'Follicular streamer']);
    assert.deepEqual(trace(2849,3037,1247,px),[coat,outer,'Trichilemmal keratin','Club hair','Trichilemmal keratin',outer,coat])
  }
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
  for(const px of [0.25,1,4,11.99])assert.deepEqual(trace(-1738,-1539,-1300,px),[coat,outer,inner,shaft,inner,outer,coat]);
}
console.log('hair: scalp ostium, sheaths, arrector, bulb, slanted and grazing cuts, a resting hair and a bulb in the fat in both sexes')
