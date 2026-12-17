// Normal gland sections at several resolutions. Positions in micrometres.
//   node build.js && node tools/glands.js
const assert=require('node:assert/strict');
const {engine}=require('./lib');
const E=engine();
const myo='Myoepithelial cell',central='Centroacinar cell',ear='External acoustic meatus';
const fields=[
  [19233,701270,'Pancreas',central],
  [19128,701231,'Pancreas','Intralobular duct'],
  [48091,178001,'Parotid gland',myo],
  [48057,178048,'Parotid gland','Striated duct'],
  [30910,212871,'Submandibular gland',myo],
  [95838.28,1750566.65,'Skin',myo],
  [95822.28,1750533.65,'Skin','Eccrine duct'],
  [95780,1750543,'Skin','Eccrine sweat gland'],
  [67925,150754,ear,'Ceruminous secretory cells'],
  [67927,150737,ear,'Ceruminous gland · lumen'],
  [67986,150686,ear,myo],
  [-85384,106108,'Lacrimal gland',myo,1],
  [-73500,201465,'Sublingual gland',myo,1],
];
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,organ,part,plane=0] of fields){
    E.setPlane(plane);
    for(const px of [0.25,0.65,1]){
      const q=E.identify(x,y,px);
      assert.equal(q.organ,organ);
      assert.equal(q.part,part,organ+' '+x+','+y+' at '+px);
      if(part===myo||part===central){
        assert.ok(q.rgb[0]<(part===myo?150:215),organ+' nuclear stain');
        assert.notEqual(E.identify(x,y,5).part,part);
      }
    }
  }
  // One transect of the same duct must meet two dark nuclear rows on
  // either side of a narrow open lumen, in a single intact profile.
  E.setPlane(0);
  const angle=72*Math.PI/180;
  for(const px of [0.33,0.6]){
    let row='';
    for(let t=-16;t<=16;t+=0.25){
      const q=E.identify(95822.28+t*Math.cos(angle),1750533.65+t*Math.sin(angle),px);
      row+=q.part!=='Eccrine duct'?' ':q.rgb[1]>224?'L':q.rgb[0]<132?'N':'.';
    }
    assert.match(row.trim(),/^\.*N{6,}\.+N{6,}\.+L{18,34}\.+N{6,}\.+N{6,}\.*$/);
  }
}
console.log('glands: both anatomies, '+fields.length+' landmarks and two rows on each side of the eccrine duct passed');
