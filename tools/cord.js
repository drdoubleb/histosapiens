// Dorsal side up. Check each transverse level, the paths to the mixed
// spinal nerves and the sagittal conus. Distances in mm except pixel size.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine(undefined,2,0),at=(x,y,p=32)=>E.identify(x*1000,y*1000,p);
const cervical='Spinal cord · cervical enlargement';
function path(side,points){
  const names=[];
  for(let j=1;j<points.length;j++){
    const [x,y]=points[j-1],[u,v]=points[j];
    for(let i=0;i<=100;i++){
      const name=at(58.5+side*(x+(u-x)*i/100),51+y+(v-y)*i/100,4).organ;
      if(names.at(-1)!==name)names.push(name)
    }
  }
  return names
}
for(const sex of [0,1]){
  E.setPlane(2);E.setSex(sex);
  for(const side of [-1,1]){
    assert.deepEqual(path(side,[[2.6,-3.75],[3.84,-4.63],[5.6,-5],[7.1,-5.27],[10.8,-5.3],[14.6,-4.5],[18,-3.2]]),
      [cervical,'Dorsal root','Dorsal root ganglion','Spinal nerve']);
    assert.deepEqual(path(side,[[3.1,3.45],[5.3,3.46],[7.4,2.88],[10.5,0.4],[13.35,-2.84],[14.68,-4.17]]),
      [cervical,'Ventral root','Spinal nerve']);
    for(const [u,v,part] of [[0.5,-3.5,'Gracile fasciculus'],[1.7,-3.4,'Cuneate fasciculus'],[2.6,-3.45,'Substantia gelatinosa'],
      [1.5,-1.7,'Dorsal horn'],[1.9,1.2,'Ventral horn'],[4.1,-1.4,'Lateral corticospinal tract']])
      assert.equal(at(58.5+side*u,51+v).part,part);
    assert.equal(at(21.4+side*1.45,71.45).part,'Lateral horn');
    assert.equal(at(21.4+side*0.6,70.7).part,'Dorsal nucleus of Clarke')
  }
  // The thoracic section has proportionately less grey matter than
  // either enlargement, and the sacral cord has more grey than white.
  const fractions=[];
  for(const [x,y] of [[58.5,51],[21.4,71.5],[41.3,71.5],[64.4,71.5]]){
    for(const px of [0.5,4,16,32]){
      for(const [u,v,part] of [[0,0,'Central canal'],[0.058,0,'Ependyma'],[0,0.75,'Anterior white commissure'],
        [0,1.5,'Anterior median fissure'],[0.1,1.5,'Pia mater']])assert.equal(at(x+u,y+v,px).part,part)
    }
    let grey=0,total=0;
    for(let i=-65;i<=65;i++)for(let j=-47;j<=47;j++){
      const q=at(x+i/10,y+j/10);
      if(!q.organ.startsWith('Spinal cord'))continue;
      total++;if(/Grey|horn|gelatinosa|Clarke/.test(q.part))grey++
    }
    fractions.push(grey/total)
  }
  const [c,t,l,s]=fractions;
  assert.ok(t<c&&c<l&&l<0.5&&s>0.5,fractions.join(', '));
  assert.equal(at(62.8,66).part,'Nerve root fibres');
  E.setPlane(1);
  for(const px of [0.5,4,16,32]){
    assert.equal(at(16,160,px).part,'Central canal');
    assert.equal(at(16.058,160,px).part,'Ependyma');
    assert.equal(at(38,690,px).part,'Filum terminale');
    assert.equal(at(38.8,690,px).organ,'Cauda equina')
  }
  for(let y=620;y<=629;y+=0.1){
    let connected=false;
    for(let x=43;x<=44.5;x+=0.03){
      const q=at(x,y);
      if(q.organ==='Spinal cord'||q.part==='Filum terminale'){connected=true;break}
    }
    assert.ok(connected,'gap below conus at '+y)
  }
}
console.log('Cord levels, commissures, both cervical roots, conus and cauda equina passed in both anatomies.');
