// Dorsal side up. Check each transverse level, the paths to the mixed
// spinal nerves and the sagittal conus. Distances in mm except pixel size.
const assert=require('node:assert/strict'),{engine,space}=require('./lib');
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
// The arachnoid lines the dura in one thin sheet with cells in every plane. It starts in the skull and ends against the filum. A row from the fluid (x0)
// out to the dura (x1) gives where the sheet begins and ends (mm), and what lies between it and the bone.
for(const sex of [0,1]){
  E.setSex(sex);
  const sheet=(x0,x1,y,px)=>{const st=x1>x0?0.002:-0.002;let a=NaN,b=NaN,dura=false;
    for(let x=x0;(x1-x)*st>0;x+=st){const q=at(x,y,px);
      if(q.part==='Arachnoid mater'){if(a!==a)a=x;b=x}
      else if(b===b){dura=/^Dura mater$/.test(q.organ)||q.part==='Dura mater';break}}
    return {w:Math.abs(b-a)*1000,b,dura}};
  const rows=(pl,list,lo,hi)=>{E.setPlane(pl);for(const px of [0.5,4,16])for(const [x0,x1,y] of list){const s=sheet(x0,x1,y,px);
    assert(s.dura&&s.w>=lo&&s.w<=hi,'arachnoid in plane '+pl+' at '+x1+', '+y+', '+px+' um: '+JSON.stringify(s))}};
  rows(1,[[8.6,8.2,156],[8.7,8.2,158],[10,9.5,200],[21.9,21,300],[52.8,52,400],[34.9,34,650],[31.9,31,700],[48.2,47.3,790],[62.2,61.4,822],
    [23.2,23.8,159],[22,22.5,200],[33.8,34.4,300],[63.3,64,400],[47.2,47.7,650],[44.2,44.8,700],[55.6,56.3,790],[64.3,64.9,822]],10,45);
  const side=[];for(let y=156;y<=186;y+=1.5)for(const s of [1,-1])side.push([s*11.6,s*17,y]);
  rows(0,side.filter(r=>r[2]<161||r[2]>165).concat([[12.35,13.4,162.5],[-12.35,-13.4,162.5]]),10,60);
  rows(2,[[71.8,72.6,71.5],[57,56.1,71.5],[70,72.2,73]],10,60);
  // No bone lies bare against the fluid at the side of the foramen magnum, and the lining has no step.
  E.setPlane(0);
  for(const s of [1,-1]){let last=null;for(let y=157;y<=170;y+=0.25){const q=sheet(s*12.35,s*17,y,2);assert(q.dura,'coronal rim at '+y);
    if(last!==null)assert(Math.abs(q.b-last)<0.29,'step in the coronal rim at '+y);last=q.b}}
  // Cells in the sheet: the share of dark samples along it.
  for(const [pl,x0,x1,y] of [[1,8.7,8.2,158],[1,31.9,31,700],[1,44.2,44.8,700],[1,23.2,23.8,159],[0,12.2,13,170],[0,-12.2,-13,170],[0,14.6,16,158],[2,71.8,72.6,71.5]]){
    E.setPlane(pl);let n=0,dark=0;const a=sheet(x0,x1,y-0.4,0.5).b,b=sheet(x0,x1,y+0.4,0.5).b;
    for(let k=0;k<=530;k++)for(let j=-24;j<=24;j+=3){const q=at(a+(b-a)*k/530+j/1000,y-0.4+0.8*k/530,0.5);if(q.part!=='Arachnoid mater')continue;n++;if(q.rgb[0]<150)dark++}
    assert(n>1500&&dark/n>0.05&&dark/n<0.35,'cells of the arachnoid in plane '+pl+' at '+x1+', '+y+': '+dark+' of '+n)}
}
// The pia: flat cells on the outside of every level of the cord and down both sides of the ventral fissure, which opens to the fluid. The share of dark
// samples in the outer 12 um, and that nothing but pia lies between the white matter and the fluid.
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [pl,x0,x1,y] of [[1,9.8,10.9,158],[1,22.1,21,158],[1,22.7,23.6,300],[1,32.8,32,300],[1,47.8,48.6,560],[1,46.2,45.6,620],[0,8.6,7.6,168],[0,-8.6,-7.6,168],
    [0,0,0.1,192],[0,0,-0.1,192],[2,51.9,52.5,51],[2,65.1,64.5,51],[2,58.5,58.75,53.5],[2,58.5,58.25,53.5]]){
    E.setPlane(pl);let n=0,dark=0;const st=x1>x0?1:-1;
    for(let k=0;k<400;k++){const v=y+k/1000;let i=0;const N=Math.abs(x1-x0)*1000;
      const pia=j=>at(x0+st*j/1000,v,0.5).part==='Pia mater';
      while(i<N&&!pia(i))i+=8;while(i>0&&pia(i-1))i--;
      assert(i<N,'pia missing in plane '+pl+' at '+x0+', '+v);
      for(let j=0;j<12;j+=2){const q=at(x0+st*(i+j)/1000,v,0.5);if(q.part!=='Pia mater')continue;n++;if(q.rgb[0]<150)dark++}}
    assert(dark/n>0.015&&dark/n<0.4,'cells of the pia in plane '+pl+' at '+x0+', '+y+': '+dark+' of '+n)}
  E.setPlane(0);
  for(const px of [0.5,1,4,16]){
    for(let y=187.5;y<193;y+=0.01)assert.equal(at(0,y,px).part,'Anterior median fissure');
    for(let y=193;y<193.6;y+=0.004)assert.match(space(at(0,y,px)).part,/Anterior median fissure|Subarachnoid space/)}
  // (the half width of the fissure, then its pia: no neuron is cut at the deep face)
  for(let y=187.6;y<193;y+=0.002)for(const s of [1,-1]){const t=Math.min(1,Math.max(0,(y-188.5)/4.5));
    assert.notEqual(at(s*(0.0265+0.035*t*t*(3-2*t)),y,1).part,'Neuron','neuron cut by the pia of the fissure at '+y)}
  // The cerebral peduncle is continuous with the white matter above it. No pia crosses the fibres.
  E.setPlane(1);for(let y=84;y<=98;y+=1)for(let x=5.5;x<7.6;x+=0.01)assert.notEqual(at(x,y,4).part,'Pia mater')
}
console.log('Cord levels, commissures, both cervical roots, conus, cauda equina, pia and the spinal arachnoid in three planes passed in both anatomies.');
