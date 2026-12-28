// Deep nuclei and ventricular continuity, in mm.
const assert=require('node:assert/strict'),{engine,space}=require('./lib'),E=engine();
// From the velum interpositum past the pineal gland to the gap between the tectum and vermis.
function cistern(){
  const at=(x,y,p=4)=>space(E.identify(1000*x,1000*y,p)),SAS='Subarachnoid space',front=new Set(),behind=new Set();
  const roof=[[-5,73.87],[-2,72.2],[3,70.65],[9,70.4],[12,70.85],[15,72.1]],
    way=[[16,73.5],[19,79],[21.6,82.15],[22.5,83.3],[24.5,83.8],[27.5,85.7],[27,91],
      [29.7,96],[29.7,98],[31,100],[31,103],[29.3,106],[29.7,109],[31.5,112],[32.8,114]];
  // Follow the fluid to its boundaries. The vein has its own wall.
  const edge=(x,y,dx,dy)=>{
    assert.equal(at(x,y).part,SAS,'no fluid at '+x+', '+y);
    // An 8 µm step is shorter than the pia. Behind the cistern a row can
    // run into a sulcus or between the folds of the vermis.
    let n=0;
    while(/^(Subarachnoid space|Fissure)$/.test(at(x,y).part)){
      x+=0.008*dx;y+=0.008*dy;
      if(++n>3000){assert(dx>0,'no end to the cistern at '+x.toFixed(2)+', '+y.toFixed(2)+' going '+[dx,dy]);return ''}
    }
    const q=at(x,y,1),r=at(x+0.002*dx,y+0.002*dy,1),
      ok=p=>/^(Pia mater|Capsule|Loose connective tissue|Dura mater)$/.test(p.part)||p.organ==='Great cerebral vein'&&p.part==='Adventitia';
    assert(ok(q)||ok(r),'bare '+q.organ+', '+q.part+' at '+x.toFixed(3)+', '+y.toFixed(3));return ok(q)?q.organ:r.organ};
  const path=[...roof,...way];
  for(let i=1;i<path.length;i++)for(let k=0;k<=200;k++){
    const [a,b]=path[i-1],[c,d]=path[i],x=a+(c-a)*k/200,y=b+(d-b)*k/200;
    assert.equal(at(x,y).part,SAS,'cistern closed at '+x+', '+y);
    if(x<=15&&k%5===0){
      assert.equal(edge(x,y,0,-1),'Fornix');
      assert.equal(edge(x,y,0,1),'Tela choroidea')
    }
  }
  const mid=y=>{let i=way.findIndex(p=>p[1]>y);const [a,b]=way[i-1],[c,d]=way[i];return a+(c-a)*(y-b)/(d-b)};
  for(let y=way[0][1];y<114;y+=0.09){front.add(edge(mid(y),y,-1,0));behind.add(edge(mid(y),y,1,0))}
  // The vein passes under the splenium. Fluid should separate them throughout.
  for(let x=17;x<32;x+=0.07){front.add(edge(x,79.65,0,-1));if(x>23)assert.equal(edge(x,79.65,0,1),'Great cerebral vein')}
  for(const n of ['Corpus callosum','Fornix','Tela choroidea','Habenular commissure','Pineal gland','Posterior commissure','Brainstem','Superior medullary velum'])
    assert(front.has(n),n+' does not border the cistern');
  for(const n of ['Cerebrum','Great cerebral vein','Cerebellum'])assert(behind.has(n),n+' does not border the cistern');
  // The vermis reaches up behind the colliculi, with only a few millimetres of fluid between.
  for(let y=94.5;y<=107;y+=0.5){
    let x=mid(y),a=x,b=x;while(at(a,y).part===SAS)a-=0.02;while(at(b,y).part===SAS)b+=0.02;
    assert(b-a>2&&b-a<6.5,'cistern '+(b-a).toFixed(1)+' mm deep at y '+y)}
}
for(const sex of [0,1]){
  E.setSex(sex);
  const at=(x,y,p=4)=>E.identify(1000*x,1000*y,p);
  function trace(x,y,X,Y){
    const n=Math.ceil(Math.hypot(X-x,Y-y)/0.004),seq=[];
    for(let i=0;i<=n;i++){
      const q=at(x+(X-x)*i/n,y+(Y-y)*i/n);
      const label=q.part==='Ependyma'?q.part:q.organ;
      if(seq.at(-1)!==label)seq.push(label)
    }
    return seq
  }
  function continuous(name,way){
    for(let i=1;i<way.length;i++)
      assert.deepEqual(trace(...way[i-1],...way[i]),[name],name+' from '+way[i-1]+' to '+way[i])
  }
  E.setPlane(0);
  for(const s of [-1,1]){
    assert.deepEqual(trace(0,75,3*s,75),['Third ventricle','Ependyma','Thalamus']);
    assert.deepEqual(trace(15*s,61.8,15*s,64),['Lateral ventricle','Ependyma','Caudate nucleus']);
    assert.deepEqual(trace(24*s,80,34*s,80),['Globus pallidus','Putamen']);
    assert.equal(at(22.5*s,72.5).organ,'Internal capsule')
  }
  E.setPlane(1);
  // Follow the column into the body and across the former notch to the forniceal commissure.
  continuous('Fornix',[[-10,84],[-10,76],[-6,71],[0,68.7],[10,68],[18.2,68.8],[20,72],[22.5,76]]);
  assert.equal(at(18.2,68.8,16).part,'Forniceal commissure');
  assert.equal(at(25.8,71).organ,'Corpus callosum');
  // The septum tapers away where the fornix meets the callosum.
  // No cerebral cortex or generic white matter belongs in that angle.
  for(let x=10;x<16;x+=0.1){
    const layers=trace(x,63,x,68);
    if(layers[1]==='Septum pellucidum')layers.splice(1,1);
    assert.deepEqual(layers,['Corpus callosum','Fornix'],'over the fornix at '+x)
  }
  for(let x=16;x<=22;x+=0.25)
    assert.deepEqual(trace(x,63,x,78),['Corpus callosum','Fornix','Quadrigeminal cistern'],'below splenium at '+x);
  for(let x=-7.5;x<=-5;x+=0.05)
    assert(!trace(x,73,x,77).includes('Cerebrum'),'white matter wedge at the anterior end of the tela at '+x);
  // The paired columns leave this plane behind the anterior commissure.
  // No detached strip of fornix should reappear against the ventricular floor.
  assert.deepEqual(trace(-8,94,-2,96),['Third ventricle','Ependyma','Hypothalamus']);
  continuous('Hypothalamus',[[-4.6,94.7],[-2,97],[0,98]]);
  assert.deepEqual(trace(5,60,5,74),['Corpus callosum','Septum pellucidum','Fornix','Velum interpositum','Tela choroidea','Choroid plexus','Third ventricle']);
  assert.deepEqual(trace(4,74,4,86),['Third ventricle','Ependyma','Thalamus','Ependyma','Third ventricle']);
  assert.equal(at(4,80,16).part,'Interthalamic adhesion');
  // Measure the body from the plexus to the floor, away from the deep infundibular recess.
  let roof=80,floor=80;
  const inside=y=>['Thalamus','Third ventricle'].includes(at(4,y).organ);
  while(roof>55&&inside(roof))roof-=0.02;
  while(floor<100&&inside(floor))floor+=0.02;
  assert.equal(at(4,roof).organ,'Choroid plexus');
  assert.equal(at(4,floor).organ,'Hypothalamus');
  assert(floor-roof>17&&floor-roof<23,'third ventricular height '+(floor-roof).toFixed(1)+' mm');
  // Clear channels from the recesses to the body and from there into the aqueduct.
  continuous('Third ventricle',[[-11,99],[-10.5,96],[-10.5,94],[3,87],[15,89]]);
  continuous('Third ventricle',[[-15.7,97],[-10.5,94]]);
  continuous('Third ventricle',[[18,85.8],[15,86],[15,89]]);
  continuous('Third ventricle',[[18.5,82.1],[14,82],[15,86]]);
  // The pineal recess lies between the commissures. Its blind end meets
  // the gland through the stalk, with a capsule only on the free surface.
  assert.deepEqual(trace(17,83.5,17,88),['Habenular commissure','Ependyma','Third ventricle','Ependyma','Posterior commissure']);
  assert.deepEqual(trace(18,85.7,21,85.7),['Third ventricle','Ependyma','Pineal stalk','Pineal gland']);
  for(const p of [0.5,4,16]){
    assert.equal(at(19.3,85.7,p).part,'Glial tissue');
    for(let y=84;y<=87;y+=0.1)for(let x=19;x<21;x+=0.004)
      assert.notEqual(at(x,y,p).part,'Capsule','capsule crossing the stalk at '+x+', '+y);
    for(const s of [-1,1]){
      let y=86+2.5*s;
      while(Math.abs(y-86)>1&&space(at(22.5,y,p)).part==='Subarachnoid space')y-=0.004*s;
      assert.equal(at(22.5,y,p).part,'Capsule')
    }
  }
  continuous('Third ventricle',[[-7.7,79],[-4,76],[3,74.6],[13,75.5],[14,82]]);
  assert.deepEqual(trace(15,89,18,90.45),['Third ventricle','Cerebral aqueduct']);
  continuous('Cerebral aqueduct',[[18,90.45],[19,91.5],[21.4,94.5],[24.3,99.7]]);
  assert.deepEqual(trace(20,98,26,98),['Midbrain','Ependyma','Cerebral aqueduct','Ependyma','Midbrain']);
  assert.deepEqual(trace(24.3,99.7,26,106),['Cerebral aqueduct','Fourth ventricle']);
  // Walk in from the lower roof. The base of the plexus must touch the
  // ependyma all the way along its attachment, even as the velum curves.
  for(let y=124;y<=129;y+=0.1){
    let x=29.5+0.82*(127-y);
    assert.equal(at(x,y).organ,'Inferior medullary velum');
    while(x>25&&at(x,y).organ==='Inferior medullary velum')x-=0.004;
    assert.equal(at(x,y).part,'Ependyma');
    while(x>25&&at(x,y).part==='Ependyma')x-=0.004;
    const p=at(x,y,1);
    assert.equal(p.organ,'Choroid plexus','detached plexus at '+x+', '+y);
    assert.match(p.part,/^(Fibrovascular core|Capillary)$/);
    assert.equal(at(x,y,64).part,'Choroid plexus')
  }
  for(const [x,y,organ] of [[0,97,'Hypothalamus'],[0.5,100.6,'Mammillary body'],[-17.85,101.65,'Optic chiasm'],
    [-11,76,'Fornix'],[22.5,86,'Pineal gland']])assert.equal(at(x,y).organ,organ);
  cistern()
}
console.log('Deep nuclei, fornix, ependyma, third ventricle, open aqueduct and quadrigeminal cistern passed in both anatomies.');
