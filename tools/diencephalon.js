// Deep nuclei and ventricular continuity, in mm.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
// The quadrigeminal cistern, sagittal: open from the splenium down between the colliculi and the vermis, and wherever its fluid ends there is a surface.
function cistern(){
  const at=(x,y,p=4)=>E.identify(1000*x,1000*y,p),SAS='Subarachnoid space',front=new Set(),behind=new Set();
  const way=[[18.5,70],[23,74],[24,79],[25,83],[27,86],[27,91],[29.7,96],[29.7,98],
    [31,100],[31,103],[29.3,106],[29.7,109],[31.5,112],[32.8,114]];
  for(let i=1;i<way.length;i++)for(let k=0;k<=200;k++){
    const [a,b]=way[i-1],[c,d]=way[i],x=a+(c-a)*k/200,y=b+(d-b)*k/200;
    assert.equal(at(x,y).part,SAS,'cistern closed at '+x+', '+y)}
  // From the middle outwards along each row, both ways, and up and down from the wide part above the pineal gland.
  const edge=(x,y,dx,dy)=>{
    let n=0;while(/^(Subarachnoid space|Fissure)$/.test(at(x,y).part)){x+=0.004*dx;y+=0.004*dy;if(++n>3000){assert(dx>0,'no end to the cistern at '+x.toFixed(2)+', '+y.toFixed(2)+' going '+[dx,dy]);return ''}}   // (behind, a row can run into a sulcus or between the folds of the vermis)
    const q=at(x,y,1),r=at(x+0.002*dx,y+0.002*dy,1),ok=p=>/^(Pia mater|Capsule|Loose connective tissue|Dura mater)$/.test(p.part);
    assert(ok(q)||ok(r),'bare '+q.organ+', '+q.part+' at '+x.toFixed(3)+', '+y.toFixed(3));return ok(q)?q.organ:r.organ};
  const mid=y=>{let i=way.findIndex(p=>p[1]>y);const [a,b]=way[i-1],[c,d]=way[i];return a+(c-a)*(y-b)/(d-b)};
  for(let y=70.1;y<114;y+=0.09){front.add(edge(mid(y),y,-1,0));behind.add(edge(mid(y),y,1,0))}
  for(let x=17;x<32;x+=0.07){front.add(edge(x,74.3,0,-1));if(x>19&&x<25)front.add(edge(x,74.3,0,1))}
  for(const n of ['Corpus callosum','Fornix','Tela choroidea','Habenular commissure','Pineal gland','Posterior commissure','Brainstem','Superior medullary velum'])
    assert(front.has(n),n+' does not border the cistern');
  for(const n of ['Cerebrum','Cerebellum'])assert(behind.has(n),n+' does not border the cistern');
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
  E.setPlane(0);
  for(const s of [-1,1]){
    assert.deepEqual(trace(0,75,3*s,75),['Third ventricle','Ependyma','Thalamus']);
    assert.deepEqual(trace(15*s,61.8,15*s,64),['Lateral ventricle','Ependyma','Caudate nucleus']);
    assert.deepEqual(trace(24*s,80,34*s,80),['Globus pallidus','Putamen']);
    assert.equal(at(22.5*s,72.5).organ,'Internal capsule')
  }
  E.setPlane(1);
  // No tongue of cerebral cortex between the splenium and the fornix.
  for(let x=12;x<=17;x+=0.1)for(let y=64;y<=66;y+=0.04)
    assert.equal(at(x,y,16).part,'White matter','over the fornix at '+x+', '+y);
  assert.deepEqual(trace(5,70.5,5,74),['Tela choroidea','Choroid plexus','Third ventricle']);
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
  function channel(name,way){
    for(let i=1;i<way.length;i++)
      assert.deepEqual(trace(...way[i-1],...way[i]),[name],name+' from '+way[i-1]+' to '+way[i])
  }
  channel('Third ventricle',[[-11,99],[-10.5,96],[-10.5,94],[3,87],[15,89],[18,90.45]]);
  channel('Third ventricle',[[-15.7,97],[-10.5,94]]);
  channel('Third ventricle',[[18,85.8],[15,86],[15,89]]);
  assert.deepEqual(trace(18,90.45,19,91.5),['Third ventricle','Cerebral aqueduct']);
  channel('Cerebral aqueduct',[[19,91.5],[21.4,94.5],[24.3,99.7]]);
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
console.log('Deep nuclei, ependyma, third ventricle, open aqueduct and quadrigeminal cistern passed in both anatomies.');
