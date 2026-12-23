// Deep nuclei and ventricular continuity, in mm.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
// The quadrigeminal cistern, sagittal: open from the splenium down between the colliculi and the vermis, and wherever its fluid ends there is a surface.
function cistern(){
  const at=(x,y,p=4)=>E.identify(1000*x,1000*y,p),SAS='Subarachnoid space',front=new Set(),behind=new Set();
  const way=[[22,59.5],[26,64],[28,69],[28.7,74],[28.6,79],[30.4,83.6],[31.7,88],[31.3,93],[31.8,97],[29.9,103],[30.6,106],[32.6,110.5]];
  for(let i=1;i<way.length;i++)for(let k=0;k<=200;k++){
    const [a,b]=way[i-1],[c,d]=way[i],x=a+(c-a)*k/200,y=b+(d-b)*k/200;
    assert.equal(at(x,y).part,SAS,'cistern closed at '+x+', '+y)}
  // From the middle outwards along each row, both ways, and up and down from the wide part above the pineal gland.
  const edge=(x,y,dx,dy)=>{
    let n=0;while(/^(Subarachnoid space|Fissure)$/.test(at(x,y).part)){x+=0.004*dx;y+=0.004*dy;if(++n>3000){assert(dx>0,'no end to the cistern at '+x.toFixed(2)+', '+y.toFixed(2)+' going '+[dx,dy]);return ''}}   // (behind, a row can run into a sulcus or between the folds of the vermis)
    const q=at(x,y,1),r=at(x+0.002*dx,y+0.002*dy,1),ok=p=>/^(Pia mater|Capsule|Loose connective tissue|Dura mater)$/.test(p.part);
    assert(ok(q)||ok(r),'bare '+q.organ+', '+q.part+' at '+x.toFixed(3)+', '+y.toFixed(3));return ok(q)?q.organ:r.organ};
  const mid=y=>{let i=way.findIndex(p=>p[1]>y);const [a,b]=way[i-1],[c,d]=way[i];return a+(c-a)*(y-b)/(d-b)};
  for(let y=61;y<109.5;y+=0.09){front.add(edge(mid(y),y,-1,0));behind.add(edge(mid(y),y,1,0))}
  for(let x=19;x<33;x+=0.07){const y=Math.min(64.5,64+(x-20)/3);front.add(edge(x,y,0,-1));if(x>21&&x<27)front.add(edge(x,y,0,1))}
  for(const n of ['Corpus callosum','Fornix','Tela choroidea','Habenular commissure','Pineal gland','Posterior commissure','Brainstem','Superior medullary velum'])
    assert(front.has(n),n+' does not border the cistern');
  for(const n of ['Cerebrum','Cerebellum'])assert(behind.has(n),n+' does not border the cistern');
  // The vermis reaches up behind the colliculi, with only a few millimetres of fluid between.
  for(let y=86;y<=104;y+=0.5){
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
  assert.deepEqual(trace(6,56.98,6,61),['Tela choroidea','Choroid plexus','Third ventricle']);
  assert.deepEqual(trace(4,63,4,76),['Third ventricle','Ependyma','Thalamus','Ependyma','Third ventricle']);
  assert.equal(at(4,70,16).part,'Interthalamic adhesion');
  // Clear channels from the recesses to the body and from there into the aqueduct.
  assert.deepEqual(trace(-11,99,-9,91),['Third ventricle']);
  assert.deepEqual(trace(-9,91,-6,82),['Third ventricle']);
  assert.deepEqual(trace(-6,82,2,76),['Third ventricle']);
  assert.deepEqual(trace(2,76,18,79.95),['Third ventricle']);
  assert.deepEqual(trace(18,79.95,21,81.5),['Third ventricle','Cerebral aqueduct']);
  assert.deepEqual(trace(21,81.5,22,84.75),['Cerebral aqueduct']);
  for(const [x,y,organ] of [[0,92,'Hypothalamus'],[0.5,100.6,'Mammillary body'],[-17.85,101.65,'Optic chiasm'],
    [-12,66,'Fornix'],[24.5,76,'Pineal gland']])assert.equal(at(x,y).organ,organ);
  cistern()
}
console.log('Deep nuclei, ependyma, third ventricle, open aqueduct and quadrigeminal cistern passed in both anatomies.');
