// Deep nuclei and ventricular continuity, in mm.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
// The quadrigeminal cistern, sagittal: open from the splenium to the notch of the tentorium, and wherever its fluid ends there is a surface.
function cistern(){
  const at=(x,y,p=4)=>E.identify(1000*x,1000*y,p),SAS='Subarachnoid space',front=new Set(),behind=new Set();
  const way=[[22,59.5],[27,64],[30,70],[30,77],[29,83],[32,88],[32,97],[32,103],[34,108],[33.1,111.4]];
  for(let i=1;i<way.length;i++)for(let k=0;k<=200;k++){
    const [a,b]=way[i-1],[c,d]=way[i],x=a+(c-a)*k/200,y=b+(d-b)*k/200;
    assert.equal(at(x,y).part,SAS,'cistern closed at '+x+', '+y)}
  // From the middle outwards along each row, both ways, and up and down from the wide part above the pineal gland.
  const edge=(x,y,dx,dy)=>{
    let n=0;while(at(x,y).part===SAS){x+=0.004*dx;y+=0.004*dy;if(++n>3000){assert(dx>0,'no end to the cistern at '+x.toFixed(2)+', '+y.toFixed(2)+' going '+[dx,dy]);return ''}}   // (behind, a row can run into a sulcus)
    const q=at(x,y,1),r=at(x+0.002*dx,y+0.002*dy,1),ok=p=>/^(Pia mater|Capsule|Loose connective tissue|Dura mater)$/.test(p.part);
    assert(ok(q)||ok(r),'bare '+q.organ+', '+q.part+' at '+x.toFixed(3)+', '+y.toFixed(3));return ok(q)?q.organ:r.organ};
  const mid=y=>{let i=way.findIndex(p=>p[1]>y);const [a,b]=way[i-1],[c,d]=way[i];return a+(c-a)*(y-b)/(d-b)};
  for(let y=61;y<108.5;y+=0.09){front.add(edge(mid(y),y,-1,0));behind.add(edge(mid(y),y,1,0))}
  for(let x=19;x<33;x+=0.07){const y=Math.min(66,64+(x-20)/3);front.add(edge(x,y,0,-1));if(x>21&&x<27)front.add(edge(x,y,0,1))}
  for(const n of ['Corpus callosum','Fornix','Tela choroidea','Habenular commissure','Pineal gland','Posterior commissure','Brainstem','Superior medullary velum'])
    assert(front.has(n),n+' does not border the cistern');
  assert(behind.has('Cerebrum'));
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
