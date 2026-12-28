// At the same levels as the viewer links. Coordinates in mm, dorsal side up.
const assert=require('node:assert/strict'),{engine,space}=require('./lib'),E=engine();
const at=(x,y,p=16)=>space(E.identify(x*1000,y*1000,p)).part;
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(2);
  for(const p of [0.5,4,16,64]){
    for(const [cx,x,y,part] of [
      [20,1.2,19.5,'Oculomotor nucleus'],[20,4.8,23.2,'Red nucleus'],[20,9.8,21.9,'Medial lemniscus'],
      [20,7,30,'Crus cerebri'],[66,3.3,15.2,'Abducens nucleus'],[66,3.5,13.58,'Genu of the facial nerve'],
      [66,7,17.7,'Facial nucleus'],[21.5,0.68,51.4,'Medial lemniscus'],[21.5,5.4,53.4,'Hilum of the olive'],
      [21.5,1,45.8,'Hypoglossal nucleus'],[21.5,0.69,47.88,'Medial longitudinal fasciculus']]){
      for(const side of [-1,1]){
        const hit=at(cx+side*x,y,p);
        if(p>=14||!['Neuron','Nucleus','Motor neuron','Large neuron','Capillary','Nucleolus'].includes(hit))
          assert.equal(hit,part,[cx,side*x,y,p,part].join(' '))
      }
    }
    assert.equal(E.identify(21200,19500,p).projected,null);
    assert.equal(at(20,15.5,p),'Cerebral aqueduct');
    assert.equal(at(21.5,57,p),'Anterior median fissure');
  }
  for(const side of [-1,1]){
    // Traverse multiple folds along the long and short axes of the olive.
    const parts=[];
    for(let x=2.5;x<=8.9;x+=0.01){
      const p=at(21.5+side*x,52.2);
      if(parts.at(-1)!==p)parts.push(p)
    }
    assert.ok(parts.filter(p=>p==='Inferior olivary nucleus').length>=3,parts.join(', '));
  }
  // Follow VII and VIII from the pontomedullary junction past the
  // inferior cerebellar surface. Neither root should end in fluid.
  E.setPlane(0);
  for(const side of [-1,1])for(const px of [1,4,16,64]){
    for(const [y,name] of [[136.5,'Facial nerve (CN VII)'],[138.2,'Vestibulocochlear nerve (CN VIII)']]){
      let onRoot=false;
      for(let i=0;i<=450;i++){
        const x=11+i/50,q=E.identify(side*x*1000,(y+(x-10)*0.43)*1000,px);
        if(q.organ===name)onRoot=true;
        else assert(!onRoot&&['Pons','Medulla oblongata','Brainstem'].includes(q.organ),
          [side,px,name,x,q.organ].join(' '));
      }
      assert(onRoot,name)
    }
  }
  E.setPlane(1);
  // Shortest upper tectum to splenium span in the rendered section.
  // This includes structures in the cistern. The separate fluid gap
  // behind the colliculi is measured in diencephalon.js.
  const splenium=[],tectum=[];
  for(let j=0;j<=320;j++){
    const y=66+j/10;
    let last='';
    for(let i=0;i<=190;i++){
      const x=17+i/10,q=space(E.identify(1000*x,1000*y,16));
      if(x>21&&last==='Corpus callosum'&&q.organ!==last)splenium.push([x-0.05,y]);
      if(y>=88&&q.part==='Subarachnoid space'&&(last==='Midbrain'||last==='Brainstem'))tectum.push([x-0.05,y]);
      last=q.organ
    }
  }
  let span=Infinity;
  for(const [x,y] of splenium)for(const [u,v] of tectum)span=Math.min(span,Math.hypot(x-u,y-v));
  assert(span>9&&span<14,'tectum to splenium '+span.toFixed(1)+' mm');
  // Measure the vertical spans on the rendered section. The tectum
  // should have two short elevations along the oblique aqueduct.
  const bounds=new Map(['Superior colliculus','Inferior colliculus','Cerebral aqueduct','Fourth ventricle']
    .map(n=>[n,[Infinity,-Infinity]]));
  for(let y=80;y<151;y+=0.2)for(let x=15;x<37;x+=0.2){
    const range=bounds.get(at(x,y));
    if(range){range[0]=Math.min(range[0],y);range[1]=Math.max(range[1],y)}
  }
  const [sup,inf,aq,fourth]=bounds.values();
  assert(sup[0]<inf[0]&&Math.abs(sup[1]-inf[0])<1,'order of the colliculi');
  for(const [a,b] of [sup,inf])assert(b-a>4&&b-a<9,'collicular height '+(b-a));
  assert(aq[1]-aq[0]>12&&aq[1]-aq[0]<17,'aqueduct height');
  assert(fourth[1]-fourth[0]>30&&fourth[1]-fourth[0]<38,'fourth ventricle height');
  for(const [x,y,n] of [[18.2,95.6,'Oculomotor'],[23.8,121,'Abducens'],[19.5,132,'Hypoglossal']])
    assert.equal(at(x,y),n+' nucleus');
  // The sagittal slide projects paired nuclei onto the midline. Keep
  // their names on cell probes without changing the cell's own name.
  for(const [x,y,name] of [[18156,95589,'Oculomotor nucleus'],[23630,120840,'Abducens nucleus'],
      [19417,131905,'Hypoglossal nucleus'],[12376,95993,'Substantia nigra'],[22921,109510,'Locus coeruleus']]){
    const cell=E.identify(x,y,1);
    assert.equal(cell.part,/nigra|coeruleus/.test(name)?'Pigmented neuron':'Motor neuron');
    assert.equal(cell.projected,name);
    assert.equal(E.identify(x,y,32).projected,name);
    assert.equal(E.identify(16000,152000,1).projected,null);
  }
  // No blind cap at either the aqueduct or the obex.
  for(let y=104400;y<=106200;y+=4)
    assert.ok(['Cerebral aqueduct','Fourth ventricle'].includes(at(25.85,y/1000)),y+' aqueduct');
  // At Magendie the ventricular lining ends on the banks. Walk across
  // the aperture in steps smaller than the ependyma to detect a thin seal.
  for(let y=130900;y<=132900;y+=50){
    const seq=[];
    for(let x=22700;x<=27800;x+=4){
      const q=space(E.identify(x,y,4));
      if(q.organ==='Foramen of Magendie')assert.equal(q.part,'Cerebrospinal fluid');
      if(seq.at(-1)!==q.part)seq.push(q.part)
    }
    assert.deepEqual(seq,['Fourth ventricle','Cerebrospinal fluid','Subarachnoid space'],'median aperture at '+y)
  }
  for(const y of [130100,133500]){
    const parts=new Set();
    for(let x=22000;x<=28000;x+=4)parts.add(at(x/1000,y/1000));
    assert(parts.has('Ependyma'),'missing bank at '+y)
  }
  for(let y=138600;y<=155100;y+=4)
    assert.ok(['Fourth ventricle','Central canal'].includes(at(16,y/1000)),y+' obex');
  for(const pl of [0,1]){
    E.setPlane(pl);
    const x=pl?16:0,y=pl?154.9:170;
    assert.equal(at(x,y),'Central canal');
    for(const s of [-1,1])assert.equal(at(x+0.058*s,y),'Ependyma')
  }
}
console.log('Three brainstem levels, bilateral tracts and motor nuclei, olivary folds, roots of VII and VIII and ventricular junctions passed.');
