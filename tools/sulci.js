// Check the mapped folds against the built renderer. Positions are in mm.
const assert=require('node:assert/strict'),{engine,space}=require('./lib');
const E=engine(),[organs]=require('../src/viewer/landmarks.json');
const csf='Subarachnoid space',at=(x,y,p=16)=>space(E.identify(1000*x,1000*y,p));
const layers=['I','II','III','IV','V','VI'].map(n=>'Layer '+n);
for(const sex of [0,1])for(const plane of [0,1]){
  E.setPlane(plane);E.setSex(sex);
  for(const [name,region,x,y,,pl] of organs){
    if(region!=='Cerebral cortex'||pl!==plane)continue;
    for(const px of [9,16,35,65,100,175]){
      const hit=at(x,y,px);
      assert.equal(hit.organ,'Cerebrum',name);
      if(/sulcus|fissure/i.test(name))assert.equal(hit.part,csf,name);
      else assert.match(hit.part,/^Layer /,name)
    }
  }
  // Trace opposing walls. A normal cut passes all six layers in reverse
  // order on the way in and in forward order on the way out.
  function cross(x,y,dx,dy,steps,visual=false){
    const seq=[];
    for(let i=0;i<=steps;i++){
      const p=at(x+i*dx,y+i*dy).part.split(' · ')[0];
      if(p!=='Pia mater'&&seq.at(-1)!==p)seq.push(p)
    }
    const bank=layers.slice();
    if(visual)bank.splice(4,0,'Stripe of Gennari',layers[3]);
    assert.deepEqual(seq,[...bank.slice().reverse(),csf,...bank])
  }
  if(!plane){
    for(const s of [-1,1]){
      cross(s*42.35,72,s*0.01,0,620);
      for(const [x,y] of [[45.6,67],[45.8,78.9],[43.9,81.2],[52.4,76.6],[19.2,102.9]])
        assert.equal(at(s*x,y).part,csf,'insular or medial temporal groove');
      // The callosal sulcus ends against commissural white matter.
      for(let x=0;x<=10;x+=0.5)for(let y=55.9;y<56.7;y+=0.02){
        const hit=at(s*x,y);
        assert.ok(hit.organ==='Corpus callosum'||hit.part===csf,'callosal margin')
      }
      // A lateral branch must not cut through the subiculum.
      for(let x=22;x<=32;x+=0.1)
        assert.notEqual(at(s*x,105.2).part,csf,'parahippocampal gyrus')
    }
  }else{
    // Across the crowns beside the vertex, leave a narrow layer of CSF
    // between the arachnoid and the pia. Avoid the mouths of sulci.
    for(const x of [-10,10]){
      let y=9;
      while(y<14&&at(x,y).part!==csf)y+=0.005;
      const start=y;
      while(y<16&&at(x,y).part===csf)y+=0.005;
      assert(y-start>1&&y-start<3,'fluid over the convexity at '+x);
      assert.equal(at(x,y,1).part,'Pia mater')
    }
    cross(0,35.6,0,0.01,590);
    cross(55,75.7,0,0.01,650,true);
    for(const [x,y] of [[17,38],[-8,41],[29,42],[46,74.5],[50.5,61],[40.2,80.4],[63,82]])
      assert.equal(at(x,y).part,csf,'medial sulcal branch')
  }
}
console.log('Cortical landmarks, sulcal junctions, opposing banks and visual stripe passed in both anatomies.');
