// Trace a folial wall from the fissure into its white core. Coordinates in µm.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine();
const hit=(x,y,p=0.5)=>E.identify(x,y,p);
function wall(x,y,dx,dy){
  const seq=[];
  for(let i=-370;i<=420;i+=0.5){
    const n=hit(x+i*dx,y+i*dy).part;
    if(seq.at(-1)!==n)seq.push(n)
  }
  assert.deepEqual(seq,['Fissure','Pia mater','Molecular layer','Purkinje cell','Granular layer','White matter']);
  for(const p of [0.25,0.5,1,2])assert.equal(hit(x,y,p).part,'Purkinje cell');
  for(const p of [2,8,16,64]){
    assert.equal(hit(x-100*dx,y-100*dy,p).part,'Molecular layer');
    assert.equal(hit(x+100*dx,y+100*dy,p).part,'Granular layer')
  }
}
// Follow a semicircle around the closed end of a principal fissure.
// The inner arc must still lie in fluid, the outer one in the molecular layer.
function fundus(x,y,dx,dy){
  for(let j=-3;j<=3;j++){
    const a=j*Math.PI/8,u=dx*Math.cos(a)-dy*Math.sin(a),v=dy*Math.cos(a)+dx*Math.sin(a);
    assert.equal(hit(x+150*u,y+150*v,4).part,'Fissure');
    assert.equal(hit(x+270*u,y+270*v,4).part,'Molecular layer')
  }
  // At high power follow the edge of the pia in 10 µm steps. A straight
  // segment ending in a corner gives a sudden jump in the local slope.
  const edge=[];
  for(let i=-90;i<=90;i+=10){
    let a=80,b=250;
    for(let j=0;j<12;j++){
      const r=(a+b)/2;
      if(hit(x+dx*r-dy*i,y+dy*r+dx*i,1).part==='Fissure')a=r;else b=r
    }
    assert.equal(hit(x+dx*(b+4)-dy*i,y+dy*(b+4)+dx*i,1).part,'Pia mater');
    if(edge.length>=2)assert(Math.abs(b-2*edge.at(-1)+edge.at(-2))<1.5,'corner in fissure lining');
    edge.push(b)
  }
}
// The sagittal vermis lies beneath the tentorium. Down from the occipital lobe there is
// fluid on both sides of the dura, in front of its free edge as well.
function beneathTentorium(){
  for(let x=35250;x<=68000;x+=250){
    const seq=[],at=[];
    for(let y=105000;y<121000;y+=4){
      let {organ:o,part:n}=hit(x,y,4);
      if(/Subarachnoid|Fissure/.test(n)||o==='Meninges')o='fluid';else if(n==='Pia mater')o+=' pia';
      if(o==='Straight sinus')o='Tentorium cerebelli';
      if(seq.at(-1)!==o){seq.push(o);at.push(y)}
      if(o==='Cerebellum')break
    }
    const i=seq.indexOf('Tentorium cerebelli');
    assert(i>0,'no tentorium above the vermis at '+x);
    // (Over the mouth of a fissure the walk ends in its fluid.)
    // Above, the cortex has its pia, and stands clear of the dura.
    if(x>=38000){
      assert.deepEqual(seq.slice(i-3,i),['Cerebrum','Cerebrum pia','fluid'],'over the tentorium at '+x);
      assert(at[i]-at[i-1]>600,'occipital lobe against the tentorium at '+x)}
    const below=seq.slice(i-1),order=['fluid','Tentorium cerebelli','fluid','Cerebellum pia','Cerebellum'];
    assert.deepEqual(below,order.slice(0,Math.max(3,below.length)),'below the occipital lobe at '+x);
    if(below.length>3)assert(at[i+2]-at[i+1]>700,'vermis against the tentorium at '+x)
  }
  // Round the crown of the first lobule the pia is whole and the Purkinje row unbroken.
  let last=0;
  for(let a=185;a<=325;a+=0.25){
    const u=Math.cos(a*Math.PI/180),v=Math.sin(a*Math.PI/180),part=(r,p)=>hit(36300+r*u,113700+r*v,p).part;
    let i=500,o=3000;
    while(o-i>0.5){const r=(i+o)/2;if(/Subarachnoid|Fissure/.test(part(r,4)))o=r;else i=r}
    assert.equal(part(i-6,1),'Pia mater');
    for(let r=i-450;r<i-230;r+=6)if(part(r,1)==='Purkinje cell'){
      if(last)assert(Math.hypot(r*u-last[0],r*v-last[1])<230,'gap in the Purkinje row at '+a);
      last=[r*u,r*v];break
    }
  }
  assert(last,'no Purkinje cells round the crown')
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const s of [-1,1]){
    fundus(s*21000,120600,0,1);
    wall(s*44126.5,123409.5,0,1);
    // The external pial coat must not cut through the peduncle.
    for(let x=15400;x<16200;x+=4)assert.notEqual(hit(s*x,126000,4).part,'Pia mater');
    assert.equal(hit(s*14895,115000,4).part,'Pia mater');
    // Opposite sides of the dentate ribbon and the white matter of
    // the hilum, open medially towards the peduncular core.
    for(const p of [0.5,4,16,64,128]){
      for(const [x,y] of [[23600,123800],[26600,129100],[30000,126300]])
        assert.equal(hit(s*x,y,p).organ,'Dentate nucleus');
      for(let x=16500;x<=29200;x+=100)assert.equal(hit(s*x,126000,p).part,'White matter')
    }
  }
  assert.equal(hit(35846.5,120244).part,'Purkinje cell');
  E.setPlane(1);fundus(56500,133400,-1,0);wall(57985,127896.9,-1,0);beneathTentorium()
}
console.log('Cerebellar layer order, Purkinje profiles, bilateral dentate nuclei and the vermis and occipital lobe on either side of the tentorium passed in both anatomies.');
