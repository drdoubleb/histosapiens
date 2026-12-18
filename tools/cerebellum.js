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
  E.setPlane(1);fundus(56500,133400,-1,0);wall(57985,127896.9,-1,0)
}
console.log('Cerebellar layer order, Purkinje profiles and bilateral dentate nuclei passed in both anatomies.');
