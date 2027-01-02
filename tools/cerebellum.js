// Trace a folial wall from the fissure into its white core. Coordinates in µm.
const assert=require('node:assert/strict'),{engine,space}=require('./lib');
const E=engine();
// (the glial cells and capillaries of the white matter have names of their own)
const hit=(x,y,p=0.5)=>{const q=E.identify(x,y,p);return /^(?:Oligodendrocyte|Astrocyte|Microglial cell|Capillary)$/.test(q.part)?{...q,part:'White matter'}:q};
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
// The sagittal vermis lies beneath the tentorium. Down from the occipital lobe there is fluid on both sides of the dura.
function beneathTentorium(){
  for(let x=38000;x<=71000;x+=250){
    const seq=[],at=[],y0=79000+0.78*(x-36000);
    for(let y=y0;y<y0+20000;y+=4){
      let {organ:o,part:n}=space(hit(x,y,4));
      if(/Subarachnoid|Fissure/.test(n)||o==='Meninges')o='fluid';else if(n==='Pia mater')o+=' pia';
      if(o==='Straight sinus')o='Tentorium cerebelli';
      if(seq.at(-1)!==o){seq.push(o);at.push(y)}
      if(o==='Cerebellum')break
    }
    const i=seq.indexOf('Tentorium cerebelli');
    assert(i>0,'no tentorium above the vermis at '+x);
    // Over a fissure follow the fluid as far as the pia of one bank.
    // Above, the cortex has its pia, and stands clear of the dura.
    assert.deepEqual(seq.slice(i-2,i),['Cerebrum pia','fluid'],'over the tentorium at '+x);
    assert(at[i]-at[i-1]>600,'occipital lobe against the tentorium at '+x);
    assert.deepEqual(seq.slice(i-1,i+3),['fluid','Tentorium cerebelli','fluid','Cerebellum pia'],'below the occipital lobe at '+x);
    assert(at[i+2]-at[i+1]>700,'vermis against the tentorium at '+x)
  }
  // The straight sinus slopes down and back from beneath the splenium to the confluence.
  const S=[];
  for(let y=74000;y<122000;y+=100)for(let x=36000;x<80000;x+=100)if(hit(x,y,16).organ==='Straight sinus')S.push([x/1000,y/1000]);
  const [a,b]=S[0],[c,d]=S.at(-1),len=Math.hypot(c-a,d-b),ang=Math.atan2(d-b,c-a)*180/Math.PI;
  assert(ang>27&&ang<52,'slope of the straight sinus '+ang.toFixed(0)+' degrees');
  assert(len>40&&len<70,'length of the straight sinus '+len.toFixed(0)+' mm')
}
// In this model the highest and lowest folia are in different columns.
// Measure the full height, then the depth of the cisterna magna below
// the inferior surface. The fluid continues forward behind the medulla.
function vermis(){
  let top=Infinity,bottom=0;
  for(let x=28000;x<=73000;x+=500){
    let base=0,dura=0;
    for(let y=75000;y<=160000;y+=100){
      const q=hit(x,y,16);
      if(q.organ==='Cerebellum'&&q.part!=='Fissure'){
        top=Math.min(top,y);bottom=Math.max(bottom,y);base=y
      }
      if(base&&q.organ==='Dura mater'){dura=y;break}
    }
    if(x>=44000&&x<=54000)assert(dura-base>=5000&&dura-base<=11000,'cisterna magna at '+x)
  }
  assert(bottom-top>45000&&bottom-top<60000,'vermis height '+(bottom-top)/1000+' mm');
  for(let x=23000;x<=54000;x+=50)assert.equal(space(hit(x,152000,4)).part,'Subarachnoid space','cisterna magna at '+x)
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
  E.setPlane(1);
  fundus(42200,110200,0.537,0.844);fundus(49700,134300,-0.851,-0.525);
  wall(48770,118080,1,0);wall(43015,137720,-1,0);
  beneathTentorium();vermis()
}
console.log('Cerebellar layers, Purkinje profiles, dentate nuclei, vermis height, tentorial clearance and cisterna magna passed in both anatomies.');
