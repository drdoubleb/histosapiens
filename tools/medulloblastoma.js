// The classic tumor replaces the vermis and narrows the fourth ventricle.
// Check the tissue on both sides of the case stops, in µm.
const assert=require('node:assert/strict'),{engine,space}=require('./lib'),E=engine(undefined,1);
const stops=E.pathologies.find(c=>c.id==='med').stops;
const extension=stops.find(s=>s.id==='fourth-ventricular-extension'),margin=stops.find(s=>s.id==='cerebellar-margin');
const at=(x,y,p=16)=>E.identify(x,y,p),tumor=q=>q.part.startsWith('Medulloblastoma · ');

// A positive label alone would still pass if the mass cut across the
// brainstem, the tentorium or the skull. Check the underlying section.
function extent(){
  const roof=['Superior medullary velum','Inferior medullary velum','Choroid plexus'];
  const sites=[];
  E.setPathology('med');
  for(let y=85000;y<155000;y+=500)for(let x=5000;x<75000;x+=500)
    if(tumor(at(x,y)))sites.push([x,y]);
  E.setPathology('');
  let vermis=0;
  for(const [x,y] of sites){
    const {organ}=at(x,y);
    if(organ==='Cerebellum')vermis++;
    else assert(organ==='Fourth ventricle'||organ==='Meninges'||roof.includes(organ),'mass over '+organ+' at '+x+', '+y)
  }
  assert(vermis>sites.length/2,'mass no longer centered in the vermis')
}

// Find the first run of fluid from the floor towards the roof. The
// choroid plexus can split a row into more than one run near the roof.
function lumen(y){
  let a=12000;
  while(a<40000&&at(a,y).part!=='Fourth ventricle')a+=100;
  let b=a;
  while(b<40000&&at(b,y).part==='Fourth ventricle')b+=100;
  return [a,b]
}
function channel(){
  let narrowed=0;
  for(let y=90000;y<=150000;y+=100){
    E.setPathology('');
    const [a,b]=lumen(y);
    if(a===b)continue;
    E.setPathology('med');
    const [u,v]=lumen(y);
    assert.equal(u,a,'tumor reaches the ventricular floor at y '+y);
    if(v<b){
      assert(tumor(at(v,y)),'unexpected obstruction at y '+y);
      narrowed++
    }
  }
  assert(narrowed>20,'no sustained extension into the fourth ventricle');
  const x=extension.x*1000,y=extension.y*1000;
  E.setPathology('');
  const [a,b]=lumen(y);
  assert.equal(at(x,y).part,'Fourth ventricle');
  E.setPathology('med');
  const [u,v]=lumen(y);
  assert(tumor(at(x,y))&&tumor(at(v,y)),'extension stop misses the tumor front');
  assert(v-u>0&&v-u<(b-a)/2&&x-u<extension.w/2,'narrow channel missing from the field')
}

// The mass narrows the channel in this specimen but does not seal it.
// Follow fluid from the extension field out through the median aperture
// and down behind the medulla, including the view after closing the case.
function outlet(){
  const way=[[26600,121550],[25400,126000],[24000,130000],[23400,131500],
    [26500,131500],[25500,136000],[26000,151000],[43000,152000]];
  for(const id of ['med','']){
    E.setPathology(id);
    const seq=[];
    for(let i=1;i<way.length;i++){
      const [x,y]=way[i-1],[u,v]=way[i],n=Math.ceil(Math.hypot(u-x,v-y)/5);
      for(let j=0;j<=n;j++){
        const p=space(at(x+(u-x)*j/n,y+(v-y)*j/n,4));
        if(p.organ==='Meninges')assert.equal(p.part,'Subarachnoid space');
        if(seq.at(-1)!==p.organ)seq.push(p.organ)
      }
    }
    assert.deepEqual(seq,['Fourth ventricle','Foramen of Magendie','Meninges'])
  }
}

function fold(){
  const x=margin.x*1000,y=margin.y*1000;
  E.setPathology('med');
  assert.equal(at(x,y).part,'Medulloblastoma · cerebellar margin');
  assert(tumor(at(x-margin.w/3,y)));
  // A strip of surviving granule cells should be in the same field on
  // the right, with their native stain intact when the case is closed.
  let run=0;
  for(let u=x;u<x+margin.w/2;u+=5){
    const q=at(u,y,1);
    run=q.part==='Granular layer'?run+5:0;
    if(run>=80){
      E.setPathology('');
      assert.deepEqual(at(u,y,1),q);
      assert.equal(at(x,y).organ,'Cerebellum');
      return
    }
  }
  assert.fail('no surviving granular layer beside the tumor')
}

for(const sex of [0,1]){
  E.setSex(sex);
  extent();
  channel();
  outlet();
  fold();
  const sample=()=>stops.map(s=>at(s.x*1000,s.y*1000,0.5));
  E.setPathology('');
  const normal=sample();
  E.setPathology('med');
  const mass=sample();
  assert.deepEqual(mass.map(p=>p.part),['small blue cells','small blue cells','cerebellar margin',
    'small blue cells','Homer Wright rosette','mitotic figure','apoptosis'].map(t=>'Medulloblastoma · '+t));
  // The hemispheric tumors are coronal and the amebic infection is
  // anterior. Neither should leave a lesion in the sagittal vermis.
  for(const id of ['dnmb','hemangioblastoma','lhermitte','naegleria','']){
    E.setPathology(id);
    assert.deepEqual(sample(),normal,id+' at the vermis')
  }
  E.setPathology('med');
  assert.deepEqual(sample(),mass)
}
console.log('Medulloblastoma in both anatomies: all seven findings, open channel to Magendie, surviving granular layer and case switches passed.');
