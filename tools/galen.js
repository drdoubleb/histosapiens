// Great cerebral vein and straight sinus in the sagittal section, in µm.
const assert=require('node:assert/strict'),{engine,blood,space}=require('./lib'),E=engine(undefined,1);
const at=(x,y,p=1)=>E.identify(x,y,p),vein='Great cerebral vein',sinus='Straight sinus';
const way=[[23600,81700],[27000,81900],[31000,82600],[33700,84200],[35600,86400],
  [44000,93100],[54000,100800],[64000,108600],[76500,118600]];
function edge(x,y,s){
  let a=0,b=4000;
  for(let j=0;j<14;j++){
    const d=(a+b)/2;
    if(blood.has(at(x,y+s*d).part))a=d;else b=d
  }
  assert.equal(at(x,y+s*(b+1)).part,'Endothelium');
  return y+s*b
}
for(const sex of [0,1]){
  E.setSex(sex);
  // From the splenium to the pineal gland the vein lies free in CSF.
  const layers=[];
  for(let y=76000;y<=86000;y+=20){
    const q=space(at(24500,y,8)),n=q.part==='Subarachnoid space'?'CSF':q.organ;
    if(layers.at(-1)!==n)layers.push(n)
  }
  assert.deepEqual(layers,['Corpus callosum','Fornix','CSF',vein,'CSF','Pineal gland']);
  // Follow the blood all the way to the confluence.
  for(let i=1;i<way.length;i++){
    const [a,b]=way[i-1],[c,d]=way[i];
    for(let x=a;x<=c;x+=5){
      const q=at(x,b+(d-b)*(x-a)/(c-a),16);
      assert.equal(q.part,'Blood','lumen blocked at '+x);
      assert.equal(q.organ,x<35600?vein:sinus)
    }
  }
  for(const s of [-1,1]){
    // The slope of each endothelial surface changes gradually through the mouth.
    const h=[];
    for(let x=33600;x<=37600;x+=100){
      const y=edge(x,86400+(x-35600),s);
      if(h.length>=2)assert(Math.abs(y-2*h.at(-1)+h.at(-2))<15,'step in lumen at '+x);
      h.push(y)
    }
    // A thin venous wall gives way to the dura of the tentorium.
    for(const [x,y,w,wall] of [[27000,81900,90,['Tunica intima','Tunica media','Adventitia']],[44000,93100,650,['Dura mater']]]){
      const z=edge(x,y,s),seq=[];
      for(let d=1;d<=w;d+=0.5){
        const q=space(at(x,z+s*d,0.5));
        if(q.part==='Dura mater')assert.equal(q.organ,'Tentorium cerebelli');
        if(seq.at(-1)!==q.part)seq.push(q.part)
      }
      assert.deepEqual(seq,['Endothelium',...wall,'Subarachnoid space'])
    }
  }
  // Both venous and arterial blood change in the leukemias. The slide
  // shows rouleaux in the low-flow venous compartments only.
  for(const [x,y] of [[27000,81900],[44000,93100],[-380,117500]]){
    const sample=()=>{
      const parts=[];
      for(let i=-120;i<=120;i+=5)for(let j=-120;j<=120;j+=5)
        parts.push(at(x+i,y+j,0.5).part);
      return parts
    };
    const normal=sample();
    const venous=at(x,y).organ!=='Basilar artery';
    E.setPathology('myeloma');
    assert.equal(sample().includes('Myeloma · rouleaux'),venous,'rouleaux at '+x+', '+y);
    for(const [id,label] of [['aml','Circulating myeloblast'],['cml','CML · myelocyte']]){
      E.setPathology(id);
      assert(sample().includes(label),label+' missing at '+x+', '+y)
    }
    E.setPathology('');
    assert.deepEqual(sample(),normal)
  }
}
console.log('Great cerebral vein, open junction and straight sinus passed in both anatomies.');
