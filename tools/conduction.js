// On the built slide trace the two nodes independently. The AV bundle
// continues through the fibrous body, never through an overlying lumen.
const assert=require('node:assert/strict'),{engine,stops}=require('./lib'),E=engine();
const SA='Sinoatrial node',AV='Atrioventricular node',His='Bundle of His',artery='Sinus node artery';
const tour=stops(),at=(x,y,p)=>E.identify(x*1000,y*1000,p);
function follow(points,px){
  const seen=[];
  for(let i=1;i<points.length;i++){
    const [x,y]=points[i-1],[a,b]=points[i];
    for(let j=0;j<=240;j++){
      const q=at(x+(a-x)*j/240,y+(b-y)*j/240,px);
      if(q.organ!==seen.at(-1))seen.push(q.organ)
    }
  }
  return seen
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [0.5,1,4,16,64]){
    for(const t of [SA,AV]){
      const s=tour.find(q=>q.t===t);
      assert.equal(at(s.x,s.y,px).organ,t)
    }
    assert.deepEqual(follow([[-28.22,411.63],[-29.42,412.76],[-30.52,414.12],[-32.21,416.25],
      [-33.58,418.7],[-34.48,421.44],[-34.84,423.44]],px),[SA,artery,SA]);
    assert.deepEqual(follow([[-10.56,433.19],[-11.15,434.9],[-12.13,436.69],[-12.87,438.15],
      [-12.66,439.34],[-12.46,440.19],[-12.56,441.42],[-12.72,442.63],[-12.83,443.65]],px),[AV,His,'Heart']);
    assert.deepEqual(follow([[-15,436.69],[-8,436.69]],px),['Right atrium','Heart',AV,'Heart','Pulmonary trunk']);
    assert.deepEqual(follow([[-13.27,441.42],[-11.33,441.42]],px),['Heart',His,'Heart','Pulmonary trunk']);
    assert.equal(at(-12.83,443.65,px).part,'Central fibrous body');
    assert.equal(at(-12.9,445.35,px).organ,'Tricuspid valve')
  }
  for(const [x,y,want] of [[-32.21,416.25,'Nodal myocyte'],[-12.13,436.69,'Nodal myocyte'],
    [-12.46,440.35,'His bundle myocyte'],[70,480,'Intercalated disc']]){
    const labels=new Set(),mean=[];
    for(const px of [0.5,2,4,8,16,64]){
      const sum=[0,0,0];
      for(let i=0;i<64;i++)for(let j=0;j<64;j++){
        const q=E.identify(x*1000+(i-32)*6.23,y*1000+(j-32)*6.27,px);
        if(px===0.5)labels.add(q.part);
        for(let k=0;k<3;k++)sum[k]+=q.rgb[k]/4096
      }
      if(mean.length)assert.ok(sum.every((v,k)=>Math.abs(v-mean[0][k])<10),want+' colour at '+px);
      mean.push(sum)
    }
    assert.ok(labels.has(want),want);
    if(x===70)for(const title of ['Cardiomyocyte nucleus','Myocardial capillary'])assert.ok(labels.has(title),title);
    else assert.ok(labels.has('Fibroblast nucleus'))
  }
}
console.log('Sinus node and artery, AV node to His bundle, myocardial detail and zoom colour passed in both anatomies.');
