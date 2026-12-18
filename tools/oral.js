// Trace the two faces of the anterior mouth and both circumvallate ducts.
// Positions and pixel sizes here are in micrometres.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine(undefined,1),hit=(x,y,p=1)=>E.identify(x,y,p);
function surface(x,a,b){
  let lo=a,hi=b;
  while(Math.abs(hi-lo)>0.25){
    const mid=(lo+hi)/2;
    if(hit(x,mid).part==='Lumen')lo=mid;else hi=mid
  }
  return hi
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(let x=-85300;x<=-83500;x+=30){
    const y=surface(x,166000,162000),z=surface(x,167000,173000);
    assert.equal(hit(x,y-4).part,'Keratin layer',String(x));
    assert.equal(hit(x,y-60).part,'Stratified squamous epithelium',String(x));
    assert.equal(hit(x,z+35).part,'Stratified squamous epithelium',String(x))
  }
  // The hard palate is keratinised. The soft palate and floor are not.
  for(const x of [-82000,-75500,-64000,-49500,-41000]){
    const y=surface(x,164000,154000);
    assert.equal(hit(x,y-5).part,x< -45000?'Keratin layer':'Stratified squamous epithelium');
    if(x< -45000)for(let j=149000;j<y;j+=10)assert.notEqual(hit(x,j).organ,'Skeletal muscle')
  }
  for(const [x,y,u,v] of [[-40488,168668,-41276,169601],[-38829,169487,-39113,170822]]){
    // Walk through the lumen from the trench into the underlying serous
    // lobule. Follow its own bend, independently of the gland generator.
    const duct="Duct of von Ebner's gland";
    let prev=x;
    for(let j=y+5;j<v-6;j+=3){
      let sum=0,n=0;
      for(let i=prev-12;i<=prev+12;i++){
        const r=hit(i,j);
        if(r.part===duct&&r.rgb[1]>220){sum+=i;n++}
      }
      assert(n>=2,'interrupted duct at '+[prev,j]);
      prev=Math.round(sum/n)
    }
    assert(Math.abs(prev-u)<12);
    assert.equal(hit(u,v+1).part,'Gland lumen')
  }
  for(const p of [0.5,1,4,8]){
    assert.equal(hit(-40291.6,168437.9,p).part,'Taste pore');
    assert.equal(hit(-40733.5,168938.4,p).part,"Duct of von Ebner's gland")
  }
}
console.log('Hard and soft palate, both sides of the anterior mouth and both circumvallate ducts passed in both anatomies.');
