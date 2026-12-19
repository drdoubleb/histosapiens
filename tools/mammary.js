// Trace the five projections on the built slide. Use the design centrelines
// from the source, independently of which segments the tile index looks up.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib');
const {API,ev}=require('./debug');
API.setPlane(1);
const {ducts,g:{S}}=ev('plane(); npO');
const E=engine(BUILD,1,0);
assert.equal(ducts.length,5);
assert.equal(new Set(ducts.map(d=>d.ex+','+d.ey)).size,5);
for(const px of [0.5,4,16]){
  const seen=ducts.map(()=>new Set());
  for(let k=0;k<S.length;k+=9){
    const n=Math.ceil(S[k+5]/5),index=S[k+8];
    for(let i=0;i<=n;i++){
      if(S[k+4]+S[k+5]*i/n<2500)continue; // keratin plug near the surface
      const x=S[k]+(S[k+2]-S[k])*i/n,y=S[k+1]+(S[k+3]-S[k+1])*i/n;
      const q=E.identify(x,y,px);
      seen[index].add(q.part);
      if(q.rgb[1]<210)assert.fail('closed duct '+[index,x,y,px,q.part])
    }
  }
  for(const [i,{ex,ey,ux,uy}] of ducts.entries()){
    assert.deepEqual([...seen[i]],['Lactiferous duct · lumen','Lactiferous sinus','Terminal duct · lumen']);
    const part=(u,v)=>E.identify(ex+ux*u-uy*v,ey+uy*u+ux*v,px).part;
    // Each side branch communicates with the duct. Just beyond the duct,
    // acini occupy loose stroma rather than fat or dense collagen.
    for(const [u,v] of [[-165,-35],[-110,37],[-50,-44]]){
      for(let j=0;j<=20;j++)assert.equal(part(u,(i%2?-1:1)*v*j/20),'Terminal duct · lumen','side branch '+[i,u,v,j,px])
    }
    const around=new Set();
    for(let u=-140;u<=140;u+=7)for(let v of [-150,-130,-110,110,130,150])around.add(part(u,v));
    for(const lab of ['Acinus','Acinar lumen','Intralobular stroma'])assert(around.has(lab),lab+' at terminal duct '+i)
  }
}
for(const [x,y,lab] of [[-106328.5,432286.5,'Luminal epithelial cell'],[-106324,432288,'Myoepithelial cell']]){
  const p=E.identify(x,y,0.5);
  assert.equal(p.part,lab);assert(p.rgb[0]<100);
  assert.equal(E.identify(x,y,4).part,'Acinus')
}
E.setSex(1);
for(const d of ducts)assert.notEqual(E.identify(d.ex,d.ey,0.5).organ,'Breast');
console.log('mammary: five patent ducts, communicating terminal acini, epithelial layers and anatomy switch passed');
