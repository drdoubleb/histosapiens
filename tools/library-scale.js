// Stress the actual coronal index with 500 extra cases at the same site.
// Count reads from the new outlines rather than timing a shared processor.
// Each synthetic case reuses the same tissue, so this measures culling only.
const assert=require('node:assert/strict'),{API:E,ev}=require('./debug');
const {BUILD,casesById,plane,cull,candidates}=ev('({BUILD,casesById,plane,cull,candidates:()=>tc.slice(0,tcN)})');
const build=BUILD[0],count=500;
let visits=0;
BUILD[0]=()=>{
  const P=build(),lung=P.ORG.find(o=>o.path==='lung'),extra=[];
  for(let i=0;i<count;i++){
    const id='trial-'+i;
    casesById.set(id,{id});
    extra.push({...lung,path:id,get x1(){visits++;return lung.x1}})
  }
  // Two members in reverse order, next to each other in the drawing list.
  casesById.set('pair',{id:'pair',members:['trial-287','trial-11']});
  P.ORG.splice(P.ORG.indexOf(lung),0,...extra);
  return P
};
const P=plane(),x=-114,y=351.5;
for(const id of ['','lung','trial-499','pair','gbm','trial-1','']){
  const members=id==='pair'?['trial-11','trial-287']:id.startsWith('trial-')?[id]:[];
  for(const radius of [1,20]){
    visits=0;
    for(let job=0;job<10;job++){
      E.setPathology(id);
      cull(x-radius,y-radius,x+radius,y+radius,1);
      const list=candidates();
      assert.deepEqual(list.filter(o=>o.path?.startsWith('trial-')).map(o=>o.path),members);
      assert.equal(list.some(o=>o.path==='lung'),id==='lung');
      for(let i=1;i<list.length;i++)assert(P.ORG.indexOf(list[i-1])<P.ORG.indexOf(list[i]))
    }
    assert.equal(visits,10*members.length,'inactive outlines visited for '+(id||'normal'))
  }
}
console.log('Library scale passed with '+count+' extra focal cases, no inactive bounds read for either strip or overview tiles.');
