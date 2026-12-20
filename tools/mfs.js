// Node tools/mfs.js after building, or pass the shared pathology engine.
const assert=require('node:assert/strict');
function mfs(E){
  const c=E.pathologies.find(c=>c.id==='mfs');
  assert(c.stains.includes('muc4'));
  assert(c.stops.every(s=>s.pl===0));
  const stops=new Map(c.stops.map(s=>[s.id,s]));
  function sample(s,px=0.25){
    return E.identify(s.x*1000,s.y*1000,px)
  }
  function tile(s,px,n,dx=0,dy=0){
    const out=new Uint8ClampedArray(n*n*4);
    E.renderTile(s.x*1000+px*(dx-n/2),s.y*1000+px*(dy-n/2),px,n,out);
    return out
  }
  function dark(s){
    const rgba=tile(s,2,160);
    let nuclei=0;
    for(let i=0;i<rgba.length;i+=4)if(rgba[i]<160&&rgba[i+2]>rgba[i])nuclei++;
    return nuclei
  }
  E.setPlane(0);
  for(const sex of [0,1]){
    E.setSex(sex);E.setPathology('');E.setStain('');
    const original=c.stops.map(s=>sample(s));
    E.setPathology('mfs');
    for(const s of c.stops){
      if(s.id==='thigh-overview')continue;
      const q=sample(s);
      assert.equal(q.organ,'Subcutis',s.id);
      assert(q.part.startsWith('Myxofibrosarcoma · '),s.id);
      assert.equal(sample(s,40).organ,'Subcutis',s.id);
    }
    for(const [id,label] of [
      ['fascial-tail','fascial extension'],['curvilinear-vessels','curvilinear vessel'],
      ['pseudolipoblast','pseudolipoblast'],['nuclear-pleomorphism','pleomorphic cell']
    ])assert.equal(sample(stops.get(id),stops.get(id).w/1200).part,'Myxofibrosarcoma · '+label,id);
    assert(dark(stops.get('cellular-nodule'))>1.5*dark(stops.get('myxoid-stroma')),'cellularity contrast');
    const vessel=stops.get('curvilinear-vessels');
    assert(E.identify(1000*vessel.x+29,1000*vessel.y+21,0.25).part.endsWith('perivascular cuff'));
    // A profile along the infiltrating tail must include actual fat.
    const edge=tile(stops.get('entrapped-fat'),4,192);
    let pale=0;
    for(let i=0;i<edge.length;i+=4)if(edge[i+1]>230)pale++;
    assert(pale>5000&&pale<29000,'retained adipocytes among tumor');
    // Translating a tile must preserve every shared pixel, even on a
    // second pass through the cell and adipocyte caches.
    for(const mode of ['','muc4']){
      E.setStain(mode);
      for(const s of [vessel,stops.get('entrapped-fat'),stops.get('nuclear-pleomorphism')]){
        for(const px of [0.25,1,4,16,64]){
          const large=tile(s,px,48),small=tile(s,px,16,5,-6);
          for(let j=0;j<16;j++){
            const start=((j+10)*48+21)*4;
            assert.deepEqual(small.subarray(j*64,(j+1)*64),large.subarray(start,start+64),s.id+' at '+px)
          }
          if(mode)for(let i=0;i<large.length;i+=4)assert(large[i]<large[i+2]+15,'MUC4-negative tumor')
        }
      }
    }
    E.setStain('');
    // Both the main mass and tails should be confined to native fat.
    const tumor=[];
    for(let y=1051000;y<=1089000;y+=400)for(let x=158000;x<=170000;x+=200)
      if(E.identify(x,y,4).part.startsWith('Myxofibrosarcoma'))tumor.push([x,y]);
    assert(tumor.length>850);
    E.setPathology('');
    for(const [x,y] of tumor)assert.equal(E.identify(x,y,4).organ,'Subcutis');
    assert.deepEqual(c.stops.map(s=>sample(s)),original)
  }
  E.setSex(0)
}
module.exports=mfs;
if(require.main===module){
  mfs(require('./lib.js').engine());
  console.log('Myxofibrosarcoma passed in both anatomies on H&E and MUC4.')
}
