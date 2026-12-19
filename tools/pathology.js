// All finding stops, both anatomies. Check the actual stain and labels, with
// the same long-lived engine switching repeatedly between cases and normal.
const assert=require('node:assert/strict'),{engine,stops}=require('./lib.js');
const E=engine(),cases=E.pathologies,ids=new Set(cases.map(c=>c.id));
assert.equal(ids.size,cases.length);
assert.throws(()=>E.setPathology('unknown'),RangeError);
const tour=stops(),basic=tour.filter(s=>s.basic);
assert(basic.length>=40&&basic.length<=50);
for(const s of tour){
  assert(s.home||s.sys,s.t);
  if(s.path)assert(ids.has(s.path))
}
// A colour change by itself is not enough. At high power, each guided
// field must land in the intended lesion, including sites in a syndrome.
const markers={
  ptc:/papillary (?:thyroid carcinoma|microcarcinoma)/i,
  colon:/adenocarcinoma/i,
  aml:/myeloblast|Auer rod/i,
  lupus:/lupus nephritis|Wire loop|Interface dermatitis|Apoptotic keratinocyte|Libman–Sacks vegetation/,
  trichilemmoma:/Trichilemmoma/,papilloma:/Oral papilloma/,polyp:/Hamartomatous polyp/,
  nodules:/Thyroid nodule/,lhermitte:/Dysplastic (?:folium|ganglion)/
};
const N=24;
let fields=0,tiles=0;
for(const c of cases){
  assert(/^[a-z][a-z0-9-]*$/.test(c.id)&&c.name&&c.type&&c.system&&c.stops.length,c.id);
  for(const st of c.stops){
    assert(st.t&&st.s&&st.w>0&&Number.isFinite(st.x+st.y)&&[0,1,2].includes(st.pl),st.t);
    const member=c.members?.find(id=>cases.find(v=>v.id===id).stops.includes(st));
    if(c.members)assert(member,st.t);
    for(const sex of st.sex===undefined?[0,1]:[st.sex]){
      E.setSex(sex);E.setPlane(st.pl);fields++;
      const x=st.x*1000,y=st.y*1000,tag=c.id+' / '+st.t+' / '+sex;
      const marker=markers[member||c.id];
      if(marker)for(const id of [c.id,'']){
        E.setPathology(id);
        const q=E.identify(x,y,0.25);
        assert.equal(marker.test(q.organ+' '+q.part),!!id,tag+' '+q.organ+' / '+q.part)
      }
      const render=(px,id)=>{
        E.setPathology(id);
        const rgba=new Uint8ClampedArray(4*N*N);
        E.renderTile(x-px*N/2,y-px*N/2,px,N,rgba);tiles++;
        return rgba
      };
      // Probe a broad enough patch to catch tiny foci with a normal centre.
      let different=false;
      for(const px of [0.25,0.5,1,2,4,8,16,32,64,128,250]){
        const tissue=render(px,c.id);
        for(let i=0;i<N;i++){
          const j=i*7%N,q=E.identify(x+(i+0.5-N/2)*px,y+(j+0.5-N/2)*px,px);
          assert(q.organ&&(q.part||q.organ==='Glass'),tag);
          const k=4*(j*N+i);
          assert.equal(tissue[k+3],255);
          q.rgb.forEach((v,ch)=>assert(Math.abs(v-tissue[k+ch])<0.51,tag+' at '+px+' µm/px'))
        }
        if(member)assert.deepEqual(tissue,render(px,member),tag+' differs alone');
        const normal=render(px,'');
        if(!different){
          different=normal.some((v,i)=>v!==tissue[i]);
          if(different){
            assert.deepEqual(render(px,c.id),tissue,tag+' changed on reactivation');
            assert.deepEqual(render(px,''),normal,tag+' changed on reset')
          }
        }
      }
      assert(different,tag+' has no tissue change')
    }
  }
}
// A single PTEN component must leave all the other sites alone.
const syndrome=cases.find(c=>c.id==='cowden');
for(const id of syndrome.members){
  const {x,y,pl}=cases.find(c=>c.id===id).stops[0];E.setPlane(pl);
  E.setPathology('');const q=E.identify(x*1000,y*1000,1);
  for(const other of syndrome.members)if(other!==id){
    E.setPathology(other);assert.deepEqual(E.identify(x*1000,y*1000,1),q,other+' leaked into '+id)}
}
console.log('Pathology passed for '+cases.length+' selections, '+fields+' fields and '+tiles+' tiles');
