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
  adenoma:/Tubular adenoma/i,
  aml:/myeloblast|Auer rod/i,
  lupus:/lupus nephritis|Wire loop|Interface dermatitis|Apoptotic keratinocyte|Libman–Sacks vegetation/,
  trichilemmoma:/Trichilemmoma/,papilloma:/Oral papilloma/,polyp:/Hamartomatous polyp/,
  nodules:/Thyroid nodule/,lhermitte:/Dysplastic (?:folium|ganglion)/
};
// Check the specific architecture at the center of selected fields. An
// undifferentiated patch labelled only by case would also pass markers.
const findings=new Map([
  ['Adenomatous shoulder','residual adenoma'],['Well-formed invasive glands','well-formed glands'],
  ['Cribriform growth','cribriform growth'],['Invasive front','poorly differentiated nest'],
  ['Tumor budding','tumour bud'],['Nodal cribriform growth','cribriform growth'],
  ['Second middle colic node','well-formed glands'],['Liver metastasis','central necrosis'],
  ['Liver · gland-forming rim','well-formed glands'],['Liver · poorly differentiated nests','poorly differentiated nest'],
  ['Brain · fused glands','cribriform growth'],['Stalk to head','fibrovascular stalk'],
  ['Crowded tubules','oblique gland'],
  ['Low-grade dysplasia','dysplastic gland'],['Desmoplastic trichilemmoma','desmoplastic stroma'],
  ['Branching papillary cores','fibrovascular core'],['Capillary loop','capillary loop'],
  ['Hard palate papule','fibrous core']
]);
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
      if(findings.has(st.t)){
        E.setPathology(c.id);
        assert.ok(E.identify(x,y,0.25).part.endsWith(findings.get(st.t)),tag)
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
// The two adenomas have their own case. Neither the carcinoma nor the
// unrelated juvenile-type polyps should activate them or vice versa.
for(const id of ['adenoma','colon','polyp'])for(const st of cases.find(c=>c.id===id).stops){
  E.setPlane(st.pl);
  const point=[st.x*1000,st.y*1000,0.5];
  E.setPathology('');const normal=E.identify(...point);
  for(const other of id==='adenoma'?['colon','polyp','cowden']:['adenoma']){
    E.setPathology(other);
    assert.deepEqual(E.identify(...point),normal,other+' leaked into '+st.t)
  }
}
// Compare viable tissue across the entire deposits, including the
// amount of pale open space in the stain. Do not count central necrosis.
E.setPlane(0);E.setPathology('colon');
for(const sex of [0,1]){
  E.setSex(sex);
  function liverDeposit(x,y,width){
    let viable=0,solid=0,open=0,fused=0;
    for(let i=-40;i<40;i++)for(let j=-40;j<40;j++){
      const {part,rgb}=E.identify(x+i*width/80,y+j*width/80,1);
      if(!part.startsWith('Metastatic adenocarcinoma')||part.endsWith('central necrosis'))continue;
      viable++;
      if(part.endsWith('poorly differentiated nest'))solid++;
      if(part.endsWith('cribriform growth'))fused++;
      if(rgb[1]>233)open++
    }
    assert(viable>3000&&fused>0.05*viable,'viable rim with fused glands');
    return {solid:solid/viable,open:open/viable}
  }
  const large=liverDeposit(-93000,578000,14000),small=liverDeposit(-118000,637000,12000);
  assert(small.solid>large.solid+0.12&&large.open>small.open+0.04,'liver differentiation')
}
// Follow both sides of the pedunculated adenoma from normal stalk
// crypts into dysplasia. Crypt pitch is 78 µm. A frozen wall projection
// produced long, unbroken stain bands at the join instead of crypts.
E.setPathology('adenoma'); E.setPlane(0);
for(const sex of [0,1])for(const px of [0.5,3.11]){
  E.setSex(sex);
  for(const offset of [-690,-630,630,690]){
    let gap=0,widest=0,head=false;
    for(let x=121600;x<=122600;x+=2){
      const v=x-119880,y=745250-0.081*v-81*Math.sin(v/530)+offset,
        {part,rgb}=E.identify(x,y,px);
      if(part.endsWith('stalk mucosa')){
        assert(!head,'stalk mucosa reappeared in the head at '+x);
        gap=rgb[1]>230?0:gap+2;
        widest=Math.max(widest,gap)
      }else{
        assert(/^Tubular adenoma · (dysplastic gland|gland lumen|lamina propria)$/.test(part),'gap at stalk join '+x+' '+part);
        head=true
      }
    }
    assert(head&&widest>0&&widest<156,'crypt gap '+widest+' µm on stalk at offset '+offset)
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
// At high power the space between injured cells should have the pink
// background of the basal row, without a pale rectangle around each cell.
E.setPathology('lupus');
for(const [pl,body,nucleus,vacuole,corners] of [
  [1,[-98980.7,120892.3],[-98981.3,120892.3],[-98985.1,120899],[[-98981.7,120889.5],[-98981.7,120896.5]]],
  [0,[271034,696025],[271033,696023],[271009,695987],[[271033,696019],[271039,696032]]]
]){
  E.setPlane(pl);
  for(const sex of [0,1])for(const px of [0.075,0.125,0.25,0.5]){
    E.setSex(sex);
    const at=(p,part)=>{
      const q=E.identify(...p,px);
      assert.equal(q.part,part,p+' at '+px+' µm/px');
      return q.rgb
    };
    const [red,green]=at(body,'Apoptotic keratinocyte');
    assert.ok(red-green>120&&at(nucleus,'Apoptotic keratinocyte')[0]<140,'pink body and dense nucleus');
    assert.ok(at(vacuole,'Basal vacuolar change')[1]>210,'clear vacuole');
    for(const p of corners){
      const g=at(p,'Stratum basale')[1];
      assert.ok(g>100&&g<180,'basal cytoplasm at '+p)
    }
  }
}
console.log('Pathology passed for '+cases.length+' selections, '+fields+' fields and '+tiles+' tiles');
