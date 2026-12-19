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
  gbm:/Glioblastoma/,
  gct:/Giant cell tumor/,
  idc:/Invasive ductal carcinoma|Ductal carcinoma in situ|Metastatic breast carcinoma/,
  rcc:/Clear cell (?:RCC|renal cell carcinoma)/i,
  athero:/Atheroma|Atherosclerosis/,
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
  ['Hard palate papule','fibrous core'],
  ['Infiltrating cortex','infiltrating edge'],['Geographic necrosis','geographic necrosis'],
  ['Pseudopalisading','pseudopalisading cells'],['Microvascular proliferation','glomeruloid microvascular proliferation'],
  ['Pleomorphism and mitosis','mitotic figure'],['Osteoclast-like giant cell','osteoclast-like giant cell'],
  ['Hemorrhage and hemosiderin','hemorrhage'],['Angular tubules and nests','angular tubule'],
  ['Atypia and mitosis','mitotic figure'],['Renal pseudocapsule','fibrous pseudocapsule'],
  ['Viable tumor in the vein','tumor thrombus'],
  ['Ductal carcinoma in situ','comedo necrosis'],['Foam cells','foam cell'],['Fibrous cap','fibrous cap'],
  ['Cholesterol clefts','cholesterol cleft'],['Dystrophic calcification','dystrophic calcification']
]);
const N=24;
let fields=0,tiles=0;
for(const c of cases){
  assert(/^[a-z][a-z0-9-]*$/.test(c.id)&&c.name&&c.type&&c.system&&c.stops.length,c.id);
  for(const st of c.stops){
    assert(st.t&&st.s&&st.w>0&&Number.isFinite(st.x+st.y)&&[0,1,2].includes(st.pl),st.t);
    if(c.sex!==undefined){
      assert.equal(st.sex,c.sex,st.t);
      // The same worker may switch anatomy while the user inspects
      // another organ. Neither the primary nor its deposits may persist.
      E.setPlane(st.pl);E.setSex(1-c.sex);
      for(const px of [0.25,4,32]){
        const x=st.x*1000,y=st.y*1000;
        E.setPathology('');const normal=E.identify(x,y,px);
        E.setPathology(c.id);assert.deepEqual(E.identify(x,y,px),normal,st.t)
      }
    }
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
// Switch directly between independent cases in a single engine. Compare
// with normal at the same points, including the breast and axillary node
// after the other anatomy has been drawn.
const independent=['gbm','gct','idc','rcc','athero'];
for(const id of independent)for(const st of cases.find(c=>c.id===id).stops){
  E.setPlane(st.pl);E.setSex(st.sex||0);
  const point=[st.x*1000,st.y*1000,0.5];
  E.setPathology('');const normal=E.identify(...point);
  E.setPathology(id);const lesion=E.identify(...point);
  for(const other of independent)if(other!==id){
    E.setPathology(other);
    assert.deepEqual(E.identify(...point),normal,other+' leaked into '+st.t)
  }
  E.setPathology(id);assert.deepEqual(E.identify(...point),lesion,st.t+' on reactivation')
}
// The dark rim of a necrotic focus must contain more intact nuclei than
// its centre. Sample the actual stain on each side in the same field.
E.setPlane(0);E.setPathology('gbm');
for(const sex of [0,1]){
  E.setSex(sex);
  let rim=0,core=0,dense=0,debris=0,red=0;
  for(let j=-48;j<=48;j++)for(let i=-48;i<=48;i++){
    const {part,rgb}=E.identify(-26810+3*i,46660+3*j,0.5);
    if(part.endsWith('pseudopalisading cells')){rim++;if(rgb[0]<136)dense++}
    if(part.endsWith('geographic necrosis')){core++;if(rgb[0]<136)debris++}
    const vessel=E.identify(-26321+i,46595+j,0.5);
    if(vessel.part.endsWith('microvascular proliferation')&&vessel.rgb[0]>190&&vessel.rgb[2]<135)red++
  }
  assert(rim>700&&core>700&&dense/rim>0.19+debris/core,'glioblastoma pseudopalisading');
  assert(red>75,'red cells within the vascular tuft')
}
// Giant cell tumor occupies one distal femur. Preserve the articular
// surface. Separate blue nuclear profiles share a single pink cytoplasm.
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  const at=(x,y)=>E.identify(x,y,0.25);
  E.setPathology('');
  const outside=()=>[at(-81000,1263200),at(-81000,1264100),at(83000,1244000)],control=outside();
  assert.equal(control[0].part,'Subchondral bone');
  assert.equal(control[1].part,'Articular cartilage');
  E.setPathology('gct');
  assert.deepEqual(outside(),control);
  let runs=0,pink=0;
  for(const y of [1243979,1243985,1243991]){
    let blue=false;
    for(let x=-82994;x<=-82956;x++){
      const {part,rgb:[r,g,b]}=at(x,y);
      assert.equal(part,'Giant cell tumor · osteoclast-like giant cell');
      if(b>r+16&&!blue)runs++;
      blue=b>r+16;
      if(r>g+65)pink++
    }
  }
  assert(runs>=7&&pink>35,'multiple nuclei in shared cytoplasm');
  const pigment=at(-83507,1243555);
  assert(pigment.part.endsWith('hemosiderin')&&pigment.rgb[0]>pigment.rgb[2]+75);
}

// Compare the breast and ipsilateral node on the female slide. Check
// for whole ducts with retained myoepithelium beside the invasive nests.
E.setSex(0);E.setPlane(0);E.setPathology('');
const opposite=E.identify(151000,398400,0.5);
assert.equal(opposite.organ,'Axillary lymph node');
assert.equal(E.identify(-151000,398400,0.5).organ,opposite.organ);
E.setPathology('idc');
assert.deepEqual(E.identify(151000,398400,0.5),opposite);
assert.match(E.identify(-151000,398400,0.5).part,/Metastatic breast carcinoma/);
E.setPlane(1);
const ductParts=new Set();
for(let x=-92000;x<=-90600;x+=2)for(let y=405200;y<=405565;y+=21)
  ductParts.add(E.identify(x,y,0.5).part);
for(const feature of ['myoepithelial layer','cribriform lumen','calcification','solid growth'])
  assert(ductParts.has('Ductal carcinoma in situ · '+feature),feature);

// Test the whole course of the renal tumor thrombus in both anatomies.
E.setPathology('');
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  const at=(x,y)=>E.identify(1000*x,1000*y,4);
  const native=at(36,746.6);
  assert.equal(native.organ,'Renal vein');assert.equal(native.part,'Blood');
  E.setPathology('rcc');
  // Follow the centre of the mass through the hilum, round the bend
  // and into the native left renal vein. No intervening wall or clot.
  const route=[[70,713],[65,721.5],[63.5,727],[62,732],[61.1,736.5],
    [60,740.8],[57.4,744.1],[53,744.9],[46.7,745.6],[40,746.3],[30.8,746.6],[28.6,746.6]];
  for(let i=1;i<route.length;i++){
    const [x,y]=route[i-1],[a,b]=route[i],n=Math.ceil(Math.hypot(a-x,b-y)*25);
    for(let j=0;j<=n;j++){
      const v=y+(b-y)*j/n,r=at(x+(a-x)*j/n,v);
      assert.match(r.part,/Clear cell/);assert.equal(r.organ,v>726?'Renal vein':'Kidney')
    }
  }
  // One intraluminal tumour with residual blood on both sides in
  // cross-sections of the tributary, its bend and the main vein.
  for(const [x,y,u,v] of [[61,735,1,0],[60,739,1,0],[58,742,0.8,0.6],[53,745,0,1],[36,746.6,0,1]]){
    for(let sign of [-1,1]){
      let wall=false,blood=false;
      for(let j=0;j<300;j++){
        const d=sign*j/40,r=at(x+u*d,y+v*d);
        assert.equal(r.organ,'Renal vein');
        if(/Clear cell/.test(r.part))assert(!blood);
        else if(r.part==='Blood')blood=true;
        else if(r.part==='Tunica media'){wall=true;break}
      }
      assert(blood&&wall,'Expected patent rim and intact vein wall at '+x+','+y)
    }
  }
  assert.equal(at(27,746.6).part,'Blood');
  E.setPathology(null);assert.deepEqual(at(36,746.6),native)
}
// A cross-section through the right coronary artery must show one
// narrowed, eccentric channel of blood. The early circumflex lesion
// barely narrows its lumen. The media outside both stays in place.
E.setPlane(0);
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,advanced] of [[-34660,446560,true],[69300,441000,false]]){
    const chord=id=>{
      E.setPathology(id);
      const lumen=[],media=[];
      for(let u=-1620;u<=1620;u+=12){
        const q=E.identify(x+u,y,14);
        if(q.part==='Blood')lumen.push(u);
        if(q.part==='Tunica media')media.push(u)
      }
      return {lumen,media}
    };
    const normal=chord(''),plaque=chord('athero'),a=plaque.lumen;
    const ratio=a.length/normal.lumen.length;
    assert.deepEqual(plaque.media,normal.media);
    assert.equal(a.at(-1)-a[0],12*(a.length-1),'interrupted coronary lumen');
    if(advanced)assert(ratio>0.23&&ratio<0.5&&a[0]+a.at(-1)>640,'eccentric coronary stenosis');
    else assert(ratio>0.83&&ratio<0.99,'circumflex fatty streak');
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
