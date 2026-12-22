// The three histiocytic neoplasms: which cell takes up which stain, matched
// fields, the bevel of the skull lesion, symmetry at the knees, and tissue
// that each case has to leave alone.
const assert=require('node:assert/strict'),{engine}=require('./lib.js'),E=engine();
E.setPlane(0);
const PANEL=['s100','cd1a','langerin','cd163'],SEXES=[0,1];
const group=E.pathologies.filter(c=>c.compareGroup==='histiocytoses');
assert.deepEqual(group.map(c=>c.id),['lch','ecd','rdd']);
for(const c of group){
  assert.deepEqual(c.stains,PANEL,c.id);
  assert.deepEqual(new Set(c.stops.map(s=>s.pl)),new Set([0]),c.id)
}
// Matched findings have to share a field exactly.
const field=(id,stop)=>{const s=group.find(c=>c.id===id).stops.find(s=>s.id===stop);assert(s,id+' / '+stop);return [s.x,s.y,s.w,s.h,s.pl]};
for(const [stop,ids] of [['skin',['lch','ecd','rdd']],['skin-cells',['lch','ecd','rdd']],['cervical-node',['lch','rdd']],['sinus',['lch','rdd']]])
  for(const id of ids)assert.deepEqual(field(id,stop),field(ids[0],stop),id+' / '+stop);

const at=(x,y,px=0.5)=>E.identify(x*1000,y*1000,px),brown=q=>q.rgb[0]>q.rgb[2]+14;
// Share of brown points for each kind of cell, in every stain.
function profile(id,[x0,y0,x1,y1],n,kinds){
  E.setPathology(id);
  const pts=Object.fromEntries(kinds.map(k=>[k,[]]));
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){
    const x=x0+(x1-x0)*(i+0.37)/n,y=y0+(y1-y0)*(j+0.61)/n;
    E.setStain('');const part=at(x,y).part,k=kinds.find(k=>part===k||part.endsWith(' · '+k));
    if(k)pts[k].push([x,y])
  }
  const out={};
  for(const k of kinds){
    assert(pts[k].length>=12,id+' has only '+pts[k].length+' points in: '+k);
    out[k]={};
    for(const s of PANEL){E.setStain(s);out[k][s]=pts[k].filter(p=>brown(at(...p))).length/pts[k].length}
  }
  E.setStain('');return out
}
function expect(id,box,kinds,n=95){
  const p=profile(id,box,n,Object.keys(kinds));
  for(const k in kinds)PANEL.forEach((s,i)=>{
    const v=p[k][s],w=kinds[k][i];
    assert(w===1?v>0.55:v<0.04,id+' '+box+' · '+k+' in '+s+': '+v.toFixed(2)+', expected '+(w?'positive':'negative'))
  })
}
// S100, CD1a, langerin, CD163. The clear vacuoles of a foam cell are not
// brown, so its share is measured on the giant cell and nucleus-free rim.
const none=[0,0,0,0],lc={'Langerhans cell':[1,1,1,0],'Eosinophil':none},big={'large histiocyte':[1,0,0,1],'engulfed lymphocyte':none,'Lymphocyte':none};
expect('lch',[22.95,6.35,23.45,6.85],lc);
expect('lch',[51.9,203.55,52.2,203.85],lc);
expect('lch',[105.4,291.6,105.7,291.9],lc);
expect('rdd',[52.4,203,52.75,203.35],big);
expect('rdd',[-40.4,18,-40,18.4],big);
expect('rdd',[105.6,292.1,106.2,292.7],big);
for(const box of [[105.4,1174.7,105.8,1175.1],[112.6,751.8,113,752.2],[105.4,292,105.8,292.4]]){
  const f=profile('ecd',box,95,['foamy histiocyte'])['foamy histiocyte'];
  assert(f.cd163>0.45&&f.s100<0.04&&f.cd1a<0.04&&f.langerin<0.04,'ECD '+box+' '+JSON.stringify(f))
}
// CD1a fills the cytoplasm as well as the surface. S100 also fills the nucleus.
{const p=profile('lch',[22.95,6.35,23.45,6.85],95,['Langerhans cell'])['Langerhans cell'];assert(p.cd1a>0.9,'CD1a in the cytoplasm '+p.cd1a.toFixed(2))}
{const p=profile('lch',[22.95,6.35,23.45,6.85],95,['grooved nucleus'])['grooved nucleus'];
  assert(p.s100>0.9&&p.cd1a<0.1&&p.langerin<0.1,JSON.stringify(p))}

// Nucleus to cell: much of a Langerhans cell is nucleus, while the large
// RDD histiocyte has abundant cytoplasm.
function share(id,box,re,n=70){E.setPathology(id);let k=0;for(let j=0;j<n;j++)for(let i=0;i<n;i++)
  if(re.test(at(box[0]+(box[2]-box[0])*(i+0.5)/n,box[1]+(box[3]-box[1])*(j+0.5)/n).part))k++;return k/(n*n)}
{const a=[22.95,6.35,23.45,6.85],b=[52.4,203,52.75,203.35],
    lch=share('lch',a,/grooved nucleus/)/share('lch',a,/grooved nucleus|Langerhans cell$/),
    rdd=share('rdd',b,/vesicular nucleus/)/share('rdd',b,/large histiocyte|vesicular nucleus|emperipolesis|engulfed/);
  assert(lch>0.2&&rdd<0.12,'nuclear share '+lch.toFixed(2)+' and '+rdd.toFixed(2))}

for(const sex of SEXES){
  E.setSex(sex);const tag=sex?' (m)':' (f)';
  const part=(id,x,y,px)=>{E.setPathology(id);return at(x,y,px)};
  const same=(id,x,y,why)=>{for(const px of [0.5,4,40])assert.deepEqual(part(id,x,y,px),part('',x,y,px),id+' changed '+why+' at '+[x,y,px]+tag)};
  // Skull: the gap in the outer table is wider than that in the inner one,
  // and periosteum and dura still bridge it.
  const gap=y0=>{let a=0;for(let x=14;x<34;x+=0.05){const y=y0+0.0205*(x-23)+0.0052*(x-23)*(x-23);if(/Langerhans cell histiocytosis|Eosinophil/.test(part('lch',x,y,4).part))a+=0.05}return a};
  const outer=gap(5.6),inner=gap(9.6);
  assert(outer>inner+2&&inner>5,'skull gap '+outer.toFixed(1)+' and '+inner.toFixed(1)+' mm'+tag);
  // The margin is ragged: the infiltrate lies among the marrow of the diploë
  // beyond the bone loss, with fat cells and trabeculae left within it.
  for(const [x0,x1] of [[14.6,17.4],[28.8,31.6]]){
    let cells=0,fat=0,bone=0,turns=0;
    for(let y=6;y<9;y+=0.06){let last='';for(let x=x0;x<x1;x+=0.02){const q=part('lch',x,y,2).part,k=/^Langerhans cell histio|^Eosinophil$/.test(q)?'cells':/^Trabecular bone|Osteocyte/.test(q)?'bone':'marrow';
      if(k==='cells')cells++;else if(k==='bone')bone++;else fat++;if(k!==last)turns++;last=k}}
    const n=cells+fat+bone;
    assert(cells>0.2*n&&fat>0.08*n&&bone>0.04*n&&turns>4*50,'margin at '+x0+': '+[cells,fat,bone,turns]+tag)
  }
  assert.equal(part('lch',23,11.4).organ,part('',23,11.4).organ,'dura under the skull lesion'+tag);
  same('lch',23,2.2,'the scalp');same('lch',38,12,'bone away from the lesion');same('lch',-23,7,'the opposite parietal bone');
  // Knees: both sides, metadiaphysis only, more bone than before.
  for(const s of [-1,1]){
    const bone=(id,y0,y1)=>{let k=0,n=0;for(let y=y0;y<y1;y+=0.21)for(let x=99;x<109;x+=0.21){n++;if(/trabecula|Cancellous bone|Osteocyte|[Tt]rabecula/.test(part(id,s*x,y,8).part))k++}return k/n};
    const a=bone('ecd',1172,1182),b=bone('',1172,1182);
    assert(a>1.6*b,'femoral bone '+b.toFixed(2)+' to '+a.toFixed(2)+tag);
    let lesion=0;for(let y=1172;y<1182;y+=0.5)for(let x=99;x<109;x+=0.5)if(part('ecd',s*x,y,8).part.startsWith('Erdheim'))lesion++;
    assert(lesion>300,'infiltrate at the '+(s<0?'right':'left')+' femur '+lesion+tag);
    for(const y of [1252,1272])for(const x of [92,104,112])same('ecd',s*x,y,'the epiphysis')
  }
  // The rind and the coat stop at the capsule and the adventitia.
  for(const [x,y] of [[107,752],[103,760],[85,752],[-105,755]])same('ecd',x,y,'the kidney');
  for(const [x,y] of [[8,735],[15.6,735],[8,600]])same('ecd',x,y,'the aorta');
  assert.match(part('ecd',112.8,752,8).part,/^Erdheim/);assert.match(part('ecd',20,738,8).part,/^Erdheim/);
  // Skin: only LCH enters the epidermis.
  const inEpidermis=id=>{let k=0;for(let i=0;i<260;i++)for(let j=0;j<18;j++){const x=104.6+i*0.0083,y=291.385+(x-104.6)*0.146+j*0.005;const n=part('',x,y,0.5).part;
    if(/^Stratum (spinosum|basale|granulosum)/.test(n)&&/^(Langerhans cell histio|Erdheim|Rosai|Eosinophil)/.test(part(id,x,y,0.5).part))k++}return k};
  assert(inEpidermis('lch')>40,'LCH in the epidermis'+tag);
  for(const id of ['ecd','rdd'])assert.equal(inEpidermis(id),0,id+' in the epidermis'+tag);
  // Dura: the plaque lies on it, the cortex is pushed in, and the deep brain
  // stays where it was.
  assert.match(part('rdd',-40,18.5,4).part,/^Rosai|^Plasma/);
  const layers=id=>{const out=[];for(let y=15;y<21.6;y+=0.02){const q=part(id,-38,y,4),l=/^Layer (I|II|III|IV|V) /.exec(q.part);if(l&&!out.some(v=>v[0]===l[1]))out.push([l[1],y])}return out};
  const was=layers(''),now=layers('rdd');
  assert.deepEqual(now.map(v=>v[0]),['I','II','III','IV','V'],'cortical layers under the plaque'+tag);
  assert.deepEqual(was.map(v=>v[0]),now.map(v=>v[0]));
  assert(now[0][1]-was[0][1]>1.8,'the cortex moves inward'+tag);
  same('rdd',-28,36,'the deep white matter');same('rdd',-12,20,'cortex beyond the plaque');same('rdd',38,20,'the opposite hemisphere');
  // Bilateral nodes, and the single node of LCH.
  for(const s of [-1,1]){assert.match(part('rdd',s*53,206,8).part,/^Rosai/);assert.match(part('rdd',s*53.9,269,8).part,/^Rosai|^Normal/)}
  assert.match(part('lch',52,203.7,8).part,/^Langerhans/);same('lch',-52,204,'the right neck');
  for(const id of ['lch','rdd'])same(id,64.6,286.8,'the supraclavicular node')
}
// The cases share a node and a skin site. A field must not depend on which
// of them was open before.
E.setSex(0);
for(const c of group)for(const st of c.stops)for(const px of [0.5,8]){
  const own=()=>{E.setPathology(c.id);return at(st.x,st.y,px)};
  E.setPathology('');at(st.x,st.y,px);const first=own();
  for(const other of group)if(other!==c){E.setPathology(other.id);at(st.x,st.y,px);assert.deepEqual(own(),first,c.id+' / '+st.id+' after '+other.id)}
}
// Normal epidermis keeps an internal control in all three stains, and the
// normal nodes one for CD163.
E.setSex(0);
for(const id of ['lch','ecd','rdd']){
  E.setPathology(id);const count={};
  for(const s of PANEL){E.setStain(s);let k=0;for(let i=0;i<900;i++)for(let j=0;j<16;j++){const x=108.3+i*0.0012,y=291.875+(x-108.3)*0.145+j*0.006,q=at(x,y,0.5);if(/^Stratum spinosum/.test(q.part)&&brown(q))k++}count[s]=k}
  assert(count.s100>30&&count.cd1a>30&&count.langerin>15&&count.cd163===0,id+' epidermis '+JSON.stringify(count));
  E.setStain('')
}
E.setPathology('');
console.log('Histiocytic neoplasms passed for stain profiles, matched fields, both sexes and tissue that must not change.');
