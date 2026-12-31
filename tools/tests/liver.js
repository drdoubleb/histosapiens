// Medical liver disease: what each condition changes, where in the lobule it does so and what it spares. Coordinates in um.
const {API,ev}=require('../debug.js'),{rng}=require('../lib.js'),assert=require('node:assert/strict');
API.setPlane(0);API.setSex(0);
const use=(id,stain='')=>{API.setPathology(id);API.setStain(stain);API.identify(-91706,587505,1)},at=(x,y,px=0.5)=>API.identify(x,y,px);
const medical=['hepatitis-c','aih','pbc','psc','mash','hepatitis-b','hemochromatosis','a1at','acetaminophen'];
// Places in eight lobules of the right lobe, sorted once by where they lie in a normal liver
use('');
const r=rng(7),zones={tract:[],portal:[],middle:[],central:[]};
for(let n=0;n<60000&&Object.values(zones).some(z=>z.length<900);n++){
  const x=-91610+(r()-0.5)*2600,y=587830+(r()-0.5)*2200,[gap,v]=ev(`(()=>{const g=tractGap(${x},${y});return [g,vF-36.2-26*h2(vI,vJ,64)]})()`);
  // (far from a tract the gap is only known to be large, and is given as 99)
  const z=gap<-3?'tract':gap>25&&gap<85?'portal':gap<99?null:v>20&&v<130?'central':v>210?'middle':null;
  if(z&&zones[z].length<900)zones[z].push([x,y])
}
// The share of the places in a zone with one of these labels
const share=(zone,label)=>zones[zone].filter(([x,y])=>label.test(at(x,y).part)).length/zones[zone].length;
// The mean reaction of the stain that is on, from the finest scale
const reaction=zone=>zones[zone].reduce((s,[x,y])=>{at(x,y);return s+ev('oMarker')},0)/zones[zone].length;
const more=(a,b,times,what)=>assert.ok(a>times*b,what+': '+a.toFixed(3)+' against '+b.toFixed(3));

// The vessels of the lobule keep their places in all of them, so that the same field can be compared.
{
  const V=[[-91706,587506,'Portal venule'],[-91510,588152,'Central vein']],size=()=>V.map(([x,y,part])=>{
    let n=0;for(let v=-90;v<=90;v+=3)for(let u=-90;u<=90;u+=3)if(at(x+u,y+v,1).part===part||/^(Red cell|Blood)/.test(at(x+u,y+v,1).part))n++;return n});
  use('');const normal=size();assert.ok(normal.every(n=>n>80),normal.join(' '));
  for(const id of medical){use(id);assert.deepEqual(size().map((n,i)=>Math.abs(n-normal[i])<=0.04*normal[i]+2),[true,true],id+' moves a vessel')}
}
// Tracts widen by different amounts. Acetaminophen leaves them alone.
const cells=/^(Lymphocyte|Plasma cell|Neutrophil|Eosinophil|Macrophage|Emperipolesis|Germinal center cell)$/,found={};
const widened=id=>{use(id);let n=0,k=0;for(let y=587205;y<587806;y+=8)for(let x=-92007;x<-91406;x+=8){k++;if(ev(`tractGap(${x},${y})<0`))n++}return n/k};
const width=Object.fromEntries(['',...medical].map(id=>[id||'normal',widened(id)]));
assert.equal(width.acetaminophen,width.normal);
for(const id of ['hepatitis-c','aih','pbc','psc'])more(width[id],width.normal,1.45,id+' widens the tract');
for(const id of ['mash','hepatitis-b','hemochromatosis','a1at'])assert.ok(width[id]>width.normal&&width[id]<1.9*width.normal,id+' '+width[id]);
// Which inflammatory cells there are, and where
for(const id of ['',...medical]){use(id);found[id||'normal']={tract:share('tract',cells),portal:share('portal',cells),plasma:share('tract',/^Plasma cell$/),lymph:share('tract',/^Lymphocyte$/),
  neutrophil:share('central',/^Neutrophil$/),eosinophil:share('tract',/^Eosinophil$/)}}
for(const id of ['hepatitis-c','aih','pbc'])assert.ok(found[id].tract>0.22,id+' '+found[id].tract);
more(found.aih.plasma,found['hepatitis-c'].plasma,4,'plasma cells of autoimmune hepatitis');
more(found['hepatitis-c'].lymph,found.aih.lymph,1.3,'lymphocytes of hepatitis C');
// Interface activity: cells within 6 to 40 um beyond the edge as it is now
const beyond=id=>{use(id);let n=0,k=0;const q=rng(11);while(k<1500){const x=-91706+(q()-0.5)*900,y=587506+(q()-0.5)*900,g=ev(`(()=>{const g=tractGap(${x},${y});return sgV?-1:g})()`);if(g<6||g>40)continue;k++;if(cells.test(at(x,y).part))n++}return n/k};
const spill=Object.fromEntries(['','hepatitis-c','aih','pbc','psc'].map(id=>[id||'normal',beyond(id)]));
more(spill.aih,spill['hepatitis-c'],1.5,'interface hepatitis');more(spill['hepatitis-c'],spill.pbc,1.5,'activity in hepatitis C');more(spill.pbc,spill.normal,2,'cells beyond the edge in PBC');
more(found.pbc.eosinophil,found['hepatitis-c'].eosinophil,2,'eosinophils of primary biliary cholangitis');
more(found.mash.neutrophil,found.normal.neutrophil+0.002,3,'neutrophils of steatohepatitis');
assert.ok(found.psc.tract<0.5*found.pbc.tract&&found.normal.tract<0.03,'few cells in PSC and in the normal tract');
// Bile ducts: whole in hepatitis, attacked in PBC, strangled in PSC, and gone from some of the tracts in both
{
  const ducts=(id,x,y)=>{use(id);const seen=new Set();for(let v=-90;v<=90;v+=3)for(let u=-90;u<=90;u+=3)seen.add(at(x+u,y+v).part);return seen};
  for(const id of ['','hepatitis-c','aih','hepatitis-b','mash'])assert.ok(ducts(id,-91704,587545).has('Bile duct'),id+' keeps the duct');
  assert.ok(ducts('pbc',-91704,587545).has('Damaged bile duct')&&ducts('pbc',-91704,587545).has('Epithelioid granuloma'));
  assert.ok(ducts('psc',-91704,587545).has('Atrophic bile duct')&&ducts('psc',-91704,587545).has('Periductal fibrosis'));
  // The florid lesion centers on the duct, which lies clear of the vessels. Lymphocytes circle it on every side.
  const D=[-91709.2,587589.7],ring=(id,X,Y,a,b,label)=>{use(id);const n=new Array(8).fill(0),k=new Array(8).fill(0);for(let r=a;r<b;r+=3)for(let t=0;t<96;t++){const c=t*Math.PI/48;k[t>>3&7]++;if(label.test(at(X+r*Math.cos(c),Y+r*Math.sin(c)).part))n[t>>3&7]++}return n.map((v,i)=>v/k[i])};
  const cuff=ring('pbc',...D,30,95,/^Lymphocyte$/),far=ring('pbc',-91706,587440,0,45,/^Lymphocyte$/),mean=v=>v.reduce((s,q)=>s+q,0)/v.length;
  assert.ok(Math.min(...cuff)>0.08,'the cuff is closed '+cuff.map(v=>v.toFixed(2)));more(mean(cuff),mean(far),1.5,'lymphocytes around the duct and in the rest of the tract');
  // The rings of sclerosing cholangitis do not touch the vessels.
  {use('psc');let rings=0,vessel=999;for(let v=-150;v<=150;v+=3)for(let u=-150;u<=150;u+=3){const p=at(D[0]+u,D[1]+v).part,l=Math.hypot(u,v);if(p==='Periductal fibrosis'&&l<80)rings=Math.max(rings,l);if(/^(Hepatic arteriole|Portal venule)$/.test(p))vessel=Math.min(vessel,l)}
    assert.ok(rings>38&&vessel>rings+4,'rings to '+rings.toFixed(0)+' um, vessels from '+vessel.toFixed(0))}
  // The same holds in every tract, also where two triads share one. In PBC no vessel lies in the lining or the granuloma.
  for(const id of ['psc','pbc']){
    use(id);const T=new Map();for(let y=585500;y<590000;y+=150)for(let x=-94500;x<-89500;x+=150){ev(`voro3(${x},${y},1150,0.55,63)`);for(const t of ev('tractGroups().map(t=>{const r=ductRoom(t)&&!(hepKind==="pbc"&&ductLost(t.h));ductPlace(t);return [t.h,hepX,hepY,r]})'))if(t[3])T.set(t[0],t)}
    assert.ok(T.size>(id==='psc'?40:18),id+' tracts with a duct '+T.size);
    for(const [,X,Y] of T.values())for(let k=0;k<24;k++){
      const c=Math.cos(k*Math.PI/12),s=Math.sin(k*Math.PI/12);let own=0;
      for(let r=4;r<90;r+=2){const p=at(X+r*c,Y+r*s).part;if(/^(Periductal fibrosis|Damaged bile duct|Epithelioid granuloma)$/.test(p))own=r;
        if(/^(Hepatic arteriole|Portal venule)$/.test(p)){assert.ok(own===0||r-own>3,id+': a vessel touches the lesion at '+[X,Y].map(v=>(v/1000).toFixed(3)));break}}}}
  const lost=ducts('pbc',-92160,588020);assert.ok(![...lost].some(p=>/bile duct$/i.test(p))&&lost.has('Hepatic arteriole'),'a tract without its duct keeps the artery');
  assert.ok([...ducts('',-92160,588020)].some(p=>/^Bile duct$/.test(p)),'the same tract has a duct in Normal')
}
// CK7: periportal hepatocytes stain where bile is held back for long, and nowhere else.
{
  const stained=id=>{use(id,'ck7');return zones.portal.filter(([x,y])=>{const p=at(x,y).part;return ev('oMarker')>0.2&&!/duct/i.test(p)}).length/zones.portal.length};
  const k=['','hepatitis-c','pbc','psc'].map(stained);assert.ok(k[0]+k[1]===0&&k[2]>0.04&&k[3]>0.04,k.join(' '))
}
// Built-in controls. CD34 lines the vessels and leaves their lumens clear. CK7 stains every bile duct, from the smallest to the common hepatic duct, and
// trichrome the collagen of its wall.
{
  // The share of 24 rays from the middle of a vessel that meet a stained wall
  const lined=(x,y,label,r)=>{
    use('','cd34');let X=0,Y=0,n=0;for(let v=-r;v<=r;v+=2)for(let u=-r;u<=r;u+=2)if(label.test(at(x+u,y+v).part)){X+=x+u;Y+=y+v;n++}
    X/=n;Y/=n;at(X,Y,0.25);assert.equal(ev('oMarker'),0,label+' has a clear lumen');
    let on=0;for(let k=0;k<24;k++){let m=0;for(let d=2;d<r;d+=0.4){at(X+d*Math.cos(k*Math.PI/12),Y+d*Math.sin(k*Math.PI/12),0.25);m=Math.max(m,ev('oMarker'))}if(m>0.6)on++}return on/24};
  const walls=[lined(-91704,587498,/^Portal venule$/,34),lined(-91511,588152,/^Central vein/,75)];assert.ok(walls[0]>0.95&&walls[1]>0.6,'CD34 in portal venule and central vein '+walls);
  const mean=(stain,x,y,label)=>{use('',stain);let s=0,n=0;for(let v=-90;v<=90;v+=3)for(let u=-90;u<=90;u+=3)if(label.test(at(x+u,y+v).part)){s+=ev('oMarker');n++}assert.ok(n>20,label+' '+n);return s/n};
  for(const [x,y,name] of [[-117110,582080,'interlobular'],[-115960,583460,'septal'],[-6710,584380,'segmental'],[-35920,631760,'common hepatic']]){
    const cells=/^(Cuboidal|Columnar) epithelium$/,wall=/^(Dense connective tissue|Adventitia)$/,k=[mean('ck7',x,y,cells),mean('ck7',x,y,wall),mean('masson',x,y,wall),mean('masson',x,y,cells)];
    assert.ok(k[0]>0.7&&k[1]===0&&k[2]>0.8&&k[3]===0,name+' duct '+k)}
}
// Steatohepatitis: fat, ballooned cells and pericellular collagen around the central vein. Periportal hepatocytes are spared.
use('mash');
more(share('central',/^Fat droplet$/),share('portal',/^Fat droplet$/)+0.004,4,'fat in zone 3');more(share('central',/^(Ballooned hepatocyte|Mallory–Denk body)$/),share('portal',/^(Ballooned hepatocyte|Mallory–Denk body)$/)+0.001,8,'ballooned cells in zone 3');
use('mash','masson');const mesh=[reaction('central'),reaction('portal')];use('','masson');more(mesh[0],mesh[1],3,'collagen around the vein');more(mesh[0],reaction('central'),4,'chicken-wire fibrosis');
// Ground-glass cells hold surface antigen. No other liver does.
use('hepatitis-b','hbsag');assert.ok(reaction('portal')>0.04);
{let glass=0,plain=0,n=0,m=0;for(const [x,y] of [...zones.portal,...zones.middle,...zones.central]){const p=at(x,y).part;if(p==='Ground-glass hepatocyte'){glass+=ev('oMarker');n++}else if(p==='Hepatic parenchyma'){plain+=ev('oMarker');m++}}
  assert.ok(n>40,'ground-glass cells '+n);more(glass/n,plain/m,5,'surface antigen')}
use('hepatitis-c','hbsag');assert.equal(reaction('portal'),0);
// Iron and the globules of A1AT lie beside the tract. Neither stain marks a liver without them.
use('hemochromatosis','iron');const iron=['portal','middle','central'].map(reaction);assert.ok(iron[0]>1.3*iron[1]&&iron[1]>1.3*iron[2]&&iron[0]>0.1,'iron '+iron.map(v=>v.toFixed(3)).join(' '));
use('','iron');assert.equal(reaction('portal')+reaction('tract'),0);
use('a1at');more(share('portal',/globule/),share('central',/globule/)+0.0005,10,'globules beside the tract');
{const strong=id=>{use(id,'pasd');return zones.portal.filter(([x,y])=>{at(x,y);return ev('oMarker')>0.5}).length};const n=[strong('a1at'),strong('')];assert.ok(n[0]>8&&n[1]===0,'PAS-D '+n.join(' '))}
// Acetaminophen: zone 3 is dead, the rim around the tract is alive, and the framework still stands.
use('acetaminophen');
const dead=/^Necrotic hepatocytes$/,plates=zone=>share(zone,dead)/(share(zone,dead)+share(zone,/^Hepatic parenchyma$/));
assert.ok(plates('central')>0.97&&plates('portal')===0,[plates('central'),plates('portal')].join(' '));
// The border of the necrosis runs through the middle of its finding.
{const b=API.pathologies.find(c=>c.id==='acetaminophen').stops.find(s=>s.id==='border');use('acetaminophen');let d=0,l=0;for(let v=-140;v<=140;v+=10)for(let u=-140;u<=140;u+=10){const p=at(b.x*1000+u,b.y*1000+v).part;if(dead.test(p))d++;else if(p==='Hepatic parenchyma')l++}
  assert.ok(d/(d+l)>0.35&&d/(d+l)<0.6,'dead share of the border field '+(d/(d+l)).toFixed(2))}
use('acetaminophen','reticulin');const frame=reaction('central');use('','reticulin');const whole=reaction('central');assert.ok(Math.abs(frame/whole-1)<0.35,'framework '+frame+' '+whole);
// Copper is held back beside the tracts in biliary disease only.
use('pbc','rhodanine');const copper=[reaction('portal'),reaction('central')];assert.ok(copper[0]>0.004&&copper[1]===0,'copper '+copper.join(' '));use('hepatitis-c','rhodanine');assert.equal(reaction('portal'),0);
// Fibrosis on trichrome grows from Normal through chronic hepatitis to cirrhosis.
{
  const blue=id=>{use(id,'masson');let s=0,n=0;for(let y=586900;y<588901;y+=23)for(let x=-92700;x<-90500;x+=23){at(x,y,2);s+=ev('oMarker');n++}return s/n},[a,b,c]=['','hepatitis-c','cirrhosis'].map(blue);
  more(b,a,1.5,'fibrosis in hepatitis C');more(c,b,1.7,'fibrosis in cirrhosis')
}
// Cirrhosis: no central vein or portal tract is left, and septa close around every nodule.
use('cirrhosis');
{
  const N=150,s=80,x0=-97600,y0=581800,open=new Uint8Array(N*N),names=new Set();let liver=0;
  for(let j=0;j<N;j++)for(let i=0;i<N;i++){const {organ,part}=at(x0+i*s,y0+j*s,8);names.add(part);if(organ==='Liver')liver++;open[j*N+i]=organ==='Liver'&&/^(Regenerative nodule|Hepatic sinusoid)$/.test(part)?1:0}
  assert.ok(!names.has('Central vein')&&!names.has('Portal tract'),[...names].join(', '));
  const total=open.reduce((a,b)=>a+b),sizes=[];
  for(let k=0;k<N*N;k++)if(open[k]){const q=[k];open[k]=0;for(const c of q){const i=c%N;for(const d of [i>0?c-1:-1,i<N-1?c+1:-1,c-N,c+N])if(d>=0&&d<N*N&&open[d]){open[d]=0;q.push(d)}}if(q.length>8)sizes.push(q.length)}
  const large=sizes.sort((a,b)=>b-a);assert.ok(large.length>12&&large[0]<0.25*total,'nodules '+large.slice(0,8).join(' ')+' of '+total);
  assert.ok(total/liver>0.60&&total/liver<0.88,'share of parenchyma '+total/liver)
}
// None of this reaches another organ.
const others=[[0,268000],[-24000,640000],[60000,420000],[-107930,757560],[20000,690000],[130000,628000]],sample=()=>others.map(([x,y])=>at(x,y,1));
use('');const native=sample();for(const id of [...medical,'cirrhosis']){use(id);assert.deepEqual(sample(),native,id)}
console.log('Medical liver passed: '+medical.length+' conditions and cirrhosis. Tracts '+['normal','hepatitis-c','aih','pbc','psc'].map(k=>k+' '+(100*width[k]).toFixed(0)+'%').join(', ')+' of the field; iron '+iron.map(v=>v.toFixed(2)).join(' > ')+' from tract to vein.');
