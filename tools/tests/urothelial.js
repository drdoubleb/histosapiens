// Invasive urothelial carcinoma of the renal pelvis, ureter, bladder and male
// urethra, with carcinoma in situ. Which layers the tumor reaches, what it
// spares, and which cells take up each stain. Coordinates in mm.
const {engine,rng}=require('../lib.js'),assert=require('node:assert/strict');
const E=engine(),plane=id=>id==='uc-urethra'?1:0;
E.setSex(1);
const use=(id,stain='',pl=plane(id))=>{E.setPlane(pl);E.setPathology(id);E.setStain(stain)};
const at=(x,y,px=0.5)=>E.identify(1000*x,1000*y,px);
// The share of each tissue in a square field of width w, from random points.
function shares(id,x,y,w,pl,n=2500){
  const r=rng(5),m=new Map();
  use(id,'',pl);
  for(let k=0;k<n;k++){
    const q=at(x+w*(r()-0.5),y+w*(r()-0.5),1);
    m.set(q.part,(m.get(q.part)||0)+1/n)}
  return re=>[...m].reduce((s,[part,v])=>s+(re.test(part)?v:0),0)
}
const nest=/^Urothelial carcinoma · invasive nest/,scar=/desmoplastic stroma/,tumor=/^Urothelial carcinoma/;
const between=(v,a,b,text)=>assert(v>=a&&v<=b,text+' '+v.toFixed(3));
// The deepest field at each site. Nests lie in scar beside the tissue that
// gives the stage, and none of it occurs in Normal.
for(const [id,x,y,tissue,share] of [
  ['uc-pelvis',77.8,745.3,/tubule|limb|Collecting duct|Medullary interstitium/,0.06],
  ['uc-pelvis',76.35,743.7,/Adipose tissue/,0.05],['uc-ureter',55,802.2,/Adipose tissue/,0.06],
  ['uc-ureter',51.6,806.5,/smooth muscle/,0.1],['uc-bladder',7,868.6,/Detrusor muscle/,0.2],
  ['uc-bladder',11,865.9,/Adipose tissue/,0.2],['uc-urethra',-43.6,889.4,/^Gland|^Corpus amylaceum/,0.1]]){
  const field=shares(id,x,y,1.8),normal=shares('',x,y,1.8,plane(id)),name=id+' '+x+', '+y;
  between(field(nest),0.04,0.7,name+' nests');
  between(field(scar),0.05,0.8,name+' scar');
  between(field(tissue),share,0.8,name+' native tissue');
  assert.equal(normal(tumor),0,name)
}
// No front is cut off. Scar parts every invading cell from the tissue that
// survives, and every fat cell beside the scar is closed by its own membrane.
for(const [id,x0,y0,x1,y1] of [['uc-pelvis',71,740,83,754],['uc-ureter',47,794,58,812],['uc-bladder',1,863,14,875],['uc-urethra',-46,886.5,-40.5,895]]){
  const r=rng(12),empty=q=>q.part==='Adipose tissue'&&Math.min(...q.rgb)>236;
  let nests=0,cells=0;
  use(id);
  for(let k=0;k<60000&&(nests<900||cells<(id==='uc-urethra'?0:160));k++){
    const x=x0+(x1-x0)*r(),y=y0+(y1-y0)*r(),a=2*Math.PI*r(),p=at(x,y,1).part,
      walk=d=>at(x+d*Math.cos(a)/1000,y+d*Math.sin(a)/1000,0.5);
    if(nest.test(p)&&nests<900){
      nests++;
      for(let d=2,last=0;d<240;d+=2){
        const q=walk(d).part;
        if(nest.test(q))last=d;
        else if(!tumor.test(q)&&q!=='Lumen'){assert(d-last>10,[id,x.toFixed(3),y.toFixed(3),a.toFixed(2),d,q].join(', '));break}}
    }else if(scar.test(p)&&cells<160){
      let q,d=1;
      for(;d<120&&tumor.test((q=walk(d)).part);d++);
      if(q.part!=='Adipose tissue')continue;
      cells++;
      // Step back into the scar and look for the membrane.
      let pale=255;
      for(let e=d-1.5;e<d+3;e+=0.3){const c=walk(e);if(empty(c))break;pale=Math.min(pale,c.rgb[1])}
      assert(pale<205,[id,x.toFixed(3),y.toFixed(3),a.toFixed(2),d,pale].join(', '))}
  }
  assert(nests===900&&(id==='uc-urethra'||cells===160),[id,nests,cells].join(', '))
}
// Tumor and scar outside the wall carry the name of the layer they have reached.
for(const [id,x,y,layer,plane] of [['uc-ureter',55.1,801.4,'Periureteral fat',0],['uc-bladder',11.6,865.2,'Extraperitoneal fat',0],['uc-urethra',-43.6,889.4,'Prostate',1]]){
  const r=rng(9),seen=new Set;use(id,undefined,plane);
  for(let k=0;k<900;k++){
    const q=at(x+0.9*(r()-0.5),y+0.6*(r()-0.5),2);
    if(tumor.test(q.part)){assert.equal(q.organ,layer,q.part);seen.add(q.part)}}
  assert([nest,scar].every(p=>[...seen].some(s=>p.test(s))),id)
}
// Urethra: the tumor stops within the prostate, more than 2 mm from the capsule.
// The capsule, the tissue in front of it and the bulb are those of Normal.
{
  const r=rng(3);
  for(let k=0;k<2600;k++){
    let x=-62+9*r(),y=904+10*r();
    use('',undefined,1);
    if(k%2){
      y=887+16*r();
      for(x=-54;!/^Prost/.test(at(x,y,8).organ);x+=0.1)assert(x<-35,y);
      x+=4*r()-2}
    const normal=at(x,y,2);
    use('uc-urethra');
    const q=at(x,y,2),name=[x,y,q.part].join(', ');
    if(k%2&&normal.organ==='Prostate'&&normal.part!=='Prostatic capsule')assert(!tumor.test(q.part),name);
    else assert.deepEqual(q,normal,name)}
}
// The glands in its way are lost or stay whole, closed by epithelium all round.
// Between the nests most are left, and none beneath the papillae.
{
  const gland=/^Gland|^Corpus amylaceum/,edge=shares('uc-urethra',-43.9,889,2.6)(gland)/shares('',-43.9,889,2.6,1)(gland),
    base=shares('uc-urethra',-41.7,890.9,1.6)(gland);
  between(edge,0.5,1.1,'glands between the nests');
  assert(base<0.03,'glands beneath the papillae '+base.toFixed(3));
  const r=rng(8);let walls=0;
  use('uc-urethra');
  for(let k=0;k<90000&&walls<260;k++){
    const x=-45.5+4*r(),y=887+7*r(),a=2*Math.PI*r();
    if(at(x,y,1).part!=='Gland lumen')continue;
    let d=2,start=0;const walk=e=>at(x+e*Math.cos(a)/1000,y+e*Math.sin(a)/1000,0.5).part;
    for(;d<260&&/lumen|amylaceum/.test(walk(d));d+=2);
    if(d>=260)continue;
    start=d;for(;d<460&&walk(d)==='Glandular epithelium';d+=2);
    const next=walk(d+1);
    if(/lumen/.test(next))continue;   // across the tip of a fold
    assert(d-start>=8&&/stroma|lymphocyte/.test(next),[x.toFixed(3),y.toFixed(3),d-start,next].join(', '));walls++}
  assert.equal(walls,260)
}
// Bladder: the flat lesion keeps to the surface and to a von Brunn nest. The
// wall more than 0.9 mm below it is untouched, and no scar forms.
{
  const r=rng(4),depth=[];
  for(let k=0;k<2600;k++){
    // Half of the points lie in the narrow band that holds the lining.
    const x=-8+7.5*r(),y=k%2?889+3.4*r():889.9+1.4*r();
    use('uc-bladder');const q=at(x,y,1);
    assert(!nest.test(q.part)&&!scar.test(q.part),[x,y,q.part].join(', '));
    if(/in situ/.test(q.part))depth.push(q.part.includes('Brunn'));
    if(q.part==='Detrusor muscle'){use('');assert.deepEqual(at(x,y,1),q)}}
  assert(depth.filter(v=>!v).length>40&&depth.some(Boolean),depth.length)
}
// Bladder: strands of muscularis mucosae run from the normal wall into the scar
// and lie between nests, with detrusor in the same field. None is left in the
// middle of the tumor.
{
  const field=shares('uc-bladder',4.67,869.204,1.9,0,6000),strand=/^Muscularis mucosae$/;
  between(field(strand),0.006,0.04,'strands');
  between(field(nest),0.005,0.1,'nests beside the strands');
  between(field(/^Detrusor muscle$/),0.15,0.45,'detrusor beside the strands');
  between(field(/^Venule$/),0.002,0.02,'vein beside the strands');
  for(const [x,y] of [[4.35,869.25],[5.62,869.33],[12.7,872.92]])
    assert(shares('uc-bladder',x,y,0.4)(strand)>0.01,'strand at '+x+', '+y);
  assert.equal(shares('uc-bladder',8.6,870.7,3.6)(strand),0,'strands in the middle of the tumor');
}
// Where the surface is bare, single cells still cling to the basement membrane
// in several short rows, and loose cells lie in the lumen above.
{
  use('uc-bladder');
  let y=890.2,rows=0,held=0,n=0,before=false;
  for(let x=-5.72;x<-5.08;x+=0.002){
    for(y-=0.04;at(x,y,1).part!=='Lamina propria';y+=0.001);
    const cell=at(x,y-0.006,1).part==='Urothelial carcinoma in situ';
    n++;if(cell)held++;if(cell&&!before)rows++;before=cell}
  between(held/n,0.2,0.6,'clinging cells');
  assert(rows>=5,rows);
  between(shares('uc-bladder',-5.35,890.29,0.24)(/shed cells/),0.02,0.2,'shed cells')
}
// Kidney: carcinoma fills ducts of the papilla. The loops and vessels between
// them keep their share of the field and there is no scar.
{
  const field=shares('uc-pelvis',77.6,739.8,4),normal=shares('',77.6,739.8,4);
  between(field(/in situ · collecting duct/),0.05,0.14,'filled ducts');
  assert.equal(field(scar)+field(nest),0,'papilla');
  for(const kind of [/Thick ascending limb/,/Vasa recta/,/Thin limb/,/Medullary interstitium/])
    between(field(kind)/normal(kind),0.75,1.25,String(kind));
  assert(normal(/Collecting duct/)>field(/Collecting duct/)+0.02)
}
// Prostate: carcinoma in situ lines the urethra and a duct. Glands and stroma
// around them are those of the normal slide.
{
  const r=rng(6);let same=0,lined=0;
  for(let k=0;k<2400;k++){
    const x=-42.8+4*r(),y=895+4*r();
    use('uc-urethra');const q=at(x,y,1);
    assert(!scar.test(q.part)&&!nest.test(q.part),q.part);
    if(/in situ/.test(q.part))lined++;
    if(q.organ==='Prostate'){use('',undefined,1);assert.deepEqual(at(x,y,1),q);same++}}
  assert(same>1300&&lined>80,[same,lined].join(', '))
}
// Ureter: wider above the tumor and unchanged well below it. The benign nests
// opposite the tumor lie in the lamina propria.
{
  const lumen=(id,x0,x1,y)=>{use(id,'',0);let n=0;for(let x=x0;x<x1;x+=0.02)if(at(x,y,2).part==='Lumen'&&at(x,y,2).organ==='Ureter')n+=0.02;return n};
  between(lumen('uc-ureter',50,65,778)/lumen('',50,65,778),1.35,1.8,'dilatation');
  assert.equal(lumen('uc-ureter',38,48,825),lumen('',38,48,825));
  const nests=shares('uc-ureter',47.55,799.65,0.9);
  between(nests(/^Von Brunn nest/),0.03,0.12,'von Brunn nests');
  assert.equal(nests(tumor),0,'opposite wall')
}
// The outlines of nuclei at 0.5 um/px. Those of the carcinoma are about three
// times as large as normal and vary much more.
const nuclei=(id,x,y,w,part)=>{
  use(id);
  const px=0.5,N=Math.round(1000*w/px),b=new Uint8Array(N*N),areas=[],stack=[];
  for(let j=0;j<N;j++)for(let i=0;i<N;i++){
    const q=at(x-w/2+i*px/1000,y-w/2+j*px/1000,px);
    if(part.test(q.part)&&q.rgb[0]<150&&q.rgb[2]>q.rgb[0]+15)b[j*N+i]=1}
  for(let s=0;s<N*N;s++){
    if(b[s]!==1)continue;
    let area=0,whole=true;stack.push(s);b[s]=2;
    while(stack.length){
      const q=stack.pop(),i=q%N,j=(q-i)/N;area+=px*px;
      if(!i||!j||i===N-1||j===N-1){whole=false;continue}
      for(const v of [q-1,q+1,q-N,q+N])if(b[v]===1){b[v]=2;stack.push(v)}}
    if(whole&&area>5)areas.push(area)}
  areas.sort((p,q)=>p-q);
  const mean=areas.reduce((p,q)=>p+q,0)/areas.length;
  return {n:areas.length,median:areas[areas.length>>1],cv:Math.sqrt(areas.reduce((p,q)=>p+(q-mean)**2,0)/areas.length)/mean}};
{
  const benign=nuclei('uc-bladder',-0.5,891.15,0.2,/^Von Brunn nest/),involved=nuclei('uc-bladder',-2.3,891.08,0.24,/carcinoma/),
    invasive=nuclei('uc-ureter',50.4,803,0.2,/carcinoma/),say=JSON.stringify({benign,involved,invasive});
  assert(benign.n>100&&involved.n>80&&invasive.n>80,say);
  for(const c of [involved,invasive])assert(c.median>2.3*benign.median&&c.cv>1.8*benign.cv,say)
}
// Thin cords, tips of papillae and flat carcinoma keep their nuclei. Hardly any
// cell lies more than 16 um from one.
for(const [id,x,y] of [['uc-pelvis',77.8,745.3],['uc-ureter',56,802],['uc-bladder',12.7,866.5],['uc-bladder',-1.25,891.03],['uc-urethra',-43.62,889.5]]){
  use(id);
  const N=220,b=new Uint8Array(N*N);let cells=0,bare=0;
  for(let j=0;j<N;j++)for(let i=0;i<N;i++){
    const q=at(x+0.002*(i-N/2),y+0.002*(j-N/2));
    if(/^Urothelial carcinoma(?!.*(stroma|core|debris))/.test(q.part))b[j*N+i]=q.rgb[0]<150&&q.rgb[2]>q.rgb[0]+15?2:1}
  for(let j=8;j<N-8;j++)for(let i=8;i<N-8;i++){
    if(!b[j*N+i])continue;
    let near=false;
    for(let q=-8;q<=8&&!near;q++)for(let p=-8;p<=8&&!near;p++)near=p*p+q*q<=64&&b[(j+q)*N+i+p]===2;
    cells++;if(!near)bare++}
  assert(cells>1500&&bare<0.012*cells,[id,x,y,cells,bare].join(', '))
}
// The share of pixels with brown reaction product in each tissue.
function brown(id,stain,x,y,w,h=w){
  const r=rng(7),m=new Map();
  use(id,stain);
  for(let k=0;k<3600;k++){
    const q=at(x+w*(r()-0.5),y+h*(r()-0.5)),e=m.get(q.part)||[0,0];
    e[0]++;if(q.rgb[0]-q.rgb[2]>25)e[1]++;m.set(q.part,e)}
  return re=>{let n=0,b=0;for(const [part,e] of m)if(re.test(part)){n+=e[0];b+=e[1]}assert(n>25,id+' '+stain+' '+re);return b/n}
}
const situ=/^Urothelial carcinoma in situ/;
for(const [stain,edge,ducts,normalDuct,basal] of [
  // carcinoma in situ, umbrella cells, normal cells beneath them
  ['ck20',[[0.5,0.85],[0.55,1],[0,0]],[0.5,0.9],[0,0],[0,0]],
  ['ck7',[[0.55,0.95],[0.6,1],[0.55,0.95]],[0.55,0.95],[0.5,1],[0.02,0.2]],
  ['gata3',[[0.06,0.4],[0.02,0.3],[0.04,0.3]],[0.05,0.4],[0.001,0.2],[0,0.02]],
  ['p53',[[0.12,0.5],[0,0.02],[0,0.03]],[0.12,0.5],[0,0],[0,0]]]){
  const b=brown('uc-bladder',stain,-1.2,891,0.42,0.16),k=brown('uc-pelvis',stain,77.6,739.8,1.2),
    u=brown('uc-ureter',stain,54.5,801.7,1.6),p=brown('uc-urethra',stain,-40.9,897.2,1.4),g=brown('uc-urethra',stain,-43.6,889.4,1.5);
  [situ,/^Umbrella cell$/,/^Urothelium$/].forEach((re,i)=>between(b(re),...edge[i],stain+' '+re));
  between(k(/in situ/),...ducts,stain+' filled ducts');
  between(k(/^Collecting duct$/),...normalDuct,stain+' collecting ducts');
  assert(u(nest)>0.05,stain+' nests');
  assert(p(/in situ · prostatic duct/)>0.08,stain+' prostatic duct');
  // Stroma, muscle, fat, necrosis and the glands of the prostate stay clear.
  for(const [f,re] of [[b,/Lamina propria/],[k,/Vasa recta|Thick ascending limb/],[u,/stroma|lymphocyte|Adipose/],[p,/stroma|necrotic debris/],[g,/stroma/]])
    assert.equal(f(re),0,stain+' '+re);
  // Benign glands: CK7 in the thin basal layer, GATA3 in the odd basal nucleus.
  assert(g(nest)>0.05,stain+' nests in the prostate');
  between(g(/^Glandular epithelium$/),...basal,stain+' prostatic glands')
}
// The lining of the normal urethra stains without a gap into the ducts.
for(const [pl,y,x0,x1] of [[1,890.72,-39.4,-38.2],[1,899.62,-44.3,-43.1],[0,906.3,-1.4,1.4]]){
  use('uc-urethra','ck7',pl);
  let lined=0,bare=0;
  for(let x=x0;x<x1;x+=0.004)for(let d=0;d<0.6;d+=0.012){
    const q=at(x,y+d,8);
    if(!/^(Umbrella cell|Urothelium)$/.test(q.part))continue;
    lined++;if(q.rgb[0]-q.rgb[2]<=10)bare++}
  assert(lined>500&&bare<0.02*lined,[pl,y,lined,bare].join(', '))
}
// Each field keeps its mean tone from single nuclei to the whole tumor. The same
// points are taken one power at a time, as a tile is drawn.
for(const [id,x,y,w] of [['uc-pelvis',72,747.6,1.2],['uc-ureter',54.5,801.7,1.6],['uc-bladder',7,868.6,1.6],['uc-urethra',-43.6,889.4,1.8]])for(const stain of ['','ck7','p53']){
  use(id,stain);
  const means=[0.5,1,2,4,8,16,32].map(p=>{
    const r=rng(9),n=5000;let g=0;
    for(let k=0;k<n;k++)g+=at(x+w*(r()-0.5),y+w*(r()-0.5),p).rgb[1]/n;
    return g});
  assert(Math.max(...means)-Math.min(...means)<13,id+' '+stain+' '+means.map(v=>v.toFixed(1)).join(', '))
}
console.log('Invasion at four sites, spared tissue, carcinoma in situ, nuclei and four stains passed');
