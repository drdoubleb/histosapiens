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
  ['uc-pelvis',77.6,745.5,/tubule|limb|Collecting duct|Medullary interstitium/,0.06],
  ['uc-pelvis',76.35,743.7,/Adipose tissue/,0.05],['uc-ureter',54.5,801.7,/Adipose tissue/,0.06],
  ['uc-ureter',51.6,806.5,/smooth muscle/,0.1],['uc-bladder',7,868.6,/Detrusor muscle/,0.2],
  ['uc-bladder',11,865.9,/Adipose tissue/,0.2],['uc-urethra',-58.1,910.2,/Vascular sinus|Trabecula/,0.08]]){
  const field=shares(id,x,y,1.8),normal=shares('',x,y,1.8,plane(id)),name=id+' '+x+', '+y;
  between(field(nest),0.04,0.7,name+' nests');
  between(field(scar),0.05,0.8,name+' scar');
  between(field(tissue),share,0.8,name+' native tissue');
  assert.equal(normal(tumor),0,name)
}
// Tumor and scar outside the wall carry the name of the layer they have reached.
for(const [id,x,y,layer,plane] of [['uc-ureter',55.1,801.4,'Periureteral fat',0],['uc-bladder',11.6,865.2,'Extraperitoneal fat',0],['uc-urethra',-57.8,909.9,'Bulb of penis',1]]){
  const r=rng(9),seen=new Set;use(id,undefined,plane);
  for(let k=0;k<900;k++){
    const q=at(x+0.9*(r()-0.5),y+0.6*(r()-0.5),2);
    if(tumor.test(q.part)){assert.equal(q.organ,layer,q.part);seen.add(q.part)}}
  assert([nest,scar].every(p=>[...seen].some(s=>p.test(s))),id)
}
// Urethra: the tumor stops within the corpus spongiosum. The tunica and the
// tissue beyond it are those of the normal slide.
{
  const r=rng(3);let beyond=0;
  for(let k=0;k<2600;k++){
    const x=-62+9*r(),y=904+8*r(),outer=/^(Perineal membrane|Bulbospongiosus muscle|Extraperitoneal fat)$/;
    use('',undefined,1);const normal=at(x,y,2);
    if(!outer.test(normal.organ)&&normal.part!=='Tunica albuginea')continue;
    beyond++;use('uc-urethra');
    const q=at(x,y,2);
    assert(!tumor.test(q.part),[x,y,q.part].join(', '));
    if(outer.test(normal.organ))assert.deepEqual(q,normal)}
  assert(beyond>900,beyond)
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
for(const [stain,edge,ducts,normalDuct] of [
  // carcinoma in situ, umbrella cells, normal cells beneath them
  ['ck20',[[0.5,0.85],[0.55,1],[0,0]],[0.5,0.9],[0,0]],
  ['ck7',[[0.55,0.95],[0.6,1],[0.55,0.95]],[0.55,0.95],[0.5,1]],
  ['gata3',[[0.06,0.4],[0.02,0.3],[0.04,0.3]],[0.05,0.4],[0.001,0.2]],
  ['p53',[[0.12,0.5],[0,0.02],[0,0.03]],[0.12,0.5],[0,0]]]){
  const b=brown('uc-bladder',stain,-1.2,891,0.42,0.16),k=brown('uc-pelvis',stain,77.6,739.8,1.2),
    u=brown('uc-ureter',stain,54.5,801.7,1.6),p=brown('uc-urethra',stain,-40.9,897.2,1.4);
  [situ,/^Umbrella cell$/,/^Urothelium$/].forEach((re,i)=>between(b(re),...edge[i],stain+' '+re));
  between(k(/in situ/),...ducts,stain+' filled ducts');
  between(k(/^Collecting duct$/),...normalDuct,stain+' collecting ducts');
  assert(u(nest)>0.05,stain+' nests');
  assert(p(/in situ · prostatic duct/)>0.08,stain+' prostatic duct');
  // Stroma, muscle, fat, necrosis and the glands of the prostate stay clear.
  for(const [f,re] of [[b,/Lamina propria/],[k,/Vasa recta|Thick ascending limb/],[u,/stroma|lymphocyte|Adipose/],[p,/stroma|Glandular epithelium|necrotic debris/]])
    assert.equal(f(re),0,stain+' '+re)
}
// Each field keeps its mean tone from single nuclei to the whole tumor.
for(const [id,x,y,w] of [['uc-pelvis',72,747.6,1.2],['uc-ureter',54.5,801.7,1.6],['uc-bladder',7,868.6,1.6],['uc-urethra',-58.1,910.2,1.6]])for(const stain of ['','ck7','p53']){
  const r=rng(9),powers=[0.5,1,2,4,8,16,32],means=powers.map(()=>0),n=5000;
  use(id,stain);
  for(let k=0;k<n;k++){const a=x+w*(r()-0.5),b=y+w*(r()-0.5);powers.forEach((p,i)=>means[i]+=at(a,b,p).rgb[1]/n)}
  assert(Math.max(...means)-Math.min(...means)<13,id+' '+stain+' '+means.map(v=>v.toFixed(1)).join(', '))
}
console.log('Invasion at four sites, spared tissue, carcinoma in situ, nuclear size and four stains passed');
