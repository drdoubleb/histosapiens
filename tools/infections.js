// Run after node build.js. Helicobacter, Histoplasma, Naegleria and herpes
// simplex: the guided fields, what each stain picks out, the size of the
// organisms, and the tissue that each case has to leave alone.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine(),cases=['hpylori','histoplasmosis','naegleria','hsv'].map(id=>E.pathologies.find(c=>c.id===id));
const at=(x,y,px=0.4)=>E.identify(x*1000,y*1000,px);
const use=(id,stain='',pl=0,sex=0)=>{E.setPlane(pl);E.setSex(sex);E.setPathology(id);E.setStain(stain)};
// ---- the guided fields ----
// The tissue at the center of a field, with and without its teaching stain.
const fields={
  'hpylori/antral-mucosa':/inflamed lamina propria/,'hpylori/lymphoid-follicle':/germinal center/,
  'hpylori/pit-abscess':/pit abscess|Neutrophil/,'hpylori/intraepithelial-neutrophils':/pit epithelium/,
  'hpylori/surface-organisms':/pit epithelium|Mucus/,'hpylori/hpylori-ihc':/pit epithelium/,
  'hpylori/warthin-starry':/pit epithelium/,'hpylori/giemsa':/pit epithelium/,
  'histoplasmosis/lung-nodule':/dystrophic calcification/,'histoplasmosis/nodule-wall':/fibrous capsule/,
  'histoplasmosis/giant-cell':/giant cell/,'histoplasmosis/calcification':/dystrophic calcification/,
  'histoplasmosis/necrosis-gms':/necrotic center|Histoplasma capsulatum/,'histoplasmosis/necrosis-afb':/necrotic center/,
  'histoplasmosis/adrenal-glands':/Zona|macrophages/,'histoplasmosis/adrenal-macrophages':/macrophage/,
  'histoplasmosis/adrenal-gms':/macrophage|Histoplasma capsulatum/,'histoplasmosis/liver-aggregate':/macrophage|Histoplasma/,
  'histoplasmosis/kupffer-cell':/parasitized Kupffer cell|Histoplasma/,
  'naegleria/olfactory-mucosa':/Olfactory nerve bundle|trophozoite/,'naegleria/olfactory-nerve':/trophozoite/,
  'naegleria/cribriform-plate':/in a canal of the bone|trophozoite/,'naegleria/frontal-base':/purulent exudate/,
  'naegleria/purulent-exudate':/purulent exudate|Neutrophil/,'naegleria/perivascular-trophozoites':/perivascular space/,
  'naegleria/trophozoite':/Naegleria fowleri trophozoite/,'naegleria/hemorrhagic-necrosis':/cortex|perivascular space/,
  'naegleria/cortex-ihc':/necrotic cortex/,'naegleria/giemsa':/perivascular space/,
  'hsv/esophageal-ulcers':/Lumen/,'hsv/ulcer-margin':/exudate/,'hsv/multinucleated-cells':/Multinucleated infected cell/,
  'hsv/nuclear-inclusions':/ulcer margin|Infected/,'hsv/ulcer-base':/ulcer base|Neutrophil|exudate/,
  'hsv/esophagus-ihc':/ulcer margin|infected/i,'hsv/temporal-lobe':/White matter/,
  'hsv/necrotizing-encephalitis':/cortex/,'hsv/perivascular-lymphocytes':/perivascular space|Lymphocyte/,
  'hsv/neuronal-inclusions':/cortex/,'hsv/microglial-nodule':/microglial nodule/,'hsv/cortex-ihc':/cortex/
};
let count=0;
for(const c of cases)for(const s of c.stops){
  const part=fields[c.id+'/'+s.id];
  assert(part,c.id+' / '+s.id+' has no expected tissue');
  for(const sex of [0,1])for(const stain of new Set(['',s.stain||''])){
    use(c.id,stain,s.pl,sex);
    const q=at(s.x,s.y,Math.min(8,s.w/1150));
    assert.match(q.part,part,c.id+' / '+s.id);count++
  }
}
assert.equal(count/2,cases.reduce((n,c)=>n+c.stops.reduce((m,s)=>m+(s.stain?2:1),0),0));
// ---- the stains ----
const black=([r,g,b])=>r+g+b<190&&g<r+25,brown=([r,,b])=>r>b+22,blue=([r,g,b])=>b>r+70&&g>r+20,red=([r,g,b])=>r>g+90&&r>b+50;
// Label a grid in H&E, or in the stain itself where only that shows the
// organism, and give the share of each part that is positive.
function profile(id,pl,[x0,y0,x1,y1],n,stain,positive,own){
  const pts=[];
  use(id,own?stain:'',pl);
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){const x=x0+(x1-x0)*(i+0.37)/n,y=y0+(y1-y0)*(j+0.61)/n;pts.push([x,y,at(x,y).part])}
  E.setStain(stain);
  const out={};
  for(const [x,y,part] of pts){const k=out[part]||(out[part]={n:0,p:0});k.n++;if(positive(at(x,y).rgb))k.p++}
  return out
}
// Everything matching yes is positive. Nothing else is, apart from cells
// that touch an organism or blood, whose own brown is part of the tissue.
function only(what,p,yes,least,share=0.6,spare=/^(Blood|Capillary|Small vessel|Venule|Macrophage)$/){
  let n=0;
  for(const [k,v] of Object.entries(p)){
    if(yes.test(k)){n+=v.n;assert(v.p/v.n>share,what+' · '+k+' '+(v.p/v.n).toFixed(2))}
    else if(!spare.test(k)&&v.n>60)assert(v.p/v.n<0.17,what+' · '+k+' '+(v.p/v.n).toFixed(2))
  }
  assert(n>=least,what+' has only '+n+' positive points')
}
const antrum=[48.7,673.4,49.2,673.7],pit=/^Helicobacter pylori$/,ameba=/^Naegleria fowleri trophozoite$/,yeast=/^Histoplasma capsulatum$/;
only('H. pylori IHC',profile('hpylori',0,antrum,210,'hpylori',brown),pit,90);
only('Warthin–Starry',profile('hpylori',0,antrum,210,'warthin-starry',([r,g,b])=>r+g+b<300),pit,90,0.6,/^(Lymphocyte|Neutrophil|Blood|Capillary|H\. pylori gastritis · (plasma cell|neutrophil.*))$/);
only('Giemsa, stomach',profile('hpylori',0,antrum,210,'giemsa',blue),pit,90);
for(const box of [[-68,689.2,-67.9,689.3],[-89.97,618.95,-89.87,619.05]])
  only('GMS',profile('histoplasmosis',0,box,120,'gms',black),yeast,150);
only('GMS in necrosis',profile('histoplasmosis',0,[104.75,334.35,104.85,334.45],120,'gms',black,true),yeast,150);
for(const box of [[-68,689.2,-67.9,689.3],[104.75,334.35,104.85,334.45],[104.2,332.4,105.4,336.6]])
  for(const [k,v] of Object.entries(profile('histoplasmosis',0,box,110,'afb',red)))assert.equal(v.p,0,'AFB · '+k);
for(const [box,least] of [[[-60.08,93.58,-59.96,93.7],300],[[-60.2,94.8,-60,95],90],[[-52.95,128.2,-52.8,128.4],90]]){
  only('Naegleria IHC',profile('naegleria',1,box,130,'naegleria',brown),ameba,least);
  only('Giemsa, brain',profile('naegleria',1,box,130,'giemsa',blue),ameba,least,0.45)
}
only('HSV, esophagus',profile('hsv',0,[34.4,561.55,34.65,561.85],150,'hsv',brown),/nfected (squamous )?cell$/,900);
only('HSV, cortex',profile('hsv',0,[26.4,107,27.4,107.95],210,'hsv',brown),/^Neuron with viral inclusion$/,120);
// Each of these stains is quiet in the same field without its case.
for(const [stain,pl,x,y] of [['hpylori',0,48.95,673.5],['warthin-starry',0,48.95,673.5],['giemsa',0,48.95,673.5],['gms',0,-67.95,689.25],
    ['gms',0,104.8,334.4],['naegleria',1,-60.02,93.64],['giemsa',1,-60.02,93.64],['hsv',0,34.55,561.7],['hsv',0,27,107.5]]){
  use('',stain,pl);
  for(let j=0;j<40;j++)for(let i=0;i<40;i++){
    const q=at(x+(i-20)*0.0021,y+(j-20)*0.0021);
    // Silver also darkens nuclei. Look only at the lumen, where the rods would be.
    if(stain==='warthin-starry'){if(/pit$|Lumen|Mucus/.test(q.part))assert(q.rgb[0]+q.rgb[1]+q.rgb[2]>600,stain+' in Normal · '+q.part)}
    else if(q.part!=='Blood')assert(!(stain==='gms'?black:stain==='giemsa'?blue:brown)(q.rgb),stain+' in Normal · '+q.part)
  }
}
// ---- size and place of the organisms ----
// Whole profiles in a field, by area. Those that touch its border are left out.
function sizes(id,stain,pl,x,y,w,step,label){
  use(id,stain,pl);
  const n=Math.round(w/step),m=new Uint8Array(n*n),out=[];
  for(let j=0;j<n;j++)for(let i=0;i<n;i++)m[j*n+i]=label.test(E.identify(x*1000+(i-n/2)*step,y*1000+(j-n/2)*step,step).part)?1:0;
  for(let s=0;s<n*n;s++)if(m[s]===1){
    const q=[s];let a=0,edge=false;m[s]=2;
    while(q.length){const p=q.pop(),i=p%n,j=(p-i)/n;a++;
      if(!i||!j||i===n-1||j===n-1){edge=true;continue}
      for(const r of [p-1,p+1,p-n,p+n])if(m[r]===1){m[r]=2;q.push(r)}}
    if(!edge&&a*step*step>0.8)out.push(2*Math.sqrt(a*step*step/Math.PI))
  }
  return out.sort((a,b)=>a-b)
}
const mid=v=>v[v.length>>1];
{ // yeasts of 2 to 4 µm, amebae of about 8 to 15
  const y=sizes('histoplasmosis','gms',0,104.8,334.4,150,0.25,yeast),a=sizes('naegleria','',1,-60.02,93.64,130,0.3,ameba);
  assert(y.length>150&&mid(y)>2&&mid(y)<3.6,'yeasts '+y.length+', '+mid(y));
  assert(a.length>=9&&mid(a)>8&&mid(a)<15,'amebae '+a.length+', '+mid(a))
}
// Bacteria stay out of the epithelium. Wherever one lies, tissue begins
// within reach only as mucus or the surface of a cell.
use('hpylori');
let rods=0;
for(let x=48.4;x<49.6;x+=0.004)for(let y=673.35;y<673.75;y+=0.004)if(at(x,y).part==='Helicobacter pylori'){
  rods++;E.setPathology('');const q=at(x,y);
  assert(/^Stomach/.test(q.organ),q.organ);E.setPathology('hpylori')
}
assert(rods>60,'only '+rods+' points on bacteria');
// More infected neurons in the left temporal lobe than in the right.
{
  const infected=s=>{let n=0;for(let i=0;i<150;i++)for(let j=0;j<120;j++)if(at(s*(22+i*0.07),107+j*0.03,1).part==='Neuron with viral inclusion')n++;return n};
  use('hsv');const a=infected(1),b=infected(-1);
  assert(a>1.4*b&&b>0,'temporal lobes '+a+' and '+b)
}
// ---- what stays normal ----
const spared={
  hpylori:[[0,46,571,80,643,/^Stomach · (body|fundus|cardia)/],[0,-60,680,-35,705,/^Duodenum/]],
  histoplasmosis:[[0,-120,300,-70,360,/lung/i],[0,60,725,105,775,/idney/],[0,110,600,150,650,/pleen/]],
  naegleria:[[1,0,20,60,60,/Cerebrum/],[1,0,110,50,140,/Cerebell/],[1,-30,120,-10,130,/./]],
  hsv:[[0,16,86,36,97.9,/Cerebrum|ippocamp/],[0,-60,15,60,60,/Cerebrum/],[0,42,672,56,678,/^Stomach/]]
};
for(const [id,list] of Object.entries(spared))for(const [pl,x0,y0,x1,y1,organ] of list){
  let n=0;
  for(let j=0;j<70;j++)for(let i=0;i<70;i++){
    const x=x0+(x1-x0)*(i+0.4)/70,y=y0+(y1-y0)*(j+0.6)/70,px=[0.4,2,8,40][(i+j)&3];
    use('','',pl);const q=at(x,y,px);if(!organ.test(q.organ))continue;
    n++;E.setPathology(id);assert.deepEqual(at(x,y,px),q,id+' at '+x+', '+y)
  }
  assert(n>40,id+' has '+n+' points on '+organ)
}
// No case leaks into another section, or into Normal after it.
for(const c of cases)for(const s of c.stops){
  use('','',s.pl);const q=at(s.x,s.y);
  use(c.id,'',s.pl);const own=at(s.x,s.y);
  for(const other of cases)if(other!==c){use(other.id,'',s.pl);assert.deepEqual(at(s.x,s.y),q,other.id+' at '+c.id+' / '+s.id)}
  use(c.id,'',s.pl);assert.deepEqual(at(s.x,s.y),own);
  E.setPathology('');assert.deepEqual(at(s.x,s.y),q)
}
// ---- tiles ----
// A pixel may not depend on the tile it is drawn in.
const A=new Uint8ClampedArray(48*48*4),B=new Uint8ClampedArray(12*12*4);
for(const c of cases)for(const s of c.stops)for(const px of [0.25,1,3,9,30]){
  use(c.id,s.stain||'',s.pl);
  const x=Math.round(s.x*1000),y=Math.round(s.y*1000);
  E.renderTile(x-24*px,y-24*px,px,48,A);
  E.renderTile(x+3*px,y-9*px,px,12,B);
  for(let j=0;j<12;j++)assert.deepEqual(B.subarray(48*j,48*j+48),A.subarray(192*(15+j)+108,192*(15+j)+156),c.id+' / '+s.id+' at '+px)
}
console.log('Helicobacter, Histoplasma, Naegleria and herpes simplex passed for guided fields, stains, organism size and spared tissue.');
