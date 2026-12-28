// Infarcts of three ages and global ischemia. In an infarct every neuron of the territory dies and none beyond it. In global ischemia the loss depends on the
// kind of neuron. The molecular layer outlives the cortex below it, and the swelling, the clot, the embolus and the cavity belong each to its own stage.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.5)=>E.identify(x*1000,y*1000,px),use=(id,stain='')=>{E.setPathology(id);E.setStain(stain)};
const RED='Eosinophilic neuron',neuron=/^(Pyramidal neuron|Neuron)$|pyramidal neuron$/;
function count([x0,y0,x1,y1],n,of){const c={};for(let j=0;j<n;j++)for(let i=0;i<n;i++){const k=of(at(x0+(x1-x0)*(i+0.37)/n,y0+(y1-y0)*(j+0.61)/n));if(k)c[k]=(c[k]||0)+1}return c}
const cells=q=>q.part===RED?'dead':neuron.test(q.part)?'alive':null;
const dead=(id,box,n=260)=>{use(id);const c=count(box,n,cells);assert((c.dead||0)+(c.alive||0)>120,id+' has few neurons in '+box);return (c.dead||0)/((c.dead||0)+(c.alive||0))};
// ---- global ischemia ----
const CA1=[29.2,102.1,29.9,102.7],CA2=[28.3,98.2,28.9,98.7],away=[61.9,75.6,62.8,76.5],border=[-31.5,21.7,-30.7,22.5];
{const a=dead('global-ischemia',CA1),b=dead('global-ischemia',CA2),c=dead('global-ischemia',away),d=dead('global-ischemia',border);
  assert(a>0.8&&b<0.2,'CA1 '+a+', CA2 '+b);assert(c>0.12&&c<0.65&&d>0.75,'cortex '+c+', border zone '+d);
  for(const box of [CA1,away])assert.equal(dead('',box),0);
  // On the other side of the brain CA1 is lost as well.
  assert(dead('global-ischemia',[-29.9,102.1,-29.2,102.7])>0.8)}
{ // Three Purkinje cells in four. The granule cells of the cerebellum and of the dentate gyrus stay.
  const purkinje=q=>/Purkinje cell$/.test(q.part)?q.part:null;use('global-ischemia');const c=count([42.6,122.4,45.6,124.4],620,purkinje);
  const d=c['Eosinophilic Purkinje cell']||0,l=c['Purkinje cell']||0;assert(d>1.2*l&&l>0,'Purkinje cells '+JSON.stringify(c));
  for(const [x,y] of [[25.5,100.9],[44.2,123.6],[25.45,100.88]])for(const px of [0.5,4]){use('global-ischemia');const a=at(x,y,px);use('');assert.deepEqual(a,at(x,y,px))}}
// ---- the territory ----
assert(dead('acute-infarct',away)>0.93,'the infarct spares neurons');
assert.equal(dead('acute-infarct',[49.8,56.4,50.8,57.2]),0,'neurons die outside the infarct');
const spared=[[27,76],[-27,76],[9,78],[-62,76],[-45.95,78.6],[37.8,77],[44,122],[25,101],[53,46],[50,99],[-31,22]];
for(const id of ['acute-infarct','subacute-infarct','old-infarct'])for(const [x,y] of spared)for(const px of [0.5,4,32]){
  use(id);const a=at(x,y,px);use('');assert.deepEqual(a,at(x,y,px),id+' at '+x+', '+y)}
// From the crown of a gyrus down: pia, a strip that survives, then the stage.
const below={'acute-infarct':/Acute infarct · pale cortex|Eosinophilic neuron|Neutrophil/,'subacute-infarct':/Subacute infarct · (foamy macrophage|fluid|debris|new capillary)/,'old-infarct':/Old infarct · (cavity|strand|foamy macrophage|hemosiderin)|Fibrous astrocyte/};
for(const [id,part] of Object.entries(below)){
  use(id);let strip=0,deep=0,n=0;
  for(let y=75.2;y<77;y+=0.012){
    let x=65;while(!/^Pia/.test(at(x,y).part)&&x>62.5)x-=0.004;   // (in from the subarachnoid space)
    const outer=at(x-0.08,y).part,inner=at(x-0.9,y).part;n++;
    if(/foamy macrophage|fluid|debris|cavity|strand/.test(outer))strip++;
    if(part.test(inner))deep++}
  assert(strip<0.02*n,id+' reaches the molecular layer '+strip+'/'+n);assert(deep>0.8*n,id+' '+deep+'/'+n)}
// ---- swelling ----
// After two days the sulci of the territory are slits and the space over its crowns is narrower. Later they are as wide as in Normal.
{const across=(id,x0,y0,x1,y1)=>{ // mm between the two banks of a sulcus, along a line through it
    use(id);const l=Math.hypot(x1-x0,y1-y0),n=Math.round(l/0.004);let last=0,gap=0;
    for(let k=0;k<=n;k++)if(at(x0+(x1-x0)*k/n,y0+(y1-y0)*k/n).part==='Pia mater'){if(last)gap=Math.max(gap,(k-last)*l/n);last=k}
    return gap};
  for(const line of [[61,81.5,61,87],[56,72,56,78],[59.5,59,56.5,55.5]]){
    const normal=across('',...line),acute=across('acute-infarct',...line);
    assert(normal>0.9&&acute>0.15&&acute<0.35*normal,'sulcus at '+line+': '+normal+' mm, swollen '+acute);
    for(const id of ['subacute-infarct','old-infarct'])assert(Math.abs(across(id,...line)-normal)<0.01,id+' at '+line)}
  const crown=id=>{use(id);let pia=0;for(let x=63;x<67;x+=0.004){const q=at(x,76);if(q.part==='Pia mater')pia=x;if(q.organ==='Dura mater')return x-pia}},a=crown(''),b=crown('acute-infarct');
  assert(b>0.5&&b<0.75*a,'space over the crown '+a+', swollen '+b);
  // The vessels of the cortex have moved with the pia, and are as many and as small as before.
  const vessels=id=>{use(id);let n=0,v=0;for(let x=53;x<65;x+=0.021)for(let y=60;y<92;y+=0.037){const q=at(x,y,1.5);if(q.organ!=='Cerebrum')continue;n++;if(/Cortical (arteriole|venule)/.test(q.part))v++}return v/n},c=vessels(''),d=vessels('acute-infarct');
  assert(d>0.5*c&&d<1.7*c,'share of cortical vessels '+c+', swollen '+d)}
// ---- macrophages ----
{use('subacute-infarct','cd163');let n=0,brown=0,other=0,off=0;
  for(let i=0;i<220;i++)for(let j=0;j<220;j++){const q=at(62.4+i*0.0018,75.8+j*0.0018),b=q.rgb[0]>q.rgb[2]+22;if(q.part.endsWith('foamy macrophage')){n++;if(b)brown++}else{off++;if(b)other++}}
  assert(n>4000&&brown/n>0.45&&other/off<0.02,'CD163 '+[n,brown,off,other]);
  use('','cd163');for(let i=0;i<60;i++){const q=at(62.4+i*0.007,75.9);assert(q.rgb[0]<q.rgb[2]+22,'CD163 in Normal')}}
{use('old-infarct');const c=count([54,72,60,79],240,q=>/Old infarct/.test(q.part)?q.part:'other');assert(c['Old infarct · cavity']>0.8*(240*240-c.other)&&c['Old infarct · strand']>300,'cavity '+JSON.stringify(c))}
// ---- the clot and the embolus ----
const artery=(id)=>{use(id);return count([45.3,78.2,46.6,79.5],170,q=>q.organ==='Middle cerebral artery'?q.part:null)};
assert.deepEqual(Object.keys(artery('')).filter(k=>/mbolus/.test(k)),[]);
{const a=artery('acute-infarct'),s=artery('subacute-infarct'),o=artery('old-infarct');
  assert(a['Embolus · red cells']>4000&&a['Embolus · platelets and fibrin']>4000&&!a['Embolus · granulation tissue'],JSON.stringify(a));
  assert(s['Embolus · granulation tissue']>6000&&s['Embolus · new capillary']>150,JSON.stringify(s));
  assert(o['Recanalized embolus · fibrous tissue']>12000&&(o.Blood||0)+(o.Leukocyte||0)>1500,JSON.stringify(o))}
// The walls of the new channels: muscle nuclei lie along the wall, thick on one side and thin on another, at every depth, and the endothelium is unevenly spaced.
{use('old-infarct');const cx=45.695,cy=78.71,w=460,m=new Uint8Array(w*w),lumen=new Uint8Array(w*w);
  for(let j=0;j<w;j++)for(let i=0;i<w;i++){const q=at(cx+(i-w/2)*0.001,cy+(j-w/2)*0.001,0.7);if(q.part==='Recanalized embolus · channel'){if(q.rgb[0]<140)m[j*w+i]=1}else if(!/fibrous|hemosiderin/.test(q.part))lumen[j*w+i]=1}
  const muscle=new Array(12).fill(0),lining=[],lean=[];
  for(let s=0;s<w*w;s++)if(m[s]===1){
    const q=[s],P=[];m[s]=2;let X=0,Y=0,n=0;while(q.length){const p=q.pop(),i=p%w,j=(p-i)/w;P.push([i-w/2,j-w/2]);X+=i;Y+=j;n++;for(const r of [p-1,p+1,p-w,p+w])if(m[r]===1){m[r]=2;q.push(r)}}
    if(n<6)continue;X=X/n-w/2;Y=Y/n-w/2;let near=99,out=0;
    for(let b=-40;b<=40;b++)for(let a=-40;a<=40;a++)if(lumen[Math.round(Y+w/2+b)*w+Math.round(X+w/2+a)]){const f=Math.hypot(a,b);if(f<near){near=f;out=Math.atan2(b,a)}}
    const t=Math.atan2(Y,X);if(near<4)lining.push(t);else{
      muscle[Math.floor((t/Math.PI+1)*6)%12]++;
      let a=0,b=0,c=0;for(const [u,v] of P){a+=(u-X)**2;b+=(u-X)*(v-Y);c+=(v-Y)**2}   // the long axis of the nucleus, against the way to the lumen
      const d=Math.hypot(a-c,2*b),e=(0.5*Math.atan2(2*b,a-c)-out)*180/Math.PI;if(near<30&&a+c+d>2.9*(a+c-d))lean.push(Math.abs(((e%180)+180)%180-90))}}
  lining.sort((a,b)=>a-b);lean.sort((a,b)=>a-b);
  const gaps=lining.map((t,i)=>(i?t-lining[i-1]:t-lining[lining.length-1]+2*Math.PI)),mean=2*Math.PI/gaps.length,cv=Math.sqrt(gaps.reduce((a,g)=>a+(g-mean)**2,0)/gaps.length)/mean;
  assert(lining.length>25&&cv>0.3,'endothelial nuclei '+lining.length+', spacing '+cv);
  assert(Math.max(...muscle)>=5&&Math.min(...muscle)<=2,'muscle nuclei round the channel '+muscle);
  assert(lean.length>25&&lean[lean.length>>1]<7&&lean[Math.floor(0.9*lean.length)]<15,'nuclei lean from the wall by '+lean.map(v=>v.toFixed(0)).join(' '));}
for(const [id,yes] of [['',false],['athero',false],['acute-infarct',true],['subacute-infarct',false],['old-infarct',false]]){use(id);
  assert.equal(at(42.0,221.8).part.startsWith('Carotid thrombus'),yes,id+' carotid');assert.equal(at(42.75,222.45).part.startsWith('Carotid thrombus'),yes,id+' cap')}
// The right carotid artery and its middle cerebral artery stay open.
for(const [x,y] of [[-42.0,221.8],[-45.95,78.6]]){use('acute-infarct');assert.match(at(x,y).part,/Blood|cyte|Platelet|Neutrophil/)}
console.log('Cerebral infarcts and global ischemia passed for neuronal loss by region, the surviving strip, swelling, three stages of the embolus, CD163 and spared brain.');
