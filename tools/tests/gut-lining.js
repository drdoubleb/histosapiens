// The lining of the gut varies from place to place. No two villi are alike, and the glands of Brunner stand in lobules, here close to the muscle and there further
// off. The same field comes out the same whatever was drawn before it: a measure left over from the last villus once cut trophozoites of Giardia in half.
const assert=require('node:assert/strict'),{engine,BUILD}=require('../lib.js');
const E=engine(process.env.ENGINE||BUILD);
// The throat shares its epithelium with the esophagus. Once the esophagus had been drawn, the throat took on its papillae.
const throat=()=>[-7.49,-5.79,1.01].map(x=>E.identify(x*1000,206330,6)),before=throat();
assert.equal(E.identify(28210,549730,1).organ,'Esophagus');
assert.deepEqual(throat(),before,'the throat changes once the esophagus has been drawn');
// The separate pieces of a tissue in a field, each a list of points on a grid, and whether it runs out of the field. (named: what each point of the grid is called, kept from one tissue to the next)
function pieces(x,y,w,step,px,part,named=[]){
  const n=Math.round(w/step),on=new Uint8Array(n*n),seen=new Uint8Array(n*n),out=[],at=p=>[x+(p%n-n/2)*step,y+((p-p%n)/n-n/2)*step];
  for(let p=0;p<n*n;p++)if(part.test(named[p]??=E.identify(...at(p),px).part))on[p]=1;
  for(let q=0;q<n*n;q++)if(on[q]&&!seen[q]){
    const list=[q];let edge=false;seen[q]=1;
    for(let k=0;k<list.length;k++){
      const p=list[k],X=p%n,Y=(p-X)/n;
      if(!X||!Y||X===n-1||Y===n-1)edge=true;
      for(const [a,b] of [[1,0],[-1,0],[0,1],[0,-1]]){
        const u=X+a,v=Y+b,c=v*n+u;
        if(u>=0&&v>=0&&u<n&&v<n&&on[c]&&!seen[c]){seen[c]=1;list.push(c)}}}
    out.push({edge,at:list.map(at)})}
  return out
}
// Whole profiles of villi or crypts in a field: how long and how wide they are, um
const profiles=(x,y,w,part,named)=>pieces(x,y,w,6,1,part,named).filter(p=>!p.edge).map(p=>{
  const X=p.at.map(a=>a[0]),Y=p.at.map(a=>a[1]),long=Math.hypot(Math.max(...X)-Math.min(...X),Math.max(...Y)-Math.min(...Y));
  return {long,wide:p.at.length*36/long}}).filter(v=>v.long>90);
const spread=v=>{const m=v.reduce((a,b)=>a+b)/v.length;return Math.sqrt(v.reduce((a,b)=>a+(b-m)**2,0)/v.length)/m};
const seen=[],ratios=[],middle=a=>a.sort((p,q)=>p-q)[a.length>>1];
// (Before the villi were given shapes of their own the spreads were 8 and 4% in the duodenum and 9 and 9% in the ileum.)
// The last two: how many times as long as the crypts the villi are, at least and at most. (Measured so, they were once 2.6 times as long in the duodenum and in the jejunum.)
for(const [name,x,y,l,w,low,high] of [['duodenum',-48500,694200,0.15,0.13,2.9,3.9],['jejunum',-3000,774600,0.15,0.13,3,4.2],['ileum',-100350,812300,0.115,0.15,1.1,1.9]]){
  const named=[],v=profiles(x,y,2600,/^(Villus|Lacteal)/,named),c=profiles(x,y,2600,/^(Crypt of|Paneth)/,named).map(q=>q.long).filter(q=>q>120);
  const long=spread(v.map(q=>q.long)),wide=spread(v.map(q=>q.wide));
  seen.push(name+' '+(100*long).toFixed(0)+'/'+(100*wide).toFixed(0)+'%');
  assert(v.length>7,name+': too few whole villi, '+v.length);
  assert(long>l,name+': villi of one length, spread '+long.toFixed(3));
  assert(wide>w,name+': villi of one width, spread '+wide.toFixed(3));
  const ratio=middle(v.map(q=>q.long))/middle(c);
  ratios.push(name+' '+ratio.toFixed(1));
  assert(c.length>7&&ratio>low&&ratio<high,name+': villi '+ratio.toFixed(2)+' times as long as the crypts')}
// Each villus is whole. Its core never meets the lumen without the epithelium between them, where the wall tilts out of the plane, bends, or ends at another.
let cores=0,seed=11;
const rnd=()=>{seed=seed+0x6D2B79F5|0;let t=Math.imul(seed^seed>>>15,1|seed);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296};
for(const [plane,x,y,w] of [[0,39200,715800,2600],[0,33500,715200,3000],[0,36600,708300,2600],[0,-40900,713200,3000],[0,-43000,708600,2400],[0,-47400,695100,2400],[1,-27500,682200,3000],[1,-27000,693300,3000]]){
  E.setPlane(plane);
  for(let k=0;k<9000;k++){
    const X=x+(rnd()-0.5)*w,Y=y+(rnd()-0.5)*w;
    if(!/^(Villus core|Villus capillary|Lacteal)$/.test(E.identify(X,Y,1).part))continue;
    cores++;
    for(const [a,b] of [[10,0],[-10,0],[0,10],[0,-10]])assert.notEqual(E.identify(X+a,Y+b,1).part,'Lumen','a villus is cut across at '+X.toFixed(0)+', '+Y.toFixed(0))}}
E.setPlane(0);
// Nor does a crypt or the surface lie bare where two linings meet: both end between two crypts. Six places where segments of the colon join, the mouth of the appendix, the lips of
// the pylorus, and both walls where the duodenum passes into the jejunum. (The crypts there were once cut flat along the line between them.)
let lumens=0;
for(const [x,y] of [[-134000,715875],[-114005,716300],[116503,690263],[135499,689885],[115510,814567],[134501,815125],[-110900,827950],[-112450,830500],[25945,664050],[30314,673120],[21974,715890],[30026,719910]])
  for(let k=0;k<9000;k++){
    const X=x+(rnd()-0.5)*1100,Y=y+(rnd()-0.5)*700;
    if(!/^(Crypt lumen|Lumen)$/.test(E.identify(X,Y,1).part))continue;
    lumens++;
    for(const [a,b] of [[10,0],[-10,0],[0,10],[0,-10]])
      assert(!/^(Lamina propria|Muscularis mucosae|Lymphocyte|Plasma cell)$/.test(E.identify(X+a,Y+b,1).part),'the lining is bare at '+X.toFixed(0)+', '+Y.toFixed(0))}
// Villi stand all the way round the flexure between the two. (For a centimetre the lining was once flat there, as it is in celiac disease.) From the middle of the lumen outwards, and
// back to the fold inside the turn, the tissue met first in any stretch of 1.4 mm stands well above the muscularis mucosae.
for(const [name,away,step] of [['outer wall',1,1.5],['inner fold',-1,5]]){
  const tall=[];
  for(let a=195;a<330;a+=step){
    const c=Math.cos(a*Math.PI/180),s=Math.sin(a*Math.PI/180);let top=-1,r=6200,p;
    for(;r>0&&r<12000;r+=12*away){
      p=E.identify(31550+r*c,720670+r*s,1).part;
      if(top<0&&p!=='Lumen')top=r;
      if(p==='Muscularis mucosae')break}
    assert.equal(p,'Muscularis mucosae',name+' of the flexure at '+a);
    tall.push(Math.abs(r-top))}
  for(let i=0;i+5<=tall.length;i++)assert(Math.max(...tall.slice(i,i+5))>600,'no villi on the '+name+' of the flexure at '+(195+i*step)+': '+tall.slice(i,i+5))}
// From farther off villi are still told apart where the jejunum turns out of the section, as they are everywhere else. (They once dissolved there into an even veil.)
let empty=0,veil=0;
for(let k=0;k<40000;k++){
  const X=30000+rnd()*15000,Y=709000+rnd()*31000,q=E.identify(X,Y,1);
  if(q.organ!=='Jejunum'||q.part!=='Lumen')continue;
  empty++;if(E.identify(X,Y,18).rgb[1]<232)veil++}
assert(empty>5000&&veil<0.03*empty,'a veil over '+(100*veil/empty).toFixed(1)+'% of the lumen of the jejunum');
// From the muscle of the second part inwards to the first gland: loose tissue of uneven width.
const free=[];
for(let y=687000;y<703000;y+=400){
  let x=-53000,at=0;
  for(;x<-46000;x+=12){
    const p=E.identify(x,y,1).part;
    if(p==='Muscularis propria')at=x;
    else if(at&&p==='Brunner glands')break}
  if(at&&x<-46000)free.push(x-at)}
free.sort((a,b)=>a-b);
const near=free[free.length>>3],far=free[free.length-1-(free.length>>3)];
assert(free.length>30,'too few places with glands over the muscle, '+free.length);
assert(near<140&&far>220,'the glands end at one depth, '+near+' to '+far+' um from the muscle');
// The lymphocytes of each dome lie in its lymphoid tissue and not beside it, at either edge. (A follicle beside the middle of its dome once pulled them along.)
let least=1,domes=0;
for(const [name,x,y,w,ax,ay] of [['appendix',-97900,845800,3000,0.44,0.9],['ileum',-98300,806200,4200,0.9,0.44]])
  for(const dome of pieces(x,y,w,5,0.5,/^Subepithelial dome/)){
    if(dome.edge||dome.at.length<1400)continue;
    domes++;
    for(const k of [-30,30]){
      let n=0,more=0;
      for(const [X,Y] of dome.at){
        const q=E.identify(X+k*ax,Y+k*ay,0.5);
        if(q.part==='Lamina propria'){n++;more+=(E.identify(X,Y,0.5).rgb[0]<125)-(q.rgb[0]<125)}}
      assert(n>150,name+': too few places at the edge of a dome, '+n);
      least=Math.min(least,more/n);
      assert(more/n>0.035,name+': the lymphocytes lie beside the dome at '+dome.at[0].map(v=>v.toFixed(0))+', '+(more/n).toFixed(3))}}
assert(domes>3,'too few domes, '+domes);
// The polyp on a stalk. Its core is the submucosa of the wall, and the muscularis mucosae turns up on either side of it.
E.setPathology('adenoma');
const names=(n,at)=>{const o=[];for(let k=0;k<n;k++){const p=E.identify(...at(k),1).part;if(p!==o[o.length-1])o.push(p)}return o};
const core=names(900,k=>{const v=k*3-900;return [119880+v,745210-0.081*v]});
assert(!core.includes('Muscularis mucosae')&&core.includes('Submucosa')&&core.some(p=>p.endsWith('fibrovascular stalk')),'the stalk is closed off from the wall: '+core);
for(const x of [120400,121000,121600]){
  const across=names(1000,k=>[x,744200+2*k]).filter(p=>/^Muscularis|stalk$/.test(p)).filter((p,i,a)=>p!==a[i-1]);
  assert(across.length===3&&across[0]==='Muscularis mucosae'&&across[2]===across[0],'the muscularis mucosae of the stalk at '+x+': '+across)}
E.setPathology('');
// Draw a field from its first tile to its last, then backwards with a tile from elsewhere before each. Every pixel must be the same.
const T=64,A=new Uint8ClampedArray(T*T*4),B=new Uint8ClampedArray(T*T*4);
let fields=0;
function anyOrder(plane,id,stain,x,y,px,n=5){
  E.setPlane(plane);E.setPathology(id);E.setStain(stain);
  const at=(i,j,t)=>E.renderTile(x*1000+(i-n/2)*T*px,y*1000+(j-n/2)*T*px,px,T,t),first=[];
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){at(i,j,A);first.push(A.slice())}
  for(let k=n*n-1;k>=0;k--){
    const i=k%n,j=(k-i)/n;
    at((i+3)%n+0.31,(j+2)%n+0.17,B);at(i,j,B);
    for(let q=0;q<B.length;q++)if(B[q]!==first[k][q]){
      const u=(q>>2)%T,v=(q>>2)/T|0,X=x*1000+((i-n/2)*T+u+0.5)*px,Y=y*1000+((j-n/2)*T+v+0.5)*px;
      assert.fail((id||'normal')+' '+E.identify(X,Y,px).part+' at '+X.toFixed(1)+', '+Y.toFixed(1)+' depends on what was drawn before it')}}
  fields++
}
for(const px of [0.7,2.5]){
  anyOrder(0,'','',-48.6,693.9,px);anyOrder(0,'','',38.9,807.5,px);anyOrder(0,'','',-43.3,708.8,px);   // (the papilla, where villi grow short)
  anyOrder(0,'','',-110.9,804,px);anyOrder(0,'','',-115.2,760,px);anyOrder(0,'','',49,673.9,px);anyOrder(1,'','',-7.45,431.8,px);
  anyOrder(0,'','beta-catenin',-49.4,693.6,px);anyOrder(0,'gastrinoma','',px<1?10.85:12,667.6,px);anyOrder(1,'','',-22.5,692.5,px);
  anyOrder(0,'','',22.2,716,px);anyOrder(0,'','',29.8,719.6,px);anyOrder(0,'','',33.9,721.2,px);anyOrder(0,'','',41.4,718.6,px);anyOrder(0,'','',-115.9,806,px);   // (both walls of the flexure, the jejunum as it leaves the plane, a lip of the valve)
  anyOrder(0,'','',116.4,690.28,px);anyOrder(0,'','',25.95,664.05,px);   // (two segments of the colon, and the pylorus)
  anyOrder(0,'adenoma','',122.4,745.2,px);anyOrder(0,'celiac','cd3',-47.8,694.85,px);anyOrder(0,'giardia','giemsa',-47.24,695.1,px);anyOrder(0,'crohn','',-100.4,812.35,px)}
console.log('Gut lining: spread of villous length/width '+seen.join(', ')+'. Villi to crypts '+ratios.join(', ')+'. '+cores+' points in the cores of villi, none beside the lumen, and no bare stroma beside '+lumens+' points in the lumen at twelve joins. Loose tissue under the glands of Brunner '+near+' to '+far+' um. At the edges of '+domes+' domes nuclei cover at least '+(100*least).toFixed(0)+'% more within than without. '+fields+' fields the same in any order.')
