// The nuclei in the wall of a small artery cut across lie along the wall, but not in step. Finds every nucleus of the coat by its color and measures how far it
// leans from the circle, how uneven the gaps are in the outermost row, and how many have another right behind them in the sector where that is most common.
// Then looks at small vessels beside glands and lymphoid tissue: each is there as a whole, or not at all. One of them lay
// at a step in the muscularis mucosae of the esophagus, which is now a single layer.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const VESSELS=[   // site, plane, middle (mm), inner and outer radius of the coat (um)
  ['ovary',0,-43.672,841.784,71,110],['duodenum',0,-50.496,711.976,44,72],['esophagus',1,-8.524,456.852,44,72],
  ['kidney, arcuate',0,-99.519,734.37,82,113],['kidney, arcuate',0,-99.688,735.596,76,105],
  ['lung, right',0,-65.232,532.724,215,251],['lung, left',0,-49.28,333.6,215,251]];
function nuclei([,plane,X,Y,r0,r1]){
  E.setPlane(plane);
  const p=0.5,w=2*Math.ceil((r1+3)/p),dark=new Uint8Array(w*w),found=[];
  for(let j=0;j<w;j++)for(let i=0;i<w;i++){
    const x=(i-w/2)*p,y=(j-w/2)*p,r=Math.hypot(x,y);if(r<r0||r>r1)continue;
    const q=E.identify(X*1000+x,Y*1000+y,p);if(q.rgb[0]<140&&!/cyte|phil|Platelet/.test(q.part))dark[j*w+i]=1}
  for(let s=0;s<w*w;s++)if(dark[s]===1){
    const queue=[s],P=[];dark[s]=2;
    while(queue.length){const k=queue.pop(),i=k%w,j=(k-i)/w;P.push([(i-w/2)*p,(j-w/2)*p]);for(const t of [k-1,k+1,k-w,k+w])if(dark[t]===1){dark[t]=2;queue.push(t)}}
    if(P.length<20)continue;
    let x=0,y=0,a=0,b=0,c=0;for(const [u,v] of P){x+=u/P.length;y+=v/P.length}for(const [u,v] of P){a+=(u-x)**2;b+=(u-x)*(v-y);c+=(v-y)**2}
    const d=Math.hypot(a-c,2*b),angle=Math.atan2(y,x),lean=(0.5*Math.atan2(2*b,a-c)-angle)*180/Math.PI;
    found.push({r:Math.hypot(x,y),angle,long:a+c+d>2.9*(a+c-d),lean:Math.abs(((lean%180)+180)%180-90)})}
  return found
}
const spread=v=>{const m=v.reduce((a,b)=>a+b,0)/v.length;return Math.sqrt(v.reduce((s,a)=>s+(a-m)**2,0)/v.length)/m};
let total=0,uneven=0,behind=0;const leans=[];
for(const vessel of VESSELS){
  const L=nuclei(vessel),outer=vessel[5],lean=L.filter(o=>o.long).map(o=>o.lean).sort((a,b)=>a-b);
  assert(L.length>60,vessel[0]+' has '+L.length+' nuclei');
  assert(lean[lean.length>>1]<4&&lean[Math.floor(0.95*lean.length)]<11,vessel[0]+': nuclei lean '+lean[Math.floor(0.95*lean.length)].toFixed(1)+' degrees');
  const row=L.filter(o=>o.r>outer-6.2).map(o=>o.angle).sort((a,b)=>a-b),gaps=row.map((t,i)=>i?t-row[i-1]:t-row[row.length-1]+2*Math.PI);
  uneven+=spread(gaps)/VESSELS.length;
  const sector=Array.from({length:10},()=>[0,0]);
  for(const o of L){
    if(o.r>outer-7)continue;
    const s=sector[Math.floor((o.angle/Math.PI+1)*5)%10];s[0]++;
    if(L.some(v=>v.r>o.r+3.4&&v.r<o.r+7.6&&Math.abs(Math.sin(v.angle-o.angle))*o.r<3&&Math.cos(v.angle-o.angle)>0))s[1]++}
  behind+=Math.max(...sector.filter(s=>s[0]>4).map(s=>s[1]/s[0]))/VESSELS.length;
  total+=L.length;leans.push(...lean)
}
assert(uneven>0.40,'gaps in the outer row vary by '+uneven.toFixed(2));
assert(behind<0.52,'nuclei stand one behind another: '+behind.toFixed(2));
leans.sort((a,b)=>a-b);
const WHOLE=[   // site, middle (mm), radius (um)
    ['esophagus',-2.897,375.369,59],['esophagus',-9.554,367.471,71],['nasopharynx',-14.675,145.334,56],['pharyngeal tonsil',-14.297,138.119,71],['upper border of the lingual tonsil',-30.311,177.464,43]],
  NONE=[['appendix',0,0,-94.76,862.039],['ileum',0,0,-104.472,810.782],['lingual tonsil',1,0,-31.22,195.72],['lower esophagus',0,0,26.938,552.615],['bladder',1,0,-50.506,889.594],['duodenum',1,1,-27.865,694.007]],
  vessel=/arteriole|venule|vessel/i;   // (follicles, the tonsil and the folds of the wall used to cut these)
E.setPlane(1);
for(const [site,X,Y,R] of WHOLE)for(let k=0;k<48;k++){
  const a=k/24*Math.PI,q=E.identify(X*1000+(R-4)*Math.cos(a),Y*1000+(R-4)*Math.sin(a),1);
  assert.match(q.part,vessel,`the vessel in the ${site} is covered by ${q.part}`)}
for(const [site,plane,sex,X,Y] of NONE){E.setSex(sex);E.setPlane(plane);for(let k=0;k<900;k++){const q=E.identify(X*1000+(k%30-15)*5,Y*1000+((k/30|0)-15)*5,1);assert.doesNotMatch(q.part,vessel,'half a vessel in the '+site)}}
// The muscularis mucosae at the turn of the lower esophagus is one layer. Crossing the wall every 80 um, it is met each time, and never much deeper than before.
E.setSex(0);E.setPlane(0);
let last=null;
for(let k=-10;k<=12;k++){
  let at=null;
  for(let t=-0.3;t<0.3&&at===null;t+=0.004)if(E.identify((26.938+0.048*k+0.78*t)*1000,(552.615+0.06*k-0.62*t)*1000,1).part==='Muscularis mucosae')at=t;
  assert(at!==null,'the muscularis mucosae of the lower esophagus is interrupted');
  assert(last===null||Math.abs(at-last)<0.045,'the muscularis mucosae of the lower esophagus has a step of '+(1000*Math.abs(at-last)).toFixed(0)+' um');
  last=at}
console.log(`${total} nuclei in seven small arteries follow the wall, 95% within ${leans[Math.floor(0.95*leans.length)].toFixed(0)} degrees, with uneven gaps (${uneven.toFixed(2)}) and no stacks (${behind.toFixed(2)}). Vessels beside glands, follicles and folds are whole.`);
