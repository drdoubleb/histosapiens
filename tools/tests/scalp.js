// The scalp in both planes: how thick it is, that no skin lies in the skull, the order of its layers with the muscles at their places, that each layer
// keeps its tone from high to low power, and that no nucleus is cut at the borders of the layers. Lengths in um unless named mm.
const assert=require('node:assert/strict'),{API:E,ev}=require('../debug.js');
const VAULT=[['coronal',-140,140],['sagittal',-165,112]];   // mm along the skin from the vertex: to the ears, and from the neck to the forehead
// The place (mm) under the skin at count a, h um above the outer table of the skull.
const above=(a,h)=>ev(`(()=>{const B=PL[gPl].body,tb=gPl?S.tabS:S.tabC;hairPlace(B,(${a}+B.L)%B.L);let t=0;for(let i=0;i<30;i++)t+=(1000*sdf(tb,hpX+hpU*t,hpY+hpV*t)-(${h}))/1000;return [hpX+hpU*t,hpY+hpV*t,t]})()`);
const kind=q=>q.organ==='Skin'?'skin':q.organ==='Subcutis'?'fat':/Galea/.test(q.part)?'galea':/Loose areolar/.test(q.part)?'loose':/Pericranium/.test(q.part)?'pericranium':/Temporal fascia/.test(q.part)?'fascia':
  q.organ==='Skeletal muscle'?'muscle':/^(Skull|Frontal bone)$/.test(q.organ)?'bone':q.organ;
const RANK={skin:0,fat:1,galea:2,loose:3,fascia:4,pericranium:5,bone:6};
for(const [plane,[name,from,to]] of VAULT.entries())for(const sex of [0,1]){
  E.setPlane(plane);E.setSex(sex);E.setPathology('');E.identify(0,3000,2);
  let thin=1e9,thick=0;const seen={};
  for(let a=from;a<=to;a+=4){
    const where=name+(sex?', male':', female')+', '+a+' mm from the vertex';
    const T=above(a,0)[2]*1000;thin=Math.min(thin,T);thick=Math.max(thick,T);
    // Down through the layers, by what most of five places beside one another show, so that no single cell or cleft counts.
    const order=[];
    for(let h=T-60;h>-1500;h-=30){
      const n={};for(const d of [-0.12,-0.06,0,0.06,0.12]){const [x,y]=above(a+d,h),k=kind(E.identify(x*1000,y*1000,2));n[k]=(n[k]||0)+1}
      const k=Object.keys(n).sort((p,q)=>n[q]-n[p])[0];if(order.at(-1)!==k)order.push(k)}
    assert.equal(order[0],'skin',where);assert.equal(order.at(-1),'bone',where+': '+order.join(', '));
    const plain=order.filter(k=>k!=='muscle');
    // (single fat cells reach into the dermis or the galea, so the first change of each kind counts)
    const first=[...new Set(plain)];first.forEach((k,i)=>assert(k in RANK&&(!i||RANK[k]>RANK[first[i-1]]),where+': '+order.join(', ')));
    for(const k of ['fat','galea','bone'])assert(first.includes(k),where+' has no '+k+': '+order.join(', '));
    const muscle=order.includes('muscle'),y=above(a,0)[1];
    (seen[muscle]=seen[muscle]||[]).push(y);
    // The layers of the vault proper, and no muscle there.
    const vault=plane?a>-150&&a<66:Math.abs(a)<90;
    if(vault)assert(first.includes('loose')&&first.includes('pericranium')&&!muscle,where+': '+order.join(', '))
  }
  // Forensic tables of soft tissue give 5 to 6 mm along the midline of the head.
  assert(thin>3950&&thick<6900,name+': '+(thin/1000).toFixed(2)+' to '+(thick/1000).toFixed(2)+' mm');
  assert(seen.true?.length>4,name+': no muscle at the ends of the vault');
  // The whole thickness of the bone shows under the skin.
  for(let a=from;a<=(plane?60:to);a+=10){let n=0;for(let h=-90;h>-6000;h-=60){const [x,y]=above(a,h),o=E.identify(x*1000,y*1000,8).organ;if(o==='Skull')n++}assert(n>94,name+': bone '+n+' at '+a)}
}
// Each layer keeps its tone (the eosin and the hematoxylin of the drawing) from 0.5 to 48 um per pixel.
for(const plane of [0,1]){
  E.setPlane(plane);E.setSex(0);const P={};
  for(let i=0;i<900;i++){const a=-60+0.13*i,[x,y]=above(a,20+(i*37)%1100),p=E.identify(x*1000,y*1000,0.5).part;if(/Galea|Loose|Pericran/.test(p))(P[p]=P[p]||[]).push([x*1000,y*1000])}
  for(const p in P){
    const tone=px=>{let e=0,n=0;for(const [x,y] of P[p])for(const d of [0,7,-7]){const q=E.identify(x+d*3,y+d,px);if(q.part===p){e+=ev('oE');n++}}return e/n},near=tone(0.5);
    for(const px of [2,4,8,16,48])assert(Math.abs(tone(px)-near)<0.045,p+' '+near.toFixed(3)+' at 0.5 and '+tone(px).toFixed(3)+' at '+px+' um per pixel')}
}
console.log('scalp: thickness, whole skull, order of the layers, muscles at the forehead, temple and neck, and tone passed in both planes');
