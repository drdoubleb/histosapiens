// Graves disease: a goiter that keeps its lobules, its neighbors in the neck,
// the isthmus from the side, and the eye muscles. Coordinates in um.
const {engine,rng}=require('../lib.js'),assert=require('node:assert/strict');
const E=engine(),at=(x,y,px=0.5)=>E.identify(x,y,px),tail=q=>q.part.replace(/^.* · /,'');
const share=(id,x,y,w,step=6)=>{
  E.setPathology(id);
  const count=new Map();let n=0;
  for(let j=-w/2;j<w/2;j+=step)for(let i=-w/2;i<w/2;i+=step){const k=tail(at(x+i,y+j));count.set(k,(count.get(k)||0)+1);n++}
  return (...names)=>names.reduce((s,k)=>s+(count.get(k)||0),0)/n
};
// Runs of one organ along a line, as [name, thickness in mm].
function layers(x0,y0,x1,y1,step=50,px=8){
  const n=Math.round(Math.hypot(x1-x0,y1-y0)/step),out=[];
  for(let i=0;i<=n;i++){
    const {organ}=at(x0+(x1-x0)*i/n,y0+(y1-y0)*i/n,px);
    if(out.length&&out.at(-1)[0]===organ)out.at(-1)[1]+=step/1000;else out.push([organ,step/1000])}
  return out
}
const width=(rows,name)=>rows.filter(r=>r[0]===name).reduce((s,r)=>s+r[1],0);
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  // Both lobes grow by the same amount. The airway, the vessels and the skin
  // keep their thickness, and the vein, muscle and fat beside them give way.
  for(const y of [250000,268000,280000]){
    const sides=[-1,1].map(s=>['','graves'].map(id=>{E.setPathology(id);return layers(s*10000,y,s*78000,y)}));
    for(const [before,after] of sides){
      assert(width(after,'Thyroid')>1.28*width(before,'Thyroid'),'lobe at '+y);
      for(const name of ['Common carotid artery','Vagus nerve','Skin'])
        assert(Math.abs(width(before,name)-width(after,name))<0.21,name+' at '+y);
      for(const name of ['Internal jugular vein','Subcutis'])assert(width(after,name)<width(before,name)&&width(after,name)>0.6*width(before,name),name);
      const order=rows=>rows.map(r=>r[0]).filter(n=>/Trachea|Cricoid|Thyroid|Common carotid|Vagus|jugular vein|Subcutis|Skin/.test(n));
      assert.deepEqual(order(after),order(before),'neighbors at '+y)
    }
    assert(Math.abs(width(sides[0][1],'Thyroid')-width(sides[1][1],'Thyroid'))<0.11,'symmetry')
  }
  // Nothing beyond the neck changes, nor do the airway and the parathyroids.
  const spared=[[0,268000],[10500,262000],[0,226000],[13000,262600],[22500,298400],[-13000,262600],[60000,310000],[90000,270000],[0,320000],[-40000,215000]],
    sample=()=>spared.map(([x,y])=>at(x,y,1));
  E.setPathology('');const native=sample();
  E.setPathology('graves');assert.deepEqual(sample(),native);
  assert(native.filter(q=>/parathyroid/i.test(q.organ)).length===3);
  // From the side the isthmus thickens, and the trachea behind it holds still.
  E.setPlane(1);
  const [thin,thick]=['','graves'].map(id=>{E.setPathology(id);return layers(-56000,280000,-14000,280000,20)});
  assert(width(thick,'Thyroid (isthmus)')>1.6*width(thin,'Thyroid (isthmus)'));
  for(const name of ['Trachea','Skin'])assert(Math.abs(width(thick,name)-width(thin,name))<0.05,name);
  assert(width(thick,'Subcutis')>0.6*width(thin,'Subcutis'));
  // Each eye muscle swells in its belly and keeps its tendon and its origin.
  const muscle=(id,x)=>{E.setPathology(id);const r=layers(x,100000,x,135000,20);return ['Superior','Inferior'].map(s=>width(r,s+' rectus muscle'))};
  for(const x of [-75000,-73000,-43000])muscle('graves',x).forEach((w,i)=>assert(Math.abs(w-muscle('',x)[i])<0.05,'end of the muscle at '+x));
  const [up,down]=muscle('graves',-55000),[up0,down0]=muscle('',-55000);
  assert(up>1.6*up0&&down>2*down0&&down<8,[up,down,up0,down0].join(', '));
  const cone=[[-57000,117000],[-90000,117000],[-73500,117000],[-66000,117000],[-33000,117000]],inside=()=>cone.map(([x,y])=>at(x,y,1));
  E.setPathology('');const eye=inside();
  E.setPathology('graves');assert.deepEqual(inside(),eye);
  assert.equal(eye[0].organ,'Optic nerve');
  // The last finding shows the tendon and the swollen belly together, and
  // its label points at the tendon.
  const {x,y,w,at:[tx,ty]}=E.pathologies.find(c=>c.id==='graves').stops.find(s=>s.id==='spared-tendon'),seen=new Set();
  for(const px of [0.5,4,20])assert.equal(at(tx*1000,ty*1000,px).part,'Rectus tendon, spared');
  for(let j=-14;j<=14;j++)for(let i=-25;i<=25;i++)seen.add(at(x*1000+i*w/50,y*1000+j*w/50).part);
  for(const part of ['Rectus tendon, spared','Thyroid eye disease · swollen muscle','Thyroid eye disease · endomysial edema','Sclera'])assert(seen.has(part),part)
}
E.setSex(0);E.setPlane(0);
// Less colloid, more epithelium, and no papillary carcinoma beside it.
{
  const [normal,graves]=['','graves'].map(id=>share(id,-24500,279000,1400));
  assert(normal('Colloid')>0.5&&graves('pale colloid','scalloped colloid')<0.42);
  assert(graves('tall follicular cell')>3.5*normal('Follicular epithelium'));
  assert(graves('core of an infolding')>0.07&&graves('congested capillary','congested venule')>0.01);
  assert(graves('stromal lymphocyte','Plasma cell')>0.01);
  assert(graves('Optically clear, overlapping nuclei','Fibrovascular core','Psammoma body')===0)
}
// The spindle nuclei in a broad fold follow its general course but turn
// independently. Count 5 µm chords through their centres in six directions.
{
  E.setPathology('graves');
  const spindle=(x,y)=>tail(at(x,y))==='stromal cell',hits=[0,0,0,0,0,0];
  for(let y=279922;y<280040;y++)for(let x=-22240;x<-22076;x++){
    if(!spindle(x,y))continue;
    for(let k=0;k<6;k++){
      const a=k*Math.PI/6,u=2.5*Math.cos(a),v=2.5*Math.sin(a);
      if(spindle(x-u,y-v)&&spindle(x+u,y+v))hits[k]++
    }
  }
  const total=hits.reduce((a,b)=>a+b,0);
  assert(hits.filter(n=>n>=3).length>=4&&Math.max(...hits)<0.6*total&&hits[4]+hits[5]>0.45*total,hits.join(', '))
}
// Nuclei are basal. Stroma lies half as far from them as the lumen does,
// and hardly any touches the lumen. The colloid is paler than in Normal.
{
  E.setPathology('graves');
  const away=(x,y,re)=>{
    for(let r=1;r<24;r+=1.5)for(let k=0;k<16;k++)if(re.test(at(x+r*Math.cos(k*Math.PI/8),y+r*Math.sin(k*Math.PI/8)).part))return r;
    return 24};
  const base=[],lumen=[];
  for(let j=0;j<400;j+=5)for(let i=0;i<400;i+=5){
    const x=-24700+i,y=278800+j,q=at(x,y);
    if(!/tall follicular/.test(q.part)||q.rgb[2]<q.rgb[0]+30)continue;
    base.push(away(x,y,/stroma|core|capillary|venule/));lumen.push(away(x,y,/colloid/))}
  const mean=a=>a.reduce((s,v)=>s+v,0)/a.length;
  assert(base.length>500&&mean(base)<6.5&&mean(lumen)>1.8*mean(base),[base.length,mean(base),mean(lumen)].join(', '));
  assert(lumen.filter(v=>v<2).length<0.05*lumen.length);
  const green=(id,re)=>{
    E.setPathology(id);let sum=0,n=0;
    for(let i=0;i<4000;i++){const q=at(-24756+(i%64)*8,278750+(i>>6)*8);if(re.test(q.part)){n++;sum+=q.rgb[1]}}
    return sum/n};
  const pale=green('graves',/pale colloid/),dense=green('',/^Colloid/);
  assert(pale>dense+35,[pale,dense].join(', '))
}
// B cells fill the follicle, T cells surround it, and epithelium stays clean.
{
  const brown=q=>q.rgb[0]>q.rgb[2]+25&&q.rgb[0]>q.rgb[1]+15,rate={};
  E.setPathology('graves');
  for(const stain of ['cd20','cd3']){
    E.setStain(stain);
    const c={inside:[0,0],rim:[0,0],cells:[0,0]};
    for(let j=-620;j<620;j+=5)for(let i=-620;i<620;i+=5){
      const q=at(-20361+i,283388+j),k=/germinal center/.test(q.part)?'inside':/lymphoid aggregate/.test(q.part)?'rim':/tall follicular/.test(q.part)?'cells':'';
      if(k){c[k][0]++;if(brown(q))c[k][1]++}}
    rate[stain]=Object.fromEntries(Object.entries(c).map(([k,v])=>[k,v[1]/v[0]]))}
  E.setStain();
  const {cd20,cd3}=rate,say=JSON.stringify(rate);
  assert(cd20.inside>0.2&&cd20.rim>0.15&&cd3.inside<0.35*cd20.inside&&cd3.rim>1.5*cd3.inside&&cd20.cells<0.004&&cd3.cells<0.004,say)
}
// Pale edema and lymphocytes lie between fibers that are whole.
{
  E.setPlane(1);
  const m=share('graves',-55000,124600,900,5);
  assert(m('swollen muscle')>0.6&&m('endomysial edema')>0.15&&m('lymphocyte')>0.005&&m('lymphocyte')<0.04);
  // The bundles keep their septa, which edema widens.
  const septa=id=>{
    E.setPathology(id);let n=0,all=0;
    for(let x=-60000;x<-50000;x+=40)for(let y=117000;y<131000;y+=25){
      const q=at(x,y,4);if(q.organ!=='Inferior rectus muscle')continue;
      all++;if(/Perimysium|widened septum/.test(q.part))n++}
    return n/all};
  const wide=septa('graves'),usual=septa('');
  assert(usual>0.01&&wide>1.25*usual&&wide<0.12,[usual,wide].join(', '));
  // The outline of the muscle cuts no nucleus.
  E.setPathology('graves');
  const inside=(x,y)=>at(x,y,0.25).organ==='Inferior rectus muscle';
  let edge=121600,seen=0;
  assert(!inside(-56000,edge-400)&&inside(-56000,edge+400));
  for(let x=-56000;x<-52000;x++){
    let lo=edge-(seen?4:400),hi=edge+(seen?4:400);
    while(inside(x,lo))lo-=8;while(!inside(x,hi))hi+=8;
    while(hi-lo>0.05){const y=(lo+hi)/2;if(inside(x,y))hi=y;else lo=y}
    edge=hi;seen++;
    assert(at(x,hi+0.3,0.25).rgb[0]>150,'cut nucleus at '+[x,hi])}
  // The septum in this field has spindle cells of its own.
  let own=0,cells=0;
  for(let y=124150;y<125050;y+=4)for(let x=-55450;x<-54550;x+=4){
    const q=at(x,y);if(tail(q)==='widened septum'){own++;if(q.rgb[0]<150)cells++}}
  assert(own>2000&&cells>0.008*own&&cells<0.05*own,[own,cells].join(', '));
  E.setPlane(0)
}
// The same light at each magnification, in the gland, its stains and muscle.
for(const [plane,x,y,w,stain] of [[0,-24500,279000,1600],[0,24000,262000,1600],[0,-24500,279000,1600,'cd3'],[1,-55000,124600,900]]){
  E.setPlane(plane);E.setPathology('graves');E.setStain(stain);
  const random=rng(9),powers=[0.5,1,2,4,8,16,32,64,128],means=powers.map(()=>0),n=5000;
  for(let k=0;k<n;k++){const a=x+w*(random()-0.5),b=y+w*(random()-0.5);powers.forEach((p,i)=>means[i]+=E.identify(a,b,p).rgb[1]/n)}
  means.forEach((m,i)=>assert(Math.abs(m-means[0])<7&&(!i||Math.abs(m-means[i-1])<5),(stain||'H&E')+' at '+powers[i]+' um/px: '+means.map(v=>v.toFixed(0))))
}
E.setStain();E.setPlane(0);
// Folds and small follicles are decided at their own centers, never by the
// pixel that asks first. These tiles once disagreed with single samples.
{
  const N=24,tile=new Uint8ClampedArray(4*N*N),random=rng(4);
  for(const [x,y] of [[22240,252125],[-20630,239440],[25177,275492],[-19250,246720],[-24500,279000],[-20361,283388]])for(const px of [0.5,1,2]){
    const x0=x-N*px/2,y0=y-N*px/2;
    E.setPathology('');at(x,y);E.setPathology('graves');at(-x,y);
    E.renderTile(x0,y0,px,N,tile);
    for(let k=0;k<60;k++){
      const i=random()*N|0,j=random()*N|0,m=4*(j*N+i);
      if(k%3===0)at(-x,y+200*k);
      at(x,y,px).rgb.forEach(v=>assert(v>=0));
      E.identify(x0+(i+0.5)*px,y0+(j+0.5)*px,px).rgb.forEach((v,c)=>assert(Math.abs(v-tile[m+c])<0.51,'tile at '+[x,y,px]))}
  }
}
console.log('Diffuse goiter, displaced neck, isthmus and airway, stromal spindles, basal nuclei, pale colloid, B and T cells, eye muscles and tendons, tone and tiles passed.')
