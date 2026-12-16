// The lengthwise airways of the coronal section. Run after node build.js.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib.js');
const {bronchialPaths,crSpline}=require('./debug.js').ev('({bronchialPaths,crSpline})');

// Use the control points, independently of the union and the traced wall.
// Connect every daughter back to the nearest earlier path through open air.
// Start both main bronchi in the trachea, above the carina.
function routes(right){
  const paths=[],stems=[],side=right?-1:1;
  for(const {pts} of bronchialPaths(right)){
    const [x,y]=pts[0];
    let D=Infinity,join;
    for(const path of stems)for(let i=0;i<path.length;i+=2){
      const d=Math.hypot(path[i]-side*x,path[i+1]-y);
      if(d<D){D=d;join=[path[i],path[i+1]]}}
    const stem=crSpline(pts.map(([x,y])=>[side*x,y]),false,0.04);
    const link=crSpline(join?[join,[side*x,y]]:[[0,350],[side*11,357],[side*x,y]],false,0.04);
    paths.push(link.concat(stem));stems.push(stem)}
  return paths}

const R=routes(true),L=routes(false);
for(const sex of [0,1]){
  const E=engine(BUILD,0,sex),at=(x,y,px=1)=>E.identify(1000*x,1000*y,px);
  for(const px of [1,16,65]){
    for(const paths of [R,L]){
      let acinus=false;
      for(const path of paths){
        const labels=[];
        for(let i=0;i<path.length;i+=2){
          const x=path[i],y=path[i+1],q=at(x,y,px);
          if(q.part!=='Lumen'||!q.organ)assert.fail([sex,px,x,y,q.organ,q.part].join(' '));
          if(q.organ!==labels.at(-1))labels.push(q.organ)}
        if(labels.slice(-4).join('/')==='Bronchiole/Terminal bronchiole/Respiratory bronchiole/Alveolar duct')acinus=true}
      assert(acinus,'no continuous transition into an alveolar duct')}

    for(const [x,y,name] of [[-43,384,'Bronchus intermedius'],[-44,373,'Right upper lobar bronchus'],
      [-78,422,'Right middle lobar bronchus'],[-63,431,'Right lower lobar bronchus'],
      [70,389,'Left upper lobar bronchus'],[85,395.6,'Lingular bronchus'],[75,403,'Left lower lobar bronchus'],
      [-46.5,393,'Station 10R · Hilar node'],[55.5,392.5,'Station 10L · Hilar node'],[58.9,376.18,'Left pulmonary artery'],
      [43,401,'Heart'],[-74.1,508.2,'Respiratory bronchiole']])assert.equal(at(x,y,px).organ,name,[x,y,px].join(' '));
    for(const [x,y] of [[-74.1,508.2],[-42.4,334.6],[52,372.7]])assert.equal(at(x,y,px).part,'Lumen')}

  // Across a segmental wall, then beyond the last cartilage and finally
  // across the first alveolar openings and the smooth muscle at their rims.
  for(const [y,part] of [[366.406,'Cilia'],[366.38,'Respiratory epithelium'],
    [366.26,'Bronchial smooth muscle'],[366.08,'Hyaline cartilage']])assert.equal(at(-71,y).part,part);
  for(const [x,y,w,name] of [[-72.5,504,0.49,'Terminal bronchiole'],[-73.7,506.62,0.45,'Respiratory bronchiole'],
    [-74.85,509.75,0.42,'Alveolar duct'],[52.5,372,0.45,'Alveolar duct']]){
    const parts=new Set();
    for(let j=-160;j<=160;j+=3)for(let i=-w*1000;i<=w*1000;i+=3){
      const p=at(x+i/1000,y+j/1000);
      if(p.organ===name)parts.add(p.part)}
    assert(parts.has('Lumen'));
    assert.equal(parts.has('Alveolus'),name!=='Terminal bronchiole');
    assert(parts.has(name==='Alveolar duct'?'Smooth muscle at alveolar opening':'Club cell'));
    assert(![...parts].some(p=>/cartilage|gland/i.test(p)))}
  for(const [title,part] of [['Bronchus intermedius','Mucous gland'],['Segmental bronchus','Hyaline cartilage'],
    ['Bronchiole','Lamina propria'],['Terminal bronchiole','Club cell'],['Respiratory bronchiole','Club cell'],
    ['Alveolar duct','Alveolus']]){
    const s=stops().find(s=>s.t===title),q=at(s.x,s.y);
    assert.equal(q.organ,title);assert.equal(q.part,part)}}
console.log('bronchi: '+R.length+' right and '+L.length+' left paths open at 1, 16 and 65 µm/px in both sexes. Lobes, hilar neighbours, wall layers, alveolar openings and tour labels passed.')
