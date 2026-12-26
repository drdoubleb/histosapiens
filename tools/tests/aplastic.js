// Aplastic anemia: fat in place of blood-forming cells at every site of red
// marrow, unchanged bone and yellow marrow, and thin blood. In um.
const {engine,rng}=require('../lib.js'),assert=require('node:assert/strict');
const E=engine(),at=(x,y,px=0.5)=>E.identify(x,y,px),tail=q=>q.part.replace(/^.* · /,'');
const bone=/Trabecular bone|Cortical bone|Haversian|Osteocyte|cortex/;
const brown=({rgb:[r,g,b]})=>r>b+25&&r>g+15;
const sites=[['C2',0,1000,198500,2500],['rib',0,144360,409899,1900],['ilium',0,-124000,858000,3000],['L3',1,21000,683000,2500]];
for(const sex of [0,1])for(const [name,plane,x,y,w] of sites){
  E.setSex(sex);E.setPlane(plane);
  // The same trabeculae hold less than a tenth of cells in place of a half.
  const field=id=>{
    E.setPathology(id);const out=[];
    for(let j=-w/2;j<w/2;j+=21)for(let i=-w/2;i<w/2;i+=21)out.push(at(x+i,y+j));
    return out};
  const [normal,aplastic,aml]=['','aplastic','aml'].map(field);
  const cellular=f=>{const m=f.filter(q=>!bone.test(q.part));return m.filter(q=>q.rgb[1]<226).length/m.length};
  const [n,a,l]=[normal,aplastic,aml].map(cellular),say=name+': '+[n,a,l].join(', ');
  assert(n>0.4&&n<0.65&&a<0.14&&l>0.75,say);
  const trabeculae=normal.filter(q=>q.part==='Trabecular bone').length;
  assert(normal.every((q,i)=>q.part!=='Trabecular bone'||aplastic[i].part===q.part),name+' trabeculae');
  assert(trabeculae>0.05*normal.length);
  assert.equal(aplastic.filter(q=>/egakaryocyte|yeloblast|granulocyte|band form/.test(q.part)).length,0,name)
}
E.setSex(0);
// Marrow that is fat already, articular cartilage and the discs do not change.
for(const [plane,x,y] of [[0,-96000,1300000],[0,95000,1160000],[0,98700,885100],[1,21000,663000]]){
  E.setPlane(plane);
  const patch=id=>{E.setPathology(id);const out=[];for(let j=0;j<12;j++)for(let i=0;i<12;i++)out.push(at(x+31*i,y+29*j));return out};
  assert.deepEqual(patch('aplastic'),patch(''),[x,y].join(', '))
}
// Count stained cells from their brown pixels. T cells outnumber plasma
// cells, no megakaryocyte is left, and reticulin is not increased.
E.setPlane(0);
{
  const share=(id,stain,w,step)=>{
    E.setPathology(id);E.setStain(stain);let n=0,k=0;
    for(let j=-w/2;j<w/2;j+=step)for(let i=-w/2;i<w/2;i+=step){
      const q=at(1000+i,198500+j);if(bone.test(q.part))continue;
      n++;if(stain==='reticulin'?q.rgb[1]<140:brown(q))k++}
    E.setStain();return k/n};
  const t=share('aplastic','cd3',1900,6),plasma=share('aplastic','cd138',1900,6),
    mega=['','aplastic'].map(id=>share(id,'cd61',2400,8)),fibers=['','aplastic'].map(id=>share(id,'reticulin',1500,7));
  assert(t>0.0008&&t<0.004&&plasma>0.0002&&plasma<t,[t,plasma].join(', '));
  assert(mega[0]>0.003&&mega[1]<0.12*mega[0],mega.join(', '));
  assert(fibers[1]<0.3*fibers[0],fibers.join(', '));
  // The brown of iron is there without any stain, so it is not taken for one.
  E.setPathology('aplastic');
  let iron=0;
  for(let j=-210;j<210;j+=3)for(let i=-210;i<210;i+=3)if(/hemosiderin/.test(at(955+i,197672+j).part))iron++;
  assert(iron>8)
}
// Red cells stand apart in the ventricle and white cells and platelets are few.
{
  const field=id=>{
    E.setPathology(id);const count=new Map();let n=0,red=0;
    for(let j=-700;j<700;j+=5)for(let i=-700;i<700;i+=5){
      const q=at(45806+i,477831+j,0.25);n++;red+=255-q.rgb[1];
      const k=tail(q).toLowerCase();count.set(k,(count.get(k)||0)+1)}
    return {red:red/n,n,get:k=>(count.get(k)||0)/n}};
  const normal=field(''),aplastic=field('aplastic'),white=f=>f.get('neutrophil')+f.get('circulating lymphocyte')+f.get('monocyte')+f.get('eosinophil');
  assert(aplastic.red<0.92*normal.red,[normal.red,aplastic.red].join(', '));
  assert(aplastic.get('platelet')<0.35*normal.get('platelet')&&white(aplastic)<0.6*white(normal)&&white(aplastic)>0);
  assert(aplastic.get('circulating lymphocyte')>aplastic.get('neutrophil'),'mostly lymphocytes');
  assert.equal(aplastic.get('circulating myeloblast'),0)
}
// The same light at each magnification, in marrow and in blood.
for(const [plane,x,y,w,stain,tolerance] of [[0,1000,198500,2400,undefined,7],[1,21000,683000,2400,undefined,7],[0,1000,198500,2400,'cd3',4],[0,45806,477831,1200,undefined,6]]){
  E.setPlane(plane);E.setPathology('aplastic');E.setStain(stain);
  const random=rng(5),powers=[0.5,1,2,4,8,16,32,64,128],means=powers.map(()=>0),n=6000;
  for(let k=0;k<n;k++){const a=x+w*(random()-0.5),b=y+w*(random()-0.5);powers.forEach((p,i)=>means[i]+=E.identify(a,b,p).rgb[1]/n)}
  means.forEach((m,i)=>assert(Math.abs(m-means[0])<tolerance,[x,y,stain||'H&E',powers[i]]+' um/px: '+means.map(v=>v.toFixed(0))))
}
E.setStain();E.setPathology('');
console.log('Fatty marrow at four sites with unchanged trabeculae, spared yellow marrow, T cells, absent megakaryocytes, reticulin, pancytopenia and tone passed.')
