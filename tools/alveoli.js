// Normal alveolar walls and the two edges of the vestibular lining. Run after node build.js.
const assert=require('assert'),{BUILD,engine}=require('./lib.js');
const E=engine(BUILD,0,0);
for(const [x,y,name] of [[-90295,430010.5,'Type II pneumocyte'],[-90255,429984,'Type I pneumocyte'],
  [-90269,429999.5,'Alveolar capillary'],[-89888,429836,'Alveolar macrophage']]){
  const p=E.identify(x,y,0.5);assert.strictEqual(p.part,name);
  if(name==='Alveolar capillary')assert(p.rgb[0]>p.rgb[1]+90,'missing red cell');
  else assert(p.rgb[2]>p.rgb[0]&&p.rgb[1]<115,name+' nucleus');
}
// The same square millimetre at different powers. Count air and actual stain, independent of pixel size.
let prev;
for(const px of [0.5,2,4,6,16]){
  const count={},mean=[0,0,0];let n=0;
  for(let y=429500;y<430500;y+=6.1)for(let x=-90500;x<-89500;x+=5.7){
    const p=E.identify(x,y,px);count[p.part]=(count[p.part]||0)+1;
    for(let j=0;j<3;j++)mean[j]+=p.rgb[j];n++}
  for(let j=0;j<3;j++)mean[j]/=n;
  if(prev)assert(mean.every((v,j)=>Math.abs(v-prev[j])<2),'change in mean stain at '+px);
  if(px===0.5){
    assert(count.Alveoli>n*0.85&&count.Alveoli<n*0.99,'air space');
    for(const p of ['Type II pneumocyte','Type I pneumocyte','Capillary endothelium','Alveolar capillary','Alveolar macrophage'])assert(count[p]>0,p);
    assert(count['Type II pneumocyte']<0.01*n,'too many type II cells')}
  prev=mean;
}
E.setPlane(1);
// Across each surface the squamous side changes directly into the respiratory side.
// The edge at the basal row and that at the lumen should not fall on one vertical line.
for(const [surface,slope,sign] of [[131827,-0.24,-1],[149429,-0.08,1]]){
  const edges=[];
  for(const depth of [3,15,41]){
    let x;
    for(x=-86580;x<-86400;x++){
      const p=E.identify(x,surface+slope*(x+86500)+depth*sign,0.5);
      assert(p.part!=='Lumen','gap at vestibule');
      if(p.organ==='Nasal cavity'){assert(['Respiratory epithelium','Goblet cell'].includes(p.part),p.part);break}
      assert.strictEqual(p.organ,'Nasal vestibule')}
    assert(x>-86580&&x<-86400,'missing vestibular edge');edges.push(x)}
  assert(Math.max(...edges)-Math.min(...edges)>5,'straight vestibular edge');
}
console.log('alveoli: pneumocytes, capillaries, macrophages, air fraction, mean stain and both vestibular edges passed');
