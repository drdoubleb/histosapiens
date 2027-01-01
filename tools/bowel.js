// Normal GI mucosa in the two abdominal sections. Sample tissue area in
// the drawing, not cell counts or diagnostic limits.
const assert=require('node:assert/strict'),{engine,BUILD,rng}=require('./lib');
const E=engine(BUILD),iel='Intraepithelial lymphocyte',plasma='Plasma cell',lymph='Lymphocyte';
const ganglion='Submucosal ganglion cell',plexus='Submucosal (Meissner) plexus';
function field(organ,x,y){
  const r=rng(71),counts={};
  for(let n=0;n<24000;n++){
    const q=E.identify(x+2000*(r()-0.5),y+2000*(r()-0.5),0.6);
    if(q.organ===organ)counts[q.part]=(counts[q.part]||0)+1}
  const epi=['Villus epithelium','Surface epithelium','Crypt of Lieberkühn',iel,'Goblet cell'].reduce((s,k)=>s+(counts[k]||0),0);
  for(const part of [plasma,lymph,iel,'Goblet cell','Crypt lumen','Muscularis mucosae'])
    assert.ok(counts[part]>0,organ+' missing '+part);
  assert.ok(counts[iel]<0.025*epi,organ+' crowded with intraepithelial lymphocytes');
  if(organ!=='Ascending colon'){
    for(const part of ['Villus core','Lacteal','Paneth cell',organ==='Duodenum'?'Brunner glands':'Diffuse lymphoid tissue'])
      assert.ok(counts[part]>0,organ+' missing '+part)}
  return counts['Goblet cell']/epi
}
// Confirm these are stable cell profiles with the right tissue under them
// when their individual detail fades. Positions are in micrometres.
function profile(x,y,part,bed){
  for(const px of [0.25,1]){
    for(const [dx,dy] of [[0,0],[1,0],[0,1],[-1,0],[0,-1]])
      assert.equal(E.identify(x+dx,y+dy,px).part,part,part+' at '+x+', '+y)}
  assert.equal(E.identify(x,y,10).part,bed,part+' outside '+bed)
}
// Follow a real opening from the duct to the canal. Keep the separately
// cut profiles of the gland distinct from the lumen of the duct.
function analCanal(sex){
  const at=(x,y)=>E.identify(x,y,1).part;
  const [x,y]=sex?[-14572,923793]:[7209,923606];
  assert.equal(at(x,y),'Anal duct lumen');
  const queue=[[x,y]],visited=new Set(),parts=new Set();
  for(let i=0;i<queue.length;i++){
    const [a,b]=queue[i],k=a+100000*b;
    if(visited.has(k))continue;
    visited.add(k);
    const p=at(a,b);parts.add(p);
    if(p==='Anal duct lumen'||p==='Anal crypt')
      queue.push([a-5,b],[a+5,b],[a,b-5],[a,b+5])}
  for(const p of ['Lumen','Anal crypt','Anal duct'])assert.ok(parts.has(p),'expected anal duct to meet '+p);
  assert.ok(!parts.has('Anal gland lumen'),'separate sections merged');
  const gland=sex?[-14689,924084]:[7171,923791];
  assert.equal(at(...gland),'Anal gland');
  const transition=sex?[-14661,923585]:[7277,923282];
  assert.equal(at(...transition),'Anal transitional epithelium')
}
// Follow the lining through the lymphoid domes into the aggregated
// follicles. The neighbouring crypts stay open and the villi stop at
// the shoulders of the ileal domes. All distances here are µm.
function gutFollicles(){
  for(const [organ,x,y,a,b] of [
    ['Ileum',-98087.4,805890.8,-98370.4,806418.7],
    ['Appendix',-98870.2,845396,-98349.7,845113.9],
    ['Appendix',-95879.5,845186.7,-96342.7,845407.3]]){
    const at=(t,px)=>E.identify(x+t*(a-x),y+t*(b-y),px);
    for(const px of [1,4]){
      const seen=new Set();
      for(let n=0;n<=600;n++){
        const q=at(n/600,px);
        assert.equal(q.organ,organ);
        seen.add(q.part)}
      for(const p of ['Germinal centre','Mantle zone','Subepithelial dome','Follicle-associated epithelium'])
        assert.ok(seen.has(p),organ+' missing '+p);
      for(const p of ['Lumen','Crypt lumen','Muscularis mucosae','Villus epithelium'])
        assert.ok(!seen.has(p),organ+' dome crossed by '+p);
      assert.equal(at(1.06,px).part,'Lumen')}
    for(const px of [16,64,128])assert.equal(at(0,px).part,organ==='Ileum'?"Peyer's patch":'Lymphoid follicle')}
  profile(38805.6,807475.4,'Villus capillary','Villus core');
  assert.equal(E.identify(38786.7,807498,1).part,'Lacteal');
}
// Arterioles run between the acini of Brunner's glands. None is covered by one.
function submucosalVessels(){
  for(const [x,y,r] of [[-49782.7,706968.2,68.9],[-50006.4,706634.1,22.4]])for(let k=0;k<48;k++)
    for(const [f,part] of [[0.2,/^(Blood|Platelet)$/],[0.5,/^(Blood|Platelet)$/],[0.8,/^Submucosal arteriole$/],[0.95,/^Submucosal arteriole$/],[1.08,/^Submucosa$/]])
      assert.match(E.identify(x+f*r*Math.cos(k*Math.PI/24),y+f*r*Math.sin(k*Math.PI/24),0.5).part,part)
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);gutFollicles();submucosalVessels();
  profile(38790,807511.2,plasma,'Villus core');
  profile(38827.3,807489.7,lymph,'Villus core');
  profile(38781.4,807528.7,iel,'Villus epithelium');
  profile(-115077.8,760666.8,lymph,'Lamina propria');
  profile(-115474.4,759843,plasma,'Lamina propria');
  profile(113645.3,612314.8,plasma,'Lamina propria');
  profile(49194.3,673837.9,lymph,'Lamina propria');
  profile(-114224,761770,plexus,'Submucosa');
  profile(-114232,761734,ganglion,'Submucosa');
  const duodenum=field('Duodenum',-48900,693000),ileum=field('Ileum',-100000,812000),colon=field('Ascending colon',-115300,760000);
  assert.ok(duodenum<ileum&&ileum<colon,'expected increasing goblet fraction towards colon');
  console.log(sex?'Male':'Female','epithelial area labelled goblet cell, duodenum / ileum / colon',...[duodenum,ileum,colon].map(p=>(100*p).toFixed(1)+'%'));
  E.setPlane(1);analCanal(sex);
  profile(-64218.1,645532.7,lymph,'Lamina propria');
  profile(-62330.2,682159.9,plasma,'Lamina propria');
  profile(-62994,684230,ganglion,'Submucosa');
  profile(-63007,684216,plexus,'Submucosa')}
console.log('Normal mucosal cells and submucosal ganglia passed in both anatomies and abdominal sections.');
