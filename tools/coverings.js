// Follow the peritoneal reflections in the drawn sections, including the
// anterior and posterior sides of the same organ at the same level.
const assert=require('node:assert/strict');
const {engine,BUILD}=require('./lib.js');
const E=engine(BUILD,0,0);
let count=0;
const A='Adventitia',S='Serosa';
function coat(organ,x,y,part){
  for(const px of [1,4,16,65]){
    const q=E.identify(x*1000,y*1000,px);
    assert.equal(q.organ+' / '+q.part,organ+' / '+part,x+', '+y+' at '+px+' um/px');
    count++}}
// Cross the surface in 1 µm steps. The apparent width varies at oblique
// cuts. Both mesothelial rows face one gap and end at an attachment.
function surface(organ,x,y,dx,dy,opposite=S){
  const at=d=>E.identify(x*1000+d*dx,y*1000+d*dy,1);
  const layers=[],tag=organ+' at '+x+', '+y;
  assert.equal(at(-60).organ,organ,tag);
  for(let d=-60;d<=120;d++){
    const p=at(d).part;
    if(p!==layers.at(-1))layers.push(p)
  }
  const i=layers.indexOf('Peritoneal cavity');
  if(opposite){
    assert.deepEqual(layers.slice(i-1,i+3),['Mesothelium','Peritoneal cavity','Mesothelium',opposite],tag);
    assert.equal(layers.lastIndexOf('Peritoneal cavity'),i,tag)
  }else assert(i<0&&!layers.includes('Mesothelium'),tag+' should be attached');
  count++
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  coat('Esophagus',27,560,A);
  coat('Esophagus',44.24,560,S);
  coat('Gallbladder',-86.7,660,A);
  coat('Gallbladder',-63.5,660,S);
  surface('Esophagus',44.45,560,1,0);
  surface('Stomach',117.797,610,1,0);
  surface('Liver',-100,560.999,0,-1);
  surface('Gallbladder',-81,685.528,0,1);
  surface('Spleen',139.999,620,1,0);
  surface('Duodenum',21,676.898,0,1);
  surface('Small intestine',-36,782.549,0,1);
  surface('Ileum',-99,815.254,0,1);
  surface('Appendix',-100.324,846,-1,0);
  surface('Ascending colon',-135.515,759,-1,0);
  surface('Ascending colon',-112.381,759,1,0,'Parietal peritoneum');
  surface('Descending colon',137.016,741.5,1,0);
  surface('Sigmoid colon',72,876.151,0,1);
  // The oblique tips continue past the end of the lumen.
  surface('Jejunum',40,739.26,0,1);
  surface('Hepatic flexure',-95.089,698.6,1,0);
  surface('Splenic flexure',96.824,674.2,-1,0);
  surface('Urinary bladder',0,863.801,0,-1);
  for(const side of [-1,1])surface('Mesentery',side*144.473,720,side,0,'Parietal peritoneum');
  // At each attachment the outer coat continues directly into its bed.
  surface('Stomach',68.151,612,-1,0,null);
  surface('Gallbladder',-86.886,660,-1,0,null);
  surface('Spleen',123,638,-1,0,null);
  surface('Duodenum',-38.351,696,1,0,null);
  surface('Small intestine',-30,790.952,0,-1,null);
  surface('Ileum',-99,803.853,0,-1,null);
  surface('Appendix',-93.803,846,1,0,null);
  surface('Sigmoid colon',72,855.159,0,-1,null);
  coat('Stomach',68.2,612,'Omental connective tissue');
  coat('Duodenum',-38.42,696,A);
  coat('Small intestine',-30,791.04,'Mesenteric connective tissue');
  coat('Sigmoid colon',72,855.22,'Mesocolic connective tissue');
  E.setPlane(1);
  for(const [x,y] of [[-15.56,300],[-6.2,300],[-11.1,470],[-1.24,470]])coat('Esophagus',x,y,A);
  coat('Esophagus',-29.45,570,S);
  coat('Esophagus',-18.22,570,A);
  coat('Stomach',-34.7,580,S);
  coat('Stomach',-17.15,580,S);
  if(!sex){
    // The rectouterine pouch reflects from the posterior fornix onto the
    // anterior rectum at y = 876.5 mm. Check both sides of each turn.
    coat('Uterus',-33,865,S);
    coat('Cervix',0.92,865,S);
    coat('Cervix',-20.42,870,A);
    coat('Vagina',5.6,875,S);
    coat('Vagina',6.06,877,A);
    coat('Vagina',-19.72,905,A);
    coat('Rectum',13.23,875,S);
    coat('Rectum',30.96,875,A);
    coat('Rectum',13.36,877,A);
    coat('Rectum',1.56,905,A);
    coat('Anal canal',0.4,917,A)}
  else{
    // The male reflection is higher, at y = 867 mm.
    coat('Rectum',-12.68,866,S);
    coat('Rectum',23.05,866,A);
    coat('Rectum',-13.22,868,A);
    coat('Rectum',-26.55,900,A);
    coat('Anal canal',-23.86,920,A)}}
console.log('coverings: '+count+' checks passed across the abdominal and pelvic organs and peritoneal cavity in both sexes');
