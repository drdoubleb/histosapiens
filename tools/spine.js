// Midline sagittal section. Trace both endplates of every mobile disc,
// then check the ligament attachments, sacral fusion and pubic symphysis.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine(undefined,1,0),at=(x,y,px)=>E.identify(x*1000,y*1000,px);
// Nuclei in sequence from C2–C3 to L5–S1 (mm).
const discs=[[0.01,195.32],[0.55,214.31],[1.33,233.97],[2.85,253.75],[5.15,274.45],[9.37,295.78],
  [15.24,317.37],[21.37,338.42],[27.87,360.54],[34.62,382.55],[39.8,404.14],[42.82,427.29],
  [44.04,451.65],[43.43,476.71],[40.77,503.02],[36.73,530.11],[30.94,558.63],[25.26,589.48],
  [19.99,623.54],[15.88,660],[13.41,699.2],[15.46,740.88],[25.24,783.5]];
function level(i){return i<6?'C'+(i+2):i<18?'T'+(i-5):i<23?'L'+(i-17):'S1'}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [0.5,1,4,16,65]){
    for(const [i,[x,y]] of discs.entries()){
      const name=level(i)+'–'+level(i+1)+' intervertebral disc';
      assert.equal(at(x,y,px).organ,name);
      assert.equal(at(x,y,px).part,'Nucleus pulposus');
      for(const dir of [-1,1]){
        const body=level(i+(dir>0?1:0))+' vertebral body';
        let annulus=false,plate=0,cortex=false;
        for(let j=1;j<=160;j++){
          const p=at(x,y+dir*j*0.05,px);
          if(p.organ===name){if(p.part==='Annulus fibrosus')annulus=true;continue}
          assert.equal(p.organ,body);
          if(p.part==='Cartilaginous endplate'){plate++;continue}
          // At high power the probe may land on a canal or a single cell.
          if(p.part==='Osteocyte')assert.equal(at(x,y+dir*j*0.05,4).part,'Cortical bone');
          if(p.part==='Cortical bone'||p.part==='Osteocyte'||p.part==='Haversian canal'){cortex=true;break}
          assert.fail(name+' meets '+p.part+' on '+body)
        }
        assert.ok(annulus&&plate>=8&&plate<=18&&cortex,name+' against '+body+' ('+plate+' plate samples)')
      }
    }
    for(const [x,y,part] of [[-4.5,165.5,'Median atlanto-axial joint'],[6.8,165.5,'Transverse ligament of the atlas'],
      [44.92,203.59,'Nuchal ligament'],[29.6,699.2,'Posterior longitudinal ligament'],[-5.5,699.2,'Anterior longitudinal ligament'],
      [47,699.3,'Ligamentum flavum'],[52,699.3,'Interspinous ligament'],[77.54,682.69,'Supraspinous ligament'],
      [70.57,875.81,'Posterior sacrococcygeal ligament'],[51.78,890.17,'Fibrocartilaginous disc'],
      [-71,885,'Fibrocartilaginous disc'],[-68.78,874,'Superior pubic ligament'],[-73.22,896,'Inferior pubic ligament'],
      [-76.1,884,'Anterior pubic ligament'],[-65.55,886.1,'Posterior pubic ligament']])
      assert.equal(at(x,y,px).part,part,part+' at '+x+', '+y);
    for(const [x,y,organ] of [[0.9,165.5,'C2 · dens'],[-7.5,165.5,'C1 (atlas) · anterior arch'],[26.8,168,'C1 (atlas) · posterior arch'],
      [70.18,805.83,'Median sacral crest'],[77.14,833.23,'Median sacral crest'],[78.85,857.24,'Median sacral crest'],
      [51.78,890.17,'Sacrococcygeal joint'],[50.75,896.15,'Coccyx vertebral body']])
      assert.equal(at(x,y,px).organ,organ);
    // At each old disc the short central remnant ends within bone.
    for(const [x,y,u,v] of [[44.69,815.5,52.17,812.66],[51.28,837.8,59.16,836.41],
      [53.58,856.74,61.58,856.95],[51.38,872.62,59.04,874.92]]){
      assert.equal(at(x,y,px).part,'Fused disc remnant');
      assert.match(at(u,v,px).organ,/^S[1-4] vertebral body$/);
      assert.doesNotMatch(at(u,v,px).part,/disc|Cortical bone|Periosteum/)
    }
    // Continuous cancellous bone through the root of the L3 spinous process.
    for(let x=50;x<=53;x+=0.04){
      const p=at(x,681.2,px);
      assert.match(p.organ,/^L3 (lamina|spinous process)$/);
      assert.doesNotMatch(p.part,/Cortical bone|Periosteum/)
    }
  }
}
// The craniocervical junction. The clivus tapers to the basion without a step. Its dura runs on into the tectorial membrane and the canal at one thickness.
for(const sex of [0,1]){
  E.setSex(sex);
  const bone=/Cortical|Osteocyte|Haversian|marrow|Trabecular|precursor|Granulocyte|sinusoid|Sinusoid|Bone lining|Osteo|Megakaryocyte|Adipocyte|lymphocyte|Periosteum|Plasma/;
  const row=y=>{let a=99,b=-99,face=99;for(let x=-3;x<9;x+=0.02){const p=at(x,y,2);
    if(p.organ==='Skull'){a=Math.min(a,x);b=x}else if(x>5&&face>90&&/^(Meninges|Spinal canal)$/.test(p.organ)&&!/Dura/.test(p.part))face=x}return {a,b,face}};
  let last=row(143);
  for(let y=143.25;y<=156.8;y+=0.25){
    const r=row(y),t=r.b-r.a,step=(r.face-last.face);
    assert(r.a>=last.a-0.03&&r.a-last.a<0.6,'front of the clivus at '+y+': '+last.a+' to '+r.a);
    if(y<=155)assert(Math.abs(r.b-last.b)<0.09,'back of the clivus at '+y+': '+last.b+' to '+r.b);
    assert(step>-0.02&&step<0.09,'lining at '+y+': '+last.face+' to '+r.face);
    if(y<=155){assert(r.face-r.b>0.85&&r.face-r.b<1.2,'dura at '+y+': '+(r.face-r.b));assert(t<=last.b-last.a+0.03,'thickness at '+y)}
    last=r}
  assert(last.b-last.a>0.8&&last.b-last.a<3,'basion '+JSON.stringify(last));
  assert.notEqual(at(5.6,157.5,2).organ,'Skull');
  // From the basion to the dens along the apical ligament, and from the front of the clivus to the arch of the atlas along the membrane.
  const walk=(P,Q)=>{const o=[];for(let i=0;i<=400;i++){const p=at(P[0]+(Q[0]-P[0])*i/400,P[1]+(Q[1]-P[1])*i/400,2),k=/^(Skull|C1|C2)/.test(p.organ)?p.organ:p.part;if(o[o.length-1]!==k)o.push(k)}return o.join(' > ')};
  assert.equal(walk([5.1,156.4],[1.2,160.2]),'Skull > Apical ligament of the dens > C2 · dens');
  assert.equal(walk([7,156.2],[6.8,163.8]),'Skull > Cruciate ligament of the atlas > Transverse ligament of the atlas');
  for(const [x,y] of [[1.2,155.7],[-1.2,157.3],[-3.8,159],[-5.6,160.15]])assert.equal(at(x,y,2).part,'Anterior atlanto-occipital membrane');
  assert.equal(at(7.6,156.8,2).part,'Tectorial membrane');
  // At the back rim the dura turns into the canal in one curve: its face falls steadily towards the cord.
  let py=0;
  for(let x=23.66;x<27;x+=0.06){let y=155.4;while(at(x,y,2).organ!=='Dura mater'&&y<160)y+=0.02;
    if(x>23.7&&x<24.9)assert(y<py+0.03&&py-y<0.35,'back rim at '+x+': '+py+' to '+y);py=y}
}
console.log('Atlas, craniocervical junction, 23 discs and 46 endplates, spinal ligaments, sacral fusion and both symphyses passed in both anatomies.');
