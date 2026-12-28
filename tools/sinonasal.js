// Sagittal sections. Follow each lining across the airway, then sample it along the wall.
// Follow the marrow, the two tables and the dura of the frontal bone from the forehead to the back of the orbital roof, and the sphenoid round the
// optic canal, the pituitary and the clivus.
// All distances here are in µm. Run after node build.js.
const assert=require('node:assert/strict'),{BUILD,engine,blood,space}=require('./lib');
const E=engine(BUILD,1);
const at=(x,y,px=0.5)=>E.identify(x,y,px);
function across(x,y,step,organ,expected){
  const found=[];
  for(const [offset,name] of expected){
    const p=at(x,y+step*offset);
    assert.equal(p.organ,organ,organ+' at '+x+', '+(y+step*offset));
    found.push(p.part)}
  assert.deepEqual(found,expected.map(e=>e[1]),organ)}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [x,y,name] of [[-85000,86697,'Frontal sinus'],[-21000,115089,'Sphenoid sinus']]){
    across(x,y,-1,name,[[-10,'Air space'],[-3,'Cilia'],[15,'Respiratory epithelium'],[70,'Lamina propria'],[140,'Periosteum'],[190,'Cortical bone']]);
    let darkest=255,lightest=0,w=0;
    for(let z=1;z<50;z++){
      const p=at(x,y-z);
      if(p.part==='Basement membrane')break;
      w++;darkest=Math.min(darkest,p.rgb[1]);lightest=Math.max(lightest,p.rgb[1])}
    assert(w>=27&&w<40,'thin sinus epithelium');
    assert(lightest-darkest>70,'distinct nuclei in '+name)}
  for(const [x,y,name] of [[-67000,140100,'Inferior turbinate'],[-62000,134298,'Middle turbinate']]){
    across(x,y,1,name,[[-3,'Cilia'],[10,'Respiratory epithelium'],[48,'Basement membrane'],[70,'Lamina propria'],
      [303,'Trabecula'],[1197,'Trabecula'],[1210,'Periosteum'],[1320,'Cortical bone']])}
  across(-49400,130225,1,'Superior turbinate',[[10,'Olfactory epithelium · supporting cells'],[40,'Olfactory epithelium · receptor neurons'],
    [70,'Olfactory epithelium · basal cells'],[210,'Olfactory nerve bundle'],[1000,'Periosteum'],[1200,'Cortical bone']]);
  // The conchae must be separate, with a patent passage from the vestibule to the nasopharynx.
  for(const px of [0.5,4,16,64]){
    for(const [x,y] of [[-53500,130600],[-53500,134500],[-62000,139000]])assert.equal(at(x,y,px).part,'Lumen');
    for(let x=-93000;x<-22000;x+=125)assert.equal(at(x,147000,px).part,'Lumen','airway at '+x)}
  // The frontal bone is one bone. On each line from the orbit or the forehead to the brain the layers come in order and once each, and between
  // the tables there is only marrow, trabecular bone or the frontal sinus.
  const walk=(x0,y0,x1,y1)=>{
    const n=Math.round(Math.hypot(x1-x0,y1-y0)/12),seen=[];
    for(let i=0;i<=n;i++){
      const p=at(x0+(x1-x0)*i/n,y0+(y1-y0)*i/n,8),o=p.organ;
      const k=/^(Frontal bone|Sphenoid bone|Skull)$/.test(o)?p.part==='Periosteum'?'periosteum':p.part==='Cortical bone'||p.part==='Haversian canal'?'cortex':'marrow':
        o==='Frontal sinus'?'marrow':o==='Dura mater'?'dura':o==='Basilar artery'?'artery':o==='Meninges'||o==='Cerebrum'?'brain':/^Pituitary/.test(o)?'gland':o==='Optic nerve'?'nerve':o==='Pons'||o==='Brainstem'?'pons':o==='Skeletal muscle'?'muscle':'outside';
      if(k!==seen[seen.length-1])seen.push(k)}
    return seen.join(' ').replace(/cortex( marrow cortex)+/,'cortex marrow cortex')};
  for(const [a,b] of [[[-84500,64000],[-73000,68000]],[[-88000,74000],[-73000,76000]],[[-91500,82000],[-72000,82000]],[[-93500,96000],[-71000,94000]],
    [[-80000,107000],[-70000,94000]],[[-74000,107000],[-68000,94000]],[[-66000,107000],[-63000,95000]],[[-56000,109000],[-54000,97000]],[[-50400,111000],[-48900,99500]],[[-44800,112000],[-42800,100500]]]){
    const s=walk(...a,...b);
    assert(/(outside|muscle) periosteum cortex marrow cortex (periosteum )?dura brain$/.test(s),'frontal bone from '+a+': '+s)}
  // So is the body of the sphenoid. Bone lies between the pituitary and the cistern in front of the pons, all round the optic canal, and down to the
  // lining of the nasopharynx.
  for(const [name,a,b,want] of [
    ['planum',[-19.8,105.5],[-22,111],/^brain dura (periosteum )?cortex marrow$/],
    ['floor of the sella',[-13.5,113],[-13.5,121],/^gland dura (periosteum )?cortex marrow$/],
    ['dorsum sellae',[-10,113.6],[2.5,113.6],/^gland dura (periosteum )?cortex (marrow cortex )?(periosteum )?dura brain artery brain pons$/],
    ['clivus',[-6,122],[5,122],/^marrow cortex (periosteum )?dura brain artery brain pons$/],
    ['clivus, lower part',[-1,128],[10,128],/^marrow cortex (periosteum )?dura brain pons$/],
    ['roof of the nasopharynx',[-30,114],[-30,125],/^marrow cortex periosteum outside$/],
    ['bone over the pharyngeal tonsil',[-20,123.2],[-22,128],/^marrow cortex periosteum outside$/],
    ['optic canal',[-38.5,105.5],[-32.5,117],/^marrow cortex periosteum nerve periosteum cortex marrow$/],
    ['apex of the orbit',[-45,119.5],[-37,120.5],/^outside periosteum cortex marrow$/]]){
    const s=walk(...a.concat(b).map(v=>v*1000));assert(want.test(s),name+': '+s)}
  // The orbital roof is two bones. The suture between them runs from the dura to the orbit, with cortex on either side of it.
  for(let y=102600;y<=107200;y+=200){
    const seen=[];let w=0;
    for(let x=-49500;x<-44500;x+=12){const p=at(x,y,2);if(p.part==='Sphenofrontal suture'){w+=12;if(seen[seen.length-1]!=='suture')seen.push('suture')}
      else if(/Cortical bone|Periosteum/.test(p.part)&&seen[seen.length-1]!==p.organ)seen.push(p.organ)}
    if(y>102900&&y<106600)assert.deepEqual(seen,['Frontal bone','suture','Sphenoid bone'],'suture at '+y);
    assert(w>=150&&w<=520,'width of the suture '+w)}
  // The diaphragma sellae: a shelf of dura from either rim, with the arachnoid on it, open round the stalk. The gland lies under both.
  const over=x=>{const o=[];for(let y=107600;y<110600;y+=5){const p=at(x,y,1),k=/^Pituitary (gland|· )/.test(p.organ)?'gland':p.organ==='Pituitary stalk'?'stalk':p.organ==='Diaphragma sellae'?'shelf':/intercavernous/.test(p.organ)?'sinus':
    p.part==='Arachnoid mater'?'arachnoid':p.organ==='Meninges'?'csf':p.organ;if(o[o.length-1]!==k)o.push(k)}return o.join(' ')};
  for(const x of [-16800,-16000,-10900,-10300])assert.match(over(x),/^csf arachnoid (csf arachnoid )*shelf gland/,'diaphragma at '+x+': '+over(x));
  for(const x of [-17500,-9520])assert.match(over(x),/^csf arachnoid (csf arachnoid )*shelf sinus shelf gland/,'intercavernous sinus at '+x+': '+over(x));
  for(const x of [-14500,-12000])assert.match(over(x),/^csf arachnoid (csf arachnoid )*(shelf )?gland/,'opening at '+x+': '+over(x));
  assert.match(over(-13400),/stalk/);
  let open=0;for(let x=-17000;x<-10500;x+=20){let n=0;for(let y=107900;y<109200;y+=8)if(at(x,y,1).organ==='Diaphragma sellae')n+=8;if(n<40)open+=20}
  assert(open>2500&&open<6000,'opening of the diaphragma '+open);
  // Follow the whole prepontine interval up the clivus. The oblique
  // section of the basilar artery must have fluid on both sides.
  for(let y=111000;y<=128000;y+=125){
    const seq=[];
    let width=0,artery=0,front=0,back=0;
    for(let x=-6500;x<=11000;x+=16){
      const q=space(at(x,y,8)),n=q.organ;
      if(!seq.length&&n!=='Dura mater')continue;
      if(n==='Meninges')width+=16;
      if(n==='Basilar artery')artery+=16;
      if(q.part==='Subarachnoid space'){if(artery)back+=16;else front+=16}
      if(n!==seq.at(-1))seq.push(n);
      if(n==='Brainstem')break
    }
    assert.match(seq.join(' '),/^Dura mater (Basilar venous plexus Dura mater )?Meninges (Basilar artery Meninges )?Brainstem$/,'clival layers at '+y);
    if(artery)assert(front>300&&back>300,'CSF beside the basilar artery at '+y);
    if(y>=116000&&y<=119000)assert(artery>3000&&artery<3600,'basilar diameter at '+y);
    width+=artery;
    if(y>=113000&&y<=126000)assert(width>3000&&width<7000,'prepontine gap '+width+' µm at '+y)
  }
  // The intracranial artery has a single elastic lamina beneath the
  // endothelium and a thin adventitia, free of vasa vasorum.
  for(const side of [-1,1])for(const px of [1,4,16]){
    const seq=[];
    for(let r=1340;r<=1690;r+=0.5){
      const q=space(at(-380+side*r,117500,px)),p=blood.has(q.part)?'Blood':q.part;
      assert.equal(q.organ,p==='Subarachnoid space'?'Meninges':'Basilar artery');
      if(p!=='Elastic fibre'&&seq.at(-1)!==p)seq.push(p)
    }
    const lining=px===16?[]:[px===1?'Endothelium':'Tunica intima','Internal elastic lamina'];
    assert.deepEqual(seq,['Blood',...lining,'Tunica media','Adventitia','Subarachnoid space'])
  }
  // Channels of the basilar plexus lie within the dura of the clivus.
  for(const [x,y] of [[-3000,118000],[20,123800],[3850,131000]]){
    const o=[];for(let u=-900;u<900;u+=10){const p=at(x+u,y,1),k=p.organ==='Basilar venous plexus'?'channel':p.organ==='Dura mater'?'dura':/bone/.test(p.organ)?'bone':'inner';if(o[o.length-1]!==k)o.push(k)}
    assert.equal(o.join(' '),'bone dura channel dura inner','basilar plexus at '+y)}
  // The prevertebral muscles fill the space between the pharynx and the spine, down to the fat of the mediastinum, and none of it is left to the wall.
  for(const [x,y,name] of [[-10500,140000,'Longus capitis'],[-3500,146000,'Rectus capitis anterior'],[-12300,182000,'Longus capitis'],[-10600,182000,'Longus colli'],[-8500,250000,'Longus colli'],[-4500,296000,'Longus colli']]){
    assert.equal(at(x,y,4).organ,name);assert.match(at(x,y,4).part,/Skeletal muscle|Perimysium/)}
  for(const x of [-12800,-10500,-8000]){let y=127000;while(/^Sphenoid/.test(at(x,y,2).organ))y+=10;   // (from bone straight into tendon)
    const p=at(x,y+60,2);assert.equal(p.organ+' '+p.part,'Longus capitis Tendon')}
  for(let y=127500;y<316000;y+=830)for(let x=y<250000?-17000:-15000;x<4000;x+=190)assert.notEqual(at(x,y,4).organ,'Skeletal muscle','unnamed muscle at '+x+', '+y);
  // None of the body wall is left between bone, orbit and nasal lining.
  for(let x=-54000;x<-20000;x+=190)for(let y=109000;y<124000;y+=190){const p=at(x,y,4);
    assert(p.organ!=='Skeletal muscle'&&p.organ!=='Skull',p.organ+' at '+x+', '+y)}
  // Both recti arise from the common tendinous ring, which reaches the bone at the canal.
  for(const [x,y] of [[-40250,111500],[-40000,116800]])assert.equal(at(x,y).part,'Tendon of origin');
  // Respiratory epithelium over the adenoid and a squamous-lined crypt in the tongue base.
  across(-24500,127950,1,'Pharyngeal tonsil',[[-1150,'Germinal centre'],[0,'Respiratory epithelium'],[42,'Cilia']]);
  across(-26300,185000,1,'Lingual tonsil',[[-100,'Stratified squamous epithelium'],[0,'Lumen'],[100,'Stratified squamous epithelium'],[400,'Diffuse lymphoid tissue']])}
const names=new Set();
for(let x=-67500;x<-66500;x+=8)for(let y=140210;y<140386;y+=7)names.add(at(x,y).part);
for(const name of ['Serous gland','Mucous gland','Gland lumen'])assert(names.has(name),name);
console.log('Sinus walls, frontal bone, sphenoid, sella, prevertebral muscles, conchae, airway and tonsil linings passed');
