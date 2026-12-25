// Matched left supraclavicular node and iliac marrow. Coordinates in µm.
const assert=require('node:assert/strict'),{engine,fitHE}=require('../lib.js'),E=engine();
const at=(x,y,px=0.25)=>E.identify(x,y,px);
const hematoxylin=x=>fitHE(at(x,289423,8).rgb).H;
const panel=['cd20','cd3','cd5','cd23','cyclind1','cd10','bcl2','ki67','pax5'];
// Fractions of stained area in matched fields, not clinical cell counts.
function field(x,y,modes=panel,n=48){
  const result={},pixels=new Uint8ClampedArray(n*n*4);
  for(const mode of modes){
    E.setStain(mode);
    E.renderTile(x-n/2,y-n/2,1,n,pixels);
    let brown=0;
    for(let k=0;k<pixels.length;k+=4)
      if(pixels[k]>pixels[k+2]+13&&pixels[k]>pixels[k+1]+8)brown++;
    result[mode]=brown/(n*n)
  }
  E.setStain();
  return result
}
function positive(mode,x,y){
  E.setStain(mode);
  const [r,,b]=at(x,y).rgb;
  E.setStain();
  return r-b>30
}
// Check the positive markers at a nucleus and its rim across the panel.
function profile(x,y,...expected){
  assert.deepEqual(panel.filter(mode=>positive(mode,x,y)),expected,at(x,y).part+' at '+x+', '+y)
}
// The green channel separates pale follicles from dense lymphocytes.
// Compare patches of the same physical size as the cells resolve.
function brightness(x,y,px){
  const n=Math.round(110/px),pixels=new Uint8ClampedArray(n*n*4);
  E.renderTile(x-n*px/2,y-n*px/2,px,n,pixels);
  let total=0;
  for(let i=1;i<pixels.length;i+=4)total+=pixels[i];
  return total/(n*n)
}
// Projected DAB can obscure part of the blue counterstain. Look for
// both brown and blue within the PAX5-positive nuclear profiles.
function projected(x,y,mode){
  function stain(id){
    const p=new Uint8ClampedArray(128*128*4);
    E.setStain(id);E.renderTile(x-16,y-16,0.25,128,p);E.setStain();
    return p
  }
  const pax=stain('pax5'),dab=stain(mode);
  let blue=0,brown=0;
  for(let k=0;k<pax.length;k+=4)if(pax[k]-pax[k+2]>35){
    const d=dab[k]-dab[k+2];
    if(d>15)brown++;
    if(d< -5)blue++
  }
  assert(blue>100&&brown>100,mode+' overlap at '+x+': '+blue+' blue, '+brown+' brown')
}
const cases=['fl','mcl','sll','nmzl','lpl','reactive'];
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');E.setStain();
  const nearby=()=>[at(68100,281712),at(56000,282904),at(54936,285928)],
    controls=nearby(),muscle=at(56000,283614),normal=at(67771,289423);
  assert.equal(at(68100,282258).organ,'Subcutis');
  assert.equal(normal.part,'Paracortex');
  // The five lymphomas share a capsule and hilum. The smaller reactive
  // node retains its medullary sinuses. Revisit every case in reverse.
  const sites=new Map();
  for(const id of cases){
    E.setPathology(id);
    assert.deepEqual(nearby(),controls,id+' subcutis, muscle and carotid sheath');
    if(id==='reactive')assert.match(at(64650,286800).part,/Medullary sinus/);
    else{
      assert.match(at(68100,282258).part,/capsule/i);
      assert.equal(at(56000,283614).organ,muscle.organ);
      if(id!=='fl')assert.notDeepEqual(at(56000,283614),muscle,id+' displaced muscle');
      assert.equal(at(63547,291856).part,'Efferent lymphatic vessel');
      assert.equal(at(68100,282400).organ,'Level VB · Left supraclavicular node')
    }
    sites.set(id,at(67771,289423))
  }
  for(const id of cases.slice().reverse()){
    E.setPathology(id);
    assert.deepEqual(at(67771,289423),sites.get(id))
  }
  E.setPathology('');
  assert.deepEqual(at(67771,289423),normal);
  // CD5 labels background T cells. CD23 highlights follicular dendritic
  // networks. Cycling germinal center cells remain cyclin D1 negative.
  E.setPathology('reactive');
  const para=field(67400,289234),gc=field(67771,289423);
  assert(para.cd5>0.2&&para.cd3>0.2&&gc.cd5<0.1);
  assert(gc.cd23>para.cd23&&gc.ki67>0.1&&gc.cyclind1===0);
  assert(!positive('cyclind1',68310.61,290139.08),'reactive immunoblast');
  E.setPathology('fl');
  for(const px of [1.12,4.25,13])
    assert(brightness(152098,397467,px)>brightness(152205,397467,px)+13,'FL contrast at '+px);
  const fl=field(67771,289423);
  assert(fl.cd10>0.2&&fl.bcl2>0.2&&fl.cd5<0.1&&fl.cd23>0&&fl.cyclind1===0);
  assert(!positive('cyclind1',152378.5,397551.5),'FL centroblast');
  // MCL expands the mantle while sparing the germinal center.
  E.setPathology('mcl');
  for(const px of [1.12,4.42,13])
    assert(brightness(67771,289423,px)>brightness(68026,289420,px)+14,'mantle contrast at '+px);
  const center=field(67771,289423),mantle=field(68011,289423);
  assert.equal(at(67771,289423,8).part,'MCL · residual germinal center');
  for(const x of [67531,68011]){
    assert.equal(at(x,289423,8).part,'MCL · expanded mantle zone');
    assert(hematoxylin(x)>hematoxylin(67771)+0.1,'darker mantle')
  }
  assert(center.cd10>0.15&&center.cd23>0&&center.bcl2<0.1&&center.cyclind1===0);
  assert(mantle.cd20>0.2&&mantle.cd5>3*mantle.cd3&&mantle.cyclind1>0.1);
  assert(mantle.cd10+mantle.cd23===0&&mantle.ki67<center.ki67);
  profile(68042.5,289417,'cyclind1','bcl2','pax5');
  profile(68043.5,289420,'cd20','cd5','bcl2');
  // CLL/SLL has CD5 and CD23 on small B cells outside the pale centers.
  E.setPathology('sll');
  const pc=field(67771,289423),small=field(68011,289423);
  assert.equal(at(67771,289423,8).part,'CLL/SLL · proliferation center');
  assert(hematoxylin(67771)+0.1<hematoxylin(68011),'pale proliferation center');
  for(const f of [pc,small]){
    assert(f.cd20>0.1&&f.cd23>0.1&&f.cd5>3*f.cd3&&f.pax5>0.1);
    assert.equal(f.cyclind1+f.cd10,0)
  }
  assert(pc.ki67>3*small.ki67&&pc.cd20>small.cd20&&pc.cd23>small.cd23,'proliferation center');
  assert(small.cd20<mantle.cd20,'weaker CD20 in CLL/SLL');
  profile(68028.5,289416,'pax5');
  profile(68028.5,289419.5,'cd20','cd5','cd23','bcl2');
  profile(67777.5,289429.5,'cd23','ki67','pax5');
  for(const m of ['cd5','cd23','bcl2'])projected(68011,289423,m);
  // Compare the same small-cell phenotype in marrow and blood. The
  // simulated section shows lymphocytosis, not an absolute blood count.
  const marrow=field(123701,857626);
  assert(marrow.cd5>3*marrow.cd3&&marrow.cd23>marrow.cd20&&marrow.pax5>0.15);
  assert.equal(marrow.cd10+marrow.cyclind1,0);
  assert.equal(at(123674,857312).part,'CLL/SLL · interstitial infiltrate');
  profile(123701.75,857624.75,'cd20','cd5','cd23','bcl2');
  assert(positive('cd3',123705,857616)&&positive('cd5',123705,857616)&&!positive('cd23',123705,857616));
  profile(45712.2,477780.5,'pax5');
  profile(45713.95,477776.75,'cd20','cd5','cd23','bcl2');
  profile(45877.3,477801.25,'cd3','cd5','bcl2');
  assert.equal(at(45688.1,477775.1).part,'CLL/SLL · neutrophil');
  function lymphocytes(){
    let n=0;
    for(let y=477651;y<478011;y+=4)for(let x=45626;x<45986;x+=4)
      if(/lymphocyte/i.test(at(x,y).part))n++;
    return n
  }
  const cll=lymphocytes(),spared=()=>[[123381,857561],[123460,857826],[123330,857690],[124600,857750]].map(p=>at(...p)),
    controlsInMarrow=spared();
  E.setPathology('');
  assert(cll>150&&cll>5*lymphocytes());
  assert.deepEqual(spared(),controlsInMarrow);
  // A colonized NMZL follicle contains both populations within the mesh.
  E.setPathology('nmzl');
  const remnant=field(67771,289423),mixed=field(67771,289363),outer=field(68071,289423);
  assert.equal(at(67771,289363,8).part,'NMZL · colonized follicle');
  assert.equal(at(68071,289423,8).part,'NMZL · expanded marginal zone');
  assert(hematoxylin(68071)+0.08<hematoxylin(67571),'pale marginal zone beyond the residual mantle');
  assert(remnant.cd10>0.2&&remnant.bcl2<0.1&&remnant.ki67>outer.ki67);
  assert(mixed.cd23>0.05&&mixed.cd10>0.1&&mixed.bcl2>0.08);
  assert(outer.cd20>0.2&&outer.bcl2>mixed.bcl2&&outer.cd5<0.1&&outer.cd3>0);
  assert.equal(outer.cd10+outer.cd23+outer.cyclind1,0);
  profile(68028.5,289416,'pax5');
  profile(68026,289417.5,'cd20','bcl2');
  // Sample through the iliac infiltrate. LPL shares the FL field but
  // grows between the trabeculae. The plates themselves must be intact.
  E.setPathology('');
  const bone=[],outside=at(126200,858000),island=at(124600,857750);
  for(let x=122500;x<125500;x+=60)for(let y=856750;y<859250;y+=60)
    if(at(x,y,4).part==='Trabecular bone')bone.push([x,y]);
  assert(bone.length>100);
  E.setPathology('lpl');
  for(const [x,y] of bone)assert.equal(at(x,y,4).part,'Trabecular bone');
  assert.deepEqual(at(126200,858000),outside);
  assert.deepEqual(at(124600,857750),island);
  profile(123700,857860,'pax5');
  profile(123681,857944,'cd3','cd5','bcl2');
  for(const f of [field(67771,289423),field(123700,857860)]){
    assert(f.cd20>0.15&&f.bcl2>0.2&&f.pax5>0.05);
    assert(f.cd3>0&&f.cd3<0.1&&f.cd5<0.12&&f.cd5>0.5*f.cd3&&f.cd5<2*f.cd3);
    assert.equal(f.cd10+f.cd23+f.cyclind1,0)
  }
  // Kappa predominates. A nearby residual plasma cell stains for lambda.
  const plasma=field(123682,857932,['cd138','kappa','lambda'],96);
  assert(plasma.cd138>0.05&&plasma.kappa>6*plasma.lambda&&plasma.lambda>0);
  for(const [x,y,chain] of [[123682,857932,'kappa'],[123675,857940,'lambda']]){
    assert.equal(at(x,y).part,'LPL · plasma cell');
    for(const mode of ['kappa','lambda','cd138','cd20','pax5'])
      assert.equal(positive(mode,x,y),mode===chain||mode==='cd138',chain+' plasma cell '+mode)
  }
  assert(positive('kappa',123594.65,857667.94)&&!positive('lambda',123594.65,857667.94),'Dutcher body')
}
console.log('Small B-cell lymphomas, reactive follicles, matched stains and marrow passed.');
