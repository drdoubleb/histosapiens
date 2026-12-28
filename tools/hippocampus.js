// The adult hippocampal body in coronal section. Coordinates in µm.
const assert=require('node:assert/strict'),{engine,space}=require('./lib'),E=engine();
for(const sex of [0,1])for(const side of [-1,1]){
  E.setSex(sex);
  const at=(x,y,px)=>E.identify(side*x,y,px);
  for(const px of [0.5,4,16,64]){
    // Follow the ventricular floor from its ependymal lining to the
    // alveus. White fibres continue medially into the fimbria.
    for(const [x,top,layer] of [[24570,96900,'Fimbria'],[29000,96400,'Alveus'],[31000,97200,'Alveus']]){
      const names=[];
      for(let y=top;y<=top+1100;y+=3){
        const q=at(x,y,px),name=q.organ==='Fimbria'?q.organ:q.part;
        if(names.at(-1)!==name)names.push(name)}
      assert.deepEqual(names.slice(0,3),['Temporal horn','Ependyma',layer])}
    for(let x=23500;x<=26600;x+=5){
      const q=at(x,97350,px);
      assert.ok(q.organ==='Fimbria'||q.part==='Alveus','fimbria separated from alveus at '+x)}
    if(px<40){
      assert.equal(at(26700,97900,px).part,'Stratum oriens');
      assert.equal(at(26700,98700,px).part,'Stratum radiatum');
      assert.equal(at(26700,99700,px).part,'Dentate gyrus · hilus');
      assert.equal(at(26700,101400,px).part,'Dentate gyrus · molecular layer')}
    // The hippocampal sulcus opens into the ambient cistern. Its lower
    // bank is continuous with the subiculum, free of a rim of alveus.
    for(let x=19700;x<=23500;x+=5)
      assert.ok(['Subarachnoid space','Hippocampal sulcus'].includes(space(at(x,101640,px)).part),'closed sulcus at '+x);
    assert.equal(at(22700,103000,px).part,'Subiculum');
    for(let y=103720;y<=105000;y+=10)assert.notEqual(at(27000,y,px).part,'Alveus')}
  // A vertical cut crosses Ammon's horn above and below, with its
  // returning end between the two blades of the dentate gyrus.
  for(const px of [8,16,40,41,64]){
    const rows=[];
    for(let y=97900;y<=104600;y+=10){
      const p=at(26700,y,px).part;
      const band=p==='Stratum pyramidale'||p==='Pyramidal layer'||p.endsWith(' · pyramidal neuron')?'CA':
        p==='Dentate gyrus · granule cell layer'||p==='Dentate gyrus'?'DG':'';
      if(band!==rows.at(-1))rows.push(band)}
    assert.deepEqual(rows.filter(Boolean),['CA','DG','CA','DG','CA'])}
  // Both kinds of modelled hilar neurons occupy the polymorphic layer.
  // Their parent region should be recovered as the somata fade at low power.
  const hilus=side>0?[[26758,99714],[26714,99660]]:[[26744,99752],[26778,99704]];
  for(const [i,[x,y]] of hilus.entries()){
    for(const p of [0.25,0.5,1,2,4])assert.equal(at(x,y,p).part,i?'Hilar interneuron':'Hilar mossy cell');
    assert.equal(at(x,y,16).part,'Dentate gyrus · hilus')
  }
  // At high power the same four fields contain identifiable cell bodies.
  const cells=side>0?[[29638.5,102372.5],[29783.5,98786],[25291.5,98826.5],[25154.5,99937]]:
    [[29643,102374],[29803,98805.5],[25299.5,98830],[25173.5,99961]];
  for(const px of [0.25,0.5,1]){
    assert.equal(at(26270,101270,px).part,'Dentate gyrus · granule cell layer');
    cells.forEach(([x,y],i)=>assert.equal(at(x,y,px).part,'CA'+(i+1)+' · pyramidal neuron'))}
}
// Measure isolated somata on the slide, including the mirrored bank. In each
// field the long axes mostly follow the local normal towards radiatum, but
// sections across the soma should also yield some nearly circular profiles.
function checkProfiles(x,y,field,dx,dy){
  const N=310,mask=new Uint8Array(N*N);
  for(let k=0;k<mask.length;k++)
    mask[k]=E.identify(x+(k%N-N/2)*.5,y+((k/N|0)-N/2)*.5,.5).part===field;
  let total=0,aligned=0,round=0;
  for(let k=0;k<mask.length;k++)if(mask[k]){
    const stack=[k];mask[k]=0;
    let X=0,Y=0,XX=0,XY=0,YY=0,n=0,edge=false;
    while(stack.length){
      const u=stack.pop(),i=u%N,j=u/N|0;
      if(!i||!j||i===N-1||j===N-1)edge=true;
      n++;X+=i;Y+=j;XX+=i*i;XY+=i*j;YY+=j*j;
      for(const v of [u+1,u-1,u+N,u-N])if(mask[v]){mask[v]=0;stack.push(v)}
    }
    if(edge||n<310||n>2000)continue;  // clipped, very small or confluent
    X/=n;Y/=n;
    const xx=XX/n-X*X,yy=YY/n-Y*Y,xy=XY/n-X*Y,r=Math.hypot(xx-yy,2*xy);
    const ratio=Math.sqrt((xx+yy+r)/(xx+yy-r)),angle=Math.atan2(2*xy,xx-yy)/2;
    total++;
    if(ratio<1.25)round++;
    if(ratio>1.35&&Math.abs(dx*Math.cos(angle)+dy*Math.sin(angle))>.85)aligned++;
  }
  assert(total>=10&&round>=1&&aligned>=total*.4,
    field+' at '+x+','+y+' had '+round+' round and '+aligned+' elongated, aligned profiles of '+total);
}
for(const side of [-1,1]){
  checkProfiles(side*29638.5,102371.5,'CA1 · pyramidal neuron',side*-.4,-.92);
  checkProfiles(side*25294,98824,'CA3 · pyramidal neuron',side*.38,.92);
}
// Check that mossy cells cover more of a field than scattered interneurons,
// with neuropil remaining visible on each side of the section.
for(const side of [-1,1]){
  let large=0,small=0;
  for(let x=26500;x<26900;x+=4)for(let y=99550;y<99850;y+=4){
    const name=E.identify(side*x,y,1).part;
    if(name==='Hilar mossy cell')large++;
    if(name==='Hilar interneuron')small++;
  }
  assert(small>=20&&large>small&&large<1200,'unexpected hilar coverage '+[small,large])
}
console.log('Hippocampal layers, sulcus, ventricular floor, pyramidal and hilar profiles passed bilaterally.');
