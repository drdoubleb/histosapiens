// Sagittal eye and lids. Trace the two recti to their scleral insertions,
// the main tarsal ducts to the air and the cornea from air to aqueous.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib');
const E=engine(BUILD,1);
const paths=[
  ['Superior rectus muscle',[[-76,106.29],[-74.5,105.93],[-72,105.8],[-69,105.54],[-66,105.8],[-50,108.5],[-43,111.5]]],
  ['Inferior rectus muscle',[[-76,129.72],[-75.4,129.91],[-73,130.16],[-69,130.1],[-66,130],[-52,125],[-43,117.9]]]
];
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [0.5,4,16]){
    const at=(x,y)=>E.identify(x,y,px);
    for(const [name,path] of paths){
      const sign=name.startsWith('Superior')?-1:1;
      // No orbital fat between tendon and sclera at or before the equator.
      for(let x=-76000;x<=-73000;x+=25){
        let depth=118000+sign*11450;
        while(Math.abs(depth-118000)<12500&&at(x,depth).part==='Sclera')depth+=sign*5;
        assert.equal(at(x,depth).part,'Rectus tendon',name+' at '+x+', '+depth)}
      for(let j=1;j<path.length;j++){
        const [x,y]=path[j-1],[u,v]=path[j];
        for(let i=0;i<=100;i++){
          const a=(x+(u-x)*i/100)*1000,b=(y+(v-y)*i/100)*1000;
          assert.equal(at(a,b).organ,name,name+' at '+a+', '+b)}}
    }
    // Lines through both orifices and the first 0.75 mm of each duct.
    for(const [x,y,u,v] of [[-85802,113234,-85355,112566],[-84683,124327,-84180,124943]]){
      const seen=[];
      for(let i=0;i<=400;i++){
        const q=at(x+(u-x)*i/400,y+(v-y)*i/400);
        if(q.part!==seen.at(-1))seen.push(q.part);
        if(q.part==='Meibomian duct')assert(q.rgb[1]>185,'duct blocked by lining')}
      assert.deepEqual(seen,['Palpebral fissure','Meibomian duct'])}
    // A meridional section cuts across the sphincter and along the
    // dilator, immediately in front of the pigment epithelium.
    assert.equal(at(-82825,115650).part,'Sphincter pupillae');
    assert.equal(at(-82530,114750).part,'Dilator pupillae');
    assert.equal(at(-82510,114750).part,'Iris pigment epithelium');
    const layers=[];
    for(let x=-86325;x<=-85725;x++){
      const q=at(x,118000),p=q.part==='Keratocyte'?'Corneal stroma':q.part;
      if(p!==layers.at(-1))layers.push(p)}
    assert.deepEqual(layers,['Palpebral fissure','Corneal epithelium',"Bowman's layer",
      'Corneal stroma',"Descemet's membrane",'Corneal endothelium','Anterior chamber (aqueous)']);
    // A thin layer with individual nuclei on the aqueous side.
    const back=[];
    for(let y=117910;y<118090;y+=2){
      const row=[];
      for(let x=-85750;x<=-85732;x++){const q=at(x,y);if(q.part==='Corneal endothelium')row.push(q.rgb[0])}
      assert(row.length>=5&&row.length<=7);
      back.push(Math.min(...row))}
    if(px<1)assert(Math.min(...back)<120&&Math.max(...back)>200)
  }
}
console.log('eye: both rectus insertions, lid outlets, pupillary muscles and corneal layers passed, both sexes');
