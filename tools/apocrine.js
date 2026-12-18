// Follow the open lumen of an apocrine sweat gland, including both bends.
// Use the built slide, independent of the renderer's hair and gland coordinates.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const path=[[172351.2,398228.5],[172053.1,398513.8],[170708,399492],[170696.6,399583.1]];
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [0.5,2,4,8]){
    const labels=[];
    for(let i=1;i<path.length;i++){
      const [x,y]=path[i-1],[u,v]=path[i],n=Math.ceil(Math.hypot(u-x,v-y));
      for(let j=0;j<=n;j++){
        const a=E.identify(x+(u-x)*j/n,y+(v-y)*j/n,px);
        assert.equal(a.organ,'Skin');
        if(a.part!==labels.at(-1))labels.push(a.part);
        assert(a.rgb[1]>215,'blocked apocrine lumen at segment '+i+', step '+j)
      }
    }
    assert.deepEqual(labels,['Apocrine gland · lumen','Apocrine duct','Follicular canal']);
    for(const sign of [-1,1]){
      const profile=d=>E.identify(171380.55+sign*d*0.588,399002.9+sign*d*0.809,px);
      assert.equal(profile(10).part,'Apocrine duct');
      assert(profile(10).rgb[1]<200);
      assert.equal(profile(22).part,'Reticular dermis')
    }
  }
  // The other axilla shows an off-axis hair. The duct turns out of the section.
  assert.equal(E.identify(-171210.1,396070.9,1).part,'Apocrine duct');
  const loop=(x,y)=>E.identify(x,y,0.5).part;
  assert.equal(loop(94436.5,1752590),'Capillary loop');
  for(let y=1752560;y<=1752590;y+=5){
    let arms=0,prev=false;
    for(let x=94410;x<=94480;x++){
      const vessel=loop(x,y)==='Capillary loop';
      if(vessel&&!prev)arms++;
      prev=vessel
    }
    assert.equal(arms,2,'two limbs of the papillary loop at '+y)
  }
}
console.log('Open apocrine lumen to follicle, duct walls, opposite axilla and papillary loop in both sexes')
