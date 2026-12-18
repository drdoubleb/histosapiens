// Check the side branches and the colour of the lumina on the slide.
// Distances in um. The named lobular cells resolve at high power only.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib');
const E=engine(BUILD);
function trace(px,x,y,u,v,expected){
  const parts=[];
  for(let i=0;i<=200;i++){
    const X=x+(u-x)*i/200,Y=y+(v-y)*i/200,q=E.identify(X,Y,px);
    if(q.part!==parts.at(-1))parts.push(q.part);
    if(q.part.includes('duct')||q.part==='Follicular canal')
      assert(q.rgb[1]>185,'occluded '+q.part+' at '+X+', '+Y+' px '+px)}
  assert.deepEqual(parts,expected)
}
const levels=[0.5,1,1.99,2.01,4,4.99,5.01,7,11.99,12.01,16,24];
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const px of levels){
    const at=(x,y)=>E.identify(x,y,px).part;
    assert.equal(at(-5670,740),px<=2?'Sebocyte':'Sebaceous gland');
    assert.equal(at(-5690,800),px<=2?'Germinative cell':'Sebaceous gland');
    trace(px,-5704,582,-5593,481,['Sebaceous duct',px<12?'Follicular canal':'Hair follicle']);
  }
  // Neither side of the duct should flash when the individual follicles disappear.
  for(const x of [-5654,-5639,-5624]){
    const a=E.identify(x,514,55.99),b=E.identify(x,514,56);
    assert.equal(a.part,'Sebaceous duct');
    assert.equal(b.part,'Dermis');
    assert(a.rgb.every((v,i)=>Math.abs(v-b.rgb[i])<2),'duct fade at '+x)
  }
  // Compare whole fields within the same lobules. The outer row must
  // be more basophilic, and the disintegrating centre must lose nuclei.
  const group={};
  for(let x=-5785;x<-5570;x+=2)for(let y=565;y<900;y+=2){
    const p=E.identify(x,y,0.5),g=group[p.part]||(group[p.part]=[]);
    g.push(p.rgb[0])
  }
  const mean=k=>group[k].reduce((a,b)=>a+b)/group[k].length;
  assert(mean('Germinative cell')+30<mean('Sebocyte'));
  assert(mean('Sebocyte')+4<mean('Sebum'));
  E.setPlane(1);
  for(const px of levels){
    const at=(x,y)=>E.identify(x,y,px).part;
    assert.equal(at(-86355.5,112393.9),'Gland of Zeis');
    assert.equal(at(-82560,108969),'Meibomian gland');
    if(px<12)trace(px,-108920,134731,-108793,134736,['Follicular canal','Sebaceous duct']);
    if(!sex){
      trace(px,-122494,422591,-122540,422711,
        ['Sebaceous gland','Sebaceous duct','Areolar gland · duct','Sebaceous duct','Sebaceous gland']);
      trace(px,-122905,422484.645,-122517,422648,
        ['','Areolar gland · opening','Areolar gland · duct'])
    }
  }
}
console.log('sebaceous: scalp maturation, follicular and areolar outlets, lid glands passed across zoom levels');
