// Trace the passage and both sides of each valve lip in the coronal section.
// All positions and distances below are in micrometres.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib');
const E=engine(BUILD,0);
function passage(){
  for(const px of [1,16,64])for(let x=-119000;x<=-104000;x+=40){
    const y=803550+0.26*Math.max(0,x+114000);
    for(let i=-360;i<=360;i+=60)
      assert.equal(E.identify(x,y+i,px).part,'Lumen','blocked at '+x+', '+(y+i)+' at '+px)}
}
function lip(side,mid,sign){
  const name='Ileocecal valve · '+side+' lip',inner=new Set(),outer=new Set();
  for(let x=-114620;x<=-113950;x+=29){
    let muscle=0;
    for(let i=-1650;i<=1970;i+=5){
      const q=E.identify(x,mid+sign*i,0.6);
      if(q.organ!==name)continue;
      if(q.part==='Circular smooth muscle')muscle+=5;
      (i>0?inner:outer).add(q.part)}
    assert.ok(muscle>160&&muscle<630,side+' lip lost its muscle at '+x)}
  for(const p of ['Crypt lumen','Goblet cell','Lamina propria','Muscularis mucosae','Submucosa'])
    assert.ok(inner.has(p)&&outer.has(p),name+' missing '+p);
  for(const p of ['Villus epithelium','Lacteal','Paneth cell'])
    assert.ok(inner.has(p)&&!outer.has(p),name+' misplaced '+p)
}
for(const sex of [0,1]){
  E.setSex(sex);
  passage();lip('upper',800900,1);lip('lower',806120,-1);
  // The original rounded corner now lies deep in each lip. No leftover
  // islands of epithelium or muscularis mucosae should remain in its core.
  for(const [cx,cy] of [[-111410,799740],[-110700,808170]])
    for(let x=cx-205;x<=cx+205;x+=7)for(let y=cy-165;y<=cy+165;y+=7){
      const q=E.identify(x,y,1);
      assert.match(q.part,/^(Submucosa|Circular smooth muscle|Muscularis propria|Blood)/,'unexpected '+q.part+' at '+x+', '+y)}}
console.log('Ileocecal valve passed in both anatomies. Open lumen, paired muscle cores, villi confined to the ileal faces.');
