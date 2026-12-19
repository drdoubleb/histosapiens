// A free serosal surface has one thin row of flattened nuclei. Follow
// the row across and along the free surface of the gallbladder.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine(),hit=(x,y,p=0.5)=>E.identify(x,y,p);
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  const part=(x,y,p)=>hit(x,y,p).part;
  for(const [x,y,cell] of [[45745,477800.9,'Neutrophil'],[45792.7,478155.3,'Eosinophil'],
      [45745.1,477873.2,'Circulating lymphocyte']]){
    assert.equal(part(x,y),cell);
    assert.equal(part(x,y,2),'Leukocyte');
    assert.equal(part(x,y,4),'Blood')}
  for(const [x,y,label] of [[142965.6,409779.4,'Small lymphocyte'],[143353.1,410357.6,'Plasma cell']]){
    assert.equal(part(x,y),label);
    assert.equal(part(x,y,4),'Haematopoietic marrow')}
  // The same area of the rib should have more precursors than the
  // femoral shaft. Sample area, without interpreting this as a cell count.
  function cellular(x,y){
    let erythroid=0,myeloid=0;
    for(let i=-450;i<=450;i+=9)for(let j=-450;j<=450;j+=9){
      const lab=part(x+i,y+j);
      if(/erythroid/i.test(lab))erythroid++;
      if(/myeloid|granulocyte/i.test(lab))myeloid++}
    return [erythroid,myeloid]}
  const rib=cellular(143000,410000),femur=cellular(130000,1055000);
  assert.ok(rib[1]>rib[0]&&rib.every((n,i)=>n>femur[i]&&femur[i]>0));
  assert.equal(part(-63392.5,659988.5),'Fibroblast nucleus');
  assert.equal(part(-63392.5,659988.5,4),'Serosa');
  let peaks=0,wasDark=false;
  for(let y=659910;y<660090;y++){
    const row=[];
    for(let x=-63405;x<-63290;x+=0.5){
      const q=hit(x,y);
      if(q.organ==='Gallbladder'&&q.part==='Mesothelium')row.push(q.rgb[0])}
    assert(row.length>=4&&row.length<=7,'mesothelial width at '+y);
    const dark=Math.min(...row)<140;
    if(dark&&!wasDark)peaks++;
    wasDark=dark}
  assert(peaks>=4&&peaks<=10,'surface nuclei '+peaks);
  E.setPlane(1);
  assert.equal(part(-34960.1,580000),'Mesothelium');
  assert.equal(part(-34960.1,580000,4),'Serosa')}
console.log('stroma: mesothelial row, fibroblast, circulating leukocytes and marrow composition passed');
