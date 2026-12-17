// Coronal stomach. Run node tools/gastric-vessels.js after node build.js.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const {org,crSpline,sdf}=require('./debug').ev('({org:plane().ORG,crSpline,sdf})');
const artery='Left gastric artery',vein='Left gastric vein';
const at=(x,y,px)=>E.identify(x*1000,y*1000,px);

// The first part of the duodenum hides the portal confluence and part of
// the artery. Trace both lumens through it, independently of drawing order.
function course(name,parent,path){
  const a=org.find(o=>o.name===name),p=org.find(o=>o.name===parent);
  assert.ok(a.vj.some(j=>j.o===p)&&p.vj.some(j=>j.o===a));
  const c=crSpline(path,false,0.1);
  assert.ok(sdf(p.sh,c[0],c[1])<0);
  for(let i=0;i<c.length;i+=2)assert.ok(sdf(a.sh,c[i],c[i+1])<0,name+' at '+c[i]+', '+c[i+1])}
course(artery,'Hepatic artery',[[3.45,688.7],[2.95,685.8],[3.3,682.7],[6,676],[11,665],[18,655],[24,644],[28,631],[29,617],[32,605],[37,595],[40,590]]);
course(vein,'Portal vein',[[-16,679],[-8,667],[2,656],[13,645],[20,632],[22.5,620],[26,605],[30,598],[36,594.8],[43,598],[51,602],[56,606],[59,613],[58,624],[54,633],[47,639],[39,643],[34,651],[32,656]]);

for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [1,16,65]){
    for(const [x,y,name] of [[3.45,688.7,'Coeliac trunk'],[3,685.8,artery],[6,676,'Duodenum'],[11,665,artery],
      [29,617,artery],[37,595,artery],[37,579,artery+' · oesophageal branch'],[44.8,594,artery],
      [61,604,artery],[63,621,artery],[54,638,artery],[34,651,vein],[59,613,vein],[43,598,vein],
      [30,598,vein],[22.5,620,vein],[-8,667,vein],[-16,679,'Duodenum']]){
      assert.equal(at(x,y,px).organ,name,[x,y,px].join(' '))}
    // Trace the open mouth of the left gastric artery from the coeliac trunk.
    for(let i=0;i<=400;i++){
      const q=at(3.45-i*0.00125,688.7-i*0.01,px);
      assert.ok(q.organ===artery||q.organ==='Coeliac trunk',q.organ);
      assert.ok(['Blood','Leukocyte','Platelet','Monocyte','Basophil'].includes(q.part),q.part)}
    for(const [x,y,name] of [[29,617,artery],[22.5,620,vein]])for(const side of [-1,1]){
      const seen=new Set();
      for(let i=0;i<=200;i++){
        const q=at(x+side*i/100,y,px);
        if(q.organ!==name)break;
        seen.add(q.part)}
      for(const part of ['Blood','Tunica media','Adventitia'])assert.ok(seen.has(part),name+' '+part)}}
  // Mixing wall patterns using the wrong vessel's perimeter produced a
  // black and white crack across both the gastric and the splenic ostia.
  for(const px of [1,4])for(const [x,y] of [[4.55,686.2],[11.08,689.22]])for(let i=-200;i<=200;i++){
    const {rgb}=at(x,y+i/1000,px);
    assert.ok(rgb.every(v=>v>1&&v<250),[x,y+i/1000,px,rgb].join(' '))}
}
console.log('Left gastric vessels, hidden confluence and coeliac wall passed in both anatomies.');
