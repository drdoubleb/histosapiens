// Run after node build.js. Check the insertions as well as the individual
// layers of the valve leaflets (tools/valves.js).
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [1,4,16]){
    function hit(x,y){return E.identify(x*1000,y*1000,px)}
    function line(a,b,check){
      for(let i=0;i<=400;i++){
        const x=a[0]+(b[0]-a[0])*i/400,y=a[1]+(b[1]-a[1])*i/400,p=hit(x,y);
        assert.ok(check(p),x+', '+y+' at '+px+' um: '+p.organ+' / '+p.part)}}
    // The pulmonary hinge sits on a myocardial ridge with blood between
    // the ridge and the mobile part of the tricuspid leaflet.
    assert.equal(hit(-13.1,450.8).organ,'Tricuspid valve');
    assert.equal(hit(-12.63,450.8).part,'Blood');
    assert.equal(hit(-11.95,450.8).part,'Supraventricular crest');
    assert.equal(hit(-11.4,450.8).organ,'Pulmonary valve');
    if(px===1){
      const labels=new Set();
      for(let i=-450;i<=450;i++)labels.add(hit(39.75+i/1000,467).part);
      for(const part of ['Blood','Endothelium','Chorda tendinea'])assert.ok(labels.has(part),part)}
    for(const [valve,tip,side,head,base] of [
      ['Tricuspid',[-19,462],[-20.3,458],[-23,477],[-32,499]],
      ['Tricuspid',[-15.5,462],[-14.3,458],[-8,479],[0,501]],
      ['Mitral',[43,459],[41.4,455],[36.5,475],[35.5,501]],
      ['Mitral',[48,455],[49.2,451],[56,473],[70,501]]]){
      const fork=tip.map((v,k)=>v+(head[k]-v)*0.46);
      const cord=p=>(p.organ===valve+' valve'&&p.part!=='Endothelium')||p.part==='Chorda tendinea';
      line(tip,head,cord);
      line(side,fork,cord);
      assert.equal(hit(...fork).part,'Chorda tendinea');
      line(head,base,p=>p.part==='Papillary muscle'||p.organ==='Heart'||cord(p));
      assert.equal(hit(...head.map((v,k)=>v+(base[k]-v)/3)).part,'Papillary muscle');
      assert.equal(hit(...base).organ,'Heart')}
  }
}

// Look on either side of each semilunar pair. The part of the great
// vessel's outline below a cusp must be identified as ventricular.
for(const [pl,x,y,up,down] of [[0,27.7,437.8,'Aorta','Left ventricle'],[0,-8.3,451.5,'Pulmonary trunk','Right ventricle'],
 [1,-39.28,435.95,'Ascending aorta','Left ventricle'],[1,-32.72,435.95,'Ascending aorta','Left ventricle']]){
  E.setPlane(pl);
  for(const sex of [0,1]){
    E.setSex(sex);
    for(const px of [1,4,16]){
      for(const [dy,want] of [[-1,up],[1,down]])assert.equal(E.identify(x*1000,(y+dy)*1000,px).organ,want,x+' '+dy+' '+px)
    }
  }
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [1,4,16]){
    // Follow a column of blood through the open mitral valve.
    const seen=[];
    for(let j=0;j<=800;j++){
      const y=423+0.06*j,x=-19-Math.max(0,y-431)*0.278;
      const q=E.identify(x*1000,y*1000,px);
      assert.ok(['Blood','Leukocyte','Monocyte','Basophil','Platelet'].includes(q.part),q.part+' at '+x+', '+y);
      if(seen.at(-1)!==q.organ)seen.push(q.organ)
    }
    assert.deepEqual(seen,['Left atrium','Left ventricle']);
    for(const [x,y,dx,dy,name] of [[-43.45,436.1,-1,0,'Aortic'],[-28.54,436.1,1,0,'Aortic'],
      [-25.88,437.9,-1,0,'Mitral'],[-15.81,438.3,1,0,'Mitral']]){
      const at=t=>E.identify((x+t*dx)*1000,(y+t*dy)*1000,px);
      assert.equal(at(0).organ,name+' valve');
      assert.notEqual(at(0.74).organ,name+' valve');
      for(let j=0;j<=74;j++)assert.notEqual(at(j/100).part,'Blood',name+' hinge at '+x)
    }
    assert.equal(E.identify(-26440,436750,px).part,'Aortomitral curtain')
  }
}
// Upstream of the pulmonary cusps, a tile that included the annulus
// could once show myocardium where a closer view showed arterial wall.
E.setPlane(0);
const N=64,buf=new Uint8ClampedArray(4*N*N);
for(const [x,y] of [[-7977.3,435005.5],[-8489.3,434493.5],[-8403.9,434660.9],[-8531.9,434660.9]]){
  for(const px of [128,250]){
    const point=E.identify(x,y,px);
    assert.equal(point.organ,'Pulmonary trunk');
    E.renderTile(x-32.5*px,y-2.5*px,px,N,buf);
    for(let k=0;k<3;k++)assert.ok(Math.abs(buf[4*(2*N+32)+k]-point.rgb[k])<=0.51,'pulmonary wall '+x+', '+y);
  }
}
console.log('Cardiac valves in both planes, papillary muscles and chordae, inlet and outflow labels passed.');
