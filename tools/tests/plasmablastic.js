// Hard palate and matching stain controls, in µm.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine(undefined,1);
const at=(x,y,px=0.25)=>E.identify(x,y,px);
function lining(){
  const layer=[];
  for(let y=157600;y<161000;y+=2){
    const t=at(-71000,y).part;
    if(t==='Stratified squamous epithelium'||t.endsWith('attenuated mucosa'))layer.push(y)
  }
  assert.equal(layer.at(-1)-layer[0],2*(layer.length-1));
  return layer
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  const spared=()=>[at(-71000,154060),at(-72000,154940),at(-71000,162440),at(-79000,161010),at(-63000,156410)],
    normal=spared(),flat=lining();
  assert.deepEqual(normal.slice(0,3).map(p=>p.part),['Cortical bone','Adipose tissue','Stratified squamous epithelium']);
  assert.equal(at(-72000,155600).part,'Adipose tissue');
  assert.equal(at(-71000,160702).part,'Lumen');
  E.setPathology('pbl');
  assert.deepEqual(spared(),normal);
  const raised=lining();
  assert(raised.length>40&&raised.length<flat.length*0.7&&raised[0]>flat[0]+2200);
  assert.equal(at(-71000,160910).part,'Lumen');
  assert.equal(at(-72000,155600).part,'Plasmablastic lymphoma · plasmablast');
  assert.equal(at(-71993,155593).part,'Plasmablastic lymphoma · entrapped fat');
  for(const [x,y,label,positive] of [
    [-71022,158005,'plasmablast',['cd138']],
    [-70983,157970,'small lymphocyte',['cd20']],
    [-70984,158004,'prominent nucleolus',['ki67','eber']],
    [-71000,160702,'attenuated mucosa',['cd138']],
    [-70938,157989,'tingible body macrophage',[]],
    [-71993,155593,'entrapped fat',[]]
  ]){
    const he=at(x,y);
    assert.equal(he.part,'Plasmablastic lymphoma · '+label);
    for(const stain of ['cd138','cd20','ki67','eber']){
      E.setStain(stain);
      const {part,rgb:[r,g,b]}=at(x,y);
      assert.equal(part,he.part);
      assert.equal(r-b>35&&r>g&&g>b,positive.includes(stain),label+' '+stain)
    }
    E.setStain();assert.deepEqual(at(x,y),he)
  }
}
// Where the infiltrate thins out, a cell is there as a whole or not at all. The
// nucleus must be complete around every nucleolus, and no macrophage cut off.
E.setSex(0);E.setPathology('pbl');
const name=(x,y)=>at(x,y).part.split(' · ').at(-1);
function profile(x,y,step){
  const label=name(x,y),seen=new Set(),queue=[[0,0]];
  let a=0,b=0,n=0;
  for(const [i,j] of queue){
    if(seen.has(i+','+j))continue;
    seen.add(i+','+j);
    if(name(x+i*step,y+j*step)!==label)continue;
    a+=i;b+=j;n++;
    queue.push([i+1,j],[i-1,j],[i,j+1],[i,j-1])
  }
  return [x+a*step/n,y+b*step/n]
}
const around=(x,y,r)=>[...Array(16).keys()].map(q=>name(x+r*Math.cos(q*Math.PI/8),y+r*Math.sin(q*Math.PI/8)));
const nuclei=[],macrophages=[],far=(list,x,y,d)=>list.every(p=>Math.hypot(p[0]-x,p[1]-y)>d);
for(const [x0,x1,y0,y1] of [[-68500,-67900,158300,159000],[-71500,-70700,155300,155700],[-72100,-71800,160300,160550]]){
  for(let y=y0;y<y1;y+=1.5)for(let x=x0;x<x1;x+=1.5){
    const label=name(x,y);
    if(label==='prominent nucleolus'&&far(nuclei,x,y,5)){
      const [a,b]=profile(x,y,0.4);
      nuclei.push([a,b]);
      for(const part of around(a,b,1.9))
        assert(/plasmablast$|nucleolus$|diffuse infiltrate$/.test(part),`Nucleus cut off at ${a.toFixed(1)}, ${b.toFixed(1)}: ${part}`)
    }else if(label==='tingible body macrophage'&&far(macrophages,x,y,24)){
      const [a,b]=profile(x,y,1.5);
      macrophages.push([a,b]);
      for(const part of around(a,b,6))assert.equal(part,label,`Macrophage cut off at ${a.toFixed(1)}, ${b.toFixed(1)}`)
    }
  }
}
assert(nuclei.length>1200&&macrophages.length>5,`${nuclei.length} nuclei, ${macrophages.length} macrophages`);
console.log('Plasmablastic lymphoma, palatal displacement, fat entrapment, stain controls and whole cells at the edge passed.');
