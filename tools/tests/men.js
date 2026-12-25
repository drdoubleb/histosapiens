// Same patient coordinates, separate examples of inherited predisposition.
// Check both shared and distinguishing fields, including the negative views.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const group=E.pathologies.filter(c=>c.compareGroup==='men');
assert.deepEqual(group.map(c=>c.id),['men1','men2a','men2b']);
const frames=new Map();
for(const c of group)for(const {id,pl,x,y,w,h,stain} of c.stops){
  const view=[pl,x,y,w,h,stain];
  if(frames.has(id))assert.deepEqual(view,frames.get(id),c.id+' / '+id);
  frames.set(id,view)
}
const point=(x,y,px=0.25)=>E.identify(x,y,px);
function brown(x,y,positive){
  const {part,rgb:[r,,b]}=point(x,y);
  assert.equal(r-b>22,positive,part+' at '+x+','+y)
}
function silver(x,y){
  let black=0,total=0;
  for(let a=-150;a<150;a+=3.1)for(let b=-150;b<150;b+=3.1){
    if(Math.max(...point(x+a,y+b,0.5).rgb)<110)black++;
    total++
  }
  return black/total
}
function spared(plane,id,positions){
  E.setPlane(plane);E.setStain('');
  const sample=()=>positions.map(([x,y])=>point(x,y));
  E.setPathology('');const normal=sample();
  E.setPathology(id);assert.deepEqual(sample(),normal,id+' spared tissue')
}
for(const sex of [0,1]){
  E.setSex(sex);
  spared(0,'men1',[[-22400,264800],[22600,266000],[-62001,683800],[24500,699200],[33000,698500],[18100,693520]]);
  spared(0,'men2a',[[24856,693857],[24100,283000],[-22100,286000]]);
  spared(0,'men2b',[[24856,693857],[-13000,262600],[13000,262600],[-22500,298400],[22500,298400],[16138,262600]]);
  for(const id of ['men1','men2a']){
    E.setPathology(id);E.setStain('');
    for(const [cx,cy] of [[-13000,262600],[13000,262600],[-22500,298400],[22500,298400]]){
      let fat=0,chief=0;
      for(let x=cx-600;x<cx+600;x+=29)for(let y=cy-600;y<cy+600;y+=29){
        const {part}=point(x,y);
        if(part.endsWith('stromal fat'))fat++;
        if(part.endsWith('chief cells'))chief++
      }
      assert(chief>900&&fat<110,id+' chief-cell expansion at '+cx)
    }
    assert.match(point(16138,262600).part,/compressed thyroid/);
    E.setStain('chga');
    brown(-13153.5,262413.25,true);brown(-13155.75,262410.75,false);brown(-13140.75,262415.75,false)
  }
  for(const id of ['men2a','men2b']){
    E.setPathology(id);E.setStain('');
    for(const [x,y] of [[-22400,264800],[-21200,278000],[21100,255000],[22600,266000]])
      assert.match(point(x,y).part,/Medullary thyroid carcinoma/);
    assert.match(point(-61288,679507).part,/zellballen/);
    for(const mode of ['calcitonin','chga']){
      E.setStain(mode);
      brown(-22401,264799,true);brown(-22404,264796,false);brown(-27462,264892,false);
      brown(24998,275568,true);brown(-22481,264943,false);
      brown(-62001,683801,mode==='chga')
    }
    E.setStain('congo');
    const red=point(-22481,264943).rgb;
    assert(red[0]>200&&red[1]<110);
    E.setStain('polarized');
    const green=point(-22481,264943).rgb;
    assert(green[1]>green[0]+50&&green[1]>green[2]+50);
    assert(Math.max(...point(-22401,264799).rgb)<60)
  }
  E.setPathology('');E.setStain('calcitonin');
  assert.equal(point(25002,275568).part,'Parafollicular C cell');brown(25002,275568,true);
  E.setPathology('men1');E.setStain('chga');
  brown(24856,693856.9,true);brown(24855.8,693865.5,false);brown(24855,693850,false);
  brown(14323.8,696417.5,true);brown(14326.2,696415.8,false);
  assert.match(point(33050,703030).part,/organoid nests/);
  assert.equal(point(24500,699200).part,'Lumen');
  spared(1,'men1',[[-11000,112000],[-94770,175512]]);
  E.setStain('reticulin');
  const acini=silver(-17500,112080),tumor=silver(-16910,112080);
  assert(acini>0.08&&tumor>0.002&&tumor<acini/4,'reticulin persists mainly along tumor vessels');
  E.setPathology('');assert(silver(-16910,112080)>0.06);
  spared(1,'men2a',[[-15600,112080],[-94770,175512],[-95000,172200]]);
  spared(1,'men2b',[[-15600,112080],[-95100,176412],[-94780,173520]]);
  assert.match(point(-95000,172200).part,/perineurium/);
  assert.match(point(-94700,174623).part,/squamous epithelium/);
  E.setStain('s100');
  brown(-94770,175512,true);brown(-94770,175530,false);
  E.setPathology('');assert.equal(point(-94700,174623).part,'Lumen');
  brown(-94770,175512,false)
}
console.log('MEN1, MEN2A and MEN2B matched fields, tissue boundaries and stain controls passed in both anatomies');
