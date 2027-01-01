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
    brown(-13153.5,262413.25,true);brown(-13155.75,262410.75,false);brown(-13143.25,262417,false)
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
      brown(-62001,683801,mode==='chga');
      // Cross four interfaces between tumor cells, clear of nuclei. The
      // brown granules vary over 2 µm without a sudden step at the border.
      for(const [x,y] of [[-22481,264835],[-22422,264785],[-22335,264825],[-22395,264807]]){
        let prev=point(x-1,y).rgb[1],lo=prev,hi=prev,jump=0;
        for(let i=1;i<=100;i++){
          const {part,rgb:[,g]}=point(x-1+i/50,y);
          assert.match(part,/tumor nests/);
          jump=Math.max(jump,Math.abs(g-prev));lo=Math.min(lo,g);hi=Math.max(hi,g);prev=g
        }
        assert(jump<15&&hi-lo>8,mode+' at '+[x,y]+' step '+jump+' range '+(hi-lo))
      }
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
  // The two duodenal tumors displace the lining and spare the deep
  // muscle. Only the duodenal tumors express gastrin in this example.
  spared(0,'men1',[[12000,666000],[15000,668500],[12000,670300]]);
  assert.match(point(12000,669310).part,/Villus/);
  E.setPathology('');assert.equal(point(12000,669310).part,'Lumen');
  for(const id of ['men1','gastrinoma']){
    E.setPathology(id);
    assert.equal(point(12600,666580).part,'Brunner glands');
    assert.equal(point(12000,666000).part,'Muscularis propria');
    assert.equal(point(12048,668816).part,'Crypt of Lieberkühn');
    for(const mode of ['gastrin','chga']){
      E.setStain(mode);
      brown(12019,667585,true);brown(8800,668563,true);
      brown(12019,667591,false);brown(11985,667585,false);brown(12600,666580,false);
      if(id==='men1')brown(24856,693856.9,mode==='chga')
    }
    E.setStain('gastrin');
    assert.equal(point(12048,668816).part,'Gastrin-positive G cell');
    brown(12048,668816,true);E.setStain('')
  }
  E.setStain('gastrin');
  const {x,y}=E.stains.get('gastrin').example;
  for(const id of ['men1','']){
    E.setPathology(id);
    assert.equal(point(x*1000,y*1000).part,'Gastrin-positive G cell');
    brown(x*1000,y*1000,true);brown(48349,673917.5,false);brown(48357,673909.5,false)
  }
  spared(1,'men1',[[-11000,112000],[-94770,175512]]);
  E.setStain('reticulin');
  const acini=silver(-17500,112080),tumor=silver(-16910,112080);
  assert(acini>0.08&&tumor>0.002&&tumor<acini/4,'reticulin persists mainly along tumor vessels');
  E.setPathology('');assert(silver(-16910,112080)>0.06);
  // Prolactin concentrates at one pole of tumor cells. Normal and
  // compressed acini contain a mixed population of endocrine cells.
  E.setStain('prolactin');
  assert.equal(point(-15603,112085).part,'Lactotroph');
  brown(-15603,112085,true);brown(-15610,112081,false);
  for(const id of ['men1','pitnet']){
    E.setPathology(id);
    assert.equal(point(-15598,112080).part,'PitNET · Golgi staining');
    assert.equal(point(-17304,112078).part,'PitNET · residual lactotroph');
    brown(-15598,112080,true);brown(-17304,112078,true);
    // Two microns from the Golgi focus the same cell still shows a
    // lighter brown blush. The neighboring profile is nearly clear.
    const {part,rgb:[r,g,b]}=point(-15600,112080);
    assert.equal(part,'PitNET · sheets of tumor cells');
    assert(r-b>12&&g>point(-15598,112080).rgb[1]+40,'faint cytoplasm beside darker Golgi focus');
    brown(-15609,112081,false);brown(-15612,112081,false);
    brown(-15636,112081,false);brown(-10800,112081,false);
    E.setStain('chga');brown(-15609,112081,true);
    E.setStain('prolactin')
  }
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
