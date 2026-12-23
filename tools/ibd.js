// These are area samples of teaching fields, not clinical counts.
// Run through both cases and their normal controls in one worker.
const {engine,rng}=require('./lib.js'),assert=require('node:assert/strict');
const E=engine(),uc=E.pathologies.find(c=>c.id==='uc'),cd=E.pathologies.find(c=>c.id==='crohn');
assert.equal(uc.compareWith,cd.id);
const hit=(c,key)=>c.stops.find(s=>s.id===key);
const frame=s=>[s.pl,s.x,s.y,s.w,s.h];
for(const key of ['distribution','interval','ulcer-depth','ulcer-bed','active-colitis','crypt-abscess','terminal-ileum','rectum']){
  assert.deepEqual(frame(hit(uc,key)),frame(hit(cd,key)),key)
}
function count(id,x,y,w,h){
  E.setPathology(id);
  const r=rng(997),n={};
  for(let i=0;i<5000;i++){
    const p=E.identify(x+(r()-0.5)*w,y+(r()-0.5)*h,0.35).part.split(' · ').pop();
    n[p]=(n[p]||0)+1
  }
  return n
}
const lining=id=>count(id,117680,750311,580,830),normal=lining(''),active=lining('uc');
assert(active['Branched crypt']>250&&active['Shortened crypt']>150);
assert(active['Basal plasma cell']>80&&active['Goblet cell']<normal['Goblet cell']/2);
assert(active.Cryptitis>=5&&active['Crypt abscess']>20);
// Both ulcers remove the surface. Only the fissure traverses the
// submucosa and replaces muscle. Look for aggregates outside its bed.
const lumen=id=>count(id,117440,752180,294,1700).Lumen||0;
assert(lumen('uc')>4000&&lumen('crohn')>350&&lumen('')<40);
const muscle=id=>count(id,116300,752480,1230,4130);
assert.deepEqual(muscle('uc'),muscle(''));
const deep=muscle('crohn');
assert(deep.Lumen>40&&deep['Granulation tissue']>150&&deep['Mural lymphoid aggregate']>350);
// Trace the medial wall of the ascending colon into the upper valve lip.
// Going left from the wall we must enter the bowel lumen only once. A
// crypt lumen belongs to the lining, including on the inflamed side.
function valveJoin(id,px){
  E.setPathology(id);
  // Preserve the inward swelling farther up this wall.
  assert.equal(E.identify(-113600,791000,px).part==='Lumen',id!=='crohn','ascending colon thickness');
  let previous;
  for(let y=794800;y<=798800;y+=100){
    let edge;
    for(let x=-111800;x>=-116000;x-=40){
      const {part}=E.identify(x,y,px);
      if(part==='Lumen')edge??=x;
      else if(edge)assert.fail('Detached '+part+' at '+[x,y,px,id])
    }
    assert(edge&&edge< -112000,'Missing wall or lumen at '+[y,px,id]);
    // Near the attachment the old surface jumped by about 500 µm.
    if(previous)assert(Math.abs(edge-previous)<=200,'Step at upper lip '+[previous,edge,y,px,id]);
    previous=edge
  }
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const id of ['','crohn','uc'])for(const px of [0.5,32])valveJoin(id,px);
  for(const [c,key,part] of [
    [uc,'basal-plasmacytosis','Basal plasma cell'],[uc,'cryptitis','Cryptitis'],
    [uc,'crypt-abscess','Crypt abscess'],[cd,'crypt-abscess','Crypt abscess'],
    [cd,'granuloma','Non-necrotizing granuloma'],[cd,'giant-cell','Multinucleated giant cell'],
    [cd,'right-colon','Crypt abscess'],
    [cd,'aphtha','Aphthous ulcer'],[cd,'terminal-ileum','Blunted villus']
  ]){
    const s=hit(c,key);
    E.setPathology(c.id);
    const a=E.identify(1000*s.x,1000*s.y,0.25);
    assert(a.part.endsWith(' · '+part),key+' / '+a.part)
  }
  for(const [id,pl,x,y] of [['uc',0,-133144,792666],['uc',0,-98404,806184],['uc',0,116900,710000],
      ['uc',0,-112510,797160],['crohn',0,-115245,796010],['crohn',0,-114500,799850],
      ['crohn',0,117208,768046],['crohn',0,99078,849608],['crohn',1,-1465,807165]]){
    E.setPlane(pl);
    for(const px of [0.5,4,16]){
      const tile=new Uint8ClampedArray(48*48*4),ref=new Uint8ClampedArray(tile.length);
      E.setPathology(id);E.renderTile(x-px*24,y-px*24,px,48,tile);
      E.setPathology('');E.renderTile(x-px*24,y-px*24,px,48,ref);
      assert.deepEqual(tile,ref,'spared field '+[id,sex,x,y,px])
    }
  }
  // At the upper rectal fold the outline wraps from its full length
  // back to zero. Probe across that line and across the intercrypt gap
  // where the local spacing returns to normal. One micron apart, only
  // occasional pairs should straddle the edge of a crypt lumen.
  E.setPlane(1);
  const lines=sex?[[-1465,807621.32,-0.0816],[-1180,808328.5,-0.208]]:
    [[-1465,807311.62,-0.0364],[-1290,807967.46,-0.199]];
  for(const id of ['uc','','crohn']){
    E.setPathology(id);
    for(const [x,y,slope] of lines){
      let jumps=0;
      for(let i=-125;i<=125;i++){
        const at=d=>E.identify(x+i,y+i*slope+d,0.25).part.endsWith('Crypt lumen');
        if(at(-0.5)!==at(0.5))jumps++
      }
      assert(jumps<12,[id||'normal',sex,y,jumps,'abrupt lumen changes at rectal fold'].join(' '))
    }
  }
  E.setPlane(0)
}
console.log('IBD matched views, mucosal activity, depth of ulceration, granuloma, ileitis, valve continuity and spared bowel passed')
