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
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [c,key,part] of [
    [uc,'basal-plasmacytosis','Basal plasma cell'],[uc,'cryptitis','Cryptitis'],
    [uc,'crypt-abscess','Crypt abscess'],[cd,'crypt-abscess','Crypt abscess'],
    [cd,'granuloma','Non-necrotizing granuloma'],[cd,'giant-cell','Multinucleated giant cell'],
    [cd,'aphtha','Aphthous ulcer'],[cd,'terminal-ileum','Blunted villus']
  ]){
    const s=hit(c,key);
    E.setPathology(c.id);
    const a=E.identify(1000*s.x,1000*s.y,0.25);
    assert(a.part.endsWith(' · '+part),key+' / '+a.part)
  }
  for(const [id,pl,x,y] of [['uc',0,-133144,792666],['uc',0,-98404,806184],['uc',0,116900,710000],
      ['crohn',0,117208,768046],['crohn',0,99078,849608],['crohn',1,-1465,807165]]){
    E.setPlane(pl);
    for(const px of [0.5,4,16]){
      const tile=new Uint8ClampedArray(48*48*4),ref=new Uint8ClampedArray(tile.length);
      E.setPathology(id);E.renderTile(x-px*24,y-px*24,px,48,tile);
      E.setPathology('');E.renderTile(x-px*24,y-px*24,px,48,ref);
      assert.deepEqual(tile,ref,'spared field '+[id,sex,x,y,px])
    }
  }
  E.setPlane(0)
}
console.log('IBD matched views, mucosal activity, depth of ulceration, granuloma, ileitis and spared bowel passed')
