// Run after node build.js. The fimbrial lesion shares the normal basal contour.
const assert=require('node:assert/strict'),{engine}=require('./lib.js'),E=engine();
const hgsc=E.pathologies.find(c=>c.id==='hgsc');
assert(hgsc.stains.includes('p53'));
const at=(x,y,px=0.2)=>E.identify(x,y,px);
E.setPathology('hgsc');
for(const stain of ['','p53']){
  E.setStain(stain);
  for(const id of ['fimbrial-stic','stic-transition','stic-mitosis']){
    const s=hgsc.stops.find(t=>t.id===id);
    assert.equal(s.pl,0);
    const p=at(s.x*1000,s.y*1000,s.w/1150);
    assert.equal(p.organ,'Fallopian tube');
    assert.equal(p.part,'STIC · '+(id==='stic-mitosis'?'mitotic figure':'atypical tubal epithelium'))
  }
}
// Nuclear p53 is strong in the lesion. The adjacent lining has a mix of
// occasional weakly positive cells and blue nuclei without DAB.
const brown=(x,y)=>{const [r,,b]=at(x,y).rgb;return r-b};
assert(brown(-40804,835473)>40&&brown(-41294,836185)>40);
assert(brown(-40770,835423.5)>0&&brown(-40770,835423.5)<30);
assert(brown(-40770,835414.5)< -25);
assert(Math.abs(brown(-41030,835641))<15,'cytoplasm');
E.setStain();
assert(brown(-40804,835473)< -30);
assert.equal(at(-41308,836330).part,'Ciliated columnar epithelium');
// Sample across the curve, including the hairpin turn. The lesion can
// project beyond the normal cilia but must never replace stroma.
const pts=[];
for(let x=-41400;x<=-40700;x+=5)for(let y=835420;y<=836340;y+=5){
  const p=at(x,y);
  if(!p.part.startsWith('STIC'))continue;
  assert(at(x,y,8).part.startsWith('STIC'));
  assert(!at(-x,y).part.startsWith('STIC'));
  pts.push([x,y])
}
assert(pts.length>1200&&pts.length<1850,'extent of STIC');
E.setPathology('');
const parts=new Set(pts.map(([x,y])=>at(x,y).part));
assert.deepEqual(parts,new Set(['Ciliated columnar epithelium','Secretory cell','Cilia','Peritoneal cavity']));
console.log('STIC: guided fields, p53 contrast and intact fimbrial core passed.');
