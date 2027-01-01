// Compare the same duodenal wall in active celiac disease and Normal.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine(),c=E.pathologies.find(q=>q.id==='celiac');
const at=(x,y)=>E.identify(x,y,0.25),brown=([r,g,b])=>r>b+30&&r>g+15;
assert.deepEqual(c.stains,['cd3']);
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const stain of ['','cd3']){
    E.setStain(stain);E.setPathology('');
    const basal=at(-48197,694851);
    assert.equal(basal.part,'Muscularis mucosae');
    const normal=at(-48034,694670.5);
    assert.equal(normal.part,'Intraepithelial lymphocyte');
    if(stain)assert(brown(normal.rgb));
    E.setPathology(c.id);
    assert.deepEqual(at(-48197,694851),basal);
    for(const s of c.stops){
      assert.equal(s.pl,0);
      const q=at(s.x*1000,s.y*1000);
      assert.equal(q.organ,'Duodenum');
      assert(q.part.startsWith('Celiac disease · '),s.id);
      if(stain)assert.equal(brown(q.rgb),q.part.endsWith('intraepithelial lymphocyte'),s.id)
    }
    if(stain){
      // A single IEL. Brown periphery, blue nucleus, pale enterocyte.
      assert(brown(at(-47745.4,694814.1).rgb));
      const [r,,b]=at(-47747.4,694814.1).rgb;
      assert(b>r+30);
      assert(!brown(at(-47743.4,694814.1).rgb))
    }
    // Revisit the tip after changing the case. Both tiles sample exactly
    // the same pixels where they overlap, even on the low power fold.
    for(const p of [0.25,1,4,16]){
      const a=new Uint8ClampedArray(32*32*4),b=new Uint8ClampedArray(8*8*4);
      E.renderTile(-47745.4-16*p,694814.1-16*p,p,32,a);
      E.setPathology('');assert.deepEqual(at(-48034,694670.5),normal);
      E.setPathology(c.id);
      E.renderTile(-47745.4-5*p,694814.1-2*p,p,8,b);
      for(let j=0;j<8;j++)assert.deepEqual(b.subarray(32*j,32*j+32),
        a.subarray(128*(14+j)+44,128*(14+j)+76))
    }
  }
}
// Field fractions measure the illustration, not clinical cell counts.
// Check both the blunted villi and an adjacent, more severely flattened
// area. Normalize the CD3-positive IEL area by surviving epithelium.
function field(id,x0,x1,y0,y1,step){
  E.setPathology(id);E.setStain('cd3');
  const counts={};let positive=0;
  for(let x=x0;x<x1;x+=step)for(let y=y0;y<y1;y+=step){
    const q=at(x,y),part=q.part.replace('Celiac disease · ','').toLowerCase();
    counts[part]=(counts[part]||0)+1;
    if(part==='intraepithelial lymphocyte'&&brown(q.rgb))positive++
  }
  return {...counts,positive}
}
const pair=(...a)=>['','celiac'].map(id=>field(id,...a));
const [normal,partial]=pair(-48695,-47855,690727,691186,5);
assert(partial['blunted villus']>1000);
assert(partial['plasma cell']>2*normal['plasma cell']);
assert(partial['plasma cell']+partial.lymphocyte>2*(normal['plasma cell']+normal.lymphocyte));
const [intact,flat]=pair(-48285,-47330,694652,695165,5);
assert(flat['hyperplastic crypt']>2*intact['crypt of lieberkühn']);
assert(flat['crypt mitosis']>0);
assert(flat['surface enterocyte']<0.35*intact['villus epithelium']);
for(const name of ['brunner glands','muscularis mucosae','submucosa']){
  assert(flat[name]>500);assert.equal(flat[name],intact[name])
}
const [control,tip]=pair(-47800,-47405,694720,694938,1.9);
assert(control.positive>10);
assert(tip.positive/tip['surface enterocyte']>3*control.positive/control['villus epithelium']);
console.log('Celiac villous injury, crypt hyperplasia, lamina propria, CD3 and shifted tiles passed.')
