// Compare compartmental staining on the same section. These are fractions
// of visibly brown pixels in a field, not percentages of positive cells.
const assert=require('node:assert/strict'),{engine}=require('./lib.js'),E=engine();
E.setPlane(0);
const n=48,pixels=new Uint8ClampedArray(4*n*n);
function field(x,y,part,px=1){
  E.setStain('');
  const he=E.identify(x,y,0.25);
  assert(he.part.endsWith(part),he.part+' at '+x+','+y);
  const result={};
  for(const stain of ['cd20','cd3','pax5','cd10','bcl2','ki67','cd30','cd15']){
    E.setStain(stain);
    assert.equal(E.identify(x,y,0.25).part,he.part,stain);
    E.renderTile(x-n*px/2,y-n*px/2,px,n,pixels);
    let count=0;
    for(let k=0;k<pixels.length;k+=4)
      if(pixels[k]>pixels[k+2]+12&&pixels[k]>pixels[k+1]+8)count++;
    result[stain]=count/(n*n)
  }
  E.setStain('');
  assert.deepEqual(E.identify(x,y,0.25),he);
  return result
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('reactive');
  const dark=field(67600,289290,'dark zone'),light=field(67800,289600,'light zone'),
    mantle=field(67800,289820,'Mantle zone'),para=field(67400,289234,'Paracortex');
  assert(dark.ki67>0.25&&dark.ki67>2*light.ki67&&light.ki67>mantle.ki67);
  assert(dark.cd10>0.2&&light.cd10>0.1&&mantle.cd10<0.03);
  assert(mantle.bcl2>0.18&&dark.bcl2<0.06&&light.bcl2>0&&light.bcl2<0.1);
  for(const f of [dark,light,mantle])assert(f.cd20>f.cd3&&f.pax5>0.1);
  assert(para.cd3>0.2&&para.cd20<0.1&&para.bcl2>0.2);
  const blast=field(68310.61,290139.08,'Immunoblast',0.375),
    pmn=field(68347.86,290139.83,'Neutrophil',0.25);
  assert(blast.cd30>0.1&&blast.pax5>0.12&&blast.cd20>0.2&&blast.cd15<0.01);
  assert(pmn.cd15>0.2&&pmn.cd30<0.01);
  assert(E.identify(67779,289410.8,0.25).part.endsWith('Tingible body macrophage'));
  // Normal preserves both primary follicles and occasional secondary ones.
  E.setPathology('');
  const primary=field(68837,288466,'Lymphoid follicle'),gc=field(67400,289234,'dark zone');
  assert(primary.bcl2>0.2&&primary.cd20>0.15&&primary.cd10<0.02);
  assert(gc.bcl2<0.1&&gc.cd10>0.2&&gc.ki67>0.15)
}
console.log('Reactive and normal nodes passed for follicle polarity, B and T cells, immunoblasts and granulocytes.');
