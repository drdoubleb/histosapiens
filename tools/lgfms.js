// Deep left thigh mass, architecture, stains and consistent shifted tiles.
const assert=require('node:assert/strict'),{engine,raster}=require('./lib');
const E=engine(),c=E.pathologies.find(v=>v.id==='lgfms'),at=(x,y)=>E.identify(x,y,0.25);
assert(c.stains.includes('muc4'));
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology(c.id);
  const sites=[];
  for(let y=1045000;y<1118000;y+=667)for(let x=131000;x<159000;x+=683){
    if(at(x,y).part.startsWith('LGFMS · '))sites.push([x,y]);
  }
  assert(sites.length>2200);
  E.setPathology('');
  for(const [x,y] of sites)assert(['Vastus lateralis','Muscle spindle'].includes(at(x,y).organ));
  for(const stain of ['','muc4'])for(const s of c.stops){
    const x=s.x*1000,y=s.y*1000;
    assert.equal(s.pl,0);
    E.setPathology('');E.setStain(stain);
    assert.equal(at(x,y).organ,'Vastus lateralis');
    assert(!at(x,y).part.startsWith('LGFMS · '));
    E.setPathology(c.id);
    const part=at(x,y).part;
    assert(part.startsWith('LGFMS · '),s.id);
    if(s.id==='capillary-arcades')assert.equal(part,'LGFMS · capillary arcade');
    if(s.id==='bland-spindle-cells')assert.equal(part,'LGFMS · bland spindle cell');
    for(const p of [0.125,0.5,2,4,8,16]){
      const a=new Uint8ClampedArray(32*32*4),b=new Uint8ClampedArray(8*8*4);
      E.renderTile(x-16*p,y-16*p,p,32,a);
      E.setPathology('');E.setStain();
      E.setPathology(c.id);E.setStain(stain);
      E.renderTile(x-5*p,y-2*p,p,8,b);
      for(let j=0;j<8;j++)assert.deepEqual(b.subarray(j*32,j*32+32),
        a.subarray((14+j)*128+44,(14+j)*128+76),s.id)
    }
  }
}
// Compare both matrix patterns on H&E and the distribution of brown
// cytoplasmic staining in the same fields.
function fraction(x,y,w,test,mask=()=>true){
  const a=raster(E,x,y,w,192);
  let n=0,t=0;
  for(let i=0;i<a.length;i+=4){
    const r=Math.hypot(i/4%192-95.5,Math.floor(i/768)-95.5)*w/192;
    if(mask(r)){t++;if(test(a[i],a[i+1],a[i+2]))n++}
  }
  return n/t
}
const brown=(r,g,b)=>r>g+22&&g>b+8&&g<152;
E.setStain('');
const pink=(r,g,b)=>r>210&&r-g>49;
assert(fraction(145.025,1083.78,421,pink)>fraction(145.999,1081.02,421,pink)+0.35);
E.setStain('muc4');
assert(fraction(145.025,1083.78,174,brown)>0.05);
assert(fraction(145.999,1081.02,174,brown)>0.08);
assert.equal(fraction(145,1080,192,brown,r=>r<48),0);
assert(fraction(145,1080,192,brown,r=>r>69&&r<80)>0.14);
assert.equal(fraction(135.25,1080,150,brown),0);
E.setPathology('');
assert.equal(fraction(145,1080,192,brown),0);
console.log('Deep thigh LGFMS, alternating zones, rosette cuff, MUC4 and shifted tiles passed.');
