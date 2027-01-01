// The same duodenal surface in H&E and Giemsa, through case and stain
// changes. Probe actual names and colors without accessing renderer state.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine();
const c=E.pathologies.find(v=>v.id==='giardia');
const at=(x,y)=>E.identify(x,y,0.25);
assert(c.stains.includes('giemsa'));
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const stain of ['','giemsa']){
    E.setStain(stain);
    E.setPathology('');
    const lining=at(-47620,695000);
    assert.equal(lining.part,'Villus epithelium');
    for(const s of c.stops){
      const x=s.x*1000,y=s.y*1000;
      E.setPathology('');
      const control=at(x,y);
      assert.equal(control.organ,'Duodenum');assert.equal(control.part,'Lumen');
      E.setPathology(c.id);
      const q=at(x,y),[r,g,b]=q.rgb;
      assert.equal(q.part,'Giardia · '+(s.id==='lateral-profile'?'lateral profile':
        s.id==='oblique-profile'?'oblique profile':'trophozoite'),s.id);
      assert(stain?b-r>90&&g-r>25:r>g+20,s.id);
      for(const p of [0.125,0.5,2,4,8,16]){
        const a=new Uint8ClampedArray(32*32*4),b=new Uint8ClampedArray(8*8*4);
        E.renderTile(x-16*p,y-16*p,p,32,a);
        E.setPathology('');E.setStain();
        assert.equal(at(x,y).part,'Lumen');
        E.setStain(stain);E.setPathology(c.id);
        E.renderTile(x-5*p,y-2*p,p,8,b);
        for(let j=0;j<8;j++)assert.deepEqual(b.subarray(32*j,32*j+32),
          a.subarray(128*(14+j)+44,128*(14+j)+76))
      }
    }
    assert.deepEqual(at(-47620,695000),lining);
    const bridge=at(-47640.2,695092.2);
    assert.equal(bridge.part,'Giardia · trophozoite');
    for(const [x,y] of [[-47640.5,695090.7],[-47639.9,695093.7]]){
      const nucleus=at(x,y);
      assert.equal(nucleus.part,'Giardia · nucleus');
      assert(nucleus.rgb[1]<bridge.rgb[1]-40)
    }
    // All affected profiles lie in the lumen. The underlying enterocytes
    // and lamina propria must match Normal in each stain.
    const sample=()=>{const row=[];
      for(let y=694950;y<695180;y+=2)for(let x=-47660;x< -47460;x+=2)row.push(at(x,y));
      return row};
    const infected=sample();
    E.setPathology('');
    let count=0;
    sample().forEach((q,i)=>{
      if(infected[i].part.startsWith('Giardia · ')){count++;assert.equal(q.part,'Lumen')}
      else if(q.part!=='Lumen')assert.deepEqual(infected[i],q)
    });
    assert(count>130)
  }
}
console.log('Duodenal Giardia profiles, paired nuclei, intact villi and shifted H&E and Giemsa tiles passed.');
