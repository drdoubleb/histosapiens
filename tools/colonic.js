// The semilunar folds turn all layers inward. In transverse section
// only the outer longitudinal coat gathers into the three taeniae.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const hit=(x,y,px=1)=>E.identify(x*1000,y*1000,px);
// Follow the entire mucosal surface, including the point where the
// outline closes. A clipped fold can expose the lamina propria to the
// lumen or leave a sharp notch even when the outer wall is intact.
function lining(px){
  const n=720,radii=[],faces=new Set(['Surface epithelium','Crypt of Lieberkühn',
    'Crypt lumen','Goblet cell','Intraepithelial lymphocyte']);
  let mouths=0;
  for(let i=0;i<n;i++){
    const a=2*Math.PI*i/n,c=10*Math.cos(a),s=7.5*Math.sin(a);
    const ray=r=>hit(-64+r*c,676+r*s,px);
    let lo=0.5,hi=1.06;
    for(let j=0;j<15;j++){
      const m=(lo+hi)/2;
      if(ray(m).part==='Lumen')lo=m;else hi=m
    }
    radii.push(hi);
    const q=ray(hi+0.001); // within 10 µm of the luminal surface
    assert.equal(q.organ,'Transverse colon');
    assert.ok(px>=26?q.part==='Mucosa':faces.has(q.part),'Exposed '+q.part+' at ray '+i);
    if(q.part==='Crypt lumen')mouths++
  }
  if(px<26)assert.ok(mouths>50,'Open crypts around the lumen');
  assert.ok(Math.min(...radii)<0.72&&Math.max(...radii)>0.97,'Preserve the folds');
  // A point should be within 5 µm of the radial interpolation between
  // its two neighbours half a degree away, even at the tip of a fold.
  for(let i=0;i<n;i++)assert.ok(Math.abs(2*radii[i]-radii[(i+n-1)%n]-radii[(i+1)%n])<0.001,
    'Notch in the transverse colon at ray '+i)
}
for(const sex of [0,1]){
  E.setSex(sex);
  E.setPlane(0);
  for(const px of [1,4,16]){
    for(const [name,cx,side,y] of [
      ['Ascending colon',-125,-1,759],['Ascending colon',-125,1,742],
      ['Descending colon',127,1,741.5],['Descending colon',127,-1,760]]){
      function wall(level){
        const layers=new Set();
        let rim=0;
        for(let d=0;d<=15;d+=0.02){
          const q=hit(cx+d*side,level,px);
          if(q.organ!==name)break;
          rim=d;layers.add(q.part)
        }
        for(const k of ['Lumen','Submucosa','Muscularis propria','Serosa'])
          assert.ok(layers.has(k),name+' '+level+' '+k);
        return rim
      }
      assert.ok(wall(y)+1<Math.min(wall(y-7),wall(y+7)),name+' external groove '+y);
    }
    assert.equal(hit(-114.232,761.751,1).part,'Submucosal ganglion cell');
    assert.equal(hit(-113.22,749.38,1).part,'Myenteric (Auerbach) plexus');
  }
  E.setPlane(1);
  for(const px of [1,4,16,32])lining(px);
  for(const px of [1,4,16]){
    // The small-bowel profiles turn with their mesenteric attachments.
    for(const [name,x,y] of [
      ['Jejunal artery',-44.3,703.4],['Jejunal vein',-41.6,705.2],
      ['Ileal artery',-59.238,762.014],['Ileal vein',-57.879,762.648]
    ])assert.equal(hit(x,y,px).organ,name);
    // Walk a full circuit of the outer coat. Each band is a connected
    // arc. A thin longitudinal layer remains in the intervals.
    let bands=0,on=false;
    for(let i=0;i<180;i++){
      const a=2*Math.PI*i/180,c=Math.cos(a),s=Math.sin(a);
      const parts=new Set();
      for(let j=0;j<=140;j++){
        const p=hit(-64+(10+j/40)*c,676+(7.5+j/40)*s,px);
        if(p.organ==='Transverse colon')parts.add(p.part)
      }
      assert.ok(parts.has('Circular smooth muscle')&&parts.has('Serosa'));
      const thick=parts.has('Taenia coli');
      assert.ok(thick||parts.has('Longitudinal smooth muscle'));
      if(thick&&!on)bands++;
      on=thick
    }
    assert.equal(bands,3);
    assert.equal(hit(-64,685.7,px).part,'Taenia coli');
    assert.equal(hit(-64,686.2,px).part,'Serosa');
  }
  assert.equal(hit(-64,686.4).part,'Peritoneal cavity');
  assert.equal(hit(-63.9,685.304,0.5).part,'Ganglion cell');
}
console.log('Haustral grooves, continuous transverse colon lining, three taeniae, enteric plexuses and the free serosal surface passed in both anatomies.');
