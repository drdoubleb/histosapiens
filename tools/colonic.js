// The semilunar folds turn all layers inward. In transverse section
// only the outer longitudinal coat gathers into the three taeniae.
const assert=require('node:assert/strict'),{engine,raster}=require('./lib'),E=engine();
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
  // The surface undulates by some 15 µm from one group of crypts to the next. A point should be within 20 µm of the radial
  // interpolation between its two neighbours half a degree away, even at the tip of a fold.
  for(let i=0;i<n;i++)assert.ok(Math.abs(2*radii[i]-radii[(i+n-1)%n]-radii[(i+1)%n])<0.004,
    'Notch in the transverse colon at ray '+i)
}
// Locate the mesothelium 2 µm inside the normal outline. Where the
// mesocolon joins the wall, connective tissue replaces the free surface.
function outerSurface(){
  const rim=[];
  for(let deg=-180;deg<180;deg+=2){
    const a=deg*Math.PI/180,c=Math.cos(a),s=Math.sin(a);
    const ray=r=>E.identify(-64000+r*c,676000+r*s,1);
    let lo=9250,hi=14600;
    for(let j=0;j<16;j++){
      const m=(lo+hi)/2;
      if(ray(m).organ==='Transverse colon')lo=m;else hi=m
    }
    const r=lo-2,q=ray(r),attached=deg>=-40&&deg<=40;
    assert.equal(q.part,attached?'Mesocolic connective tissue':'Mesothelium','Outer surface at '+deg+'°');
    if(attached)assert.equal(ray(hi+25).organ,'Transverse mesocolon');
    rim.push([-64000+r*c,676000+r*s,q])
  }
  return rim
}
// Look out from the lumen at each shoulder. The surface should turn
// continuously from whole crypts to adenomatous tubules, without an
// exposed wedge of stroma or an abrupt step at the join.
function shoulders(){
  E.setPathology('colon');
  for(const [x,y,start,end] of [[-63700,671300,-110,9],[-57310,680284,-147,0]]){
    const radii=[],parts=new Set();
    for(let angle=start;angle<=end;angle+=0.5){
      const a=angle*Math.PI/180,c=Math.cos(a),s=Math.sin(a);
      const ray=r=>E.identify(x+r*c,y+r*s,1).part;
      let lo=0,hi=1000;
      for(let j=0;j<14;j++){
        const m=(lo+hi)/2;
        if(ray(m)==='Lumen')lo=m;else hi=m
      }
      const part=ray(hi+4),n=radii.length;
      assert.match(part,/^(Surface epithelium|Crypt of Lieberkühn|Crypt lumen|Goblet cell|Intraepithelial lymphocyte|Adenocarcinoma · residual adenoma)$/);
      if(n>1)assert.ok(Math.abs(hi-2*radii[n-1]+radii[n-2])<4,'Step at shoulder '+y+' at '+angle+'°');
      radii.push(hi);parts.add(part)
    }
    for(const p of ['Crypt lumen','Adenocarcinoma · residual adenoma'])assert.ok(parts.has(p))
  }
  E.setPathology('')
}
// Trace the actual open lumen on the section. Labels alone would also
// pass for an isolated gland with a stromal gap beneath the adenoma.
function glandConnection(id,x,y,w,h,targets,fromSurface=true){
  E.setPathology(id);
  const img=raster(E,(x+w)/1000,(y+h)/1000,2*w,w,h),
    seen=new Uint8Array(w*h),queue=[];
  function visit(p){
    if(!seen[p]&&img[4*p+1]>218){seen[p]=1;queue.push(p)}
  }
  const pixel=(X,Y)=>Math.floor((Y-y)/2)*w+Math.floor((X-x)/2);
  if(fromSurface){
    for(let j=0;j<h;j++)if(E.identify(x+1,y+2*j+1,2).part==='Lumen')visit(w*j)
  }
  else visit(pixel(...targets[0]));
  for(let i=0;i<queue.length;i++){
    const p=queue[i];
    if(p%w)visit(p-1);
    if((p+1)%w)visit(p+1);
    if(p>=w)visit(p-w);
    if(p+w<seen.length)visit(p+w)
  }
  for(const [X,Y] of targets){
    assert.match(E.identify(X,Y,1).part,/gland lumen/);
    assert.ok(seen[pixel(X,Y)],id+' closed lumen at '+X+', '+Y)
  }
  E.setPathology('')
}
// Use the normal wall to locate the layers independently of either tumour.
// The early glands and their stromal reaction must cross the muscularis
// mucosae while leaving the proper muscle and the serosa intact.
function invasionDepth(){
  const deep=new Set(['Circular smooth muscle','Taenia coli','Longitudinal smooth muscle','Mesocolic connective tissue']);
  const wall=outerSurface();
  for(let y=670000;y<=677000;y+=125)for(let x=-57200;x<=-51500;x+=80){
    const q=E.identify(x,y,1);
    if(q.organ==='Transverse colon'&&(q.part==='Submucosa'||deep.has(q.part)))wall.push([x,y,q])
  }
  // The advanced front reaches mesocolic fat beyond the muscle.
  const stops=E.pathologies.find(c=>c.id==='colon').stops;
  const fat=['invasive-front','tumor-budding'].map(id=>{
    const {x,y}=stops.find(s=>s.id===id),q=hit(x,y);
    assert.equal(q.organ,'Transverse mesocolon',id);
    assert.equal(q.part,'Adipose tissue',id);
    return [x,y,q]
  });
  E.setPathology('colon');
  const invaded=new Set();
  for(const [x,y,q] of wall){
    const advanced=E.identify(x,y,1);
    if(q.part==='Mesothelium')assert.deepEqual(advanced,q,'Advanced cancer reached the free surface');
    else if(advanced.part.startsWith('Invasive adenocarcinoma'))invaded.add(q.part)
  }
  for(const layer of deep)assert(invaded.has(layer),'Advanced cancer should involve '+layer);
  for(const [x,y] of fat)assert.match(hit(x,y).part,/^Invasive adenocarcinoma/);
  E.setPathology('earlycolon');
  for(const [x,y,q] of fat)assert.deepEqual(hit(x,y),q,'Early cancer altered mesocolic fat');
  const submucosa=new Set();
  for(const [x,y,q] of wall){
    const early=E.identify(x,y,1);
    if(q.part==='Submucosa')submucosa.add(early.part);
    else assert.deepEqual(early,q,'Early cancer altered '+q.part+' at '+x+', '+y)
  }
  for(const part of ['well-formed glands','gland lumen','desmoplasia'])
    assert(submucosa.has('Invasive adenocarcinoma · '+part),'Early cancer missing submucosal '+part);
  E.setPathology('')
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
      assert.ok(parts.has('Circular smooth muscle'));
      assert.ok(parts.has('Serosa')||parts.has('Mesocolic connective tissue'));
      const thick=parts.has('Taenia coli');
      assert.ok(thick||parts.has('Longitudinal smooth muscle'));
      if(thick&&!on)bands++;
      on=thick
    }
    assert.equal(bands,3);
    assert.equal(hit(-64,685.7,px).part,'Taenia coli');
    assert.equal(hit(-64,686.2,px).part,'Serosa');
    assert.equal(hit(-51.9,676,px).part,'Mesocolic connective tissue');
  }
  assert.equal(hit(-64,686.388).part,'Mesothelium');
  assert.equal(hit(-64,686.4).part,'Peritoneal cavity');
  assert.equal(hit(-64,686.414).part,'Mesothelium');
  assert.equal(hit(-63.9,685.304,0.5).part,'Ganglion cell');
  invasionDepth();
  shoulders();
  glandConnection('earlycolon',-57120,672830,505,351,
    [[-56440,673059],[-56356,673171],[-56484,673319],[-56224,673323]]);
  for(const id of ['colon','fap']){
    glandConnection(id,-61450,678650,330,144,[[-60871,678708]]);
    glandConnection(id,-61680,677696,386,152,[[-61017,677778],[-61028,677883]]);
    glandConnection(id,-61680,678094,495,338,[[-60932,678396]]);
    glandConnection(id,-61620,676964,420,178,[[-60935,677107]]);
    glandConnection(id,-63532,672257,376,282,[[-62958,672441]]);
    glandConnection(id,-61175,678888,381,308,[[-60645,679035]]);
    glandConnection(id,-59706,679673,272,392,[[-59295,679822]]);
    glandConnection(id,-63710,672145,320,208,[[-63200,672229]]);
    // Trace two oblique branches along their own axes as well.
    glandConnection(id,-61150,677475,110,75,[[-61112,677530],[-61014,677560]],false);
    glandConnection(id,-62250,672907,96,134,[[-62186,673098],[-62144,672950]],false);
    E.setPathology(id);
    // Intact terminal crypt, slough, and underlying stroma at each
    // ulcer edge. The deeper cribriform epithelium is still visible.
    for(const [x,y,part] of [
      [-61.1269,676.4934,'residual adenoma'],[-61.0908,676.4588,'ulcer slough'],
      [-61.0388,676.509,'desmoplasia'],[-61.3919,673.8928,'residual adenoma'],
      [-61.3337,673.891,'ulcer slough'],[-61.3291,673.8225,'desmoplasia'],
      [-57.842,675.058,'cribriform growth']
    ])assert.ok(hit(x,y).part.endsWith(part),id+' missing '+part+' at '+x+', '+y);
    E.setPathology('')
  }
}
console.log('Haustral grooves, continuous transverse colon lining, three taeniae, enteric plexuses, free serosa, continuous tumor glands and cancer invasion depth passed in both anatomies.');
