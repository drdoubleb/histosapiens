// Check the profiles visible in the coronal slide, in both anatomies.
// Run node build.js, then node tools/receptors.js.
const assert=require('node:assert/strict'),{engine}=require('./lib'),E=engine();
const meissner='Meissner corpuscle',fibre='Sensory nerve fibre';
const pacinian='Pacinian corpuscle',axon=pacinian+' · axon';
const X=92748.588,Y=1751000.262;
function at(x,y,px=0.5){
  const q=E.identify(x,y,px);
  assert.equal(q.organ,'Skin',x+', '+y);
  return q
}

// Follow the fibre into the base. The stack has multiple elongated dark
// nuclear profiles across its short axis. Exclude the capsule at each side.
function stack(){
  let rows=0,dark=false,prev=null;
  for(let y=1752400;y<=1752575;y++){
    const xs=[];
    let blue=0;
    for(let x=94863;x<=94903;x++){
      const p=at(x,y);
      if(p.part===fibre||p.part===meissner)xs.push(x);
      if(p.part===meissner&&Math.abs(x-94883)<12&&p.rgb[0]<145)blue++
    }
    assert.ok(xs.length>0,'gap at '+y);
    assert.equal(xs.length,xs.at(-1)-xs[0]+1,'split profile at '+y);
    if(prev)assert.ok(prev[0]<=xs.at(-1)&&prev.at(-1)>=xs[0],'disconnected at '+y);
    prev=xs;
    if(blue>=4&&!dark)rows++;
    dark=blue>=4
  }
  assert.ok(rows>=7&&rows<=11,rows+' rows of nuclei');
  assert.equal(at(94883,1752599).part,'Papillary dermis');
  return rows
}

// Along eight radii count the pink lamellae and check that their spacing
// increases towards the capsule. The central axon itself is cut across.
function rings(){
  let nuclei=0;
  for(let k=0;k<8;k++){
    const dx=Math.cos(k*Math.PI/4),dy=Math.sin(k*Math.PI/4);
    const lines=[];
    let d=0,dark=false;
    for(;d<420;d+=0.5){
      const p=at(X+dx*d,Y+dy*d);
      if(!p.part.startsWith(pacinian)){assert.equal(p.part,'Reticular dermis');break}
      if(p.rgb[0]<145)nuclei++;
      if(p.rgb[1]<182&&!dark)lines.push(d);
      dark=p.rgb[1]<182
    }
    assert.ok(d>245&&d<411,'radius '+d);
    const outer=lines.filter(v=>v>d*0.105&&v<d*0.98);
    assert.ok(outer.length>=21&&outer.length<=27,outer.length+' lamellae');
    assert.ok(outer.at(-1)-outer.at(-6)>1.3*(outer[5]-outer[0]),'wider peripheral spaces')
  }
  assert.ok(nuclei>10,'lamellar nuclei');
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [0.25,1,2.5,2.51,4.99,5,8.99,9,11.99,12,16,20,35,35.01]){
    assert.equal(at(X,Y,px).part,px<=2.5?axon:px<=35?pacinian:'Dermis');
    assert.equal(at(92726,1750939,px).part,px<=35?pacinian:'Dermis');
    assert.equal(at(321000,886600,px).part,px<=35?pacinian:'Dermis');
    if(px<12){
      assert.equal(at(94883,1752536,px).part,meissner);
      assert.equal(at(94882,1752450,px).part,fibre);
      assert.equal(at(330700,862160,px).part,meissner)
    }else assert.notEqual(at(94883,1752536,px).part,meissner)
  }
  // A varying dermal thickness used to cut this one through its centre.
  for(let dx=-180;dx<=180;dx+=10)
    assert.ok(at(-329679.584+dx,865781.332-0.5*dx).part.startsWith(pacinian));
  // Individual lamellae disappear before the much larger profile does.
  for(const [x,y] of [[X,Y],[-329679.584,865781.332]]){
    const rgb=at(x,y,16).rgb;
    for(const px of [32,64])assert(at(x,y,px).rgb.every((c,i)=>Math.abs(c-rgb[i])<2))
  }
  const rows=stack();rings();
  console.log('sex',sex,rows,'Meissner nuclear rows, entering fibre and eight Pacinian radii passed')
}
