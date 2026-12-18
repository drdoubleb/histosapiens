// Trace from the clear centre of the secretory coil to the surface of the heel and trunk.
// Flood bright pixels in the slide itself. No centreline or pitch from the drawing.
//   node build.js && node tools/sweat.js
const assert=require('node:assert/strict');
const {engine}=require('./lib');
const E=engine();
function trace(px,trunk){
  // Read the trunk sideways so y always advances towards the pore.
  const [x0,y0,W,H,startX,startY,bend,dermis,epidermis,axis,lip]=trunk?
    [695750,155790,198,1585,695789,155818,155855,157200,157221,695882,157347]:
    [95710,1750590,198,2521,95741,1750616,1750653,1752400,1752480,95834,1753092];
  const stack=[(startY-y0)*W+startX-x0],seen=new Uint8Array(W*H),rows=new Map(),parts=new Set();
  let outside=false;
  while(stack.length){
    const i=stack.pop();
    if(seen[i])continue;
    seen[i]=1;
    const x=x0+i%W,y=y0+Math.floor(i/W),p=trunk?E.identify(y,x,px):E.identify(x,y,px);
    if(p.organ==='Glass'){outside=true;continue}
    // The last partially covered row also blends solid keratin with the glass.
    if(y>=lip&&p.part!=='Sweat pore')continue;
    if(p.rgb[1]<214)continue;
    assert.ok(x>x0&&x<x0+W-1&&y>y0&&y<y0+H-1);
    assert.equal(p.organ,'Skin');
    parts.add(p.part);
    if(!rows.has(y))rows.set(y,[]);
    rows.get(y).push(x);
    stack.push(i+1,i-1,i+W,i-W);
  }
  assert.ok(outside,'a plug separates the lumen from the glass');
  assert.deepEqual([...parts],['Eccrine sweat gland','Eccrine duct · lumen','Acrosyringium · lumen','Sweat pore']);
  const last=Math.max(...rows.keys());
  // Measure on the last complete row. The trunk surface slopes slightly.
  const opening=rows.get(trunk?lip:last).length;
  assert.ok(last>=lip&&opening>=19,'open pore');
  let turns=0,side=0,small=45,big=0;
  for(let y=bend;y<=(trunk?lip:last);y++){
    const xs=rows.get(y),n=xs.length;
    assert.equal(n,Math.max(...xs)-Math.min(...xs)+1,'split lumen at '+y);
    small=Math.min(n,small);big=Math.max(n,big);
    const x=(Math.min(...xs)+Math.max(...xs))/2;
    if(y>epidermis&&Math.abs(x-axis)>6){
      const dir=Math.sign(x-axis);
      if(side&&dir!==side)turns++;
      side=dir;
    }
    if(y<dermis)assert.ok(n<=11,'dermal lumen too wide at '+y);
  }
  assert.ok(small>=3&&big<=36&&(trunk?turns===1:turns>=6&&turns<=10),'narrow duct with a winding terminal segment');
  console.log(trunk?'trunk':'heel',px+' µm/px, '+rows.size+' connected rows, '+turns+(turns===1?' crossing, ':' crossings, ')+opening+' µm opening');
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [0.5,2])for(const trunk of [false,true])trace(px,trunk);
  // One tubule in the heel, two secretory cell types and a basal myoepithelial nucleus.
  for(const px of [0.2,0.5,1,2]){
    const clear=E.identify(95821.6,1750573.97,px),dark=E.identify(95829.6,1750573.65,px);
    assert.equal(clear.part,'Eccrine clear cell');
    assert.equal(dark.part,'Eccrine dark cell');
    assert.ok(clear.rgb[1]>dark.rgb[1]+40,'contrast between neighbouring secretory cells');
    assert.equal(E.identify(95838.28,1750566.65,px).part,'Myoepithelial cell');
  }
  for(const x of [95821.6,95829.6])assert.equal(E.identify(x,1750573.8,4).part,'Eccrine sweat gland');
  // In the stretch curving round the Pacinian corpuscle the duct keeps
  // both rows on each side. The existing corpuscle remains intact.
  assert.equal(E.identify(95802,1751050,1).part,'Pacinian corpuscle');
  let row='';
  for(let x=95840;x<95885;x+=0.25){
    const p=E.identify(x,1751051,0.5);
    row+=!p.part.startsWith('Eccrine duct')?' ':p.rgb[0]<130?'N':p.rgb[1]>214?'L':'.';
  }
  assert.match(row.trim(),/^\.*N{6,}\.+N{6,}\.+L{18,34}\.+N{6,}\.+N{6,}\.*$/);
}
console.log('sweat: mixed secretory cells and two coil-to-pore traces passed in both anatomies');
