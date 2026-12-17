// Trace from the clear centre of the secretory coil to the outside of the heel.
// Flood bright pixels in the slide itself. No centreline or pitch from the drawing.
//   node build.js && node tools/sweat.js
const assert=require('node:assert/strict');
const {engine}=require('./lib');
const E=engine(),x0=95710,y0=1750590,W=198,H=2521;
function trace(px){
  const stack=[(1750616-y0)*W+95741-x0],seen=new Uint8Array(W*H),rows=new Map(),parts=new Set();
  let outside=false;
  while(stack.length){
    const i=stack.pop();
    if(seen[i])continue;
    seen[i]=1;
    const x=x0+i%W,y=y0+Math.floor(i/W),p=E.identify(x,y,px);
    if(p.organ==='Glass'){outside=true;continue}
    // The last partially covered row also blends solid keratin with the glass.
    if(y>=1753092&&p.part!=='Sweat pore')continue;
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
  assert.ok(last>=1753092&&rows.get(last).length>=19,'open pore');
  let turns=0,side=0,small=45,big=0;
  for(let y=1750653;y<=last;y++){
    const xs=rows.get(y),n=xs.length;
    assert.equal(n,Math.max(...xs)-Math.min(...xs)+1,'split lumen at '+y);
    small=Math.min(n,small);big=Math.max(n,big);
    const x=(Math.min(...xs)+Math.max(...xs))/2;
    if(y>1752480&&Math.abs(x-95834)>6){
      const dir=Math.sign(x-95834);
      if(side&&dir!==side)turns++;
      side=dir;
    }
    if(y<1752400)assert.ok(n<=11,'dermal lumen too wide at '+y);
  }
  assert.ok(small>=3&&big<=36&&turns>=6&&turns<=10,'narrow duct with a winding terminal segment');
  console.log(px+' µm/px, '+rows.size+' connected rows, '+turns+' crossings, '+rows.get(last).length+' µm opening');
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const px of [0.5,2])trace(px);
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
console.log('sweat: coil to pore passed in both anatomies');
