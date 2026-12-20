// Compare the long axis of each spindle nucleus in H&E to the visible
// collagen on both sides. This reads the rendered colors and labels,
// independently of the field used to position fibers and cells.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine();
E.setPathology('pmf');
const size=360,px=0.5;
let aligned=0,checked=0;
for(const [cx,cy] of [[1485.3,197966.8],[1968.7,198858.5]]){
  const mask=new Uint8Array(size*size),x0=cx-size*px/2,y0=cy-size*px/2;
  // Leave a clear border so neighboring rows cannot join at a tile edge.
  for(let j=1;j<size-1;j++)for(let i=1;i<size-1;i++){
    if(E.identify(x0+i*px,y0+j*px,px).part.endsWith('· Spindle cell'))mask[j*size+i]=1
  }
  for(let k=0;k<mask.length;k++)if(mask[k]){
    const todo=[k];
    mask[k]=0;
    let n=0,x=0,y=0,xx=0,xy=0,yy=0;
    while(todo.length){
      const p=todo.pop(),i=p%size,j=Math.floor(p/size);
      n++;x+=i;y+=j;xx+=i*i;xy+=i*j;yy+=j*j;
      for(const q of [p-size,p+size,p-1,p+1])if(mask[q]){mask[q]=0;todo.push(q)}
    }
    // The major axis of the connected profile from its second moments.
    if(n<40)continue;
    x/=n;y/=n;
    const a=Math.atan2(2*(xy/n-x*y),xx/n-x*x-yy/n+y*y)/2;
    const u=Math.cos(a),v=Math.sin(a);
    // Measure the direction of strongest contrast beside the nucleus.
    // Omit fat, vessels, cellular profiles and high-contrast edges.
    const tone=(i,j)=>{
      const p=E.identify(x0+x*px+u*i-v*j,y0+y*px+v*i+u*j,px);
      return p.part.endsWith('· fibrotic marrow')&&p.rgb[1]<225?p.rgb[1]:NaN
    };
    let normal=0,tangent=0,cross=0,points=0;
    for(const j of [-5,-4,-3,3,4,5])for(let i=-3;i<=3;i++){
      const along=tone(i+0.7,j)-tone(i-0.7,j),across=tone(i,j+0.7)-tone(i,j-0.7);
      if(Math.abs(along)+Math.abs(across)<70){normal+=across*across;tangent+=along*along;cross+=2*across*along;points++}
    }
    // A band running parallel to the nucleus has a perpendicular gradient.
    if(points>=16){
      const angle=Math.abs(Math.atan2(cross,normal-tangent)/2);
      if(angle<Math.PI/12)aligned++;
      checked++
    }
  }
}
assert(checked>=30&&aligned>=0.8*checked,aligned+' of '+checked+' spindles follow collagen');
for(const px of [0.25,1,4,16]){
  const a=new Uint8ClampedArray(64*64*4),b=new Uint8ClampedArray(32*32*4);
  E.renderTile(1483-32*px,197964-32*px,px,64,a);
  E.renderTile(1483-16*px,197964-16*px,px,32,b);
  for(let j=0;j<32;j++){
    const i=4*(64*(j+16)+16);
    assert.deepEqual(a.subarray(i,i+128),b.subarray(128*j,128*(j+1)))
  }
}
console.log('PMF collagen follows '+aligned+' of '+checked+' spindle axes within 15 degrees, shifted tiles match');
