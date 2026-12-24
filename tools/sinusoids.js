// Measure visible nuclei beside the two duct tips and in two other liver fields.
//   node tools/sinusoids.js
// The test only uses rendered colour and the part under the pointer. It does not know
// the generator's cell coordinates, the position of the wall or the fitted tangent.
const {engine,BUILD,raster}=require('./lib.js'),assert=require('node:assert/strict');
const E=engine(BUILD),px=0.2,W=1184,H=706;
function field(cx,cy,pl,sx){
  E.setPlane(pl);E.setSex(sx);
  assert.equal(E.identify(cx*1000,cy*1000,px).organ,'Liver','sinusoid field at '+cx+', '+cy);
  const view=raster(E,cx,cy,px*W,W,H),mask=new Uint8Array(W*H);
  for(let i=0;i<mask.length;i++){
    const r=view[i*4],g=view[i*4+1],b=view[i*4+2];
    if(r<176&&b>r*0.88)mask[i]=1;
    else if(r>190&&b<135&&g<134&&b<g+24)mask[i]=2;
  }
  const lumen=(x,y)=>E.identify(cx*1000+(x+0.5-W/2)*px,cy*1000+(y+0.5-H/2)*px,px).part==='Hepatic sinusoid';
  let hepatocytes=0,contact=0,nuclei=0,aligned=0,red=0,inside=0,round=0,oblique=0;
  for(let start=0;start<mask.length;start++){
    const colour=mask[start];if(!colour)continue;
    const stack=[start];mask[start]=0;
    let n=0,x=0,y=0,xx=0,xy=0,yy=0,border=false;
    while(stack.length){
      const j=stack.pop(),u=j%W,v=Math.floor(j/W);
      n++;x+=u;y+=v;xx+=u*u;xy+=u*v;yy+=v*v;
      if(!u||!v||u===W-1||v===H-1){border=true;continue}
      for(const next of [j-1,j+1,j-W,j+W])if(mask[next]===colour){mask[next]=0;stack.push(next)}
    }
    if(border||n*px*px<6)continue;
    x/=n;y/=n;xx=xx/n-x*x;xy=xy/n-x*y;yy=yy/n-y*y;
    const d=Math.hypot(xx-yy,2*xy),ratio=Math.sqrt((xx+yy+d)/(xx+yy-d));
    if(colour===2){
      if(n*px*px>47)continue;
      red++;if(lumen(x,y))inside++;
      if(ratio<1.22)round++;if(ratio>1.55)oblique++;
    }else if(ratio>2&&n*px*px<23){
      // Across the short axis, one side should face the lumen and the other the
      // parenchyma. Require that at the centre and 1.8 microns along both poles.
      const angle=0.5*Math.atan2(2*xy,xx-yy),c=Math.cos(angle)/px,s=Math.sin(angle)/px;
      let pos=0,neg=0;
      for(const t of [-1.8,0,1.8]){
        if(lumen(x+t*c-1.15*s,y+t*s+1.15*c))pos++;
        if(lumen(x+t*c+1.15*s,y+t*s-1.15*c))neg++;
      }
      nuclei++;if(Math.abs(pos-neg)===3)aligned++;
    }else if(ratio<1.35&&n*px*px>26&&n*px*px<63){
      // A hepatocyte nucleus should sit inside a plate with cytoplasm
      // around it. Probe just outside the measured nuclear footprint.
      const radius=Math.sqrt(n/Math.PI)+0.75/px;
      hepatocytes++;
      for(let k=0;k<16;k++){
        const a=k*Math.PI/8;
        if(lumen(x+radius*Math.cos(a),y+radius*Math.sin(a))){contact++;break}
      }
    }
  }
  console.log(cx,cy,'hepatocyte nuclei against lumen',contact+'/'+hepatocytes,'lining nuclei along wall',aligned+'/'+nuclei,'red cell centres in lumen',inside+'/'+red,'round',round,'oblique',oblique);
  return {hepatocytes,contact,aligned,nuclei,inside,red,round,oblique};
}
// The old coronal field now lies in the vena cava. Keep it in the redraws
// below and measure the lobules where stray rectangles of bile used to be.
const fields=[field(-109.174,628.617,0,0),field(6.319,598.26,0,0),field(-80,620.05,0,1),field(-55,544,1,0)];

for(const f of fields){
  assert(f.hepatocytes>=20&&!f.contact,'expected whole hepatocyte nuclei clear of the lumen');
  assert(f.nuclei>=20&&f.aligned>=0.85*f.nuclei,'too few lining nuclei follow a wall');
  assert(f.red>=12&&f.inside>=0.95*f.red,'red cell centres stray from the lumen');
  assert(f.round>=3&&f.oblique>=3,'expected both round and oblique red cells');
}

// These four channel centres used to be occupied by round nuclei.
// Check a 2 µm square in each, including both amyloid stain views.
for(const [x,y,pl] of [[-80209,620029.5,0],[-109135,628599.5,0],[6359,598231,0],[-55046,544028.5,1]]){
  E.setPlane(pl);
  for(const [id,stain] of [['',''],['amyloid',''],['amyloid','congo'],['amyloid','polarized']]){
    E.setPathology(id);E.setStain(stain);
    for(const p of [0.25,1,2])for(let i=-1;i<=1;i++)for(let j=-1;j<=1;j++){
      const {part,rgb}=E.identify(x+i,y+j,p);
      assert.equal(part,'Hepatic sinusoid');
      assert(stain==='polarized'?rgb[1]<30:rgb[1]>185,'unexpected signal in channel at '+x+', '+y);
    }
  }
}
E.setPathology('');E.setStain('');

// Move the tile boundaries by 16 pixels and visit other fields between draws.
// Include the restored fields and the two blood pools.
const views=[[-109.174,628.617,0,0],[6.319,598.26,0,0],[-8.359,558.382,0,0],
  [-80,620.05,0,1],[-55,544,1,0],[46.03831,477.962612,0,0]];
const draws=[];
for(const size of [0.125,0.25,0.5,1,2,4]){
  for(const [x,y,pl,sx] of views){
    E.setPlane(pl);E.setSex(sx);
    draws.push({x,y,pl,sx,size,first:raster(E,x,y,128*size,128)});
  }
}
for(const {x,y,pl,sx,size,first} of draws){
  E.setPlane(pl);E.setSex(sx);
  const next=raster(E,x,y,160*size,160);
  for(let j=0;j<128;j++){
    const k=4*((j+16)*160+16);
    const a=Buffer.from(first.buffer,j*512,512),b=Buffer.from(next.buffer,k,512);
    assert(a.equals(b),'redrawing '+x+', '+y+' at '+size+' µm/px changed row '+j);
  }
}
console.log('Passed',draws.length,'redraws with shifted tile boundaries');

// The blood pool switches to its mean stain once the cells become too small
// to resolve. Compare the same window at consecutive viewer zoom levels.
E.setPlane(0);E.setSex(0);
let prev,step=0;
for(const size of [0.5,1,2,4,8]){
  const width=384/size,v=raster(E,46.03831,477.962612,384,width),rgb=[0,0,0];
  for(let i=0;i<v.length;i+=4)for(let k=0;k<3;k++)rgb[k]+=v[i+k];
  for(let k=0;k<3;k++){
    rgb[k]/=width*width;
    if(prev)step=Math.max(step,Math.abs(rgb[k]-prev[k]));
  }
  prev=rgb;
}
assert(step<4,'visible change in mean blood colour between zoom levels');
console.log('Largest change in a mean blood colour channel',step.toFixed(2),'/ 255');
