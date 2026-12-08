// Find the nearest place where a tissue label occurs (the same search the tour uses).
//   node tools/find.js "Glomerular tuft" cx_mm cy_mm radius_mm step_um px_um      (SEX=1 for male anatomy)
const {E}=require('./render.js');
function find(part,cx,cy,r,step,px){const n=Math.ceil(r*1000/step),hit=(x,y)=>E.identify(x,y,px).part===part;
  for(let ring=0;ring<=n;ring++)for(let j=-ring;j<=ring;j++)for(let i=-ring;i<=ring;i++){if(Math.max(Math.abs(i),Math.abs(j))!==ring)continue;
    const x=cx*1000+i*step,y=cy*1000+j*step;if(hit(x,y)){let sx=0,sy=0,c=0;const q=step/2;
      for(let b=-12;b<=12;b++)for(let a=-12;a<=12;a++)if(hit(x+a*q,y+b*q)){sx+=x+a*q;sy+=y+b*q;c++}return [sx/c/1000,sy/c/1000]}}
  return null}
module.exports={find};
if(require.main===module){const a=process.argv.slice(2);console.log(JSON.stringify(find(a[0],+a[1],+a[2],+a[3],+a[4],+a[5])))}
