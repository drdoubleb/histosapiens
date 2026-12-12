// Render a view to PNG without a browser.
//   node tools/render.js out.png cx_mm cy_mm width_um [W=512] [H=W]
//   SEX=1 selects male anatomy (default 0, female). PLANE=1 sagittal, 2 transverse (default 0, coronal).
//   BUILD=dir renders another build (for instance build/ref/build). Run `node build.js` first.
const fs=require('fs'),path=require('path'),{engine,BUILD,png}=require('./lib.js');
const t0=Date.now();const E=engine(BUILD,+process.env.PLANE||0,+process.env.SEX||0);const tInit=Date.now()-t0;
function view(file,cx,cy,wum,W,H){W=W||512;H=H||W;const px=wum/W,T=64,out=new Uint8ClampedArray(W*H*4),tile=new Uint8ClampedArray(T*T*4);
  const x0=cx*1000-W*px/2,y0=cy*1000-H*px/2;const t=Date.now();
  for(let ty=0;ty<H;ty+=T)for(let tx=0;tx<W;tx+=T){E.renderTile(x0+tx*px,y0+ty*px,px,T,tile);
    for(let j=0;j<T&&ty+j<H;j++)for(let i=0;i<T&&tx+i<W;i++){const s=(j*T+i)*4,d=((ty+j)*W+tx+i)*4;out[d]=tile[s];out[d+1]=tile[s+1];out[d+2]=tile[s+2];out[d+3]=255}}
  fs.mkdirSync(path.dirname(path.resolve(file)),{recursive:true});
  fs.writeFileSync(file,png(W,H,out));const us=(Date.now()-t)*1000/(W*H);
  const id=E.identify(cx*1000,cy*1000,px);console.log(file,'px='+px.toPrecision(3)+'um',us.toFixed(2)+' us/px',id.organ,'|',id.part)}
module.exports={view,E,tInit,png};
if(require.main===module){const a=process.argv.slice(2);if(a.length<4){console.log('usage: node tools/render.js out.png cx_mm cy_mm width_um [W] [H]');process.exit(1)}
  console.log('init ms',tInit);view(a[0],+a[1],+a[2],+a[3],+a[4]||512,+a[5]||0)}
