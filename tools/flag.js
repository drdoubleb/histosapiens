// A view with every sample of one organ painted green: where does the body wall's own tissue show between the structures laid into it?
//   node tools/flag.js out.png cx_mm cy_mm width_um [organ="Skeletal muscle"] [W=800] [H=W]
//   SEX=1 male, PLANE=1 sagittal, 2 transverse, BUILD=dir, as for render.js. Prints the share of the view that was painted.
// Named muscles, tendons and ligaments are separate outlines laid over the wall's plain muscle, and a gap of a fraction of a millimetre between
// two of them shows that muscle through: a strip of muscle between a ligament and the capsule it should lie on reads as anatomy, and the checks
// cannot see it. Paint the wall's organ ("Skeletal muscle", "Subcutis") and look for slivers.
const fs=require('fs'),{engine,BUILD,png}=require('./lib.js'),a=process.argv.slice(2);
if(a.length<4){console.log('usage: node tools/flag.js out.png cx_mm cy_mm width_um [organ] [W] [H]');process.exit(1)}
const [out,cx,cy,w]=a,name=a[4]||'Skeletal muscle',W=+a[5]||800,H=+a[6]||W,E=engine(BUILD,+process.env.PLANE||0,+process.env.SEX||0),px=+w/W,o=new Uint8ClampedArray(W*H*4);
let n=0;for(let j=0;j<H;j++)for(let i=0;i<W;i++){const r=E.identify(+cx*1000+(i-W/2+0.5)*px,+cy*1000+(j-H/2+0.5)*px,px),k=(j*W+i)*4;
  if(r.organ===name){o[k]=40;o[k+1]=200;o[k+2]=90;n++}else{o[k]=r.rgb[0];o[k+1]=r.rgb[1];o[k+2]=r.rgb[2]}o[k+3]=255}
fs.writeFileSync(out,png(W,H,o));console.log(out,'px='+px.toFixed(1)+'um','"'+name+'" '+(n/(W*H)*100).toFixed(2)+'% of the view');
