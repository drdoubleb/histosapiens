// Mean colour of a box at each magnification, rendered as tiles (so it is what the viewer shows), with the step from one level to the next.
//   node tools/levels.js plane sex x0_mm y0_mm x1_mm y1_mm [max_px=256]
// Keep the box inside one tissue and no larger than a millimetre or two: at fine levels a large box is sampled on a lattice of tiles, and the
// means get noisier. BUILD=build/ref/build gives the same for the reference build.
const {engine,BUILD}=require('./lib.js');const [pl,sx,x0,y0,x1,y1,mxp]=process.argv.slice(2).map(Number);
if(!(y1>y0)){console.log('usage: node tools/levels.js plane sex x0 y0 x1 y1 [max_px]');process.exit(1)}
const E=engine(BUILD,pl,sx),T=64,t=new Uint8ClampedArray(T*T*4);let prev=null;
for(const px of [0.5,1,2,4,8,16,32,64,128,256].filter(p=>p<=(mxp||256))){const nx=Math.max(1,Math.round((x1-x0)*1000/px)),ny=Math.max(1,Math.round((y1-y0)*1000/px)),s=[0,0,0];let n=0;
  const skip=Math.max(1,Math.ceil(Math.sqrt(nx*ny/(T*T)/4000)));
  for(let ty=0;ty<ny;ty+=T*skip)for(let tx=0;tx<nx;tx+=T*skip){E.renderTile(x0*1000+tx*px,y0*1000+ty*px,px,T,t);
    for(let j=0;j<T&&ty+j<ny;j++)for(let i=0;i<T&&tx+i<nx;i++){const k=(j*T+i)*4;s[0]+=t[k];s[1]+=t[k+1];s[2]+=t[k+2];n++}}
  const m=s.map(v=>v/n);console.log(('px '+px).padEnd(8),m.map(v=>v.toFixed(1).padStart(6)).join(' '),prev?'  step '+m.map((v,i)=>(v-prev[i]).toFixed(1).padStart(5)).join(' '):'');prev=m}
