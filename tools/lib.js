// Shared by the tools: where the builds are, engines made from them, the extent of each section plane, the tour stops,
// a seeded random number generator, a PNG writer and a view renderer.
//   BUILD=dir   the build under test (default build/, written by `node build.js`)
//   REF=dir     the build to compare against (default build/ref/build, written by `node tools/ref.js`)
const fs=require('fs'),path=require('path'),zlib=require('zlib');
const ROOT=path.join(__dirname,'..');
const BUILD=process.env.BUILD?path.resolve(process.env.BUILD):path.join(ROOT,'build');
const REF=process.env.REF?path.resolve(process.env.REF):path.join(ROOT,'build','ref','build');

// A fresh engine from a build directory. Each call gives an independent engine, so two builds (or two sexes) can be held side by side.
function engine(dir,plane,sex){const f=path.resolve(dir||BUILD,'engine.js');
  if(!fs.existsSync(f)){console.error('no engine at '+f+(dir===REF?' : run `node tools/ref.js` first':' : run `node build.js` first'));process.exit(2)}
  const E=require(f)();
  // For a new case the reference may only know normal tissue. Allow
  // an explicit REF_PATHOLOGY='' without silencing misspelled IDs.
  const id=dir===REF?process.env.REF_PATHOLOGY??process.env.PATHOLOGY:process.env.PATHOLOGY;
  if(id&&E.setPathology)E.setPathology(id);
  const stain=dir===REF?process.env.REF_STAIN??process.env.STAIN:process.env.STAIN;
  if(stain)E.setStain(stain);
  E.setSex(sex|0);E.setPlane(plane|0);return E}
const hasRef=()=>fs.existsSync(path.join(REF,'engine.js'));

// Extent of each section plane in mm: [x0,y0,x1,y1]. 0 coronal, 1 sagittal, 2 the slide of transverse sections.
const BOX=[[-360,-10,360,1790],[-245,-10,235,1040],[-7,0,95,86]];
const PLANES=['coronal','sagittal','transverse'];

// The tour stops, as written in viewer.html.
function stops(){const s=fs.readFileSync(path.join(ROOT,'viewer.html'),'utf8'),m=s.match(/STOPS=\[([\s\S]*?)\n\];/);
  return (new Function('return ['+m[1]+']'))()}

// The places the random tests visit: every tour stop, and a few more. [x_mm, y_mm, width_um, plane, sex, name]
function places(){const P=stops().filter(s=>!s.home&&s.w).map(s=>[s.x,s.y,s.w,s.pl|0,s.sex|0,s.t]);
  P.push([152,396.5,6000,0,0,'lymph node'],[58,922,6000,0,0,'inguinal node'],[-104,431,30000,1,0,'breast'],[11.5,958,20000,0,1,'testis'],[12,938.6,6000,0,1,'epididymis'],
    [-34.7,300,8000,1,0,'trachea'],[-66,691,20000,0,0,'adrenal'],[130,628,30000,0,0,'spleen'],[-100,730,60000,0,0,'kidney'],[36,120,40000,0,0,'cerebellum'],[20,700,30000,0,0,'pancreas'],[168,1060,12000,0,0,'body wall']);
  return P}

// Seeded random numbers in [0,1): the same seed gives the same run on every machine.
function rng(seed){let a=seed|0;return()=>{a|=0;a=a+0x6D2B79F5|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296}}

function png(w,h,rgba){const crcT=[];for(let n=0;n<256;n++){let c=n;for(let k=0;k<8;k++)c=c&1?0xedb88320^(c>>>1):c>>>1;crcT[n]=c>>>0}
  const crc=b=>{let c=~0;for(const x of b)c=crcT[(c^x)&255]^(c>>>8);return (~c)>>>0};
  const chunk=(t,d)=>{const l=Buffer.alloc(4);l.writeUInt32BE(d.length);const td=Buffer.concat([Buffer.from(t),d]);const c=Buffer.alloc(4);c.writeUInt32BE(crc(td));return Buffer.concat([l,td,c])};
  const ih=Buffer.alloc(13);ih.writeUInt32BE(w,0);ih.writeUInt32BE(h,4);ih[8]=8;ih[9]=6;
  const raw=Buffer.alloc((w*4+1)*h);for(let y=0;y<h;y++){raw[y*(w*4+1)]=0;Buffer.from(rgba.buffer,rgba.byteOffset+y*w*4,w*4).copy(raw,y*(w*4+1)+1)}
  return Buffer.concat([Buffer.from([137,80,78,71,13,10,26,10]),chunk('IHDR',ih),chunk('IDAT',zlib.deflateSync(raw)),chunk('IEND',Buffer.alloc(0))])}

// A view centred on (cx,cy) mm, wum micrometres wide, as W x H RGBA bytes.
function raster(E,cx,cy,wum,W,H){H=H||W;const px=wum/W,T=64,out=new Uint8ClampedArray(W*H*4),tile=new Uint8ClampedArray(T*T*4),x0=cx*1000-W*px/2,y0=cy*1000-H*px/2;
  for(let ty=0;ty<H;ty+=T)for(let tx=0;tx<W;tx+=T){E.renderTile(x0+tx*px,y0+ty*px,px,T,tile);
    for(let j=0;j<T&&ty+j<H;j++)for(let i=0;i<T&&tx+i<W;i++){const s=(j*T+i)*4,d=((ty+j)*W+tx+i)*4;out[d]=tile[s];out[d+1]=tile[s+1];out[d+2]=tile[s+2];out[d+3]=255}}
  return out}
function writePng(file,W,H,rgba){fs.mkdirSync(path.dirname(path.resolve(file)),{recursive:true});fs.writeFileSync(file,png(W,H,rgba))}

// The stains that give a colour. Colour is 250, 248, 250 times exp(-absorbance); the rows are the absorbance of haematoxylin, eosin
// and brown pigment in red, green and blue (src/09_api.js). fitHE is exact on red and green; fitHEY on all three.
const ABS=[[0.65,0.045,0.10],[0.70,0.85,0.35],[0.29,0.47,0.85]],WHITE=[250,248,250];
function fitHE(rgb){const L=rgb.map((v,i)=>-Math.log(v/WHITE[i])),d=ABS[0][0]*ABS[1][1]-ABS[0][1]*ABS[1][0];
  const H=(L[0]*ABS[1][1]-L[1]*ABS[0][1])/d,E=(ABS[0][0]*L[1]-ABS[1][0]*L[0])/d;return {H,E,blueOff:250*Math.exp(-(0.29*H+0.47*E))-rgb[2]}}
function fitHEY(rgb){const L=rgb.map((v,i)=>-Math.log(v/WHITE[i])),det=a=>a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]),D=det(ABS);
  const r=[0,1,2].map(k=>det(ABS.map((row,i)=>row.map((v,j)=>j===k?L[i]:v)))/D);return {H:r[0],E:r[1],Y:r[2]}}

// A headless browser for the tools that drive the built page. Needs the playwright package; CHROME=path picks the browser to run.
const PAGE='file://'+path.join(ROOT,'index.html');
async function browser(){let pw;try{pw=require('playwright')}catch(e){console.error('this tool needs the playwright package: npm install playwright, or point NODE_PATH at a copy that is already installed');process.exit(3)}
  const exe=process.env.CHROME||(fs.existsSync('/usr/bin/google-chrome')?'/usr/bin/google-chrome':undefined);
  return pw.chromium.launch({executablePath:exe,args:['--no-sandbox']})}

// A vessel lumen may resolve to a particular cell when inspected at high power.
const blood=new Set(['Blood','Leukocyte','Monocyte','Basophil','Platelet','Neutrophil','Circulating lymphocyte','Eosinophil']);
// The strands and vessels of the subarachnoid space count as part of it where a test follows the outline of the brain.
const space=q=>/^(Arachnoid trabecula|Leptomeningeal )/.test(q.part)||q.organ==='Middle cerebral artery'||
  blood.has(q.part)&&/^(Cerebrum|Meninges|Hippocampus)$/.test(q.organ)?{...q,part:'Subarachnoid space'}:q;
module.exports={blood,space,ROOT,BUILD,REF,engine,hasRef,BOX,PLANES,stops,places,rng,png,raster,writePng,fitHE,fitHEY,PAGE,browser};
