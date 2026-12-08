// Render a view to PNG without a browser.
//   node tools/render.js out.png cx_mm cy_mm width_um [W=512] [H=W]
//   SEX=1 selects male anatomy (default 0, female). Run `node build.js` first.
const zlib=require('zlib'),fs=require('fs'),path=require('path');
const t0=Date.now();const E=require(path.join(__dirname,'..','build','engine.js'))();E.setSex(+process.env.SEX||0);E.setPlane(+process.env.PLANE||0);const tInit=Date.now()-t0;
function png(w,h,rgba){const crcT=[];for(let n=0;n<256;n++){let c=n;for(let k=0;k<8;k++)c=c&1?0xedb88320^(c>>>1):c>>>1;crcT[n]=c>>>0}
  const crc=b=>{let c=~0;for(const x of b)c=crcT[(c^x)&255]^(c>>>8);return (~c)>>>0};
  const chunk=(t,d)=>{const l=Buffer.alloc(4);l.writeUInt32BE(d.length);const td=Buffer.concat([Buffer.from(t),d]);const c=Buffer.alloc(4);c.writeUInt32BE(crc(td));return Buffer.concat([l,td,c])};
  const ih=Buffer.alloc(13);ih.writeUInt32BE(w,0);ih.writeUInt32BE(h,4);ih[8]=8;ih[9]=6;
  const raw=Buffer.alloc((w*4+1)*h);for(let y=0;y<h;y++){raw[y*(w*4+1)]=0;Buffer.from(rgba.buffer,y*w*4,w*4).copy(raw,y*(w*4+1)+1)}
  return Buffer.concat([Buffer.from([137,80,78,71,13,10,26,10]),chunk('IHDR',ih),chunk('IDAT',zlib.deflateSync(raw)),chunk('IEND',Buffer.alloc(0))])}
function view(file,cx,cy,wum,W,H){W=W||512;H=H||W;const px=wum/W,T=64,out=new Uint8ClampedArray(W*H*4),tile=new Uint8ClampedArray(T*T*4);
  const x0=cx*1000-W*px/2,y0=cy*1000-H*px/2;const t=Date.now();
  for(let ty=0;ty<H;ty+=T)for(let tx=0;tx<W;tx+=T){E.renderTile(x0+tx*px,y0+ty*px,px,T,tile);
    for(let j=0;j<T&&ty+j<H;j++)for(let i=0;i<T&&tx+i<W;i++){const s=(j*T+i)*4,d=((ty+j)*W+tx+i)*4;out[d]=tile[s];out[d+1]=tile[s+1];out[d+2]=tile[s+2];out[d+3]=255}}
  fs.mkdirSync(path.dirname(path.resolve(file)),{recursive:true});
  fs.writeFileSync(file,png(W,H,out));const us=(Date.now()-t)*1000/(W*H);
  const id=E.identify(cx*1000,cy*1000,px);console.log(file,'px='+px.toPrecision(3)+'um',us.toFixed(2)+' us/px',id.organ,'|',id.part)}
module.exports={view,E,tInit};
if(require.main===module){const a=process.argv.slice(2);if(a.length<4){console.log('usage: node tools/render.js out.png cx_mm cy_mm width_um [W] [H]');process.exit(1)}
  console.log('init ms',tInit);view(a[0],+a[1],+a[2],+a[3],+a[4]||512,+a[5]||0)}
