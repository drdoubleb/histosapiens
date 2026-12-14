// Is a box of the slide exactly as it was? Every pixel of the box in the reference build and in the working build, at one or more pixel
// sizes, and then random 64-pixel tiles at 1, 4 and 16 µm per pixel, each pair compared byte for byte.
//   node tools/same.js plane sex x0 y0 x1 y1 [px_um=100[,px...]] [tiles=300]      (mm; MASK=out/m.png writes a picture with what differs in red)
// Prints how many pixels differ, by level (10 mm of y) and the largest step in any channel, and ends `same` or `differs`.
// For a change that must leave a part of the body alone (everything below the wrist, the other planes): diff.js samples a grid and reports
// by organ; this looks at every pixel, which is what shows a shape that moved by a few micrometres.
const {engine,BUILD,REF,rng,writePng}=require('./lib.js'),a=process.argv.slice(2);
if(a.length<6){console.log('usage: node tools/same.js plane sex x0 y0 x1 y1 [px_um[,px...]] [tiles]');process.exit(1)}
const [pl,sx,x0,y0,x1,y1]=a.slice(0,6).map(Number),pxs=(a[6]||'100').split(',').map(Number),nt=a[7]===undefined?300:+a[7],mask=process.env.MASK;
const A=engine(REF,pl,sx),B=engine(BUILD,pl,sx),T=64,ta=new Uint8ClampedArray(T*T*4),tb=new Uint8ClampedArray(T*T*4);let bad=0;
for(const px of pxs){
  const W=Math.ceil((x1-x0)*1000/px/T)*T,H=Math.ceil((y1-y0)*1000/px/T)*T,nb=Math.ceil((y1-y0)/10),cnt=new Float64Array(nb+1),m=mask?new Uint8ClampedArray(W*H*4):null;let tot=0,big=0;
  for(let ty=0;ty<H;ty+=T)for(let tx=0;tx<W;tx+=T){const X=x0*1000+tx*px,Y=y0*1000+ty*px;A.renderTile(X,Y,px,T,ta);B.renderTile(X,Y,px,T,tb);
    for(let j=0;j<T;j++)for(let i=0;i<T;i++){const s=(j*T+i)*4,d=Math.max(Math.abs(ta[s]-tb[s]),Math.abs(ta[s+1]-tb[s+1]),Math.abs(ta[s+2]-tb[s+2]));
      if(m){const o=((ty+j)*W+tx+i)*4;m[o]=d?255:tb[s]*0.5+127;m[o+1]=d?0:tb[s+1]*0.5+127;m[o+2]=d?0:tb[s+2]*0.5+127;m[o+3]=255}
      if(d&&X+i*px<x1*1000&&Y+j*px<y1*1000){tot++;if(d>big)big=d;cnt[Math.min(nb,Math.floor((Y/1000+j*px/1000-y0)/10))]++}}}   // (the tiles reach past the box: only what lies in it counts)
  console.log(px+' µm per pixel: '+Math.round((x1-x0)*1000/px)+' x '+Math.round((y1-y0)*1000/px)+' pixels, '+tot+' differ'+(tot?' (largest step '+big+')':''));bad+=tot;
  for(let b=0;b<=nb;b++)if(cnt[b])console.log('  y '+(y0+b*10)+' to '+(y0+b*10+10)+': '+cnt[b]);
  if(m){const f=mask.replace(/\.png$/,'')+'_'+px+'.png';writePng(f,W,H,m);console.log('  wrote '+f)}}
if(nt){const R=rng(7);for(const px of [1,4,16]){let d=0;const first=[];
  for(let k=0;k<nt;k++){const X=(x0+R()*(x1-x0-T*px/1000))*1000,Y=(y0+R()*(y1-y0-T*px/1000))*1000;   // (each tile wholly inside the box)
   A.renderTile(X,Y,px,T,ta);B.renderTile(X,Y,px,T,tb);let q=0;
    for(let i=0;i<T*T*4;i+=4)if(ta[i]!==tb[i]||ta[i+1]!==tb[i+1]||ta[i+2]!==tb[i+2])q++;if(q){d++;if(first.length<4)first.push((X/1000).toFixed(2)+','+(Y/1000).toFixed(2)+' ('+q+' pixels)')}}
  console.log(px+' µm per pixel: '+nt+' random tiles, '+d+' differ'+(d?': '+first.join('  '):''));bad+=d}}
console.log(bad?'differs':'same');
