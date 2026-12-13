// Does a pixel depend on the tile it is drawn in? It must not: the viewer cuts the slide into tiles wherever the view happens to fall.
// Random tiles are rendered and their pixels compared with identify() at the very same sample points. The tile renderer chooses the
// organs that can reach a whole tile; identify() chooses those within a millimetre of one point. Any difference means some organ, or
// some per-tile shortcut, answers differently depending on what else is in the tile.
//   node tools/tiles.js       ends "tiles: ... mismatches 0 | ... not repeatable 0"; exits 1 otherwise. Half a minute.
// Three sets of tiles: round every tour stop at fine and middle magnifications; wide ones that hold a stop and its neighbours; and
// wide ones across the whole of each plane in both sexes. A wide tile is centimetres across and holds many organs. (Above 250 um per pixel the renderer takes four samples to
// a pixel and identify() one, so the comparison stops there.)
const {engine,BUILD,BOX,PLANES,places,rng}=require('./lib.js');
const E=engine(BUILD),rnd=rng(77),N=64,out=new Uint8ClampedArray(N*N*4),t0=Date.now();let tiles=0,n=0,bad=0;
function tile(tx,ty,px,samples,where){E.renderTile(tx,ty,px,N,out);tiles++;
  for(let s=0;s<samples;s++){const i=(rnd()*N)|0,j=(rnd()*N)|0,x=tx+(i+0.5)*px,y=ty+(j+0.5)*px,q=E.identify(x,y,px),k=(j*N+i)*4;n++;
    if(Math.max(Math.abs(out[k]-q.rgb[0]),Math.abs(out[k+1]-q.rgb[1]),Math.abs(out[k+2]-q.rgb[2]))>0.51){bad++;
      if(bad<=8)console.log('DIFFERS',where,'px',px,'at',(x/1000).toFixed(4),(y/1000).toFixed(4),'| in the tile',[out[k],out[k+1],out[k+2]].join(' '),'| alone',q.rgb.map(v=>v.toFixed(0)).join(' '),q.organ,'|',q.part)}}}
for(const [cx,cy,w,pl,sx,name] of places()){E.setPlane(pl);E.setSex(sx);
  for(const px of [0.5,1,2,4,8,15.9,16,32,49,50,64])for(let t=0;t<2;t++){const ww=Math.max(w,800);tile(cx*1000+(rnd()-0.5)*ww*1.5-N*px/2,cy*1000+(rnd()-0.5)*ww*1.5-N*px/2,px,40,name)}
  for(const px of [128,250])for(let t=0;t<3;t++)tile(cx*1000-rnd()*N*px,cy*1000-rnd()*N*px,px,120,name)}   // (wide tiles that hold the place and its neighbours)
for(const pl of [0,1,2])for(const sx of [0,1]){E.setPlane(pl);E.setSex(sx);const b=BOX[pl];
  for(const px of [32,64,128,250])for(let t=0;t<(pl===2?40:140);t++)tile((b[0]+rnd()*(b[2]-b[0]))*1000,(b[1]+rnd()*(b[3]-b[1]))*1000,px,120,PLANES[pl]+(sx?' male':' female'))}
// And does a sample depend on what was sampled before it? The same point is asked for twice, with another point in between. The engine keeps
// its working state in shared variables, so a tissue that reads one it did not itself just set gives an answer that depends on its neighbours.
let rep=0,rbad=0;
for(const [cx,cy,w,pl,sx,name] of places()){E.setPlane(pl);E.setSex(sx);const ww=Math.max(w,800)*1.5;
  for(let i=0;i<400;i++){const px=Math.pow(2,rnd()*9-2),x=cx*1000+(rnd()-0.5)*ww,y=cy*1000+(rnd()-0.5)*ww,a=E.identify(x,y,px);
    E.identify(cx*1000+(rnd()-0.5)*ww,cy*1000+(rnd()-0.5)*ww,px);const b=E.identify(x,y,px);rep++;
    if(a.rgb[0]!==b.rgb[0]||a.rgb[1]!==b.rgb[1]||a.rgb[2]!==b.rgb[2]||a.organ!==b.organ||a.part!==b.part){rbad++;
      if(rbad<=8)console.log('NOT REPEATABLE',name,'px',px.toFixed(2),'at',(x/1000).toFixed(4),(y/1000).toFixed(4),'|',a.rgb.map(v=>v.toFixed(1)).join(' '),a.organ,'|',a.part,'| then',b.rgb.map(v=>v.toFixed(1)).join(' '),b.organ,'|',b.part)}}}
console.log('tiles: tiles',tiles,'samples',n,'mismatches',bad,'| repeated samples',rep,'not repeatable',rbad,'| ms',Date.now()-t0);if(bad||rbad)process.exit(1);
