// Candidates that never draw. For each tile cull() lists the organs that may draw in it, and every sample of the tile then asks each of them how
// far away it is. An organ on the list that comes within reach of no sample costs the tile one look at a grid for every sample: about 3% of a
// low-power tile for each. This counts them over random tiles of a plane at five pixel sizes, and names the organs that are most often there
// for nothing: one with a large box, a coarse grid or a long reach (ext) can tax every tile near it.
//   node tools/cands.js [plane=0 [sex=0 [tiles=400]]]
// It reads the engine's own lists, which the page does not hand out: the built engine is given three more names to return, here only.
const fs=require('fs'),path=require('path'),{BUILD,BOX,rng}=require('./lib.js');
const [pl,sx,NT]=[+process.argv[2]||0,+process.argv[3]||0,+process.argv[4]||400];
const src=fs.readFileSync(path.join(BUILD,'engine.js'),'utf8'),tail=/return API;\}\s*\nif\(typeof module/;
if(!tail.test(src)){console.error('cands: the end of build/engine.js is not as expected; see where it returns API');process.exit(2)}
const m={exports:{}};new Function('module',src.replace(tail,'return Object.assign(API,{_PL:PL,_cull:cull,_n:()=>tcN,_tc:tc,_sdf:sdf});}\nif(typeof module'))(m);
const E=m.exports();E.setSex(sx);E.setPlane(pl);E.identify(0,0,100);
const P=E._PL[pl],b=BOX[pl],rnd=rng(7),N=64;
console.log('plane',pl,'sex',sx,'|',P.ORG.length,'organs |',NT,'tiles on tissue at each pixel size');
for(const px of [1,4,20,65,250]){let tiles=0,cand=0,idle=0,any=0;const who={};
  while(tiles<NT){const x=b[0]+rnd()*(b[2]-b[0]),y=b[1]+rnd()*(b[3]-b[1]);if(E.identify(x*1000,y*1000,px).organ==='Glass')continue;tiles++;
    const x0=x*1000-N*px/2,y0=y*1000-N*px/2,h=px*0.5+(px<1.6?26:0);E._cull((x0-h)/1000,(y0-h)/1000,(x0+N*px+h)/1000,(y0+N*px+h)/1000,px);   // (as renderTile() asks)
    const n=E._n(),C=E._tc.slice(0,n),hit=new Uint8Array(n);
    for(let j=0;j<N;j++)for(let i=0;i<N;i++){const X=(x0+(i+0.5)*px)/1000,Y=(y0+(j+0.5)*px)/1000;for(let k=0;k<n;k++)if(!hit[k]&&E._sdf(C[k].sh,X,Y)<C[k].ext)hit[k]=1}
    let f=0;for(let k=0;k<n;k++)if(!hit[k]){f++;who[C[k].name]=(who[C[k].name]||0)+1}
    cand+=n;idle+=f;if(f)any++}
  console.log(String(px).padStart(4)+' um | candidates a tile '+(cand/tiles).toFixed(2)+' | never within reach '+(idle/tiles).toFixed(2)+' | tiles with one '+String(Math.round(100*any/tiles)).padStart(2)+'% | '+
    Object.entries(who).sort((p,q)=>q[1]-p[1]).slice(0,6).map(e=>e[0]+' '+e[1]).join(', '))}
