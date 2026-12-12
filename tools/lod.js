// Zoom-level audit. For one or two patches of every organ in a plane: the mean colour of the same points at 256, 128, ... 1 um per pixel,
// and the largest step between neighbouring levels. A large step is what the eye sees as a jump in tone while zooming.
//   node tools/lod.js plane sex [rows=40]           the worst patches of the working build
//   node tools/lod.js plane sex [rows] --ref        also the reference build at the same points: which patches got better, which worse
// A patch is 1.6 mm (0.8 mm for a small organ), so a coarse texture (large follicles, big vessels) is noisy by a unit or two: check a step you
// care about with tools/levels.js or tools/farfine.js before acting on it. A few minutes per plane and sex.
const {engine,BUILD,REF,BOX,rng}=require('./lib.js');
const args=process.argv.slice(2),withRef=args.includes('--ref'),[pl,sx,rows]=args.filter(v=>v!=='--ref').map(Number);
if(!(pl>=0)){console.log('usage: node tools/lod.js plane sex [rows] [--ref]');process.exit(1)}
const E=engine(BUILD,pl,sx|0),R=withRef?engine(REF,pl,sx|0):null,B=BOX[pl],G=[5,4,1][pl],rnd=rng(11),LV=[256,128,64,32,16,8,4,2,1];
const org={};
for(let y=B[1];y<B[3];y+=G)for(let x=B[0];x<B[2];x+=G){const q=E.identify(x*1000,y*1000,200);if(!q.organ||q.organ==='Glass')continue;
  const h=G/2;let same=0;for(const [dx,dy] of [[h,0],[-h,0],[0,h],[0,-h]])if(E.identify((x+dx)*1000,(y+dy)*1000,200).organ===q.organ)same++;
  (org[q.organ]||(org[q.organ]=[])).push([same,x,y])}
function steps(En,pts){const mean=LV.map(px=>{let r=0,g=0,b=0;for(const p of pts){const q=En.identify(p[0],p[1],px).rgb;r+=q[0];g+=q[1];b+=q[2]}return [r/pts.length,g/pts.length,b/pts.length]});
  const dist=(u,v)=>Math.hypot(u[0]-v[0],u[1]-v[1],u[2]-v[2]);let worst=0,at='';const st=[];
  for(let i=1;i<LV.length;i++){const d=dist(mean[i],mean[i-1]);st.push(d.toFixed(0));if(d>worst){worst=d;at=LV[i-1]+'>'+LV[i]}}
  return {worst,at,st:st.join(' '),end:dist(mean[0],mean[LV.length-1])}}
const out=[];
for(const name in org){const pts=org[name].sort((u,v)=>v[0]-u[0]),pick=[pts[0]];if(pts.length>6)pick.push(pts[Math.floor(pts.length/2)]);
  for(const [s,x,y] of pick){const F=s>=4?1.6:0.8,P=[];for(let i=0;i<1400;i++)P.push([(x+(rnd()-0.5)*F)*1000,(y+(rnd()-0.5)*F)*1000]);
    const keep=P.filter(p=>E.identify(p[0],p[1],2).organ===name);if(keep.length<200)continue;   // only points that lie in this organ at high power
    out.push({name,x,y,a:steps(E,keep),b:R?steps(R,keep):null})}}
out.sort((u,v)=>v.a.worst-u.a.worst);
for(const o of out.slice(0,rows||40))console.log(o.a.worst.toFixed(1).padStart(5),o.name.padEnd(38).slice(0,38),o.a.at.padEnd(8),String(o.x).padStart(5),String(o.y).padStart(5),' steps',o.a.st,' end-to-end',o.a.end.toFixed(0)+(o.b?'   (reference '+o.b.worst.toFixed(1)+')':''));
let line='lod: organs '+Object.keys(org).length+' | patches '+out.length+' | worst step '+(out[0]?out[0].a.worst.toFixed(1):'-');
if(R){const d=out.map(o=>({o,d:o.a.worst-o.b.worst})),worse=d.filter(v=>v.d>1.5).sort((u,v)=>v.d-u.d),better=d.filter(v=>v.d<-1.5);
  line+=' | better '+better.length+' | worse '+worse.length;
  for(const v of worse.slice(0,12))console.log('WORSE',v.o.name.padEnd(38).slice(0,38),String(v.o.x).padStart(5),String(v.o.y).padStart(5),' worst step',v.o.b.worst.toFixed(1),'->',v.o.a.worst.toFixed(1))}
console.log(line);
