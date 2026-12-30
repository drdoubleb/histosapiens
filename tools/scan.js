// Render small tiles over the places in tools/regions.js at many magnifications. Every tile must render whole, and every sample in it
// must have a colour, an organ and (unless it is bare glass) a part.
//   node tools/scan.js [group-name-pattern]      ends "scan: tiles N bad 0"; exits 1 otherwise
//   node tools/scan.js --part 1/8                every eighth group, starting with the first: check.js runs the eight parts side by side
//   node tools/scan.js --list                    the groups
// The whole set takes several minutes; a pattern (a regular expression on the group name, e.g. "eye|teeth") runs part of it.
const {engine,BUILD,rng}=require('./lib.js'),GROUPS=require('./regions.js');
const args=process.argv.slice(2),at=args.indexOf('--part'),[part,parts]=at<0?[1,1]:args.splice(at,2)[1].split('/').map(Number),arg=args[0];
if(!(part>=1&&part<=parts))throw Error('--part takes a number and a total, for example 1/8');
if(arg==='--list'){for(const g of GROUPS)console.log(g.name.padEnd(28),String((g.areas||[]).length+(g.points||[]).length).padStart(3),'places ',g.about);process.exit(0)}
const re=new RegExp(arg||'.'),E=engine(BUILD),N=64,out=new Uint8ClampedArray(N*N*4),SAMPLES=120;
let tiles=0,bad=0;const t0=Date.now();
GROUPS.forEach((g,gi)=>{if(!re.test(g.name)||gi%parts!==part-1)return;const rnd=rng(1000+gi),n0=tiles,b0=bad;
  if(g.path)E.setPathology(g.path);
  if(g.stain)E.setStain(g.stain);
  // A group can have both, e.g. the whole axilla and individual structures in its glands.
  // Visit areas first so that adding points leaves the original scattered samples in place.
  for(const [places,area] of [[g.areas,true],[g.points,false]])if(places)for(const p of places){
    const [pl,sx,cx,cy]=p,r=area?p[4]:0,name=p[p.length-1];E.setSex(sx);E.setPlane(pl);
    for(const px of g.px)for(let i=0;i<g.tiles;i++){
      const x0=area?(cx+(rnd()-0.5)*2*r)*1000:cx*1000-N*px/2+(rnd()-0.5)*px*24,y0=area?(cy+(rnd()-0.5)*2*r*(g.ySpan||1))*1000:cy*1000-N*px/2+(rnd()-0.5)*px*24;
      try{out.fill(0);E.renderTile(x0,y0,px,N,out);tiles++;let ok=true;
        for(let k=0;k<out.length&&ok;k+=4)if(out[k+3]!==255)ok=false;
        for(let s=0;s<SAMPLES&&ok;s++){const q=E.identify(x0+rnd()*N*px,y0+rnd()*N*px,px);
          if(!q.rgb||q.rgb.some(v=>!(v>=0&&v<=255))||!q.organ||(q.organ!=='Glass'&&!q.part)){ok=false;if(bad<10)console.log('BAD',g.name,'|',name,'px',px,'at',(x0/1000).toFixed(3),(y0/1000).toFixed(3),JSON.stringify(q))}}
        if(!ok)bad++}
      catch(e){bad++;if(bad<10)console.log('ERR',g.name,'|',name,'px',px,'at',(x0/1000).toFixed(3),(y0/1000).toFixed(3),e.stack.split('\n').slice(0,3).join(' | '))}}}
  if(g.path)E.setPathology(process.env.PATHOLOGY||'');
  if(g.stain)E.setStain(process.env.STAIN||'');
  console.log(g.name.padEnd(28),'tiles',String(tiles-n0).padStart(5),'bad',bad-b0)});
console.log('scan: tiles',tiles,'bad',bad,'ms',Date.now()-t0);if(bad)process.exit(1);
