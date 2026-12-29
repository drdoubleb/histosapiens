// Skeletal muscle cut across, normal and in six disorders, with the skin, cord and medulla that two of them also show, and the perimysium of
// lengthwise muscle. The fibers of a fascicle are a list, so read the list and check the drawing against it. Coordinates in µm.
const assert=require('node:assert/strict');
const fresh=()=>{delete require.cache[require.resolve('../debug.js')];return require('../debug.js')};
const CASES=['','polymyositis','dermatomyositis','ibm','mitochondrial-myopathy','dmd','neurogenic-atrophy'];
const [HEALTHY,NEC,PHA,REG,INV,RRF,COX,VAC,HYP,ANG,TGT,FAT,CLU,PFA]=Array.from({length:14},(_,k)=>k);
const TAU=2*Math.PI,mean=a=>a.reduce((s,v)=>s+v,0)/a.length,spread=a=>{const m=mean(a);return Math.sqrt(mean(a.map(v=>(v-m)**2)))/m};
const between=(v,a,b,what)=>assert(v>=a&&v<=b,what+': '+v.toFixed(3)+' is not between '+a+' and '+b);

// The first tile that an engine draws comes out as it does later on, whichever case it opens with.
const first=new Map();
for(const id of ['','polymyositis','dermatomyositis','neurogenic-atrophy']){
  const {API}=fresh(),tile=new Uint8ClampedArray(24*24*4);
  API.setSex(0);API.setPlane(2);API.setPathology(id);API.renderTile(84488,71458,1,24,tile);first.set(id,tile)
}
const {API:E,ev}=fresh();
const use=(id,stain='',plane=2)=>{E.setPlane(plane);E.setSex(0);E.setPathology(id);E.setStain(stain)};
const at=(x,y,px=0.25)=>E.identify(x,y,px),part=(x,y)=>at(x,y).part,rgb=(x,y)=>at(x,y).rgb;
for(const [id,tile] of first){
  for(const other of CASES){use(other);part(85180,71400);part(84080,71720)}
  const again=new Uint8ClampedArray(tile.length);use(id);E.renderTile(84488,71458,1,24,again);
  assert.deepEqual(again,tile,(id||'Normal')+' depends on what was drawn before')
}

// Every fourth fascicle, with the fibers, nuclei and capillaries of each case.
const LISTS=new Map();
function fibers(id){
  if(!LISTS.has(id)){
    use(id);part(84700,71350);
    LISTS.set(id,ev(`myAll.filter(c=>c.keep).filter((c,k)=>k%4===1||c.id===97).map(c=>{const F=myFibers(c),f=k=>Array.from(F[k]);return {id:c.id,x:c.mx,y:c.my,far:c.far,cap:f('cap'),
      L:Array.from({length:F.n},(_,i)=>({x:F.x[i],y:F.y[i],r:F.r[i],t:F.t[i],st:F.st[i],lim:F.lim[i],tone:F.tone[i],depth:myInside(F.x[i],F.y[i]),
        band:myMode===MYDM?myBand(c,F.x[i],F.y[i]):0,load:myLoad(F.x[i],F.y[i]),nuc:Array.from(F.nuc.slice(F.na[i],F.na[i+1])),caps:(F.ca[i+1]-F.ca[i])/4}))}})`))
  }
  return LISTS.get(id)
}
const all=id=>fibers(id).flatMap(c=>c.L).filter(f=>f.lim>0);
const share=(L,test)=>L.filter(test).length/L.length;
// The fibers beside each fiber: those whose middles lie within a little more than both radii.
const beside=(c,f)=>c.L.filter(g=>g!==f&&g.lim>0&&Math.hypot(g.x-f.x,g.y-f.y)<1.35*(f.r+g.r));

// ----- the normal muscle -----
{
  const L=all('');
  between(mean(L.map(f=>2*f.r)),62,76,'diameter of a fiber');
  assert(spread(L.map(f=>f.r))<0.16,'fibers of one size');
  between(share(L,f=>f.t===0),0.40,0.50,'slow fibers');
  assert(L.every(f=>f.st===HEALTHY));
  // Nuclei lie at the edge. Of all the fibers in the block, fewer than 3% have one inside.
  assert(share(L,f=>f.nuc.length/6>=2)>0.97);
  use('');between(ev(`(()=>{let n=0,d=0;for(const c of myAll)if(c.keep){const F=myFibers(c);for(let i=0;i<F.n;i++){n++;d+=F.deep[i]}}return d/n})()`),0.01,0.03,'fibers with an internal nucleus');
  between(mean(fibers('').map(c=>new Set(c.cap.filter((_,k)=>k%4===0)).size/c.L.length)),1.2,1.7,'capillaries to a fiber');
  // Slow and fast fibers are mixed.
  const like=mean(fibers('').flatMap(c=>c.L.filter(f=>f.t===0).map(f=>beside(c,f)).filter(N=>N.length).map(N=>share(N,g=>g.t===0))));
  between(like,0.35,0.56,'slow neighbors of a slow fiber');
  // The block has a sheath all round, so that no fascicle is cut.
  use('');
  for(let k=0;k<120;k++){
    const a=k*TAU/120;let x,y,r=6400;
    do{r-=6;x=84700+r*Math.cos(a);y=71350+0.82*r*Math.sin(a)}while(at(x,y,1).organ==='Glass'&&r>0);
    let sheath=0;while(/Epimysium|Perimysium/.test(at(x,y,1).part)){sheath+=4;x-=4*Math.cos(a);y-=4*Math.sin(a)}
    assert(sheath>=24,'sheath of the block at '+k*3+' degrees is '+sheath+' µm')
  }
  // Two bag fibers and six chain fibers in one capsule.
  const seen=new Map();
  for(let y=70780;y<71020;y+=1.5)for(let x=82100;x<82340;x+=1.5){const p=part(x,y).replace(/ nucleus$/,'');seen.set(p,(seen.get(p)||0)+1)}
  for(const p of ['Spindle capsule','Periaxial space','Nuclear bag fiber','Nuclear chain fiber','Myelinated axon'])assert(seen.get(p)>20,p);
  assert(seen.get('Nuclear bag fiber')>seen.get('Nuclear chain fiber'))
}

// ----- every nucleus, capillary and cell is drawn whole -----
let nuclei=0,capillaries=0,cells=0;
for(const id of CASES){
  let cut=0,n=0;const C=fibers(id).filter((c,k)=>k%3===0||c.id===97);use(id);
  for(const c of C){
    for(const f of c.L)for(let q=0;q<f.nuc.length;q+=6){
      const [u,v,cs,sn,A,B]=f.nuc.slice(q,q+6);n++;
      if([[0.8*A,0],[-0.8*A,0],[0,0.7*B],[0,-0.7*B]].some(([a,b])=>rgb(f.x+u+a*cs-b*sn,f.y+v+a*sn+b*cs)[0]>208))cut++
    }
    const seen=new Set();
    for(let k=0;k<c.cap.length;k+=4){
      const [x,y,r]=c.cap.slice(k,k+3),key=x+','+y;if(seen.has(key))continue;seen.add(key);capillaries++;
      for(let a=0;a<12;a++)assert.equal(part(x+0.9*r*Math.cos(a*TAU/12),y+0.9*r*Math.sin(a*TAU/12)),'Endomysial capillary',(id||'Normal')+': capillary at '+key)
    }
    if(!id)continue;
    const Q=ev(`(()=>{const o=[],R=${c.far};myGuests(${c.x},${c.y},1);for(let j=Math.floor((${c.y}-R)/MYQ);j<=(${c.y}+R)/MYQ;j++)for(let i=Math.floor((${c.x}-R)/MYQ);i<=(${c.x}+R)/MYQ;i++){
      const k=mySeat(i,j);if(k>=0)o.push([myQ[k+4],myQ[k+5],myQ[k+6]])}return o})()`);
    for(const [x,y,r] of Q){cells++;
      for(let a=0;a<8;a++)assert.match(part(x+0.86*r*Math.cos(a*TAU/8),y+0.86*r*Math.sin(a*TAU/8)),/lymphocyte$|^Macrophage$/,id+': cell at '+x.toFixed(1)+','+y.toFixed(1))}
  }
  // (A lymphocyte can lie over a nucleus at the edge of a fiber.)
  assert(cut<=0.003*n,(id||'Normal')+': '+cut+' of '+n+' nuclei');nuclei+=n
}
assert(cells>5000);

// ----- polymyositis and inclusion body myositis: the same foci, inside the fascicles -----
const cellsAround=(id,X,Y,w)=>{
  use(id);const n={};
  for(let y=Y-w/2;y<Y+w/2;y+=3)for(let x=X-w/2;x<X+w/2;x+=3){const p=part(x,y);n[p]=(n[p]||0)+1}
  const total=Object.values(n).reduce((a,b)=>a+b);return p=>(n[p]||0)/total
};
for(const id of ['polymyositis','ibm']){
  const near=cellsAround(id,84500,71470,260);
  assert(near('Endomysial lymphocyte')>0.05,id);
  assert(near('Perivascular lymphocyte')===0);
  // Invaded fibers are not necrotic: away from the bay the sarcoplasm is that of the healthy fiber.
  const inv=all(id).filter(f=>f.st===INV);assert(inv.length>4,id+' invaded fibers');
  const green=st=>mean(all(id).filter(f=>f.st===st).map(f=>{let g=0;for(let k=0;k<16;k++)g+=rgb(f.x+(k%4-1.5)*3,f.y+((k>>2)-1.5)*3)[1]/16;return g}));
  assert(Math.abs(green(INV)-green(HEALTHY))<5&&green(PHA)>green(HEALTHY)+25,id+': invaded fibers keep their stain')
}
// The perimysium away from the foci is that of the normal slide.
{const P=[];use('');for(let k=0;k<4000&&P.length<60;k++){const x=82000+(k*137)%5400,y=69200+(k*911)%4300;if(part(x,y)==='Perimysium')P.push([x,y,rgb(x,y).join()])}
  use('polymyositis');assert(share(P,([x,y,c])=>rgb(x,y).join()===c)>0.8)}

// ----- dermatomyositis: small fibers at the edge, cells between the fascicles, few and wide capillaries -----
{
  const edge=f=>f.depth<f.band&&f.band>30,L=all('dermatomyositis'),rim=L.filter(edge),core=L.filter(f=>f.depth>f.band+60);
  assert(rim.length>100);
  assert(mean(rim.map(f=>f.r))<0.62*mean(core.map(f=>f.r)),'perifascicular atrophy');
  between(mean(core.map(f=>f.r))/mean(all('').filter(f=>f.depth>90).map(f=>f.r)),0.94,1.06,'fibers in the center');
  const near=cellsAround('dermatomyositis',84080,71740,300);
  assert(near('Perivascular lymphocyte')>10*near('Endomysial lymphocyte')&&near('Perivascular lymphocyte')>0.06);
  // Count the capillaries near spared and affected edges of the same fascicles.
  const density=id=>{const C=fibers(id);let n=0,wide=[];for(const c of C){const seen=new Set();for(let k=0;k<c.cap.length;k+=4){const [x,y,r]=c.cap.slice(k,k+3),key=x+','+y;
    if(seen.has(key))continue;seen.add(key);n++;wide.push(r)}}return [n/C.reduce((s,c)=>s+c.far*c.far,0),wide]};
  const [n0,r0]=density(''),[n1,r1]=density('dermatomyositis');
  between(n1/n0,0.35,0.72,'capillaries that are left');assert(share(r1,r=>r>4)>0.15&&share(r0,r=>r>4)===0,'dilated capillaries');
  const brown=(id,stain,F)=>{use(id,stain);return F.map(f=>{const c=rgb(f.x+0.4*f.r,f.y+0.2*f.r);return c[0]-c[2]})};
  const strong=rim.filter(f=>f.st===PFA&&f.tone>0.8).slice(0,60),mild=core.filter(f=>f.st===HEALTHY).slice(0,60);
  assert(mean(brown('dermatomyositis','mxa',strong))>45);assert(mean(brown('dermatomyositis','mxa',mild))<12);assert(mean(brown('polymyositis','mxa',mild))<12);
  const dead=L.filter(f=>f.st===NEC||f.st===PHA);assert(share(dead,f=>Math.hypot(f.x-86620,f.y-72920)<260)>0.25,'an infarct')
}
// The violet rash lies over the outer thigh and stops short of the knee and of the inner side.
{
  const rash=(x,y,w=700)=>{use('dermatomyositis','',0);let n=0;for(let j=-w;j<=w;j+=14)for(let i=-w;i<=w;i+=14)if(at(x+i,y+j,0.5).part==='Interface dermatitis')n++;return n};
  assert(rash(170750,1060200)>12);
  use('dermatomyositis','',0);const seen=[];use('','',0);
  for(const [x,y] of [[60000,1060000],[118000,1230000],[262000,700000]])seen.push([x,y,rgb(x,y).join()]);
  use('dermatomyositis','',0);for(const [x,y,c] of seen)assert.equal(rgb(x,y).join(),c)
}

// ----- mitochondria: ragged red and COX-deficient fibers -----
const color=(id,stain,F,d=0.12)=>{use(id,stain);return F.map(f=>rgb(f.x+d*f.r,f.y-d*f.r))};
{
  const A=all(''),L=all('mitochondrial-myopathy');
  assert.deepEqual(L.map(f=>[f.x,f.y,f.r]),A.map(f=>[f.x,f.y,f.r]),'size and place unchanged');
  const ragged=L.filter(f=>f.st===RRF);between(ragged.length/L.length,0.05,0.16,'ragged red fibers');
  assert(share(ragged,f=>f.t===0)>0.7,'mostly slow fibers');
  assert(mean(color('mitochondrial-myopathy','cox-sdh',ragged).map(c=>c[2]-c[0]))>25,'blue on COX–SDH');
  assert(mean(color('','cox-sdh',ragged).map(c=>c[0]-c[2]))>40,'brown in Normal');
  // The red rim: the reddest of twenty-four points just inside the membrane.
  use('mitochondrial-myopathy','gomori');
  const rim=ragged.map(f=>Math.max(...Array.from({length:48},(_,k)=>{const r=f.r*(k<24?0.86:0.94),c=rgb(f.x+r*Math.cos(k*TAU/24),f.y+r*Math.sin(k*TAU/24));return c[0]-c[1]})));
  assert(share(rim,v=>v>90)>0.85,'red crescents');
  for(const [id,lo,hi] of [['',0,0],['polymyositis',0,0],['ibm',0.02,0.09]])between(share(all(id),f=>f.st===RRF||f.st===COX),lo,hi,(id||'Normal')+' fibers without COX');
  const vac=all('ibm').filter(f=>f.st===VAC);between(vac.length/all('ibm').length,0.02,0.08,'fibers with vacuoles');
  use('ibm','p62');
  assert(share(vac,f=>{for(let j=-6;j<=6;j++)for(let i=-6;i<=6;i++){const c=rgb(f.x+i*f.r/9,f.y+j*f.r/9);if(c[0]-c[2]>70)return true}return false})>0.95,'p62 in vacuolated fibers')
}

// ----- Duchenne dystrophy: loss of dystrophin with spectrin as a control -----
{
  const L=all('dmd'),live=L.filter(f=>![NEC,PHA,FAT].includes(f.st));
  assert(spread(live.map(f=>f.r))>2.2*spread(all('').map(f=>f.r)),'fibers of every size');
  between(share(L,f=>f.st===FAT),0.08,0.35,'fat');
  // The darkest brown that a line from the middle of a fiber outwards meets.
  const outline=(id,stain,F)=>{use(id,stain);return F.map(f=>{let m=0;for(let r=0.5*f.r;r<1.5*f.r+4;r+=0.35){const c=rgb(f.x+r,f.y);m=Math.max(m,c[0]-c[2])}return m})};
  const some=live.filter((f,k)=>k%9===0&&f.st!==15),dead=L.filter(f=>f.st===PHA||f.st===NEC).slice(0,40);
  assert(share(outline('','dystrophin',all('').slice(0,60)),v=>v>70)===1);
  assert(share(outline('dmd','dystrophin',some),v=>v<35)>0.97);
  assert(share(outline('dmd','spectrin',some),v=>v>70)>0.97);
  assert(dead.length>10);
  use('dmd');const back=ev(`myAll.filter(c=>c.keep).flatMap(c=>{const F=myFibers(c);return Array.from({length:F.n},(_,i)=>({x:F.x[i],y:F.y[i],r:F.r[i],st:F.st[i],lim:F.lim[i]}))}).filter(f=>f.st===MYREV&&f.lim>0)`);
  between(back.length,3,9,'revertant fibers');
  assert(share(outline('dmd','dystrophin',back),v=>v>70)===1);
  // Groups at one stage.
  const together=(id,st)=>mean(fibers(id).flatMap(c=>c.L.filter(f=>f.st===st).map(f=>beside(c,f).filter(g=>g.st===st).length)));
  assert(together('dmd',PHA)>0.8&&together('dmd',REG)>1.5)
}

// ----- neurogenic atrophy: grouping, grouped atrophy, and its cause -----
{
  const C=fibers('neurogenic-atrophy'),type=mean(C.flatMap(c=>c.L.filter(f=>f.st!==CLU&&f.lim>0).map(f=>[f.t,beside(c,f)])).filter(([,N])=>N.length).map(([t,N])=>share(N,g=>g.t===t)));
  assert(type>0.80,'fibers of one type lie together: '+type);
  const wasted=C.flatMap(c=>c.L.filter(f=>f.st===ANG&&f.lim>0).map(f=>c.L.filter(g=>g!==f&&(g.st===ANG||g.st===CLU)&&Math.hypot(g.x-f.x,g.y-f.y)<50).length));
  assert(mean(wasted)>6&&share(wasted,n=>n>=4)>0.8,'they waste in groups');
  const L=all('neurogenic-atrophy'),big=L.filter(f=>f.st===HEALTHY),small=L.filter(f=>f.st===ANG);
  assert(mean(big.map(f=>f.r))>1.02*mean(all('').map(f=>f.r))&&mean(small.map(f=>f.r))<0.4*mean(big.map(f=>f.r)));
  const target=L.filter(f=>f.st===TGT);assert(target.length>20&&target.every(f=>f.t===0));
  const core=color('neurogenic-atrophy','nadh',target,0.05),ring=color('neurogenic-atrophy','nadh',target,0.30);
  assert(mean(core.map(c=>c[1]))>mean(ring.map(c=>c[1]))+60,'pale core, dark ring');
  // Large neurons go from the lumbar horn and stay in the oculomotor nucleus.
  const count=(id,X,Y,w)=>{use(id);let n=0;for(let y=Y-w/2;y<Y+w/2;y+=8)for(let x=X-w/2;x<X+w/2;x+=8)if(/^(Motor neuron|Bunina body)$/.test(at(x,y,0.5).part))n++;return n};
  between(count('neurogenic-atrophy',43600,73400,1600)/count('',43600,73400,1600),0.08,0.40,'motor neurons left');
  assert.equal(count('neurogenic-atrophy',21200,19500,1200),count('',21200,19500,1200));
  // The corticospinal tracts pale, and the dorsal columns do not.
  const tone=(id,x,y)=>{use(id);let g=0;for(let k=0;k<60;k++)g+=at(x+(k%8)*40,y+Math.floor(k/8)*40,16).rgb[1]/60;return g};
  for(const [x,y] of [[62300,49700],[54400,49700],[23800,56300]])assert(tone('neurogenic-atrophy',x,y)>tone('',x,y)+12,'tract at '+x);
  for(const [x,y] of [[59000,47400],[60100,47600],[20300,42600]])assert.equal(tone('neurogenic-atrophy',x,y),tone('',x,y),'spared at '+x)
}

// ----- the perimysium of lengthwise muscle -----
// A septum lies between two fibers and is never drawn across one. It widens and narrows, bends, and tapers to its ends without a step.
{
  const S=JSON.parse(ev(`(()=>{const T=new Map();
    for(let u=0;u<30000;u+=60)for(let v=0;v<5200;v+=5){muscleRow(u,v,false);if(Math.abs(musN)<musH){const k=musK;if(!T.has(k))T.set(k,[]);const L=T.get(k),e=L[L.length-1];
      if(e&&e[0]===u){e[2]=v}else L.push([u,v,v,musH])}}
    return JSON.stringify([...T])})()`)),runs=[];
  for(const [,L] of S){let r=[L[0]];for(let i=1;i<L.length;i++){if(L[i][0]-L[i-1][0]===60&&L[i][1]<L[i-1][2]+60&&L[i][2]>L[i-1][1]-60)r.push(L[i]);else{runs.push(r);r=[L[i]]}}runs.push(r)}
  const long=runs.filter(r=>r.length>50);assert(long.length>8,'septa: '+long.length);
  for(const r of long){
    const w=r.map(q=>2*q[3]),mid=r.map(q=>(q[1]+q[2])/2);
    for(let i=1;i<r.length;i++){assert(Math.abs(w[i]-w[i-1])<12,'a step in width');assert(Math.abs(mid[i]-mid[i-1])<10,'a step to one side')}
    assert(Math.max(...w)>1.7*Math.min(...w));
    const n=r.length-1;assert(Math.max(...mid.map((m,i)=>Math.abs(m-mid[0]-(mid[n]-mid[0])*i/n)))>5,'a straight septum')
  }
  // Just outside a septum the fibers begin at their own border.
  const off=ev(`(()=>{const o=[];for(let u=0;u<24000;u+=240)for(let v=0;v<4000;v+=20){muscleRow(u,v,false);const n=musN,h=musH,k=musK;if(h<2||Math.abs(n)>h+20)continue;
    for(const s of [1,-1]){
      let a=v-n,b=v-n+s*(1.6*h+20);const out=w=>{muscleRow(u,w,false);return musK!==k||Math.abs(musN)>musH};if(out(a)||!out(b))continue;
      while(Math.abs(b-a)>0.1){const m=(a+b)/2;if(out(m))b=m;else a=m}
      const f=muscleRow(u,b,true);if(musK===k)o.push(Math.abs(f-muscleEdge(k)))}}return o})()`);
  assert(off.length>500&&share(off,d=>d<1.5)>0.985,'fibers cut by a septum: '+(1-share(off,d=>d<1.5)))
}
console.log('Muscle: '+nuclei+' nuclei, '+capillaries+' capillaries and '+cells+' cells of the infiltrates drawn whole; seven states and the lengthwise septa passed.')
