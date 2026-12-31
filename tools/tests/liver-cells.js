// No sinusoid runs through a hepatocyte: in normal liver, in medical liver and in the masses of the liver each cell is one piece around its nucleus, and
// no border crosses a nucleus. Maps of 150 um at 0.5 um show which cell every place in the plates belongs to. A sinusoid that is thinner than that counts too.
const {API,ev}=require('../debug.js'),assert=require('node:assert/strict');
const N=300,S=0.5,FIELDS=[['','hep',[-91.61,587.83],[-91.35,587.45],[-90.2,588.9]],['mash','hep',[-91.61,587.83],[-90.9,586.6]],['hca','HCAT',[-91.5,582],[-94.5,577]],['iha','IHT',[-91.052,582.116],[-94.5,580.5]],
  ['bhca','CATT',[-90.9976,578.2287],[-91.5,582]],['fnh','FNT',[-91.5,582],[-94.5,577]],['hcc','HCT',[-91.5,582],[-94.5,579.9]],['cirrhosis','CRT',[-91.4,587.6],[-90.2,588.9]]];
// D: um from the nearest sinusoid, K: the cell, -1 for a sliver that no cell reaches, U: the number of its nucleus where that is drawn, 0 elsewhere, W: 1 if a
// thin sinusoid runs between this place and the next to the right, 2 below, 3 both
const map=ev(`(function(X,Y,id,kind){
  const D=new Float32Array(${N*N}),K=new Float64Array(${N*N}),U=new Float64Array(${N*N}),W=new Uint8Array(${N*N}),hep=kind==='hep';let T=null;
  if(!hepBodies)hepTables();
  if(!hep){sheetTables();hepMass=id==='cirrhosis'?'':id;if(kind==='HCT'){hccRegion(X+${N*S/2},Y+${N*S/2});T=HCT[hcK]}else T=eval(kind);if(id==='bhca')psOf=CATPS;if(id==='hcc')psOf=HCPS}
  for(let j=0;j<${N};j++)for(let i=0;i<${N};i++){
    const x=X+(i+0.5)*${S},y=Y+(j+0.5)*${S},q=j*${N}+i;
    if(hep){
      D[q]=livDepth(x,y);(typeof hepOwn==='function'?hepOwn:hepCell)(x,y);const C=livPlates,key=k=>C[k]*4099+C[k+1];K[q]=hepK<0||typeof hepNone==='number'&&hepK===hepNone?-1:key(hepK);
      const k=plateAt(floor((0.8*x+0.6*y)/20),floor((0.8*y-0.6*x)/20)),a=x-C[k+3],b=y-C[k+4],u=C[k+5],v=C[k+6];U[q]=C[k+2]&&mn(hyp(a-u,b-v),hyp(a+u,b+v))<0.95*C[k+2]?key(k):0}
    else{
      // (as the slide is drawn, so that the cell is the one that takes the stain)
      D[q]=(T.bed||(kind==='HCT'?hccPlates:T.room))(x,y);sheetDraw(x,y,0.5,T,D[q],1,0.1);K[q]=shI*4099+shJ;
      if(shR){const k=hepAt(hepSheets,shI+T.seed*HEPOWN,shJ,sheetPlace),A=hepSheets.a;U[q]=hyp(x-A[k+4],y-A[k+5])<0.9*A[k+3]?K[q]:0}}}
  if(hep)for(let j=0;j<${N-1};j++)for(let i=0;i<${N-1};i++)for(let n=0;n<2;n++){
    const q=j*${N}+i,r=n?q+${N}:q+1;if(D[q]<=0.6||D[r]<=0.6||D[q]+D[r]>2.3)continue;
    for(let t=1;t<4;t++)if(livDepth(X+(i+0.5+(n?0:t/4))*${S},Y+(j+0.5+(n?t/4:0))*${S})<0.6)W[q]|=n+1}
  hepMass='';return {D,K,U,W}})`);
const lines=[];
for(const [id,kind,...at] of FIELDS){
  API.setPlane(0);API.setSex(0);API.setPathology(id);API.setStain('');let area=0,loose=0,cells=0,tiny=0,bare=0,cut=0,slivers=0;
  for(const [x,y] of at){
    API.identify(x*1000,y*1000,0.25);const {D,K,U,W}=map(x*1000-N*S/2,y*1000-N*S/2,id,kind),seen=new Uint8Array(N*N),of=new Map();
    for(let q=0;q<N*N;q++)if(U[q]&&U[q]!==K[q]&&D[q]>0.6)cut++;   // (a nucleus lies in its own cell)
    for(let q=0;q<N*N;q++){
      if(D[q]<=0.6||seen[q])continue;const c={n:0,u:0,edge:false},todo=[q];seen[q]=1;
      while(todo.length){
        const p=todo.pop(),i=p%N,j=(p-i)/N;c.n++;if(U[p])c.u++;if(!i||!j||i===N-1||j===N-1)c.edge=true;
        for(const w of [i<N-1&&!(W[p]&1)?p+1:-1,i&&!(W[p-1]&1)?p-1:-1,j<N-1&&!(W[p]&2)?p+N:-1,j&&!(W[p-N]&2)?p-N:-1])if(w>=0&&!seen[w]&&D[w]>0.6&&K[w]===K[q]){seen[w]=1;todo.push(w)}}
      if(K[q]===-1){area+=c.n;slivers+=c.n;continue}
      if(!of.has(K[q]))of.set(K[q],[]);of.get(K[q]).push(c)}
    // Cells that reach the edge of the map cannot be judged. The piece with the nucleus, or the largest, is the cell, the others are loose.
    for(const L of of.values()){
      if(L.some(c=>c.edge))continue;L.sort((a,b)=>b.u-a.u||b.n-a.n);cells++;if(!L[0].u)bare++;if(L[0].n*S*S<40)tiny++;
      for(const c of L){area+=c.n;if(c!==L[0]&&c.n*S*S>3)loose+=c.n}}}
  const t=(id||'normal')+' '+(100*loose/area).toFixed(1)+'%';lines.push(t);
  assert.ok(cells>12,t+' too few cells '+cells);
  assert.ok(loose/area<0.01,t+' of the cells cut off by a sinusoid');
  assert.ok(slivers/area<0.04,t+' slivers without a cell '+(100*slivers/area).toFixed(1)+'%');
  assert.equal(cut,0,t+' borders across nuclei');
  assert.ok(tiny/cells<0.13,t+' splinters '+tiny+' of '+cells);
  assert.ok(bare/cells<(id==='mash'?0.7:0.42),t+' cells without a nucleus '+bare+' of '+cells)}
console.log('Liver cells passed: cut off by a sinusoid '+lines.join(', ')+' of their area. No border crosses a nucleus.');
