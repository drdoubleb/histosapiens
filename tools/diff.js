// The working build against the reference build, sampled on a grid at three magnifications: which organs do the differences fall in?
//   node tools/diff.js                      every plane, both sexes
//   node tools/diff.js plane sex [step_mm]  one of them, on a finer or coarser grid
// Ends "diff: samples N | organ changed a | part changed b | colour only c". A change that was meant to touch one organ should list that organ
// and its neighbours and nothing else; "organ changed" counts places that now belong to a different organ. Needs `node tools/ref.js` first.
const {engine,BUILD,REF,BOX,PLANES}=require('./lib.js');
const a=process.argv.slice(2).map(Number),runs=a.length?[[a[0],a[1],a[2]||(a[0]===2?0.25:1.3)]]:[[0,0,1.3],[0,1,1.3],[1,0,1.3],[1,1,1.3],[2,0,0.25],[2,1,0.25]];
let N=0,nOrg=0,nPart=0,nCol=0;
for(const [pl,sx,step] of runs){const A=engine(REF,pl,sx),B=engine(BUILD,pl,sx),box=BOX[pl];
  for(const px of [2,33,260]){const T={};let n=0,nd=0;
    for(let y=box[1];y<box[3];y+=step)for(let x=box[0];x<box[2];x+=step){const X=(x+0.37)*1000,Y=(y+0.21)*1000,p=A.identify(X,Y,px),q=B.identify(X,Y,px);n++;
      const d=Math.abs(p.rgb[0]-q.rgb[0])+Math.abs(p.rgb[1]-q.rgb[1])+Math.abs(p.rgb[2]-q.rgb[2]),org=p.organ!==q.organ,part=!org&&p.part!==q.part;
      if(org||part||d>0.5){nd++;if(org)nOrg++;else if(part)nPart++;else nCol++;
        const k=org?p.organ+' -> '+q.organ:q.organ+(part?'  (part name)':''),t=T[k]||(T[k]={n:0,d:0});t.n++;if(d>t.d)t.d=d}}
    N+=n;console.log(PLANES[pl],sx?'male':'female','px',px,'samples',n,'differ',nd);
    for(const [k,t] of Object.entries(T).sort((u,v)=>v[1].n-u[1].n))console.log('   '+String(t.n).padStart(6)+'  '+k.padEnd(52)+' largest colour difference '+t.d.toFixed(1))}}
console.log('diff: samples',N,'| organ changed',nOrg,'| part changed',nPart,'| colour only',nCol);
