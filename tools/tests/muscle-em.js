// Skeletal muscle under the electron microscope: the same fibers, nuclei and capillaries as on H&E, the lattice of the filaments, the bands of the
// sarcomere, and what electron microscopy adds in three disorders. Run after node build.js.
const assert=require('node:assert/strict'),{engine,rng}=require('../lib.js'),E=engine();
E.setPlane(2);E.setSex(0);
const use=(id,stain='em')=>{E.setPathology(id);E.setStain(stain)},at=(x,y,px)=>E.identify(x*1000,y*1000,px),part=(x,y,px)=>at(x,y,px).part,density=q=>(252-q.rgb[0])/236;
const field=(x,y,w,n)=>{const p=[];for(let j=0;j<n;j++)for(let i=0;i<n;i++)p.push([x+((i+0.5)/n-0.5)*w/1000,y+((j+0.5)/n-0.5)*w/1000]);return p};
const share=(pts,re,px)=>pts.filter(([x,y])=>re.test(part(x,y,px))).length/pts.length,mean=l=>l.reduce((a,b)=>a+b,0)/l.length;
const MITO='mitochondrial-myopathy',RAGGED=[84.574,71.606];

// ---- in register with the light microscope ----
for(const [id,x,y,w] of [['',84.6,71.4,190],[MITO,...RAGGED,150],['ibm',84.452,71.549,150],['dermatomyositis',88.5774,73.2261,150]]){
  const pts=field(x,y,w,150);use(id,'');const he=pts.map(([a,b])=>part(a,b,0.3));use(id);const em=pts.map(([a,b])=>part(a,b,0.3));
  const both=(re,rx)=>{let n=0,m=0;he.forEach((p,k)=>{if(re.test(p)){n++;if(rx.test(em[k]))m++}});return [m/n,n]};
  const nuc=both(/myonucleus$/,/^Myonucleus$/),cap=both(/capillary$/,/apillary|Endothel|Red blood cell|Pericyte/),gap=both(/^Endomys(?:ium|ial fibrosis)$/,/Endomysium|Collagen|fibroblast|Basement|Pericyte/);
  assert(nuc[1]>60&&nuc[0]>0.93&&cap[0]>0.93&&gap[0]>0.90,(id||'normal')+': nuclei, capillaries and endomysium in register '+[nuc,cap,gap].map(v=>v[0].toFixed(2)))}
{ // A lymphocyte of the infiltrate is a cell with a nucleus in the same place.
  const pts=field(84.452,71.549,150,150);use('ibm','');const ly=pts.filter(([x,y])=>part(x,y,0.3)==='Endomysial lymphocyte');use('ibm');
  assert(ly.length>200&&ly.filter(([x,y])=>part(x,y,0.3)==='Endomysial lymphocyte').length>0.9*ly.length,'lymphocytes '+ly.length)
}
// The mitochondria of a ragged red fiber lie where the trichrome is red.
{ const pts=field(...RAGGED,90,130);use(MITO,'gomori');const red=pts.map(([x,y])=>part(x,y,0.3)==='Subsarcolemmal mitochondria'),in1=pts.map(([x,y])=>/Ragged|Subsarcolemmal/.test(part(x,y,0.3)));use(MITO);
  const m=pts.map(([x,y])=>part(x,y,0.05)),fib=/^(?:A band|I band|Z disc|M line|Bare zone)/,inRim=[],rest=[];m.forEach((p,k)=>{if(in1[k])(red[k]?inRim:rest).push(p)});
  const a=inRim.filter(p=>fib.test(p)).length/inRim.length,b=rest.filter(p=>fib.test(p)).length/rest.length;
  assert(inRim.length>300&&a<0.25&&b>2*a&&b>0.33,'myofibrils in the red crescents '+a.toFixed(2)+', in the rest of the fibers '+b.toFixed(2));
  const heap=inRim.filter(p=>/itochondri|Paracryst/.test(p)).length/inRim.length;assert(heap>0.38,'mitochondria in the crescents '+heap.toFixed(2));
  use('');const f=share(pts,fib,0.05);assert(f>0.62,'myofibrils fill a normal fiber: '+f.toFixed(2))
}

// ---- the contractile apparatus ----
{ use('');const pts=field(84.574,71.606,64,240),of=re=>share(pts,re,0.02);
  const A=of(/^(?:A band|Bare zone of the A band|M line)$/),I=of(/^I band$/),Z=of(/^Z disc$/);
  assert(A/(A+I+Z)>0.45&&A/(A+I+Z)<0.75&&Z>0.008&&Z<0.07&&of(/^Bare zone/)>0.03,'the bands '+[A,I,Z].map(v=>v.toFixed(3)));
  const d=re=>mean(pts.map(([x,y])=>at(x,y,0.02)).filter(q=>re.test(q.part)).map(density));
  assert(d(/^Z disc$/)>d(/^A band$/)+0.12&&d(/^A band$/)>d(/^I band$/)+0.10,'Z discs are darkest, I bands palest')
}
{ // Thick filaments 44 nm apart, and two thin ones for each. Count dark spots in one myofibril.
  use('');const S=0.0013,N=300,spot=[],x0=84574,y0=71606;let c=null;
  for(let k=0;k<200&&!c;k++){const x=x0+(k%20-10)*0.21,y=y0+(k/20-5)*0.33;let ok=true;for(let a=0;a<12&&ok;a++)ok=E.identify(x+0.22*Math.cos(a*Math.PI/6),y+0.22*Math.sin(a*Math.PI/6),0.0013).part==='A band';if(ok)c=[x,y]}
  assert(c,'no A band found');const D=new Float32Array(N*N);for(let j=0;j<N;j++)for(let i=0;i<N;i++)D[j*N+i]=density(E.identify(c[0]+(i-N/2)*S,c[1]+(j-N/2)*S,S));
  const seen=new Uint8Array(N*N),groups=t=>{seen.fill(0);const o=[];for(let k=0;k<N*N;k++)if(D[k]>t&&!seen[k]){const q=[k];seen[k]=1;let m=0,X=0,Y=0,edge=false;while(q.length){const a=q.pop(),i=a%N,j=a/N|0;m++;X+=i;Y+=j;if(i<2||j<2||i>N-3||j>N-3)edge=true;for(const b of [a-1,a+1,a-N,a+N])if(b>=0&&b<N*N&&!seen[b]&&D[b]>t){seen[b]=1;q.push(b)}}if(!edge&&m>4)o.push([X/m,Y/m,m])}return o};
  const thick=groups(0.70).filter(g=>g[2]>45),w=thick.map(g=>2*Math.sqrt(g[2]/Math.PI)*S*1000);
  const near=thick.map(g=>thick.filter(h=>h!==g).map(h=>Math.hypot(h[0]-g[0],h[1]-g[1])*S*1000).sort((a,b)=>a-b)[0]);
  assert(thick.length>40&&thick.length<110&&mean(near)>36&&mean(near)<46&&mean(w)>11&&mean(w)<19,'thick filaments '+[thick.length,mean(near),mean(w)].map(v=>v.toFixed(1)))
}

// ---- what the electron microscope adds ----
{ // Crystals lie in rows inside mitochondria, and only in ragged red fibers. Their lines are about 18 nm apart.
  const pts=field(84.5675,71.6458,4,150);use(MITO);assert(share(pts,/^Paracrystalline inclusion$/,0.02)>0.07);use('');assert.equal(share(pts,/Paracryst|Abnormal/,0.02),0);
  use(MITO,'');const other=field(84.60,71.45,60,160).filter(([x,y])=>part(x,y,0.3)==='Muscle fiber');use(MITO);assert(other.length>9000);assert.equal(share(other,/Paracryst/,0.03),0,'crystals in a healthy fiber');
  // No crystal reaches the edge of its mitochondrion.
  const c=pts.filter(([x,y])=>part(x,y,0.01)==='Paracrystalline inclusion');let free=0;for(const [x,y] of c){let bad=false;for(let k=0;k<8;k++)if(/^(?:Sarcoplasm|Glycogen)$/.test(part(x+0.000022*Math.cos(k*Math.PI/4),y+0.000022*Math.sin(k*Math.PI/4),0.01)))bad=true;if(!bad)free++}
  assert(free===c.length,'a crystal at the edge')
}
{ // Tubulofilaments: hollow, so each shows as two dark lines. Measure across them where many run side by side.
  use('ibm');const pts=field(84.4446,71.538,1.4,60);assert(share(pts,/^Tubulofilaments$/,0.005)>0.95);
  assert(share(field(84.447,71.541,18,120),/^(?:Membranous whorl|Dense debris)$/,0.05)>0.06);
  const w=[];for(let k=0;k<240;k++){const x=84.4446+((k*37)%60/60-0.5)*0.0008,y=71.538+((k*53)%60/60-0.5)*0.0008;
    for(const [c,s] of [[1,0],[0.8,0.6],[0.6,0.8],[0,1],[-0.6,0.8],[-0.8,0.6]]){ // a filament crossed at a right angle: dark, pale, dark within 20 nm
      const v=[];for(let i=0;i<32;i++)v.push(density(at(x+c*i*1e-6,y+s*i*1e-6,0.0013)));
      const peaks=[];for(let i=1;i<31;i++)if(v[i]>v[i-1]&&v[i]>=v[i+1]&&v[i]>0.60)peaks.push(i);
      if(peaks.length>1&&peaks[1]-peaks[0]>8&&peaks[1]-peaks[0]<16)w.push(peaks[1]-peaks[0]+5)}}
  assert(w.length>40&&mean(w)>14.5&&mean(w)<19.5,'filaments '+w.length+', '+mean(w).toFixed(1)+' nm wide');
  use('');assert.equal(share(pts,/Tubulofil/,0.005),0)
}
{ // Dermatomyositis: the capillary that Normal shows has a thicker wall and an inclusion.
  const pts=field(88.5774,73.2261,7,170),wall=id=>{use(id);return share(pts,/^(?:Endothelium|Tubuloreticular inclusion)$/,0.03)},n=wall(''),d=wall('dermatomyositis');assert(d>1.5*n&&n>0.05,'endothelium '+[n,d]);
  assert(share(pts,/^Tubuloreticular inclusion$/,0.03)>0.010);use('');assert.equal(share(pts,/Tubuloret/,0.03),0)
}

// ---- drawing ----
{ // A view does not depend on the way there, and tiles agree with single samples.
  const F=[['',84.56,71.585,30],['',84.574,71.606,2],[MITO,...RAGGED,110],[MITO,84.5675,71.6458,4],['ibm',84.447,71.541,18],['ibm',84.4446,71.538,1],['dermatomyositis',88.5774,73.2261,12],[MITO,84.6,71.5,900]],A=engine(),B=engine(),r=rng(17),t=new Uint8ClampedArray(64*64*4);
  for(const [id,x,y,w] of F){for(const e of [A,B]){e.setPlane(2);e.setPathology(id);e.setStain('em')}
    const px=w/128,x0=x*1000-w/2,y0=y*1000-w/2;
    for(let q=0;q<4;q++){A.renderTile(x0+(q%2)*64*px,y0+(q>>1)*64*px,px,64,t);
      for(let k=0;k<220;k++){const i=(r()*64)|0,j=(r()*64)|0,X=x0+((q%2)*64+i+0.5)*px,Y=y0+((q>>1)*64+j+0.5)*px;if(k%9===0)B.identify(X+3000*px,Y-1700*px,px*(k%2?5:0.2));
        const g=Math.round(B.identify(X,Y,px).rgb[0]);assert(Math.abs(g-t[(j*64+i)*4])<2,(id||'normal')+' '+w+' um wide: tile '+t[(j*64+i)*4]+', sample '+g)}}}
}
{ // The tone holds from a few nanometers to a millimeter, and no density is invalid.
  for(const [id,x,y,w] of [['',84.6,71.4,170],[MITO,...RAGGED,150],['ibm',84.45,71.55,200]]){use(id);const pts=field(x,y,w,46),v=[0.02,0.2,0.6,1,1.6,3,6,12,20,30].map(px=>mean(pts.map(([a,b])=>{const q=at(a,b,px);assert(q.rgb.every(z=>z>=0&&z<=255),'invalid at '+px);return q.rgb[0]})));
    v.forEach((a,k)=>{if(k)assert(Math.abs(a-v[k-1])<9,(id||'normal')+' jumps between magnifications: '+v.map(z=>z.toFixed(0)))})}
}
console.log('Muscle on EM passed: fibers, nuclei, capillaries and lymphocytes in register with H&E, sarcomere bands, a filament lattice of 44 nm, mitochondria in the red crescents of ragged fibers, crystals, tubulofilaments and tubuloreticular inclusions.');
