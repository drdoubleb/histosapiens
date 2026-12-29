// The breast and its four carcinomas. Checks that nothing is cut off where the breast ends
// before the chest wall, that every tumor has the stain pattern it teaches with the normal
// lobule and duct as controls, what each does to the tissue around it, and that the tone
// holds from high power to the overview.
const assert=require('node:assert/strict'),{engine,BUILD,rng}=require('../lib.js');
const E=engine(BUILD,1,0),CASES=['idc','idc-her2','idc-tnbc','ilc'];
const at=(x,y,px=0.5)=>E.identify(x,y,px),use=(id,stain='',plane=1)=>{E.setPathology(id);E.setStain(stain);E.setPlane(plane)};
const between=(v,a,b,what)=>assert(v>=a&&v<=b,what+': '+(+v).toFixed(3)+' is not between '+a+' and '+b);

// ----- where the breast ends -----
// Walk back from the breast toward the chest wall. Where the wall takes over there is fat
// on both sides, and the same fat.
use('');
let seams=0;
for(let y=384000;y<468000;y+=700)for(const px of [1,8]){
  let last=null;
  for(let x=-96000;x<-72000;x+=px*6){
    const q=at(x,y,px);
    if(last&&last.organ==='Breast'&&q.organ==='Subcutis'){
      seams++;
      for(const p of [last,q])assert.match(p.part,/^(Adipose tissue|Fibrous septum)$/,'cut off at '+[x,y,px,last.part,q.part]);
      break
    }
    last=q}
}
assert(seams>150,'seams found: '+seams);

// ----- the stains -----
// Share of the dark nuclei in the epithelium that are brown.
const EPITHELIUM=/(tubule|nest|cord|large cells|solid sheet|single file|cells|growth|in situ)$/;
function brown(id,stain,X,Y,w,plane=1,step=2.1){
  use(id,'',plane);
  const P=[];
  for(let y=Y-w/2;y<Y+w/2;y+=step)for(let x=X-w/2;x<X+w/2;x+=step){const q=at(x,y);if(EPITHELIUM.test(q.part)&&q.rgb[0]<118)P.push([x,y])}
  assert(P.length>400,id+' nuclei in the field: '+P.length);
  use(id,stain,plane);
  let n=0;for(const [x,y] of P){const [r,,b]=at(x,y).rgb;if(r>b+9)n++}
  return n/P.length
}
const NUCLEI=[-97680,407420,420],SHARE={
  er:[[0.85,1],[0,0.02],[0,0.02],[0.85,1]],pr:[[0.45,0.92],[0,0.02],[0,0.02],[0.35,0.85]],ki67:[[0.04,0.17],[0.28,0.52],[0.7,0.92],[0.02,0.14]]};
for(const [stain,rows] of Object.entries(SHARE))CASES.forEach((id,k)=>between(brown(id,stain,...NUCLEI),...rows[k],id+' '+stain));
// The same tumors in the axillary node.
between(brown('idc','er',-150000,396450,420,0),0.8,1,'ER in the nodal deposit');
between(brown('idc-tnbc','ki67',-150034,396500,300,0),0.65,0.95,'Ki-67 in the nodal deposit');
{ // Lobular cells are positive among negative lymphocytes, and few lie toward the capsule.
  const count=(x0,y0,y1)=>{let n=0,m=0;use('ilc','er',0);
    for(let y=y0;y<y1;y+=3)for(let x=x0;x<x0+300;x+=3){const q=at(x,y);if(q.rgb[0]>150)continue;m++;if(q.rgb[0]>q.rgb[2]+9)n++}return n/m};
  between(count(-150200,396650,396950),0.3,0.85,'ER in the lobular deposit');
  assert.equal(count(-149900,395960,396060),0,'no tumor beneath the capsule')
}

// HER2 and E-cadherin lie on the membranes. Mean DAB over the epithelium outside nuclei.
function membrane(id,stain,[X,Y,w],part=EPITHELIUM){
  use(id);const P=[];
  for(let y=Y-w/2;y<Y+w/2;y+=1.3)for(let x=X-w/2;x<X+w/2;x+=1.3){const q=at(x,y,0.3);if(part.test(q.part)&&q.rgb[0]>165)P.push([x,y])}
  assert(P.length>250,id+' cytoplasm in the field: '+P.length);
  use(id,stain);
  let s=0,strong=0;for(const [x,y] of P){const [r,,b]=at(x,y,0.3).rgb,d=Math.max(0,r-b)/90;s+=d;if(d>0.55)strong++}
  return [s/P.length,strong/P.length]
}
{ // The four scores of HER2, in the order of the cases.
  const F=[-98282.6,407715.4,180],[zero,three,two,one]=CASES.map(id=>membrane(id,'her2',F));
  // (2+ must not be mistaken for 3+: its lines are thin and pale, and hardly any point is dark)
  assert(three[0]>6*two[0]&&two[0]>1.7*one[0]&&one[0]>zero[0]+0.012,'HER2 '+[three,two,one,zero].map(v=>v[0].toFixed(3)));
  assert(three[1]>0.35&&two[1]<0.01&&one[1]<0.01&&zero[1]===0,'strong HER2 '+[three,two,one,zero].map(v=>v[1].toFixed(3)));
  assert.equal(membrane('','her2',[-97900,399400,300],/^Acinus$|epithelial cell/)[1],0,'normal acini are negative for HER2')
}
{ // Lobular carcinoma has lost E-cadherin. The duct among its cells and the luminal cells in the involved lobule keep it.
  const D=[-94577,408671,560],duct=/^(Lactiferous duct|Luminal epithelial cell|Myoepithelial cell)$/;
  for(const id of CASES.slice(0,3))between(membrane(id,'e-cadherin',D)[0],id==='idc-tnbc'?0.12:0.2,1,id+' E-cadherin');   // (weaker and patchier in the triple-negative tumor)
  between(membrane('ilc','e-cadherin',D)[0],0,0.03,'E-cadherin in lobular carcinoma');
  between(membrane('ilc','e-cadherin',D,duct)[0],0.2,1,'E-cadherin in the duct');
  const L=[-97964,399472,760];
  between(membrane('ilc','e-cadherin',L,/^Lobular carcinoma in situ$/)[0],0,0.03,'E-cadherin in LCIS');
  between(membrane('ilc','e-cadherin',L,/residual luminal cells$/)[0],0.25,1,'residual luminal cells');
  between(membrane('','e-cadherin',L,/^Acinus$|epithelial cell/)[0],0.2,1,'normal acini')
}
{ // Normal luminal cells: a minority have receptors.
  use('');const P=[];
  for(let y=399100;y<399850;y+=1.7)for(let x=-98350;x<-97600;x+=1.7){const q=at(x,y);if(q.part==='Luminal epithelial cell')P.push([x,y])}
  assert(P.length>900);
  for(const [stain,a,b] of [['er',0.1,0.42],['pr',0.06,0.36],['ki67',0,0.07]]){
    use('',stain);between(P.filter(([x,y])=>{const [r,,v]=at(x,y).rgb;return r>v+9}).length/P.length,a,b,'normal '+stain)}
}
{ // Light from the two probes, summed over one field.
  const ratio=(id,X=-98282.5,Y=407715.5)=>{use(id,'her2-fish');let red=0,green=0;
    for(let y=Y-35.5;y<Y+35.5;y+=0.35)for(let x=X-35.5;x<X+35.5;x+=0.35){const [r,g]=at(x,y,0.3).rgb;red+=Math.max(0,r-90);green+=Math.max(0,g-90)}
    return red/green};
  const [zero,three,two,one]=CASES.map(id=>ratio(id));
  assert(three>3.2,'amplified: '+three.toFixed(2));
  for(const v of [two,zero,one])between(v,0.55,1.6,'not amplified');
  // Lobular cells among fat cells and in a lobule show both probes, too.
  between(ratio('ilc',-96898,416965),0.55,1.6,'lobular cells in fat');
  between(ratio('ilc',-97920,399400),0.55,1.6,'lobular carcinoma in situ')
}

// ----- the tissue around them -----
{ // The files of lobular carcinoma run along the collagen of the breast, which turns this way and that, and they crowd together in places.
  const N=64,PX=5,W=N*PX,S=[];
  // The direction of what runs through a square and how clear it is (0 to 1), from the slopes of a picture.
  const course=v=>{let xx=0,yy=0,xy=0;
    for(let j=1;j<N-1;j++)for(let i=1;i<N-1;i++){const k=j*N+i,a=v[k+1]-v[k-1],b=v[k+N]-v[k-N];xx+=a*a;yy+=b*b;xy+=a*b}
    return [0.5*Math.atan2(2*xy,xx-yy)+Math.PI/2,Math.hypot(xx-yy,2*xy)/(xx+yy||1)]};
  for(let y=401500;y<417000;y+=1130)for(let x=-105500;x<-91000;x+=1130){
    use('');let plain=true;
    for(let k=0;k<25&&plain;k++)plain=/stroma/i.test(at(x+(k%5-2)*70,y+((k/5|0)-2)*70,2).part);
    if(!plain)continue;
    const t=new Uint8ClampedArray(4*N*N*4),v=new Float64Array(N*N),m=new Float64Array(N*N);let n=0;
    E.renderTile(x-W/2,y-W/2,PX/2,2*N,t);
    for(let j=0;j<2*N;j++)for(let i=0;i<2*N;i++)v[(j>>1)*N+(i>>1)]+=t[(j*2*N+i)*4+1];
    use('ilc');
    for(let j=0;j<N;j++)for(let i=0;i<N;i++)if(/^Invasive lobular/.test(at(x+(i+0.5)*PX-W/2,y+(j+0.5)*PX-W/2,1).part)){m[j*N+i]=1;n++}
    S.push({share:n/N/N,files:course(m),fibers:course(v)})
  }
  const share=S.map(s=>s.share).sort((a,b)=>a-b),q=f=>share[Math.floor(f*S.length)];
  let a=0,b=0,w=0,along=0,u=0;
  for(const {share,files:[t,c],fibers:[r,d]} of S)if(share>0.05){a+=c*Math.cos(2*t);b+=c*Math.sin(2*t);w+=c;along+=c*d*Math.cos(2*(t-r));u+=c*d}
  assert(S.length>30,'squares of collagen: '+S.length);
  between(Math.hypot(a,b)/w,0,0.5,'files that all run one way');
  between(along/u,0.85,1,'files along the collagen');
  assert(q(0.1)<0.55*q(0.5)&&q(0.9)>1.5*q(0.5),'files crowd in places: '+[0.1,0.5,0.9].map(f=>q(f).toFixed(3)))
}
{ // Lobular carcinoma leaves the duct alone. The ductal tumors have replaced it.
  const points=[];for(let k=0;k<40;k++)for(const r of [30,88,93])points.push([-94577+r*Math.cos(k*Math.PI/20),408671+r*Math.sin(k*Math.PI/20)]);
  const read=id=>{use(id);return points.map(([x,y])=>at(x,y).part)},normal=read('');
  assert.deepEqual(read('ilc'),normal,'duct within the lobular carcinoma');
  for(const id of CASES.slice(0,3))assert(read(id).every(p=>/Invasive/.test(p)),id+' replaces the duct')
}
{ // The triple-negative mass pushes the lobule below it away and flattens it. Farther out nothing has moved.
  const lobule=id=>{use(id);let n=0,sx=0,sy=0,yy=0,xx=0;
    for(let y=415600;y<419200;y+=14)for(let x=-101800;x<-98700;x+=14)if(/^(Acinus|Acinar lumen|Intralobular stroma|Luminal|Myoepi)/.test(at(x,y,2).part)){n++;sx+=x;sy+=y;xx+=x*x;yy+=y*y}
    return {n,x:sx/n,y:sy/n,tall:Math.sqrt(yy/n-(sy/n)**2),wide:Math.sqrt(xx/n-(sx/n)**2)}};
  const a=lobule(''),b=lobule('idc-tnbc');
  between(b.y-a.y,150,1100,'the lobule has moved away');
  assert(b.tall/b.wide<0.86*a.tall/a.wide,'the lobule is flattened');
  between(b.n/a.n,0.55,1,'the lobule is pressed, not cut');
  let same=0;const all=[];
  for(let k=0;k<90;k++){const t=k*Math.PI/45,r=12300,x=-97150+r*Math.cos(t),y=409500+0.96*r*Math.sin(t);use('');const p=at(x,y,2);use('idc-tnbc');const q=at(x,y,2);all.push(p);if(p.part===q.part&&p.rgb.join()===q.rgb.join())same++}
  assert.equal(same,all.length,'unaffected beyond the reach of the mass')
}

{ // An invasive front leaves each acinus of a lobule whole or replaces it. Three lobules in either tumor lie across one.
  const ring=/^(Acinus|Myoepithelial cell|Luminal epithelial cell)$/;
  for(const [id,X,Y] of [['idc',-102800,405000],['idc',-89250,415000],['idc-her2',-90350,407980],['idc-her2',-102280,416300]]){
    // Find the middles in Normal, from points of the lumen.
    use('');const M=[];
    for(let y=Y-560;y<Y+560;y+=9)for(let x=X-620;x<X+620;x+=9)if(at(x,y,2).part==='Acinar lumen'&&!M.some(m=>Math.hypot(m[0]-x,m[1]-y)<30)){
      let n=0,u=0,v=0;for(let b=-24;b<=24;b+=3)for(let a=-24;a<=24;a+=3)if(at(x+a,y+b,2).part==='Acinar lumen'){n++;u+=a;v+=b}
      M.push([x+u/n,y+v/n])}
    const count=([x,y])=>{let n=0;for(let k=0;k<24;k++)for(const r of [9,12,15,18,22])if(ring.test(at(x+r*Math.cos(k*Math.PI/12),y+r*Math.sin(k*Math.PI/12)).part))n++;return n};
    const before=M.map(count);use(id);const after=M.map(count);
    const gone=after.filter(n=>!n).length,same=after.filter((n,k)=>n&&n===before[k]).length;
    assert.equal(gone+same,M.length,id+' cuts acini near '+[X,Y]);
    assert(same>3&&(gone>3||Y===416300),id+' at a lobule: '+same+' acini stand, '+gone+' are gone')
  }
}

{ // Each acinus filled by lobular carcinoma in situ is closed. Walk out from its cells: the outer cell layer or the basement membrane comes last.
  use('ilc');let n=0;
  for(const [X,Y] of [[-97964,399472],[-97537,400300]])for(let y=Y-900;y<Y+900;y+=61)for(let x=X-900;x<X+900;x+=61){
    if(at(x,y).part!=='Lobular carcinoma in situ')continue;
    n++;
    for(let k=0;k<8;k++){let last='';for(let r=0;r<130;r++){const p=at(x+r*Math.cos(k*Math.PI/4),y+r*Math.sin(k*Math.PI/4)).part;if(!/^(Lobular carcinoma in situ|Acinar lumen)/.test(p))break;last=p}
      assert.match(last,/myoepithelial|basement/,'an involved acinus is open at '+[x,y,k])}
  }
  assert(n>150,'cells of LCIS: '+n)
}

{ // Each fat cell is whole: its lumen ends at a membrane, beside a normal lobule and where lobular cells part the fat.
  const PLACES={'':[[-99096,425782],[-90830,386321],[-97018,422040],[-91519,429998]],ilc:[[-103250,404180],[-103040,403960],[-103100,404060],[-96898,416965]]};
  for(const [id,at4] of Object.entries(PLACES)){
    use(id);let edges=0,bare=0;
    for(const [X,Y] of at4)for(let a=-60;a<=60;a+=3)for(const down of [0,1]){
      const Q=[];for(let b=-60;b<=60;b+=0.25)Q.push(down?at(X+a,Y+b,0.25):at(X+b,Y+a,0.25));
      for(let k=14;k<Q.length-14;k++){
        const fat=v=>v.part==='Adipose tissue';if(fat(Q[k])===fat(Q[k+1]))continue;
        const s=fat(Q[k])?-1:1,o=k+(s<0?0:1),inside=Q[o+12*s],outside=Q[o-12*s];   // (3 um to either side)
        if(!fat(inside)||inside.rgb[1]<236||fat(outside)||/septum/i.test(Q[o-6*s].part+outside.part))continue;
        edges++;let low=255;for(let n=-2;n<=8;n++)low=Math.min(low,Q[o+n*s].rgb[1]);
        if(low>158)bare++}}
    assert(edges>70,'edges of fat cells: '+[id,edges]);
    between(bare/edges,0,0.03,'fat cells that are cut off, '+(id||'normal'))
  }
}

// ----- tone and order of drawing -----
function mean(X,Y,w,px){
  const T=16,t=new Uint8ClampedArray(T*T*4),k=Math.max(1,Math.floor(w/px/T)),step=Math.max(1,Math.ceil(k/9)),s=[0,0,0];let n=0;
  for(let j=0;j<k;j+=step)for(let i=0;i<k;i+=step){E.renderTile(X-w/2+i*T*px,Y-w/2+j*T*px,px,T,t);for(let q=0;q<t.length;q+=4){s[0]+=t[q];s[1]+=t[q+1];s[2]+=t[q+2];n++}}
  return s.map(v=>v/n)
}
// Neighboring levels may differ a little, and the overview only a little more.
for(const [id,X,Y,w] of [['idc',-97680,407420,900],['idc-her2',-97680,407420,900],['idc-tnbc',-98800,406200,600],['idc-tnbc',-97350,410650,900],['ilc',-97680,407420,900],['ilc',-97964,399472,900]])
  for(const stain of ['','er','her2','e-cadherin','ki67']){
    use(id,stain);
    const near=mean(X,Y,w,1);let last=near;
    for(const px of [2,4,8,16,32]){
      const far=mean(X,Y,w,px),off=v=>Math.max(...far.map((c,i)=>Math.abs(c-v[i]))),what=[id,stain||'H&E',px,'tone'].join(' ');
      between(off(last),0,7.5,what+' step');between(off(near),0,12.5,what);last=far}
  }
{ // The same tiles from two engines, one of which draws them in the opposite order.
  const jobs=[],rnd=rng(11),A=engine(BUILD,1,0),B=engine(BUILD,1,0);
  for(const id of CASES)for(const stain of ['','her2','her2-fish'])for(const [X,Y] of [[-98300,407700],[-94577,408671],[-96900,416800],[-97964,399472],[-104300,410200]])
    for(const px of [0.4,1.4,3,6.2,9])jobs.push([id,stain,X+(rnd()-0.5)*300,Y+(rnd()-0.5)*300,px]);
  const tile=(e,[id,stain,x,y,px])=>{e.setPathology(id);e.setStain(stain);const t=new Uint8ClampedArray(40*40*4);e.renderTile(x,y,px,40,t);return t},
    first=jobs.map(j=>tile(A,j)),second=jobs.slice().reverse().map(j=>tile(B,j)).reverse();
  first.forEach((t,i)=>assert.deepEqual(t,second[i],'depends on what was drawn before: '+jobs[i]))
}
{ // Nothing in H&E is quite black. A pixel that is has met a value that is not a number.
  const A=engine(BUILD,1,0),N=256,t=new Uint8ClampedArray(N*N*4);
  for(const id of CASES)for(const [X,Y] of [[-97964,399472],[-97680,407420]])for(const px of [1.5,3,6.2]){
    A.setPathology(id);A.renderTile(X-N*px/2,Y-N*px/2,px,N,t);
    let n=0;for(let k=0;k<t.length;k+=4)if(t[k]+t[k+1]+t[k+2]===0)n++;
    assert.equal(n,0,'black pixels: '+[id,X,Y,px])}
}
console.log('breast: '+seams+' seams at the chest wall, stains of four carcinomas and their controls, spared and displaced tissue, tone and drawing order passed');
