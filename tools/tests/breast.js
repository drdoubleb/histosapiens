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
  const F=[-98282.6,407715.4,180],[two,three,zero,one]=CASES.map(id=>membrane(id,'her2',F));
  assert(three[0]>2.6*two[0]&&two[0]>1.7*one[0]&&one[0]>zero[0]+0.012,'HER2 '+[three,two,one,zero].map(v=>v[0].toFixed(3)));
  assert(three[1]>0.35&&two[1]<0.12&&one[1]<0.01&&zero[1]===0,'strong HER2 '+[three,two,one,zero].map(v=>v[1].toFixed(3)));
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
  const ratio=id=>{use(id,'her2-fish');let red=0,green=0;
    for(let y=407680;y<407751;y+=0.35)for(let x=-98318;x<-98247;x+=0.35){const [r,g]=at(x,y,0.3).rgb;red+=Math.max(0,r-90);green+=Math.max(0,g-90)}
    return red/green};
  const [two,three,zero,one]=CASES.map(ratio);
  assert(three>3.2,'amplified: '+three.toFixed(2));
  for(const v of [two,zero,one])between(v,0.55,1.6,'not amplified')
}

// ----- the tissue around them -----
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
    for(const px of [0.4,1.4,3,9])jobs.push([id,stain,X+(rnd()-0.5)*300,Y+(rnd()-0.5)*300,px]);
  const tile=(e,[id,stain,x,y,px])=>{e.setPathology(id);e.setStain(stain);const t=new Uint8ClampedArray(40*40*4);e.renderTile(x,y,px,40,t);return t},
    first=jobs.map(j=>tile(A,j)),second=jobs.slice().reverse().map(j=>tile(B,j)).reverse();
  first.forEach((t,i)=>assert.deepEqual(t,second[i],'depends on what was drawn before: '+jobs[i]))
}
console.log('breast: '+seams+' seams at the chest wall, stains of four carcinomas and their controls, spared and displaced tissue, tone and drawing order passed');
