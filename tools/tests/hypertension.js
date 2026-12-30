// What years of high blood pressure do to the kidney, the heart and the deep parts of the brain, and the arteries of the kidney and the deep nuclei that
// Normal shows for comparison. Run after node build.js.
const assert=require('node:assert/strict'),{engine,rng}=require('../lib.js'),E=engine();
const use=(id,stain='')=>{E.setPathology(id);E.setStain(stain)},at=(x,y,px=1)=>E.identify(x*1000,y*1000,px),part=(x,y,px)=>at(x,y,px).part;
E.setPlane(0);E.setSex(0);
const area=(x,y,w,n)=>{const p=[];for(let j=0;j<n;j++)for(let i=0;i<n;i++)p.push([x+((i+0.5)/n-0.5)*w,y+((j+0.5)/n-0.5)*w]);return p};
const count=(points,re,px)=>points.reduce((n,[x,y])=>n+(re.test(part(x,y,px))?1:0),0);
// How far (mm) one can go from a point in one direction before the part no longer matches.
const reach=(x,y,c,s,re,step,px=0.5)=>{let r=0;while(r<60&&re.test(part(x+c*r,y+s*r,px)))r+=step;return r};

// ---- the arteries of the normal cortex ----
// Middle of the lumen (mm). The same vessels are compared in nephrosclerosis below.
const ARCUATE=[[-99.519,734.37],[-99.688,735.596],[-101.175,742.119]],RADIAL=[[-95.622,715.515],[-99.522,716.409],[-108.052,750.168]];
const wall=(id,[x,y])=>{ // the mean lumen, and the outer edge of the muscle, along 24 rays
  use(id);let lum=0,mus=0,layers=new Set();
  for(let k=0;k<24;k++){
    const c=Math.cos(k*Math.PI/12),s=Math.sin(k*Math.PI/12);let r=0,l=0,m=0;
    for(;r<0.26;r+=0.0007){const q=part(x+c*r,y+s*r,0.4);if(!/artery|Red blood cell|eukocyte|hyalinosis/i.test(q))break;layers.add(q.split(' · ')[1]);if(/lumen/.test(q))l=r;if(/media/.test(q))m=r}
    lum+=l/24;mus+=m/24}
  return {lum,mus,layers}
};
for(const list of [ARCUATE,RADIAL])for(const p of list){
  const n=wall('',p),h=wall('nephrosclerosis',p);
  for(const l of ['lumen','intima','inner elastic lamina','media','adventitia'])assert(n.layers.has(l),'the artery at '+p+' has no '+l);
  // Hypertension narrows the lumen from inside. The muscle stays where it was.
  assert(n.lum/n.mus>0.5&&h.lum<0.8*n.lum&&Math.abs(h.mus-n.mus)<0.06*n.mus,'the artery at '+p+': '+[n.lum,n.mus,h.lum,h.mus].map(v=>(1000*v).toFixed(0)));
  assert(h.layers.has('thickened intima'))}

// ---- nephrosclerosis ----
{ // A scar: a pale wedge under a dip of the capsule. x: the capsule, found from the fat inwards
  const surface=(id,y)=>{use(id);let x=-112;while(!/capsule/.test(part(x,y,1)))x+=0.01;return x};
  const dip=[754.03,757.72].map(y=>surface('nephrosclerosis',y)-surface('',y));
  assert(dip.every(d=>d>0.09&&d<0.5),'the capsule dips by '+dip+' mm');
  const tubule=/tubule|duct/i,small=/^(?:Atrophic|Thyroidized) tubule/,SOLID=/^(?:Globally sclerosed glomerulus|Collagen within Bowman's capsule)$/;
  const scar=area(-108.3,757.7,1.1,90),spared=area(-104.6,757.7,1.1,90);
  use('nephrosclerosis');
  const t=[scar,spared].map(a=>count(a,tubule,1)),s=[scar,spared].map(a=>count(a,small,1)),g=[scar,spared].map(a=>count(a,SOLID,1));
  assert(s[0]>0.6*t[0]&&s[1]<0.2*t[1],'small tubules in the scar '+s+' of '+t);
  assert(g[0]>150&&g[0]>4*g[1],'solid glomeruli '+g);
  use('');assert.equal(count(scar,small,1)+count(scar,SOLID,1),0);assert(count(scar,tubule,1)>1.7*t[0],'the tubules have not shrunk')
}
{ // Every solid glomerulus of a scar is whole: from its middle it reaches its capsule in all directions.
  use('nephrosclerosis');const mid=[];
  for(const [x,y] of area(-108.2,757.7,1.7,110))if(part(x,y,1)==='Globally sclerosed glomerulus'){const m=mid.find(m=>Math.hypot(m[0]/m[2]-x,m[1]/m[2]-y)<0.075);if(m){m[0]+=x;m[1]+=y;m[2]++}else mid.push([x,y,1])}
  let whole=0;for(const [a,b,n] of mid)if(n>5){let caps=0;for(let k=0;k<24;k++){let r=0,q='';while(r<0.13&&/sclerosed|Collagen within|Hyalinosis/.test(q=part(a/n+Math.cos(k*Math.PI/12)*r,b/n+Math.sin(k*Math.PI/12)*r,0.5)))r+=0.001;if(q==="Thickened Bowman's capsule")caps++}
    assert(caps>=23,'a cut glomerulus at '+[a/n,b/n].map(v=>v.toFixed(3))+': '+caps);whole++}
  assert(whole>=6,'only '+whole+' solid glomeruli')
}
{ // Hyaline narrows the afferent arteriole and spares the efferent one. In diabetes both are affected.
  const near=(id,x,y)=>{use(id);return count(area(x,y,0.026,26),/^Hyalinosis of the arteriole$/,0.25)},aff=[-100.2808,752.1843],eff=[-100.261,752.1483];
  const n=[near('nephrosclerosis',...aff),near('nephrosclerosis',...eff),near('diabetic-nephropathy',...aff),near('diabetic-nephropathy',...eff),near('',...aff)];
  assert(n[0]>60&&n[1]===0&&n[2]>60&&n[3]>60&&n[4]===0,'hyaline in the afferent and efferent arteriole: '+n);
  // PAS shows it, silver does not.
  use('nephrosclerosis');const p=area(...aff,0.05,25).filter(([x,y])=>part(x,y,0.25)==='Hyalinosis of the arteriole');
  use('nephrosclerosis','pas');assert(p.every(([x,y])=>{const c=at(x,y,0.25).rgb;return c[0]-c[1]>70}),'hyaline is not magenta')
}
{ // The guided glomerulus is spared, and larger than in Normal.
  const size=id=>{use(id);const r=[];for(let k=0;k<72;k++){const c=Math.cos(k*Math.PI/36),s=Math.sin(k*Math.PI/36);let d=0.13;while(d>0&&part(-100.377+c*d,752.146+s*d,0.5)!=="Bowman's capsule")d-=0.0005;r.push(d)}return r.sort((a,b)=>a-b)[40]},n=size(''),h=size('nephrosclerosis');
  assert(h>1.03*n&&h<1.15*n,'spared glomerulus '+h+' against '+n)
}

// ---- malignant hypertension ----
{ // The arteries keep their size, but the swollen intima leaves less room than in nephrosclerosis, and in the smaller ones hardly any.
  for(const list of [ARCUATE,RADIAL])for(const p of list){
    const h=wall('nephrosclerosis',p),m=wall('malignant-hypertension',p);
    assert(m.lum<(list===RADIAL?0.70:0.85)*h.lum&&Math.abs(m.mus-h.mus)<0.06*h.mus,'the artery at '+p+' in malignant hypertension: '+[h.lum,h.mus,m.lum,m.mus].map(v=>(1000*v).toFixed(1)));
    assert(m.layers.has(list===RADIAL?'onion-skin intima':'mucoid intima')||m.layers.has('fibrinoid necrosis'))}
  // Silver draws a black line around every layer of the onion. In nephrosclerosis there are few.
  const lines=id=>{
    use(id,'silver');const n=[];
    for(let k=0;k<48;k++){const c=Math.cos(k*Math.PI/24),s=Math.sin(k*Math.PI/24);let on=false,m=0;
      for(let r=0;r<0.05;r+=0.0001){const q=at(-101.785+c*r,752.402+s*r,0.1);if(/elastic lamina|media/.test(q.part))break;const d=/intima/.test(q.part)&&q.rgb[1]<95;if(d&&!on)m++;on=d}
      n.push(m)}
    return n.sort((a,b)=>a-b)[24]};
  const n=['malignant-hypertension','nephrosclerosis',''].map(lines);assert(n[0]>=6&&n[1]<=4&&n[2]<=1,'layers of the intima '+n)
}
{ // Fibrin in the wall of the afferent arteriole and in some loops, and none in the efferent arteriole
  const near=(id,x,y)=>{use(id);return count(area(x,y,0.022,24),/^Fibrinoid necrosis$/,0.25)},aff=[-100.2731,752.1833],eff=[-100.261,752.1483];
  const n=[near('malignant-hypertension',...aff),near('malignant-hypertension',...eff),near('nephrosclerosis',...aff),near('',...aff)];
  assert(n[0]>400&&!n[1]&&!n[2]&&!n[3],'fibrin in the arterioles '+n);
  const clot=['malignant-hypertension','nephrosclerosis',''].map(id=>{use(id);return count(area(-100.377,752.146,0.2,100),/^Fibrin thrombus$/,0.5)});
  assert(clot[0]>150&&clot[0]<1500&&!clot[1]&&!clot[2],'thrombi in the tuft '+clot)
}
{ // Small hemorrhages lie scattered in a cortex of normal height.
  const re=/^Red cell cast$/,spot=area(-106.62,757.86,0.3,60),wide=area(-106.9,757.7,4,110);
  use('malignant-hypertension');const a=count(spot,re,1)/spot.length,b=count(wide,re,1)/wide.length;assert(a>0.2&&b>0.004&&b<0.07&&a>6*b,'red cell casts '+[a,b]);
  use('');assert.equal(count(spot,re,1)+count(wide,re,1),0);
  for(const y of [754.03,757.72]){const f=id=>{use(id);let x=-112;while(!/capsule/.test(part(x,y,1)))x+=0.01;return x};assert.equal(f('malignant-hypertension'),f(''))}
}
{ // Under the electron microscope a pale gap lies between the basement membrane and the endothelium. There are no deposits.
  use('malignant-hypertension','em');const P=area(-100.4295,752.098,0.008,120).map(([x,y])=>at(x,y,0.03)),of=re=>P.filter(q=>re.test(q.part)),mean=l=>l.reduce((s,q)=>s+q.rgb[0]/l.length,0);
  const gap=of(/^Subendothelial widening$/),gbm=of(/basement membrane|^Lamina/);
  assert(gap.length>0.1*P.length&&gbm.length>0.03*P.length&&mean(gap)>mean(gbm)+45&&!of(/deposit/).length,'the gap on EM '+[gap.length,gbm.length,mean(gap),mean(gbm)].map(v=>v.toFixed(0)));
  assert(of(/^Endothelium$/).length>100&&of(/foot process/).length>100);
  use('','em');assert(!area(-100.4295,752.098,0.008,60).some(([x,y])=>/widening/.test(part(x,y,0.03))))
}

// ---- hypertensive heart disease ----
{ // The free wall, from the fat straight inwards to the blood (mm). The papillary muscle lies against it farther down.
  const thick=(id,deg)=>{use(id);const c=Math.cos(deg*Math.PI/180),s=Math.sin(deg*Math.PI/180),q=r=>at(46+c*r,478+s*r,2);let r=60;while(q(r).organ!=='Heart')r-=0.02;const b=r;while(!(q(r).organ==='Left ventricle'&&q(r).part==='Blood'))r-=0.02;return b-r};
  for(const deg of [-23,-10]){const n=thick('',deg),h=thick('hypertensive-heart',deg);assert(n>10&&n<17&&h>1.3*n&&h>18&&h<24,'the wall at '+deg+' degrees: '+n.toFixed(1)+' and '+h.toFixed(1)+' mm')}
  // The chamber is smaller, the right ventricle and the outline are not.
  const blood=(id,pts)=>{use(id);return pts.filter(([x,y])=>/ventricle/.test(at(x,y,4).organ)&&/Blood|eukocyte|Monocyte|Platelet|Red/.test(part(x,y,4))).length};
  const lv=[],rv=[];for(let y=458;y<520;y+=1)for(let x=14;x<72;x+=1)lv.push([x,y]);for(let y=458;y<516;y+=1)for(let x=-32;x<4;x+=1)rv.push([x,y]);
  const a=blood('',lv),b=blood('hypertensive-heart',lv);assert(b<0.8*a&&b>0.4*a,'left chamber '+b+' of '+a);assert.equal(blood('hypertensive-heart',rv),blood('',rv),'right chamber');
  for(const [x,y] of [[82.5,480],[-15,520],[-32,470]]){use('');const n=at(x,y);use('hypertensive-heart');assert.deepEqual(at(x,y),n)}
}
{ // Fibers and nuclei, in the same field across the fibers
  const N=560,step=0.0005,measure=id=>{
    use(id);const dark=new Uint8Array(N*N),green=new Float64Array(N*N);let cells=0,len=0;
    for(let j=0;j<N;j++)for(let i=0;i<N;i++){const q=at(73.0+i*step,485.6+j*step,0.5);green[j*N+i]=q.rgb[1];if(/nucleus/.test(q.part))dark[j*N+i]=1}
    // One cell for each cleft that a line meets. A cleft is pale, and ends where the line is back in muscle.
    for(let j=0;j<N;j+=8){let pale=false;for(let i=0;i<N;i++){const g=green[j*N+i];if(!pale&&g>178){pale=true;cells++}else if(pale&&g<128)pale=false}len+=N*step*1000}
    const size=[];for(let s=0;s<N*N;s++)if(dark[s]===1){const Q=[s];dark[s]=2;let n=0,edge=false;while(Q.length){const k=Q.pop(),i=k%N,j=(k-i)/N;n++;if(!i||!j||i===N-1||j===N-1){edge=true;continue}for(const t of [k-1,k+1,k-N,k+N])if(dark[t]===1){dark[t]=2;Q.push(t)}}if(!edge&&n>12)size.push(n*step*step*1e6)}
    size.sort((a,b)=>a-b);return {width:len/cells,nucleus:size[size.length>>1],top:size[Math.floor(0.9*size.length)],n:size.length}},n=measure(''),h=measure('hypertensive-heart');
  assert(n.n>25&&h.n>12&&h.width>1.25*n.width&&h.width<1.9*n.width,'fibers '+JSON.stringify([n,h]));
  assert(h.nucleus>1.5*n.nucleus&&h.top>1.9*n.top,'nuclei '+JSON.stringify([n,h]));
  use('hypertensive-heart');const s=[];for(let j=0;j<8;j++)for(let i=0;i<8;i++)s.push(count(area(70+i*0.7,484+j*0.7,0.3,22),/^Interstitial fibrosis$/,0.6)/484);
  s.sort((a,b)=>a-b);assert(s[16]<0.03&&s[58]>0.05&&s[63]>0.12&&s[63]<0.5,'fibrosis is not patchy: '+[s[8],s[56],s[63]])
}

// ---- the deep brain ----
{
  const DEEP=/^(?:Putamen|Globus pallidus|Thalamus|Caudate nucleus|Internal capsule)$/,CLOT=/^Deep hemorrhage · (?:red cells|platelets)/;
  const box=[];for(let y=62;y<92;y+=0.5)for(let x=-42;x<-18;x+=0.5)box.push([x,y]);
  use('hypertensive-brain');const clot=box.filter(([x,y])=>CLOT.test(part(x,y,2)));
  assert(clot.length*0.25>120&&clot.length*0.25<320,'the clot covers '+clot.length*0.25+' mm2');
  use('');assert(clot.filter(([x,y])=>/Putamen|Globus|Internal/.test(at(x,y,2).organ)).length>0.55*clot.length,'the clot does not start in the putamen');
  // The mass pushes the insula sideways and leaves the midline, the ventricles and the surface in place.
  const still=[[-1,75],[-9,63],[-5,80],[-60,70],[-46,73.7],[-30,97],[3,75],[20,76]];
  for(const [x,y] of still){use('');const n=at(x,y,2);use('hypertensive-brain');assert.deepEqual(at(x,y,2),n,'moved at '+x+' '+y)}
  const claustrum=id=>{use(id);let x=-41.5;while(x<-34&&at(x,76,2).organ!=='Claustrum')x+=0.02;return x};
  const moved=claustrum('')-claustrum('hypertensive-brain');assert(moved>0.3&&moved<2.5,'the claustrum moved by '+moved);
  // A lacune is small and lies in the left putamen.
  use('hypertensive-brain');const hole=[];for(let y=76;y<84;y+=0.1)for(let x=28;x<35;x+=0.1)if(/^Lacune · (?:cavity|strand|foamy|hemosiderin)/.test(part(x,y,2)))hole.push([x,y]);
  const span=Math.hypot(...[0,1].map(k=>Math.max(...hole.map(p=>p[k]))-Math.min(...hole.map(p=>p[k]))));assert(span>3&&span<7,'the lacune is '+span+' mm across');
  use('');assert(hole.every(([x,y])=>DEEP.test(at(x,y,2).organ)))
}
{ // Perforating arterioles: the share of the radius that the lumen takes, in Normal and in hypertension
  const V=[[34.553,73.153],[31.853,75.65],[14.646,65.786],[16.563,72.066],[25.894,75.56]],lum=[[],[]];
  ['','hypertensive-brain'].forEach((id,m)=>{use(id);for(const [x,y] of V){let a=0,b=0;for(let k=0;k<24;k++){const c=Math.cos(k*Math.PI/12),s=Math.sin(k*Math.PI/12);
    // from outside inwards, because hyaline may push the lumen to one side
    let r=0.1;while(r>0&&!/arteriole|arteriolosclerosis/.test(part(x+c*r,y+s*r,0.4)))r-=0.0005;b+=r}
    for(const p of area(x,y,0.16,80))if(/lumen|Red blood cell/.test(part(...p,0.4)))a++;lum[m].push(Math.sqrt(a*4e-6/Math.PI)/(b/24))}});
  const mean=v=>v.reduce((p,q)=>p+q,0)/v.length;assert(mean(lum[0])>0.7&&mean(lum[1])<0.5&&lum[1].every((q,k)=>q<0.75*lum[0][k]),'lumens '+lum.map(v=>v.map(q=>q.toFixed(2))));
  // No neuron touches one.
  for(const id of ['','hypertensive-brain']){use(id);for(const [x,y] of V)for(let k=0;k<72;k++){const c=Math.cos(k*Math.PI/36),s=Math.sin(k*Math.PI/36);let r=0.1;while(r>0&&part(x+c*r,y+s*r,0.4)!=='Perivascular space')r-=0.001;assert(!/^Neuron$/.test(part(x+c*(r+0.0012),y+s*(r+0.0012),0.4)),'a neuron is cut at '+[x,y,k])}}
}

// ---- together ----
{ // The combined condition draws what its members draw, and each member leaves the other organs alone.
  const P=[[-108.3,757.7,'nephrosclerosis'],[-99.519,734.31,'nephrosclerosis'],[64.5,472,'hypertensive-heart'],[75.7068,499.8842,'hypertensive-heart'],[-30,76,'hypertensive-brain'],[34.553,73.178,'hypertensive-brain'],[-34.703,446.56,'athero']];
  for(const [x,y,id] of P){
    use('');const n=at(x,y,0.5);use(id);const own=at(x,y,0.5);assert.notDeepEqual(own,n,id+' changes nothing at '+[x,y]);
    use('hypertension');assert.deepEqual(at(x,y,0.5),own,'hypertension at '+[x,y]);
    for(const other of new Set(P.map(p=>p[2])))if(other!==id){use(other);assert.deepEqual(at(x,y,0.5),n,other+' at '+[x,y])}}
}
{ // The slide looks the same whichever way it is approached.
  const F=[['nephrosclerosis','pas',-108.45,751.1,700],['nephrosclerosis','',-107.9,757.6,420],['malignant-hypertension','',-101.785,752.402,200],['malignant-hypertension','silver',-99.519,734.37,420],['malignant-hypertension','',-108.08,755.88,500],['malignant-hypertension','em',-100.4297,752.0986,45],['hypertensive-heart','',73.2,485.97,500],['hypertensive-brain','',-21.6,77.7,700],['hypertensive-brain','',30.2,78.6,700],['','',34,73,1500],['','silver',-99.5,734.4,900]],
    A=engine(),B=engine(),r=rng(11);
  for(const [id,stain,x,y,w] of F){
    for(const e of [A,B]){e.setPlane(0);e.setPathology(id);e.setStain(stain)}
    const px=w/200,p=[];for(let k=0;k<900;k++)p.push([x*1000+(r()-0.5)*w,y*1000+(r()-0.5)*w]);
    const a=p.map(q=>A.identify(...q,px));
    for(let k=p.length-1;k>=0;k--){if(k%3===0)B.identify(p[k][0]+2600,p[k][1]-1900,px*(k%2?4:0.3));const b=B.identify(...p[k],px);
      assert(b.part===a[k].part&&b.rgb.every((v,i)=>Math.abs(v-a[k].rgb[i])<0.01),(id||'normal')+' depends on the way there at '+p[k])}}
}
console.log('Six renal arteries in Normal and in hypertension, scars with whole solid glomeruli, hyaline on one side of the vascular pole, onion skin, fibrin and small hemorrhages in malignant hypertension, a thick left ventricle with wide fibers, a hemorrhage and a lacune in the putamen, and narrowed perforating arterioles passed.');
