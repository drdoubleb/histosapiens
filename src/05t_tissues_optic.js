// Through the optic nerve head, in the same meridional section as the eye.
// s runs backwards along the nerve in µm, from zero at the back of the globe.
// n runs across it. The bundles spread out as they acquire myelin.
function opticRadius(s){return 895+520*sstep(-1000,880,s)-325*sstep(40800,46000,s)}

// The inner nerve fibre layer thickens as ganglion cell axons collect at
// the disc. The rest of the retina ends layer by layer, the pigment
// epithelium and choroid at the lip of the scleral canal.
function opticEdge(r){return 24+226*sstep(1420,895,r)}
function opticCup(r){return 1250+130*sstep(1420,860,r)-365*sstep(735,155,r)}
function opticHead(x,y,px,um,o){
  const s=x-(o.cx+o.R)*1000,n=o.cy*1000-y,r=abs(n),R=opticRadius(s);
  if(retinalVessels(s,n,px,0))return true;
  if(r>=1420)return false;
  const edge=opticEdge(r);
  if(r>=R&&um<1250-edge)return false;
  if(um>opticCup(r)){gLab='Vitreous body';oE+=0.03+0.02*vnoise(x/900,y/900,566);return true}
  gOrg='Eye · optic disc';
  opticBundle(s,n,px,R);return true;
}

// Positions of the septa in the expanded nerve, carried forward into
// the lamina to line up its pores with the bundles of axons.
function opticSept(s,n,R){
  const a=n*1415/R+66*(vnoise(s/490,n/335,1466)-0.5),k=Math.round(a/158);
  return a-158*k-46*(h2(k,0,1467)-0.5);
}
// A slight bow in each collagen beam and round ends at the pores.
function opticBeam(v,t,dn,n,px,pad){
  const p=t+28*(vnoise(n/84,t/120,1468)-0.5),j=Math.round(p/52);
  if(abs(j)>3)return 0;
  const k=Math.round(v*1415/158),edge=abs(dn+14*(h2(k,j,1469)-0.5))-14-24*h2(k,j,1470);
  return line(hyp(p-j*52,mx(0,edge)),6+7*h2(k,j,1471)+pad,px);
}
// Put the flattened nucleus in the middle of its beam, clear of the pores.
function opticCollagen(v,t,dn,n,px){
  const p=t+28*(vnoise(n/84,t/120,1468)-0.5),j=Math.round(p/52),k=Math.round(v*1415/158);
  oE+=0.93+0.26*det(px,2,9)*(vnoise(n/27,p/2.9,1473)-0.5);
  let h=0;
  if(px<5&&h2(k,j,1474)<0.42&&abs(v)<0.97){
    const f=dn+14*(h2(k,j,1469)-0.5),g=p-j*52+4*(h2(k,j,1475)-0.5);
    h=nucl(f,g,8.3,1.35,1,0,px,1.95,0.13)}
  oH+=mix(0.018,h,det(px,1.5,5));
}
// Test the centre so a glial nucleus is included or excluded as a whole.
function opticRoom(s,n){
  if(retinalVessels(s,n,0,6))return false;
  const R=opticRadius(s),r=abs(n);
  if(s< -900){
    const u=12000-hyp(12000+s,n);
    return u<opticCup(r)-6&&(r<R-6||r<1414&&u>1250-opticEdge(r)+7)}
  if(r>R-5)return false;
  const t=s+490+125*(n/R)*(n/R);
  if(t< -202)return true;
  const dn=opticSept(s,n,R);
  if(t>160&&abs(dn)<15)return false;
  return abs(t)>202||!opticBeam(n/R,t,dn,n,1,6);
}
// A faint fibrillar background with glial nuclei. Axons bend in from
// the retina. Pale perinuclear halos appear behind the lamina.
function opticFibres(s,n,px,m){
  let E=0.425+0.07*m,H=0.026-0.004*m;
  if(px<12){
    const w=det(px,2,6),bend=sstep(-765,-1170,s)*sstep(300,900,abs(n));
    let grain=vnoise(s/38,n/4,1461);
    if(bend)grain=mix(grain,vnoise(n/38,(s+n*n/22500)/4,1472),bend);
    E+=det(px,2,12)*0.18*(grain-0.5)+det(px,0.5,5)*(0.025+0.034*m);
    if(w){
      voro(s,n,17,0.64,1462);
      if(vF<6&&h2(vI,vJ,1463)<0.45&&opticRoom(s-vDx,n-vDy)){
        const rr=2.45*(1+0.25*(h2(vI,vJ,1464)-0.5));
        E*=1-0.58*sstep(5,3,vF)*w*m;
        H=mix(H,nucl(vDx,vDy,rr,rr*0.94,1,0,px,1.97,0.24),w)}
      else H*=1-w}}
  oE+=E;oH+=H;
}
function opticBundle(s,n,px,R){
  const v=n/R,t=s+490+125*v*v; // bow of the lamina, convex towards the orbit
  const m=sstep(184,360,t);
  gLab=m<0.5?'Unmyelinated axons':'Myelinated axons';
  if(t< -235||s>42500){opticFibres(s,n,px,m);return}
  // Interrupted collagen beams anchored to the edge of the canal.
  const dn=opticSept(s,n,R);
  let plate=0;
  if(t<230){
    plate=mix(0.15*sstep(222,155,abs(t)),opticBeam(v,t,dn,n,px,0),det(px,12,48))}
  // Pial septa separate the bundles behind the lamina.
  const sept=sstep(160,395,t)*sstep(42500,39500,s)*mix(18/158,line(abs(dn),9,px),det(px,24,80));
  const wt=mx(plate,sept);
  if(wt>0.5||px>20&&abs(t)<180)gLab=plate>sept?'Lamina cribrosa':'Pial septum';
  if(wt>0){const E=oE,H=oH;
    if(plate>sept)opticCollagen(v,t,dn,n,px);
    else{cgOn=1;cgA=0;cgB=dn<0?1:-1;cgR=5-abs(dn);fibroL(s,dn,px,0.84);cgOn=0}
    const fE=oE,fH=oH;oE=E;oH=H;
    if(wt<1)opticFibres(s,n,px,m);
    oE=mix(oE,fE,wt);oH=mix(oH,fH,wt);return}
  opticFibres(s,n,px,m);
}

// The outer face of the dural sheath, um from the middle of the nerve. In the optic canal this is the wall of the bone.
function opticSheath(s){return 60+(350-220*sstep(20000,29000,s))*sstep(-145,390,s)+opticRadius(s)+352+505*sstep(550,-220,s)}
// The inner face of the arachnoid, um outside the nerve. Behind the globe the space tapers to nothing where the sheath joins the sclera.
function opticSac(s){return 26+(360-220*sstep(20000,29000,s))*sstep(-30,480,s)}
// The mouth of the sheath, where its dura and arachnoid turn round into those of the skull, above and below the nerve. The edge of the dura is rounded
// about a point (x, y): p and q are the distances from there square to the skull and to the sheath, with the unit normals (ax, ay) and (bx, by) towards
// the fluid and c the cosine between them. S is the distance along the skull's arachnoid at that point, t the place along the nerve, and k the sense.
const OMR=60;
function opticMouth(o){
  const face=(P,i)=>{if(!i)return 250-1000*sdf(o.skull,P[0],P[1]);curveAt(o.cv,P[0],P[1]);const s=cvS*1000-5000;return opticSac(s)+24+opticRadius(s)-abs(cvN)*1000},
    slope=(P,i)=>{const f=face(P,i),e=0.2;return [(face([P[0]+e,P[1]],i)-f)/e,(face([P[0],P[1]+e],i)-f)/e]};
  return [-1,1].map(side=>{
    let P;for(let s=30;s<46&&!(P&&face(P,0)>-OMR);s+=0.1){const u=s*1000;P=curvePt(o.cv,s+5,side*(opticSac(u)+24+OMR+opticRadius(u))/1000)}
    for(let i=0;i<8;i++){const f=face(P,0)+OMR,g=face(P,1)+OMR,a=slope(P,0),b=slope(P,1),w=a[0]*b[1]-a[1]*b[0];P=[P[0]-(f*b[1]-g*a[1])/w,P[1]-(g*a[0]-f*b[0])/w]}
    const n=[0,1].map(i=>{const a=slope(P,i),l=hyp(a[0],a[1]);return [a[0]/l,a[1]/l]}),[a,b]=n,c=a[0]*b[0]+a[1]*b[1];
    // (along the skull away from the nerve, the way the sheath's own normal does not point)
    const S=1000*sarc(o.skull,P[0],P[1]),far=1000*sarc(o.skull,P[0]-0.3*(b[0]-c*a[0]),P[1]-0.3*(b[1]-c*a[1]));
    curveAt(o.cv,P[0],P[1]);
    return {x:P[0]*1000,y:P[1]*1000,ax:a[0],ay:a[1],bx:b[0],by:b[1],c,S,k:far>S?1:-1,t:cvS*1000-5000,w:abs(atan2(a[0]*b[1]-a[1]*b[0],c))}});
}
function opticNerve(x,y,px,d,o){
  if(!curveAt(o.cv,x/1000,y/1000))return false;
  const s=cvS*1000-5000,n=cvN*1000,R=opticRadius(s),g=abs(n)-R;
  if(retinalVessels(s,n,px,0))return;
  if(s>46800)return false; // the end of the nerve is contained in the chiasm
  if(g<0){
    if(s<44000)opticBundle(s,n,px,R);
    // Lose the septa and merge with the white matter of the chiasm.
    if(s>42500){
      const w=sstep(42500,44000,s),E=oE,H=oH;oE=0;oH=0;
      whiteM(x,y,px);oE=mix(E,oE,w);oH=mix(H,oH,w);gLab='Myelinated axons'}
    return}
  if(g<36){gLab='Pia mater';fibroL(s,g,px,0.67);return}
  // At the cranial end the dural sleeve merges into the dura of the skull.
  const sac=opticSac(s),M=o.M[n<0?0:1];let z=sac+24-g,S=M.S-M.k*((OMR+10)*M.w+M.t-s),nx=0,ny=1,turn=0;
  if(x> -36000){
    const u=x-M.x,v=y-M.y,p=u*M.ax+v*M.ay,q=u*M.bx+v*M.by,r=hyp(u,v);
    if(p>M.c*q&&q>M.c*p&&r<600){   // round the edge of the dura
      const a=abs(atan2(u*M.ay-v*M.ax,p));z=r-OMR;S=M.S-M.k*(OMR+10)*a;turn=1-a/M.w;nx=u/r;ny=v/r}
    else if((q<=M.c*p||r>=600)&&sdf(o.skull,x/1000,y/1000)<0.25)return false}
  // The arachnoid lies on the dura, its strands towards the nerve.
  if(z>0){
    const reach=mix(mn(87,0.6*mx(0,sac-36)),87,turn);
    if(z<30+reach){
      if(px<6&&z>12&&!turn){const k=n<0?5:-5,X=x/1000,Y=y/1000;curveAt(o.cv,X+0.2,Y);nx=(cvN-n/1000)*k;curveAt(o.cv,X,Y+0.2);ny=(cvN-n/1000)*k}
      const f=arachnoidSheet(x,y,px,S,z,0,reach,nx,ny,0.31);gOrg=turn>0.5?'Meninges':o.name;if(f)return}
    csf(x,y,px);return}
  if(abs(n)>opticSheath(s))return false;
  gLab='Dura mater';fibroL(s,g,px,0.85);
}

// The central vessels reach the nerve through its inferior sheath and
// share a passage through the lamina. This section follows one superior
// arterial branch and one inferior venous tributary across the rim. Their
// companions are only briefly in the plane at the disc.
const retinalPaths=[];
function retinalSetup(){
  const path=(p,h)=>{
    const c=mkCurve(crSpline(p,false,h*0.55),0.23,h);
    // Exclude interpolation against the unmeasured edge of the grid,
    // whose positive default offset would otherwise make a second axis.
    for(let i=0;i<c.s.length;i++)if(c.n[i]===Math.fround(c.band))c.s[i]=-1e6;
    return c};
  for(let i=0;i<2;i++){
    const d=i?-1:1,b=i?0:0.74;
    const p=[[11.52+b,-2.55],[11.2+b,-1.65],[10.72+b,-0.91],[10.23+b,-0.50],
      [9.53+b,i?-0.24:-0.06],[8.71+b,d*0.117],[7,d*0.126],[4.5,d*0.104],
      [2,d*0.132],[0.75,d*0.115],[0,d*0.113],[-0.51,d*0.107],[-0.75,d*0.115],
      [-0.858,d*0.149],[-0.929,d*0.24],[-0.986,d*0.34]];
    // Distance from the inner surface, in mm. The nerve fibre layer
    // thins to 24 µm as the disc gives way to the rest of the retina.
    for(let j=4;j<=28;j++){
      const r=j/10,u=12-opticCup(r*1000)/1000+0.013+0.098*sstep(1.39,0.65,r);
      p.push([sqrt(u*u-r*r)-12,d*r])}
    retinalPaths[i]=path(p,0.029);
    retinalPaths[2+i]=path([[-0.86,d*0.035],[-0.86,d*0.15],[-0.86,d*0.245],
      [-0.90,d*0.37],[-0.986,d*0.49],[-1.09,d*0.655],[-1.15,d*0.8]],0.012)}
}

// s and n in the nerve's own coordinates, so that the vessels agree
// across the junction of the nerve and the globe. Positive pad tests the outer wall, negative pad the lumen.
function retinalVessels(s,n,px,pad){
  if(s>12300||s>0&&s<8500&&abs(n)>255||s< -1670||n< -2480||n>2480)return false;
  const X=s/1000,Y=n/1000;
  for(let i=0;i<2;i++){
    if(s<0&&(i?n>0:n<0))continue;
    if(!curveAt(retinalPaths[i],X,Y)||cvS<0||abs(cvN)>0.136)continue;
    let t=cvS*1000,z=cvN*1000;
    const r=i?-n:n,b=s< -710?sstep(200,1420,r):0;
    let L=mix(i?67:53,i?7:6,b),W=mix(i?11:23,i?2.5:3.5,b);
    // The obliquely cut ends taper away within the sheath and retina.
    const k=s< -1000?mx(0,(r-2290)/115):mx(0,(-n-1980)/290);
    if(k>1.1)continue;
    let depth=(L+W)*k,g=hyp(z,depth)-L;
    // A rounded ostium shared by the main lumen and the oblique side branch.
    if(s< -720&&s> -1140&&r>80&&r<690){
      if(curveAt(retinalPaths[i+2],X,Y)&&cvS>=0){
        const l=i?34:28,w=i?6:11;
        const off=mx(0,mx((r-388)/183,(165-r)/70));
        const q=hyp(cvN*1000,(l+w)*off)-l;
        const a=mx(0,1-abs(g-q)/35);
        W=mix(W,w,sstep(-32,32,g-q));
        if(q<g){t=cvS*1000;z=cvN*1000;L=l;depth=(l+w)*off;g=q}
        g-=8.75*a*a}}
    if(g>=(pad<0?pad:W+pad))continue;
    if(pad)return true;
    gOrg=i?'Central retinal vein':'Central retinal artery';
    if(depth&&g<0)L=sqrt(mx(0,L*L-depth*depth));
    retinalWall(t,z,g,L,W,px,i,s,n);
    return true}
  return false;
}
// One lattice of erythrocytes across a fork, so no red cell is cut
// by switching from one branch's coordinates to the other's. Next to
// the endothelium test each cell centre against the union of the lumens.
function retinalRed(s,n,g,px,seed,c){
  voro2(s,n,7.6,0.9,seed);
  let red=0;
  if(vF<5.8&&h2(vI,vJ,seed+1)<c&&(g< -11||retinalVessels(s-vDx,n-vDy,0,-3.7)))
    red=redFree(vDx,vDy,px,3.17,hi(vI,vJ,seed+2));
  if(vF2<5.8&&h2(wI,wJ,seed+1)<c&&(g< -11||retinalVessels(s-wDx,n-wDy,0,-3.7)))
    red=mx(red,redFree(wDx,wDy,px,3.17,hi(wI,wJ,seed+2)));
  return red;
}
// A single endothelial lining. Several layers of smooth muscle in the
// artery and a thin collagenous wall in the wider companion vein.
function retinalWall(t,z,g,L,W,px,vein,s,n){
  const seed=vein?1521:1515,w=det(px,1.1,4.5);
  if(g<0){
    gLab='Blood';
    // Match the light passing through the separate red cells. The
    // narrowest profiles lose the strip next to either endothelial face.
    const c=vein?0.91:0.8,d=det(px,0.7,3.6),mean=0.366*c*mx(0,1-3.8/mx(1,L));
    const red=d?retinalRed(s,n,g,px,seed,c):0;
    oE+=0.105;
    oR+=0.085+mix(mean,-Math.log(1-0.71*red)/0.82,d*d);
    return}
  const a=mn(2.8,W),side=z>0?1:-1;
  if(g<a){
    gLab='Endothelium';oE+=0.47;oH+=0.055;
    const k=Math.round(t/19);
    oH+=mix(0.28,w?nucl(t-19*k+7*(h2(k,side,seed+3)-0.5),g-a/2,3.8,mn(1,a*0.42),1,0,px,1.85,0.15):0,w);
    return}
  if(vein||g>0.76*W){gLab='Adventitia';fibroL(t,g,px,vein?0.52:0.65);return}
  gLab='Tunica media';
  const rows=mx(1,Math.round((0.76*W-a)/5)),h=(0.76*W-a)/rows;
  const j=floor((g-a)/h),q=g-a-(j+0.5)*h,k=Math.round((t+j*5)/9);
  oE+=0.74+0.05*cos(q*TAU/h)*w;
  const hh=w&&h2(k,side*(j+1),seed+4)<0.52?nucl(t+j*5-k*9,q,1.96,mn(1.8,h*0.4),1,0,px,1.75,0.28):0;
  oH+=mix(0.13,hh,w);
}
