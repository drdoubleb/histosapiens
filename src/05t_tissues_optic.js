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

function opticNerve(x,y,px,d,o){
  if(!curveAt(o.cv,x/1000,y/1000))return false;
  const s=cvS*1000-5000,n=cvN*1000,R=opticRadius(s),g=abs(n)-R;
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
  if(x> -36000&&sdf(o.skull,x/1000,y/1000)<0.25)return false;
  // The subarachnoid space narrows in the optic canal. At the other end it
  // closes just before the dural sleeve merges into the sclera.
  const sac=36+(350-220*sstep(20000,29000,s))*sstep(-145,390,s);
  if(g<sac){csf(x,y,px);return}
  if(g<sac+24){gLab='Arachnoid mater';oE+=0.44;oH+=0.13;return}
  if(abs(n)>sac+24+R+352+505*sstep(550,-220,s))return false;
  gLab='Dura mater';fibroL(s,g,px,0.85);
}
