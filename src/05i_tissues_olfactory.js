// ===== olfactory mucosa: a stretch of the roof of the nasal cavity on the sagittal slide, and the plate of bone above it =====
// The area is part of the tract's own wall, so everything in it is placed in the wall's coordinates: t, um along the surface, and gm, um below it.
// The epithelium is taller than the respiratory epithelium either side and has no goblet cells: a clear zone at the top (the apices of the supporting
// cells, with their yellow-brown pigment), a row of oval supporting-cell nuclei, several rows of round nuclei of the receptor neurons, and small basal
// cells. Below it the lamina propria runs down to the periosteum with no submucosa between: it holds the olfactory (Bowman) glands, each with a duct
// that crosses the epithelium, bundles of unmyelinated olfactory axons, and thin-walled veins. Here and there a larger bundle rises into a canal of
// the bone. Glands, bundles and veins are each drawn whole or not at all, from where their own centres lie.
const OLH=74,OLTM=540,OLGP=190,OLFP=1250;   // height of the epithelium; thickness of the mucosa, down to the bone; spacing along the surface of the glands, and of the bundles that enter the bone
const OLGE=0.6,OLGH=0.3,OLNE=0.31,OLNH=0.065,OLSM=0.3,OLRM=0.385,OLBM=0.15;   // an olfactory gland, and a nerve bundle, before their parts can be told apart; the nuclei of the supporting cells, the receptor neurons and the basal cells, as the mean of each row
let olT0=0,olT1=0,olG=null;                 // where the area begins and ends along the tract's outline (um), and the tract itself: set when the world is built
let olGt=0,olGa=0,olGz=0,olGd=0,olNt=0,olNw=0,olNs=0,olCI=1e9,olCJ=1e9,olCA=0;   // (olCA: what the lattice cell last looked at holds: a bundle of that half-length, a vein of that radius if negative, or nothing)
function olU(X,Y){return (X+54)*0.943-(Y-129.41)*0.3335}   // mm along the roof from the middle of the area (the roof is nearly straight there)
function olGland(j,t0,t1){ // the j-th gland along the surface: is it there; where its centre lies (olGt), its half-width (olGa), its top (olGz) and its depth (olGd)
  olGt=(j+0.5+0.38*(h2(j,0,730)-0.5))*OLGP;
  const e=mn(olGt-t0,t1-olGt);if(e<300||h2(j,1,730)>0.82)return false;
  const k=sstep(300,900,e);   // (the glands are smaller towards the edge of the area)
  olGz=OLH+18+30*h2(j,4,730);olGa=(30+28*h2(j,2,730))*mix(0.7,1,k);olGd=mn((80+115*h2(j,3,730))*mix(0.6,1,k),300-olGz);return true}   // (none reaches as deep as the bundles that enter the bone begin)
function olTrunk(i){ // the i-th bundle that enters the bone: where it meets the bone (olNt), its half-width (olNw) and its slope (olNs)
  olNt=(i+0.5+0.36*(h2(i,0,731)-0.5))*OLFP;
  if(mn(olNt-olT0,olT1-olNt)<450||h2(i,4,731)>0.8)return false;
  olNw=50+28*h2(i,1,731);olNs=0.5*(h2(i,2,731)-0.5);return true}
function olNerve(u,v,px,ed,sd){ // a bundle of olfactory axons: u um along its fibres, v across them, ed um in from its edge
  if(ed<1.7){gLab='Perineurium';oE+=0.72;oH+=0.1;return}
  gLab='Olfactory nerve bundle';
  if(px>=5){oE+=OLNE;oH+=OLNH;return}
  // The axons are far thinner than the microscope can separate: a fine streaking only, with the long nuclei of the ensheathing cells among them.
  const w=det(px,1,5),vv=v+3*sin(u/17+2*vnoise(u/60,v/25,734)),r=floor(vv/6.5),uu=u/30+7*h2(r,sd,736),c=floor(uu);
  let H=0.02;if(h2(c,r+sd*13,737)<0.42)H+=nucl((uu-c-0.5)*30,vv-(r+0.5)*6.5,4.6,1.25,1,0,px,1.7,0.35);
  oE+=OLNE+0.16*(vnoise(u/16,vv/1.25,735)-0.5)*det(px,0.6,2.4);oH+=mix(OLNH,H,w);
}
function olNerveX(x,y,px,ed){ // the same, cut across
  if(ed<1.7){gLab='Perineurium';oE+=0.72;oH+=0.1;return}
  gLab='Olfactory nerve bundle';
  if(px>=5){oE+=OLNE;oH+=OLNH;return}
  oE+=OLNE+0.07*(vnoise(x/1.5,y/1.5,740)-0.5)*2*det(px,0.5,1.6);const h0=oH;cellsN(x,y,px,13,0.3,1.8,1.7,0.35,741);oH=h0+mix(OLNH,oH-h0+0.02,det(px,1,5));
}
function olAcinus(px){ // an acinus of an olfactory gland (after voroB): serous cells round a small lumen. false between acini
  const inr=cellInr(vI,vJ,30,0.8,732),ov=mx(0,vF-inr),rb=vB-0.6*ov*ov/inr;
  if(rb<1.2)return false;
  gLab='Olfactory (Bowman) gland';
  if(vF<2.2){oE+=0.06;return true}
  oE+=0.62;oH+=0.15+mix(0.16,ringN(atan2(vDy,vDx),vF,rb,4.4,6,2.2,2.2,px,1.8,0.4,vI*5+vJ),det(px,1.5,5));return true}
function olBand(t,gm,px,size,occ,r,dens,ves,seed,g0,g1,M){ // a band of crowded nuclei, as cellsBand draws them, but with its mean from far off given (M): where nuclei
  // are crowded the mean stain overstates how dark they look together
  cellsBand(t,gm,px,size,occ,r,dens,ves,seed,g0,g1,0);
  const w=det(px,r*0.6,r*2.4);if(w<1&&gm>g0&&gm<g1)oH+=(1-w)*(M-occ*PI*r*r/(size*size)*dens*(1-0.5*ves)*0.95)}
function olStroma(t,gm,px,x,y,L0,tm){gLab='Lamina propria';fibro(x,y,px,0.45,151);cellsBand(t,gm,px,16,0.3,2.3,1.9,0.2,152,L0+4,tm,110)}
// A second, smaller patch faces the roof on the superior concha. It has the same glands
// and small nerve bundles, but the trunks crossing the cribriform plate belong to the roof alone.
const OLHALF=3000;
function mucOlf(t,gm,px,x,y,tm,concha){
  if(activeDisease&&!ngIn&&pathOn('naegleria')){ngOlf(t,gm,px,x,y,tm,concha);return}
  if(gm<-6){gLab='Lumen';return}
  const t0=concha?-OLHALF:olT0,t1=concha?OLHALF:olT1;
  const e=mn(t-t0,t1-t),k=sstep(0,600,e),He=mix(46,OLH,k),bm=mix(5,2.2,k),L0=He+bm;   // towards the edge of the area the epithelium comes down to the height of the respiratory epithelium it meets
  const j=floor(t/OLGP),gl=olGland(j,t0,t1),dt=t-olGt;
  if(gm<0){ // the cilia of the receptor cells lie flat on the surface in a layer of mucus, with the knobs they spring from at its base
    gLab='Olfactory cilia and mucus';oE+=0.13*sstep(-6,-4,gm)*(px<0.8?0.7+0.45*sin(gm*2.4+1.6*sin(t/4.2)):1);
    if(px<1.6){const c=floor(t/6.6),f=t-(c+0.5+0.5*(h2(c,0,738)-0.5))*6.6;
      if(h2(c,1,738)<0.7){const m=aa(1.35-hyp(f,gm+1.1),px);if(m>0){oE+=0.6*m;if(m>0.5)gLab='Olfactory vesicle'}}}
    return}
  if(gl&&px<3.5&&gm<olGz+8){ // the gland's duct: up through the lamina propria and the epithelium to the surface
    const ep=gm<He,dd=dt+1.7*sin(gm/12+6*h2(j,5,730)),a=abs(dd),lu=ep?0.8:1.3;   // (narrow and a little sinuous; narrower still within the epithelium)
    if(a<lu+3){gLab='Duct of olfactory gland';
      if(a<lu){oE+=0.16;return}
      const o=dd>0?0.5:0,c=floor(gm/8.5+o);oE+=0.58;oH+=0.06+nucl(a-lu-1.5,gm-(c+0.5-o)*8.5,1.05,3,1,0,px,1.7,0.3);return}}
  if(gm<L0){
    if(gm>=He){gLab='Basement membrane';oE+=0.66;return}
    const v=gm/He;gLab=px>8?'Olfactory epithelium':v<0.4?'Olfactory epithelium · supporting cells':v<0.86?'Olfactory epithelium · receptor neurons':'Olfactory epithelium · basal cells';
    if(gm<1.4){oE+=0.85;return}
    oE+=0.52;oH+=0.05;
    if(v<0.4){ // supporting cells: clear apices with pigment, and one row of oval nuclei
      oY+=0.09*sstep(0.34,0.06,v)*mix(1,0.4+1.3*sstep(0.45,0.75,vnoise(t/2.2,gm/2.2,739)),det(px,1,4));
      if(px<1.6){const c=floor(t/6.6),f=t-(c+0.5+0.5*(h2(c,0,738)-0.5))*6.6;if(h2(c,1,738)<0.7)oE+=0.13*line(abs(f),0.45,px)}   // (the dendrite of a receptor neuron, on its way up to its vesicle)
      const c=floor(t/7.4),f=t-(c+0.5+0.3*(h2(c,0,742)-0.5))*7.4,zc=He*(0.285+0.08*(h2(c,1,742)-0.5));
      oH+=mix(v>0.2?OLSM:0,nucl(f,gm-zc,2.3,4.6,1,0,px,1.55,0.5),det(px,1.5,6));return}
    olBand(t,gm,px,6.6,0.9,2.7,1.9,0.3,743,0.4*He,0.85*He,OLRM);       // receptor neurons
    olBand(t,gm,px,6.4,0.8,1.8,2.2,0.1,745,0.865*He,He-0.2,OLBM);       // basal cells
    return}
  // ----- lamina propria -----
  if(e<180){olStroma(t,gm,px,x,y,L0,tm);return}
  if(gl&&abs(dt)<olGa+18&&gm>olGz-18&&gm<olGz+olGd+18){const hd=olGd/2,cz=olGz+hd;
    if(px>=12){const m=aa((1-hyp(dt/olGa,(gm-cz)/hd))*mn(olGa,hd)+6,px);   // (from far off: the lobule as one blot, a little inside the outline of its outermost acini)
      if(m>0){const e0=oE,h0=oH;olStroma(t,gm,px,x,y,L0,tm);oE=e0+mix(oE-e0,OLGE,m);oH=h0+mix(oH-h0,OLGH,m);if(m>0.5)gLab='Olfactory (Bowman) gland';return}}
    else{voroB(t,gm,30,0.8,732);
      if(hyp((t-vDx-olGt)/olGa,(gm-vDy-cz)/hd)<1&&olAcinus(px))return}}
  const i=floor(t/OLFP),tr=!concha&&olTrunk(i),z0=tm-215;
  if(tr&&gm>z0-20){const w=olNw*Math.pow(sstep(z0-20,tm-70,gm),0.6),v=t-olNt-olNs*(gm-tm),d=(w-abs(v))/sqrt(1+olNs*olNs);   // it gathers to a point below and widens to the canal's width at the bone
    if(d>0){olNerve(gm,v,px,d,i*7+3);return}}
  // Elsewhere, on a lattice: a bundle cut slantwise, or a vein, or nothing. Each must clear the glands, the bundles that enter the bone, and both faces of the layer.
  voro(t,gm,118,0.75,733);
  if(vI!==olCI||vJ!==olCJ){olCI=vI;olCJ=vJ;olCA=0;   // (judged once for each cell of the lattice, and kept while the samples stay in it)
    const hh=h2(vI,vJ,746);
    if(hh<0.8){const hc=hi(vI,vJ,733),ct=(vI+0.5+((hc&65535)/65536-0.5)*0.75)*118,cg=(vJ+0.5+((hc>>>16)/65536-0.5)*0.75)*118,nv=hh<0.52,   // (the cell's own centre, the same whichever sample asks)
      A=mn(cellInr(vI,vJ,118,0.75,733)-5,nv?28+34*h2(vI,vJ,747):10+16*h2(vI,vJ,747));
      let ok=A>(nv?20:8)&&mn(ct-t0,t1-ct)>260+A&&cg+A<tm-12&&cg-A>OLH+18;
      if(ok){const jc=floor(ct/OLGP);for(let q=jc-1;q<=jc+1&&ok;q++)if(olGland(q,t0,t1)&&abs(ct-olGt)<olGa+A+8&&cg-A<olGz+olGd+8)ok=false}
      if(!concha&&ok&&cg+A>z0-45&&olTrunk(floor(ct/OLFP))&&abs(ct-olNt)<olNw+A+75)ok=false;
      if(ok)olCA=nv?A:-A}}
  if(olCA<0){const A=-olCA;if(vF<A){gLab='Venule';vesselRing(x,y,px,vDx,vDy,vF,A,A*0.14+2,vI*5+vJ);return}}
  else if(olCA>0){const A=olCA,ph=1.2*(h2(vI,vJ,748)-0.5),c=cos(ph),s=sin(ph),B=A*(0.5+0.4*h2(vI,vJ,749)),u=vDx*c+vDy*s,w=vDy*c-vDx*s,q=hyp(u/A,w/B);
    if(q<1){olNerve(u,w,px,(1-q)*B,vI*5+vJ);return}}
  olStroma(t,gm,px,x,y,L0,tm);
}
// The plate of bone over the olfactory mucosa (the cribriform plate of the ethmoid). It lies between the mucosa's deep face and the orbit, which on this
// slide is drawn above it, and thins to nothing a few millimetres beyond each end of the olfactory area. The nerve bundles that rise from the mucosa enter
// canals in it; a canal leaves the plane of the section before it reaches the upper face, so each ends blind here, and others are met only as holes
// cut across.
// How far a point lies within the plate (um): the depth cribriform works out, for the bone behind it to give way to.
function ethmoidIn(X,Y,o){
  const au=abs(olU(X,Y));if(au>12.2)return -3000;
  const g=sdf(olG.sh,X,Y)*1000,g0=au<9?mix(750,OLTM,sstep(9,7.4,au)):750+200*sstep(-43,-39,X);
  return mn(g-g0,mn(g0+1500*sstep(12.2,8.2,au)-g,mn(sdf(o.orb,X,Y),sdf(o.rec,X,Y))*1000))
}
function cribriform(x,y,px,d,o){
  if(activeDisease&&!ngIn&&pathOn('naegleria'))return ngCrib(x,y,px,d,o);
  const X=x/1000,Y=y/1000,au=abs(olU(X,Y));if(au>12.2)return false;
  const g=sdf(olG.sh,X,Y)*1000,g0=au<9?mix(750,OLTM,sstep(9,7.4,au)):750+200*sstep(-43,-39,X),q=g-g0;if(q<=0)return false;   // (the mucosa's deep face: as the tract's own regions have it)
  const up=mn(g0+1500*sstep(12.2,8.2,au)-g,mn(sdf(o.orb,X,Y),sdf(o.rec,X,Y))*1000),dep=mn(q,up);   // um to the upper face, which is the orbit's floor or the plate's own limit
  if(dep<=0)return false;
  gOrg='Ethmoid bone';
  // From far off the canals, by then narrower than a pixel or two, are left out, and the stretch of the plate that holds them takes their share of pale
  // tissue instead (f: how much of them is still drawn).
  const f=det(px,50,110),e0=oE,h0=oH;let hit=0;
  if(au<8.6&&q<900){const t=sAlong(olG,x,y),i=floor(t/OLFP);
    if(f>0){
      if(olTrunk(i)){const L=(0.3+0.45*h2(i,3,731))*850,W=olNw+13,qc=mx(-40,mn(L,q)),v=t-olNt-olNs*qc,dc=W-(q>L?hyp(v,q-L):abs(v)/sqrt(1+olNs*olNs));
        if(dc>0&&up>90){hit=1;
          if(dc<5){gLab='Periosteum';fibro(x,y,px,0.75,29)}
          else if(dc<13){gLab='Loose connective tissue';oE+=0.24;oH+=0.03}
          else{olNerve(q+OLTM,t-olNt-olNs*q,px,dc-13,i*7+3);if(gLab!=='Perineurium')gLab='Olfactory nerve bundle (in a canal of the bone)'}}}
      if(!hit){const m=floor(t/OLFP+0.5),tc=(m+0.08*(h2(m,0,750)-0.5))*OLFP;
        if(h2(m,1,750)<0.75&&mn(tc-olT0,olT1-tc)>500){const qh=470+170*h2(m,2,750),ra=62+23*h2(m,3,750),rb=46+16*h2(m,4,750),dc=(1-hyp((t-tc)/ra,(q-qh)/rb))*rb;
          if(dc>0&&up+q-qh>rb+90){hit=1;
            if(dc<5){gLab='Periosteum';fibro(x,y,px,0.75,29)}
            else if(dc<12){gLab='Loose connective tissue';oE+=0.24;oH+=0.03}
            else{olNerveX(x,y,px,dc-12);if(gLab!=='Perineurium')gLab='Olfactory nerve bundle (in a canal of the bone)'}}}}
      if(hit&&f>=1)return}
    const ce=oE-e0,ch=oH-h0,lab=gLab;oE=e0;oH=h0;
    bone(x,y,px,dep/1000,9,0);if(gLab==='Cortical bone')gLab='Cribriform plate';
    if(hit){oE=e0+mix(oE-e0,ce,f);oH=h0+mix(oH-h0,ch,f);if(f>0.5)gLab=lab}
    else if(f<1&&au<7&&q<720){const k=0.08*(1-f);oE=e0+mix(oE-e0,OLNE,k);oH=h0+mix(oH-h0,OLNH,k)}
    return}
  bone(x,y,px,dep/1000,9,0);if(gLab==='Cortical bone')gLab='Cribriform plate';
}
