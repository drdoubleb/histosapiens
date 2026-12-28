// ===== transverse sections of the brainstem and spinal cord =====
// Each section is one organ; u is to the right and v downward from its centre (mm), with the dorsal side up. A section is described by a function that
// paints its regions one over another, each with a soft edge, and leaves the share of grey matter at a point (tvT), the kind of grey (tvM), the kind
// of white (tvK) and a name for each. A neuron is classified at its centre, so it is drawn whole or not at all; where grey and white meet they
// interlock in strands at high power and blend at low power.
let tvT=0;
let tvM=0;        // grey: 0 ordinary, 1 motor (large multipolar neurons), 2 small-celled, 3 the substantia nigra, 4 large neurons that are not motor, 5 the locus coeruleus
let tvK=0;        // white: 0 as elsewhere, 1 fibres running across the section, 2 fibres cut across
let tvLg=null;
let tvLw=null;
let mnR=0;
let mnF=0;
let mnDx=0;
let mnDy=0;
function tvP(c,grey,lab,kind){if(c<=0)return;if(c>1)c=1;if(grey){tvT+=(1-tvT)*c;if(c>0.5){tvLg=lab;tvM=kind|0}}else{tvT*=1-c;if(c>0.5){tvLw=lab;tvK=kind|0}}}
function tvE(q,e){return sstep(1+e,1-e,q)}   // cover of a region whose edge lies at q = 1
const WKE=[0,0,0.508];   // white matter cut across, from far off (measured)
function whiteK(x,y,px,k){
  if(!k){whiteM(x,y,px);return}
  const gone=alsOn&&k===2?alsTr:0;
  let E=(k===1?WME:WKE[k])*(1-0.365*gone),H=WMH;   // (fibres cut across come to a paler tone than fibres cut along: each is a pale ring of myelin)
  if(px<12){const d=det(px,2.5,12);
    if(k===1)E=mix(WME,0.56,det(px,1.5,5))*(1+0.3*(vnoise(x/46,y/4.6+1.2*vnoise(x/260,y/260,547),548)-0.5)*d);
    else if(px<5){voroB(x,y,12.5,0.9,549);const h=h2(vI,vJ,550);E=mix(E,gone&&h2(vI,vJ,1940)<gone?0.405+0.16*(vnoise(x/3.3,y/3.3,1939)-0.5):vF<0.9+1.6*h?0.8:vB<0.55||vF>3.6+3.8*h?0.64-0.30*gone:0.36-0.14*gone,det(px,1.2,5))}   // each fibre a pale ring of myelin round the dot of its axon; thick and thin fibres side by side
    else E*=1+0.2*(vnoise(x/9,y/9,551)-0.5)*d;
    voro(x,y,17,0.9,117);
    if(h2(vI,vJ,118)<0.4*natFew*(1+0.35*gone)&&gliaStands(x)){wmIn=sstep(4.6,3,vF)*det(px,1.5,5);E=mix(E,0.22,wmIn);H=mix(H,nucl(vDx,vDy,2.3,2.2,1,0,px,2.1,0.1),det(px,2,6))}else H*=1-det(px,2,6)}
  oE+=E;oH+=H;
  if(gone>0.1)alsTract(x,y,px,gone);
}
function tvCell(x,y){voro(x,y,46,0.9,113);if(h2(vI,vJ,114)<0.62&&vF<16.5){ncX=x-vDx;ncY=y-vDy;return true}return false}   // as nearCell, with room for the tips of the largest neurons
function tvGrey(x,y,px,kind,lab){
  if(kind===3){snBody(x,y,px,1+snC,gPl===2?lab+(snC>0.5?' · pars compacta':' · pars reticulata'):snPart(1+snC));return}
  if(kind===5){snBody(x,y,px,3,lab);return}
  cortexG(x,y,px,kind===2?500:1200);
  if(gLab==='Cerebral cortex')gLab=lab;else if(gLab==='Pyramidal neuron')gLab='Neuron';
  if(lbMode&&stainMode==='asyn'&&gPl===2)lewyThreads(x,y,px,y>40000?0.62*lewyVagus(x,y):lab==='Reticular formation'?0.07:0)
}
// A large multipolar neuron may stand here: 2 inside its body, 1 close beside it, 0 elsewhere. Its measures are left in mnR, mnF, mnDx, mnDy.
function bigCell(x,y){
  voroB(x,y,125,0.8,541);const h=h2(vI,vJ,542);if(h>=0.5)return 0;
  const R=mn((cellInr(vI,vJ,125,0.8,541)-3)/1.45,22+13*h2(vI,vJ,543));if(R<15)return 0;
  // A polygonal body, a little longer one way than the other, drawn out into three to five dendrites: each sets off at its own angle and tapers to its own length.
  const n=3+floor(h*5.99),th=atan2(vDy,vDx);let rho=0.74+0.09*cos(2*th-h*80);
  for(let i=0;i<n;i++){const q=h2(vI*7+i,vJ,561),dt=th-((i+0.5+0.7*(q-0.5))*TAU/n+h*50),d=atan2(sin(dt),cos(dt)),wd=0.2+0.15*q;rho+=(0.16+0.44*h2(vI,vJ*7+i,562))*exp(-d*d/(wd*wd))}
  mnR=R;mnDx=vDx;mnDy=vDy;mnF=vF/mn(rho,1.45);
  return mnF<R+1?2:vF<R*1.45+15?1:0;
}
// Where grey and white are mixed they interlock in strands. tvHard says which of the two a point is at full detail; tvRes gives the share of grey
// to draw at a given magnification. The strands sharpen steadily as the view closes in: each edge is softened by as much as the pattern changes
// across one pixel, so nothing switches on between one zoom level and the next, and at low power only the plain share is left.
function tvN(qx,qy){return sstep(0.22,0.78,0.6*vnoise(qx/100,qy/100,545)+0.4*vnoise(qx/34,qy/34,546))}
function tvHard(qx,qy){const t=tvT;return t<=0.03?0:t>=0.97?1:tvN(qx,qy)<t?1:0}
function tvRes(qx,qy,px){
  const t=tvT;if(t<=0.03)return 0;if(t>=0.97)return 1;
  const dt=detL(px,6,60);if(dt<=0)return t;
  return mix(t,c01(0.5+(t-tvN(qx,qy))/(0.04+0.06*px)),dt);
}
const TVK0=0.66,TVKB=0.7;   // what the neurons of an ordinary nucleus, and of one with large neurons, come to as a share of the full lattice (some are left out; the large ones add their own): measured
function tvBody(x,y,px,o,cls){
  if(px<30&&bigCell(x,y)===2&&(natFew>=1||h2(vI,vJ,1163)<natFew)){const i=vI,j=vJ,R=mnR,dx=mnDx,dy=mnDy;cls(x-dx,y-dy,o);const ill=alsOn&&alsMn&&tvM===1,z=ill?alsShrunk(i,j):1,F=mnF/z;
    if((tvM===1||tvM===4)&&tvHard(x-dx,y-dy)&&!(ill&&alsLost(i,j))){const e0=oE,h0=oH,c=aa(R-F,px)*detL(px,7,30),r=hyp(dx,dy)/z,nm=tvM===1?'Motor neuron':'Large neuron';let E,H,lab;
      cxNo=1;cxKp=TVKB;tvGrey(x,y,px,1,tvLg);cxNo=0;cxKp=1;
      if(r<1.9){lab='Nucleolus';E=0.4;H=0.3+1.4*det(px,2,6)}
      else if(r<7.4){lab='Nucleus';E=0.16;H=0.07+0.5*line(abs(r-7),0.4,px)}
      else{lab=nm;E=0.6;H=0.3+0.3*sstep(0.4,0.62,0.6*vnoise((x+0.45*y)/3.4,(y-0.45*x)/3.4,544)+0.4*vnoise((x-0.6*y)/1.9,(y+0.6*x)/1.9,563))*det(px,0.8,5);
        if(ill){H+=0.10;const b=alsBunina(dx,dy,i,j,R*z,px);if(b){E=mix(E,1.55,b);H=mix(H,0.06,b);if(b>0.5)lab='Bunina body'}}}   // Nissl bodies: clumps, not a grid
      oE=mix(oE,e0+E,c);oH=mix(oH,h0+H,c);cxCov=mx(cxCov,c);if(c>0.5)gLab=lab;return}}
  let qx=x,qy=y,cell=0,hs=1;if(px<14&&tvCell(x,y)){qx=ncX;qy=ncY;cell=1;hs=h2(vI,vJ,553)}
  cls(qx,qy,o);let t=tvRes(qx,qy,px);if(cell)t=mix(t,tvHard(qx,qy),detL(px,3,10));   // a neuron is grey or white as a whole, by its centre
  const kind=tvM,lg=alsOn&&alsMn&&kind===1?tvLg+' \u00b7 loss of motor neurons':tvLg,lw=tvLw,kw=tvK,bg=kind===1||kind===4;
  // these nuclei are less crowded than the cortex whose neurons they borrow: some are left out, and none stands where a large one does
  const no=cell&&(kind===0||bg)&&(hs<(bg?0.6:0.3)||bg&&bigCell(qx,qy)>0)?1:0;
  cxKp=kind===0?TVK0:bg?alsOn&&alsMn&&kind===1?0.55*TVKB:TVKB:1;   // (so the grey from far off counts only the neurons that are kept)
  if(t>=1){cxNo=no;tvGrey(x,y,px,kind,lg);cxNo=0;cxKp=1;if(alsOn&&alsMn&&kind===1&&!cell)alsGlia(x,y,px);return}
  if(t<=0){cxKp=1;whiteK(x,y,px,kw);gLab=alsOn?alsName(lw):lw;return}
  const e0=oE,h0=oH;cxNo=no;tvGrey(x,y,px,kind,lg);cxNo=0;cxKp=1;const ge=oE-e0,gh=oH-h0,lab=gLab;oE=e0;oH=h0;whiteK(x,y,px,kw);
  oE=e0+mix(oE-e0,ge,t);oH=h0+mix(oH-h0,gh,t);gLab=t>0.5?lab:alsOn?alsName(lw):lw;
}
function tvEdge(x,y,px,d,dorsal,o){
  if(-d<(dorsal?0.026:0.04)&&px<CELL_PX)cellEdge=true;
  if(dorsal){if(-d<mx(0.016,mn(0.03,0.0015*px))){ependyma(px,-1000*d,ependymaS(o.sh,x,y),16);return true}return false}
  return -d<0.035&&pia(x,y,px,d,o.sh)}
// Midbrain at the superior colliculus: aqueduct in the periaqueductal grey, oculomotor nuclei beneath it, the layered colliculus above; red nucleus,
// substantia nigra and, in front, the crus cerebri.
function midbrainK(qx,qy,o){
  alsTr=alsMn=0;
  const X=qx/1000,Y=qy/1000,u=X-o.cx,v=Y-o.cy,a=abs(u),w=1+0.14*(vnoise(qx/700,qy/700,521)-0.5);
  tvT=0.2+0.55*vnoise(qx/2400,qy/2400,155);tvM=0;tvK=2;tvLg='Reticular formation';tvLw='Tegmental fibres';
  tvP(tvE(hyp((a-4.8)/2.75,(v-1)/2.55)/w,0.08),1,'Red nucleus',4);
  // More laterally the medial lemniscus swings up around the red
  // nucleus. The pigmented band follows the dorsal edge of each crus.
  const ml=segD(a+0.085*v*v,v,8.55,1.95,11.75,-2.1);
  tvP(tvE(ml/(0.68*w),0.12),0,'Medial lemniscus',2);
  const rc=v-6.4+0.33*(a-4)+0.026*(a-8)*(a-8)+2*(w-1),base=sstep(1.65,2.7,a);
  snC=sstep(-0.72,-1.08,rc+0.35*(vnoise(qx/540,qy/540,8756)-0.5));   // (the pars compacta lies dorsally)
  tvP(base*sstep(-2.35,-1.85,rc),1,'Substantia nigra',3);
  tvP(base*sstep(-0.24,0.28,rc),0,'Crus cerebri',2);
  if(a<3.6&&v>-1){
    const d=abs(a-1.35-0.51*v+0.07*v*v+0.75*(w-1));
    tvP(sstep(0.23,0.11,d),0,'Oculomotor fascicles',1)}
  tvP(tvE(hyp((a-1.6)/1.15,(v+0.6)/0.6)/w,0.22),0,'Medial longitudinal fasciculus',2);
  const cT=sstep(-7.1,-7.7,v+0.22*a-3*(w-1));
  if(cT>0){tvP(cT,1,'Superior colliculus · cell layer',0);   // the tectum: layers of fibres between layers of cells
    const t=-sdf(o.sh,X,Y)/0.75+0.6*vnoise(qx/900,qy/900,522),f=t-floor(t);
    tvP(cT*sstep(0.04,0.12,f)*sstep(0.46,0.38,f)*sstep(4.4,3.9,t),0,'Superior colliculus · fibre layer',1)}
  tvP(sstep(3.4,3,hyp(u,v+6.5)/w),1,'Periaqueductal grey',0);
  tvP(tvE(hyp((a-1.2)/1.1,(v+2.5)/1.6)/w,0.12),1,'Oculomotor nucleus',1);
}
// um along the wall of the aqueduct, from its front and back edges. Its outline is hyp(|u|+0.26|v|,0.72v)=0.62 mm; t is the angle in those terms.
const aqArc=new Float64Array(65);
function aqueductArc(u,v,t){
  if(!aqArc[64])for(let k=0;k<64;k++){const m=(k+0.5)*PI/128;aqArc[k+1]=aqArc[k]+620*hyp(sin(m)+0.361*cos(m),1.389*cos(m))*PI/128}
  const p=mn(63.999,t*128/PI),k=floor(p),n=Math.round(aqArc[64]/EPW);
  return EPW*((u<0?2e5:0)+(v<0?1e5:0)+n*(aqArc[k]+(p-k)*(aqArc[k+1]-aqArc[k]))/aqArc[64])
}
function midbrainT(x,y,px,d,o){
  if(tvEdge(x,y,px,d,false,o))return;
  const u=x/1000-o.cx,v=y/1000-o.cy+6.5,b=0.72*v,a=abs(u)+0.26*abs(v);
  const rq=hyp(a,b),te=mx(0.016,mn(0.04,0.0015*px));
  if(rq<0.62+te){
    if(rq<0.62){gLab='Cerebral aqueduct';return}
    ependyma(px,1000*(rq-0.62)*rq/hyp(a,0.26*a+0.72*abs(b)),aqueductArc(u,v,atan2(abs(b),a)),16);return}
  if(rq<0.65&&px<CELL_PX)cellEdge=true;
  tvBody(x,y,px,o,midbrainK);
}
// Caudal pons at the facial colliculus: under the floor of the fourth ventricle the abducens nucleus with the facial nerve looped over it, the
// vestibular nuclei at the side; deeper, the facial nucleus, the spinal trigeminal nucleus and the medial lemniscus; then a base of transverse
// fibres and pontine nuclei with the corticospinal bundles cut across, and the middle cerebellar peduncles at the sides.
function ponsK(qx,qy,o){
  alsTr=alsMn=0;
  const u=qx/1000-o.cx,v=qy/1000-o.cy,a=abs(u),w=1+0.14*(vnoise(qx/700,qy/700,523)-0.5);
  const t=qy/1200+1.6*vnoise(qx/2400,qy/2000,526)+0.5*vnoise(qx/800,qy/700,527),f=t-floor(t),k=0.42+0.2*vnoise(qx/1500,qy/1500,528);
  tvT=1-sstep(0,0.07,f)*sstep(k+0.035,k-0.035,f);tvM=0;tvK=1;tvLg='Pontine nuclei';tvLw='Transverse pontine fibres';
  if(a<12.5&&v>-3){voroB(qx,qy,1700,0.8,524);const ac=abs((qx-vDx)/1000-o.cx),vc=(qy-vDy)/1000-o.cy;   // a bundle is kept or left out as a whole
    if(h2(vI,vJ,525)<0.6*sstep(0.8,2.6,ac)*sstep(11.5,9,ac)*sstep(0,2,vc)*sstep(12.5,10.5,vc)){const R=cellInr(vI,vJ,1700,0.8,524)*0.8;tvP(sstep(R+70,R-70,vF),0,'Corticospinal fibres',2)}}
  const B=-1.35+0.01*a*a+1.1*(vnoise(qx/2600,qy/2600,535)-0.5),cT=sstep(B+0.25,B-0.25,v);
  if(cT>0){tvT=mix(tvT,0.2+0.55*vnoise(qx/2400,qy/2400,157),cT);if(cT>0.5){tvM=0;tvK=2;tvLg='Reticular formation';tvLw='Tegmental fibres'}
    tvP(tvE(hyp((a-4.4)/3,(v+2.55)/0.6)/w,0.2),0,'Medial lemniscus',2);
    tvP(tvE(hyp(a-7,v+4.3)/(1.2*w),0.12),1,'Facial nucleus',1);
    {const r=hyp(a-9.6,v+4.6)/w;tvP(sstep(1.75,1.5,r)*sstep(9.7,10.1,a),0,'Spinal trigeminal tract',2);tvP(sstep(1.12,0.9,r),1,'Spinal trigeminal nucleus',0)}
    tvP(tvE(hyp((a-8)/2.6,(v+7.2)/1.1)/w,0.15),1,'Vestibular nuclei',0);
    {const r=hyp(a-3.3,v+6.8)/w;tvP(sstep(1.47,1.25,r),1,'Abducens nucleus',1)}
    tvP(tvE(hyp((a-0.9)/0.6,(v+7.7)/0.9)/w,0.2),0,'Medial longitudinal fasciculus',2)}
  if(v<0&&a<13.5){
    const f=sdf(o.seventh,a,v);
    tvP(sstep(0.065,-0.065,f),0,v<-5.8?'Genu of the facial nerve':'Facial nerve fascicles',1)}
  tvP(sstep(0.96,1.05,hyp(a/15.8,(v-5)/11))*sstep(10.6,12,a)*sstep(8.6,7.4,v),0,'Middle cerebellar peduncle',1);
}
function ponsT(x,y,px,d,o){
  const v=y/1000-o.cy;
  if(tvEdge(x,y,px,d,v<-6&&abs(x/1000-o.cx)<14,o))return;
  tvBody(x,y,px,o,ponsK);
}
// Medulla at the olive: pyramids in front, the folded olive beside each, the medial lemniscus along the midline; under the floor of the fourth ventricle
// the hypoglossal and dorsal vagal nuclei, the solitary tract in its nucleus, the vestibular nuclei; at the side the spinal trigeminal nucleus and
// the inferior cerebellar peduncle.
function medullaK(qx,qy,o){
  const u=qx/1000-o.cx,v=qy/1000-o.cy,a=abs(u),w=1+0.14*(vnoise(qx/700,qy/700,529)-0.5);
  tvT=0.2+0.55*vnoise(qx/2400,qy/2400,156);tvM=0;tvK=2;tvLg='Reticular formation';tvLw='White matter';
  tvP(tvE(hyp((a-7.9)/1.9,(v+4.7)/1.5)/w,0.1),0,'Inferior cerebellar peduncle',2);
  {const r=hyp(a-7.1,v+2.3)/w;tvP(sstep(2.1,1.8,r)*sstep(7,7.5,a),0,'Spinal trigeminal tract',2);tvP(sstep(1.4,1.15,r),1,'Spinal trigeminal nucleus',0)}
  tvP(tvE(hyp((a-6)/1.2,(v+5.5)/0.6)/w,0.2),1,'Vestibular nuclei',0);
  {const r=hyp(a-4.3,v+4.4);tvP(sstep(1.15,0.9,r/w),1,'Solitary nucleus',0);tvP(sstep(0.5,0.36,r),0,'Solitary tract',2)}
  tvP(tvE(hyp(a-2.8,v+5.3)/(0.85*w),0.15),1,'Dorsal motor nucleus of the vagus',0);
  tvP(tvE(hyp((a-1)/0.9,(v+5.2)/1.1)/w,0.12),1,'Hypoglossal nucleus',1);
  // The paired lemnisci ascend just dorsal to the pyramids, separated
  // by a thin raphe. The longitudinal fasciculi are farther dorsal.
  tvP(tvE(hyp((a-0.68)/0.63,(v-0.96)/3.19)/w,0.09),0,'Medial lemniscus',2);
  tvP(tvE(hyp((a-0.69)/0.5,(v+3.12)/0.78)/w,0.16),0,'Medial longitudinal fasciculus',2);
  tvP(tvE(hyp(a-5.2,v+0.9)/(0.55*w),0.2),1,'Nucleus ambiguus',1);
  // The folded olivary lamina surrounds the hilum on three sides.
  // Displace the folds slightly between sides, leaving the medial mouth.
  if(a>1.6&&v>-1.3&&v<6){
    const d=sdf(o.olive,a+2.6*(w-1),v+0.16*(vnoise(qy/1200,qx/800,538)-0.5));
    tvP(sstep(0.75,0.42,d),0,d<0?'Hilum of the olive':'Amiculum of the olive',0);
    tvP(sstep(0.24,0.14,abs(d))*(1-sstep(3.5,3.2,a)*sstep(0.56,0.37,abs(v-2.3))),1,'Inferior olivary nucleus',2)}
  tvP(tvE(hyp((a-2.5)/2.4,(v-6)/2)/w,0.06),0,'Pyramid',2);
  if(alsOn)alsMedulla(a,v,w)
}
function medullaT(x,y,px,d,o){
  const v=y/1000-o.cy,a=abs(x/1000-o.cx);
  if(a<0.13*sstep(4.2,5.2,v)){gLab='Anterior median fissure';return}
  if(tvEdge(x,y,px,d,v<-5&&a<6.5,o))return;
  tvBody(x,y,px,o,medullaK);
}
// Transverse spinal grey matter. Trace the medial edge up from the posterior
// commissure, round the dorsal tip, then down to the motor pools and back.
// The thoracic tracing includes the lateral horn. Coordinates are in mm.
const CORD={
  C:{rx:6.5,ry:4.6,tip:[2.7,-3.75],cap:0.68,cm:0.48,fs:1.12,cun:true,
    grey:[[0,-0.42],[0.72,-0.72],[1.41,-2.15],[1.84,-3.21],[2.72,-3.79],[2.94,-3.07],[2.28,-2.16],[1.98,-1.24],
      [2.09,-0.51],[2.88,-0.19],[2.71,0.17],[3.57,0.73],[3.98,1.61],[3.72,2.23],[3.02,2.92],[2.24,2.75],[1.57,2.12],[0.97,2.18],[0.83,1.37],[0.65,0.61],[0,0.45]]},
  T:{rx:5,ry:4,tip:[1.74,-3.42],cap:0.48,cm:0.37,fs:1.12,
    grey:[[0,-0.39],[0.31,-0.7],[0.59,-1.17],[0.94,-1.8],[1.16,-2.93],[1.76,-3.44],[1.95,-2.93],[1.48,-1.94],[1.16,-0.83],
      [1.43,-0.44],[2.02,-0.14],[1.38,0.4],[1.86,1.45],[1.53,2.26],[0.98,2.43],[0.61,1.84],[0.54,0.67],[0,0.36]]},
  L:{rx:5.9,ry:4.7,tip:[2.42,-3.92],cap:0.82,cm:0.55,fs:1.26,
    grey:[[0,-0.54],[0.76,-0.91],[1.18,-1.98],[1.42,-3.37],[2.47,-3.91],[3.23,-3.29],[3.18,-2.41],[2.71,-1.37],
      [2.48,-0.45],[3.38,0.28],[4.1,1.31],[3.96,2.47],[3.21,3.31],[2.35,3.39],[1.63,3.02],[0.78,3.08],[0.57,2.14],[0.49,0.87],[0,0.55]]},
  S:{rx:3.9,ry:3.4,tip:[1.7,-2.75],cap:0.87,cm:0.61,fs:1.12,
    grey:[[0,-0.62],[0.43,-1.11],[0.79,-2.41],[1.64,-2.76],[2.4,-2.09],[2.46,-1.25],[2.13,-0.32],[2.86,0.54],
      [2.95,1.37],[2.38,2.18],[1.52,2.6],[0.66,2.42],[0.45,1.73],[0.38,0.84],[0,0.61]]}};
function cordK(qx,qy,o){
  const g=o.g,u=qx/1000-o.cx,v=qy/1000-o.cy,a=abs(u),w=0.2*(vnoise(qx/500,qy/500,531)-0.5);
  const hx=mix(0.16*g.rx,g.tip[0],c01(v/g.tip[1])),t=(a-g.tip[0])/g.cap;
  tvT=0;tvM=0;tvK=2;tvLg='Grey matter';
  tvLw=v<-g.cm&&a<hx?(g.cun&&a>=0.12+0.4*hx?'Cuneate fasciculus':'Gracile fasciculus'):
    v>g.cm-0.05&&a<0.94&&v<g.fs+0.15?'Anterior white commissure':
    v>0.4&&a<0.24*g.rx+0.4*v?'Ventral funiculus':
    v<0.2&&v>g.tip[1]+0.56&&a>hx+0.13*g.rx&&hyp(a/g.rx,v/g.ry)<0.86?'Lateral corticospinal tract':'Lateral funiculus';
  if(hyp(a-g.tip[0]-0.16,v-g.tip[1]+0.13)<0.38)tvLw='Dorsolateral tract';
  // A thin crescent of substantia gelatinosa caps the dorsal horn.
  if(alsOn)alsCord(a,v,hx,g);
  tvT=sstep(0.12,-0.12,sdf(o.grey,a,v)+w);
  if(!tvT)return;
  if(g===CORD.T&&hyp(a-0.62,v+0.8)<0.31){tvLg='Dorsal nucleus of Clarke';tvM=4}
  else if(g===CORD.T&&a>1.24&&v<0.49&&v>-0.5)tvLg='Lateral horn';
  else if(v<g.tip[1]+g.cap*(0.66+0.55*t*t)&&abs(t)<1.18){tvLg='Substantia gelatinosa';tvM=2}
  else if(v<-g.cm)tvLg='Dorsal horn';
  else if(v>g.cm){tvLg='Ventral horn';tvM=1}
  else if(a<0.12*g.rx)tvLg='Grey commissure';
}
function fissureT(a,v,g){return hyp(a,mn(v-g.fs,0))-0.09-0.16*sstep(g.ry-0.9,g.ry,v)}   // mm outside the ventral fissure of the cord
function cordT(x,y,px,d,o){
  const g=o.g,u=x/1000-o.cx,v=y/1000-o.cy,a=abs(u);
  // The ventral fissure carries pia down both sides to its blind end,
  // leaving the white commissure intact between the cleft and canal.
  if(v>g.fs-0.14&&a<0.45){
    const f=fissureT(a,v,g);
    if(f<0){gLab='Anterior median fissure';return}
    if(f<0.03&&f<-d){let nx=0,ny=1;
      if(px<5.5){nx=(fissureT(a+0.004,v,g)-f)*(u<0?-250:250);ny=(fissureT(a,v+0.004,g)-f)*250}
      if(piaSheet(x,y,px,1000*f,25,nx,ny))return}}
  if(tvEdge(x,y,px,d,false,o))return;
  const rc=hyp(u,v);
  if(rc<0.076&&px<CELL_PX)cellEdge=true;
  if(rc<0.066){if(rc<0.05){gLab='Central canal';return}ependymaRing(1000*u,1000*v,px,1000*rc);return}
  if(a<mx(0.007,0.0005*px)&&v<-g.cm-0.1&&px<50){gLab='Posterior median septum';oE+=0.6;oH+=0.12;return}
  tvBody(x,y,px,o,cordK);
}
// The end of the cord lies in the dural sac among the roots of the cauda equina, which hang past it on their way down; each is cut across here.
function caudaT(x,y,px,d,o){
  const dep=-d;
  if(dep<0.3){gLab='Dura mater';fibro(x,y,px,0.85,555);return}
  const z=1000*(dep-0.3),ring=z<mn(60,1.2*px);   // (from far off the arachnoid is kept wide enough to see)
  let S=0,t=0.31;if(z<120||ring){S=sarc(o.sh,x/1000,y/1000);if(S>o.sh.L/2){S=o.sh.L-S;t=-0.31}}   // counted both ways from one point to the point opposite, so that no cell is cut where the outline closes
  if(z<30){const f=arachnoidSheet(x,y,px,1000*S,z,0,0,0,1,0);gOrg=o.name;if(f)return}
  if(ring){gLab='Arachnoid mater';oE+=0.387;oH+=0.238;return}
  voro(x,y,1300,0.75,556);const cx=(x-vDx)/1000,cy=(y-vDy)/1000,r=vF/1000,R=mn(cellInr(vI,vJ,1300,0.75,556)-60,330+300*h2(vI,vJ,558))/1000;
  if(h2(vI,vJ,557)<0.9&&R>0.28&&r<R&&-sdf(o.sh,cx,cy)>0.45+R&&hyp((cx-o.cx)/(o.g.rx+0.35+R),(cy-o.cy)/(o.g.ry+0.35+R))>1){   // a root is kept only if it clears both the cord and the arachnoid
    // Roots meet the section obliquely at slightly different angles.
    const th=TAU*h2(vI,vJ,559),c=cos(th),s=sin(th),tilt=0.08+0.55*h2(vI,vJ,560);
    const along=(vDx*c+vDy*s)/1000,depth=R-sqrt(r*r+tilt*along*along);
    if(depth<0){gLab='Subarachnoid space';return}
    if(depth<0.022){gLab='Root sheath';oE+=0.62;oH+=0.14;return}
    gLab='Nerve root fibres';peripheralSeed(x,y,px);
    if(px<7){
      const u=x-cx*1000-vDx,v=y-cy*1000-vDy,a=u*c+v*s;
      peripheralX(px,(1000*R-22-sqrt(u*u+v*v+tilt*a*a))/sqrt(1+tilt))
    }else peripheralX(px,0);
    return}
  if(z<120){let nx=0,ny=1;
    if(px<6){sdfD(o.sh,x/1000,y/1000,d);const l=-hyp(sgX,sgY);nx=sgX/l;ny=sgY/l}
    const f=arachnoidSheet(x,y,px,1000*S,z,0,87,nx,ny,t,true);gOrg=o.name;if(f)return}
  gLab='Subarachnoid space';
}
function rootT(x,y,px,d,o){ // a spinal nerve root: myelinated fibres running along it, in a thin sheath
  if(-d<0.045){gLab=o.name==='Spinal nerve'?'Perineurium':'Root sheath';fibro(x,y,px,0.7,533);return}
  gLab='Myelinated nerve fibres';if(px<14&&curveAt(o.cv,x/1000,y/1000))axons(cvS*1000,cvN*1000,px);else axons(x,y,px);
}
