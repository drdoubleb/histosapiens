// ===== transverse sections of the brainstem and spinal cord =====
// Each section is one organ; u is to the right and v downward from its centre (mm), with the dorsal side up. A section is described by a function that
// paints its regions one over another, each with a soft edge, and leaves the share of grey matter at a point (tvT), the kind of grey (tvM), the kind
// of white (tvK) and a name for each. A neuron is classified at its centre, so it is drawn whole or not at all; where grey and white meet they
// interlock in strands at high power and blend at low power.
let tvT=0;
let tvM=0;        // grey: 0 ordinary, 1 motor (large multipolar neurons), 2 small-celled, 3 pigmented, 4 large neurons that are not motor
let tvK=0;        // white: 0 as elsewhere, 1 fibres running across the section, 2 fibres cut across (3: the thicker fibres of a nerve root)
let tvLg=null;
let tvLw=null;
let mnR=0;
let mnF=0;
let mnDx=0;
let mnDy=0;
function tvP(c,grey,lab,kind){if(c<=0)return;if(c>1)c=1;if(grey){tvT+=(1-tvT)*c;if(c>0.5){tvLg=lab;tvM=kind|0}}else{tvT*=1-c;if(c>0.5){tvLw=lab;tvK=kind|0}}}
function tvE(q,e){return sstep(1+e,1-e,q)}   // cover of a region whose edge lies at q = 1
function segD(px_,py_,ax,ay,bx,by){const vx=bx-ax,vy=by-ay,t=mx(0,mn(1,((px_-ax)*vx+(py_-ay)*vy)/(vx*vx+vy*vy)));return hyp(px_-ax-t*vx,py_-ay-t*vy)}
const WKE=[0,0,0.508,0.508];   // white matter cut across, from far off (measured)
function whiteK(x,y,px,k){
  if(!k){whiteM(x,y,px);return}
  let E=k===1?WME:WKE[k],H=WMH;   // (fibres cut across come to a paler tone than fibres cut along: each is a pale ring of myelin)
  if(px<12){const d=det(px,2.5,12);
    if(k===1)E=mix(WME,0.56,det(px,1.5,5))*(1+0.3*(vnoise(x/46,y/4.6+1.2*vnoise(x/260,y/260,547),548)-0.5)*d);
    else if(px<5){const z=k===3?1.25:1;voroB(x,y,12.5*z,0.9,549);const h=h2(vI,vJ,550);E=mix(E,vF<(0.9+1.6*h)*z?0.8:vB<0.55*z||vF>(3.6+3.8*h)*z?0.64:0.36,det(px,1.2,5))}   // each fibre a pale ring of myelin round the dot of its axon; thick and thin fibres side by side
    else E*=1+0.2*(vnoise(x/9,y/9,551)-0.5)*d;
    voro(x,y,17,0.9,117);
    if(h2(vI,vJ,118)<0.4){E=mix(E,0.22,sstep(4.6,3,vF)*det(px,1.5,5));H=mix(H,nucl(vDx,vDy,2.3,2.2,1,0,px,2.1,0.1),det(px,2,6))}else H*=1-det(px,2,6)}
  oE+=E;oH+=H;
}
function tvCell(x,y){voro(x,y,46,0.9,113);if(h2(vI,vJ,114)<0.62&&vF<16.5){ncX=x-vDx;ncY=y-vDy;return true}return false}   // as nearCell, with room for the tips of the largest neurons
function tvGrey(x,y,px,kind,lab){
  if(kind===3){deepGrey(x,y,px,0,SNO);if(gLab==='Neuropil'||gLab==='Grey matter')gLab=lab;return}
  cortexG(x,y,px,kind===2?500:1200);
  if(gLab==='Cerebral cortex')gLab=lab;else if(gLab==='Pyramidal neuron')gLab='Neuron';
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
  if(px<30&&bigCell(x,y)===2){const R=mnR,F=mnF,dx=mnDx,dy=mnDy;cls(x-dx,y-dy,o);
    if((tvM===1||tvM===4)&&tvHard(x-dx,y-dy)){const e0=oE,h0=oH,c=aa(R-F,px)*detL(px,7,30),r=hyp(dx,dy),nm=tvM===1?'Motor neuron':'Large neuron';let E,H,lab;
      cxNo=1;cxKp=TVKB;tvGrey(x,y,px,1,tvLg);cxNo=0;cxKp=1;
      if(r<1.9){lab='Nucleolus';E=0.4;H=0.3+1.4*det(px,2,6)}
      else if(r<7.4){lab='Nucleus';E=0.16;H=0.07+0.5*line(abs(r-7),0.4,px)}
      else{lab=nm;E=0.6;H=0.3+0.3*sstep(0.4,0.62,0.6*vnoise((x+0.45*y)/3.4,(y-0.45*x)/3.4,544)+0.4*vnoise((x-0.6*y)/1.9,(y+0.6*x)/1.9,563))*det(px,0.8,5)}   // Nissl bodies: clumps, not a grid
      oE=mix(oE,e0+E,c);oH=mix(oH,h0+H,c);if(c>0.5)gLab=lab;return}}
  let qx=x,qy=y,cell=0,hs=1;if(px<14&&tvCell(x,y)){qx=ncX;qy=ncY;cell=1;hs=h2(vI,vJ,553)}
  cls(qx,qy,o);let t=tvRes(qx,qy,px);if(cell)t=mix(t,tvHard(qx,qy),detL(px,3,10));   // a neuron is grey or white as a whole, by its centre
  const kind=tvM,lg=tvLg,lw=tvLw,kw=tvK,bg=kind===1||kind===4;
  // these nuclei are less crowded than the cortex whose neurons they borrow: some are left out, and none stands where a large one does
  const no=cell&&(kind===0||bg)&&(hs<(bg?0.6:0.3)||bg&&bigCell(qx,qy)>0)?1:0;
  cxKp=kind===0?TVK0:bg?TVKB:1;   // (so the grey from far off counts only the neurons that are kept)
  if(t>=1){cxNo=no;tvGrey(x,y,px,kind,lg);cxNo=0;cxKp=1;return}
  if(t<=0){cxKp=1;whiteK(x,y,px,kw);gLab=lw;return}
  const e0=oE,h0=oH;cxNo=no;tvGrey(x,y,px,kind,lg);cxNo=0;cxKp=1;const ge=oE-e0,gh=oH-h0,lab=gLab;oE=e0;oH=h0;whiteK(x,y,px,kw);
  oE=e0+mix(oE-e0,ge,t);oH=h0+mix(oH-h0,gh,t);gLab=t>0.5?lab:lw;
}
function ependyma(x,y,px){gLab='Ependyma';oE+=0.5;voro(x,y,8.5,0.6,552);oH+=mix(0.4,nucl(vDx,vDy,3,2.6,1,0,px,1.9,0.2),det(px,1.5,5))}
function tvEdge(x,y,px,d,dorsal){
  if(dorsal){if(-d<mx(0.016,mn(0.03,0.0015*px))){ependyma(x,y,px);return true}return false}
  if(-d>=0.03)return false;gLab='Pia mater';oE+=0.45;oH+=0.2;return true}
// Midbrain at the superior colliculus: aqueduct in the periaqueductal grey, oculomotor nuclei beneath it, the layered colliculus above; red nucleus,
// substantia nigra and, in front, the crus cerebri.
function midbrainK(qx,qy,o){
  const X=qx/1000,Y=qy/1000,u=X-o.cx,v=Y-o.cy,a=abs(u),w=1+0.14*(vnoise(qx/700,qy/700,521)-0.5);
  tvT=0.2+0.55*vnoise(qx/2400,qy/2400,155);tvM=0;tvK=2;tvLg='Reticular formation';tvLw='Tegmental fibres';
  tvP(tvE(hyp(a-4.8,v-1.2)/(2.9*w),0.08),1,'Red nucleus',0);
  const rc=hyp(a-9.5,v-16.5)-3*(w-1);
  tvP(sstep(11.35,10.85,rc)*sstep(0.2,0.9,v)*sstep(2.1,2.9,a),1,'Substantia nigra',3);
  tvP(sstep(9.55,9.05,rc)*sstep(2.2,2.8,v),0,'Crus cerebri',2);
  tvP(tvE(hyp((a-1.6)/1.15,(v+0.6)/0.6)/w,0.22),0,'Medial longitudinal fasciculus',2);
  const cT=sstep(-7.1,-7.7,v+0.22*a-3*(w-1));
  if(cT>0){tvP(cT,1,'Superior colliculus · cell layer',0);   // the tectum: layers of fibres between layers of cells
    const t=-sdf(o.sh,X,Y)/0.75+0.6*vnoise(qx/900,qy/900,522),f=t-floor(t);
    tvP(cT*sstep(0.04,0.12,f)*sstep(0.46,0.38,f)*sstep(4.4,3.9,t),0,'Superior colliculus · fibre layer',1)}
  tvP(sstep(3.4,3,hyp(u,v+6.5)/w),1,'Periaqueductal grey',0);
  tvP(tvE(hyp((a-1.2)/1.1,(v+2.5)/1.6)/w,0.12),1,'Oculomotor nucleus',1);
}
function midbrainT(x,y,px,d,o){
  if(tvEdge(x,y,px,d,false))return;
  const rq=hyp(x/1000-o.cx,y/1000-o.cy+6.5),te=mx(0.016,mn(0.08,0.0015*px));
  if(rq<0.62+te){if(rq<0.62){gLab='Cerebral aqueduct';return}ependyma(x,y,px);return}
  tvBody(x,y,px,o,midbrainK);
}
// Caudal pons at the facial colliculus: under the floor of the fourth ventricle the abducens nucleus with the facial nerve looped over it, the
// vestibular nuclei at the side; deeper, the facial nucleus, the spinal trigeminal nucleus and the medial lemniscus; then a base of transverse
// fibres and pontine nuclei with the corticospinal bundles cut across, and the middle cerebellar peduncles at the sides.
function ponsK(qx,qy,o){
  const u=qx/1000-o.cx,v=qy/1000-o.cy,a=abs(u),w=1+0.14*(vnoise(qx/700,qy/700,523)-0.5);
  const t=qy/1200+1.6*vnoise(qx/2400,qy/2000,526)+0.5*vnoise(qx/800,qy/700,527),f=t-floor(t),k=0.42+0.2*vnoise(qx/1500,qy/1500,528);
  tvT=1-sstep(0,0.07,f)*sstep(k+0.035,k-0.035,f);tvM=0;tvK=1;tvLg='Pontine nuclei';tvLw='Transverse pontine fibres';
  if(a<12.5&&v>-3){voroB(qx,qy,1700,0.8,524);const ac=abs((qx-vDx)/1000-o.cx),vc=(qy-vDy)/1000-o.cy;   // a bundle is kept or left out as a whole
    if(h2(vI,vJ,525)<0.6*sstep(0.8,2.6,ac)*sstep(11.5,9,ac)*sstep(0,2,vc)*sstep(12.5,10.5,vc)){const R=cellInr(vI,vJ,1700,0.8,524)*0.8;tvP(sstep(R+70,R-70,vF),0,'Corticospinal fibres',2)}}
  const B=-1.9+0.01*a*a+1.8*(vnoise(qx/2600,qy/2600,535)-0.5),cT=sstep(B+0.25,B-0.25,v);
  if(cT>0){tvT=mix(tvT,0.2+0.55*vnoise(qx/2400,qy/2400,157),cT);if(cT>0.5){tvM=0;tvK=2;tvLg='Reticular formation';tvLw='Tegmental fibres'}
    tvP(tvE(hyp((a-4.4)/3,(v+2.55)/0.6)/w,0.2),0,'Medial lemniscus',2);
    tvP(tvE(hyp(a-7,v+4.3)/(1.2*w),0.12),1,'Facial nucleus',1);
    {const r=hyp(a-9.6,v+4.6)/w;tvP(sstep(1.75,1.5,r)*sstep(9.7,10.1,a),0,'Spinal trigeminal tract',2);tvP(sstep(1.12,0.9,r),1,'Spinal trigeminal nucleus',0)}
    tvP(tvE(hyp((a-8)/2.6,(v+7.2)/1.1)/w,0.15),1,'Vestibular nuclei',0);
    {const r=hyp(a-3.3,v+6.8)/w;tvP(sstep(2.1,1.85,r)*sstep(-6.2,-6.9,v),0,'Genu of the facial nerve',1);tvP(sstep(1.47,1.25,r),1,'Abducens nucleus',1)}
    tvP(tvE(hyp((a-0.9)/0.6,(v+7.7)/0.9)/w,0.2),0,'Medial longitudinal fasciculus',2)}
  tvP(sstep(0.96,1.05,hyp(a/15.8,(v-5)/11))*sstep(10.6,12,a)*sstep(8.6,7.4,v),0,'Middle cerebellar peduncle',1);
}
function ponsT(x,y,px,d,o){
  const v=y/1000-o.cy;
  if(tvEdge(x,y,px,d,v<-6&&abs(x/1000-o.cx)<14))return;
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
  tvP(tvE(hyp(a/1.05,(v-0.4)/3.9)/w,0.12),0,v<-2.5?'Medial longitudinal fasciculus':'Medial lemniscus',2);
  tvP(tvE(hyp(a-5.2,v+0.9)/(0.55*w),0.2),1,'Nucleus ambiguus',1);
  {const sg=u<0?1.3:0,dx=a-5.4,dy=v-2.4,ox=(dx*0.82+dy*0.57)/2.6,oy=(dy*0.82-dx*0.57)/1.9,th=atan2(oy,ox),   // the olive: a crumpled ribbon, open towards the midline; its two sides fold differently
      s1=sin(8*th+0.6+sg),c1=cos(8*th+0.6+sg),f=1+0.16*s1*(1.5-0.5*s1*s1)+0.05*sin(13*th+2.1-sg),df=1.92*c1*(1-s1*s1)+0.65*cos(13*th+2.1-sg),q=hyp(ox,oy)/f;
    if(q<1.4){tvP(sstep(1.36,1.2,q),0,'Amiculum of the olive',0);tvP(sstep(0.92,0.86,q),0,'Hilum of the olive',0);
      const hw=0.085*sqrt(1+df*df/(f*f));   // the ribbon keeps its thickness where it runs steeply in and out
      tvP(sstep(hw+0.03,hw-0.015,abs(q-0.98))*(1-sstep(-0.1,-0.4,ox)*sstep(0.42,0.28,abs(oy))),1,'Inferior olivary nucleus',2)}}
  tvP(tvE(hyp((a-2.5)/2.4,(v-6)/2)/w,0.06),0,'Pyramid',2);
}
function medullaT(x,y,px,d,o){
  const v=y/1000-o.cy,a=abs(x/1000-o.cx);
  if(a<0.13*sstep(4.2,5.2,v)&&px<120){gLab='Anterior median fissure';return}
  if(tvEdge(x,y,px,d,v<-5&&a<6.5))return;
  tvBody(x,y,px,o,medullaK);
}
// Spinal cord: the butterfly of grey matter round the central canal, large motor neurons in the ventral horns, the small-celled substantia
// gelatinosa capping each dorsal horn; the white matter is named by column and, where its place is constant, by tract. Each level has its own
// outline and grey matter (mm from the central canal): dorsal horn (axis and radius) and its cap, ventral horn, commissure, start of the fissure.
const CORD={
  C:{rx:6.5,ry:4.6,dh:[0.9,-0.6,2.3,-3.3,0.5],cap:0.75,vh:[1.3,0.9,2.6,1.5,1.25],cm:[1.3,0.5],fs:1,cun:1},                       // cervical enlargement: wide, with broad ventral horns
  T:{rx:5,ry:4,dh:[0.55,-0.5,1.35,-2.9,0.32],cap:0.5,vh:[0.75,0.8,1.1,1.7,0.62],cm:[0.9,0.4],fs:1.1,lat:[1.45,-0.05,0.42],cl:[0.62,-0.8,0.36]},   // thoracic: slender horns, a lateral horn, Clarke's column
  L:{rx:5.9,ry:4.7,dh:[0.9,-0.6,1.9,-3.1,0.75],cap:0.95,vh:[1.3,1,2.4,1.9,1.55],cm:[1.2,0.55],fs:1.2},                         // lumbar enlargement: massive horns
  S:{rx:3.9,ry:3.4,dh:[0.7,-0.5,1.25,-2,0.75],cap:0.85,vh:[0.9,0.8,1.5,1.4,1.15],cm:[1,0.6],fs:1.1}};                          // sacral: small, more grey than white
function cordK(qx,qy,o){
  const g=o.g,D=g.dh,V=g.vh,u=qx/1000-o.cx,v=qy/1000-o.cy,a=abs(u),w=0.2*(vnoise(qx/500,qy/500,531)-0.5),s=0.11,hx=D[0]+mx(0,D[1]-v)*(D[2]-D[0])/(D[1]-D[3]);   // hx: the axis of the dorsal horn
  tvT=0;tvM=0;tvK=2;tvLg='Grey matter';
  tvLw=v<D[1]+0.15&&a<hx?(g.cun&&a>=0.12+0.4*hx?'Cuneate fasciculus':'Gracile fasciculus'):v>g.cm[1]-0.05&&a<0.9&&v<g.fs+0.3?'Anterior white commissure':v>0.4&&a<V[2]-0.4+0.3*v?'Ventral funiculus':
    v<0.2&&v>D[3]+0.1&&a>hx+0.7*g.rx/6.5&&hyp(a/g.rx,v/g.ry)<0.86?'Lateral corticospinal tract':'Lateral funiculus';   // the dorsal half of the lateral funiculus, within its rim
  if(hyp(a-D[2]-0.15,v-D[3]+g.cap+0.15)<0.45)tvLw='Dorsolateral tract';
  tvP(sstep(s,-s,hyp(mx(a-g.cm[0],0),v)-g.cm[1]+w),1,'Grey commissure',0);
  tvP(sstep(s,-s,segD(a,v,D[0],D[1],D[2],D[3])-D[4]+w),1,'Dorsal horn',0);
  tvP(sstep(g.cap+s,g.cap-s,hyp(a-D[2],v-D[3]-0.1)-w),1,'Substantia gelatinosa',2);
  if(g.lat)tvP(sstep(s,-s,hyp(a-g.lat[0],v-g.lat[1])-g.lat[2]+w),1,'Lateral horn',0);     // preganglionic sympathetic neurons
  tvP(sstep(s,-s,segD(a,v,V[0],V[1],V[2],V[3])-V[4]+w),1,'Ventral horn',1);
  if(g.cl)tvP(sstep(s,-s,hyp(a-g.cl[0],v-g.cl[1])-g.cl[2]),1,'Dorsal nucleus of Clarke',4);
}
function cordT(x,y,px,d,o){
  const g=o.g,u=x/1000-o.cx,v=y/1000-o.cy,a=abs(u);
  if(a<0.12*sstep(g.fs,g.fs+0.7,v)&&px<120){gLab='Anterior median fissure';return}
  if(tvEdge(x,y,px,d,false))return;
  const rc=hyp(u,v),te=mx(0.016,mn(0.05,0.0015*px));
  if(rc<0.09+te&&px<80){if(rc<0.09){gLab='Central canal';return}ependyma(x,y,px);return}
  if(a<mx(0.007,0.0005*px)&&v<-g.cm[1]-0.1&&px<50){gLab='Posterior median septum';oE+=0.6;oH+=0.12;return}
  tvBody(x,y,px,o,cordK);
}
// The end of the cord lies in the dural sac among the roots of the cauda equina, which hang past it on their way down; each is cut across here.
function caudaT(x,y,px,d,o){
  const dep=-d;
  if(dep<0.3){gLab='Dura mater';fibro(x,y,px,0.85,555);return}
  if(dep<0.3+mx(0.02,mn(0.06,0.0012*px))){gLab='Arachnoid mater';oE+=0.42;oH+=0.16;return}
  voro(x,y,1300,0.75,556);const cx=(x-vDx)/1000,cy=(y-vDy)/1000,r=vF/1000,R=mn(cellInr(vI,vJ,1300,0.75,556)-60,330+300*h2(vI,vJ,558))/1000;
  if(h2(vI,vJ,557)<0.9&&R>0.28&&r<R&&-sdf(o.sh,cx,cy)>0.45+R&&hyp((cx-o.cx)/(o.g.rx+0.35+R),(cy-o.cy)/(o.g.ry+0.35+R))>1){   // a root is kept only if it clears both the cord and the arachnoid
    if(R-r<0.022){gLab='Root sheath';oE+=0.62;oH+=0.14;return}
    whiteK(x,y,px,3);gLab='Nerve root fibres';return}
  gLab='Subarachnoid space';
}
function rootT(x,y,px,d,o){ // a spinal nerve root: myelinated fibres running along it, in a thin sheath
  if(-d<0.045){gLab='Perineurium';fibro(x,y,px,0.7,533);return}
  gLab='Myelinated nerve fibres';axons(x*o.ca+y*o.sa,y*o.ca-x*o.sa,px);
}
