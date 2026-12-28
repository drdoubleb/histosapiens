// ===== the pigmented nuclei of the brainstem =====
// The substantia nigra in all three planes and, on the sagittal slide, the locus coeruleus. The large pigmented neurons lie in loose groups in the
// pars compacta. The pars reticulata beside the crus has a few smaller neurons without pigment. Each pigmented neuron has a cell of a lattice to
// itself and is fitted into it once, so that none is cut. A case decides at its site whether it is lost and what it holds (snFate).
//   SN holds them: i, j, plane, kind (0 none, 1 nigra, 2 coeruleus), x, y (um), a, b (half axes), c, s (the long axis), form (0..1: from spindle to
// polygon), pigment (0..1), whether the section passes through the nucleus, a number of its own, a count of changes of case (so that nothing outlives
// one), and then the angle, the length and the width of up to four dendrites.
const SNZ=77,SNJ=0.72,SNF=28,SNQ=256,SN=new Float64Array(SNQ*SNF).fill(1e9);
// What lies at a place (um)? 0 neither nucleus; 1 to 2 the nigra, from reticulata to compacta; 3 the locus coeruleus. snEdge: um to its border, where known.
let snEdge=1e3;
function snPlace(x,y){
  snEdge=1e3;
  if(gPl===0){
    const X=abs(x)/1000,Y=y/1000,d=sdf(S.nigC,X,Y);
    if(d>=0)return 0;
    snEdge=-1000*d;
    const u=(X-5.2)*0.9553+(Y-103.2)*-0.2955;   // across the nucleus, towards the crus
    return 1+sstep(0.42,-0.05,u+0.35*(vnoise(x/520,y/520,8741)-0.5))
  }
  // The painted sections keep their soft edges: ask how the place itself is painted, and well inside it.
  if(gPl===2){
    const o=S.nigT;if(abs(y/1000-o.cy-4)>6.5||abs(x/1000-o.cx)>17)return 0;
    midbrainK(x,y,o)
  }else{
    if(y<88000||y>116500||x<2000||x>30000)return 0;
    brainstemSK(x,y,S.nigS)
  }
  return tvT<0.972?0:tvM===3?1+snC:tvM===5?3:0
}
let snC=0;   // how far the last place painted as nigra is compacta
function snGroup(x,y){return sstep(0.20,0.54,0.62*vnoise(x/390,y/290,8742)+0.38*vnoise(x/140,y/120,8743))}
function snSite(i,j){
  const n=((i*29+j*233+gPl*83)&(SNQ-1))*SNF,A=SN;
  if(A[n]===i&&A[n+1]===j&&A[n+2]===gPl&&A[n+15]===cellAge)return n;
  A[n]=i;A[n+1]=j;A[n+2]=gPl;A[n+15]=cellAge;A[n+3]=0;
  const h=hi(i,j,8740),z=h2(i,j,8744),t=h2(i,j,8745),f=h2(i,j,8746),k=h2(i,j,8747),
    x=(i+0.5+((h&65535)/65536-0.5)*SNJ)*SNZ,y=(j+0.5+((h>>>16)/65536-0.5)*SNJ)*SNZ,m=tvT,w=tvM,v=tvK,g=tvLg,l=tvLw,q=snC,
    here=snPlace(x,y);
  tvT=m;tvM=w;tvK=v;tvLg=g;tvLw=l;snC=q;
  if(!here)return n;
  if(!sides)sides=new Float64Array(16*80);
  const lc=here===3,share=lc?0.86*(0.45+0.55*snGroup(x,y)):here<1.04?0.02:0.90*(here-1)*snGroup(x,y)+0.03;
  if(z>=share||snEdge<34)return n;
  // The long axis follows the band, loosely.
  const along=gPl===0?(x>0?1.27:1.87):gPl===2?0.35*(x/1000-S.nigT.cx>0?-1:1):1.35,th=along+(t-0.5)*(lc?2.4:1.5),c=cos(th),s=sin(th),slot=(8740&15)*80;
  unitSides(slot,i,j,SNZ,SNJ,8740);
  const room=mn(contourRay(slot,c,s,0,0),contourRay(slot,-c,-s,0,0)),side=mn(contourRay(slot,-s,c,0,0),contourRay(slot,s,-c,0,0)),
    b0=mn(0.88*side-1.5,(lc?9.4:11.2)+6*f),a0=mn(mn(0.84*room-1,b0*(lc?1.18+0.5*k:1.28+0.8*k)),lc?21:30);
  // Fit the body, and then each dendrite, to the room in its own direction.
  let fit=1;
  for(let e=0;e<12;e++){const u=0.98*a0*cos(e*PI/6),w1=0.98*b0*sin(e*PI/6),l=hyp(u,w1);fit=mn(fit,(contourRay(slot,(u*c-w1*s)/l,(u*s+w1*c)/l,0,0)-1.2)/l)}
  const a=a0*fit,b=b0*fit,own=h2(i,j,8750),n1=k<0.45?2:k<0.8?3:4;
  if(b<7||a<9.5)return n;
  for(let e=0;e<4;e++){
    const h=hi(e,floor(own*65536),8751),p=((h>>>8)&255)/255,q1=(e<2?e*PI:PI*(e-1.5))+((h&255)/255-0.5)*(e<2?0.55:0.9),u=a*cos(q1),w1=b*sin(q1),l=hyp(u,w1),
      ray=contourRay(slot,(u*c-w1*s)/l,(u*s+w1*c)/l,0,0);
    A[n+16+3*e]=q1;A[n+17+3*e]=e<n1?mx(0,mn((0.16+0.62*((h>>>16)&255)/255)*(e<2?1:0.7),(ray-1.5)/l-0.97)):0;A[n+18+3*e]=0.12+0.13*p
  }
  if(gPl){ // the whole of it has to lie in the nucleus as it is painted
    let ok=true;
    for(let e=0;e<8&&ok;e++){const u=1.7*a*cos(e*PI/4),w1=1.5*b*sin(e*PI/4),C=snC,T=tvT,M=tvM,K=tvK,G=tvLg,W=tvLw;ok=snPlace(x+u*c-w1*s,y+u*s+w1*c)>0;snC=C;tvT=T;tvM=M;tvK=K;tvLg=G;tvLw=W}
    if(!ok)return n
  }
  A[n+3]=lc?2:1;A[n+4]=x;A[n+5]=y;A[n+6]=a;A[n+7]=mn(b,a);A[n+8]=c;A[n+9]=s;A[n+10]=k;A[n+11]=lc?0.36+0.34*t:0.62+0.38*h2(i,j,8748);
  A[n+12]=h2(i,j,8749)<0.80?1:0;A[n+13]=own;
  return n
}
// um inside the outline of the neuron at slot n (negative outside), for a point at (dx,dy) from its middle. snU, snV: the point along its axes.
let snU=0,snV=0;
function snInside(n,dx,dy){
  const A=SN,a=A[n+6],b=A[n+7],u=dx*A[n+8]+dy*A[n+9],v=dy*A[n+8]-dx*A[n+9],k=A[n+13],r=hyp(u,v);
  snU=u;snV=v;
  if(r>a*1.75+2)return -9;
  const t=atan2(v/b,u/a),q=hyp(u/a,v/b);
  // An oval body drawn out into two to four dendrites, each at its own angle.
  let rho=0.92+0.05*cos(3*t+k*9);
  for(let e=n+16;e<n+28;e+=3){
    if(!A[e+1])continue;
    const d=wrapA(t-A[e])/A[e+2];
    if(d<3&&d>-3)rho+=A[e+1]*exp(-d*d)
  }
  return (rho-q)*mn(b,r/(q||1)*0.92)
}
// Is the middle of a small cell, r um across its half, clear of the pigmented neurons?
function snClear(x,y,r){
  voro(x,y,SNZ,SNJ,8740);
  const dx=vDx,dy=vDy,n=snSite(vI,vJ);
  return !SN[n+3]||snFate(n)===1||snInside(n,dx,dy)<-r-0.6
}
// What a case makes of a neuron: 0 as in Normal, 1 lost, 2 lost with its pigment left behind, 3 with a Lewy body.
function snFate(n){return lbMode?lewyFate(n):0}
// The mean of the neurons from far off, for each unit of snFar: H, E, brown (Y) and black (K). Measured.
const SFH=0.060,SFE=-0.003,SFY=0.057,SFK=0.011;
function snFar(place,x,y){ // how many there are, on average, 0 to 1
  return place===3?0.50:place<1.04?0.02:0.6*(place-1)*(0.35+1.1*snGroup(x,y))
}
// ---- drawing ----
// Draws the neuron at this point over what lies there. False if there is none.
function snNeuron(x,y,px,w){
  voro(x,y,SNZ,SNJ,8740);
  const dx=vDx,dy=vDy,i=vI,j=vJ,n=snSite(i,j),A=SN;
  if(!A[n+3]||vF>A[n+6]*1.75+3)return false;
  const fate=snFate(n);
  if(fate===1)return false;
  if(fate===2)return lewyDebris(x,y,px,w,n,dx,dy);
  const lc=A[n+3]===2,k=A[n+13],a=A[n+6],b=A[n+7],load=A[n+11],fine=det(px,0.5,2.6),
    d=snInside(n,dx,dy)+0.45*fine*speck(x*0.31,y*0.31),u=snU,v=snV,c=aa(d,px+0.2)*w;
  // A crescent of shrinkage on one side of many cells.
  const gap=k>0.3?aa(d+2.6*sstep(-0.35,0.75,cos(atan2(v,u)-k*20)),px+0.4)*w*(1-c)*0.9:0;
  if(gap>0){oE=mix(oE,0.06,gap);oH*=1-gap}
  if(c<=0)return gap>0.5;
  gLab='Pigmented neuron';cxCov=mx(cxCov,c);
  const turn=k<0.5?-1:1,rn=mn(6.9,0.52*b+0.7),lewy=fate===3?lewySize(n):0,nx=turn*(lewy?a-rn-2.2:0.30*a),ny=(k*7%1-0.5)*0.34*b,p=u-nx,q=v-ny,f=hyp(p,q*1.06),
    has=A[n+12]>0||lewy>0;
  // Nissl substance in the cytoplasm, clumped, and paler dendrites.
  const g=det(px,0.6,3),nis=speck(x*0.52,y*0.52)+0.5*speck(y*1.1,x*1.1),body=sstep(1.25,0.7,hyp(u/a,v/b));
  let E=0.50+0.04*body,H=(0.22+0.12*k+g*(0.12*nis+0.34*sstep(0.22,0.75,nis)))*body+0.07*(1-body),Y=0,K=0;
  // Neuromelanin gathers at the pole away from the nucleus and round it, short of the outline.
  const lie=-turn*u/a+0.30*(vnoise(x/7.5,y/7.5,8752)-0.5)+0.22*(k-0.5),heap=has?sstep(0.62-1.05*load,0.92-1.05*load,lie+0.25)*sstep(rn+0.4,rn+2.2,f):0.45+0.55*sstep(-0.5,0.4,lie),
    m=heap*sstep(0.6,2.6,d);
  if(m>0){
    // coarse grains, red-brown at their edges
    let dot=0.72;
    if(g){voro(x,y,lc?1.55:1.75,0.95,8753);dot=mix(0.72,0.30+0.80*sstep(1.12,0.45,vF)*(0.55+0.65*h2(vI,vJ,8754)),g)}
    const s=m*(lc?0.52:0.92)*(0.35+0.65*load);
    Y=s*(0.55+1.15*dot);K=s*(0.10+0.95*dot);H*=1-0.55*m;E+=0.12*m
  }
  if(has){
    const e=aa(rn-f,px+0.15);
    if(e>0){ // a large pale nucleus with a prominent nucleolus
      const o=aa(1.95-hyp(p-1.1*(k-0.5),q+0.9*(k-0.4)),px+0.05)*det(px,1.2,4),r=f/rn;
      E=mix(E,0.24,e);H=mix(H,0.13+0.30*sstep(0.80,0.99,r)+g*0.13*sstep(0.1,0.7,nis)+1.75*o,e);Y*=1-e;K*=1-e
    }
  }
  if(immuneStain){Y*=1.6;K*=0.85;oMarker*=1-c}   // (the pigment stays brown beside the blue counterstain)
  oE=mix(oE,E,c);oH=mix(oH,H,c);oY=mix(oY,Y,c);oK=mix(oK,K,c);oR*=1-c;
  if(lewy)lewyInclusion(x,y,px,u+turn*0.26*a,v,lewy,c,n);
  return true
}
// The nucleus as a whole: place as snPlace gives it, lab the name of its neuropil.
let snOn=false;
function snBody(x,y,px,place,lab){
  const w=det(px,9,38),n=snFar(place,x,y),lost=lbMode?lewyLoss(x,y,place):0,keep=n*(1-lost);
  if(w>0&&px<60){
    // Smaller neurons without pigment are few, and most of them lie in the pars reticulata.
    let few=0;
    if(px<14&&place<1.6&&nearCell(x,y)&&h2(vI,vJ,8755)<0.34)few=snClear(ncX,ncY,13)?1:0;
    snOn=!few;cxNo=few?0:1;cxKp=place<1.6?0.3:0;cortexG(x,y,px,1200);snOn=false;cxNo=0;cxKp=1;
    if(gLab==='Cerebral cortex')gLab=lab;
    if(lost){lewyGliosis(x,y,px,lost,place);if(stainMode==='asyn')lewyThreads(x,y,px,place===3?0.55:0.06+0.28*(place-1))}
    if(snNeuron(x,y,px,w)&&w===1)return
  }else{cxKp=place<1.6?0.3:0;gmFar(1200);cxKp=1;oE+=gfE;oH+=gfH;gLab=lab;if(lost)oH+=0.030*lost}
  const v=(1-w)**1.3;
  oE+=SFE*keep*v;oH+=SFH*keep*v;oY+=SFY*keep*v+0.03*v*n*lost;oK+=SFK*keep*v+0.008*v*n*lost
}
function snPart(place){return place>1.5?'Pars compacta':'Pars reticulata'}
// The nigra of the coronal section.
function nigraC(x,y,px,d,o){
  // its edge frays into the white matter around it
  const n=vnoise(x/95,y/95,465)-0.3+0.7*d/0.3,fr=px>=30?c01(0.8+3.5*d):0;
  if(d>-0.3&&px<30&&(n>0||d>-0.012)&&snClear(x,y,0)){whiteM(x,y,px);return}
  if(px<CELL_PX&&d>-0.3&&abs(n)<0.25)cellEdge=true;
  const place=snPlace(x,y)||1,e=oE,h=oH,q=oY,k=oK;
  snBody(x,y,px,place,snPart(place));
  if(fr){oE=e+mix(oE-e,WME,fr);oH=h+mix(oH-h,WMH,fr);oY=q+(oY-q)*(1-fr);oK=k+(oK-k)*(1-fr);if(fr>0.5)gLab='White matter'}
}
