// ===== oligodendroglioma, IDH-mutant and 1p/19q-codeleted, CNS WHO grade 2 =====
// Round nuclei of one size lie in clear cells with thin borders, among fine capillaries that branch at sharp angles. In the cortex the tumor cells crowd
// round neurons (ogSat), beside vessels and under the pia. Cellularity changes from place to place (ogDense), some fields hold pools of mucin (ogPool),
// and calcium lies in laminated grains and larger plaques (ogCalc), most of it in and below the cortex.
const OGL='Oligodendroglioma · ',OSM=8,OSN=4+OSM*GC;
let ogS=null;   // the cells round each neuron: i, j, how many, and for each of them what gcT holds
function ogDense(x,y){
  const u=0.8*x+0.6*y,v=0.8*y-0.6*x;
  return sstep(0.20,0.84,0.60*vnoiseK(44,u/1500,v/1150,17340)+0.40*vnoiseK(45,v/390,u/340,17341)+0.26*(vnoise(u/104,v/117,17342)-0.5))
}
// The share of the places of the lattice that hold a tumor cell, before neighbors settle who stands.
function ogShare(x,y,dc,load){
  const d=load*(0.20+0.76*ogDense(x,y))*mix(0.46,1,sstep(2.2,3.0,dc));
  if(dc>2.4)return d;
  const g=pvFind(x,y);   // they gather under the pia and beside the vessels of the cortex
  return mn(0.92,d+load*(0.55*sstep(0.16,0.03,dc)+(g<60?0.5*sstep(44,9,g):0)))
}
// um inside a pool of mucin, negative outside
function ogWet(x,y,load){return sstep(0.58,0.76,vnoiseK(46,(0.9*x+0.44*y)/1350,(0.9*y-0.44*x)/1100,17343))*sstep(0.45,0.85,load)}   // how many pools a field has
function ogPool(x,y,load){
  const m=ogWet(x,y,load);
  if(m<=0)return -99;
  const X=x+5*speck(y/29,x/29),Y=y+5*speck(x/29+20,y/29);
  voro2(X,Y,41,0.84,17344);
  const a=h2(vI,vJ,17345),b=h2(wI,wJ,17345);
  return sMax(a<0.8*m?4+15*a*m-vF:-99,b<0.8*m?4+15*b*m-vF2:-99,4)
}
// ----- calcification -----
// How much calcium a field holds, 0 to 1. dc: mm below the pia.
function ogCa(x,y,dc,load){return dc<0.5||load<0.35?0:sstep(0.61,0.85,0.86*vnoiseK(47,(0.7*x-0.7*y)/2100,(0.7*y+0.7*x)/1500,17346)+0.14*vnoise(x/260,y/240,17347)+0.05*sstep(3.9,2.4,dc))*sstep(0.35,0.8,load)}
// Grains stand on a lattice, alone or two or three together. um inside the nearest (ocR: its radius, ocF: from its middle), and the plaques between them.
let ocR=0,ocF=0;
function ogGrain(x,y,dc,load,z){
  ocR=0;
  if(z<=0)return -99;
  voro2(x,y,58,0.86,17348);
  let best=-99;
  const near=(i,j,dx,dy)=>{
    const a=h2(i,j,17349);
    // (decided at the middle of the grain)
    if(a>=0.62*ogCa(x-dx,y-dy,dc,load))return;
    const n=1+(hi(i,j,17350)&3),big=3.4+12*h2(i,j,17351)**2;
    for(let m=0;m<n;m++){
      const t=TAU*h2(i,m,17352+j),r=m?big*(0.35+0.4*h2(j,m,17353)):big,l=m?big+0.55*r:0,f=hyp(dx-l*cos(t),dy-l*sin(t));
      if(r-f>best){best=r-f;ocR=r;ocF=f}}};
  near(vI,vJ,vDx,vDy);if(vF2<32)near(wI,wJ,wDx,wDy);
  return best
}
function ogPlaque(x,y,z){ // larger, uneven plaques in the deep cortex and beneath it
  return z<0.4?-99:58*(vnoise((0.8*x+0.6*y)/80,(0.8*y-0.6*x)/67,17354)-1.10+0.28*z)+26*(vnoise(x/21,y/19,17355)-0.5)+5*speck(x/5,y/5)
}
// ----- cells -----
function ogFree(x,y,r,dc,load){ // clear of capillaries, mucin and calcium by r?
  if(ogPool(x,y,load)>-r-0.6)return false;
  const ca=ogCa(x,y,dc,load);
  if(ca>0&&(ogGrain(x,y,dc,load,ca)>-r-1||ogPlaque(x,y,ca)>-r-2))return false;
  cnet(x,y);return cnD>r+0.8
}
function ogNucleus(T,k,x,y,r,z,q,R){
  const t=PI*q;
  T[k+3]=x;T[k+4]=y;T[k+5]=cos(t);T[k+6]=sin(t);T[k+7]=r;T[k+8]=r*(0.87+0.12*z);T[k+9]=R;T[k+10]=1.62+0.34*q;T[k+11]=z<0.34?0.76:0.60;T[k+12]=0
}
function ogSeed(i,j,k,x,y){
  const dc=cerDepth(x/1000,y/1000,S.cortex);
  if(dc<0.027)return;
  const load=glioLoad(x,y);
  if(load<0.004||h2(i,j,17360)>=ogShare(x,y,dc,load))return;
  const z=h2(i,j,17361),q=h2(i,j,17362),r=3.60+0.95*z;
  if(!glioRoom(x,y,r+0.7,dc,glioHost(load,dc))||!ogFree(x,y,r,dc,load))return;
  if(dc<2.95){ // and of the cells that cling to the nearest neuron
    voro(x,y,46,0.9,113);
    const s=ogSat(vI,vJ);
    for(let m=0,p=s+4;m<ogS[s+2];m++,p+=GC)if(hyp(x-ogS[p+3],y-ogS[p+4])<r+ogS[p+7]+1)return}
  ogNucleus(gcT,k,x,y,r,z,q,6.3+1.8*h2(i,j,17363));
  // A few are small gemistocytes, with a round pink body and the nucleus to one side.
  const g=h2(i,j,17364);if(g<0.045+0.10*sstep(0.55,0.75,vnoise(x/900,y/800,17365)))gcT[k+12]=2;
  gcT[k+2]=1
}
// The cells round one neuron. They lie whole within its cell of the lattice, so that the nearest neuron to any point has the say.
function ogSat(i,j){
  const s=((i&15)+16*(j&15))*OSN,A=ogS;
  if(A[s]===i&&A[s+1]===j)return s;
  A[s]=i;A[s+1]=j;A[s+2]=0;
  cxO=S.cortex;const a=cxSite(i,j);
  if(!a.reach)return s;
  const h=hi(i,j,113),X=(i+0.5+((h&65535)/65536-0.5)*0.9)*46,Y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*46,dc=cerDepth(X/1000,Y/1000,S.cortex),load=glioLoad(X,Y),few=glioHost(load,dc);
  if(load<0.05||h2(i,j,1162)>=few)return s;
  const want=floor(mn(OSM,(2.8+7*h2(i,j,17370))*sstep(0.08,0.55,load*(0.5+0.7*ogDense(X,Y)))+h2(i,j,17371))),turn=TAU*h2(i,j,17372);
  let n=0;
  for(let m=0;m<13&&n<want;m++){
    const z=h2(i*13+m,j,17373),q=h2(i*13+m,j,17374),r=3.55+0.85*z,t=turn+m*2.4+0.7*(q-0.5),c=cos(t),e=sin(t),
      // (an apical dendrite leaves no room on its side)
      tip=a.pyr&&c*a.x+e*a.y>0.62,l=(tip?0.94*a.reach:0.55*a.base+0.42*a.r)+r+0.6+1.6*q*q,x=X+l*c,y=Y+l*e,p=s+4+n*GC;
    voroB(x,y,46,0.9,113);
    if(vI!==i||vJ!==j||vB<r+0.7)continue;
    let ok=pvClear(x,y,r+1)&&cerDepth(x/1000,y/1000,S.cortex)>0.03;
    for(let k=0,w=s+4;k<n&&ok;k++,w+=GC)if(hyp(x-A[w+3],y-A[w+4])<r+A[w+7]+0.7)ok=false;
    if(!ok||!ogFree(x,y,r,dc,load))continue;
    ogNucleus(A,p,x,y,r,z,q,6.0+1.2*q);A[p+13]=h2(i*13+m,j,17375);n++
  }
  A[s+2]=n;return s
}
// ----- the tissue -----
function oligoTissue(x,y,px,d,o){
  const dc=cerDepth(x/1000,y/1000,o),load=dc<0.018?0:glioLoad(x,y);
  if(load<0.004){cerebrumT(x,y,px,d,o);return}
  glioOpen();
  const few=glioHost(load,dc),white=sstep(2.3,3.1,dc);
  natGround(px,few);cerebrumT(x,y,px,d,o);
  const left=natShare(px,few),cell=px<6?c01(mx(cxCov,wmIn)):0,D=ogShare(x,y,dc,load),near=det(px,4.5,8),lab=gLab;
  // What the fibers of the white matter give way to is pink as well, but paler and finer.
  oE=mix(mix(0.335,0.385,white)+glioFelt(x,y,px),oE,left);oH=mix(0.022,oH,left);
  if(load>0.07)gLab=cell>0.5?lab:OGL+(dc<2.75?'infiltrated cortex':load<0.55?'infiltrated white matter':'tumor');
  if(gliStain===3){gliKeep(px);gliSet=1}
  else if(gliStain===2)oMarker=load*D*(0.16+(px<4?0.5*glioFelt(x,y,px):0));   // (their finest processes, between the cells)
  else if(gliStain===1&&px>=6)oMarker*=few;
  if(near<1)ogFar(x,y,px,D,load,dc,1-near);
  if(!near)return;
  const e0=oE,h0=oH,r0=oR,m0=oMarker;
  ogNear(x,y,px,dc,load,cell);
  if(near<1){oE=mix(e0,oE,near);oH=mix(h0,oH,near);oR=mix(r0,oR,near);oMarker=mix(m0,oMarker,near)}
}
// Share of a pixel that nuclei (ogN) and the clear bodies around them (ogB) take, for a share D of places taken (measured). In the cortex the cells round the
// neurons come on top.
let ogN=0,ogB=0;
function ogCover(x,y,px,D,load,dc,wet,pool){
  const s=(0.02+0.47*D)*sstep(0,0.06,load),n=s*7.83e-3+(dc<2.7?9e-4*sstep(0.1,0.7,load)*sstep(0.2,0.4,dc):0);
  // (a pool has no cells in it. wet: how many pools there are, pool: um inside the nearest)
  glioFar(x,y,px,n,s,48.5,162,gliStain===2?0.60:gliStain===3?0.69:stainMode==='p53'?0.037:stainMode==='ki67'?0.023:0,1-0.31*wet**2.2,pool>-4-px?1-aa(pool+4,px):1);
  ogN=gdN;ogB=1-exp(-162*mix(n,gdN/48.5,0.45))}
function ogFar(x,y,px,D,load,dc,w){
  const wet=ogWet(x,y,load),pool=wet>0&&px<40?ogPool(x,y,load):-99,sharp=det(px,16,40);
  ogCover(x,y,px,D,load,dc,wet,pool);
  const n=ogN,ca=ogCa(x,y,dc,load);
  // (a pool is as wide as a few pixels at the most)
  if(wet>0){const c=w*mix(0.17*wet**2.2,pool>-px?aa(pool,px):0,sharp);oE=mix(oE,0.055,c);oH=mix(oH,0.055,c);oMarker*=1-c}
  lightMix(oE,oH,0.17,0.015,c01(ogB-ogN));lightMix(hepE,hepH,0.30,1.20*gdH,n);
  oE=mix(oE,hepE-0.026*load,w);oH=mix(oH,hepH+0.010*load,w);
  if(ca>0){const c=w*(0.035*ca+(px<60?aa(ogPlaque(x,y,ca),px):0.085*sstep(0.5,1,ca)));lightMix(oE,oH,0.32,1.75,mn(1,c));oE=hepE;oH=hepH}
  if(gliStain===1)oMarker=oMarker*(1-w*ogB)+w*0.24*ogN;   // (small gemistocytes among the clear cells)
  else if(gliStain===2)oMarker=oMarker*(1-w*ogB)+w*gdM;
  else if(gdM)oMarker+=w*gdM
}
function ogNear(x,y,px,dc,load,cell){
  const T=gcT,P=GCP[1],I=floor(x/P),J=floor(y/P),fine=det(px,0.9,3.6);
  const pool=ogPool(x,y,load);
  if(pool>-px){ // faintly blue mucin
    if(cellTry&&pool>0)cellSeen=false;
    const c=aa(pool,px)*(1-cell);oE=mix(oE,0.055+0.02*speck(x/7,y/7),c);oH=mix(oH,0.055+0.02*speck(x/17,y/15),c);oMarker*=1-c;if(c>0.5)gLab=OGL+'mucin'}
  let a=1e9,b=1e9,A=null,k=0;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const q=gcCell(i,j);if(T[q+2]!==2)continue;
    const f=ogBody(x-T[q+3],y-T[q+4],T,q);if(f<a){b=a;a=f;A=T;k=q}else if(f<b)b=f}
  if(dc<2.95){
    // (the body of a cell may reach over into the lattice cell of the next neuron)
    voro2(x,y,46,0.9,113);const i2=wI,j2=wJ,near2=vF2-vF<16;
    for(let t=0,s=ogSat(vI,vJ);t<2;t++){
    if(t){if(!near2)break;s=ogSat(i2,j2)}
    for(let m=0,q=s+4;m<ogS[s+2];m++,q+=GC){const f=ogBody(x-ogS[q+3],y-ogS[q+4],ogS,q);if(f<a){b=a;a=f;A=ogS;k=q}else if(f<b)b=f}}}
  if(A&&a<px)ogCell(x,y,px,A,k,a,b,cell,fine);
  cnet(x,y);if(cnD<px)cnDraw(px,OGL+'branching capillary');
  const ca=ogCa(x,y,dc,load);
  if(ca<=0)return;
  const g=ogGrain(x,y,dc,load,ca),p=ogPlaque(x,y,ca);
  if(g>-px||p>-px){
    const c=aa(mx(g,p),px),r=g>=p;if(cellTry&&c>0.5)cellSeen=false;
    oE=mix(oE,0.34,c);oH=mix(oH,r?1.35+0.62*sin(ocF*TAU/2.7)*det(px,0.7,2.2)+0.5*sstep(0.35,0,ocF/ocR):1.5+0.5*speck(x/2.1,y/2.1)*fine+0.35*speck(x/7,y/7),c);oR*=1-c;oMarker*=1-c;
    if(c>0.5)gLab=OGL+'calcification'}
}
// um outside the outline of a body, which is not quite round
function ogBody(dx,dy,A,k){const c=A[k+5],s=A[k+6],u=dx*c+dy*s,v=dy*c-dx*s;return hyp(u*(0.94+0.05*A[k+13]),v*1.05+0.018*u*u*(A[k+13]-0.5))-A[k+9]}
// One cell. a, b: um outside the outlines of the nearest and the second nearest body (negative within).
function ogCell(x,y,px,A,k,a,b,cell,fine){
  const c=aa(-a,px)*(1-cell),dx=x-A[k+3],dy=y-A[k+4],u=dx*A[k+5]+dy*A[k+6],v=dy*A[k+5]-dx*A[k+6],mini=A[k+12]===2,
    rim=fine*line(mx(0,mn(-a,(b-a)/2)),0.36,px),n=nucl(u,v,A[k+7],A[k+8],1,0,px,A[k+10]*(0.88+0.12*det(px,0.45,1.5)),A[k+11]),m=nM;
  if(c>0){
    const q=mini?aa(5.6-hyp(u-2.3,v*1.05)+0.3*speck(x/3,y/3),px):0,wisp=0.13*fine*mx(0,speck(x/3.3,y/3.3))*sstep(A[k+9],A[k+7],hyp(dx,dy));
    oE=mix(oE,mix(mix(0.135,0.10+wisp,fine)+0.30*rim,0.70,q),c);oH=mix(oH,mix(0.012+0.05*rim,0.05,q),c);oR*=1-c;
    if(c>0.5)gLab=OGL+(mini&&q>0.5?'minigemistocyte':'tumor cell')}
  if(m>0){oE=mix(oE,0.30,m);oH=oH*(1-m)+n;oR*=1-m;if(m>0.5)gLab=OGL+'tumor cell'}
  ogMark(px,A,k,u,v,c,m,mini)
}
// ----- stains -----
function ogMark(px,A,k,u,v,c,m,mini){
  if(!gliStain&&stainMode!=='p53'&&stainMode!=='ki67')return;
  const t=gliStain===1||gliStain>5?0:glioTint(A[k+3],A[k+4],A[k+13]);
  // The mutant protein lies in the cytoplasm, unevenly, and fades where the cell ends. Less of it is in the nucleus.
  if(gliStain===2){const r=hyp(u,v),R=A[k+9],g=det(px,0.9,3.5),rough=g*(0.9*speck(gX/3.1,gY/3.1)+0.5*speck(gX/1.5,gY/1.5));
    oMarker=mix(oMarker,t*(1-0.24*m)*(1+0.16*rough),mx(c*(0.40+0.60*sstep(R+0.3,R-2.3,r+0.8*rough))*(1.06-0.10*g),m))}
  else if(gliStain===1)oMarker=mini?mix(oMarker,0.82*(1-m),c):oMarker*(1-mx(c,m));
  else if(gliStain>5)gliProbe(floor(A[k+3]*4),floor(A[k+4]*4),u,v,A[k+7],A[k+8],m,px,true);
  else{oMarker=mix(oMarker*(1-c),t,m);if(m>0)gliHide(t)}
}
