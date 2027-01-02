// ===== glia, and the stains of the brain and its gliomas =====
// The small nuclei of normal brain belong to several kinds of cell. Most are oligodendrocytes, round and dark, in white matter with a pale halo. In each
// block of four by four places of a lattice one is an astrocyte, whose nucleus is larger, paler and oval. A few are microglia, thin dark rods, and in the
// white matter a few are capillaries. Each takes a place that a glial cell has anyway, so whatever looks for room among the normal cells (nativeClear)
// need not know about them. Lattice 0 is that of the white matter (whiteM), lattice 1 that of the gray (cortexG).
//   GFAP        astrocytes with all their processes, which H&E does not show, the felt of them under the pia and round the vessels, and the radial fibers
//               of the cerebellum
//   ATRX        every normal nucleus
//   IDH1 R132H, BRAF V600E, TTF-1   nothing in normal brain
//   1p and 19q probes   two signals of each color in a normal nucleus
// The tumors add their own cells to all of these. gliStain: which one is on, 0 for anything else.
const GLS=['gfap','idh1','atrx','braf-v600e','ttf1','1p-fish','19q-fish'];
let gliStain=0,gliCoat=0;   // (gliCoat: 1 for CD34 and 2 for reticulin, which show the normal vessels)
const GLN=['Oligodendrocyte','Astrocyte','Microglial cell','Capillary'];   // their names, by the kind that gliKind gives
const gliSize=[17,24],gliB=new Int32Array(1024*4).fill(1e9);
// Where the astrocyte of block (I,J) stands in it, 0 to 15, or -1 for none.
function gliPick(I,J,L){
  const k=((I*31+J*577+L*337)&1023)*4,B=gliB;
  if(B[k]===I&&B[k+1]===J&&B[k+2]===L)return B[k+3];
  let s=-1;
  const h=hi(I,J,17200+L);
  for(let n=0;n<7&&s<0;n++){
    const a=(h>>>4*n)&3,b=(h>>>4*n+2)&3,i=4*I+a,j=4*J+b;
    if(h2(i,j,L?120:118)<(L?0.3:0.4)&&cellInr(i,j,gliSize[L],0.9,L?116:117)>4.1)s=a+4*b}
  B[k]=I;B[k+1]=J;B[k+2]=L;B[k+3]=s;return s
}
// 0 an oligodendrocyte, 1 an astrocyte, 2 a microglial cell, 3 a capillary
function gliKind(i,j,L){
  if(gliPick(i>>2,j>>2,L)===(i&3)+4*(j&3))return 1;
  const z=h2(i,j,17202);
  return z<(L?0.11:0.06)?cellInr(i,j,gliSize[L],0.9,L?116:117)>4.3?2:0:!L&&z>0.985&&cellInr(i,j,17,0.9,117)>4.5?3:0
}
// The nucleus of such a cell: its half axes, direction, stain and paleness.
let gqA=0,gqB=0,gqC=1,gqS=0,gqD=0,gqV=0;
function gliShape(k,i,j,r){
  if(!k){gqA=r;gqB=0.92*r;gqC=1;gqS=0;gqD=2;gqV=0.15;return}
  const a=PI*h2(i,j,17203),z=h2(i,j,17204);gqC=cos(a);gqS=sin(a);
  if(k===1){gqA=3.35+0.5*z;gqB=gqA*(0.76+0.14*h2(j,i,17204));gqD=1.62;gqV=0.74}
  else{gqA=3.9+0.5*z;gqB=1.05+0.25*h2(j,i,17204);gqD=2.25;gqV=0.1}
}
// A cell of the white matter other than an oligodendrocyte. Leaves the share of the pixel it takes in gqIn, and its stain.
let gqIn=0,gqE=0,gqH=0;
function gliWhite(k,i,j,px){
  const dx=vDx,dy=vDy;
  if(k===3){gliCapillary(dx,dy,i,j,px,4.4);return}
  gliShape(k,i,j,0);
  gqH=nucl(dx,dy,gqA,gqB,gqC,gqS,px,gqD,gqV);gqIn=nM;gqE=0.36;
  if(gliStain>5)gliProbe(i,j,dx*gqC+dy*gqS,dy*gqC-dx*gqS,gqA,gqB,nM,px,false)
}
// A capillary cut across or aslant, R um across the long way: lumen, a thin wall and in half of them the nucleus of an endothelial cell.
function gliCapillary(dx,dy,i,j,px,R){
  const a=TAU*h2(i,j,17205),z=h2(i,j,17206),c=cos(a),s=sin(a),u=dx*c+dy*s,v=(dy*c-dx*s)/(0.72+0.28*z),f=hyp(u,v),fine=det(px,1.2,5);
  gqIn=aa(R-f,px);gqE=0.5;gqH=0.12;
  if(gqIn<=0)return;
  if(gliCoat)gliWall(px,f-R+1.15,R-f,gqIn,0);
  const open=aa(R-1.15-f,px);
  gqE=mix(0.52,0.05,open);gqH=mix(0.16,0,open);
  if(h2(i,j,143)<0.5)oR+=1.2*open*redFree(dx,dy,px,mn(2.9,R-1.6),hi(i,j,144));
  if(fine&&h2(j,i,17206)<0.56){ // it lies along the wall and bulges a little into the lumen
    const t=atan2(v,u),h=nucl(f-R+1.25,R*t,1.15,2.9,1,0,px,1.9,0.2)*fine;
    if(h>0){gqE=mix(gqE,0.34,nM*fine);gqH=mx(gqH,h);oR*=1-nM*fine}}
}
// ----- 1p and 19q -----
// Two probes on nuclei counterstained with DAPI, as for HER2. Red marks the arm in question (1p36 or 19q13) and green the other arm of the same chromosome
// (1q25 or 19p13). A section holds only a part of each nucleus, so some show one pair. lost: one copy of the arm is gone. (U,V): the offset from the middle of
// the nucleus along its half axes a and b, m: how far the point lies in it.
function gliProbe(i,j,U,V,a,b,m,px,lost){
  if(px>=2.4||m<=0)return;
  const g=m*det(px,0.44,2.4),sd=17210+(gliStain===7?40:0),n=h2(i,j,sd)<0.17?1:2,gone=lost?h2(i,j,sd+1)<0.5?0:1:-1;
  let red=0,green=0;
  for(let k=0;k<n;k++){
    const t=TAU*(h2(i,j,sd+2)+0.5*k+0.16*(h2(i,j,sd+4+k)-0.5)),r=0.3+0.26*h2(i,j,sd+6+k),x=a*r*cos(t),y=b*r*sin(t),
      s=TAU*h2(i,j,sd+8+k),l=0.34+0.5*h2(i,j,sd+10+k),c=l*cos(s),e=l*sin(s);
    green+=wdSpot(U-x-c,V-y-e,px);
    if(k!==gone||n===1&&h2(i,j,sd+12)<0.5)red+=wdSpot(U-x+c,V-y+e,px)
  }
  wdLight.red=mx(wdLight.red,g*red);wdLight.green=mx(wdLight.green,g*green)
}
// ----- GFAP -----
// The astrocytes near a point, kept by block: the block and its lattice, the middle, a direction, whether there is one, its own number, its place in the
// lattice, and the half axes and direction of its nucleus with the room that it has.
const gliT=new Float64Array(512*15).fill(1e9),GLA=17290;
function gliStar(I,J,L){
  const k=((I*13+J*211+L*97)&511)*15,T=gliT;
  if(T[k]===I&&T[k+1]===J&&T[k+2]===L)return k;
  const s=gliPick(I,J,L);
  T[k]=I;T[k+1]=J;T[k+2]=L;T[k+6]=0;
  if(s>=0){
    const i=4*I+(s&3),j=4*J+(s>>2),h=hi(i,j,L?116:117),S=gliSize[L];
    T[k+3]=(i+0.5+((h&65535)/65536-0.5)*0.9)*S;T[k+4]=(j+0.5+((h>>>16)/65536-0.5)*0.9)*S;T[k+5]=TAU*h2(i,j,17240);T[k+6]=1;T[k+7]=h2(i,j,L?120:118)/(L?0.3:0.4);
    gliShape(1,i,j,0);T[k+8]=i;T[k+9]=j;T[k+10]=gqA;T[k+11]=gqB;T[k+12]=gqC;T[k+13]=gqS;T[k+14]=cellInr(i,j,S,0.9,L?116:117)}
  return k
}
// Does the astrocyte of this record stand? Its processes reach into places where fewer normal cells are left, or none, so this is asked once, at its nucleus
// (whiteM and cortexG answer with gliHere).
function gliStands(k,x,y,L){
  const T=gliT,r=T[k+14];
  return cellAsk(T[k+8],T[k+9],GLA+L,x-T[k+3],y-T[k+4],L?mn(T[k+10],r):mn(4.6,r),L?mn(T[k+11],r):mn(4.6,r),L?T[k+12]:1,L?T[k+13]:0)
}
function gliHere(i,j,dx,dy,L){if(cellTry&&gliStain===1)cellAsk(i,j,GLA+L,dx,dy,3,3,1,0)}
// One star-shaped cell at (dx,dy) from its middle: a body and five to eight branching processes up to `long` um. sd: its own seed, k: its record.
function gliArms(dx,dy,px,k,sd,long,wide){
  const r=hyp(dx,dy),T=gliT;
  if(r>long+1)return 0;
  const n=5+(sd&3),t=(atan2(dy,dx)-T[k+5])/TAU*n,e0=r-4.5-0.7*cos(t*TAU/n*2+sd);let m=0.84*aa(-e0,px);
  for(let q=floor(t-0.5);q<=floor(t-0.5)+1;q++){
    const z=hi((q%n+n)%n,sd,17241),a=(z&255)/255,b=(z>>>8&255)/255,L=long*(0.5+0.5*(z>>>16&255)/255),e=r/L;
    if(e>=1)continue;
    // Each bends its own way, and every second one forks.
    let s=r*sin((t-q-0.5-0.5*(a-0.5))*TAU/n-0.75*(b-0.5)*e-0.05*sin(r/3.1+6*b));
    if(z>>>24&1&&e>0.34)s=abs(s)-0.30*(r-0.34*L);
    m=mx(m,line(abs(s),wide*(0.7+0.8*a)*(1.25-0.85*e),px)*(0.97-0.5*e))
  }
  // (the nucleus stays blue)
  return r<5+px?m*(1-0.86*aa((1-hyp((dx*T[k+12]+dy*T[k+13])/T[k+10],(dy*T[k+12]-dx*T[k+13])/T[k+11]))*T[k+11]-0.3,px)):m
}
// Fine fibers cut short, in every direction, one to a place of a lattice. size: um between places, long: half the length of the longest, wide: half the width.
// Some lie deeper in the section and are paler. T keeps those drawn lately: the place, the middle, the direction, half the length, the bend and the stain.
function gliFine(size,long,wide,seed){return {size,long,wide,seed,far:Math.ceil(long/size),T:null}}
const GS_WHITE=gliFine(8.5,12.8,0.46,17260),GS_GRAY=gliFine(17,14,0.36,17261),GS_GRAIN=gliFine(11,10.8,0.42,17270);
function gliFree(){GS_WHITE.T=GS_GRAY.T=GS_GRAIN.T=null}   // (each is made again when it is asked for)
function gliStrandAt(o,i,j,k){
  const h=hi(i,j,o.seed),z=hi(i,j,o.seed+1),T=o.T,t=(h>>>20)/4096*PI,L=o.long*(0.45+0.55*(z&255)/255);
  T[k]=i;T[k+1]=j;T[k+2]=(i+(h&1023)/1023)*o.size;T[k+3]=(j+(h>>>10&1023)/1023)*o.size;T[k+4]=cos(t);T[k+5]=sin(t);
  T[k+6]=L;T[k+7]=((z>>>8&255)/255-0.5)*0.5/L;T[k+8]=0.35+0.65*(z>>>16&255)/255
}
function gliStrands(x,y,px,o){ // how much of the pixel they cover
  const T=o.T||(o.T=new Float64Array(1024*9).fill(NaN)),a=floor(x/o.size),b=floor(y/o.size),f=o.far,w=o.wide;let m=0;
  for(let j=b-f;j<=b+f;j++)for(let i=a-f;i<=a+f;i++){
    const k=((i&127)+128*(j&7))*9;
    if(T[k]!==i||T[k+1]!==j)gliStrandAt(o,i,j,k);
    const dx=x-T[k+2],dy=y-T[k+3],u=abs(dx*T[k+4]+dy*T[k+5])/T[k+6];
    if(u>1)continue;
    const v=abs(dy*T[k+4]-dx*T[k+5]-T[k+7]*(u*T[k+6])**2);
    if(v<w+px)m=mx(m,line(v,w*(1-0.5*u),px)*T[k+8]*(u>0.8?sstep(1,0.8,u):1))
  }
  return m
}
const GFW=0.128,GFC=0.021;   // white and gray matter on GFAP from far off (measured)
// The processes of the astrocytes round a point, of white and of gray matter alike, as they reach across the border between the two. Where the tissue has been
// pushed aside (x is then not gX) only those of its own lattice L count, each by the share few that is left.
function gliStars(x,y,px,L,few,deep){
  const T=gliT,reach=38.7;let s=0;
  for(let l=0;l<2;l++){
    const S=4*gliSize[l],I1=floor((x+reach)/S),J1=floor((y+reach)/S);
    for(let J=floor((y-reach)/S);J<=J1;J++)for(let I=floor((x-reach)/S);I<=I1;I++){
      const k=gliStar(I,J,l);
      if(!T[k+6])continue;
      const dx=x-T[k+3],dy=y-T[k+4];
      if(dx*dx+dy*dy>1500||(x===gX?!gliStands(k,x,y,l):l!==L||T[k+7]>=few))continue;
      // In the gray matter many take up little of the stain, except near the surface.
      const z=h2(I,J,17242+l),y0=!l||(L&&abs(deep-230)<42?1000*cerDepth(T[k+3]/1000,T[k+4]/1000,cxO):deep)<230?1:z<0.45?0:0.5+0.5*z;
      if(y0)s=mx(s,y0*gliArms(dx,dy,px,k,hi(I,J,17244+l)>>>7,l?25+9*z:23+13*z,l?0.62:0.78))
    }
  }
  return s
}
// What GFAP shows here. few: the share of the astrocytes that are left, deep: um below the pia (gray matter only).
let gliOff=false;   // (set where a tumor leaves nothing of it to see)
function gliFibers(x,y,px,L,few,deep){
  if(cellTry||gliOff)return 0;
  const near=det(px,1.6,5),far=det(px,10,28),felt=L&&deep<60?0.86*sstep(26,3,deep)+0.25*sstep(60,10,deep):0;let m=L?GFC:GFW*few;
  if(far){
    let c=0;
    if(near<1){ // (from farther off a cell is a smudge as large as its body and the roots of its processes)
      const S=4*gliSize[L],I=floor(x/S),J=floor(y/S),T=gliT;
      for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
        const k=gliStar(I+a,J+b,L);
        if(!T[k+6]||T[k+7]>=few)continue;
        const z=h2(I+a,J+b,17242+L),y0=!L||deep<230?1:z<0.45?0:0.5+0.5*z;
        if(y0)c+=y0*discShare(hyp(x-T[k+3],y-T[k+4]),8.5,px)
      }
    }
    const s=near?gliStars(x,y,px,L,few,deep):0,web=det(px,1.1,4),mean=L?0.013:0.095*few;
    m=mix(m,mx(mix(mn(0.7,mean+(L?0.36:0.42)*c),s,near),web?mix(mean,(L?0.34:0.62*few)*gliStrands(x,y,px,L?GS_GRAY:GS_WHITE)+(L?0.008:0.035),web):0),far)
  }
  return mx(m,felt*(0.82+0.18*speck(x/2.2,y/2.2)))
}
// A vessel of the cortex (n, t, u as in pvDraw, g um outside its wall), which takes the share k of the pixel. No marker of the brain or of a tumor shows in
// it. Its nuclei have ATRX. On GFAP the feet of astrocytes close round its space.
function gliVessel(px,g,n,t,u,k){
  if(gliStain!==1){
    oMarker*=1-k;
    if(gliStain===3&&gliSet)oMarker=mx(oMarker,k*gliNuclei(px));
    if(gliCoat)gliWall(px,pvWall+g,-g,k,t+u);
    return}
  const q=g-pvEdge(n,t,u);
  oMarker=q<0?oMarker*(1-aa(-q,px)):mx(oMarker,px<8?0.85*line(abs(q-0.9),1.0,px)*det(px,2.5,8):0)
}
// The wall of a normal vessel on CD34, which marks the lining, or on reticulin, whose fibers lie in and round the wall. inn: um from the lumen into the wall,
// out: um from its outer face inwards, c: the share of the pixel that the vessel takes, s: a place along it.
function gliWall(px,inn,out,c,s){
  if(inn<-px-1||out<-px)return;
  oMarker=mx(oMarker,c*(gliCoat===1?0.85*line(abs(inn-0.55),0.75,px):
    mx(0.8*line(abs(out-0.8),0.6,px),inn+out>4?aa(inn,px)*aa(out,px)*mix(0.30,0.85*sstep(0.50,0.72,vnoise(out/1.7,s/38,17254)),det(px,0.8,3)):0)))
}
// The radial fibers of the cerebellum run from the Purkinje cells to the pia. The section holds a piece of each, one to a place of a lattice: where its middle
// is, its direction, half its length and half its width, and how dark it is. The direction is that of the slope at the middle, so a piece is straight wherever
// the surface bends. um: depth below the pia.
const GRS=12.2,gliR=new Float64Array(1024*9).fill(1e9);let gliRo=null;
function gliRay(i,j,o){
  const k=((i&127)+128*(j&7))*9,T=gliR;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17250),x=(i+(h&65535)/65536)*GRS,y=(j+(h>>>16)/65536)*GRS,e=18,a=cblUm(x+e,y,o)-cblUm(x-e,y,o),b=cblUm(x,y+e,o)-cblUm(x,y-e,o),t=atan2(b,a)+0.05*(h2(i,j,17251)-0.5);
  T[k]=i;T[k+1]=j;T[k+2]=x;T[k+3]=y;T[k+4]=cos(t);T[k+5]=sin(t);T[k+6]=19+16*h2(i,j,17252);T[k+7]=0.30+0.34*h2(i,j,17253);T[k+8]=0.42+0.50*h2(j,i,17252);return k
}
function gliRadial(x,y,px,um,o){
  if(um>=640)return;
  if(um>303){
    // (between the granule cells, where the processes of astrocytes of the white matter still reach)
    if(um<612)oMarker=mx(oMarker,mix(0.10,0.035+0.5*gliStrands(x,y,px,GS_GRAIN),det(px,1.1,4)));
    if(um>565&&px<5&&!cellTry)oMarker=mx(oMarker,det(px,1.6,5)*gliStars(x,y,px,0,0,1e3));
    return}
  const w=det(px,1.3,4.5);let m=0;
  if(w){
    if(gliRo!==o.pia){gliRo=o.pia;gliR.fill(1e9)}
    const I=floor(x/GRS),J=floor(y/GRS),T=gliR;
    for(let j=J-3;j<=J+3;j++)for(let i=I-3;i<=I+3;i++){
      const k=gliRay(i,j,o),dx=x-T[k+2],dy=y-T[k+3],v=abs(dy*T[k+4]-dx*T[k+5]);
      if(v>1+px)continue;
      const u=abs(dx*T[k+4]+dy*T[k+5])/T[k+6];
      if(u<1)m=mx(m,T[k+8]*sstep(1,0.7,u)*line(v,T[k+7],px))}
  }
  oMarker=mx(oMarker,mx(mix(GFM,0.045+m,w)*(1-0.7*sstep(262,303,um)),0.8*sstep(9,2,um)))
}
const GFM=0.196;   // the molecular layer from far off (measured)
// ----- nuclei that stain, and what the stains do elsewhere in the brain -----
// Brown where the tissue has a nucleus, in proportion to its blue.
function gliNuclei(px){return 0.86*mix(c01(0.66*oH),sstep(0.3,1.15,oH),det(px,1.2,4))}
function gliKeep(px){oMarker=mx(oMarker,gliNuclei(px));gliHide(mix(0.74,oMarker,det(px,1.2,4)))}
// Brown covers most of the blue of a nucleus (immuneColor). Where nuclei take only a part of the pixel, this has to hold for that part. t: the marker in them.
function gliHide(t){if(nuclearStain)oH*=(1-0.78*mn(1,t))/(1-0.78*mn(1,oMarker))}
// Organs that have ATRX modeled in their nuclei, apart from what a tumor settles for itself (gliSet).
const gliOrgs=new Set(['Cerebrum','Cerebellum','Brainstem','Meninges','Corpus callosum','Septum pellucidum','Fornix','Lateral ventricle','Third ventricle','Caudate nucleus','Thalamus',
  'Putamen','Globus pallidus','Claustrum','Internal capsule','Hippocampus','Choroid plexus','Tela choroidea','Dentate nucleus','Fimbria','Hypothalamus','Middle cerebral artery']);
let gliSet=0;
function gliAround(px){
  if(gliStain===3&&!gliSet&&gliOrgs.has(gOrg))gliKeep(px);
  // (the collagen of the pia and of the strands in the subarachnoid space)
  if(gliCoat===2&&(gLab==='Pia mater'||gLab==='Arachnoid trabecula'))oMarker=mx(oMarker,0.85*c01(oE*1.3)*(1-0.9*c01(oH)));
  gliSet=0
}
