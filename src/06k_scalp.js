// ===== the scalp: the outline of the head over the skull =====
// The first outlines of the head lay so close to the skull that the skin touched the bone, and behind the vertex they ran inside it. Here they are moved
// out to the thickness of a scalp: about 4.5 mm at the vertex of the coronal section, 5 mm at that of the sagittal one, 5.5 mm at the front, and 6 mm at
// the side and the back. (Forensic tables of soft tissue give 5.0 mm at the vertex, 5.5 mm at the glabella and 6.0 mm at the back of the head.)
// How far each point moves, in mm, for every 10 mm of skin. The coronal skin within 10 mm of the vertex stays where it was, with all that is shown there.
const SCC=radS([0,0.3,1.2,2.9,4.2,4.6,4.35,3.75,3.3,3,2.75,2.4,1.4,0.35,0]),   // coronal, on each side: from 10 to 150 mm from the vertex
  SCS=radS([0,0.05,0.22,0.7,1.95,3.55,4.95,5.9,6.9,7.9,8.8,9.3,9.3,9.35,9.4,9.1,7.9,6.1,4.5,3.2,2.3,2.2,2.85,3.7,4.15,4.15,3.4,2.55,1.6,0.85,0.3,0.1,0]);   // sagittal: from 200 mm behind the vertex to 120 mm in front of it
// Point i of the outline Q moved out by d. w: 1 if the outline runs clockwise on the slide, else -1.
function pushOut(Q,i,d,w){
  const n=Q.length/2,a=(i+n-1)%n*2,b=(i+1)%n*2,x=Q[b]-Q[a],y=Q[b+1]-Q[a+1],l=hyp(x,y);return [Q[2*i]+w*y/l*d,Q[2*i+1]-w*x/l*d]
}
// The coronal outline, which runs from the vertex down the right side of the slide and is its own mirror image (see widenArms).
function fitScalp(P1,P,m1){
  const n=m1.length,Q=P1.slice();
  for(let i=1,c=0;c<150;i++){
    c+=hyp(Q[2*i]-Q[2*i-2],Q[2*i+1]-Q[2*i-1]);const d=SCC((c-10)/140);if(d<=0)continue;
    const [x,y]=pushOut(Q,i,d,1),j=n-i;P1[2*i]=P[2*i]=x;P1[2*j]=P[2*j]=-x;P1[2*i+1]=P[2*i+1]=P1[2*j+1]=P[2*j+1]=y;m1[i]=m1[j]=1}
}
// The sagittal outline, which runs from the vertex down the face. The grid keeps its place, so that the skin beyond the head stays exactly as it was.
function fitVault(P0,band,h){
  const n=P0.length/2,C=polyCount(P0),P=P0.slice(),mv=new Uint8Array(n);let x0=1e9,y0=1e9;
  for(let i=0;i<n;i++){
    x0=mn(x0,P0[2*i]);y0=mn(y0,P0[2*i+1]);
    const d=SCS(((C[i]>C[n]/2?C[i]-C[n]:C[i])+200)/320);if(d>0){[P[2*i],P[2*i+1]]=pushOut(P0,i,d,-1);mv[i]=1}}
  const {cnt,cst}=keepCount(C,P,mv),sh=mkShape(P,band,h,true,[x0-band-2*h,y0-band-2*h],cnt,C[n],cst);sh.cum=cnt;return sh
}
// ----- its layers -----
// Under the fat of the scalp lie the galea aponeurotica, a layer of loose tissue in which the scalp slides, and the pericranium. At the forehead the galea
// takes the frontalis between its sheets, and behind it ends on the muscles of the neck. At the side the temporalis lies on the bone, under its own fascia.
// All of it is measured from the outer table of the skull (S.tabC, S.tabS), which is this outline of the cranial cavity 7.4 mm further out.
function scalpTable(cav,w){
  const Q=cav.poly,n=Q.length/2,P=new Array(2*n);for(let i=0;i<n;i++)[P[2*i],P[2*i+1]]=pushOut(Q,i,7.4,w);
  return mkShape(P,7.2,1,true)
}
function scalpZone(X,Y){return gPl?X<0?Y<91&&X>-99:Y<127&&X>0:Y<104&&abs(X)<84}
// The layers at a place (mm), from the bone out, in um: the pericranium (slP), the temporalis (slM) and its fascia (slF), the loose layer (slL), the deep
// sheet of the galea under a muscle (slD), the frontalis or a muscle of the neck (slN), and the galea (slG). slK: where the fat begins.
// b and dep: um from the bone and below the surface; ft: how deep the fat goes in the wall of the rest of the body, which takes over beyond the scalp.
let slP=0,slM=0,slF=0,slL=0,slD=0,slN=0,slG=0,slK=0;
function scalpAt(X,Y,b,dep,ft){
  const n=vnoise(X/7.1,Y/7.1,2810)-0.5,m=vnoise(X/3.3,Y/3.3,2811)-0.5;let e,q;   // (e: how far the layers under the muscle have run out; q: how far the fat ends as elsewhere)
  slM=slF=slN=0;
  if(gPl){
    e=X<0?sstep(66,90,Y):sstep(104,126,Y);q=X<0?sstep(30,60,Y):e;
    slL=(270+110*n+60*m)*(1-e);slG=mix(560+150*n-60*m,WFW,q);slD=60*(1-e)*sstep(0.05,0.3,q)
  }else{
    const s=sstep(18,62,abs(X)),t=sstep(56,86,Y);e=q=sstep(88,104,Y);
    slL=(mix(170,300,s)+90*n+50*m)*(1-e);slG=mix(mix(400,600,s)+110*n-50*m,WFW,mx(e,0.4*t));slM=1000*t;slF=130*t*(1-e);slD=0
  }
  slP=52*(1-e);
  const own=slP+slM+slF+slL+slD+slG;slK=mix(own,b+dep-2300-ft,q);
  if(gPl)slN=mx(0,slK-own);else slM=mx(0,slM+slK-own)
}
function scalpBone(X,Y){return 1000*sdf(gPl?S.tabS:S.tabC,X,Y)}
// How deep the fat goes under the skin at (X, Y), for the roots of long hairs.
function scalpLow(X,Y,ft){const T=scalpBone(X,Y);scalpAt(X,Y,T,0,ft);return T-slK}
// The wall of the head. Each fat cell at the galea is whole or absent, as its own middle lies above it or not.
let slFt=0;                                 // (ft, while the scalp is drawn; else 0: see wallCell)
function scalpFat(x,y,dep){const X=x/1000,Y=y/1000,b=scalpBone(X,Y);scalpAt(X,Y,b,dep,slFt);return b>=slK}
function scalpWall(x,y,px,dep,X,Y,sh,ft){
  if(dep<2000){skJz=1;skin(x,y,px,dep,X,Y,0,sh,2300);skJz=0;return}   // (well within the dermis: see wallLayers)
  const b=scalpBone(X,Y);scalpAt(X,Y,b,dep,ft);slFt=ft;
  wallLayers(x,y,px,dep,X,Y,0,sh,2300,dep+b-slK-2300,scalpDeep,-1e9);slFt=0
}
// The borders between its layers waver a little.
function scalpWob(s,k,a){return a*(1.5*(vnoise(s/163,k,2824)-0.5)+0.6*(vnoise(s/43,k,2825)-0.5))}
// Collagen that runs along the bone in a layer from lo to hi um above it. Its bundles undulate, and their fibers are crimped. No fibroblast crosses its borders.
function scalpWave(s,g){
  return 30*(vnoise(s/870,g/390,2812)-0.5)+13*(vnoise(s/205+g/700,g/120,2813)-0.5)+
    (0.8+4.6*sstep(0.3,0.75,vnoise(s/410,g/105,2814)))*sin(s/14.5+7*vnoise(s/330,g/88,2815))
}
function scalpBend(s,b,px,lo,hi){return px<20?scalpWave(s,b)*sstep(3,34,b-lo)*sstep(3,34,hi-b):0}   // (no bend at its borders)
function scalpCol(s,b,px,lo,hi,amt,few,bend=scalpBend(s,b,px,lo,hi)){
  const g=b+bend;
  cgUp=b-lo;cgLow=hi-b;nM=0;fibroL(s,g,px,amt,few);cgUp=cgLow=1e9;
  if(px<14&&nM<=0){const c=sstep(0.765,0.8,0.86*vnoise(s/135,g/7.5,2816)+0.14*vnoise(s/23,g/2.6,2829))*det(px,3,14);if(c>0){oE*=1-0.74*c;oH*=1-0.8*c}}   // (short clefts between the bundles)
  if(px>3)oE*=1-0.09*(1-det(px,3,14));   // (and what they come to from far off, measured)
}
// The galea: sheets of coarse collagen that split, thin out and join, with narrow clefts between them. Most of its bundles run from front to back: along the
// sagittal section and across the coronal one, where many sheets show them end on.
let gaK=0,gaD=0,gaE=0;                      // the sheet a place lies in, um to its nearer border, and which border that is
function galeaSheet(s,g){
  const W=92,at=k=>(k+0.95*(vnoise(s/1250+k*0.37,k*5.7,2817)-0.5)+0.22*(vnoise(s/310,k*3.3,2818)-0.5))*W;
  let k=floor(g/W),a=at(k),b;if(g<a){b=a;a=at(--k)}else{b=at(k+1);if(g>=b){a=b;b=at(++k+1)}}   // (no border strays as far as the next one's place)
  a=g-a;b-=g;gaK=k;gaD=mn(a,b);gaE=a<b?k:k+1
}
function galea(s,b,px,lo,hi){
  const w=det(px,4,16);if(w<=0){scalpCol(s,b,px,lo,hi,0.9,0.75);return}
  const bend=scalpBend(s,b,px,lo,hi),g=b+0.6*bend;galeaSheet(s,g);
  const k=gaK,d=gaD,E=oE,H=oH;
  if(gPl||h2(k,3,2819)<0.45||px>=8)scalpCol(s,b,px,lo,hi,0.92,0.75,bend);
  else{ // bundles cut across: rounded polygons, closely packed
    voroB(s,g*1.25,21,0.95,2820);const f=det(px,2,8),q=line(vB,0.55+0.7*h2(vI,vJ,2826),px),c=vnoise(s/2.9,g/2.9,2843)-0.5;let h=FIBH;
    if(px<5){
      voro(s,g,33,0.95,2822);const v=det(px,2,5),r=2.9;
      h=mix(h,vF<4&&h2(vI,vJ,2823)<0.5&&d>vF+r+1?nucl(vDx,vDy,r,1.3,1,0,px,1.9,0.15):0,v)}
    oE+=0.92*(1-0.03*f)*(1-0.36*f*q)*(1+0.2*f*c)*(0.93+0.14*h2(vI,vJ,2827));oH+=h}
  // The clefts between the sheets open and close. They hold a little loose tissue.
  const o=sstep(0.45,0.72,vnoise(s/270,gaE*4.1,2828)),c=nM>0?0:w*sstep(0,0.12,o)*line(d,0.5+4.2*o*vnoise(s/90,gaE*2.3,2830),px);
  if(c>0){oE=mix(oE,E+0.14,0.85*c);oH=mix(oH,H+0.01,c)}
}
// The loose layer: thin strands of collagen that run along the bone, part and join again, with wide gaps between them. Two sets of strands, a coarser and a
// finer one, wander across one another. The fibroblasts lie on the coarser.
const SLS=[[31,176,59,0.62,2.7,2831],[17,97,36,0.4,1.1,2836]];   // um between them, the lengths of their waves, how dense and how thick they are, a seed
function looseAt(f,s,k){const [W,a,b,,,z]=SLS[f];return (k+2.3*(vnoise(s/a+k*0.61,k*4.3,z)-0.5)+0.6*(vnoise(s/b,k*2.9,z+1)-0.5))*W}
const SLT=[0.122,0.009];                      // its mean tone, from far off (measured)
function scalpLoose(s,b,px,lo,hi){
  gLab='Loose areolar tissue';const w=det(px,2.5,9);let E=SLT[0],H=SLT[1];
  if(w){
    let e=0.055+0.03*vnoise(s/37,b/19,2841),h=0.003;const g=b+19*(vnoise(s/260,b/83,2842)-0.5);
    for(let f=0;f<2;f++){
      const [W,,,amt,thick,z]=SLS[f],k0=floor(g/W);
      for(let k=k0-1;k<=k0+2;k++){
        const y=g-looseAt(f,s,k);if(abs(y)>9+px)continue;
        const v=vnoise(s/133,k*3.7+0.5,z+2),q=sstep(0.16,0.42,v)*line(abs(y),0.35+thick*v*v,px);if(q>0)e=mx(e,amt*q*(0.75+0.5*vnoise(s/9,k*1.9,z+3)));
        if(f||px>=5)continue;
        for(let i=floor(s/78)-1;i<=floor(s/78)+1;i++){
          const c=(i+0.5+0.7*(h2(i,k,z+4)-0.5))*78,u=s-c;if(abs(u)>9||h2(i,k,z)>0.5||vnoise(c/133,k*3.7+0.5,z+2)<0.24)continue;
          const y0=looseAt(0,c,k),m=(looseAt(0,c+4,k)-looseAt(0,c-4,k))/8,l=hyp(1,m),n=g-y0;
          if(b-n>lo+4&&b-n<hi-4)h=mx(h,det(px,2,5)*nucl(u,n,5.4,1.3,1/l,m/l,px,1.85,0.15))}
      }}
    E=mix(E,e,w);H=mix(H,h,w)}
  oE+=E;oH+=H
}
// The pericranium: a fibrous layer that runs along the bone, and next to the bone a thin layer of plumper cells. Its inner part lies within the outline of the
// skull (skullFn), 70 um deep. b: um above that outline; hi: how far it reaches.
function pericranium(s,b,px,hi){
  gLab='Pericranium';const c=sstep(-44,-54,b),h0=oH,e0=oE;
  scalpCol(s,b,px,-54,hi,0.82,1.3);
  if(c>0){
    let h=0.13;
    if(px<5){voro(s,b,13.5,0.7,2840);const y=b-vDy;h=mix(h,vF<6&&y>-66.5&&y<-55&&h2(vI,vJ,2841)<0.8?nucl(vDx,vDy,4.4,1.9,1,0,px,1.7,0.3):0,det(px,2,5))}
    oE=mix(oE,e0+0.5,c);oH=mix(oH,h0+h,c)}
}
function scalpPeri(x,y,px){   // (the part of it within the skull's outline)
  const X=x/1000,Y=y/1000,tb=gPl?S.tabS:S.tabC;scalpAt(X,Y,0,0,0);if(slP<1)return false;
  gOrg='Scalp';pericranium(sarc(tb,X,Y)*1000,1000*sdf(tb,X,Y),px,slP);return true
}
// The septa of the fat grow denser where they run into the galea.
function scalpSeptum(x,y){const X=x/1000,Y=y/1000,b=scalpBone(X,Y);scalpAt(X,Y,b,-1000*sdf(PL[gPl].body,X,Y),slFt);oE*=1+0.4*sstep(130,0,b-slK)}
function scalpDeep(x,y,px){
  const X=x/1000,Y=y/1000,tb=gPl?S.tabS:S.tabC,b=1000*sdf(tb,X,Y),s=sarc(tb,X,Y)*1000;scalpAt(X,Y,b,-1000*sdf(PL[gPl].body,X,Y),slFt);
  // (the borders of the loose layer waver a little from place to place)
  const P0=slP,M=P0+slM,F=M+slF,L0=F+slL,D=L0+slD,N=D+slN,mus=slN>45,near=px<20&&slL>60,P=near?P0-scalpWob(s,7.5,5):P0,L=near?L0-scalpWob(s,1.5,15):L0;gOrg='Scalp';
  if(b<P)pericranium(s,b,px,P);
  else if(b<M&&slM>70){gOrg='Skeletal muscle';musAsk=px<CELL_PX&&mn(b-P,M-b)<20?1:0;muscle(x,y,px,0,1);musAsk=0;if(gLab==='Skeletal muscle'&&Y<104)gLab='Temporalis muscle'}
  else if(b<F){gLab='Temporal fascia';scalpCol(s,b,px,slM>70?M:P,F,0.88,1)}   // (alone where the muscle is hardly thicker than one of its fibers)
  else if(b<L)scalpLoose(s,b,px,slM>70||slF>0?F:P,L);
  else if(mus&&b>=D&&b<N){
    gOrg='Skeletal muscle';musAsk=px<CELL_PX&&mn(b-D,N-b)<20?1:0;
    if(X<0){muscle(-b-110*(vnoise(s/2600,b/1900,2844)-0.5)-26*(vnoise(s/610,b/700,2845)-0.5),s,px,0,1);if(gLab==='Skeletal muscle')gLab='Frontalis muscle'}else muscle(x,y,px,0,1);
    musAsk=0}
  else{gLab='Galea aponeurotica';galea(s,b,px,mus&&b>=N?N:L,mus&&b<N?D:slK)}
}
