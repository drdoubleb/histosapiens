// ===== branching mucosal folds: the gallbladder and the fallopian tube =====
// Their mucosa is thrown into tall folds that branch. Here a fold is a tapering capsule standing on the surface and leaning a little; it carries
// branches, capsules that leave its sides, and a branch may carry one of its own. All are joined through fillets into one outline. t is distance
// along the surface (um), gm depth below it (negative above it, in the lumen). mfField gives mfF, um inside the tissue (negative in the lumen), and
// mfQ, um along the outline of whichever part the point belongs to, by which the epithelium's cells are told off: across a fillet that count
// changes, so a cell or two there may be narrower than the rest.
const MFG={P:300,kr:3,pp:0.95,A0:170,A1:640,R1:92,R2:44,rv:0.75,rm:40,lean:0.45,nb:2,pb:0.65,sub:0.3,seed:751,top:800};      // gallbladder
const MFT={P:250,kr:4,pp:0.97,A0:330,A1:1000,R1:54,R2:33,rv:0.45,rm:31,lean:0.5,nb:4,pb:0.85,sub:0.7,seed:761,top:1040};   // fallopian tube
let mfF=0,mfQ=0,mfB=0,mfN=0;const mfP=new Float64Array(48);   // mfB: how far inside the part it belongs to most. mfP: for each part near the point (mfN of them, the flat surface first), how far inside it and its inward normal in (t,h)
function mfCap(u,v,r1,r2,L,qo,C,S){ // a tapering capsule from a circle of radius r1 at the origin to one of r2 at height L, in a frame turned by the angle whose cosine and sine are C,S. Joins it to the outline so far; if the point belongs to it more than to any part before, takes its count along the outline (from its tip, with qo added)
  const au=abs(u),b=(r1-r2)/L,a=sqrt(1-b*b),k=v*a-au*b;let d,nu,nv;
  if(k<0){const r=hyp(au,v)+1e-9;d=r1-r;nu=-au/r;nv=-v/r}else if(k>a*L){const r=hyp(au,v-L)+1e-9;d=r2-r;nu=-au/r;nv=(L-v)/r}else{d=r1-(au*a+v*b);nu=-a;nv=-b}
  if(d<=-60)return;
  if(u<0)nu=-nu;
  if(mfN<16){const o=3*mfN++;mfP[o]=d;mfP[o+1]=C*nu+S*nv;mfP[o+2]=C*nv-S*nu}
  if(d>mfB){mfB=d;const s=k>a*L?r2*atan2(au,v-L):r2*atan2(a,b)+a*L-(k<0?0:k);mfQ=(u<0?-s:s)+qo}
  mfF=sMax(mfF,d,28);
}
// The measures of each fold and its branches are worked out once and kept (sixteen folds at a time) while the samples stay near it.
const mfC=new Float64Array(16*80);
function mfFold(k,M,gr){ // where the measures of fold k are kept, or -1 if that place of the lattice holds none
  const o=(k&15)*80,sd=M.seed;
  if(mfC[o]===k&&mfC[o+1]===sd&&mfC[o+13]===gr)return mfC[o+2]>0?o:-1;
  mfC[o]=k;mfC[o+1]=sd;mfC[o+13]=gr;mfC[o+2]=0;
  if(h2(k,0,sd)>M.pp)return -1;
  const hA=h2(k,1,sd),al=2*M.lean*(h2(k,3,sd)-0.5),r1=M.R1*(0.8+0.4*h2(k,4,sd)),r2=mx(M.rm,M.R2*(1+M.rv*2*h2(k,5,sd))*(0.7+0.3*gr)),lim=M.top-30+0.6*r1;   // (lim: how high above its own foot anything of this fold may reach)
  const A=mn((M.A0+(M.A1-M.A0)*hA*hA)*gr,(lim-r2)/cos(al));if(A<70)return -1;
  mfC[o+2]=A;mfC[o+3]=(k+0.5+0.6*(h2(k,2,sd)-0.5))*M.P;mfC[o+4]=cos(al);mfC[o+5]=sin(al);mfC[o+6]=r1;mfC[o+7]=r2;mfC[o+8]=A*(abs(al)+0.62)+130;   // (the last: how far along the surface it can reach)
  for(let j=0;j<4;j++){const q=o+16+j*16,m=k*8+j;mfC[q]=0;
    if(j>=M.nb||h2(m,6,sd)>M.pb)continue;
    const be=(h2(m,8,sd)<0.5?-1:1)*(0.7+0.55*h2(m,9,sd)),va=A*(0.24+0.58*h2(m,7,sd)),rt=mx(M.rm,r2*0.82),cz=cos(al+be);
    let B=A*(0.2+0.36*h2(m,10,sd));if(cz>0.05)B=mn(B,(lim-rt-va*cos(al))/cz);if(B<60)continue;   // (a branch is shortened rather than let rise past that level)
    mfC[q]=B;mfC[q+1]=va;mfC[q+2]=cos(be);mfC[q+3]=sin(be);mfC[q+4]=mx(M.rm,r2*0.92);mfC[q+5]=rt;mfC[q+6]=0;
    if(M.sub>0&&h2(m,11,sd)<M.sub&&B>150){const bs=(be<0?1:-1)*(0.75+0.4*h2(m,12,sd)),cy=cos(al+be+bs);let S=0.5*B;if(cy>0.05)S=mn(S,(lim-M.rm-va*cos(al)-0.55*B*cz)/cy);
      if(S>40){mfC[q+6]=S;mfC[q+7]=cos(bs);mfC[q+8]=sin(bs)}}}
  return o}
function mfField(t,gm,M,gr){ // gr: how tall the folds stand here, 0 to 1
  mfF=gm;mfQ=t;mfB=gm;mfN=1;mfP[0]=gm;mfP[1]=0;mfP[2]=-1;
  const h=-gm;if(h<-150||gr<0.05||h>M.top+10)return;
  const k0=floor(t/M.P);
  for(let k=k0-M.kr;k<=k0+M.kr;k++){const o=mfFold(k,M,M.height?M.height[k+96]:gr);if(o<0)continue;
    const A=mfC[o+2],dx=t-mfC[o+3];if(abs(dx)>mfC[o+8]||h>1.05*A+60)continue;   // (out of this fold's reach)
    const r1=mfC[o+6],dy=h+0.6*r1,ca=mfC[o+4],sa=mfC[o+5],u=dx*ca-dy*sa,v=dx*sa+dy*ca;
    mfCap(u,v,r1,mfC[o+7],A,k*977.3,ca,sa);
    for(let j=0;j<M.nb;j++){const q=o+16+j*16,B=mfC[q];if(B<=0)continue;
      const dv=v-mfC[q+1],rb=mfC[q+4],rr=1.05*B+rb+70;if(u*u+dv*dv>rr*rr)continue;
      const cb=mfC[q+2],sb=mfC[q+3],ub=u*cb-dv*sb,vb=u*sb+dv*cb,c1=ca*cb-sa*sb,s1=sa*cb+ca*sb;
      mfCap(ub,vb,rb,mfC[q+5],B,(k*8+j)*613.7+311,c1,s1);
      const S=mfC[q+6];if(S>0){const cs=mfC[q+7],ss=mfC[q+8],dw=vb-0.55*B;mfCap(ub*cs-dw*ss,ub*ss+dw*cs,M.rm,M.rm,S,(k*8+j)*389.1+733,c1*cs-s1*ss,s1*cs+c1*ss)}}}
  // Inside one part and close to the outline of another, the nearest piece of outline may itself lie buried in the other part, and then it is no surface:
  // without allowing for that, a thin overlap of two parts would be drawn as a seam of epithelium through the lamina propria. So each outline near the
  // point is taken as a straight line there, and the distance found to the nearest stretch of any of them that no other part covers.
  if(mfB>0&&mfB<30&&mfN>1){let D=1e3;
    for(let i=0;i<mfN;i++){const di=mfP[3*i];if(di<=0||di>=30)continue;
      const ax=mfP[3*i+1],ay=mfP[3*i+2];let sL=-1e9,sR=1e9;   // (the stretch of this outline left bare, in um along it from the point of it nearest)
      for(let j=0;j<mfN;j++){if(j===i)continue;const bx=mfP[3*j+1],by=mfP[3*j+2],g=mfP[3*j]-di*(ax*bx+ay*by),m=ax*by-ay*bx;
        if(m>1e-3){const q=-g/m;if(q<sR)sR=q}else if(m<-1e-3){const q=-g/m;if(q>sL)sL=q}else if(g>0){sL=1e9;break}}
      if(sL>=sR)continue;
      const E=sL<0&&sR>0?di:hyp(di,sL>=0?sL:sR);if(E<D)D=E}
    if(D>mfB)mfF+=D-mfB}
  if(h>M.top-120)mfF=sMin(mfF,M.top-h,40);   // (nothing stands higher than the tube's code looks: a tip that would is rounded off under that level)
}
// Lower whole folds by their feet around the outlet. Squeezing each tip
// separately at the shared wall used to leave detached epithelial slivers.
function gallFolds(sh){
  const h=MFG.height=new Float32Array(100+Math.ceil(sh.L*1000/MFG.P)),mouth=sarc(sh,-51,635)*1000;
  for(let k=0;k<h.length;k++)h[k]=sstep(4100,6400,abs((k-95.5)*MFG.P-mouth))
}
function mfCovG(t,gm){
  if(gm>=0)return 1;
  const h=MFG.height[floor(t/MFG.P)+96],u=(650+gm/mx(h,0.01))/500;
  return h<0.12?0:u>=1?0.62:u>0?0.62*u*sqrt(u):0
}   // from far off: how much of each level above the surface the folds fill (measured from the folds)
function mucGB(t,gm,px,x,y,tm,sh){
  mfField(t,gm,MFG,1);
  if(mfF<0){gLab='Lumen';return}
  if(mfF<26){gLab='Tall columnar epithelium';colEpi(mfQ,mfF,26,px,5.8,0,5,0.5);if(mfF<1.5)oE+=0.25;return}
  // Mucous glands are confined to the neck. Each pale acinus must fit
  // between the epithelium and muscle in the deep lamina propria.
  if(x> -66000&&x< -53900&&y<644000&&gm>30&&glandCell(x,y,0.65,px)&&gaX> -65900&&gaX< -54000&&gaY<643900){
    const d=sdf(sh,gaX/1000,gaY/1000)*1000;
    if(d>86&&d<tm-43){
      glandDraw(x,y,px,true);
      if(gLab==='Mucous gland')gLab='Gallbladder neck gland';
      return
    }
  }
  gLab='Lamina propria';lamina(x,y,px);
}
function gallMuscle(x,y,px,g,t,o,t0){
  // Bundles thin out in the collagen approaching the cystic duct.
  const k=x< -56000?0:sstep(2.45,0.32,sdf(o.cystic,x/1000,y/1000)-sdf(o.sh,x/1000,y/1000));
  if(k===1)return ductWall(x,y,px,g,t,o,t0,0.12,1);
  detrusor(x,y,px,'Muscularis propria',o.weave,g,t-g);
  if(k>0){
    const e=oE,h=oH,l=gLab;oE=oH=0;
    ductWall(x,y,px,g,t,o,t0,0.12,1);
    oE=mix(e,oE,k);oH=mix(h,oH,k);if(k<0.5)gLab=l
  }
}
function mfGrowT(x,y){ // low in the isthmus and tall in the ampulla, falling away where the two lips spread into fimbriae
  if(abs(x)<23000)return (0.14+0.18*sstep(15000,23000,abs(x)))*sstep(9500,12000,abs(x));
  return (0.32+0.68*sstep(23000,31000,abs(x)))*sstep(833250,831700,y)}
// Height belongs to the foot of a fold. Tabulate it once along the two walls
// instead of rebuilding every nearby branch at every sample in a transition.
// The isthmus continues the arc count in both directions beyond the ampulla.
const tubalFolds=[Object.assign({height:new Float64Array(512)},MFT),Object.assign({height:new Float64Array(512)},MFT)];
function tubalHeights(a,side){
  const M=tubalFolds[side>0?1:0],P=a.poly,C=a.cum;
  const lo=sarc(a,side*23,side>0?820.975:818.595),hi=sarc(a,side*23,side>0?818.595:820.975);
  let j=0;
  for(let i=0;i<M.height.length;i++){
    const t=(i-96+0.5)*M.P/1000;
    if(t<lo||t>hi)M.height[i]=mfGrowT(23000-850*mx(lo-t,t-hi),820000);
    else{
      while(C[j+1]<t)j++;
      const f=(t-C[j])/(C[j+1]-C[j]);
      M.height[i]=mfGrowT(mix(P[2*j],P[2*j+2],f)*1000,mix(P[2*j+1],P[2*j+3],f)*1000)}}}
// In the ampulla, pieces of fold cut across lie free in the middle of the lumen: ovals of the same tissue, each whole and clear of the folds.
let mfII=1e9,mfIJ=1e9,mfIA=0,mfIS=0;
function mfIsle(t,gm,gr,M){ // sets mfF and mfQ for such a piece, if the point is in or beside one
  const h=-gm;if(h<430||gr<0.42)return;
  voro(t,h,190,0.8,771);
  const side=M===tubalFolds[0]?0:1;
  if(vI!==mfII||vJ!==mfIJ||side!==mfIS){mfII=vI;mfIJ=vJ;mfIS=side;mfIA=0;   // (judged once for each cell of the lattice)
    if(h2(vI,vJ,772)<0.62&&M.height[floor((t-vDx)/M.P)+96]>=0.75){const A=mn(48+40*h2(vI,vJ,773),cellInr(vI,vJ,190,0.8,771)-6),hc=h-vDy;   // (no larger than its own cell of the lattice, which would cut it)
      if(A>36&&hc-A>520&&hc+A<1010){const dx=vDx,dy=vDy,f0=mfF,q0=mfQ,b0=mfB;mfField(t-dx,-hc,M,gr);if(mfF<-(A+16))mfIA=A;mfF=f0;mfQ=q0;mfB=b0;voro(t,h,190,0.8,771)}}}
  if(mfIA<=0)return;
  const A=mfIA,B=mx(33,A*(0.55+0.3*h2(vI,vJ,774))),ph=PI*h2(vI,vJ,775),c=cos(ph),s=sin(ph),u=vDx*c+vDy*s,v=vDy*c-vDx*s,q=hyp(u/A,v/B),d=(1-q)*B;
  if(d>mfF){mfF=d;mfQ=atan2(v/B,u/A)*0.5*(A+B)+vI*311.7+vJ*173.3}}
const MFCA=[0.65,0.45,0.52,0.59,0.65,0.67,0.65,0.59,0.52,0.45,0.4,0.35,0.335,0.32,0.29,0.21,0.2,0.21,0.16,0.055,0.01,0,0],MFCI=[0.65,0.45,0.43,0.28,0.17,0.08,0.02,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0];   // the same for the tube, level by level 50 um apart: in the ampulla and in the isthmus
function mfCovT(t,gm,x,y){if(gm>=0)return 1;const gr=mfGrowT(x,y);if(gr<0.05||-gm>1050*gr+100||gm<-1000)return 0;
  const q=-gm/50*mx(1,0.32/gr),i=floor(q);if(i>=21)return 0;const f=q-i,w=(gr-0.32)/0.68;return mix(mix(MFCI[i],MFCI[i+1],f),mix(MFCA[i],MFCA[i+1],f),w<0?0:w)}
function mucTubal(t,gm,px,x,y,tm){
  const gr=mfGrowT(x,y),M=tubalFolds[x>0?1:0];mfField(t,gm,M,gr);mfIsle(t,gm,gr,M);
  if(mfF<-5){gLab='Lumen';return}
  // Ciliated cells predominate distally. Secretory cells are more numerous in the isthmus.
  if(mfF<22){tubalCells(mfQ,mfF,px,true,y/1000,0.58-0.29*sstep(17000,35000,abs(x)));return}
  gLab='Lamina propria';lamina(x,y,px);
}
