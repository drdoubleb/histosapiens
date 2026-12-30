// ===== desmoid fibromatosis =====
// Long fascicles of slender, evenly spaced cells in collagen, shared by the tumor of the abdominal wall and the one of the mesentery. Each fascicle is a
// long patch with a direction and a tone of its own, and some are cut obliquely or across. The fibers sweep from the direction of one into that of the
// next (dsWay), and cells, vessels and strands of collagen all follow them there. A cell is placed once, whole, clear of its neighbors, of vessels and
// of whatever tissue is left of the host.
// A site gives: seed; aim(x,y), the way most fascicles run there (it may set dsSw below 1 where they all keep closer to it); room(x,y), um to the host
// tissue or to the edge of the tumor, negative where there is none; rim(x,y), um to the edge of the whole mass; grain(x,y), the way its surface runs,
// for cells that would run into it; mix(x,y), which sets the share of collagen (dsC), of myxoid matrix (dsX) and of keloid-like fibers (dsK), and how
// closely the cells lie (dsN), each from 0 to 1; and, from 0 to 1 as well, the share of nuclei that take up beta-catenin (stained), how many vessels
// there are (vessels) and how many of them are wide (staghorn).
const DSM='Desmoid fibromatosis · ';
let dsO=null;                               // the site being drawn
let dsC=0,dsX=0,dsK=0,dsN=0;
const DSD=920,DSP=20.5,DSW=430,DSR=190,DSQ=20;  // um: the pitch of fascicles, of cells and of vessels, and the length and width set aside for a thick fiber
// Tables of recent fascicles, squares, cells and vessels. They belong to the tumor on view and are given back with it.
let dsFa=null,dsSq=null,dsPa=null,dsSp=null,dsCe=null,dsVe=null,dsZo=null,dsBy=null,dsAge=-1,dsSite=null;
const DSFN=17,DSCN=16,DSVN=29,DSQN=84,DST=375,DSE=150,DSPN=12,DSLN=51,DSZ=72,DSB=108;   // (DST: how far off a fascicle still turns the fibers, by its own measure. DSE: the pitch of the patches of strands. And the pitch of the grid that holds the zones, and of the squares that list the vessels nearby)
const dsD1=new Float64Array(121),dsK1=new Int32Array(121),dsR1=new Float64Array(121);
function dsOpen(o){
  if(!dsFa){
    dsFa=new Float64Array(1024*DSFN);dsSq=new Int32Array(1024*DSQN);dsPa=new Float64Array(4096*DSPN);dsSp=new Int32Array(2048*DSLN);dsCe=new Float64Array(8192*DSCN);dsVe=new Float64Array(512*DSVN);dsZo=new Float64Array(2048*6);dsBy=new Int32Array(1024*11);
    const release=()=>{dsFa=dsSq=dsPa=dsSp=dsCe=dsVe=dsRo=dsZo=dsBy=null;dsAge=-1};
    retainGeometry('desmoid',release);retainGeometry('desmoid-mesentery',release)
  }
  if(dsAge!==cellAge||dsSite!==o){dsAge=cellAge;dsSite=o;dsFa.fill(NaN);dsSq.fill(1<<30);dsPa.fill(NaN);dsSp.fill(1<<30);dsCe.fill(NaN);dsVe.fill(NaN);dsZo.fill(NaN);dsBy.fill(1<<30)}
  dsO=o
}
// The zones change over hundreds of um. They are found at the nodes of a coarse grid and blended between them.
function dsNode(i,j){
  const k=((i&63)+64*(j&31))*6,Z=dsZo;
  if(Z[k]===i&&Z[k+1]===j)return k;
  dsO.mix(i*DSZ,j*DSZ);
  Z[k]=i;Z[k+1]=j;Z[k+2]=dsC;Z[k+3]=dsX;Z[k+4]=dsK;Z[k+5]=dsN;return k
}
function dsZone(x,y){
  const u=x/DSZ,v=y/DSZ,i=floor(u),j=floor(v),a=dsNode(i,j),b=dsNode(i+1,j),c=dsNode(i,j+1),d=dsNode(i+1,j+1),Z=dsZo,
    p=u-i,q=v-j,A=(1-p)*(1-q),B=p*(1-q),C=(1-p)*q,D=p*q;
  dsC=A*Z[a+2]+B*Z[b+2]+C*Z[c+2]+D*Z[d+2];dsX=A*Z[a+3]+B*Z[b+3]+C*Z[c+3]+D*Z[d+3];
  dsK=A*Z[a+4]+B*Z[b+4]+C*Z[c+4]+D*Z[d+4];dsN=A*Z[a+5]+B*Z[b+5]+C*Z[c+5]+D*Z[d+5]
}
// ----- fascicles -----
// i, j, middle, direction, half its length and width by its own measure, curve, how far it turns from the common direction, how it is cut (1 along its
// fibers, 0 across), tone, offsets and, last, its direction as an angle.
function dsFas(i,j){
  const k=((i&31)+32*(j&31))*DSFN,F=dsFa;
  if(F[k]===i&&F[k+1]===j)return k;
  F[k]=i;F[k+1]=j;
  const sd=dsO.seed,h=hi(i,j,sd),x=(i+0.5+((h&65535)/65536-0.5)*1.1)*DSD,y=(j+0.5+((h>>>16)/65536-0.5)*1.1)*DSD,
    t=h2(i,j,sd+1),u=h2(i,j,sd+2),v=h2(i,j,sd+3),w=h2(i,j,sd+4),
    // Most run near the common direction, and one in four at a wider angle.
    far=t>0.76,o=far?(u<0.5?-1:1)*(0.6+0.55*(t-0.76)/0.24):0.6*(t/0.76-0.5),a=dsO.aim(x,y)+o,c=cos(a),r=sin(a),R=430;
  F[k+2]=x;F[k+3]=y;F[k+4]=c;F[k+5]=r;F[k+6]=far?1.75+0.5*v:2.2+0.6*v;F[k+7]=0.72+0.56*w;
  F[k+8]=mx(-3e-4,mn(3e-4,(dsO.aim(x+R*c,y+R*r)-dsO.aim(x-R*c,y-R*r))/(4*R)));F[k+9]=o;F[k+16]=a;
  F[k+11]=h2(i,j,sd+5)<(far?0.5:0.78)?1:h2(i,j,sd+6)<0.6?0.62:0.27;
  F[k+12]=h2(i,j,sd+7)-0.5;F[k+13]=4000*u;F[k+14]=4000*w;F[k+15]=TAU*h2(i,j,sd+8);
  return k
}
// The fascicles that can be nearest or second nearest somewhere in a small square: how many, then the i and j of each. Others follow that can still turn
// the fibers there (see dsWay), and the third number counts them all.
function dsNear(x,y){
  const q=DSD/4,a=floor(x/q),b=floor(y/q),s=((a&31)+32*(b&31))*DSQN,S=dsSq;
  if(S[s]===a&&S[s+1]===b)return s;
  S[s]=a;S[s+1]=b;
  const X=(a+0.5)*q,Y=(b+0.5)*q,I=floor(X/DSD),J=floor(Y/DSD);let e1=1e9,e2=1e9,r=0,c=0,n=0;
  for(let n=-5;n<=5;n++)for(let m=-5;m<=5;m++){
    const k=dsFas(I+m,J+n),F=dsFa,dx=X-F[k+2],dy=Y-F[k+3],l=F[k+6],u=(dx*F[k+4]+dy*F[k+5])/l,v=(dy*F[k+4]-dx*F[k+5])*l,d=hyp(u,v)/F[k+7],R=0.7072*q*l/F[k+7];
    dsD1[c]=d;dsK1[c]=k;dsR1[c++]=R;
    if(d+R<e1){e2=e1;e1=d+R}else if(d+R<e2)e2=d+R}   // (the two that are surely near all over the square)
  const add=m=>{if(n<40){S[s+4+2*n]=dsFa[dsK1[m]];S[s+5+2*n++]=dsFa[dsK1[m]+1]}};
  for(let m=0;m<121;m++)if(dsD1[m]-dsR1[m]<e2)add(m);
  S[s+2]=n;
  for(let m=0;m<121;m++)if(dsD1[m]-dsR1[m]>=e2&&dsD1[m]-dsR1[m]<e1+DST)add(m);
  S[s+3]=n;return s
}
// The nearest fascicle at a point (dsA), the second (dsB) and how far this point belongs to the first (dsM, 0.5 on the border to 1 within).
let dsA=0,dsB=0,dsM=1;
function dsFind(x,y){
  const s=dsNear(x,y),S=dsSq,F=dsFa;let d1=1e9,d2=1e9,l=1;
  for(let n=0;n<S[s+2];n++){
    const k=dsFas(S[s+4+2*n],S[s+5+2*n]),dx=x-F[k+2],dy=y-F[k+3],m=F[k+6],u=(dx*F[k+4]+dy*F[k+5])/m,v=(dy*F[k+4]-dx*F[k+5])*m,d=hyp(u,v)/F[k+7];
    if(d<d1){d2=d1;dsB=dsA;d1=d;dsA=k;l=m/F[k+7]}else if(d<d2){d2=d;dsB=k}}
  dsM=0.5+0.5*sstep(0,1,(d2-d1)/(170*l))
}
// The direction of the fibers at a point, as an angle. It is that of the fascicle and turns into that of the next one on the way there, so that no two
// directions share a spot. dsCu: how the fibers are cut there.
let dsCu=1,dsSw=1;
function dsWay(x,y){
  const F=dsFa,S=dsSq,s=dsNear(x,y);let n=0,d1=1e9;
  for(let a=0;a<S[s+3];a++){
    const k=dsFas(S[s+4+2*a],S[s+5+2*a]),dx=x-F[k+2],dy=y-F[k+3],m=F[k+6],u=(dx*F[k+4]+dy*F[k+5])/m,v=(dy*F[k+4]-dx*F[k+5])*m,d=hyp(u,v)/F[k+7];
    if(d>d1+DST)continue;
    dsD1[n]=d;dsK1[n++]=k;if(d<d1)d1=d}
  let W=0,o=0,c=0;
  for(let i=0;i<n;i++){
    const e=(dsD1[i]-d1)/DST;if(e>=1)continue;
    const w=1/(0.5+0.5*sstep(0,1,e))-1,k=dsK1[i];W+=w;o+=w*F[k+9];c+=w*F[k+11]}
  dsCu=c/W;dsSw=1;
  const a=dsO.aim(x,y);
  return a+dsSw*(o/W+0.36*(vnoise(x/420,y/420,dsO.seed+9)-0.5))
}
// Place in a fascicle: dsU along its fibers and dsV across them.
let dsU=0,dsV=0;
function dsLay(k,x,y){
  const F=dsFa,dx=x-F[k+2],dy=y-F[k+3],u=dx*F[k+4]+dy*F[k+5];
  dsU=u;dsV=dy*F[k+4]-dx*F[k+5]-F[k+8]*u*u-3.4*sin(u/51+F[k+15])
}
// ----- strands -----
// The strands of collagen are drawn in patches much smaller than a fascicle. Each lies along the direction at its middle and takes on the bend and the
// spread of the fibers there, so that the next patch goes on the same way. i, j, middle, direction, bend, spread, cut, two offsets and how wavy.
function dsPat(i,j){
  const k=((i&63)+64*(j&63))*DSPN,P=dsPa;
  if(P[k]===i&&P[k+1]===j)return k;
  P[k]=i;P[k+1]=j;
  const sd=dsO.seed,h=hi(i,j,sd+50),x=(i+0.5+((h&65535)/65536-0.5)*0.9)*DSE,y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*DSE,a=dsWay(x,y),e=40;
  P[k+2]=x;P[k+3]=y;P[k+8]=dsCu;const c=P[k+4]=cos(a),s=P[k+5]=sin(a);
  P[k+6]=(dsWay(x+e*c,y+e*s)-dsWay(x-e*c,y-e*s))/(4*e);P[k+7]=(dsWay(x-e*s,y+e*c)-dsWay(x+e*s,y-e*c))/(2*e);
  P[k+9]=4000*h2(i,j,sd+51);P[k+10]=4000*h2(i,j,sd+52);P[k+11]=0.4+1.3*vnoise(x/800,y/800,sd+53);
  return k
}
// The patches that can be nearest or second nearest somewhere in a small square, as in dsNear.
function dsPats(x,y){
  const q=DSE/3,a=floor(x/q),b=floor(y/q),s=((a&31)+32*(b&63))*DSLN,S=dsSp;
  if(S[s]===a&&S[s+1]===b)return s;
  S[s]=a;S[s+1]=b;
  const X=(a+0.5)*q,Y=(b+0.5)*q,I=floor(X/DSE),J=floor(Y/DSE),R=0.7072*q*DSA;let e1=1e9,e2=1e9,c=0,n=0;
  for(let v=-3;v<=3;v++)for(let u=-3;u<=3;u++){
    const k=dsPat(I+u,J+v),d=dsPatD(k,X,Y);
    dsD2[c]=d;dsK2[c++]=k;
    if(d+R<e1){e2=e1;e1=d+R}else if(d+R<e2)e2=d+R}
  for(let m=0;m<c&&n<24;m++)if(dsD2[m]-R<e2){S[s+3+2*n]=dsPa[dsK2[m]];S[s+4+2*n++]=dsPa[dsK2[m]+1]}
  S[s+2]=n;return s
}
const DSA=1.6,dsD2=new Float64Array(49),dsK2=new Int32Array(49);   // (DSA: how much longer than wide a patch is, by the square root)
function dsPatD(k,x,y){const P=dsPa,dx=x-P[k+2],dy=y-P[k+3];return hyp((dx*P[k+4]+dy*P[k+5])/DSA,(dy*P[k+4]-dx*P[k+5])*DSA)}
function dsPatLay(k,x,y){
  const P=dsPa,dx=x-P[k+2],dy=y-P[k+3],u=dx*P[k+4]+dy*P[k+5];
  dsU=u;dsV=(dy*P[k+4]-dx*P[k+5]-P[k+6]*u*u)*(1-P[k+7]*u)-3.4*sin(u/51+k)
}
// ----- cells -----
// One cell of the lattice: i, j, whether it stands (0 no, 1 not yet settled, 2 yes, -1 it gave way), middle, direction, half its length and width,
// density and paleness of the nucleus, bend, two random numbers, and 1 for a mast cell.
function dsRaw(i,j){
  const k=(((i&127)+128*(j&63))|0)*DSCN,C=dsCe;
  if(C[k]===i&&C[k+1]===j)return k;
  C[k]=i;C[k+1]=j;C[k+2]=0;
  const sd=dsO.seed,h=hi(i,j,sd+20),x=(i+0.5+((h&65535)/65536-0.5)*0.88)*DSP,y=(j+0.5+((h>>>16)/65536-0.5)*0.88)*DSP,z=h2(i,j,sd+21);
  C[k+3]=x;C[k+4]=y;
  dsZone(x,y);
  const N=dsN,X=dsX,mast=z>0.995;
  if(!mast&&z>N)return k;
  const way=dsWay(x,y),g=hi(i,j,sd+23),a=(g&255)/255,b=((g>>>8)&255)/255,c=((g>>>16)&255)/255,e=(g>>>24)/255;
  let cut=dsCu;const t=way+(0.24+0.4*X+0.5*(1-cut))*(a-0.5),plump=b<0.2+0.25*X;
  let p=cos(t),q=sin(t);
  const long=()=>mast?4.6:mx(2.2,(plump?6.2+3.4*c:6.4+7.6*c)*(0.28+0.72*cut)),W=mast?4.1:plump?1.9+0.8*e:1.05+0.8*e;
  let L=long();
  // A cell that would run into the host turns along its surface.
  if(dsO.room(x,y)<L+W+1&&(dsO.room(x+0.9*L*p,y+0.9*L*q)<W+1||dsO.room(x-0.9*L*p,y-0.9*L*q)<W+1)){
    dsO.room(x,y);const [gx,gy]=dsO.grain(x,y),o=0.16*(a-0.5);p=gx-o*gy;q=gy+o*gx;cut=1;L=long()}
  C[k+5]=p;C[k+6]=q;C[k+7]=L;C[k+8]=W;
  C[k+9]=mast?1.7:(plump?1.05:1.2)+0.7*a;C[k+10]=plump?0.66:0.36;
  C[k+11]=(c-0.5)*0.011;C[k+12]=a;C[k+13]=h2(i,j,sd+24);C[k+14]=mast?1:0;C[k+15]=e;
  C[k+2]=1;return k
}
// Settle a cell: it stands if it lies clear of every neighbor of higher rank, of vessels and thick fibers and of the host.
function dsCell(i,j){
  const k=dsRaw(i,j),C=dsCe;
  if(C[k+2]!==1)return k;
  const x=C[k+3],y=C[k+4],c=C[k+5],s=C[k+6],a=C[k+7],b=C[k+8],sd=dsO.seed,rank=hi(i,j,sd+25);let ok=true;
  for(let n=-1;n<=1&&ok;n++)for(let m=-1;m<=1;m++){
    if(!m&&!n||hi(i+m,j+n,sd+25)<rank)continue;
    const q=dsRaw(i+m,j+n);if(!C[q+2])continue;
    const dx=C[q+3]-x,dy=C[q+4]-y,u=dx*c+dy*s,v=dy*c-dx*s;
    // (how far the neighbor reaches along this cell and across it)
    const e=c*C[q+5]+s*C[q+6],f=c*C[q+6]-s*C[q+5];
    if(abs(u)<a+hyp(C[q+7]*e,C[q+8]*f)+1&&abs(v)<b+hyp(C[q+7]*f,C[q+8]*e)+1.6+0.09*abs(u)){ok=false;break}}
  // (asked at the middle, at both ends and halfway to them)
  if(ok)for(let n=-2;n<=2;n++){
    const e=n*0.72-n*abs(n)*0.12,w=b*sqrt(1-e*e),u=x+a*e*c,v=y+a*e*s,d=dsVessel(u,v);
    if(d<w+3.6||d<400&&dsVe[dsVk+12]&&d<dsCuff(u,v,dsVk)+3||dsO.room(u,v)<w+1||dsRope(u,v,w+0.8)){ok=false;break}}
  C[k+2]=ok?2:-1;return k
}
// The cells at a point. The stain of their nuclei goes to dsH, the share covered by cell bodies to dsB1, and the marker to dsQ.
let dsH=0,dsB1=0,dsQ=0,dsOn=0;
function dsCells(x,y,px){
  dsH=dsB1=dsQ=0;dsOn=0;
  const I=floor(x/DSP),J=floor(y/DSP),C=dsCe,mark=stainMode==='beta-catenin';
  for(let n=-1;n<=1;n++)for(let m=-1;m<=1;m++){
    const i=I+m,j=J+n,k=dsRaw(i,j);
    if(C[k+2]<=0)continue;
    const dx=x-C[k+3],dy=y-C[k+4],a=C[k+7],u=dx*C[k+5]+dy*C[k+6];
    if(abs(u)>1.75*a+3+px)continue;
    const b=C[k+8],w=dy*C[k+5]-dx*C[k+6]-C[k+11]*u*u;
    if(abs(w)>b+3.2+px||C[dsCell(i,j)+2]!==2)continue;
    if(C[k+14]){dsMast(x,y,px,dx,dy,k);continue}
    // The body reaches past both ends of the nucleus and fades into the collagen.
    const e=u/(1.7*a+2),body=0.86*aa((1-e*e)*(b+1.5)-abs(w),px+1.5),t=u/a,h=nucl(u,w*(1+0.42*t*t),a,b,1,0,px,C[k+9],C[k+10]),cov=nM;
    if(body>dsB1)dsB1=body;
    if(cov>0.45)dsOn=1;
    if(!mark){if(h>dsH)dsH=h}
    else{
      // Most nuclei stain, some strongly, and the cytoplasm holds a little. Others stay blue.
      const z=C[k+13],pos=z<dsO.stained,p=pos?0.55+0.45*C[k+12]:0,n=h*(1-0.55*p),q=mx(cov*p,(1-cov)*body*(pos?0.13+0.2*C[k+15]:0.07));
      if(n>dsH)dsH=n;if(q>dsQ)dsQ=q}
  }
}
function dsMast(x,y,px,dx,dy,k){
  const C=dsCe,r=hyp(dx,dy*1.12),m=aa(4.9+0.5*speck(x/2,y/2)-r,px);
  if(!m)return;
  const n=nucl(dx-0.5,dy+0.4,2.35,2.1,1,0,px,1.7,0.35),g=mix(0.5,0.2+1.1*sstep(0.08,0.5,speck(x*1.5,y*1.5)),det(px,0.4,1.6));
  dsH=mx(dsH,m*(n+g*(1-nM)));
  if(m>0.5)dsOn=2
}
// ----- thick, glassy collagen -----
// Smooth pink rods, as in a keloid. Each belongs to one fascicle, lies whole within it and runs with the fibers.
let dsRo=null;
function dsRod(f,i,j){
  if(!dsRo)dsRo=new Float64Array(2048*9).fill(NaN);
  const F=dsFa,fi=F[f],fj=F[f+1],k=((i*7+j*61+fi*131+fj*523)&2047)*9,T=dsRo;
  if(T[k]===i&&T[k+1]===j&&T[k+2]===fi&&T[k+3]===fj&&T[k+8]===dsAge+dsO.seed/1e6)return k;
  T[k]=i;T[k+1]=j;T[k+2]=fi;T[k+3]=fj;T[k+8]=dsAge+dsO.seed/1e6;T[k+6]=0;
  const sd=dsO.seed+(fi&63)*64+(fj&63),h=hi(i,j,sd+40),u=(i+0.5+((h&65535)/65536-0.5)*0.7)*DSR,v=(j+0.5+((h>>>16)/65536-0.5)*0.6)*DSQ,
    a=h2(i,j,sd+41),b=h2(i,j,sd+42),L=46+78*a,W=2.7+6*b*b;
  T[k+4]=u;T[k+5]=v;
  const q=F[f+8],r=F[f+15],at=t=>{const w=v+q*t*t+3.4*sin(t/51+r);return [F[f+2]+t*F[f+4]-w*F[f+5],F[f+3]+t*F[f+5]+w*F[f+4]]};
  for(const e of [0,-0.95,0.95]){
    const [X,Y]=at(u+e*L);
    if(!e){dsZone(X,Y);if(h2(i,j,sd+43)>=dsK)return k}
    dsFind(X,Y);
    if(dsA!==f||dsM<0.7||abs(dsWay(X,Y)-F[f+16]-2*q*(u+e*L))>0.17||dsO.room(X,Y)<W+3||dsVessel(X,Y)<W+4)return k}
  T[k+6]=L;T[k+7]=W;return k
}
// Um inside the nearest such rod of the fascicle f, whose dsU and dsV are set. Negative outside.
function dsRodAt(f){
  const u=dsU,v=dsV,I=floor(u/DSR),J=floor(v/DSQ);let d=-1e3;
  for(let n=-1;n<=1;n++)for(let m=-1;m<=1;m++){
    const k=dsRod(f,I+m,J+n),T=dsRo,L=T[k+6];
    if(!L)continue;
    const t=(u-T[k+4])/L,w=abs(v-T[k+5]-2.6*sin(u/23+k));
    if(t*t>=1)continue;
    const e=T[k+7]*(1-t**6)*(0.86+0.28*vnoise(u/37,k,41604))-w;if(e>d)d=e}
  return d
}
function dsRope(x,y,pad){
  dsZone(x,y);
  if(dsK<=0)return false;
  dsFind(x,y);
  const a=dsA;if(dsM<0.58)return false;
  dsLay(a,x,y);
  return dsRodAt(a)>-pad
}
// ----- vessels -----
// Thin-walled and gaping, mostly drawn out along the fibers. In the mesentery many are wide, with two or three crooked limbs that end in points.
// i, j, middle, direction, how far it reaches, half its width, curve, width of the pale zone round it, number of limbs, how full it is, lymphocytes
// and seed. Then for each limb: its direction in the frame of the vessel, length, width and curve.
const DSL=14;
function dsVes(i,j){
  const k=((i&15)+16*(j&31))*DSVN,V=dsVe;
  if(V[k]===i&&V[k+1]===j)return k;
  V[k]=i;V[k+1]=j;V[k+6]=0;
  const sd=dsO.seed,h=hi(i,j,sd+60),x=(i+0.5+((h&65535)/65536-0.5)*0.8)*DSW,y=(j+0.5+((h>>>16)/65536-0.5)*0.8)*DSW,
    a=h2(i,j,sd+61),b=h2(i,j,sd+62),c=h2(i,j,sd+63),e=h2(i,j,sd+64),wide=h2(i,j,sd+65)<dsO.staghorn*sstep(0.3,0.62,vnoise(x/2100,y/2100,sd+68));
  if(h2(i,j,sd+66)>=dsO.vessels*(0.45+1.1*vnoise(x/1700,y/1700,sd+67)))return k;
  const way=dsWay(x,y),cut=dsCu,C=cos(way),S=sin(way),bend=(dsWay(x+60*C,y+60*S)-dsWay(x-60*C,y-60*S))/240;
  const R=wide?9+25*b*b:b<0.6?1.7+2.6*b:3+17*(b-0.6),L=wide?50+115*a:cut<0.5?mx(4.6,R)*(1.1+0.9*a):28+92*a,
    halo=mn(34,c<0.5?5+4*R*e:wide?9+15*e:7+20*e);
  V[k+2]=x;V[k+3]=y;V[k+4]=C;V[k+5]=S;V[k+7]=R;V[k+8]=cut<0.5?0:mx(-0.0024,mn(0.0024,bend+0.0012*(a-0.5)));V[k+9]=halo;V[k+10]=0;
  V[k+11]=e*0.7;V[k+12]=0;V[k+13]=sd+(i&31)*37+(j&31);
  const free=(u,w,r)=>dsO.room(x+u*C-w*S,y+u*S+w*C)>=halo+r+8,
    // (a limb of length M that leaves at the angle with cosine p and sine r and curves by B: asked every 26 um at most)
    clear=(p,r,M,B)=>{const n=Math.ceil(M/26);for(let m=1;m<=n;m++){const t=m/n,a=t*M,b=B*a*a;if(!free(a*p-b*r,a*r+b*p,R*sqrt(1-t)))return false}return true};
  if(!free(0,0,R))return k;
  let far=L;
  if(wide){
    // Two limbs run roughly along the fibers, seldom in one line, and a third may leave between them.
    const n=c<0.36?2:3,side=e<0.5?-1:1;let m=0;far=0;
    for(let q=0;q<n;q++){
      const g=hi(i*4+q,j,sd+70),t=(g&255)/255,u=((g>>>8)&255)/255,w=((g>>>16)&255)/255,z=(g>>>24)/255,
        d=q===2?side*(1.15+0.75*(t-0.5)):(q?PI:0)+side*(q?0.75*t:-0.5*t),M=q===2?30+75*u:q?35+105*u:55+125*u,o=k+DSL+m*5,B=(z-0.5)*0.0045,p=cos(d),r=sin(d);
      if(!clear(p,r,M,B)){if(q<2)return k;continue}
      V[o]=p;V[o+1]=r;V[o+2]=M;V[o+3]=R*(0.72+0.28*w);V[o+4]=B;m++;if(M>far)far=M}
    V[k+10]=m
  }else if(!clear(1,0,L,V[k+8])||!clear(-1,0,L,-V[k+8]))return k;
  // Lymphocytes gather beside a few vessels near the edge. This is how far they reach.
  if(h2(i,j,sd+69)<0.2*sstep(2600,700,dsO.rim(x,y)))V[k+12]=34+40*a;
  V[k+6]=far;return k
}
// Um outside the lumen of the nearest vessel (negative within). dsVk: which one, dsVl: its limb, dsVu and dsVw: along it and across it.
let dsVk=0,dsVu=0,dsVw=0,dsVl=0;
// The vessels that come within 64 um of a small square: how many, then the i and j of each.
function dsClose(x,y){
  const a=floor(x/DSB),b=floor(y/DSB),s=((a&31)+32*(b&31))*11,B=dsBy;
  if(B[s]===a&&B[s+1]===b)return s;
  B[s]=a;B[s+1]=b;
  const X=(a+0.5)*DSB,Y=(b+0.5)*DSB,I=floor(X/DSW),J=floor(Y/DSW),V=dsVe;let c=0;
  for(let n=-1;n<=1;n++)for(let m=-1;m<=1;m++){
    const k=dsVes(I+m,J+n);
    if(!V[k+6]||c>3)continue;
    if(hyp(X-V[k+2],Y-V[k+3])<V[k+6]+V[k+7]+76+64){B[s+3+2*c]=I+m;B[s+4+2*c++]=J+n}}
  B[s+2]=c;return s
}
function dsVessel(x,y){
  const s=dsClose(x,y),B=dsBy,V=dsVe;let d=1e3;
  for(let n=0;n<B[s+2];n++){
    const k=dsVes(B[s+3+2*n],B[s+4+2*n]),dx=x-V[k+2],dy=y-V[k+3],u=dx*V[k+4]+dy*V[k+5],v=dy*V[k+4]-dx*V[k+5],R=V[k+7],sd=V[k+13],m=V[k+10];
    let g=1e3,U=u,W=v,b=0;
    if(m){
      let e=1e3;
      for(let q=0;q<m;q++){
        const o=k+DSL+q*5,p=u*V[o]+v*V[o+1],w=v*V[o]-u*V[o+1]-V[o+4]*p*p,L=V[o+2],r=V[o+3],t=p/L;
        // A limb narrows to a point, unevenly.
        const z=p<0?hyp(p,w)-r*(0.74+0.5*vnoise(0,q+0.5,sd)):t<1?abs(w)-r*sqrt(1-t)*(0.74+0.5*vnoise(p/34,q+0.5,sd)):hyp(p-L,w);
        g=g>900?z:sMin(g,z,0.9*R);
        if(z<e){e=z;U=p;W=w;b=q}}
    }else{
      const L=V[k+6],t=abs(u)/L;W=v-V[k+8]*u*u;
      g=t<1?abs(W)-R*sqrt(1-t*t)*(0.8+0.4*vnoise(u/61,0.5,sd)):hyp(abs(u)-L,W)}
    if(g<d){d=g;dsVk=k;dsVu=U;dsVw=W;dsVl=b}}
  return d
}
// Does the nucleus stand whole in the wall whose middle lies t um along the limb l of the vessel k, on the side s? A joint or the end of a limb leaves none.
function dsFlat(k,l,s,t,a){
  const V=dsVe,o=k+DSL+l*5,m=V[k+10],c=m?V[o]:1,n=m?V[o+1]:0,q=m?V[o+4]:V[k+8];
  for(const e of [-0.9*a,0,0.9*a]){
    const p=t+e;let w=0,d=0;
    // (down to the wall on that side)
    for(let i=0;i<4;i++){
      const r=q*p*p+(s?-1:1)*w,u=p*c-r*n,v=p*n+r*c;
      d=dsVessel(V[k+2]+u*V[k+4]-v*V[k+5],V[k+3]+u*V[k+5]+v*V[k+4]);w+=1.15-d}
    if(dsVk!==k||dsVl!==l||(dsVw<0?1:0)!==s||abs(d-1.15)>0.5)return false}
  return true
}
// The wall of a vessel is a layer of flat cells on a little collagen. d: um outside its lumen.
function dsVesselDraw(x,y,px,d){
  const V=dsVe,k=dsVk,u=dsVu,s=dsVw<0?1:0,l=dsVl,occ=V[k+11],sd=V[k+13],mark=stainMode==='beta-catenin',
    lum=aa(-d,px),wall=aa(3-d,px+0.5)-lum,w=det(px,1.4,5);
  let h=0.24;
  if(w){
    const q=u/19.5+0.37*s,n=floor(q),z=hi(n*8+2*l+s,k,sd+80),a=4.6+1.8*((z>>>16)&255)/255,t=(q-n-0.5)*19.5-4*(((z>>>8)&255)/255-0.5);let c=0;
    if((z&255)<158&&abs(t)<a+px){c=nucl(t,d-1.15,a,0.98,1,0,px,1.85,0.2);if(c>0&&!dsFlat(k,l,s,u-t,a))c=nM=0}else nM=0;
    h=mix(h,c,w);
    if(nM>0.5&&w>0.5)dsOn=3
  }
  let red=0.2*occ*sstep(-1,-7,d);
  if(lum&&w){
    let r=0;
    voro2(x,y,7.6,0.75,sd+81);
    const X=vDx,Y=vDy,a=vI,b=vJ,P=wDx,Q=wDy,e=wI,f=wJ,g=vF2;
    if(vF<4&&h2(a,b,sd+82)<occ&&dsVessel(x-X,y-Y)<-3.5)r=redFree(X,Y,px,3.2,hi(a,b,sd+83));
    if(g<4&&h2(e,f,sd+82)<occ&&dsVessel(x-P,y-Q)<-3.5)r=mx(r,redFree(P,Q,px,3.2,hi(e,f,sd+83)));
    red=mix(red,r,w)}
  oE=mix(oE,0.5,wall);oH=mix(oH,0.05+h,wall);
  oE=mix(oE,0.025,lum);oH=mix(oH,0.004,lum);oR=1.35*red*lum;
  if(mark)oMarker=mix(oMarker,0.2*(1-c01(2*h)),wall)*(1-lum);
  if(lum>0.5)gLab=DSM+'vessel lumen';else if(wall>0.4)gLab=DSM+(dsOn===3?'endothelial cell':'vessel wall')
}
// The lymphocytes lie loosely to one side, clear of the wall and of the host, and keep the spindle cells out. dsCuff: how far they reach at a place beside
// the vessel k, which is known up to 64 um from it.
function dsCuff(x,y,k){
  const V=dsVe,dx=x-V[k+2],dy=y-V[k+3],t=V[k+9]*41;
  return mn(57,V[k+12]*mx(0,1.5*vnoise(x/64,y/64,41609)-0.35+0.55*(dx*cos(t)+dy*sin(t))/(hyp(dx,dy)+1)))}
function dsAlone(x,y){return dsO.room(x,y)>3.9}
function dsLymph(x,y,px,d,k){
  const sd=dsVe[k+13],far=dsCuff(x,y,k);
  if(px>5)return far?0.42*sstep(far+3,0.4*far,d)*sstep(1,5,d):0;
  let h=0;
  voro2(x,y,7.9,0.76,sd+90);
  const X=vDx,Y=vDy,a=vI,b=vJ,P=wDx,Q=wDy,e=wI,f=wJ,g=vF2;
  const one=(dx,dy,m,n)=>{
    const q=dsVessel(x-dx,y-dy),c=dsCuff(x-dx,y-dy,k);
    if(dsVk===k&&q>5.6&&q<c&&h2(m,n,sd+91)<0.86-0.6*(q/c)**2&&cellOnce(m,n,sd+90,x-dx,y-dy,dsAlone)){const r=2.45+0.65*h2(m,n,sd+92);h=mx(h,nucl(dx,dy,r,r*0.92,1,0,px,2.15,0.12))}};
  if(vF<4)one(X,Y,a,b);
  if(g<4)one(P,Q,e,f);
  return h
}
// ----- the tissue -----
// The strands of a patch, fine and wavy, with clear clefts between them. The result is about 0, and dsGap says how far a cleft opens here.
let dsGap=0;
function dsStreak(k,px){
  const P=dsPa,u=dsU+P[k+9],c=P[k+8],v=dsV+P[k+10]+(px<4?P[k+11]*sin(u/5.9+3*vnoise(u/83,dsV/29,41605))*c:0),
    n=streaks(u/(86*c+7),v/5,41601),g=stL,m=streaks(u/(37*c+4),v/2.2,41602),q=stL;
  dsGap=mx(sstep(0.3,0.12,g),0.75*sstep(0.24,0.1,q));
  return 0.62*(n-0.5)+0.5*(m-0.5)+(px<1.2?0.34*det(px,0.6,1.2)*(streaks(u/(19*c+3),v/1.12,41606)-0.5):0)
}
function desmoidTissue(x,y,px,o){
  dsOpen(o);
  dsZone(x,y);
  const C=dsC,X=dsX,K=dsK,N=dsN,F=dsFa;
  dsFind(x,y);
  const A=dsA,B=dsB,M=dsM,fine=det(px,3,15),w=det(px,1.7,6);
  let t=0,gap=0,band=0,tone=F[A+12];
  if(fine){
    const s=dsPats(x,y),S=dsSp,P=dsPa;let d1=1e9,d2=1e9,a=0,b=0;
    for(let n=0;n<S[s+2];n++){
      const k=dsPat(S[s+3+2*n],S[s+4+2*n]),X=x-P[k+2],Y=y-P[k+3],u=(X*P[k+4]+Y*P[k+5])/DSA,v=(Y*P[k+4]-X*P[k+5])*DSA,d=u*u+v*v;
      if(d<d1){d2=d1;b=a;d1=d;a=k}else if(d<d2){d2=d;b=k}}
    dsPatLay(a,x,y);t=dsStreak(a,px);gap=dsGap;
    // Two patches meet along a seam of a few um.
    const e=px<8?sqrt(d2)-sqrt(d1):1e3;
    if(e<15){const f=0.5+0.5*sstep(0,15,e);dsPatLay(b,x,y);t=mix(dsStreak(b,px),t,f);gap=mix(dsGap,gap,f)}}
  dsLay(A,x,y);
  const uA=dsU,vA=dsV,mid=det(px,9,55);
  if(mid)band=streaks((uA+F[A+13])/640,(vA+F[A+14])/43,41603)-0.5;
  if(M<0.995){
    if(mid){dsLay(B,x,y);band=mix(streaks((dsU+F[B+13])/640,(dsV+F[B+14])/43,41603)-0.5,band,M)}
    tone=mix(F[B+12],tone,M)}
  const c=c01(C+0.44*tone+0.24*band*mid);
  let E=mix(0.18+0.34*c,0.1,X),H=mix(0.036-0.02*c,0.074,X);
  E*=1-0.3*K;E*=1+fine*(1.45-0.75*c)*t;E*=1-fine*(0.8-0.5*c)*gap;
  if(px>4&&px<390)E*=1+0.55*sstep(4,14,px)*lowGrain(uA*0.17,vA);
  gLab=DSM+(X>0.55?'myxoid stroma':'collagen');
  oMarker=0;dsOn=0;
  const g=px<48?dsVessel(x,y):1e3,vk=dsVk,near=g<64;
  if(near){
    // Loose, pale tissue surrounds the wall. Its edge is uneven.
    const q=dsVe[vk+9],pale=sstep(1.25*q+3,0.35*q,g+0.55*q*(vnoise(x/13,y/13,41607)-0.5)*fine)*det(px,20,90);
    E*=1-pale*(0.42+0.5*fine*gap);H*=1-0.4*pale}
  let rod=-1e3;
  if(K>0){
    if(M>=0.58&&px<24){dsLay(A,x,y);rod=dsRodAt(A)}
    // From far off the thick fibers are a share of the ground.
    E=mix(E,0.61,(1-det(px,9,24))*0.21*K)}
  oE=E;oH=H;
  if(rod>-px){const r=aa(rod,px+0.3)*det(px,9,24);oE=mix(oE,0.61+0.12*(vnoise(uA/31,vA/6,41608)-0.5)*fine,r);oH=mix(oH,0.018,r);if(r>0.5)gLab=DSM+'keloid-like collagen'}
  if(w){
    dsCells(x,y,px);
    const b=dsB1,h=dsH,on=dsOn;
    oE+=w*(b*(0.09-0.07*mn(1,h)));oH+=w*((immuneStain?0.02:0.06)*b*(1-mn(1,h)))+w*h*(1-0.1*sstep(0.3,2,px));
    if(immuneStain)oMarker=w*dsQ;
    if(on===1)gLab=DSM+'spindle cell';else if(on===2)gLab=DSM+'mast cell'}
  // From far off the cells are a tone, measured in light on both stains.
  if(w<1){oE-=(1-w)*0.0095;if(stainMode==='beta-catenin'){oH+=(1-w)*0.04*N;oMarker+=(1-w)*0.082*N}else oH+=(1-w)*0.078*N}
  if(px>64)oE*=1-0.045*sstep(64,128,px)-0.013*sstep(128,256,px);
  if(near&&g>0&&dsVe[vk+12]){const h=dsLymph(x,y,px,g,vk);oH=mx(oH,h);if(h>0.6&&px<4)gLab=DSM+'lymphocyte'}
  if(near&&g<4+px&&px<60){dsVessel(x,y);dsVesselDraw(x,y,px,g)}
}
