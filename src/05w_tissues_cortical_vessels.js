// ===== arterioles and venules of the cerebral cortex =====
// Small vessels leave the pia at right angles and run down through the layers in a narrow perivascular (Virchow-Robin) space. The section follows some
// of them for a stretch (kind 1) and cuts others across or aslant (kind 2). Like the vessels of the meninges they are placed once, from the
// normal pia, and stay where they are in every case, so that a lesion can thicken the wall or fill the space of the same vessel.
//   PV holds them: i, j, m (which one of its lattice cell), plane, kind (0 none), x, y (um: the mouth at the pia, or the middle of a cut), nx, ny (the
// way down), r (outer radius), L (length; for a cut, how much longer it is than wide), bend, phase, artery (1) or vein (0), whether it stands.
const PVZ=1250,PVF=15,PVQ=1024,PV=new Float64Array(PVQ*PVF).fill(1e9),PVM=3;
// The lie of the pia: um below it, and the unit vector down into the cortex.
// A fourth kind of place (m 3) belongs to the deep nuclei. Their arterioles come straight from the large arteries at the base of the brain. The section
// cuts them across or aslant.
let pvNX=0,pvNY=1;
function pvDown(x,y){
  const e=0.045,X=x/1000,Y=y/1000,a=piaAway(X-e,Y)-piaAway(X+e,Y),b=piaAway(X,Y-e)-piaAway(X,Y+e),l=hyp(a,b)||1;
  pvNX=a/l;pvNY=b/l;return -1000*piaAway(X,Y)
}
function pvFree(x,y,r){ // clear of the organs that border on the cortex?
  const L=gPl===1?S.lmS:S.lmC;
  for(let i=0;i<L.length;i++)if(1000*sdf(L[i][0],x/1000,y/1000)<r)return false;
  return true
}
function pvSite(i,j,m){
  const n=((i*53+j*389+m*127+gPl*271)&(PVQ-1))*PVF,A=PV;
  if(A[n]===i&&A[n+1]===j&&A[n+2]===m&&A[n+3]===gPl)return n;
  A[n]=i;A[n+1]=j;A[n+2]=m;A[n+3]=gPl;A[n+4]=0;A[n+14]=0;
  if(m===3){
    const a=h2(i,j,2711),b=h2(i,j,2712),r=13+30*a*a,q=1.03+0.85*b*b*b,x=(i+0.22+0.56*h2(i,j,2713))*PVZ,y=(j+0.22+0.56*h2(i,j,2714))*PVZ,t=PI*h2(i,j,2715);
    if(h2(i,j,2716)>0.62||!pvDeep(x,y,r*q+45))return n;
    A[n+4]=2;A[n+5]=x;A[n+6]=y;A[n+7]=cos(t);A[n+8]=sin(t);A[n+9]=r;A[n+10]=q;A[n+11]=0;A[n+12]=TAU*b;A[n+13]=1;A[n+14]=1;
    return n}
  const h=hi(i,j,8700+m),z=h2(i,j,8703+m),t=h2(i,j,8706+m),b=h2(i,j,8709+m);
  let x=(i+(h&65535)/65536)*PVZ,y=(j+(h>>>16)/65536)*PVZ,d=pvDown(x,y);
  const art=t<0.58?1:0,r=art?7.5+11*z*z:7+15*z*z;
  if(m===0){
    if(d< -520||d>620||b>0.9)return n;
    for(let k=0;k<5;k++){x-=d*pvNX;y-=d*pvNY;d=pvDown(x,y)}
    if(abs(d)>2.5||!lmHere(x-50*pvNX,y-50*pvNY))return n;
    const L=290+800*h2(i,j,8712),nx=pvNX,ny=pvNY,bend=0.34*(h2(i,j,8713)-0.5);
    // It has to go down into the cortex, and leave the vessels of the meninges alone.
    for(let k=1;k<4;k++){const u=k*L/3,f=bend*u*u/L;if(-1000*piaAway((x+u*nx-f*ny)/1000,(y+u*ny+f*nx)/1000)<0.62*u||!pvFree(x+u*nx-f*ny,y+u*ny+f*nx,60))return n}
    if(lmFind(x-30*nx,y-30*ny)<r+14||lmRoom((x-70*nx)/1000,(y-70*ny)/1000)<20)return n;
    A[n+4]=1;A[n+7]=nx;A[n+8]=ny;A[n+10]=L;A[n+11]=bend
  }else{
    const q=1.03+1.25*b*b*b;
    if(d<r*q+34||d>2560||t>0.93||!pvFree(x,y,r*q+20))return n;
    A[n+4]=2;
    const a=(h2(i,j,8715+m)-0.5)*1.1,c=cos(a),s=sin(a);
    A[n+7]=pvNX*c-pvNY*s;A[n+8]=pvNY*c+pvNX*s;A[n+10]=q;A[n+11]=0
  }
  A[n+5]=x;A[n+6]=y;A[n+9]=r;A[n+12]=TAU*b;A[n+13]=art;A[n+14]=-1;
  return n
}
function pvDeep(x,y,r){ // r um or more inside one of the deep nuclei
  const L=gPl?null:S.deep;
  if(L)for(let k=0;k<L.length;k++)if(1000*sdf(L[k],x/1000,y/1000)< -r)return true;
  return false
}
// um outside the wall of one vessel. pvT: how far along it, pvU: how far to one side of its middle (for a cut: both from its center, pvU across).
let pvT=0,pvU=0;
const PVT=[0,0.6,1.8,4,8,14];
function pvAway(n,x,y){
  const A=PV,dx=x-A[n+5],dy=y-A[n+6],t=dx*A[n+7]+dy*A[n+8],u=dy*A[n+7]-dx*A[n+8],r=A[n+9];
  if(A[n+4]===2){
    pvT=t/A[n+10];pvU=u;const d=hyp(pvT,u);
    if(A[n+2]!==3||d>r+60)return d-r;
    const a=atan2(u,pvT),p=A[n+12];return d/(1+0.045*cos(2*a+p)+0.038*cos(3*a+2.3*p)+0.012*cos(5*a+p))-r}   // (the larger ones of the deep nuclei are a little uneven)
  const L=A[n+10],a=t<0?0:t;
  if(abs(u-A[n+11]*a*a/L)>70){pvT=t;pvU=u;return 45}   // (well clear of it: no need for the exact course)
  const f=A[n+11]*a*a/L+2.6*sin(a/83+A[n+12])-2.6*sin(A[n+12]);
  pvT=t;pvU=u-f;
  const w=r*(1-0.36*a/L),h=abs(pvU),end=t>L-70?(t-L+70)/70:t< -26?(-26-t)/22:0;   // (it leaves the section at either end)
  if(end<=0)return h-w;
  if(end<1&&h<w*sqrt(1-end*end))return h-w*sqrt(1-end*end);
  // Outside the tip, which is half an ellipse: the least distance to circles that fill it, some of them a little way back from the point.
  let g=1e9;
  for(let k=0;k<PVT.length;k++){const c=t>0?mn(t,L)-PVT[k]:mx(t,-48)+PVT[k],e=t>0?(c-L+70)/70:(-26-c)/22;g=mn(g,hyp(t-c,h)-(e>0?w*sqrt(1-e*e):w))}
  return mx(0,g)
}
// Half the width of a vessel cut lengthwise, um, at a place along it.
function pvHalf(n,t){
  const L=PV[n+10],e=t>L-70?(t-L+70)/70:t< -26?(-26-t)/22:0;
  return e>=1?0:PV[n+9]*(1-0.36*mx(0,t)/L)*(e>0?sqrt(1-e*e):1)
}
function pvStands(i,j,m){
  const n=pvSite(i,j,m),A=PV;
  if(A[n+14]>=0)return A[n+14]===1?n:-1;
  const x=A[n+5],y=A[n+6],kind=A[n+4],r=A[n+9]*(kind===2?A[n+10]:1),w=hi(i,j,8720+m),I=floor(x/PVZ),J=floor(y/PVZ);
  let ok=xaFar(x,y,r+30)?1:0;
  if(xaOn&&kind===1&&ok){const o=pvSite(i,j,m);for(let t=0.25;t<1.1&&ok;t+=0.25)if(!xaFar(x+t*A[o+10]*A[o+7],y+t*A[o+10]*A[o+8],r+60))ok=0}
  for(let b=-2;b<=2&&ok;b++)for(let a=-2;a<=2&&ok;a++)for(let k=0;k<(kind===1?1:PVM)&&ok;k++){
    if(I+a===i&&J+b===j&&k===m)continue;
    const o=pvSite(I+a,J+b,k),K=A[o+4];
    if(!K||K===2&&hi(I+a,J+b,8720+k)<w||K===kind&&K===1&&hi(I+a,J+b,8720+k)<w)continue;
    if(kind===1?hyp(A[o+5]-x,A[o+6]-y)<230:pvAway(o,x,y)<r+34)ok=0
  }
  const t=pvSite(i,j,m);A[t+14]=ok;
  return ok?t:-1
}
// Which vessels come near each square of 210 um. Most have none.
const PBZ=210,PBQ=1024,PBI=new Int32Array(PBQ*8).fill(1e9),PBR=34;
function pvBin(I,J){
  const s=((I*29+J*311+gPl*157)&(PBQ-1))*8,B=PBI;
  if(B[s]===I&&B[s+1]===J&&B[s+2]===gPl)return s;
  const cx=(I+0.5)*PBZ,cy=(J+0.5)*PBZ,u=floor(cx/PVZ),v=floor(cy/PVZ),far=0.7072*PBZ+PBR,d=-1000*piaAway(cx/1000,cy/1000);
  let c=0;const f=[];
  if(d> -420&&d<3300)for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++)for(let m=0;m<PVM&&c<4;m++){
    const n=pvSite(u+a,v+b,m),A=PV,k=A[n+4];
    if(!k)continue;
    if(k===2?hyp(A[n+5]-cx,A[n+6]-cy)>far+A[n+9]*A[n+10]:hyp(A[n+5]-cx,A[n+6]-cy)>far+A[n+10]+40)continue;
    if(k===1){ // does the course come near the square?
      let near=1e9;
      for(let t=-48;t<=A[n+10]+20;t+=60){const q=t<0?0:t,g=A[n+11]*q*q/A[n+10];near=mn(near,hyp(A[n+5]+t*A[n+7]-g*A[n+8]-cx,A[n+6]+t*A[n+8]+g*A[n+7]-cy))}
      if(near>far+62)continue
    }
    if(pvStands(u+a,v+b,m)>=0){f.push((u+a)*4096+(v+b)*4+m);c++}
  }
  if(d>=3300&&pvDeep(cx,cy,-far))for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const n=pvSite(u+a,v+b,3),A=PV;
    if(A[n+4]&&hyp(A[n+5]-cx,A[n+6]-cy)<=far+A[n+9]*A[n+10]){f.push((u+a)*4096+(v+b)*4+3);c++}}
  B[s]=I;B[s+1]=J;B[s+2]=gPl;B[s+3]=c;for(let k=0;k<c;k++)B[s+4+k]=f[k];
  return s
}
// The nearest one: um outside its wall, 1e9 if none is near. pvN: its slot.
let pvN=-1,pbA=1e9,pbB=1e9,pbC=0,pbS=0;
function pvFind(x,y){
  pvN=-1;
  const a0=floor(x/PBZ),b0=floor(y/PBZ);
  if(a0!==pbA||b0!==pbB||gPl!==pbC){pbS=pvBin(a0,b0);pbA=a0;pbB=b0;pbC=gPl}   // (most often the square of the last point)
  const s=pbS,B=PBI,c=B[s+3];
  if(!c)return 1e9;
  let g=1e9,t=0,u=0,I=0,J=0,M=0;
  for(let k=0;k<c;k++){
    const q=B[s+4+k],m=q&3,j=((q>>2)<<22)>>22,i=(q-m-j*4)/4096,a=pvAway(pvSite(i,j,m),x,y);
    if(a<g){g=a;I=i;J=j;M=m;t=pvT;u=pvU}
  }
  pvN=pvSite(I,J,M);pvT=t;pvU=u;return g
}
// PVC: how far from the wall the neurons keep at least, um. PVR: how far a space can reach. PVX: from this pixel size on no vessel is drawn.
const PVC=8,PVR=14,PVX=20;
// Is there room for a cell of radius r (at least `least` um from the wall) outside the vessels and their spaces, as the open case draws them?
function pvClear(x,y,r,least=0){const g=pvFind(x,y);return g>r+PVR||g>r+mx(least,0.6+pvEdge(pvN,pvT,pvU))}
// ---- drawing ----
// um of perivascular space round a vessel, wider beside some and uneven along each (t, u: the place, as pvAway leaves it).
function pvSpace(n,t,u){
  const A=PV,b=1.6+6*h2(A[n],A[n+1],8724+A[n+2])**2,k=A[n]*7+A[n+1];
  const s=b*(0.42+1.16*(A[n+4]===2?vnoise(1.4*t/A[n+9]+9,1.4*u/A[n+9]+k,8725):mix(vnoise(t/64,k+0.5,8725),vnoise(t/64,k+7.5,8725),sstep(-4,4,u))));   // (its two sides differ, and meet beyond the tip)
  return bmOn&&gPl===1?bmSpace(n,t,s):s
}
// um from the wall to where the space ends. Amyloid moves both.
function pvEdge(n,t,u){const s=pvSpace(n,t,u);if(PV[n+2]===3)return dhOn&&dhGrade(n)?PVR-0.7:s;return caaOn&&!gPl&&PV[n+13]===1?caaSpace(n,s):s}
// Red cells in the lumen of vessel n, whose wall is w um thick. Each lies whole within it: that is asked at its own middle.
function pvRed(x,y,px,n,w,rad,occ){
  const size=2.16*rad,ix=floor(x/size),iy=floor(y/size),lim=1.15*rad+0.5*px+0.5;let m=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const h=hi(ix+i,iy+j,8728),X=(ix+i+0.5+((h&65535)/65536-0.5)*0.55)*size,Y=(iy+j+0.5+((h>>>16)/65536-0.5)*0.55)*size,a=x-X,b=y-Y;
    if(a*a+b*b>=lim*lim||h2(ix+i,iy+j,8729)>occ||-pvAway(n,X,Y)<w+0.94*rad)continue;
    m=mx(m,redFree(a,b,px,rad,hi(ix+i,iy+j,8730)))
  }
  return m
}
// Draws a vessel and its space over what lies there. Returns the share of the pixel they take.
let pvWall=3;   // (how thick the wall is that was drawn last)
function pvDraw(x,y,px,g,n,t,u){
  const deep=PV[n+2]===3;
  if(deep){if(dhOn&&dhGrade(n))return dhArteriole(x,y,px,g,n,t,u)}
  else if(caaOn&&!gPl){const a=caaGrade(PV[n],PV[n+1],3+PV[n+2],PV[n+13]===1);if(a&&PV[n+13]===1)return caaArteriole(x,y,px,g,n,t,u,a)}
  const A=PV,sp=pvSpace(n,t,u),c=aa(sp-g,px),pus=bmOn&&gPl===1;
  if(c<=0)return 0;
  const r=A[n+9],art=A[n+13]===1,w=art?mn(0.42*r,2.3+0.17*r):mn(0.34*r,1.7+0.06*r),q=-g,lum=r-w,sd=(A[n]*41+A[n+1]*7+A[n+2])|0,f=det(px,1.2,5),
    lab=gLab;
  pvWall=w;
  let E=0.03,H=0,R=0;
  gLab='Perivascular space';
  if(pus)E=0.03+0.13*bmReach(n,t);
  if(q>0){
    const v=aa(q,px);
    if(q>w+0.5){
      // The lumen: red cells one behind another, or none.
      gLab=deep?'Perforating arteriole · lumen':art?'Cortical arteriole · lumen':'Cortical venule · lumen';E=0.05;
      if(h2(sd,1,8727)<(art?0.45:0.8)){
R=px>=3?0.62:1.2*pvRed(x,y,px,n,w,mn(3.1,0.8*lum),0.86);E=0.12
      }
    }else{
      gLab=deep?'Perforating arteriole':art?'Cortical arteriole':'Cortical venule';E=art?0.72:0.52;H=0.04;
      if(A[n+4]===2){
        const th=atan2(u,t),rad=(r-q)*(0.5+0.5*A[n+10]);
        H=mix(0.17,0.04+mx(ringLoose(th,rad,mx(3,Math.round(TAU*lum/19)),w-q-(deep?1.55:0.7),4.8,1.05,px,1.95,0.18,sd,0.74),
          art&&(!deep||w>5.6)?ringLoose(th,rad,mx(3,Math.round(TAU*r/21)),(deep?0.42*w:0.62*w-0.5)-q,5.6,mn(1.25,0.3*w),px,1.8,0.28,sd+9,0.7):0),f)
      }else{
        // Cut along its length: long endothelial nuclei as far as the lumen goes, and in an arteriole the round ends of muscle cells.
        const far=u<0?0:5000,s=t+far,a=s/27,k=floor(a),z=hi(k,sd,8729),mid=(k+0.5+0.4*(((z>>>8)&255)/256-0.5))*27;
        let m=(z&255)<150&&mn(pvHalf(n,mid-far-8),pvHalf(n,mid-far+8))>w+0.6?nucl(s-mid,q-w+0.6,5.2+2.6*(z>>>24)/256,1.05,1,0,px,1.95,0.18):0;
        if(art){const j=floor(s/9.7),y1=hi(j,sd,8731),b=(j+0.5+0.5*(((y1>>>8)&255)/256-0.5))*9.7;if((y1&255)<140&&mn(pvHalf(n,b-far-2.3),pvHalf(n,b-far+2.3))>0.42*w+1.6)m=mx(m,nucl(s-b,q-0.42*w,1.5+0.8*(y1>>>24)/256,mn(1.45,0.34*w),1,0,px,1.8,0.25))}
        H=mix(0.17,0.04+m,f)
      }
    }
    E=mix(0.03,E,v);H*=v;R*=v
  }
  const k=c*det(px,9,PVX);
  if(pus&&px>=1.4)H+=0.20*bmReach(n,t)*(1-det(px,1.4,5.5))*(q>0?0:1);
  oE=mix(oE,E,k);oH=mix(oH,H,k);oR=mix(oR,R,k);oY*=1-k;cxCov=mx(cxCov,k);
  if(k<0.5)gLab=lab;
  if(pus)bmCuff(px,g,n,t,u);
  return k
}
