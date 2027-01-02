// ===== the subarachnoid space over the cerebrum: its trabeculae and its vessels =====
// Arteries and veins lie on the pia, over the crowns of the gyri and in the depth of the sulci, in the coronal and the sagittal section.
// Each is placed once: a site of a lattice moves off the pia and the arachnoid until the whole vessel has room, and draws in if it finds too little.
// Of two that would touch, one yields. All that follows from the place alone, so a vessel is the same at every magnification and in every case, and
// a lesion can thicken its wall, fill it with clot or surround it with pus at the coordinates where Normal shows it healthy.
//   LM holds the sites: lattice, i, j, plane, x, y (um), r (outer radius across), q (how much longer it is along the surface, where it is cut
// aslant), c, s (that direction), kind (0 none, 1 artery, 2 vein), wall (um) and whether it stands.
// mm outside the pia of the cerebrum in this section (negative inside). Swelling moves it (see swollenPia).
function piaAway(X,Y){return gPl===1?sdf(ngPia,X,Y):swOn?swollenAway(X,Y):sdf(S.cortex.pia,X,Y)}
const LMZ=[1180,452],LMF=13,LMQ=512,LM=new Float64Array(LMQ*LMF).fill(1e9);
// um from (X,Y) in mm to the nearest thing that bounds the fluid over the cerebrum: the pia, the strands under the arachnoid, or another organ.
// lmPia: um from the pia alone.
let lmPia=0;
function lmRoom(X,Y){
  const sag=gPl===1,cavity=sag?S.cavS:S.cav;
  lmPia=1000*piaAway(X,Y);
  let m=mn(lmPia,110-1000*sdf(cavity,X,Y));
  const L=sag?S.lmS:S.lmC;   // (each an outline and how far its organ reaches beyond it, mm)
  for(let i=0;i<L.length&&m>0;i++){const d=sdf(L[i][0],X,Y);if(d<L[i][0].band)m=mn(m,1000*(d-L[i][1]))}
  return m
}
// Where vessels are drawn at all: over the cerebrum, away from the cisterns at the base.
function lmHere(x,y){
  return gPl===1?y<101000&&(y<70000||x< -27500||x>39000):gPl===0&&y<111000&&abs(x)<67000&&(y<60000||abs(x)>13500)
}
function lmSite(k,i,j){
  const n=((i*37+j*601+k*977+gPl*331)&(LMQ-1))*LMF,A=LM;
  if(A[n]===k&&A[n+1]===i&&A[n+2]===j&&A[n+3]===gPl)return n;
  const size=LMZ[k],h=hi(i,j,8650+k),z=h2(i,j,8652+k),t=h2(i,j,8654+k),vein=h2(i,j,8656+k)<0.54;
  let x=(i+0.5+((h&65535)/65536-0.5)*0.62)*size,y=(j+0.5+((h>>>16)/65536-0.5)*0.62)*size;
  A[n]=k;A[n+1]=i;A[n+2]=j;A[n+3]=gPl;A[n+6]=0;A[n+10]=0;A[n+12]=1;
  if(!lmHere(x,y)||t>(k?0.72:0.9))return n;
  // A few large vessels, and more small ones.
  const want=k?(vein?17+34*z*z:15+25*z*z):(vein?84+230*z*z:72+158*z*z),clear=k?9:16,most=0.27*size;
  let m=lmRoom(x/1000,y/1000),p=lmPia,gone=0;
  for(let a=0;a<14;a++){
    // Keep off every surface, but stay near the pia, or for a few veins near the arachnoid.
    const need=want+clear,far=want+clear+(k?60:90)+130*h2(i,j,8658+k);
    const up=m<need?need-m:p>far&&!(vein&&t<0.12)?far-p:0;
    if(abs(up)<1.5)break;
    const e=24,s=up>0?1:-1;let a0,b0;
    if(up>0){a0=lmRoom((x+e)/1000,y/1000)-lmRoom((x-e)/1000,y/1000);b0=lmRoom(x/1000,(y+e)/1000)-lmRoom(x/1000,(y-e)/1000)}
    else{lmRoom((x+e)/1000,y/1000);a0=lmPia;lmRoom((x-e)/1000,y/1000);a0-=lmPia;lmRoom(x/1000,(y+e)/1000);b0=lmPia;lmRoom(x/1000,(y-e)/1000);b0-=lmPia}
    const l=hyp(a0,b0);if(l<1e-6)break;
    const step=mn(abs(up),0.09*size);
    if(gone+step>most)break;
    x+=s*step*a0/l;y+=s*step*b0/l;gone+=step;
    m=lmRoom(x/1000,y/1000);p=lmPia
  }
  const r=mn(want,m-clear);
  if(r<(k?11:44))return n;
  for(let a=0;a<4;a++)if(!lmHere(x+(a<2?(a?-1:1):0)*2.1*r,y+(a>1?(a>2?-1:1):0)*2.1*r))return n;
  // The long axis of an oblique cut runs along the surface.
  const e=0.03,a=piaAway(x/1000+e,y/1000)-piaAway(x/1000-e,y/1000),b=piaAway(x/1000,y/1000+e)-piaAway(x/1000,y/1000-e),l=hyp(a,b)||1,c=-b/l,s=a/l,o=h2(i,j,8660+k);
  let q=1.03+(o<0.72?0.34*o:1.15*(o-0.5));
  const end=u=>mn(lmRoom((x+u*c)/1000,(y+u*s)/1000),lmRoom((x-u*c)/1000,(y-u*s)/1000));
  if(q>1.08&&(end(q*r)<clear||end(0.7*q*r)<0.72*r+clear))q=1.03;
  A[n+4]=x;A[n+5]=y;A[n+6]=r;A[n+7]=q;A[n+8]=c;A[n+9]=s;A[n+10]=vein?2:1;
  A[n+11]=vein?mn(0.4*r,4.4+0.034*r):mn(0.42*r,7+0.125*r);A[n+12]=-1;
  return n
}
// Does it stand beside its neighbors? Large ones go first, then by lot.
function lmStands(k,i,j){
  const n=lmSite(k,i,j),A=LM;
  if(A[n+12]>=0)return A[n+12]===1&&A[n+10]>0?n:-1;
  const x=A[n+4],y=A[n+5],r=A[n+6]*A[n+7],w=hi(i,j,8662),size=LMZ[0];
  let ok=xaFar(x,y,r+22)?1:0;
  for(let g=0;g<=k&&ok;g++){
    const I=floor(x/LMZ[g]),J=floor(y/LMZ[g]);
    for(let b=-1;b<=1&&ok;b++)for(let a=-1;a<=1&&ok;a++){
      const u=I+a,v=J+b;
      if(g===k&&u===i&&v===j)continue;
      const m=lmSite(g,u,v);
      if(A[m+10]>0&&(g<k||hi(u,v,8662)>w)&&hyp(A[m+4]-x,A[m+5]-y)<A[m+6]*A[m+7]+r+(k?14:26))ok=0
    }
  }
  const t=lmSite(k,i,j);A[t+12]=ok;   // (a neighbor may have taken its slot in between)
  return ok?t:-1
}
// The vessel nearest to a point, within 100 um of it. lmN: its slot, -1 for none; lmG: um outside its outer edge (negative inside), measured across;
// lmTh: the angle round it. For each square of 320 um the vessels that come near are listed once: k, i, j, x, y, r, q, c, s.
let lmN=-1,lmG=1e9,lmTh=0;
const LBZ=320,LBQ=256,LBF=58,LB=new Float64Array(LBQ*LBF).fill(1e9);
function lmBin(I,J){
  const b=((I*31+J*173+gPl*97)&(LBQ-1))*LBF,B=LB;
  if(B[b]===I&&B[b+1]===J&&B[b+2]===gPl)return b;
  const cx=(I+0.5)*LBZ,cy=(J+0.5)*LBZ,A=LM,L=[];
  for(let k=0;k<2;k++){
    const u=floor(cx/LMZ[k]),v=floor(cy/LMZ[k]);
    for(let q=-2;q<=2;q++)for(let p=-2;p<=2;p++){
      const n=lmSite(k,u+p,v+q);
      if(!A[n+10]||hyp(A[n+4]-cx,A[n+5]-cy)>A[n+6]*A[n+7]+330)continue;
      const m=lmStands(k,u+p,v+q);
      if(m>=0&&L.length<54)L.push(k,u+p,v+q,A[m+4],A[m+5],A[m+6],A[m+7],A[m+8],A[m+9])
    }
  }
  B[b]=I;B[b+1]=J;B[b+2]=gPl;B[b+3]=L.length;for(let k=0;k<L.length;k++)B[b+4+k]=L[k];
  return b
}
function lmFind(x,y){
  lmN=-1;lmG=1e9;
  if(!lmHere(x,y))return 1e9;
  const b=lmBin(floor(x/LBZ),floor(y/LBZ))+4,B=LB,e=b+B[b-1];let w=-1;
  for(let m=b;m<e;m+=9){
    const dx=x-B[m+3],dy=y-B[m+4],r=B[m+5],u=(dx*B[m+7]+dy*B[m+8])/B[m+6],v=dy*B[m+7]-dx*B[m+8],g=hyp(u,v)-r;
    if(g<lmG&&g<100){lmG=g;lmTh=atan2(v,u);w=m}
  }
  if(w>=0&&lmG<40)lmN=lmSite(B[w],B[w+1],B[w+2]);
  return lmG
}
// The same among the large ones only, for low power, without the lists.
function lmFar(x,y){
  lmN=-1;lmG=1e9;
  const size=LMZ[0],I=floor(x/size-0.5),J=floor(y/size-0.5),A=LM;let P=0,Q=0;
  for(let b=0;b<2;b++)for(let a=0;a<2;a++){
    const n=lmSite(0,I+a,J+b);
    if(!A[n+10])continue;
    const dx=x-A[n+4],dy=y-A[n+5],R=A[n+6]*A[n+7]+200;
    if(dx*dx+dy*dy>R*R)continue;
    const m=lmStands(0,I+a,J+b);
    if(m<0)continue;
    const u=(dx*A[m+8]+dy*A[m+9])/A[m+7],v=dy*A[m+8]-dx*A[m+9],g=hyp(u,v)-A[m+6];
    if(g<lmG){lmG=g;lmTh=atan2(v,u);lmN=m;P=I+a;Q=J+b}
  }
  if(lmN>=0)lmN=lmSite(0,P,Q);
  return lmG
}
// Red cells in a small vessel n of the meninges, each whole: um of wall w.
function lmRed(x,y,px,n,w){
  const A=LM,cx=A[n+4],cy=A[n+5],R=A[n+6]-w,q=A[n+7],c=A[n+8],s=A[n+9],rad=3.35,size=2.14*rad,ix=floor(x/size),iy=floor(y/size),lim=1.15*rad+0.5*px+0.5;let m=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const h=hi(ix+i,iy+j,8666),X=(ix+i+0.5+((h&65535)/65536-0.5)*0.55)*size,Y=(iy+j+0.5+((h>>>16)/65536-0.5)*0.55)*size,a=x-X,b=y-Y;
    if(a*a+b*b>=lim*lim||h2(ix+i,iy+j,8676)>0.93)continue;
    const u=((X-cx)*c+(Y-cy)*s)/q,v=(Y-cy)*c-(X-cx)*s;
    if(hyp(u,v)<R-0.94*rad)m=mx(m,redFree(a,b,px,rad,hi(ix+i,iy+j,8677)))
  }
  return m
}
// Nuclei round a wall, never in step: each has its own length, tilt and place in its share of the circle, and some shares have none.
// arc: along the row; g: across it (0 in the middle of the row, positive outwards); n: how many shares.
let rlM=0;
function ringLoose(th,rad,n,g,a,b,px,dens,ves,sd,occ){
  const t=(th/TAU+0.5)*n,k=floor(t),near=t-k<0.5?-1:1;let h=0;rlM=0;
  for(let e=0;e<2;e++){
    const j=((k+(e?near:0))%n+n)%n,z=hi(j,sd,8664);
    if((z&255)/256>=occ)continue;
    const at=0.5+0.62*(((z>>>8)&255)/256-0.5),f=(t-k-(e?near:0)-at)*TAU/n*rad,l=a*(0.66+0.62*(z>>>24)/256),p=(((z>>>16)&255)/256-0.5);
    const tilt=0.13*p,m=nucl(f,g-1.1*b*p+tilt*f,mn(l,0.46*TAU/n*rad),b*(0.86+0.3*(((z>>>4)&15)/16)),1,0,px,dens,ves);
    if(m>h){h=m;rlM=nM}
  }
  return h
}
// ---- the wall ----
const LAE=0.70,LAH=0.060,LVE=0.50,LVH=0.045;   // an artery's and a vein's wall from far off (measured)
function lmWall(x,y,px,n){
  if(caaOn&&!gPl){const g=caaGrade(LM[n+1],LM[n+2],LM[n],LM[n+10]===1);if(g){caaArtery(x,y,px,n,g);return}}
  const A=LM,art=A[n+10]===1,R=A[n+6],w=A[n+11],q=A[n+7],sd=(A[n+1]*131+A[n+2]*17+(A[n]?7:0))|0,
    dep=-lmG,rr=R+lmG,rad=rr*(0.5+0.5*q),lum=R-w,small=R<52;
  if(rr<lum-1.6){ // the lumen. Arteries empty themselves after death more than veins do.
    if(bmOn&&gPl===1&&bmClotted(n)){bmLumen(x,y,px,n);return}
    gLab=art?'Leptomeningeal artery · lumen':'Leptomeningeal vein · lumen';
    if(art&&h2(sd,3,8665)>=0.4)oE+=0.035;
    else if(px<3&&lum<64&&!mpnMode){oR+=1.22*lmRed(x,y,px,n,w+0.6);oE+=0.14}
    else{const l=gLab;blood(x,y,px);if(gLab==='Blood')gLab=l.replace('lumen','blood')}
    return
  }
  gLab=art?'Leptomeningeal artery':'Leptomeningeal vein';
  if(px>=9){oE+=art?LAE:LVE;oH+=art?LAH:LVH;return}
  const f=det(px,1.4,5.5),s=lmTh*R*q,en=mn(2.3,1.2+0.11*w);   // (en: how deep the endothelium goes, so that its nuclei fit)
  let E,H=0.03;
  if(rr<lum+en){ // endothelium
    E=0.46;
    if(f)H=ringLoose(lmTh,rad,mx(4,Math.round(TAU*lum/23)),rr-lum-0.5*en+0.8,5.4,0.29*en+0.28,px,1.9,0.2,sd,0.74);
    H=mix(0.24,H,f);if(px<2)gLab+=' · endothelium'
  }else{
    const coat=art?mn(0.24*w+1.2,9):0.55*w;
    if(dep<coat){ // a thin adventitia, shared with the strands around it
      E=0.44+0.20*det(px,2,8)*(vnoise(dep/2.1+2*vnoise(s/33,sd,8667),s/61,8668)-0.5);
      if(f&&coat>3)H+=f*ringLoose(lmTh,rad,mx(4,Math.round(TAU*R/46)),dep-coat*0.5,6.1,mn(1.2,coat*0.3),px,1.8,0.2,sd+5,0.5);
      if(px<2.5&&art)gLab='Leptomeningeal artery · adventitia'
    }else if(art){
      const m0=lum+en,mw=w-coat-en,iel=small?0:line(abs(rr-m0-1.3-0.9*sin(s/3.3+2*vnoise(s/29,sd,8669))),0.85,px);
      const in0=small?0:3,m1=mw-in0,rows=mx(1,Math.round(m1/5.6)),lw=m1/rows,t=(rr-m0-in0)/lw,li=mn(rows-1,mx(0,floor(t))),mid=m0+in0+(li+0.5)*lw;   // (the muscle lies outside the lamina)
      E=0.77+0.19*det(px,1.4,6)*(vnoise((rr+1.4*sin(s/17))/2.7,s/37,8670)-0.5);
      if(f)H=mix(0.10,0.045+ringLoose(lmTh,mid*(0.5+0.5*q),mx(3,Math.round(TAU*mid*(0.5+0.5*q)/24)),rr-mid,7.4,mn(1.5,0.4*lw),px,1.75,0.3,sd+11*li+17,0.82),f);
      else H=0.10;
      if(iel>0){E=mix(E,1.02,iel);H*=1-iel}
      if(px<2.5)gLab=iel>0.5?'Leptomeningeal artery · internal elastic lamina':'Leptomeningeal artery · media'
    }else{ // a vein: a little muscle and collagen
      E=0.52+0.16*det(px,1.5,6)*(vnoise(rr/2.3,s/31,8671)-0.5);
      const row=w-coat-3.2;   // (room for a row of its own outside the endothelium)
      if(f&&row>1.3)H+=f*ringLoose(lmTh,rad,mx(4,Math.round(TAU*R/37)),rr-lum-2.9-0.5*row,6.6,mn(1.2,0.42*row),px,1.8,0.25,sd+3,0.62)
    }
  }
  oE+=E;oH+=H
}
// ---- the strands between them ----
// Bundles of collagen, each with its coat of flat cells, cross the fluid from vessel to pia and arachnoid. A strand is the border between two cells of a
// lattice, kept or left out as a whole; where it is alone it thins to a point. wbC: how much of the pixel it covers; wbX, wbY: across it, towards its
// middle, which lies wbD um away.
let wbC=0,wbX=0,wbY=1,wbD=0,wbW=0;
// As voro3, with the nine candidates of each of the two lattices kept apart (slot 0, 1), since every point asks both.
const lwSites=[new Float64Array(21).fill(1e9),new Float64Array(21).fill(1e9)];
function lmCells(slot,x,y,size,seed){
  const L=lwSites[slot],qx=x/size,qy=y/size,ix=floor(qx),iy=floor(qy),fx=qx-ix,fy=qy-iy;
  if(L[18]!==ix||L[19]!==iy||L[20]!==seed){
    L[18]=ix;L[19]=iy;L[20]=seed;
    for(let j=-1,p=0;j<=1;j++)for(let i=-1;i<=1;i++){const h=hi(ix+i,iy+j,seed);L[p++]=i+0.5+((h&65535)/65536-0.5)*0.94;L[p++]=j+0.5+((h>>>16)/65536-0.5)*0.94}}
  let a=1e9,b=1e9,c=1e9,bx=0,by=0,sx=0,sy=0;
  for(let p=0;p<18;p+=2){
    const cx=L[p]-fx,cy=L[p+1]-fy,d=cx*cx+cy*cy;
    if(d<a){c=b;b=a;sx=bx;sy=by;a=d;bx=cx;by=cy}else if(d<b){c=b;b=d;sx=cx;sy=cy}else if(d<c)c=d
  }
  vF=sqrt(a)*size;vF2=sqrt(b)*size;vF3=sqrt(c)*size;vDx=-bx*size;vDy=-by*size;wDx=-sx*size;wDy=-sy*size
}
function lmStrand(x,y,px,size,seed,occ,wide){
  const k=1.1/size,f=4.3/size,X=x+0.25*size*speck(x*k,y*k)+0.055*size*speck(x*f+19,y*f),Y=y+0.25*size*speck(x*k+57,y*k+31)+0.055*size*speck(x*f,y*f+43);
  lmCells(size>100?0:1,X,Y,size,seed);
  const a=vDx-wDx,b=vDy-wDy,l=hyp(a,b)||1,d=(vF2*vF2-vF*vF)/(2*l);
  wbC=0;
  if(d>wide+px)return 0;
  // (the two cells are known by the middle of the line between their seeds, the same from either side)
  const mx2=Math.round((2*X-vDx-wDx)*4),my2=Math.round((2*Y-vDy-wDy)*4),z=hi(mx2,my2,seed+1);
  if((z&1023)/1024>=occ)return 0;
  const w=wide*(0.34+0.66*((z>>>10)&255)/256)*sstep(0,0.13*size,vF3-vF2)*(1+0.25*speck(X/17,Y/17));
  wbX=a/l;wbY=b/l;wbD=d;wbW=w;
  return wbC=w>0.12?line(d,w,px):0
}
// Near the vessels, the pia and the arachnoid the strands are closer together.
function lmLoad(x,y){return 0.14+0.44*sstep(0.36,0.70,vnoise(x/610,y/540,8672))}
let lwE=0,lwH=0;
function lmWeb(x,y,px,load){
  lwE=lwH=0;
  const a=lmStrand(x,y,px,215,8673,0.92*load,4.6);
  if(a>0){
    // fibrils run the length of a strand
    const k=det(px,0.7,3.2);
    lwE=a*(0.47+(k?k*0.34*(vnoise(wbD/0.9+7,(x*wbY-y*wbX)/19,8697)-0.5):0));lwH=0.02*a;
    if(a>0.35)gLab='Arachnoid trabecula'
  }
  const b=px<6?lmStrand(x,y,px,83,8683,0.80*load,1.25)*det(px,2.5,6):0;
  if(b*0.36>lwE)lwE=0.36*b;
  // The flat cells of the strands. Each moves from its site to the middle of the strand beside it and lies along it.
  const f=det(px,1.4,5.5);
  if(f){
    voro(x,y,34,0.6,8693);
    const dx=vDx,dy=vDy,i=vI,j=vJ;
    if(vF<16&&h2(i,j,8694)<0.62){
      const v=unitOnce(i,j,8695+gPl,x-dx,y-dy,lmAlong);
      if(v>=0){
        const t=floor(v/1000)/100-PI,d=(v%1000)/50,c=cos(t),e=sin(t),
          n=nucl(dx-d*e,dy+d*c,5.6*(0.75+0.5*h2(i,j,8696)),1.35,c,e,px,1.8,0.24);
        if(n>0){lwH=mx(lwH,n*f);if(nM>0.5){lwE=mx(lwE,0.3);if(px<2)gLab='Leptomeningeal cell'}}
      }
    }
  }
}
function lmAlong(x,y){ // the direction of the strand near a site and how far away its middle lies, in one number; -1 for none
  if(lmStrand(x,y,12,215,8673,0.92*lmLoad(x,y),4.6)<=0||wbD>9||lmFind(x,y)<20)return -1;
  if(vF3-vF2<34)return -1;   // (where it thins out)
  lmRoom(x/1000,y/1000);if(lmPia<9)return -1;   // (it would reach into the pia)
  return floor((atan2(wbX,-wbY)+PI)*100)*1000+floor(wbD*50)
}
// The whole space: fluid, strands and vessels. CSE, CSH and CSR are its mean from far off, CSW that of fluid and strands alone.
const CSE=0.010,CSH=0.0055,CSR=0.046,CSW=0.0085;
function csf(x,y,px){
  gLab='Subarachnoid space';
  if(activeDisease&&(gPl===1?bmOn?bmPus(x,y,px):pathOn('naegleria')&&ngPus(x,y,px):!gPl&&pathOn('hsv')&&hvMeninges(x,y,px)))return;
  csfVessels(x,y,px)
}
function csfFluid(x,y,px,g){ // g: um from the nearest vessel
  const k=det(px,10,60);
  if(!k){oE+=CSW;return}
  lmWeb(x,y,px,lmLoad(x,y)+0.5*sstep(70,8,g));
  oE+=mix(CSW,lwE,k);oH+=lwH*k
}
function csfVessels(x,y,px){
  if(!lmHere(x,y)){csfFluid(x,y,px,1e3);return}
  const w=detL(px,90,360);   // the vessels are single dots until several share a pixel
  if(w<1){oE+=CSE*(1-w);oH+=CSH*(1-w);oR+=CSR*(1-w);if(!w)return}
  const e=oE,h=oH,r=oR;oE=oH=oR=0;
  const g=px<40?lmFind(x,y):lmFar(x,y),n=lmN,th=lmTh,c=aa(-g,px);
  if(c<1){csfFluid(x,y,px,g);oE*=1-c;oH*=1-c}
  if(c>0){
    const a=oE,b=oH,lab=gLab;oE=oH=0;lmN=n;lmG=g;lmTh=th;   // (the strands may have looked for a vessel of their own)
    lmWall(x,y,px,n);oE=a+c*oE;oH=b+c*oH;oR*=c;oY*=c;if(caaOn){oAmy*=c;oMarker*=c}if(c<0.5)gLab=lab;
    if(gliCoat)gliWall(px,g+LM[n+11],-g,c,th*LM[n+6])
  }
  oE=e+w*oE;oH=h+w*oH;oR=r+w*oR
}
