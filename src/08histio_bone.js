// Langerhans cell histiocytosis of the left parietal bone, and the
// symmetrical sclerosis of Erdheim–Chester disease about both knees.
// Marrow gives way at the scale of whole fat cells and of the precursors
// in the cords between them. Return the room beside a kept fat cell, or -1
// where the native marrow stays.
function hxMarrow(x,y,z,o,front){
  if(z>=165)return z;
  const mk=mkSide(x,y,o,front);
  voroB(x,y,78,0.9,36);
  const u=x-vDx,v=y-vDy,b=vB,keep=mk?mk<0:front(u,v)>0;
  if(!(b<6&&!mk?marrowCordSide(x,y,o,keep,front,true):keep))return -1;
  return mx(0,mx(b-2,z-95))
}

// ----- skull -----
// The hole is an ellipse with its centre beside the outer table, so the
// outer table is lost more widely than the inner. Periosteum and dura
// still cover it. Its margin is ragged. The infiltrate runs ahead of the
// bone loss through the marrow spaces of the diploë and leaves some fat
// cells behind. Trabeculae thin out over a millimetre or two and end as
// spicules within the lesion.
const LSC=3000; // µm within the hole where neither bone nor marrow is left
const LSK=1.27,LSO=7.24,LSI=2.8,LSE=5.8; // depth from the dural surface in mm: fibrous layers, then the two faces of the diploë
let lkA=0,lkT=0,lkM=0,lkN=0; // what lskField last found: what is left of the trabecula, the table, the front and trabN
function addHistioSkull(){
  hxSite(add('Skull',EL(23,7.45,10.6,4.9,0.06,1),0,lchSkull,{path:'lch',red:0.8,room:lchSkullRoom}))
}
function lskLevel(x,y){ // µm within the hole, before its margin is made ragged
  const dx=x-23000,dy=y-5400,z=(1-hyp((0.998*dx+0.06*dy)/7000,(0.998*dy-0.06*dx)/6400))*6400;
  return z<-4200||z>4200?z:z+760*(vnoise(x/2300,y/2100,8070)-0.5)
}
// Compact tables, with bays, spurs and a few islands along their edge.
function lskTable(x,y,E){
  return E>2200||E<-2200?E:E+1250*(vnoise(x/900,y/640,8071)-0.5)+620*(vnoise(x/290,y/240,8072)-0.5)+135*(vnoise(x/74,y/69,8073)-0.5)
}
// How far the infiltrate has advanced through the marrow spaces.
function lskFront(x,y,E){
  return E>LSC||E<-3400?E+900:E+900+2000*(vnoise(x/980,y/910,8074)-0.5)+850*(vnoise(x/290,y/270,8075)-0.5)
}
// Half the thickness of what is left of a trabecula, in units of trabN.
function lskPlate(x,y,E,M){
  if(M<250)return 0.07;
  const s=mx(sstep(700,250,M),sstep(1250,-350,E+2100*(vnoise(x/760,y/830,8076)-0.5)));
  if(s>0.995)return 0.07;
  // Breaks along its length, then bays in its surface.
  const a=0.135*s-0.065-sstep(0.995,0.8,s)*(0.016*vnoise(x/64,y/59,8077)+0.11*mx(0,vnoise(x/215,y/232,8091)-0.56));
  return a>0.018?a:a>0.0145?2.4*a-0.0252:0
}
// Above zero outside bone and below it within. The infiltrate also wears
// down the tables from the marrow side. face: µm into the table.
function lskSlab(x,y,E,M,face,out){
  const wear=M>0?sstep(0,900,M)*(330*vnoise(x/420,out?1:7,8078)+70*vnoise(x/88,out?1:7,8079)):0;
  return mx(lskTable(x,y,E),wear-face)
}
// Does this canal stay? Its surroundings decide, so that no canal is left
// alone in the infiltrate and none is hollowed out of sound bone.
let lskCanals=null;
function lskCanal(i,j,x,y,out){
  const k=((i+j*7)&31)*3;
  if(!lskCanals)lskCanals=new Float64Array(32*3).fill(-1e9);
  const p=lskCanals;
  if(p[k]!==i||p[k+1]!==j){
    let t=0;
    for(let q=0;q<7;q++){
      const R=q<6?62:0,u=x+R*cos(q*PI/3),v=y+R*sin(q*PI/3),e=lskLevel(u,v),D=sdf(S.cav,u/1000,v/1000);
      t+=mx(q<6?-90:-600,mn(90,lskSlab(u,v,e,lskFront(u,v,e),(out?D-LSE:LSI-D)*1000,out)*(q<6?1:9)))
    }
    p[k]=i;p[k+1]=j;p[k+2]=t<150?1:0
  }
  return p[k+2]
}
function lskField(x,y,E){
  const D=sdf(S.cav,x/1000,y/1000),M=lkM=lskFront(x,y,E);
  let foot=0;
  lkT=1e3;
  if(D>LSE-0.12||D<LSI+0.12){
    const out=D>4,face=(out?D-LSE:LSI-D)*1000;
    foot=sstep(180,400,face);
    lkT=lskSlab(x,y,E,M,face,out);
    if(lkT<200&&lkT>-200&&face>-30){
      // The canal of an osteon stays or goes whole, with its lining.
      voro(x,y,230,0.8,31);
      if(vF<90){
        const r=vF;
        lkT=lskCanal(vI,vJ,x-vDx,y-vDy,out)?mx(mn(lkT,r-38),-face):mx(lkT,56-r)
      }
    }
  }
  // The foot of a trabecula ends where the worn face of the table does.
  const n=lkN=E<2900?trabN(x,y):1,a=lkA=n>0.21?0:mx(0,lskPlate(x,y,E,M)-0.08*foot);
  return a?mn(lkT,(n-a)*900):n>0.21?mn(lkT,(n-0.07)*900):lkT
}
// The same in µm, by the local slope. It is only a lower bound far away.
function lskBone(x,y,E,lim=110){
  const f=lskField(x,y,E);
  if(!lim)return f*1.2; // the mean slope is enough for a wide pixel
  if(f>lim||f<-lim)return f*0.4;
  const a=lkA,t=lkT,M=lkM,n=lkN,u=lskField(x+2,y,lskLevel(x+2,y))-f,v=lskField(x,y+2,lskLevel(x,y+2))-f;
  lkA=a;lkT=t;lkM=M;lkN=n;
  return 2*f/mx(0.7,hyp(u,v))
}
// Marrow gives way by whole fat cells. What becomes of the patch of marrow
// (i,j) of the native lattice: 0 it is lost, -1 a patch of precursors
// stays, or the radius of the fat cell that stays.
const lsI=new Int32Array(1024).fill(-1e9),lsJ=new Int32Array(1024),lsV=new Float64Array(4096); // the last holds the answer, the centre and lskAround
let lsQ=-1e3,lsX=0,lsY=0,lsR=0,lsA=0,lsB=0,lsK=0,lsF=0; // the fat cell left at the front: µm inside it, position from its centre, radius, angle of its nucleus. Then the distance to the border of this patch, what becomes of it, and the distance from its centre
function lskSite(i,j){
  const k=(i&31)|((j&31)<<5),l=k*4;
  if(lsI[k]!==i||lsJ[k]!==j){
    const h=hi(i,j,36),x=(i+0.5+((h&65535)/65536-0.5)*0.9)*78,y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*78,
      D=sdf(S.cav,x/1000,y/1000),M=lskFront(x,y,lskLevel(x,y));
    // The infiltrate also spreads along the inner faces of the tables, so no
    // fat cell keeps a flat side against bone that is gone.
    let r=0;
    if(M+900*(vnoise(x/23,y/23,8080)-0.5)<=0&&(M<-400||D<LSE-0.045&&D>LSI+0.045))r=h2(i,j,37)<MWP?mwRad(i,j):-1;
    lsI[k]=i;lsJ[k]=j;lsV[l]=r<0?-1:r;lsV[l+1]=x;lsV[l+2]=y;lsV[l+3]=0
  }
  return lsV[l]
}
// Whether this patch and the eight round it all stay (1), are all lost (2)
// or differ (3). Only the last needs a closer look.
function lskAround(i,j){
  lskSite(i,j);
  const l=((i&31)|((j&31)<<5))*4+3;
  if(!lsV[l]){
    let n=0;
    for(let b=j-1;b<=j+1;b++)for(let a=i-1;a<=i+1;a++)if(lskSite(a,b))n++;
    lsV[l]=n>8?1:n?3:2
  }
  return lsV[l]
}
// A megakaryocyte of the native marrow stays only where all of it can: 1 if
// this point is in one that stays, -1 in one that is lost.
const lsM=new Float64Array(192).fill(-1e9);
function lskMega(x,y){
  voro(x,y,200,0.9,38);
  if(vF>=22)return 0;
  const i=vI,j=vJ,k=((i&7)|((j&7)<<3))*3;
  if(lsM[k]!==i||lsM[k+1]!==j){
    const X=x-vDx,Y=y-vDy;
    let m=0;
    if(h2(i,j,39)<0.9&&cellInr(i,j,200,0.9,38)>23&&fatRoom(X,Y)>3&&trabN(X,Y)>0.15){
      m=lskPatch(X,Y)?1:-1;
      for(let l=0;l<8&&m>0;l++)if(!lskPatch(X+22*cos(l*PI/4),Y+22*sin(l*PI/4)))m=-1
    }
    lsM[k]=i;lsM[k+1]=j;lsM[k+2]=m
  }
  return lsM[k+2]
}
function lskHold(x,y,cells){
  const m=cells?lskMega(x,y):0,h=lskPatch(x,y);
  if(m>=0||!h)return h;
  // The fat cells it lay against close over the place of a lost one.
  if(lsK>0){lsX=vDx;lsY=vDy;lsR=lsK;lsQ=mn(lsK-vF,vB-0.9);lsA=h2(vI,vJ,12)*TAU}
  return 0
}
function lskGone(x,y){return 1-lskHold(x,y,true)}   // (for the precursors)
// 1 where native marrow stays. A fat cell with the infiltrate on one side is
// no longer pressed flat there, and the cord on that side is lost. Such a
// cell is drawn here, whole and round.
function lskPatch(x,y){
  voroB(x,y,78,0.9,36);
  const i=vI,j=vJ,k=lskSite(i,j),n=lskSite(vNI,vNJ);
  lsQ=-1e3;lsB=vB;lsK=k;lsF=vF;
  if(k<0||k&&n)return 1;
  if(k){lsX=vDx;lsY=vDy;lsR=k;lsQ=k-vF;lsA=h2(i,j,12)*TAU}
  else for(let b=j-1;b<=j+1;b++)for(let a=i-1;a<=i+1;a++){
    const r=lskSite(a,b);
    if(r<=0)continue;
    const l=((a&31)|((b&31)<<5))*4,u=x-lsV[l+1],v=y-lsV[l+2],e=r-hyp(u,v);
    if(e>lsQ){lsQ=e;lsX=u;lsY=v;lsR=r;lsA=h2(a,b,12)*TAU}
  }
  return 0
}
// Room at this point, or -1 where the native marrow stays. The fat cell that
// this point is in or beside is left in lsQ.
function lskMarrow(x,y,M,o,whole,px){
  lsQ=-1e3;
  if(M>900)return (M-780)/3.5;
  if(M<-560)return -1;
  if(mwRed!==o.red)mwSet(o.red);
  voroB(x,y,78,0.9,36);
  const all=lskAround(vI,vJ);
  if(all===1)return -1;
  if(all===2)return mx(whole?8:0,mx(vB-2,(M-780)/3.5));
  const h=lskHold(x,y,px<8),q=lsQ,X=lsX,Y=lsY,r=lsR,a=lsA,b=lsB,k=lsK;
  if(h&&k>lsF+6)return -1;
  let room=q>-1?0:h;
  // Precursors are drawn below 7.5 µm per pixel.
  if(px<7.6&&q<=-1&&(h||k||b<6))room=marrowCordSide(x,y,o,!h,lskGone)?0:1;
  if(room){lsQ=-1e3;return -1}
  room=mn(k?0:b-2,-q-2);
  if(whole){
    if(room<11){
      // A cell may lie across two patches if the infiltrate has taken both.
      let l=0;
      if(q<-9)for(;l<6;l++)if(lskHold(x+10*cos(l*PI/3),y+10*sin(l*PI/3),true)||lsQ>-2)break;
      if(l>5)room=8
    }
  }else if(k)room=-q-2;
  lsQ=q;lsX=X;lsY=Y;lsR=r;lsA=a;
  return mx(0,mx(room,(M-780)/3.5))
}
// A fat cell left at the front, over what has just been drawn. The same
// membrane and nucleus as in the native marrow.
function lskFat(px,q,X,Y,r,a){
  const w=mn(px,16),s=q-w*w/(24*mx(r,12)),f=px>14?MWA(px):1,ci=f*aa(s,w),co=f*aa(s+0.9,w),cm=co-ci,cc=1-co;
  if(co<=0)return;
  const mH=MWMH*(1-det(px,2,4)),dm=0.85*0.67+0.7*mH,d=0.85*oE+0.7*oH+0.82*oR,D=cm*dm+cc*d,
    k=D>1e-5?-Math.log(ci+cm*exp(-dm)+cc*exp(-d))/D:1,
    n=px<4?1.9*aa((1-hyp((s-1)/1.5,abs(wrapA(atan2(Y,X)-a))*(r-q)/6.5))*1.5,px)*det(px,2,4):0;
  oE=0.03*ci+k*(cm*0.67+cc*oE);oH=n*ci+k*(cm*mH+cc*oH);oR*=k*cc;oMarker*=cc;
  if(co>0.5)gLab='Haematopoietic marrow'
}
// The periosteum and dura are thickened unevenly over the lesion, more so on
// the scalp side, and less towards its margin.
function lskEdge(x,D,E){
  const t=(LSO-D)*1000,b=(D-LSK)*1000,k=sstep(-150,1300,E);
  return t<b?t<420?t-24-k*(150*vnoise(x/530,3,8081)+48*vnoise(x/117,5,8082)):t-230:
    b<300?b-22-k*(66*vnoise(x/470,9,8081)+30*vnoise(x/104,11,8082)):b-120
}
// Osteoclasts sit in bays on the bone that is left. One square of the
// lattice holds the whole cell. Its centre is moved onto the surface.
const LOS=100;
let lskOcs=null,lkU=0,lkV=0,lkI=0,lkJ=0,lkW=0,lkH=0;
function lskOc(x,y,o){ // µm inside the osteoclast of this square, below zero outside
  const i=floor(x/LOS),j=floor(y/LOS),k=((i+j*11)&63)*8;
  if(!lskOcs)lskOcs=new Float64Array(64*8).fill(-1e9);
  const p=lskOcs;
  if(p[k]!==i||p[k+1]!==j){
    p[k]=i;p[k+1]=j;p[k+2]=0;
    const h=hi(i,j,8083),w=14.5+7.5*h2(i,j,8084);
    let X=(i+0.5+((h&65535)/65536-0.5)*0.3)*LOS,Y=(j+0.5+((h>>>16)/65536-0.5)*0.3)*LOS,nx=0,ny=0,ok=h2(i,j,8085)<0.86;
    for(let q=0;q<3&&ok;q++){
      const E=lskLevel(X,Y),f=lskField(X,Y,E),u=(lskField(X+2,Y,lskLevel(X+2,Y))-f)/2,v=(lskField(X,Y+2,lskLevel(X,Y+2))-f)/2,g=u*u+v*v;
      if(f>130||f<-130||g<0.04){ok=false;break}
      X-=f*u/g;Y-=f*v/g;nx=u/sqrt(g);ny=v/sqrt(g)
    }
    if(ok){
      const m=w+2,E=lskLevel(X,Y),D=sdf(S.cav,X/1000,Y/1000),
        on=(a,b)=>abs(lskBone(a,b,lskLevel(a,b)));
      ok=X>i*LOS+m&&X<(i+1)*LOS-m&&Y>j*LOS+m&&Y<(j+1)*LOS-m&&on(X,Y)<1.5&&on(X-9*ny,Y+9*nx)<4.5&&on(X+9*ny,Y-9*nx)<4.5&&
        lskEdge(X,D,E)>24&&lskBone(X+15*nx,Y+15*ny,lskLevel(X+15*nx,Y+15*ny))>9&&(D>LSE||D<LSI||lskMarrow(X+12*nx,Y+12*ny,lskFront(X,Y,E),o,false,1)>9);
      if(ok){p[k+2]=w;p[k+3]=X;p[k+4]=Y;p[k+5]=nx;p[k+6]=ny}
    }
  }
  const w=p[k+2];
  if(!w)return -1e3;
  const dx=x-p[k+3],dy=y-p[k+4],nx=p[k+5],ny=p[k+6];
  lkI=i;lkJ=j;lkW=w;lkH=8.6+3*h2(i,j,8086);
  lkU=dx*ny-dy*nx;lkV=dx*nx+dy*ny;
  return lkH*(1-hyp(lkU/w,(lkV-0.42*lkH)/lkH))
}
// u runs along the eroded surface and positive v into the soft tissue.
// The same cell profile is used in a resorption bay of the finger.
function bayOsteoclast(x,y,px,m,i,k,u,v,width,height,label){
  const w=det(px,1.5,8);
  let H=0;
  for(let j=0;j<6;j++){
    if(h2(i*7+j,k,8087)<0.14)continue;
    const U=u-width*((j%3)-1)*0.49+2.2*(h2(i*7+j,k,8088)-0.5),V=v-height*(j<3?0.38:0.92)+1.6*(h2(i*7+j,k,8089)-0.5);
    H=mx(H,nucl(U,V,2.55+0.4*h2(i*7+j,k,8090),2.55,1,0,px,1.8,0.5))
  }
  // The ruffled border faces the bottom of the bay.
  oE=mix(oE,0.73+w*(0.15*speck(x/1.1,y/1.1)+sstep(-1,-5,v)*(0.2+0.16*cos(u*4.2))),m);
  oH=mix(oH,mix(0.31,0.092+H,w),m);oR*=1-m;
  if(m>0.5){gLab=label+'osteoclast';oMarker=0}
}
function lchSkullRoom(x,y,o){
  const D=sdf(S.cav,x/1000,y/1000),E=lskLevel(x,y);
  if(E<-2600)return -1;
  if(D<LSK||D>LSO)return -20;
  if(E>LSC)return mn(lskEdge(x,D,E),E-LSC+40);
  let room=mn(lskEdge(x,D,E),lskBone(x,y,E));
  if(room<=0)return room;
  if(D<LSE&&D>LSI)room=mn(room,lskMarrow(x,y,lkM,o,true,1));
  return room<40?mn(room,-lskOc(x,y,o)):room
}
function lchSkull(x,y,px,d,o){
  const D=sdf(S.cav,x/1000,y/1000);
  if(D<1.2||D>=7.4)return false;
  const E=lskLevel(x,y);
  if(E<-2600)return false;
  if(E>LSC){
    // Nothing is left of the bone here.
    const edge=lskEdge(x,D,E);
    gLab=LCHN+'stroma';
    if(edge<0){gLab=D>4?'Periosteum':'Dense connective tissue';if(D<4)gOrg='Dura mater'}
    lchCells(x,y,px,edge,o,mix(0.76,0.40,sstep(0,120,edge)),29);return
  }
  const b=lskBone(x,y,E,px>14?0:12+2*px),a=lkA,slab=lkT,M=lkM,n=lkN,inner=D<LSE&&D>LSI;
  let oc=-1e3;
  if(px<10&&b<50&&b>-40)oc=lskOc(x,y,o);
  const oi=lkI,oj=lkJ,ou=lkU,ov=lkV,ow=lkW,oh=lkH;   // (the cells beside it ask for the room at their own middles)
  if(slab<=0&&oc<=-0.5*px)return false;
  if(b<=0&&oc<=-0.5*px&&M<=0)return false;
  let room=1e3,native=0,fq=-1e3,fx=0,fy=0,fr=0,fa=0;
  if(inner&&b>0){
    if(px>45){
      native=sstep(560,-280,M);
      if(native>0.98)return false
    }else{
      room=hxFar(lskMarrow(x,y,M,o,false,px),mx(1,M*0.3),px);
      if(room<0){if(n>=0.07)return obLeave(n,px);room=0}
      fq=lsQ;fx=lsX;fy=lsY;fr=lsR;fa=lsA
    }
  }
  const edge=lskEdge(x,D,E),bone=slab<=0?1:px>3?aa(-b,px):b<=0?1:0;
  if(bone<1){
    gLab=LCHN+'stroma';
    if(edge<0){gLab=D>4?'Periosteum':'Dense connective tissue';if(D<4)gOrg='Dura mater'}
    lchCells(x,y,px,mn(mn(room,edge),mn(px>8?mx(b,mn(60,M*0.3)*sstep(8,16,px)):b,-oc)),o,mix(0.76,0.40,sstep(0,120,edge)),29);
    if(fq>-1-0.5*px)lskFat(px,fq,fx,fy,fr,fa)
  }
  if(native){
    const h=oH,e=oE,r=oR,m=oMarker,l=gLab;
    oH=oE=oR=0;bone0(x,y,px,D);
    oH=mix(h,oH,native);oE=mix(e,oE,native);oR=mix(r,oR,native);oMarker=mix(m,oMarker,native);
    if(native<0.5)gLab=l
  }
  if(bone>0){
    const h=oH,e=oE,r=oR,m=oMarker,l=gLab;
    ocNear=0;oH=0;oE=0;oR=0;gLab='Trabecular bone';
    if(slab<=0){gLab='Cortical bone';oE=1.08;oH=0.11}
    else trabMatrix(x,y,px,n,mx(a,1e-3));
    // A thin basophilic line follows the scalloped surface.
    oH+=0.24*line(abs(b+1.1),0.7,px)*det(px,1.5,5);
    if(bone<1){oH=mix(h,oH,bone);oE=mix(e,oE,bone);oR=mix(r,oR,bone);oMarker=m*(1-bone);if(bone<0.5)gLab=l}
  }
  if(oc>-0.5*px)bayOsteoclast(x,y,px,aa(oc,px),oi,oj,ou,ov,ow,oh,LCHN)
}
function bone0(x,y,px,D){bone(x,y,px,mn(D-1.2,7.4-D),1.6,0.8)}

// ----- knees -----
// Bilateral, symmetrical and centred on the metadiaphysis. The epiphyses
// beyond the growth plate scar are spared. Thickened trabeculae with
// cement lines crowd a marrow of foamy histiocytes and collagen.
function addEcdBone(K){
  const s=K.s,q=(x0,y0,x1,y1)=>mkShape(s>0?[x0,y0,x1,y0,x1,y1,x0,y1]:[-x1,y0,-x0,y0,-x0,y1,-x1,y1],1.4,0.25),
    tr=(Y,y0,y1)=>{const u=(Y-y0)/(y1-y0);return sstep(0.1,0.3,u)*sstep(0.9,0.7,u)};
  function bone(name,sh,red,dep,ct,y0,y1,load){
    const o=hxSite(add(name,sh,0,ecdBone,{path:'ecd',red,room:ecdBoneRoom,load,dep,foam:0.62,
      ct:Y=>mix(1,ct,tr(Y,y0,y1)),tr:Y=>1-0.92*tr(Y,y0,y1)}));
    o.front=(x,y)=>ecdLevel(x,y,o)
  }
  // The ends follow the bowed line of the old growth plate.
  bone('Femur',q(64,1114,137,1236),0.3,K.dF,5,875,1265,(X,Y)=>{const u=(s*X-99)/27,y=Y+3.6*u*u;return sstep(1117,1143,Y)*sstep(1234,1223,y)});
  bone('Tibia',q(63,1286,130,1394),0.1,K.dT,4.5,1269,1639,(X,Y)=>{const u=(s*X-98)/27,y=Y-2.6*u*u;return sstep(1288,1300,y)*sstep(1392,1364,Y)})
}
function ecdLevel(x,y,o){ // µm within the infiltrate, with islands of preserved marrow
  const L=o.load((x+2600*(vnoise(x/7100,y/6900,8049)-0.5))/1000,(y+7400*(vnoise(x/8600,y/11900,8050)-0.5))/1000);
  if(L<=0)return -500;
  // The finer noise is left out where it cannot bring the edge near.
  const z=1450*(L*0.56-0.47+0.62*(vnoise(x/2650,y/3420,8040)-0.13));
  return z<-400||z>500?z:z+246*(vnoise(x/640,y/690,8041)-0.5)+90*(vnoise(x/170,y/181,8042)-0.5)
}
// Half the thickness of a trabecula in the units of trabN. New bone is laid
// down most heavily against the cortex.
function ecdPlate(x,y,o,z,depth,n){
  if(n>0.49)return 0.33; // clear of the thickest plate
  const Y=y/1000,k=sstep(20,900,z)*o.load(x/1000,Y);
  return 0.07*o.tr(Y)+k*(0.047+0.085*vnoise(x/1180,y/1640,8043)+0.022*(vnoise(x/205,y/231,8044)-0.5)+0.12*sstep(1500,0,depth))
}
function ecdBoneRoom(x,y,o){
  const X=x/1000,Y=y/1000,depth=(o.dep(X,Y)-o.ct(Y))*1000;
  if(depth<4)return -1;
  const z=ecdLevel(x,y,o);
  if(z<=0)return -1;
  const n=trabN(x,y),a=ecdPlate(x,y,o,z,depth,n);
  if(n<=a)return -1;
  let room=hxMarrow(x,y,z,o,o.front);
  if(room<0)return -1;
  return mn(mn(room,depth-4),n-a>0.12?1e3:trabD(x,y,a,n)-5.5)
}
function ecdBone(x,y,px,d,o){
  const X=x/1000,Y=y/1000,dep=o.dep(X,Y);
  if(dep<1.3)return false;
  const depth=(dep-o.ct(Y))*1000;
  if(depth<=0)return false;
  const z=ecdLevel(x,y,o);
  if(z<= -120)return false;
  const n=trabN(x,y),native=0.07*o.tr(Y);
  if(z<=0&&(n<native||px>14))return false;
  const a=ecdPlate(x,y,o,mx(z,0),depth,n);
  if(n<native&&z>0&&z<20)return false;
  let room=z;
  if(n>=a){
    room=px>14?z:hxFar(hxMarrow(x,y,z,o,o.front),z,px);
    if(room<0)return obLeave(n,px)
  }
  // Far off, the share of bone in a pixel eases across its edge.
  if(px>18){
    const q=1000*(n-a),band=0.5*px,b=sstep(band,-band,q),w=detL(px,18,96);
    ecdBoneFar(x,y,px,b);
    if(!w)return;
    const h=oH,e=oE,l=gLab;oH=0;oE=0;
    ecdBoneDetail(x,y,px,o,n,a,room,depth);
    oH=mix(h,oH,w);oE=mix(e,oE,w);if(w<0.5)gLab=l;return
  }
  ecdBoneDetail(x,y,px,o,n,a,room,depth)
}
function ecdBoneFar(x,y,px,b){
  const t=ecdFoam(x,y,{foam:0.62});
  oH=mix(0.05+0.055*t,0.125,b);oE=mix(0.62-0.33*t,1.03,b);
  oMarker=hxStain()===4?0.395*t*(1-b):0;
  gLab=ECDN+(b>0.5?'thickened trabecula':'fibrosis and foamy histiocytes')
}
function ecdBoneDetail(x,y,px,o,n,a,room,depth){
  ocNear=0;
  if(n<a){
    gLab=ECDN+'thickened trabecula';
    trabMatrix(x,y,px,n,a);
    // Scalloped cement lines record successive episodes of remodelling.
    const w=det(px,2,9);
    if(w){
      const t=(n/a)*3.4+1.15*vnoise(x/61,y/66,8045)+0.36*vnoise(x/19,y/21,8046),f=t-floor(t),
        g=mn(f,1-f)*a*1000/3.4;
      oH+=0.42*w*line(g,1.0,px)*sstep(0.98,0.9,n/a)
    }
    return
  }
  if(n-a<0.03&&px<14){
    const b=trabD(x,y,a,n),w=2.7+5.6*sstep(0.5,0.76,vnoise(x/176,y/163,8047));
    if(b<w){trabLine(x,y,px,b,w);return}
    room=mn(room,b-5.5)
  }
  gLab=ECDN+'fibrosis';
  ecdCells(x,y,px,mn(room,depth-4),o,0.66,8048)
}
