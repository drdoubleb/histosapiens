// Untreated Graves disease. One surface, the basement membrane, separates
// the stroma from the epithelium. Broad infoldings, the row of nuclei, the
// vessels and the vacuoles in the colloid are all placed from it.
const GRV='Graves disease · ';
// Numbers kept for each fold, then the pitch in µm of the follicles, candidate
// nuclei, vacuoles, stromal cells and vessels, and of cells in the eye muscles.
const GRVS=11,GRVP=338,GRVN=4.4,GRVV=7.6,GRVC=7.9,GRVL=31,GRVI=8.6;
let grvO=null;                               // the gland being drawn
let grvB=0,grvNx=0,grvNy=0;                  // distance and direction to the middle of the nearest stroma
let grvLine=0;                               // distance to the line shared with the next large follicle
let grvI=0,grvJ=0,grvEp=0,grvT=0,grvF=0;     // follicle, height of its epithelium, place along its surface, and which fold (-1 for a small follicle)
// Recent folds, small follicles, cells and vessels of one gland. They are set
// up when the case is first drawn and given back with it.
let grvKey=null,grvN=null,grvFold=null,grvSmall=null,grvSites=null,grvDepths=null,grvHeights=null,grvNuc=null,grvVes=null,grvCell=null;
function grvPrepare(o){
  if(!grvKey){
    grvKey=new Float64Array(16);grvN=new Int32Array(8);grvFold=new Float64Array(8*12*GRVS);
    grvSmall=new Float64Array(1024*5);grvSites=new Float64Array(8192);grvDepths=new Float64Array(4096);grvHeights=new Float64Array(4096);
    grvNuc=new Float64Array(4096*5);grvVes=new Float64Array(1024*9);grvCell=new Float64Array(2048*5);
    retainGeometry('graves',()=>{grvO=grvKey=grvN=grvFold=grvSmall=grvSites=grvDepths=grvHeights=grvNuc=grvVes=grvCell=null})
  }
  grvO=o;
  for(const a of [grvKey,grvSmall,grvSites,grvNuc,grvVes,grvCell])a.fill(NaN)
}
// Up to 12 folds in each of eight recent follicles. Long folds alternate
// with broad, low cushions.
function grvFolds(i,j,rad){
  const k=(i+3*j)&7,m=k*12*GRVS;
  if(grvKey[2*k]===i&&grvKey[2*k+1]===j)return k;
  grvKey[2*k]=i;grvKey[2*k+1]=j;
  const active=0.45+0.55*h2(i,j,31002),n=grvN[k]=2*mx(1,mn(6,Math.round(rad/(56-15*active))));
  for(let f=0,p=m;f<n;f++,p+=GRVS){
    const q=hi(i+57*f,j-31*f,31003),r=hi(i-23*f,j+71*f,31019),u=(q&255)/255,v=((q>>>8)&255)/255,w=((q>>>16)&255)/255,z=(q>>>24)/255,
      a=((f+0.5+0.56*(u-0.5))/n-0.5)*TAU,low=f&1;
    grvFold[p]=cos(a);grvFold[p+1]=sin(a);
    grvFold[p+3]=low?15+27*w*active:6.5+10*w*w;               // half-width of the stroma
    grvFold[p+2]=rad*(1-active*(low?0.04+0.3*v:0.33+0.38*v))+(low?grvFold[p+3]*0.7:0);   // where the tip starts to round
    grvFold[p+4]=11+17*z;grvFold[p+5]=TAU*w;grvFold[p+6]=48+37*u;
    // A side bud on most of the longer folds.
    grvFold[p+7]=low?1e6:19+48*((r&255)/255);
    grvFold[p+8]=(r&256?1:-1)*(10+7*((r>>>16)&255)/255);
    grvFold[p+9]=7+7*(r>>>24)/255;
    grvFold[p+10]=sin(rad/grvFold[p+6]+grvFold[p+5])}
  return k
}
// Lymphoid tissue lies in the septa and between follicles. Some of it has
// germinal centres. grvAgg is µm inside its uneven outline.
let grvAR=0,grvAx=0,grvAy=0,grvAc=1,grvAs=0;
const grvAggAt=(x,y,u,v)=>grvAR*lyO(x,y)+26*(vnoise(x/34,y/37,31033)-0.5)-hyp(u,v);
function grvAgg(x,y){
  voro(x,y,4700,0.74,31030);
  const z=h2(vI,vJ,31031),R=z<0.66?165+270*h2(vI,vJ,31032):0;
  if(!R||vF>1.7*R+300)return -1e3;
  const cx=x-vDx,cy=y-vDy;
  if(grvO.room(cx,cy)<R+320)return -1e3;
  const a=TAU*z,c=cos(a),s=sin(a);
  grvAx=(vDx*c+vDy*s)*0.86;grvAy=(vDy*c-vDx*s)*1.13;grvAR=R;grvAc=c;grvAs=s;
  return grvAggAt(x,y,grvAx,grvAy)
}
// Room for a follicle: µm to the capsule, a septum or lymphoid tissue.
function grvRoom(x,y,agg=grvAgg(x,y)){
  return mn(mn(grvO.room(x,y),thyLobule(x,y,0,true)),-agg-4)
}
// µm of clear stroma around a point, for the cells and vessels in it.
function grvClear(x,y){
  const room=grvRoom(x,y);
  return room<0?room:mn(-grvSurface(x,y,room),room)
}
// The large follicles: µm above their basement membrane, negative outside.
function grvOuter(x,y,room){
  if(room<0){grvB=1e3;grvF=0;grvLine=room;return room-4.4}
  const X=x+44*(vnoise(x/137,y/129,31004)-0.5)+13*(vnoise(x/43,y/47,31020)-0.5),
    Y=y+44*(vnoise(x/131,y/139,31005)-0.5)+13*(vnoise(x/45,y/41,31021)-0.5);
  unitBorder(X,Y,GRVP,0.94,31001,62,1);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  grvI=i;grvJ=j;grvB=grvLine=vB;grvNx=vNx;grvNy=vNy;grvF=0;
  // Some sites have no large follicle at all. Depth there still counts from
  // the rounded walls of the neighbors, so both sides agree at the border.
  if(h2(i,j,31006)<0.21)return -4.4-mn(2*vB-vBS,room);
  let d=mn(vBS,room)-4.4;
  grvEp=15.4+4.8*h2(i,j,31008);
  const rad=cellInr(i,j,GRVP,0.94,31001),k=grvFolds(i,j,rad),end=k*12*GRVS+grvN[k]*GRVS;
  grvT=atan2(dy,dx)*rad*1.12;
  for(let p=k*12*GRVS;p<end;p+=GRVS){
    const a=grvFold[p],b=grvFold[p+1],u=dx*a+dy*b,along=u-grvFold[p+2];
    if(along<-95)continue;
    const phase=grvFold[p+5],v=dy*a-dx*b-grvFold[p+4]*(sin(u/grvFold[p+6]+phase)-grvFold[p+10]),
      e=along>0?abs(v):hyp(along,v);
    if(e>105)continue;
    // The core widens into the wall. Its two sides swell and narrow separately.
    const swell=2.7*sin(u/10.4+phase+2.1*sstep(-9,9,v))*sstep(0,15,along),
      core=grvFold[p+3]+swell+2.6*sstep(34,6,along)+8*sstep(0.76,1.08,u/rad),
      bud=hyp(along-grvFold[p+7],v-grvFold[p+8])-grvFold[p+9],s=sMin(e-core,bud,7);
    if(s<d){
      grvT=along>0?u:grvFold[p+2]-(core+8)*atan2(-along,abs(v));grvF=p+1;
      grvB=abs(v);grvNx=v>0?b:-b;grvNy=v>0?-a:a}
    d=sMin(d,s,15)
  }
  return d
}
// µm above the nearest basement membrane: negative in the stroma, 0 to
// grvEp in the epithelium. Small follicles fill the stroma wherever it is
// thick, so broad folds and the gaps left between large follicles hold
// clusters. None crosses the line between two large sites.
function grvSurface(x,y,room=grvRoom(x,y)){
  const d=grvOuter(x,y,room),li=grvI,lj=grvJ;
  if(d>-2.8||room<3)return d;
  const X=x+7*speck(x/19,y/19),Y=y+7*speck(y/19+31,x/19);
  const wall=grvWall(X,Y)-2.2,i=vI,j=vJ,b=vB,nx=vNx,ny=vNy,a=atan2(vDy,vDx),
    // Between two large follicles it closes before the gap is too narrow.
    e=-d-5.2,line=grvLine-0.8,s=sMin(wall,mn(mn(e,line)-0.7*mx(0,8-e-line),room-4.4),13);
  const m=grvFits(i,j,X-vDx,Y-vDy);
  if(grvSmall[m+2]>-17||grvSmall[m+3]!==li||grvSmall[m+4]!==lj)return d;
  if(b<grvB){grvB=b;grvNx=nx;grvNy=ny}
  grvF=-1;grvI=i;grvJ=j;grvEp=9.4+3*h2(i,j,31008);grvT=a*24;
  return mx(d,s)
}
// µm to the nearest side of a small follicle. All sides within 14 µm round a
// corner together, so a very short one leaves no spur.
function grvWall(x,y){
  unitBorder(x,y,56,0.92,31007);
  if(vB>=14)return vB;
  let t=0;
  for(let p=(31007&15)*80+6,end=p+72;p<end;p+=3){const q=14-sides[p+2]+sides[p]*vDx+sides[p+1]*vDy;if(q>0)t+=q*q}
  return 14-sqrt(t)
}
// Is there room for a small follicle at this site? Ask at its centre, once,
// and note the large site around it. A corner that reaches into the next
// large site is left as stroma. The centre is that of the lattice, taken
// back through the gentle warp.
function grvFits(i,j,x,y){
  const k=((i*7+j*37)&1023)*5;
  if(grvSmall[k]!==i||grvSmall[k+1]!==j){
    const b=grvB,nx=grvNx,ny=grvNy,ep=grvEp,t=grvT,f=grvF,fi=grvI,fj=grvJ;
    [x,y]=[x-7*speck(x/19,y/19),y-7*speck(y/19+31,x/19)];
    grvSmall[k]=i;grvSmall[k+1]=j;grvSmall[k+2]=mx(grvOuter(x,y,grvRoom(x,y)),-grvLine-4.4);
    grvSmall[k+3]=grvI;grvSmall[k+4]=grvJ;
    grvB=b;grvNx=nx;grvNy=ny;grvEp=ep;grvT=t;grvF=f;grvI=fi;grvJ=fj
  }
  return k
}
// The centre of a lattice site, the same to the last digit from every pixel.
function grvSeat(i,j,size,jit,seed){
  const h=hi(i,j,seed);
  return [(i+0.5+((h&65535)/65536-0.5)*jit)*size,(j+0.5+((h>>>16)/65536-0.5)*jit)*size]
}
// How far a point lies from that centre, for loops over every site in reach.
// The two nearest sites are not enough: both can be empty beside a third.
let grvDx=0,grvDy=0;
function grvOff(x,y,i,j,size,jit,seed){
  const h=hi(i,j,seed);
  grvDx=x-(i+0.5+((h&65535)/65536-0.5)*jit)*size;grvDy=y-(j+0.5+((h>>>16)/65536-0.5)*jit)*size;
  return hyp(grvDx,grvDy)
}
// The surface at the centre of a cell or a vacuole, kept by lattice site so
// that a magnified field asks once for each.
function grvAt(i,j,x,y,vacuole){
  const k=((i*7+j*61+(vacuole?1977:0))&4095),q=vacuole?-j-1:j;
  if(grvSites[2*k]!==i||grvSites[2*k+1]!==q){
    if(vacuole)[x,y]=grvSeat(i,j,GRVV,0.88,31015);
    grvSites[2*k]=i;grvSites[2*k+1]=q;grvDepths[k]=grvSurface(x,y);grvHeights[k]=grvEp
  }
  return k
}
// Nuclei. Candidates on a fine lattice are drawn down to the base of the
// cells, then thinned where two stand too close. The one that yields depends
// on the pair, never on the order of drawing. Slots hold i, j, a state
// (0 none, 1 undecided, 2 kept, 3 yields) and the centre.
function grvSeed(i,j){
  const k=((i*13+j*67)&4095)*5;
  if(grvNuc[k]===i&&grvNuc[k+1]===j)return k;
  const q=hi(i,j,31016),X=(i+0.5+((q&255)/255-0.5)*0.72)*GRVN,Y=(j+0.5+((q>>>8&255)/255-0.5)*0.72)*GRVN,
    a=grvAt(i,j,X,Y,false),s=grvDepths[a],ep=grvHeights[a];
  let state=0,x=0,y=0;
  if(s>2.7&&s<mn(10,ep-1)){
    // Small follicles have lower cells, and nuclei closer to the base. The
    // second step settles a nucleus in a corner, clear of both walls.
    const aim=4+mx(0,s-4)*(ep<14?0.14:0.34);
    let c=0,h=0,t=s;
    x=X;y=Y;
    for(let n=0;n<2;n++,t=grvSurface(x,y)){
      const u=grvSurface(x+1.3,y)-t,v=grvSurface(x,y+1.3)-t,l=hyp(u,v)||1,g=mx(0.6,l/1.3);   // (g: how steep the depth is here)
      c=u/l;h=v/l;x+=c*(aim-t/g);y+=h*(aim-t/g)}
    // A pixel looks two sites away, so no nucleus may settle farther than that.
    if(t>2.9&&t<9&&mx(abs(x-(i+0.5)*GRVN),abs(y-(j+0.5)*GRVN))<7.1){
      const r=2.95+0.6*(q>>>24)/255,e=0.71*r;
      state=1;
      for(const [m,n] of [[-r,0],[0,r],[0,-r],[-e,e],[-e,-e]])if(grvSurface(x+c*m-h*n,y+h*m+c*n)<-0.3)state=0}
  }
  grvNuc[k]=i;grvNuc[k+1]=j;grvNuc[k+2]=state;grvNuc[k+3]=x;grvNuc[k+4]=y;
  return k
}
function grvNucleus(i,j){ // its slot, or -1 if there is none here
  const k=grvSeed(i,j),state=grvNuc[k+2];
  if(state!==1)return state===2?k:-1;
  const x=grvNuc[k+3],y=grvNuc[k+4],q=hi(i,j,31016)>>>0;
  let keep=2;
  for(let b=-2;keep===2&&b<3;b++)for(let a=-2;a<3;a++){
    if(!a&&!b)continue;
    const z=hi(i+a,j+b,31016)>>>0;
    if(z<q||z===q&&(b<0||!b&&a<0))continue;
    const o=grvSeed(i+a,j+b);
    if(!grvNuc[o+2]||hyp(grvNuc[o+3]-x,grvNuc[o+4]-y)>5.7)continue;
    if(grvNucleus(i+a,j+b)>=0){keep=3;break}}
  const t=grvSeed(i,j);   // (a neighbour can share this slot)
  grvNuc[t+2]=keep;
  return keep===2?t:-1
}
// Congested capillaries and venules, each a whole profile. A site moves to
// the middle of the stroma beside it, then takes the width and length that
// fit there. Slots hold i, j, centre, direction, half-length and half-width.
function grvVessel(i,j){
  const k=((i*11+j*45)&1023)*9;
  if(grvVes[k]===i&&grvVes[k+1]===j)return k;
  const q=hi(i,j,31010),z=hi(i,j,31022);
  grvVes[k]=i;grvVes[k+1]=j;grvVes[k+7]=0;grvVes[k+8]=-1;
  let x=(i+0.5+((q&255)/255-0.5)*0.7)*GRVL,y=(j+0.5+((q>>>8&255)/255-0.5)*0.7)*GRVL;
  if(grvSurface(x,y)>15||grvB>19)return k;
  // Most infoldings have no vessel of their own. Each fold decides once.
  if(grvF>0&&h2(grvI*12+(grvF-1)%(12*GRVS)/GRVS,grvJ,31053)<0.74)return k;
  x+=grvNx*grvB;y+=grvNy*grvB;
  const depth=grvClear(x,y)-1.1,c=-grvNy,s=grvNx,small=(q>>>24)<205,
    w=mn(depth,small?3.1+2.2*((q>>>16)&255)/255:7+7*((q>>>16)&255)/255);
  if(w<2.5||grvB>6)return k;
  let l=small?4+9*(z&255)/255:w*((z&255)/255);
  for(let n=0;l&&n<3;n++){
    let fits=true;
    for(let a=-1;fits&&a<=1;a+=0.5)fits=!a||grvClear(x+a*c*l,y+a*s*l)>w+0.6;
    if(fits)break;
    l=n<2?l*0.55:0}
  grvVes[k+2]=x;grvVes[k+3]=y;grvVes[k+4]=c;grvVes[k+5]=s;grvVes[k+6]=l;grvVes[k+7]=w;
  return k
}
// µm inside vessel k, and the place along and across it.
let grvU=0,grvV=0;
function grvIn(k,x,y){
  const dx=x-grvVes[k+2],dy=y-grvVes[k+3],l=grvVes[k+6];
  grvU=dx*grvVes[k+4]+dy*grvVes[k+5];grvV=dy*grvVes[k+4]-dx*grvVes[k+5];
  return grvVes[k+7]-hyp(mx(0,abs(grvU)-l),grvV)
}
// Of two vessels that would touch, one stays.
function grvOpen(i,j){
  const k=grvVessel(i,j);
  if(!grvVes[k+7])return -1;
  if(grvVes[k+8]<0){
    const x=grvVes[k+2],y=grvVes[k+3],c=grvVes[k+4],s=grvVes[k+5],l=grvVes[k+6],w=grvVes[k+7]+1.8,q=hi(i,j,31023);
    let keep=1;
    for(let b=-2;keep&&b<3;b++)for(let a=-2;keep&&a<3;a++){
      if(!a&&!b||hi(i+a,j+b,31023)<q)continue;
      const o=grvVessel(i+a,j+b);
      if(grvVes[o+7]&&(grvIn(o,x,y)>-w||grvIn(o,x+c*l,y+s*l)>-w||grvIn(o,x-c*l,y-s*l)>-w))keep=0}
    // A neighbour can share this slot of the cache.
    const t=grvVessel(i,j);grvVes[t+8]=keep;return keep?t:-1
  }
  return grvVes[k+8]?k:-1
}
let grvW=-1;
function grvNear(x,y){ // µm inside the nearest vessel, which is left in grvW
  const i0=floor(x/GRVL),j0=floor(y/GRVL);let best=-9;grvW=-1;
  for(let j=j0-2;j<=j0+2;j++)for(let i=i0-2;i<=i0+2;i++){
    const k=grvOpen(i,j);
    if(k<0||hyp(x-grvVes[k+2],y-grvVes[k+3])>grvVes[k+6]+grvVes[k+7]+5)continue;
    const d=grvIn(k,x,y);
    if(d>best){best=d;grvW=k}}
  return best
}
function grvBlood(k,px){ // packed red cells: in single file in a capillary, whole against the wall of a venule
  const w=grvVes[k+7],l=grvVes[k+6];grvIn(k,gX,gY);
  const u=grvU,v=grvV,key=grvVes[k]*31+grvVes[k+1];let m=0;
  if(w<5.4){
    const r=mn(3.5,w-0.15),step=r*1.86,p=(u+l+w)/step,c=floor(p);
    for(let a=c-1;a<=c+1;a++){
      const at=(a+0.5)*step-l-w;
      if(abs(at)<l+w-r+0.9)m=mx(m,redCut(u-at,v-(w-r)*sin(9*a+key),px,r,hi(a,key,31024),0.94))}
    return m
  }
  const i0=floor(u/6.1),j0=floor(v/6.1);
  for(let j=j0-1;j<=j0+1;j++)for(let i=i0-1;i<=i0+1;i++){
    const q=hi(i,j,key),a=(i+0.5+((q&255)/255-0.5)*0.5)*6.1,b=(j+0.5+((q>>>8&255)/255-0.5)*0.5)*6.1;
    if((q>>>16&255)<238&&w-hyp(mx(0,abs(a)-l),b)>2.7)m=mx(m,redFree(u-a,v-b,px,3.35,q))}
  return m
}
// Lymphocytes gather in patches. Keep each cell's direction, kind and
// spindle length, or note that none fits.
function grvStromal(i,j){
  const k=((i*17+j*89)&2047)*5;
  if(grvCell[k]===i&&grvCell[k+1]===j)return k;
  grvCell[k]=i;grvCell[k+1]=j;grvCell[k+3]=0;
  const [cx,cy]=grvSeat(i,j,GRVC,0.8,31011);
  const z=h2(i,j,31012),patch=mx(sstep(0.42,0.78,vnoise(cx/610,cy/540,31026)),sstep(-190,-15,grvAgg(cx,cy)));
  if(z>0.5+0.4*patch)return k;
  const round=z<0.13+0.6*patch,clear=grvClear(cx,cy);
  if(clear<(round?3.6:2))return k;
  let a=atan2(grvNx,-grvNy);
  const blood=grvNear(cx,cy);
  if(blood>(round?-3.1:-2))return k;
  if(!round){
    // Follow the actual bend of the wall, including the rounded tip of a
    // fold. Deeper in the core the spindles have more room to turn.
    const u=grvClear(cx+2,cy)-grvClear(cx-2,cy),v=grvClear(cx,cy+2)-grvClear(cx,cy-2);
    if(u*u+v*v>1)a=atan2(u,-v);
    a+=(h2(i,j,31055)-0.5)*(0.55+1.16*sstep(3,14,clear));
    grvCell[k+4]=3.1+1.3*h2(i,j,31056)
  }
  grvCell[k+2]=a;
  // Each cell is whole: a spindle nucleus at both ends, a round one all round.
  const plasma=round&&z<0.05+0.13*patch&&clear>4.6,R=round?plasma?4.1:2.7:grvCell[k+4]-0.4;
  for(let b=0;b<8;b+=round?1:4){
    const x=cx+R*cos(a+b*PI/4),y=cy+R*sin(a+b*PI/4);
    if(grvClear(x,y)<(round?0:1.1)||!round&&blood>-5&&grvIn(grvW,x,y)>-1.1)return k
  }
  grvCell[k+3]=round?plasma?3:2:1;
  return k
}
// Tones for each layer once its cells are too small to see, and for the whole
// gland from far off. All are fitted to the light a finished field transmits
// at 0.35 to 0.5 µm/px, white spaces included.
const GRVE=0.225,GRVH=0.189,GRVR=0.044;
function gravesFollicles(x,y,px,agg){
  gLab=GRV+'hyperplastic follicles';
  const wl=detL(px,14,128);
  if(nodeStain&&wl<1)oMarker+=(1-wl)*0.021*lnMeanDAB(0,0,0,0,0);
  if(!wl){oE+=GRVE;oH+=GRVH;oR+=GRVR;return}
  const d=grvSurface(x,y,grvRoom(x,y,agg)),ep=grvEp,fi=grvI,fj=grvJ,fold=grvF,t=grvT,mid=grvB,h=h2(fi,fj,31009),fine=det(px,1.4,4),r0=oR;
  let E,H;
  if(d<0){
    gLab=GRV+(fold>0?'core of an infolding':'stroma');E=fold?0.34:0.43;H=0.06;
    if(secDetail)E+=0.2*speck(x*0.052+y*0.068,y*0.26-x*0.19)*secDetail;
    if(fine){
      const open=grvNear(x,y),k=grvW,m=k<0?0:aa(open,px);
      let v=0;
      if(m>0){
        if(m>0.5)gLab=GRV+(grvVes[k+7]>5.4?'congested venule':'congested capillary');
        v=m*fine;E=mix(E,0.24,v);H*=1-v;oR+=v*1.55*grvBlood(k,px)
      }
      if(m<1){
        const wall=k<0?0:aa(open+1.1,px)-m;
        E+=0.24*wall*fine;
        // Flat endothelial nuclei on the wall.
        if(open>-3&&k>=0){
          grvIn(k,x,y);
          const shift=5*h2(k,1,31027),b=floor((grvU+shift)/23),at=(b+0.5)*23-shift;
          if(abs(at)+1.5<grvVes[k+6]&&h2(b,k+(grvV>0?1:0),31027)<0.6)
            H+=fine*(1-m)*nucl(grvU-at,abs(grvV)-grvVes[k+7]-0.55,3.4,0.95,1,0,px,1.9,0.15)}
        // Each cell is decided at its own centre.
        const i1=floor((x+4.7)/GRVC),j1=floor((y+4.7)/GRVC);let n=0;
        for(let j=floor((y-4.7)/GRVC);j<=j1;j++)for(let i=floor((x-4.7)/GRVC);i<=i1;i++)
          if(grvOff(x,y,i,j,GRVC,0.8,31011)<4.7){const u=grvDx,v=grvDy;n=mx(n,grvDraw(grvStromal(i,j),u,v,px))}
        H+=fine*(1-m)*n
      }
    }
    H+=(fold>0?0.12:fold?0.05:0.082)*(1-fine);E-=(fold?0.05:0.024)*(1-fine);oR+=0.047*(1-fine);
    if(nodeStain&&fine<1)oMarker+=wl*(1-fine)*lnMeanDAB(0,0,0,0,0)*(0.02+0.17*sstep(0.42,0.78,vnoise(x/610,y/540,31026)))
  }else if(d<ep){
    // Tall pale cells. Fine streaks run from the base to a frayed apex.
    gLab=GRV+'tall follicular cell';
    const v=d/ep,streak=secDetail?speck(t*0.62,d*0.09)*secDetail:0,q=t/6.4,side=abs(q-Math.round(q)-0.3*(h2(Math.round(q),fi+7*fj,31028)-0.5))*6.4;
    E=mix(0.36,0.27,v)+0.05*streak+0.13*line(d,0.55,px)*det(px,0.6,3)+0.1*line(side,0.28,px)*det(px,0.4,1.7)*sstep(2,6,d);
    H=mix(0.25,0.17,v)+0.02*streak;
    if(d>ep-5&&px<2.4){voro(x,y,2.5,0.9,31014);const f=aa(1.02-vF,px)*sstep(ep-5,ep-1.5,d)*det(px,0.7,2.4)*0.55;E*=1-f;H*=1-f}
    if(d>ep-5&&px>0.7){const f=0.3*sstep(ep-5,ep-1.5,d)*(1-det(px,0.7,2.4));E*=1-f;H*=1-f}
  }else{
    gLab=GRV+'pale colloid';
    const a=d-ep,pale=h<0.17;
    E=pale?0.03:0.17+0.25*(h-0.17);H=pale?0:0.022;
    if(!pale&&secDetail)E+=0.035*speck(x/2.6,y/2.6)*secDetail;
    if(a<21&&px<7){
      const R=5.3+0.5*px,i1=floor((x+R)/GRVV),j1=floor((y+R)/GRVV);let c=0;
      for(let j=floor((y-R)/GRVV);j<=j1;j++)for(let i=floor((x-R)/GRVV);i<=i1;i++){
        const r=grvOff(x,y,i,j,GRVV,0.88,31015);if(r<R)c=mx(c,grvVacuole(i,j,r,px))}
      E=mix(E,0.025,c);H*=1-c;if(c>0.5)gLab=GRV+'scalloped colloid'}
    if(px>=3)E*=1-0.38*(1-det(px,3,7))*sstep(11,0,a)
  }
  // Round basal nuclei, crowded and sometimes staggered. A nucleus belongs
  // to the epithelium if its own centre lies near the base.
  if(d>-1&&d<15.5){
    const band=d<ep?sstep(0.2,4.2,d)*(fold<0?sstep(9.2,4.2,d):sstep(10.6,4.6,d)):0,mean=(fold<0?0.63:0.585)*band;
    if(fine){
      let top=0,next=0;const i0=floor(x/GRVN),j0=floor(y/GRVN);
      for(let j=j0-2;j<=j0+2;j++)for(let i=i0-2;i<=i0+2;i++){
        const k=grvNucleus(i,j);
        if(k<0)continue;
        const dx=x-grvNuc[k+3],dy=y-grvNuc[k+4],q=hi(i,j,31016);
        if(dx*dx+dy*dy>14.5)continue;
        const r=2.95+0.6*(q>>>24)/255,a=redAngles[(q>>>16)&63],b=redAngles[((q>>>16)&63)+32],
          n=nucl(dx,dy,r,r*0.92,b,a,px,1.66,0.42);
        if(n>top){next=top;top=n}else if(n>next)next=n}
      const n=top+0.18*next;
      H+=mix(mean,n,fine);
      if(n>0.6)gLab=GRV+'tall follicular cell'
    }else H+=mean;
    E*=1-0.36*band*(1-fine);oR+=0.09*band*(1-fine)
  }
  oE+=mix(GRVE,E,wl);oH+=mix(GRVH,H,wl);oR=r0+mix(GRVR,oR-r0,wl)
}
function grvDraw(k,dx,dy,px){
  const a=grvCell[k+2],kind=grvCell[k+3];
  if(!kind)return 0;
  if(kind===3)return plasmaCell(dx,dy,px,det(px,1.4,4),3.9,a);
  const n=nucl(dx,dy,kind===2?2.55:grvCell[k+4],kind===2?2.45:1.15,cos(a),sin(a),px,kind===2?2.4:1.85,kind===2?0.1:0.25);
  if(nodeStain&&kind===2)lnMark(dx,dy,grvCell[k],grvCell[k+1],px,0,0,2.5);
  if(n>0.6)gLab=GRV+(kind===2?'stromal lymphocyte':'stromal cell');
  return n
}
// A clear bubble against the free surface of the cells, where colloid is resorbed.
function grvVacuole(i,j,r,px){
  const z=h2(i,j,31017),R=1.7+(grvEp<14?1.5:3.6)*h2(i,j,31018)**1.3;
  if(r>R+px)return 0;
  const k=grvAt(i,j,0,0,true),s=grvDepths[k]-grvHeights[k];
  return s>-0.2*R&&s<(z<0.11?R+10:R+0.6)?aa(R-r,px):0
}
// The whole gland: capsule, lymphoid tissue, septa, then the follicles.
// o.room gives µm inside the capsule, including the hollow round a parathyroid.
function gravesGland(x,y,px,d,o){
  if(grvO!==o)grvPrepare(o);
  const room=o.room(x,y);
  if(room<-70)return false;
  if(room<0){gLab='Thyroid capsule';fibroD(x,y,px,0.7,o,70+room);return}
  const seen=detL(px,70,256),agg=seen?grvAgg(x,y):-1e3;
  if(agg>-4){grvLymphoid(x,y,px,agg);oE=mix(GRVE,oE,seen);oH=mix(GRVH,oH,seen);oR=GRVR*(1-seen);return}
  if(px<40&&thyLobule(x,y,px,true)<0){gLab=GRV+'interlobular septum';return}
  gravesFollicles(x,y,px,agg)
}
// Small dark B cells round a paler germinal centre, and T cells outside
// them. Each cell is kept or left out whole at the outline. Beyond it they
// thin out in the stroma. grvRim is the depth of the T-cell zone in um.
const grvRim=(x,y)=>(grvAR>255?14:0.16*grvAR)+46*vnoise(x/57,y/52,31052);
function grvLymphoid(x,y,px,f){
  const R=grvAR,gc=R>255?0.43*R:1e9,pale=sstep(gc-15,gc+15,f),rim=grvRim(x,y),inner=sstep(rim-7,rim+7,f),
    mean=mix(mix(0.42,0.5,inner),0.27,pale),w=det(px,1.5,5);
  gLab=GRV+(f>gc?'germinal center':'lymphoid aggregate');
  oE+=mix(0.4,0.27+0.05*pale,sstep(-4,45,f));
  if(nodeStain&&w<1)oMarker+=(1-w)*lnMeanDAB(inner,pale,0.45,0,0);
  if(!w){oH+=mean;return}
  LY.f=f;LY.near=true;LY.Lx=grvAx;LY.Ly=grvAy;LY.R=R;LY.gc=gc;
  voro2(x,y,6.6,0.9,169);
  const bi=wI,bj=wJ,bx=wDx,by=wDy,near=vF2<3.7;
  let H=grvLymphocyte(x,y,vDx,vDy,vI,vJ,gc,px);
  if(near)H=mx(H,grvLymphocyte(x,y,bx,by,bi,bj,gc,px));
  oH+=mix(mean,H,w)
}
function grvLymphocyte(x,y,dx,dy,i,j,gc,px){
  const u=grvAx-(dx*grvAc+dy*grvAs)*0.86,v=grvAy-(dy*grvAc-dx*grvAs)*1.13,f=grvAggAt(x-dx,y-dy,u,v);
  if(f<-1)return 0;
  const rim=grvRim(x-dx,y-dy);
  return lyCell(dx,dy,i,j,f-rim,gc-rim,px,0,0.45)
}
// Both lobes enlarge within a smooth capsule. The trachea, laryngeal
// cartilages and clavicles hold still. The carotid sheath moves sideways
// and the jugular vein, muscle and fat between it and the skin flatten.
// Displacement in mm at a distance X from the midline.
function grvPush(X,Y){
  const lift=sstep(226,262,Y)*sstep(303,279,Y);
  if(!lift||X<=15)return 0;
  const edge=58+13*sstep(250,283,Y),t=c01((edge-X)/(edge-48.5));
  return 6.4*lift*sstep(15,33,X)*t*(0.6+0.4*t*(3-2*t))
}
// Each neighbour as it stood, asked at the place it came from. A node or
// a ganglion moves whole, so its cells keep their shape.
const grvStill=['Clavicle','Superior vena cava','Brachiocephalic trunk','Left common carotid artery','Left subclavian artery',
  'Superior parathyroid gland','Inferior parathyroid gland','Trachea and bronchi','Larynx','Cricoid cartilage','Thyroid cartilage'];
function grvNeighbors(o){
  return PL[0].normalIndex.all.filter(q=>q.name!=='Thyroid'&&mn(q.x0*o.side,q.x1*o.side)<72&&mx(q.x0*o.side,q.x1*o.side)>8&&q.y1>223&&q.y0<305).map(q=>{
    const x=(q.x0+q.x1)/2,y=(q.y0+q.y1)/2,whole=q.name.startsWith('Level')||q.name.includes('ganglion');
    let shift=null;
    if(grvStill.includes(q.name))shift=0;
    else if(whole){shift=0;for(let k=0;k<6;k++)shift=grvPush(abs(x)+shift,y)}
    return {q,shift,vein:q.name==='Internal jugular vein',nerve:q.name==='Vagus nerve'}})
}
function grvNeckCull(o,cx,cy,R){
  if(!o.all){retainFields(o,'all');o.all=grvNeighbors(o)}
  o.near=o.all.filter(n=>near(n.q.sh,cx-o.side*3.2,cy,R+3.2,R,n.q.ext,2))
}
function gravesNeck(x,y,px,d,o){
  const X=x/1000,Y=y/1000,field=grvPush(abs(X),Y)*o.side;
  for(const n of o.near){
    const q=n.q,u=X-(n.shift===null?n.nerve?5.95*o.side*sstep(226,262,Y)*sstep(303,279,Y):field:n.shift*o.side),e=sdf(q.sh,u,Y);
    if(e>=q.ext||q.join&&e>-(q.jm||0)&&inAny(q.join,u,Y,e))continue;
    if(q.under&&q.under.some(z=>claims(z,u,Y)))continue;
    gOrg=q.name;gLab='';
    // Red cells in the flattened vein keep their own shape.
    if(n.vein&&e<0){blood(x,y,px);return}
    if(q.fn(u*1000,y,px,e,q)!==false)return
  }
  gLab='';PL[0].wall((X-field)*1000,y,px,sdf(PL[0].body,X-field,Y))
}
function addGravesNeck(ptS,ptI){
  const lobe=SP([[11.8,265],[12.1,257.6],[13.2,254],[13.5,249.4],[16,248.3],[18.6,247.2],[18.8,242.6],[20,238.6],[23.6,237.2],[28.4,240],[33,246.4],[37,255.6],[38.9,266],[39,275.4],[37.3,285],[33.4,290.2],
      [28.4,291.7],[25.4,294.2],[24.3,297.8],[21.6,300.2],[17.8,300.5],[15.1,294.8],[12.3,284],[11.7,274]],2.2),
    region=mkShape([11.2,224,58,224,58,250,61,260,66.6,270,70.8,280,71.2,304,11.2,304],1,0.5);
  for(const s of [1,-1]){
    const side=sh=>s>0?sh:mirS(sh),sh=side(lobe),upper=ptS(s),lower=ptI(s);
    NEW(add('Thyroid',sh,0,gravesGland,{path:'graves',
      room:(x,y)=>1000*mn(-sdf(sh,x/1000,y/1000),mn(sdf(upper,x/1000,y/1000),sdf(lower,x/1000,y/1000)))-70}));
    NEW(add('Neck',side(region),0,gravesNeck,{path:'graves',side:s,tcl:grvNeckCull}))
  }
}

// Sagittal plane. The isthmus thickens forwards, and the fat and skin in
// front of it rise. Each point of the wall is asked where it lay before.
function addGravesIsthmus(native){
  const sh=SP([[-39.2,269.6],[-41.6,271.6],[-43.8,275],[-45,279.5],[-44.9,284],[-43.4,288],[-40.9,290.8],[-38.7,291.8],
    [-37.1,290],[-36.9,285],[-36.9,276],[-37.4,271.2]],6);
  NEW(add('Thyroid (isthmus)',sh,0,gravesGland,{path:'graves',room:(x,y)=>-1000*sdf(sh,x/1000,y/1000)-70}));
  ORG.splice(ORG.indexOf(native),0,ORG.pop());
  GRV_NECK.isthmus=sh
}
function grvRise(X,Y){ // mm back to where a point of the front of the neck lay before
  const b=sstep(260,277,Y)*sstep(303,285,Y);
  if(!b||X>=-36.6)return 0;
  // Skin moves as one layer. The fat between it and the gland is squeezed.
  // Muscle on the trachea moves least, so its fibers splay and never fold.
  const skin=-48.1+1.6*sstep(274,262,Y)-2.1*b,front=X-(skin+2.4),gap=mx(0,sdf(GRV_NECK.isthmus,X,Y));
  return b*(front<=0?2.1:mix(2.1,3.4,front/(front+gap+0.01)))*sstep(-36.6,-43.4,X)
}
const GRV_NECK={x0:-56,x1:-36.6,y0:260,y1:303,isthmus:null,
  relief(X,Y,dB){
    if(dB>3.4)return null;
    const u=grvRise(X,Y);
    return u?sdf(PL[1].body,X+u,Y):null
  },
  wall(x,y,px){
    const X=x/1000+grvRise(x/1000,y/1000);
    gWs=null;sagWall(X*1000,y,px,sdf(PL[1].body,X,y/1000))
  }};

// Thyroid eye disease. The belly of each rectus swells into the cone of fat.
// Its outer face, the tendon at the globe and the origin at the apex keep
// their places, so the axis moves inwards by as much as the half-thickness
// grows. out is the side of the axis (+1 or -1) that faces the bone.
const GRVF=66;                               // pitch of the muscle fibres where the belly is thickest, um
function addGravesRectus(native,path,out,growth,nerve){
  const bulge=t=>growth*sstep(0.27,0.6,t)*sstep(0.98,0.68,t),thin=t=>0.2+1.2*sstep(0.14,0.31,t),R=t=>thin(t)+bulge(t),
    line=crSpline(path,false,0.5),n=line.length/2,at=[0],axis=[];
  for(let i=1;i<n;i++)at[i]=at[i-1]+hyp(line[2*i]-line[2*i-2],line[2*i+1]-line[2*i-1]);
  for(let i=0;i<n;i++){
    const p=mx(0,i-1),q=mn(n-1,i+1),u=line[2*q]-line[2*p],v=line[2*q+1]-line[2*p+1],k=out*bulge(at[i]/at[n-1])/hyp(u,v);
    axis.push([line[2*i]-k*v,line[2*i+1]+k*u])}
  const m=axis.length-1,sh=ST(axis,R,1.2),cv=mkCurve([2*axis[0][0]-axis[1][0],2*axis[0][1]-axis[1][1],...axis.flat(),
    axis[m][0]+3*(axis[m][0]-axis[m-1][0]),axis[m][1]+3*(axis[m][1]-axis[m-1][1])],4.2,0.2),start=hyp(axis[1][0]-axis[0][0],axis[1][1]-axis[0][1]);
  curveAt(cv,axis[m][0],axis[m][1]);
  const L=cvS-start;
  // Whatever the muscle covered before, it still covers.
  for(let j=0,k=0;j<sh.ny;j++)for(let i=0;i<sh.nx;i++,k++)sh.d[k]=mn(sh.d[k],sdf(native.sh,sh.x0+i*sh.h,sh.y0+j*sh.h));
  NEW(add(native.name,sh,0,gravesRectus,{path:'graves',cv,start,L,top:1.4+growth,R,thin,native,nerve,out,back:L*1000-900,extra:L*1000-900-native.back}));
  ORG.splice(ORG.indexOf(native),0,ORG.pop())
}
// Fibres are counted across the whole thickness, so they spread apart in the
// belly and gather again at either end. grvA is um inside the nearest fibre,
// negative in the endomysium. grvC says how swollen the tissue is there, and
// grvEdge tells the two edges of a fibre apart. Call grvSwell for the place first.
let grvA=0,grvC=0,grvFib=0,grvEdge=0,grvK=1;
function grvSwell(o,s,g){
  grvK=mx(0.12,o.R(c01(s/1000/o.L))/o.top);
  return grvC=sstep(0.2,0.78,vnoise(s/2100,g/540,31041))*sstep(0.5,0.72,grvK)
}
function grvFiber(o,s,g){
  const k=grvK,v=g/k+38*(vnoise(s/930,g/310,31040)-0.5),i=floor(v/GRVF),t=v-(i+0.5)*GRVF;
  grvFib=i;
  // Every fibre narrows, swells and wanders on its own, so the clefts vary.
  const q=19*h2(i,1,31042),loose=0.05+grvC*(0.1+0.72*vnoise(s/480+q,i*0.61,31043)**1.6);
  const u=t-0.88*GRVF*loose*(vnoise(s/390-q,i*0.73,31051)-0.5);
  grvEdge=2*i+(u>0?1:0);
  return grvA=(0.5*GRVF*(1-loose)-abs(u))*k
}
// Perimysium. The septa between bundles are those of the normal muscle. They
// spread apart with the belly and widen where it is swollen. Gives the µm to
// the middle of the nearest one, and leaves half its width in grvHalf.
let grvHalf=0;
function grvSeptum(o,s,g,swell){
  const t=c01(s/1000/o.L),k=o.thin(t)/o.R(t);
  unitBorder((s-o.extra*sstep(0.27,0.98,t))/5,g*k,1500,0.8,21);
  grvHalf=13*(1+0.5*swell)/k;
  return vB/k
}
// How far a point lies beyond the outer face, in mm, or -9 well inside. The
// inner face that the muscle had before it swelled does not count.
function grvFace(o,g,X,Y){
  if(g*o.out<=0)return -9;
  const d=sdf(o.native.sh,X,Y);
  return d>-0.03&&curveAt(o.native.cv,X,Y)&&cvN*o.out>0?d:-9
}
function gravesRectus(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  if(!curveAt(o.cv,X,Y))return false;
  const s=(cvS-o.start)*1000,g=cvN*1000,wave=320*sin(g/75);
  // The outer face stays against its own fat and bone.
  const outer=grvFace(o,g,X,Y);
  if(outer>0)return false;
  if(s<5600+wave||s>o.back+wave){gLab='Rectus tendon'+(s<5600+wave?', spared':'');fibroL(s,g,px,0.77);return}
  const C=grvSwell(o,s,g),pitch=GRVF*grvK,far=detL(px,0.13*pitch,0.6*pitch),fine=far*det(px,1.4,4),
    off=px<400?grvSeptum(o,s,g,C):1e3,edge=off-grvHalf,septum=px<400?line(off,grvHalf,px)*det(px,80,400):0,se=0.35-0.07*C,sh=0.02+0.05*C,
    me=mix(mix(GRME[0],GRME[1],C),se,septum),mh=mix(mix(GRMH[0],GRMH[1],C),sh,septum);
  gLab=GRVM+'swollen muscle';
  if(nodeStain&&fine<1)oMarker+=(1-fine)*0.036*lnMeanDAB(0,0,0,0,0);
  if(!far){oE+=me;oH+=mh;return}
  const a=grvFiber(o,s,g),swell=grvC,i=grvFib,side=grvEdge,in_=aa(a,px);
  let E=0,H=0;
  if(in_>0){
    E=0.93+0.07*(h2(i,1,31044)-0.5);H=0.008;
    if(px<0.9)E*=1+0.1*sin(s*TAU/2.3*(1+0.045*(h2(i,2,31044)-0.5)))*det(px,0.35,0.9)*aa(a-1.5,px);
    if(secDetail)E*=1+0.09*speck(s/31,g/2.6)*secDetail;
    E*=in_;H*=in_
  }
  if(in_<1){
    // Pale ground substance between fibres, with a few fine strands.
    const strand=secDetail?mx(0,speck(s/23,g/2.1))*secDetail:0.2;
    E+=(1-in_)*(0.1+0.3*strand+0.13*(1-swell));H+=(1-in_)*(0.05+0.035*swell);
    if(in_<0.5)gLab=GRVM+(swell>0.35?'endomysial edema':'endomysium')
  }
  if(septum){
    // Loose collagen. Nuclei are drawn over it, so none is cut at its edge.
    const own=septum>0.5&&px<30;let e=se;
    if(own){
      const E0=oE,H0=oH;
      gLab=C>0.35?GRVM+'widened septum':'Perimysium';
      fibro(x,y,px,0.5-0.14*C,22);e=oE-E0;oE=E0;oH=H0
    }
    E=mix(E,e,own?1:septum);H=mix(H,sh,own?1:septum)
  }
  if(fine){
    const rim=mx(mx(d,outer),-sdf(o.nerve.sh,X,Y))>-0.02;let n=0;
    // A myonucleus lies just inside the edge of its fibre.
    if(a>-1&&a<6){
      const q=s/74+h2(side,3,31045)*7,j=floor(q),e=(q-j-0.5-(h2(j,side,31047)-0.5)*0.4)*74;
      if(abs(e)<7.5&&h2(j,side,31046)<0.5&&!(rim&&grvInset(o,s-e,grvAlong(o,s-e,g,a-2.1,side&1?-1:1))<2.4))n=nucl(e,a-2.1,6.4,1.4,1,0,px,1.8,0.25)
    }
    if(a<7||edge<7){
      const i1=floor((s+4.9)/GRVI),j1=floor((g+4.9)/GRVI);
      for(let j=floor((g-4.9)/GRVI);j<=j1;j++)for(let i=floor((s-4.9)/GRVI);i<=i1;i++)
        if(grvOff(s,g,i,j,GRVI,0.84,31048)<4.9)n=mx(n,grvInter(o,s,g,grvDx,grvDy,i,j,px,rim,edge<12))
    }
    H+=n*fine
  }
  H+=(1-fine)*0.015*(1+swell);
  oE+=mix(me,E,far);oH+=mix(mh,H,far)
}
// Cells that the outline of the muscle or the optic nerve would cut are left
// out. grvInset gives the µm from a point of the muscle to the nearer of them.
// grvAlong finds the middle of a myonucleus, 2.1 µm inside its fibre's edge at
// another place along it.
function grvInset(o,s,g){
  const S=s/1000+o.start,G=g/1000,p=curvePt(o.cv,S,G),q=curvePt(o.cv,S,G+1),nx=q[0]-p[0],ny=q[1]-p[1];
  for(let k=0;k<2&&curveAt(o.cv,p[0],p[1]);k++){const a=S-cvS,b=G-cvN;p[0]+=b*nx-a*ny;p[1]+=b*ny+a*nx}
  return -1000*mx(mx(sdf(o.sh,p[0],p[1]),-sdf(o.nerve.sh,p[0],p[1])),grvFace(o,g,p[0],p[1]))
}
function grvAlong(o,s,g,off,way){
  const A=grvA,C=grvC,F=grvFib,K=grvK,W=grvEdge;
  g-=way*off;
  for(let k=0;k<2;k++){grvSwell(o,s,g);g-=way*(grvFiber(o,s,g)-2.1)}
  grvA=A;grvC=C;grvFib=F;grvK=K;grvEdge=W;
  return g
}
// Lymphocytes and a few plasma cells collect in patches between the fibres.
// Spindle cells lie along them. Each is judged at its own centre.
function grvInter(o,s,g,dx,dy,i,j,px,rim,near){
  const u=s-dx,v=g-dy,z=h2(i,j,31049),patch=sstep(0.5,0.8,vnoise(u/690,v/430,31050));
  if(z>0.2+0.62*patch)return 0;
  // Clear of the fibres, or well inside a septum, where spindle cells are few.
  const A=grvA,C=grvC,F=grvFib,K=grvK,swell=grvSwell(o,u,v),cleft=-grvFiber(o,u,v),deep=near?-(grvSeptum(o,u,v,swell)-grvHalf):-9,
    clear=mn(mx(cleft,deep),rim?grvInset(o,u,v)-1.3:99);
  grvA=A;grvC=C;grvFib=F;grvK=K;
  if(z<0.62*patch+0.03){
    if(clear<2.7)return 0;
    if(z<0.09*patch&&clear>4)return plasmaCell(dx,dy,px,det(px,1.4,4),3.9,TAU*z*9);
    const n=nucl(dx,dy,2.6,2.45,1,0,px,2.4,0.1);
    if(nodeStain)lnMark(dx,dy,i,j,px,0,0,2.6);
    if(n>0.6)gLab=GRVM+'lymphocyte';
    return n
  }
  return clear<1.4||deep>0&&h2(i,j,31054)>0.3?0:nucl(dx,dy,4.6,1.15,1,0,px,1.85,0.25)
}
const GRVM='Thyroid eye disease · ',GRME=[0.89,0.53],GRMH=[0.02,0.086];   // far tones: fibres packed close, and spread wide
function addGravesOrbit(up,upPath,down,downPath,nerve){
  addGravesRectus(up,upPath,1,1.15,nerve);
  addGravesRectus(down,downPath,-1,1.65,nerve)
}
