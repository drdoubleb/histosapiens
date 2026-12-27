// Plasmablastic lymphoma of the hard palate. The mound thins and lifts
// the native masticatory mucosa. Deeply, sheets of cells extend among
// fat lobules and collagen bundles, remaining clear of the bone.
const PBL='Plasmablastic lymphoma · ';
function pblFront(x,y){
  const u=x+71200,v=y-158300+0.236*u,
    side=3170-hyp(u*0.493,v)+480*(vnoise(x/710,y/546,13900)-0.5);
  if(side< -430)return side;
  const deep=sMin(side,y-155350,375);
  return deep+288*(vnoise(x/217,y/164,13901)-0.5)+118*(vnoise(x/78,y/69,13902)-0.5)
}
// How far a point lies inside the front (um). The place in the lining stays
// for whoever draws it: pblG is the distance from the surface and pblBase the
// thickness of the epithelium. pblG is negative outside the mound.
let pblShape=null,pblBulge=0,pblLift=0,pblG=0,pblAlong=0,pblBase=0;
function pblDepth(x,y){
  const u=x+71200;
  pblBulge=sstep(7100,350,abs(u));pblG=-1;
  if(!pblBulge||y>161370-0.235*u)return -999;
  // Translate the sampling point back to the oral roof. This preserves
  // the continuous contour, layers and cell borders of the normal lining.
  pblLift=pblBulge*(2350+219*(vnoise(x/1270,0,13903)-0.5)+58*(vnoise(x/463,0,13904)-0.5));
  const Y=y-pblLift,g=pblG=sdf(pblShape.gut.sh,x/1000,Y/1000)*1000;
  if(g<0)return -999;
  const front=pblFront(x,y);
  if(g>=940)return front;
  pblAlong=sAlong(pblShape.gut,x,Y);
  pblBase=(1-0.56*pblBulge)*(18+0.85*(330+60*sin(TAU*pblAlong/260+3*vnoise(pblAlong/700,1,391))));
  return mn(front,g-pblBase-128-205*vnoise(x/168,y/205,13905))
}
function pblPalate(x,y,px,o){
  if(pblShape!==o){pblShape=o;pblSites.fill(NaN);pblHoles.fill(NaN);pblRing.fill(NaN)}
  const front=pblDepth(x,y),g=pblG;
  if(g<0)return false;
  if(g<940){
    const k=1-0.56*pblBulge,b=pblBase;
    if(g<b+12){
      palateMucosa(x,y,px,pblAlong,g/k,x/1000);
      if(pblBulge>0.43&&g<b&&g>18*k)gLab=PBL+'attenuated mucosa';
      return true
    }
    if(front< -138){
      if(g>pblLift+600)return false;
      if(g<600*k){palateMucosa(x,y,px,pblAlong,g/k,x/1000);return true}
      gLab='Lamina propria';fibro(x,y,px,0.66,1081);return true
    }
  }
  if(front< -330)return false;
  // Select surviving adipocytes at their native centres. Deep groups
  // persist as islands in the infiltrate, where single cells separate.
  const fatEdge=x< -70000&&front<690;
  if(fatEdge){
    const d=pblFat(x,y);
    if(d===Infinity)return false;
    if(d>0){gLab=PBL+'entrapped fat';fat(x,y,px,d);return true}
    if(d> -90&&front< -138){gLab='Mucoperiosteum';fibro(x,y,px,0.7,632);return true}
  }
  const load=sstep(-138,145,front);
  if(!load)return false;
  pblSheet(x,y,px,load,front,fatEdge);
  return true
}
function pblFat(x,y){
  fatSeed(x,y,11);
  if(vnoise(fcX/900,fcY/900,633)<=0.6)return -100;
  const q=pblFront(fcX,fcY),v=h2(fcI,fcJ,13906);
  if(q>25+331*v)return -60;
  if(q< -110)return Infinity;
  // The infiltrate widens the clefts and compresses each surviving
  // adipocyte unequally. Use this same margin for its membrane.
  const narrow=sstep(-110,242,q),edge=fcD-narrow*(9+6*(1-v)+6*vnoise(x/45,y/42,13930));
  return mix(fcD,sMin(edge,34+7*v-12*narrow-hyp(fcDx,fcDy*(1+0.27*narrow)),10*narrow+1),sstep(-110,30,q))
}

// The large pale profiles are tingible-body macrophages, interspersed
// among occasional small thin-walled vessels. Reserve space for both. Near
// the edge, the middle of the space decides whether it is there as a whole.
const pblHoles=new Float64Array(64*3);
function pblOpen(i,j,a,b){
  const p=pblHoles,k=3*((i&7)+8*(j&7));
  if(p[k]!==i||p[k+1]!==j){p[k+2]=pblReach(a,b)>150?1:0;p[k]=i;p[k+1]=j}
  return p[k+2]
}
function pblSpaces(x,y,px,room=0,near=true){
  voro(x,y,105,0.73,13907);
  const I=vI,J=vJ,X=x-vDx,Y=y-vDy,z=h2(I,J,13908);
  if(vF>55||z>0.66||x< -69960&&pblFront(X,Y)<560)return false;
  const a=TAU*h2(I,J,13909),ca=cos(a),sa=sin(a),
    u=vDx*ca+vDy*sa,v=vDy*ca-vDx*sa,q=h2(I,J,13910);
  if(z<0.49){
    const r=mn(10.3+6.2*q,cellInr(I,J,105,0.73,13907)-1),d=r-hyp(u,(1.04+0.36*z)*v);
    if(room)return d> -room-0.6&&pblOpen(I,J,X,Y);
    if(d< -2||near&&!pblOpen(I,J,X,Y))return false;
    const grain=speck(x/2.71,y/2.47);
    if(d+1.6*grain<0)return false;
    gLab=PBL+'tingible body macrophage';
    oH=0.048+nucl(u+4+1.17*sstep(3,0,abs(v)),v,3.65,4.38,1,0,px,1.24,0.76);
    oE=0.138+0.116*grain;
    for(let i=0;i<3+floor(q*4);i++){
      const t=TAU*(0.166*i+0.2*q),b=3.7+3.2*h2(i,J,13911),s=0.83+1.18*h2(i,I,13912);
      oH+=2.37*aa(s-hyp(u-3.41-b*cos(t),v-b*sin(t)),px)
    }
    return true
  }
  const r=mn(14+23*q,cellInr(I,J,105,0.73,13907)-3),
    h=mn(4.5+4.5*h2(I,J,13913)+1.43*sin(0.13*u+4*q),r*0.57),b=v+0.0031*u*u+0.79*sin(0.15*u),
    d=h-hyp(mx(0,abs(u)-r+h),b);
  if(room)return d> -room-2.48&&pblOpen(I,J,X,Y);
  if(d< -2.36||near&&!pblOpen(I,J,X,Y))return false;
  gLab=PBL+'small vessel';oE=0.17;oH=0.026;
  if(d<0){
    const t=abs(u)<r-h?u:(r-h+h*atan2(abs(u)-r+h,abs(b)))*(u<0?-1:1);
    oE=0.48;oH+=nucl(d+1.18,t-15*floor(t/15)-7.5,1.1,4.18,1,0,px,1.86,0.27)
  }else oR=1.43*rbcM(x,y,px,13914,0.59);
  return true
}

// The shared bend lets neighboring cells turn together in loose sheets.
function pblBendX(x,y){return 8*vnoise(x/59,y/47,13920)+2.6*vnoise(x/15,y/22,13921)}
function pblBendY(x,y){return 10*vnoise(x/71,y/61,13922)+3*vnoise(x/18,y/16,13923)}
// The way back from the point (a,b) of the bent sheet to the slide, starting
// from the average bend, and how far that place lies inside the front. No cell
// sits against the epithelium.
let pblX=0,pblY=0;
function pblUnbend(a,b){
  let x=a-5.3,y=b-6.5;
  for(let n=0;n<14;n++){
    const X=a-pblBendX(x,y),Y=b-pblBendY(x,y),d=abs(X-x)+abs(Y-y);
    x=X;y=Y;if(d<0.06)break
  }
  pblX=x;pblY=y
}
function pblReach(a,b){
  pblUnbend(a,b);
  const d=pblDepth(pblX,pblY);
  return pblG<940&&pblG<pblBase+22?-999:d
}
// Cells are kept while the rows of a tile are drawn. Each has its lattice
// numbers, the offset and axis of its nucleus, its size and shape, and near the
// edge its state, its missing neighbors, the room it leaves and how alone it is.
const pblSites=new Float64Array(1024*13);
function pblCell(i,j){
  const k=13*((i&31)+32*(j&31));
  if(pblSites[k]!==i||pblSites[k+1]!==j)pblFit(i,j,k);
  return k
}
// Where the infiltrate thins out, a cell is there as a whole or not at all, and
// its middle decides. 0 is a cell, 1 is collagen in its place, and 2 is a cell
// that gives way to fat or to a space within the dense sheet.
function pblState(k,i,j){
  const p=pblSites;
  if(p[k+9]>=0)return p[k+9];
  const h=hi(i,j,13915),x=(i+0.5+((h&65535)/65536-0.5)*0.72)*16.1,y=(j+0.5+((h>>>16)/65536-0.5)*0.72)*16.1,
    front=pblReach(0.6*x+0.8*y,0.6*y-0.8*x),dense=front>137;
  let s=dense||h2(i,j,13925)<sstep(-138,145,front)?0:1;
  if(!s&&(!p[k+6]||pblX< -69980&&front<720&&pblTight(k,x,y)))s=dense?2:1;
  return p[k+9]=s
}
// Would a fat cell cut into the nucleus? Ask at its middle, and if the next fat
// cell or the membrane is close, around its outline, too.
function pblTight(k,x,y){
  const p=pblSites,c=p[k+4],s=p[k+5],a=p[k+6],b=p[k+7];
  for(let n=0;n<9;n++){
    const u=n&&a*cos(n*PI/4),v=n&&b*sin(n*PI/4),X=x+p[k+2]+u*c-v*s,Y=y+p[k+3]+u*s+v*c;
    pblUnbend(0.6*X+0.8*Y,0.6*Y-0.8*X);
    const d=pblFat(pblX,pblY);
    if(d>(n?-0.4:-a))return true;
    if(!n&&d< -1.6*a&&fcB>1.5*a)return false
  }
  return false
}
// Which of the 24 cells around are missing, in the order of unitSides. A cell is
// alone when its closest neighbors are missing. Lone cells and small lymphocytes
// leave more room for the tissue around them (um).
function pblAround(k,i,j){
  const p=pblSites,h=hi(i,j,13915);
  let m=0,q=0,a=0,s=0;
  for(let r=1;r<=2;r++)for(let c=-r;c<=r;c++)for(let b=-r;b<=r;b++){
    if(abs(b)<r&&abs(c)<r)continue;
    const n=hi(i+b,j+c,13915),d=8.05*hyp(b+0.72*((n&65535)-(h&65535))/65536,c+0.72*((n>>>16)-(h>>>16))/65536),
      w=mx(0,12-d)*mx(0,12-d);
    s+=w;
    if(pblState(pblCell(i+b,j+c),i+b,j+c)===1){m|=1<<q;a+=w}
    q++
  }
  a=sstep(0.25,0.85,a/s);
  p[k+10]=m;p[k+11]=pblState(k,i,j)===1?0:h2(i,j,13924)<0.076||p[k+6]<3.6?2.4:2.7*a;p[k+12]=a
}
// The share of collagen between the cells here. Every cell counts by how nearly
// it is the closest, so the lattice leaves no border. The sides are those that
// unitBorder has just used for this cell.
const pblGap=new Float64Array(24),pblRing=new Float64Array(26);
function pblBare(k,i,j,vx,vy,far){
  const p=pblSites,g=pblRing,s=(13915&15)*80+6;
  if(p[k+10]<0)pblAround(k,i,j);
  const m=p[k+10],own=pblState(k,i,j)===1,f=far+p[k+11];
  if(!m)return own?1:0;
  let best=f,near=own;
  // First the missing neighbors, as most points are out of their reach.
  for(let q=0,e=s;q<24;q++,e+=3)if(m>>q&1){
    const d=pblGap[q]=sqrt(mx(0,far*far+4*sides[e+2]*(sides[e+2]-sides[e]*vx-sides[e+1]*vy)));
    if(d<f+5)near=true;
    if(d<best)best=d
  }
  if(!near)return 0;
  if(g[24]!==i||g[25]!==j){
    let q=0;
    for(let r=1;r<=2;r++)for(let c=-r;c<=r;c++)for(let b=-r;b<=r;b++){
      if(abs(b)<r&&abs(c)<r)continue;
      const e=pblCell(i+b,j+c);
      if(p[e+10]<0)pblAround(e,i+b,j+c);
      g[q++]=p[e+11]
    }
    g[24]=i;g[25]=j
  }
  for(let q=0,e=s;q<24;q++,e+=3)if(!(m>>q&1)){
    const d=pblGap[q]=g[q]+sqrt(mx(0,far*far+4*sides[e+2]*(sides[e+2]-sides[e]*vx-sides[e+1]*vy)));
    if(d<best)best=d
  }
  let w=mx(0,5-f+best),n=w*w,a=own?n:0;
  for(let q=0;q<24;q++){
    w=5-pblGap[q]+best;
    if(w>0){n+=w*w;if(m>>q&1)a+=w*w}
  }
  return sstep(0.05,0.3,a/n)
}
// Collagen among the cells. A fibroblast shows only where the whole of its
// nucleus lies clear of them and of the fat.
function pblClear(x,y){
  if(x< -70000&&pblFat(x,y)> -2)return false;
  const a=x+pblBendX(x,y),b=y+pblBendY(x,y);
  voro(0.6*a-0.8*b,0.8*a+0.6*b,16.1,0.72,13915);
  const i=vI,j=vJ;
  return pblState(pblCell(i,j),i,j)===1
}
function pblStroma(x,y,px){
  oE=oH=nM=0;fibro(x,y,px,0.69,632);
  if(nM){
    const u=x-vDx,v=y-vDy,c=6*fbC,s=6*fbS;
    if(!pblClear(u,v)||!pblClear(u+c,v+s)||!pblClear(u-c,v-s))oH=FIBH*(1-det(px,2,5))
  }
}
// Choose an eccentric nuclear position and fit the ellipse against the
// bisectors of its neighbours.
function pblFit(i,j,k){
  const p=pblSites,h=hi(i,j,13915),a=TAU*h2(i,j,13916),c=cos(a),s=sin(a),z=h2(i,j,13917),
    scale=6.42+1.25*z,b=0.81+0.178*h2(i,j,13918),off=2.55*h2(i,j,13919);
  let u=off*c,v=off*s,fit=scale;
  for(let step=0;step<2;step++){
    for(let l=-1;l<=1;l++)for(let m=-1;m<=1;m++){
      if(!l&&!m)continue;
      const n=hi(i+m,j+l,13915),x=(m+0.72*((n&65535)-(h&65535))/65536)*16.1,
        y=(l+0.72*((n>>>16)-(h>>>16))/65536)*16.1,d=hyp(x,y);
      if(d>24)continue;
      const gap=0.5*d-(x*u+y*v)/d;
      if(step===0&&gap<5.83){u-=x*(5.83-gap)/d;v-=y*(5.83-gap)/d}
      else if(step)fit=mn(fit,(gap-0.47)*d/hyp(x*c+y*s,b*(y*c-x*s)))
    }
  }
  // Test clearance once at the nuclear centre in the same warped frame.
  const x=(i+0.5+((h&65535)/65536-0.5)*0.72)*16.1+u,
    y=(j+0.5+((h>>>16)/65536-0.5)*0.72)*16.1+v;
  if(pblSpaces(0.6*x+0.8*y,0.6*y-0.8*x,0,mn(fit,6.4)))fit=0;
  p[k]=i;p[k+1]=j;p[k+2]=u;p[k+3]=v;p[k+4]=c;p[k+5]=s;p[k+6]=fit;p[k+7]=fit*b;p[k+8]=z;p[k+9]=p[k+10]=-1;p[k+12]=0
}
function pblBlast(x,y,px,front,fatEdge){
  const ax=x+pblBendX(x,y),ay=y+pblBendY(x,y);
  if(front> -100&&pblSpaces(ax,ay,px,0,front<500))return;
  unitBorder(0.6*ax-0.8*ay,0.8*ax+0.6*ay,16.1,0.72,13915,4.5,1);
  const i=vI,j=vJ,vx=vDx,vy=vDy,far=vF,dist=vBS,t=h2(i,j,13924),p=pblSites,k=pblCell(i,j),
    loose=sstep(0.56,0.93,vnoise(x/112,y/95,13931));
  // Beyond 280 um inside the front, no cell around can be missing.
  const state=front<280||fatEdge?pblState(k,i,j):p[k+6]?0:2,bare=front<280?pblBare(k,i,j,vx,vy,far):0;
  let cE=0,cH=0;
  if(state){
    if(bare){pblStroma(x,y,px);cE=oE;cH=oH}
    gLab=bare>0.5?'Mucoperiosteum':PBL+'diffuse infiltrate';
    oE=mix(p[k+6]?0.365:0.316,cE,bare);oH=mix(p[k+6]?0.127:0.131,cH,bare);return
  }
  const dx=vx-p[k+2],dy=vy-p[k+3],c=p[k+4],s=p[k+5],u=dx*c+dy*s,v=dy*c-dx*s,
    a=p[k+6],b=p[k+7],z=p[k+8],f=h2(i,j,13926),grain=speck(x/1.91,y/2.64);
  let edge=dist-0.087-0.57*h2(i,j,13929)-0.82*loose;
  // Without neighbors to press on it, a cell is round. Cytoplasm surrounds the nucleus.
  if(p[k+12])edge=mx(0.45+b-hyp(u*b/a,v),
    sMin(edge,a+1.3+1.35*hyp(p[k+2],p[k+3])+9*(1-p[k+12])-hyp(vx+0.35*p[k+2],vy+0.35*p[k+3]),2.2));
  const m=aa(edge,px+0.43);
  if(t<0.076||a<3.6){
    const r=mn(a,2.94+0.54*z),q=hyp(u,v),w=bare&&bare*aa(q-r-1.2,px+0.43);
    if(w){pblStroma(x,y,px);cE=oE;cH=oH}
    gLab=w>0.5?'Mucoperiosteum':q<r+1?PBL+'small lymphocyte':PBL+'diffuse infiltrate';
    oE=mix(0.297,cE,w);oH=mix(0.062,cH,w)+nucl(u,v,r,r*0.95,1,0,px,2.57,0.17);
    if(stainMode==='cd20'&&f<0.55)oMarker=(1-nM)*surfaceDAB(r+1.02-q,px,z);
    return
  }
  if(bare&&m<1){pblStroma(x,y,px);cE=oE;cH=oH}
  const hof=t<0.51?mmHof(u,v,a+1.4,1.11,px,i,j):0;
  oE=mix(mix(0.232-0.091*loose,cE,bare),0.346+0.277*f+0.136*grain,m)*(1-0.71*hof);
  oH=mix(mix(0.058,cH,bare),0.058,m)+m*(0.165+0.28*z+0.163*grain)*(1-0.84*hof);
  gLab=m>0.5?PBL+'plasmablast':bare>0.5?'Mucoperiosteum':PBL+'diffuse infiltrate';
  let nm=0;
  if(t<0.109&&a>5){
    oH+=mitosis(u,v,mn(b+0.3,5.9),h2(i,j,33929),px,2,edge);nm=nM;
    oE*=mitClear;
    if(mitNear)gLab=PBL+'mitotic figure'
  }else if(t>0.963){
    oH+=nucl(u-1.7,v+z,1.82+f,2.11-0.81*z,1,0,px,2.91,0.16)+nucl(u+1.8,v+1.9*f,1.11+z,1.64,1,0,px,3.27,0.1);
    oH+=2.51*aa(0.67+0.89*f-hyp(u+2.1*z,v-2.3*z),px);
    if(m>0.5)gLab=PBL+'apoptotic cell';
    return
  }else{
    const bi=t>0.935&&a>5.73,du=bi?abs(u)-0.49*a:u,r=bi?a*0.445:a,h=bi?b*0.71:b,
      n=nucl(du,v,r,h,1,0,px,1.25+0.72*f,0.69),
      core=hyp(du-(f-0.5)*0.52*r,v-(z-0.5)*0.66*h),
      dot=nM*aa((bi?0.94:1.18+0.66*z)-core,px)*det(px,0.84,2.7);
    nm=nM;
    oH=mix(oH,0.116,nM)+n+dot*0.82;oE+=0.35*dot;oR=dot*0.14;
    if(bi&&m>0.5)gLab=PBL+'binucleate plasmablast';
    else if(dot>0.57)gLab=PBL+'prominent nucleolus';
    else if(bare>0.5&&nM>0.5)gLab=PBL+'plasmablast'
  }
  if(stainMode==='cd138')oMarker=m*(1-nm)*mix(0.076+0.26*f,0.98-0.21*f+0.15*grain,aa(1.29+0.46*grain-edge,px+0.56));
  else if(stainMode==='ki67'&&h2(i,j,13927)<0.936)oMarker=nm*0.982;
  else if(stainMode==='eber'&&t>=0.109&&h2(i,j,13928)<0.918)oMarker=nm*c01(0.71+0.36*f+0.46*grain)
}
function pblSheet(x,y,px,load,front,fatEdge){
  const w=detL(px,1.41,7.4);
  gLab=PBL+'diffuse infiltrate';
  if(w)pblBlast(x,y,px,front,fatEdge);
  const nuclear=stainMode==='ki67'||stainMode==='eber',membrane=stainMode==='cd138';
  if(w<1){
    const g=lowGrain(x,y),a=membrane?0.227:stainMode==='cd20'?0.004:nuclear?0.277:0;
    oE=mix(mix(0.68,0.348+0.08*g,load),oE,w);
    oH=mix(mix(0.013,(nuclear?0.27:membrane?0.412:0.442)+0.128*g,load),oH,w);
    if(immuneStain)oMarker=mix(a*load,oMarker,w);
    oR*=w
  }
  // Compensate for averaging a dark nucleus and pale cytoplasm in one pixel.
  const f=w*load*sstep(0.43,1.43,px);
  oH*=1-(nuclear?0.253:0.129)*f;
  oH*=1-(nuclear?0.62:0.2)*w*(1-w)*load
}
