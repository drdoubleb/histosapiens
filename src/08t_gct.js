// Conventional giant cell tumor of bone. An eccentric lytic lesion in
// the medial condyle of a skeletally mature right femur. The cartilage
// and a thin shell of subchondral bone remain on the joint side.
function addGct(K){
  const sh=SP([[-76.2,1222],[-80,1218.2],[-87,1217.6],[-94,1220.3],[-96.8,1226.1],
    [-97.5,1231.2],[-99.4,1236],[-98.1,1241.3],[-94.8,1246.1],[-93.1,1251.1],
    [-90.6,1257.8],[-86.7,1261.6],[-81,1262.88],[-75.1,1261.8],[-70.5,1259],
    [-68.3,1254.8],[-68.4,1248.7],[-67.4,1244.5],[-68.1,1238.3],[-70.7,1233.9],
    [-72.5,1227.7]],1.25,false,0.21);
  NEW(add('Femur',sh,0.36,gctMass,{path:'gct',K}))
}

// The distal femoral lesions share this margin. Marrow gives way at the scale of whole fat cells. The last trabeculae
// use exactly the field of the neighbouring femur, tapering out towards
// the interior.
function femurDepth(x,y,d){
  return -1000*d+330*(vnoise(x/660,y/660,2370)-0.5)+100*(vnoise(x/175,y/175,2371)-0.5)
}
// In a marrow cord a precursor can straddle the border between two
// fat-cell sites. Use the precursor's own site to decide which side
// draws the whole nucleus, just within reach of that border.
function femurCord(x,y,o,keep){
  if(mwRed!==0.3)mwSet(0.3);
  let best=5.7*5.7,X=x,Y=y;
  const a=floor(x/MWS),b=floor(y/MWS);
  for(let i=a-1;i<=a+1;i++)for(let j=b-1;j<=b+1;j++){
    const h=hi(i,j,46),u=(i+(h&65535)/65536)*MWS,v=(j+(h>>>16)/65536)*MWS,
      dx=x-u,dy=y-v,d2=dx*dx+dy*dy;
    if(d2>=best||!mwSize(i,j,u,v,(i&127)|((j&7)<<7),MWS)||fatRoom(u,v)<4.1)continue;
    best=d2;X=u;Y=v
  }
  if(X===x&&Y===y)return keep;
  voro(X,Y,78,0.9,36);
  X-=vDx;Y-=vDy;
  return femurDepth(X,Y,sdf(o.sh,X/1000,Y/1000))>0
}
// Negative values identify native tissue (-1) or the tapering end
// of a trabecula (-2). Otherwise give the room for a cell, in um.
function gctRoom(x,y,o,d){
  const z=femurDepth(x,y,d);
  if(z>640)return z;
  const cortex=o.K.dF(x/1000,y/1000)<0.93;
  if(cortex&&z<=0)return -1;
  return femurMargin(x,y,o,z,cortex,0.07)
}
function femurMargin(x,y,o,z,cortex,thickness){
  let room=z;
  if(!cortex&&z<165){
    voroB(x,y,78,0.9,36);
    const u=x-vDx,v=y-vDy,b=vB,keep=femurDepth(u,v,sdf(o.sh,u/1000,v/1000))>0;
    if(!(b<6?femurCord(x,y,o,keep):keep))return -1;
    room=mx(0,mx(b-2,z-95))
  }
  const n=trabN(x,y),a=thickness*sstep(640,85,z);
  if(n<a)return a===thickness?-1:-2;
  return mn(room,n>0.16?1e3:trabD(x,y,a,n))
}

// Focal bleeding on several scales with siderophages concentrated at
// the margins of the fresh blood. Same field for low and high power.
function gctBlood(x,y){
  const a=0.8*x-0.6*y,b=0.6*x+0.8*y;
  return 0.46*vnoise(a/2220,b/1730,2372)+0.33*vnoise(x/515,y/390,2373)+0.21*vnoise(a/111,b/87,2374)
}

// Keep the shape and staining of the few cells repeatedly seen in
// one tile. Both caches contain only functions of the two site indices.
let gctShapes=null,gctSites=null,gctTint=0;
function gctShape(i,j,k,o){
  const p=gctShapes,h=hi(i,j,2377),
    x=(i+0.5+((h&65535)/65536-0.5)*0.87)*85,
    y=(j+0.5+((h>>>16)/65536-0.5)*0.87)*85,
    d=sdf(o.sh,x/1000,y/1000),a=h2(i,j,2381)*PI;
  p[k]=i;p[k+1]=j;p[k+2]=h2(i,j,2379);
  p[k+3]=h2(i,j,2380)<0.1||cellInr(i,j,85,0.87,2377)<12||gctBlood(x,y)>0.704||
    d> -1.07&&gctRoom(x,y,o,d)<105?-1:20+18*h2(i,j,2378);
  p[k+4]=cos(a);p[k+5]=sin(a)
}
// Fit close neighbours against their common border. The coordinate
// displacements used to break up the lattice are less than 27 um.
function gctGiant(x,y,o){
  const u=x+53*(vnoise(x/234,y/234,2375)-0.5),v=y+51*(vnoise(x/247,y/247,2376)-0.5);
  voro3(u,v,85,0.87,2377);
  const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF,room=0.5*(vF2-f);
  if(!gctShapes)gctShapes=new Float64Array(64*6);
  const p=gctShapes,k=((i+j*13)&63)*6;
  if(p[k]!==i||p[k+1]!==j)gctShape(i,j,k,o);
  gctTint=p[k+2];
  if(f>56||p[k+3]<0)return -30;
  const c=p[k+4],s=p[k+5],elong=1.04+0.23*gctTint,
    d=p[k+3]-hyp((dx*c+dy*s)/elong,(dy*c-dx*s)*elong);
  return sMin(d,room-4,12)+4.8*(vnoise(x/15,y/15,2382)-0.5)+1.36*(vnoise(x/4.5,y/4.5,2383)-0.5)
}

// One common population of oval nuclei. Choose each cell once, at
// its centre, and fit its nuclear profile in the space to its nearest
// neighbour. Leave a free cytoplasmic margin within the giant cells.
// Kind: 0 empty, 1 giant cell nucleus, 2 stromal cell, 3 siderophage,
// 4 extravasated red cell.
const GCT_STEP=7.7,GCT_JIT=0.73;
function gctSite(i,j,k,o){
  const p=gctSites,h=hi(i,j,2386),
    u=(i+0.5+((h&65535)/65536-0.5)*GCT_JIT)*GCT_STEP,
    v=(j+0.5+((h>>>16)/65536-0.5)*GCT_JIT)*GCT_STEP,
    x=0.8*u-0.6*v,y=0.8*v+0.6*u,d=sdf(o.sh,x/1000,y/1000);
  p[k]=i;p[k+1]=j;p[k+2]=0;
  if(d> -1.07&&gctRoom(x,y,o,d)<5)return;
  const b=gctGiant(x,y,o),inside=b>0,amount=gctBlood(x,y),
    bleed=sstep(0.658,0.742,amount),iron=sstep(0.544,0.664,amount)*(1-bleed),
    t=h2(i,j,2387),z=h2(i,j,2388);
  if(b> -3.3&&b<5.4)return;
  if(!inside&&z<bleed){
    const rad=mn(3.5,cellInr(i,j,GCT_STEP,GCT_JIT,2386)/1.07);
    if(rad>1.96){p[k+2]=4;p[k+3]=rad}
    return
  }
  if(!inside&&t>0.55+0.4*vnoise(x/630,y/630,2393))return;
  const room=cellInr(i,j,GCT_STEP,GCT_JIT,2386);
  if(room<2.32)return;
  const spindle=inside?1:1+0.52*t,
    a=PI*(inside?h2(i,j,2389):0.68*h2(i,j,2389)+1.6*vnoise(x/85,y/85,2394));
  p[k+2]=inside?1:h2(i,j,2392)<0.61*iron?3:2;
  p[k+3]=cos(a);p[k+4]=sin(a);
  p[k+5]=mn(room,(3.68+0.56*z)*spindle);
  p[k+6]=mn(room*(0.74+0.17*z),(2.57+0.68*h2(i,j,2391))/spindle);
  p[k+7]=t;p[k+8]=z
}
function gctCells(x,y,px,o){
  voro(0.8*x+0.6*y,0.8*y-0.6*x,GCT_STEP,GCT_JIT,2386);
  const i=vI,j=vJ,dx=0.8*vDx-0.6*vDy,dy=0.8*vDy+0.6*vDx;
  if(!gctSites)gctSites=new Float64Array(256*9);
  const p=gctSites,k=((i+j*23)&255)*9;
  if(p[k]!==i||p[k+1]!==j)gctSite(i,j,k,o);
  const kind=p[k+2];
  if(!kind)return;
  if(kind===4){
    const r=redFree(dx,dy,px,p[k+3],hi(i,j,2390));
    oR+=1.54*r;oH*=1-redSection.mask;oE*=1-redSection.mask;
    if(r>0.3)gLab='Giant cell tumor · hemorrhage';
    return
  }
  const c=p[k+3],s=p[k+4],r=p[k+5],z=p[k+6],t=p[k+7],h=p[k+8],
    nucleus=nucl(dx,dy,r,z,c,s,px,1.59+0.52*t,0.61+0.16*h);
  if(kind!==1){
    const grain=speck(x*0.72,y*0.72)*det(px,0.55,2.5),
      body=aa((1-hyp((dx*c+dy*s)/(r*1.9),(dy*c-dx*s)/(z*1.67)))*4.8+0.42*grain,px);
    oH+=body*(0.055+0.10*h);
    oE+=body*(-0.07+0.20*t+0.085*grain);
    if(kind===3){
      unitBorder(0.8*x+0.6*y,0.8*y-0.6*x,GCT_STEP,GCT_JIT,2386,1.5);
      const pigment=grain+0.56*speck(x*1.64,y*1.64),
        q=body*(1-nM)*sstep(0,0.63,vBS)*sstep(-0.12,0.45,pigment);
      oY+=q*2.02;oK+=q*0.17;
      if(q>0.25)gLab='Giant cell tumor · hemosiderin'}
  }
  oH=mx(oH,nucleus);
  oE=mix(oE,0.21,nM)
}

function gctMass(x,y,px,d,o){
  const edge=d> -1.07,room=edge?gctRoom(x,y,o,d):1e3;
  if(room<0){
    if(room===-1)return false;
    ocNear=0;gLab='Trabecular bone';trabMatrix(x,y,px,trabN(x,y),0.07*sstep(640,85,femurDepth(x,y,d)));return
  }
  const blood=gctBlood(x,y),bleed=sstep(0.658,0.742,blood),iron=sstep(0.544,0.664,blood)*(1-bleed),
    crowd=vnoise(x/630,y/630,2393),
    detail=det(px,1.2,8),large=det(px,12,62),giant=large?gctGiant(x,y,o):-30,
    profile=aa(giant,px+0.3),m=mix(0.26*(1-bleed),profile,large),t=large?gctTint:0.5;
  gLab=profile>0.5?'Giant cell tumor · osteoclast-like giant cell':
    bleed>0.5?'Giant cell tumor · hemorrhage':'Giant cell tumor · mononuclear stromal cells';
  // Far stain fitted to mean transmitted light at 0.35 um/px. Keep
  // the outlines after their individual nuclei cease to resolve.
  const H=mix(0.062+(0.09+0.125*crowd)*(1-bleed),0.245,m),
    E=mix(0.302-0.181*bleed,0.646+0.16*(t-0.5),m),
    R=0.27*bleed*(1-m),Y=0.007+0.051*iron*(1-m);
  if(!detail){oH=H;oE=E;oR=R;oY=Y;return}
  const grain=speck(x*0.53,y*0.53)*det(px,0.6,2.5);
  oH=0.062+0.07*profile;
  oE=mix(0.34-0.18*bleed+0.1*grain,0.65+0.22*t+0.19*grain,profile);
  gctCells(x,y,px,o);
  oH=mix(H,oH,detail)-0.065*detail*(1-detail);oE=mix(E,oE,detail);oR=mix(R,oR,detail);
  oY=mix(Y,oY,detail);oK*=detail
}
