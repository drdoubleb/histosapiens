// Two alternative masses deep in the left vastus lateralis. Reuse one
// outline and keep the same anatomical seeds in the surrounding muscle.
function addDeepThighTumors(){
  const sh=SP([[149.5,1046.3],[155,1049.2],[157.3,1057],[157,1065.2],[154.5,1071.6],
    [155.7,1082.9],[154,1089],[151.4,1093.5],[151.3,1100.5],[148.6,1110.2],[143.1,1116.4],
    [137.3,1115],[134.4,1111.8],[132.7,1103.2],[134.2,1096.4],[134.4,1086],[136,1078],
    [138.7,1074],[138.8,1066.8],[140.6,1060.1],[141.7,1054],[145.4,1050.1]],0.65,false,0.2);
  NEW(add('Vastus lateralis',sh,0,lgMass,{path:'lgfms'}));
  NEW(add('Vastus lateralis',sh,0,wdMass,{path:'wdlps'}))
}
const LGF='LGFMS · ';
function lgWave(u,v){
  return 87*cos((u+0.48*v)/116)+61*cos((v-0.25*u)/94)+141*sin((u-0.74*v)/188)+19*sin((u+v)/77)
}
function lgMyxoid(u,v,z){
  return sstep(0.47,0.51,0.66*vnoise(u/2132,v/1907,8012)+0.24*vnoise(u/762,v/645,8013)
    +0.10*vnoise(u/241,v/342,8014)+0.00019*z)
}
function lgCrowd(u,v,m,cord){
  return 0.175+0.25*m+0.54*cord+0.42*(vnoise(u/111,v/130,8033)-0.5)
}
// A smooth warp bends the capillary arcades. Use the local derivative
// to keep the vessel caliber steady through the bends.
let lgR=0;
function lgArcadeEdge(u,v,m){
  const p=u+69*sin(v/128)+81*sin((u+v)/307),
    q=v+91*sin(u/128)+36*sin((v-0.64*u)/113);
  unitBorder(p,q,367,0.87,8021,25,1);
  if(vBS>32){
    // Capillaries cut across the plane also give short oval profiles.
    if(vF<39&&h2(vI,vJ,8042)<0.67){
      const l=hyp(vDx,vDy*0.86)||0.1;
      lgR=4.2+3.4*h2(vI,vJ,8043);
      return l-lgR
    }
    lgR=0;return 1e4
  }
  const k=0.264*cos((u+v)/307),j=0.319*cos((v-0.64*u)/113),
    gx=vNx*(1+k)+vNy*(0.711*cos(u/128)-0.64*j),
    gy=vNy*(1+j)+vNx*(0.539*cos(v/128)+k),l=mx(0.68,hyp(gx,gy));
  lgR=(2.66+4.56*m)*sstep(0.29,0.70,vnoise(u/219,v/284,8022));
  // At a fork the two nearest edges exchange places. Fade their
  // distinct normal corrections into the same value on the bisector.
  const scale=mix(l,1,sstep(0.1,5.64,vB-vBS));
  return lgR>0.23?vBS/scale-lgR:1e4
}

// Broad interleaving tracts. Contours of a common field guide bundles
// of collagen and the spindle cells between them around small whorls.
function lgMass(x,y,px,d,o){
  const depth=-d*1000,u=x-145000,v=y-1080000;
  let edge=1;
  if(depth<200){
    const rim=48+89*vnoise(u/872,v/602,8010)+30*vnoise(u/125,v/95,8011);
    edge=sstep(rim-16,rim+24,depth);
    if(!edge){gLab=LGF+'compressed connective tissue';fibroP(x,y,px,0.64,o.sh,depth);return}
  }
  const z=lgWave(u,v),m=lgMyxoid(u,v,z),
    w=det(px,1.15,6.4),fine=det(px,3,18),mark=stainMode==='muc4',
    cord=vnoise(z/21,(u+0.47*v)/134,8015),
    occ=lgCrowd(u,v,m,cord);
  gLab=LGF+(m>0.5?'myxoid zone':'collagenized zone');
  oE=0.397-0.288*m+(0.305-0.235*m)*(cord-0.5);
  oH=0.012+0.101*m+0.042*m*(cord-0.5);
  if(fine){
    const g=z+12*vnoise(u/75,v/71,8016)+3*vnoise(u/18,v/20,8017),
      tex=0.7*vnoise(g/5,v/95,8018)+0.3*vnoise(g/2.4,u/68,8019);
    oE+=fine*((0.43-0.34*m)*(tex-0.5)+0.12*(vnoise(x/14,y/16,8020)-0.5));
    oH+=fine*m*0.101*(tex-0.5)
  }
  if(px>3)oE+=0.105*lowGrain(x,y);
  const vh=det(px,5,29),baseH=(0.139-0.023*m)*occ,baseD=(0.356-0.024*m)*occ;
  // At coarse levels retain the mean light transmitted through nuclei,
  // cytoplasm and the capillary mesh, including at an abrupt transition.
  oE+=(1-w)*(0.021*m-0.002);
  oY+=(1-w)*(0.006+0.004*m);
  if(w){
    if(!o.lg)o.lg=new Float64Array(128*9);
    voro2(u,v,12.7,0.73,8024);
    const ax=wDx,ay=wDy,ii=wI,jj=wJ,d2=vF2;
    let h=lgSpindle(u,v,vDx,vDy,vI,vJ,px,o.lg);
    if(d2<11.2)h=mx(h,lgSpindle(u,v,ax,ay,ii,jj,px,o.lg));
    oE+=w*oMarker*0.147;
    oMarker=mark?mix(baseD,oMarker*(1-sstep(0.05,1.15,h)),w):0;
    oH+=mix(baseH,h*(1-0.15*sstep(0.32,2.62,px)),w)
  }else{
    oH+=baseH;
    if(mark)oMarker=baseD
  }
  if(vh){
    const gap=lgArcadeEdge(u,v,m);
    if(gap<4+0.5*px)lgArcade(x,y,px,gap,lgR,vh)
  }
  if(edge<1){
    oH*=edge;oE*=edge;oY*=edge;oR*=edge;oMarker*=edge;
    fibroP(x,y,px,0.64*(1-edge),o.sh,depth);
    if(edge<0.5)gLab=LGF+'compressed connective tissue'
  }
  if(abs(u)<640&&abs(v)<550&&px<112)lgRosettes(u,v,px,mark)
}
// Morphology and occupancy depend only on a cell's center, including
// beside a capillary. Reuse those measurements for nearby samples.
function lgSpindle(u,v,dx,dy,i,j,px,S){
  const k=9*((i&15)+16*(j&7));
  if(!S[k+2]||S[k]!==i||S[k+1]!==j){
    const h=hi(i,j,8024),x=(i+0.5+((h&65535)/65536-0.5)*0.73)*12.7,
      y=(j+0.5+((h>>>16)/65536-0.5)*0.73)*12.7,
      z=lgWave(x,y),m=lgMyxoid(x,y,z),cord=vnoise(z/21,(x+0.47*y)/134,8015),
      q=hi(i,j,8025);
    S[k]=i;S[k+1]=j;S[k+2]=-1;
    if((q&65535)>65536*lgCrowd(x,y,m,cord)||lgArcadeEdge(x,y,m)<6.7)return 0;
    const da=0.75*sin((x+0.48*y)/116),db=0.649*sin((y-0.25*x)/94),
      dc=0.75*cos((x-0.74*y)/188),dt=0.247*cos((x+y)/77),
      t=(q>>>16)/65536,s=h2(i,j,8026),
      angle=atan2(-da+0.25*db+dc+dt,0.48*da+db+0.74*dc-dt)
        +0.15+0.41*(vnoise(x/40,y/42,8023)-0.5)+0.89*(s-0.5),
      size=mn(1,0.35+cellInr(i,j,12.7,0.73,8024)*0.175);
    S[k+2]=size;S[k+3]=sin(angle);S[k+4]=cos(angle);
    S[k+5]=t;S[k+6]=s;S[k+7]=h2(i,j,8034);S[k+8]=h2(i,j,8035)
  }
  if(S[k+2]<0)return 0;
  const t=S[k+5],s=S[k+6],a=S[k+7],b=S[k+8],
    X=dx*S[k+4]+dy*S[k+3],Y=dy*S[k+4]-dx*S[k+3]+X*X*(0.046*s-0.023),
    length=(3.51+2.48*t)*S[k+2],width=1.54+0.64*(1-t)+0.28*(b-0.5),
    h=nucl(X,Y,length,width,1,0,px,1.49+0.56*a,0.38),
    cyto=(1-hyp((X+1.78*(b-0.5))/(8.6+1.61*t),Y/(3.28+1.21*a-0.075*abs(X))))*3.5;
  oMarker=mx(oMarker,aa(cyto+0.6*secDetail*speck(u/2,v/2),px+1.17)*(0.69+0.31*b));
  if(nM>0.49)gLab=LGF+'bland spindle cell';
  return h
}
function lgArcade(x,y,px,gap,r,vh){
  const cover=vh*sstep(0.23,1.25,r)*aa(2.34-gap,px+0.35),
    lumen=aa(-gap,px+0.37),w=det(px,1.5,5.6);
  let h=0.14,red=0.18;
  if(w){
    voro(x,y,18.8,0.75,8027);
    // Endothelial nuclei follow the contour on either side of a fork.
    h=mix(h,nucl(vF,gap-1.1,5.32,1.15,1,0,px,1.89,0.24),w);
    // Test red cell centers against the entire branching lumen.
    let cell=0;
    if(lumen){
      voro2(x,y,7.6,0.78,8028);
      const ax=wDx,ay=wDy,i=wI,j=wJ,d=vF2;
      if(vF<4.7)cell=lgRed(x,y,px,vDx,vDy,vI,vJ);
      if(d<4.7)cell=mx(cell,lgRed(x,y,px,ax,ay,i,j))
    }
    red=mix(red,cell,w)
  }
  oE=mix(oE,0.48-0.419*lumen,cover);
  oH=mix(oH,h*(1-0.87*lumen),cover);
  oR+=cover*lumen*red;
  oMarker*=1-cover;
  if(cover>0.42)gLab=LGF+'capillary arcade'
}

function lgRed(x,y,px,dx,dy,i,j){
  const t=hi(i,j,8029);
  if((t&65535)>48000)return 0;
  const u=x-dx-145000,v=y-dy-1080000;
  if(lgArcadeEdge(u,v,lgMyxoid(u,v,lgWave(u,v)))> -2.78||lgR<2.7)return 0;
  return redFree(dx,dy,px,2.98,t)
}

// A small focus of the giant collagen rosette pattern. A dense,
// hyalinized core is surrounded by a cuff of plumper tumor cells.
const lgCores=[[0,0,66,0.89],[-194,178,43,1.16],[154,199,69,1.09],[187,-103,51,0.74],
  [-123,-255,78,0.92],[457,-331,56,1.22],[-478,52,37,1.16]];
function lgRosettes(u,v,px,mark){
  for(let i=0;i<lgCores.length;i++){
    const a=lgCores[i],x=u-a[0],y=(v-a[1])*a[3],r=a[2];
    if(abs(x)>r+39||abs(y)>r+39)continue;
    const theta=atan2(y,x),d=hyp(x,y)-r-4.9*sin(theta*3+i)-2.12*cos(theta*5+i)-1.2*sin(theta*8);
    if(d>32)continue;
    const f=det(px,11,107),w=det(px,1.1,6),
      core=aa(-d,px+1.3),c=f*sstep(28.7,16,d),k=TAU*r,
      ring=aa(d,px)*aa(17.8-d,px);
    let h=0.312*ring,signal=0.41*ring;
    if(d> -5&&w){
      h=0;signal=0;
      for(let row=0;row<2;row++){
        const n=Math.round((k+row*45)/9.82),t=theta*n/TAU+0.39*row,
          j=floor(t),q=h2(i*2+row,(j+n)%n,8031);
        if(row&&q<0.22||!row&&q<0.05)continue;
        const tilt=(q-0.5)*0.84,
          dx=(t-j-0.5)*9.82+2.1*(q-0.5),dy=d-5.63-row*8.23+4.11*(h2((j+n)%n,i,8045)-0.5);
        h=mx(h,nucl(dx,dy,2.51+0.67*q,3.49+0.55*q,cos(tilt),sin(tilt),px,1.65+0.38*q,0.36));
        signal=mx(signal,aa(4.85-hyp(dx,0.81*dy),px+0.33))
      }
      signal=mix(0.41*ring,signal*(1-c01(h)),w);
      h=mix(0.312*ring,h,w)
    }
    const blob=0.15*(vnoise((x+y*0.4)/12,y/33,8032)-0.5)+0.29*(fibTex(x,y)-0.5);
    oE=mix(oE,0.29+0.32*core+blob,c);
    oH=mix(oH,0.019+h,c);oR*=1-c;
    if(mark)oMarker=mix(oMarker,signal,c);
    if(c>0.5)gLab=LGF+(d<0?'giant collagen rosette':'rosette cell');
    return
  }
}
