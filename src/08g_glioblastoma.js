// The dominant right hemispheric mass reaches the opposite centrum
// semiovale through the body of the corpus callosum. Distances in µm.
// The field used for the far stain also selects individual cell centres.
function gbmFront(x,y){
  const r=abs(x);
  // Omit the distant focus only where its field has fallen below
  // the threshold for even isolated tumor cells.
  let front=-1e5;
  if(x< -9000){
    const a=x+27000,b=y-50000,u=0.84*a+0.54*b,v=0.84*b-0.54*a;
    front=8100-hyp(0.91*u,1.14*v)-9800*sstep(54700,59300,y+(x+25000)*0.147)+5600*(vnoise(u/4100,v/3600,2901)-0.5)+
      2400*(vnoise(u/2270,v/810,2902)-0.5)+750*(vnoise(x/610,y/348,2903)-0.5)
  }else if(x>9000){
    const a=x-24900,b=y-51000,u=0.78*a-0.63*b,v=0.78*b+0.63*a;
    front=5530-hyp(0.81*u,1.15*v)-7800*sstep(55600,60000,y-0.13*a)+3980*(vnoise(u/3800,v/2760,2937)-0.5)+
      2050*(vnoise(u/1630,v/720,2938)-0.5)+660*(vnoise(x/423,y/680,2939)-0.5)
  }
  if(r>28000||y<42000)return front;
  // Follow the callosal arch above both lateral ventricles. Narrow
  // centrally, the fibres fan superiorly as they reach each hemisphere.
  const fan=sstep(10100,20700,r),axis=58200+0.00000243*x*x-9310*sstep(11800,29500,r),
    d=y-axis+475*(vnoise(x/3100,y/1370,2940)-0.5),end=mx(0,r-21500),
    bridge=1520+3250*(vnoise(x/4220,d/930,2941)-0.5)+1640*(vnoise(x/1310,y/481,2942)-0.5)-
      mix(0.00087+0.00133*vnoise(x/2810,d/2440,2945),d<0?0.000146:0.00028,fan)*d*d-0.00031*end*end;
  return -sMin(-front,-bridge,1850)
}
// The folded cortical surface lies very close to this white tract.
// Allow dense tumor in its interior while sparing both margins.
function gbmDepth(x,y){
  const dc=cerDepth(x/1000,y/1000,S.cortex);
  if(abs(x)>17400||y<53000)return dc;
  // The fibres spread above the ventricle as they turn laterally.
  const w=sstep(17400,13300,abs(x))*sstep(53000,56000,y);
  return mx(dc*(1-w),-2.43*sdf(S.callosum,x/1000,y/1000))
}
// Viable side positive. Smaller winding ribbons of necrosis in the
// periphery merge with extensive geographic necrosis in the middle.
function gbmGap(x,y){
  // No necrosis in the intervening tract. The smaller left focus
  // has its own orientation and pattern of necrosis.
  if(abs(x)<15000)return 1000;
  const left=x>0,a=left?1.56*(x-24900):x+27000,b=left?1.56*(y-51000):y-50000,
    u=(left?0.82*a-0.57*b:0.94*a+0.34*b)+540*(vnoise(x/821,y/517,2904)-0.5),
    v=(left?0.82*b+0.57*a:0.94*b-0.34*a)+593*(vnoise(x/673,y/591,2905)-0.5),
    centre=hyp(0.88*u,1.19*v)-2160+3130*(vnoise(u/1350,v/868,left?2943:2906)-0.5),
    ribbon=1180*(0.78-vnoise(u/1050,v/561,left?2944:2907))+0.26*mx(0,hyp(u,v)-4650);
  return sMin(centre,ribbon,277)+363*(vnoise(u/350,v/238,2908)-0.5)+45*(vnoise(x/70,y/95,2909)-0.5)
}
// Rotate and bend the cellularity field at several lengths so that
// islands of dense tumor have neither a regular spacing nor shared axes.
function gbmPatch(x,y){
  const u=x*0.86-y*0.51+105*sin(y/171),v=y*0.86+x*0.51+95*sin(x/142);
  return 0.50*vnoise(u/478,v/303,2910)+0.31*vnoise(x/141,y/193,2934)+0.19*vnoise(u/64,v/87,2935)
}
function gbmMass(x,y,px,d,o){
  const front=gbmFront(x,y);
  if(front< -4050)return false;
  const dc=gbmDepth(x,y);
  if(dc<0.08)return false;
  const load=sstep(-4050,1980,front)*sstep(0.08,2.7,dc);
  if(load<0.001)return false;
  const gap=gbmGap(x,y);
  if(gap<0)return geographicNecrosis(x,y,px,gap,'Glioblastoma · geographic necrosis');
  // Variable thickness and cellularity along the same pseudopalisade.
  const patch=gbmPatch(x,y),palisade=sstep(56+124*patch,24,gap);
  let label=palisade>0.4?'Glioblastoma · pseudopalisading cells':'Glioblastoma · viable tumor';
  let host=0;
  if(load<1){
    // Fewer and fewer native cells are left between those of the tumor.
    host=1-sstep(0.25,1,load);
    natGround(px,host);
    if(o.sh===S.callosum){whiteM(x,y,px);gLab='Commissural fibres'}
    else cerebrum(x,y,px,0,S.cortex);
    host=natShare(px,host);
    oE*=host;oH*=host;oR*=host;
    if(load<0.68)label=load<0.07?gLab:'Glioblastoma · infiltrating edge'
  }
  gLab=label;
  const w=det(px,6,28);
  if(w&&load>0.62&&gap>35&&gbmVessels(x,y,px,false)<0){
    if(w===1)return;
    // At low power the capillaries blend into their surroundings.
    const E=oE,H=oH,R=oR,Y=oY,part=gLab;
    oE=oH=oR=oY=0;
    gbmTissue(x,y,px,patch,palisade,load,host,gap);
    oE=mix(oE,E,w);oH=mix(oH,H,w);oR=mix(oR,R,w);oY=mix(oY,Y,w);
    gLab=w>0.5?part:label;
    return
  }
  gbmTissue(x,y,px,patch,palisade,load,host,gap)
}
function geographicNecrosis(x,y,px,gap,label){
  gLab=label;if(gliStain===3)gliSet=1;   // (the debris keeps no protein of the nucleus)
  const n=vnoise(x/185,y/137,2911),debris=0.1+0.5*sstep(-181,0,gap)+0.23*n;
  const w=det(px,0.9,5);
  let e=0.59+0.32*(n-0.5)+0.07*(vnoise(x/72,y/41,2912)-0.5),h=0;
  if(px>2&&px<128)e+=0.09*sstep(2,6,px)*detL(px,16,128)*lowGrain(x,y);
  if(w){
    const g=speck(0.42*x,0.42*y),r=vnoise(x/12,y/9,2913);
    e+=w*(0.24*g+0.31*(r-0.5)-0.22*sstep(0.72,0.97,r));
    // Small, irregular fragments of karyorrhectic debris, most numerous
    // just inside the dark rim. Farther in lie paler cell ghosts.
    voro(x,y,7.7,0.97,2914);
    const z=h2(vI,vJ,2915);
    if(z<debris){
      // (each piece ends within its own place)
      const room=cellInr(vI,vJ,7.7,0.97,2914)-0.15,a=mn(1+1.42*h2(vI,vJ,2916),room),f=hyp(vDx,1.21*vDy);
      h=(1.6-0.73*z)*aa(a-f+mn(g,1.21*(room-a)+0.1),px)*(0.83+0.55*g)
    }else e+=w*(0.082*line(abs(3-vF),0.6,px)-0.094*sstep(3.4,1.1,vF))
  }
  oH+=0.054+mix(0.124*debris,h,w)-0.041*w*(1-w);oE+=e-0.062*(1-w);oY+=0.009*(1-w)
}
// Share the long axis and area estimate between resolved and blurred
// profiles. The largest nuclei occur away from pseudopalisades.
function gbmLong(z,q,pal){
  return mix(3.36+3.29*z+(q>0.952&&pal<0.35?1.91:0),5.2+1.8*q,pal)
}
function gbmShort(a,q,k,pal){return mix(a*(0.46+0.29*k),2.63+q,pal)}
function gbmTissue(x,y,px,patch,palisade,load,host,gap){
  // Up to 5 um per pixel every nucleus is drawn with its outline. Beyond that each is a dot of its own size at the same place, and from 16 um on the mean
  // of them, so that the field looks like the close view with its pixels put together.
  const near=det(px,5,8),crowd=mix(0.33+0.42*patch,0.985,palisade)*load;
  // Fine intersecting processes, rather than distinct cell membranes. Ease into the pink bed of necrosis independently of the nuclei.
  const felt=glioFelt(x,y,px);
  oE+=(0.421-0.062*patch+1.5*felt+0.124*sstep(34,0,gap))*(1-host);oH+=(0.020+0.03*patch)*(1-host);
  if(gliStain===1)oMarker=mix(oMarker,glioFibers(x,y,px)*(1-0.45*palisade),(1-host)*load);
  if(near<1){
    gbmDots(x,y,px,crowd,palisade,gap);
    lightMix(oE,oH,0.58,1.32*gdH,gdN);
    oE=mix(oE,hepE,1-near);oH=mix(oH,hepH,1-near);oY+=0.068*gdN*(1-near);if(gdM)oMarker+=(1-near)*gdM
  }
  if(!near)return;
  // Look across lattice boundaries. Large, irregular nuclei can extend
  // well beyond their nearest neighbour. Never clip the third one.
  if(!gbmSites)gbmSites=new Float64Array(512*9);
  const data=gbmSites,col=floor(x/10.6),row=floor(y/10.6),mark=immuneStain&&gliStain!==1;
  let nuclear=0,clear=1,cover=0,tint=0;
  for(let j=row-1;j<=row+1;j++)for(let i=col-1;i<=col+1;i++){
    const key=hi(i,j,2918),slot=(key&511)*9;
    const cx=(i+0.5+0.81*((key&65535)/65536-0.5))*10.6,
      cy=(j+0.5+0.81*((key>>>16)/65536-0.5))*10.6,dx=x-cx,dy=y-cy;
    const d2=dx*dx+dy*dy;
    if(d2>125)continue;
    if(data[slot]!==i||data[slot+1]!==j)gbmSeed(cx,cy,i,j,data,slot);
    const kind=data[slot+2];
    if(!kind)continue;
    const a=data[slot+3],b=data[slot+4],c=data[slot+5],s=data[slot+6],
      q=data[slot+7],z=data[slot+8],u=dx*c+dy*s,v=dy*c-dx*s;
    const bend=(q-0.5)*0.63*u*u/a,irregular=kind===2?0.315:0.087,
      t=v+bend+irregular*b*sin(0.78*u+11*z);
    const soma=sstep(1.59,0.72,hyp((u+1.55)/a,t/(b+0.58)))*sstep(125,85,d2);
    oE+=near*soma*(0.063+0.23*q);
    if(gliStain===1)oMarker=mx(oMarker,near*soma*(0.35+0.5*q));
    let n;
    if(kind===3){
      n=mitosis(u,v,4.7+0.9*z,h2(i,j,33923),px);clear=mitClear;
      if(d2<30)gLab='Glioblastoma · mitotic figure'
    }else{
      n=nucl(u,t,a,b*(1+irregular*sin(u+z)),1,0,px,1.39+q*1.1,(1-z)*0.913);
      if(kind===2&&nM>0.5)gLab='Glioblastoma · pleomorphic glial cell'
    }
    nuclear=mx(nuclear,n);
    if(nM>cover){cover=nM;if(mark)tint=kind===3&&stainMode==='ki67'?0.95:gbmTint(i,j)}
  }
  if(clear<1)oE*=mix(1,clear,near);
  oH+=nuclear*near*(1-0.169*sstep(0.3,1.65,px));
  if(gliStain===1)oMarker*=1-0.95*cover*near;else if(tint){oMarker=mix(oMarker,tint,cover*near);gliHide(tint)}
}
// How strongly the nucleus (i,j) takes up p53 or Ki-67. ATRX is kept (gliNuclei) and mutant IDH1 is absent.
function gbmTint(i,j){
  return stainMode==='ki67'?h2(i,j,17450)<0.27?0.66+0.32*h2(i,j,17451):0:stainMode==='p53'?h2(i,j,17452)<0.11?0.22+0.45*h2(i,j,17451):0.02:0
}
// The nuclei as dots, or from far off their mean. Leaves their share of the pixel in gdN and the marker in gdM, as glioDots does.
function gbmDots(x,y,px,crowd,pal,gap){
  const w=det(px,16,28),mean=crowd*8.9e-3*mix(50,57,pal),t=stainMode==='ki67'?0.22:stainMode==='p53'?0.067:0;
  gdN=gdM=0;
  if(w&&gap>7){
    const col=floor(x/10.6),row=floor(y/10.6);
    for(let j=row-1;j<=row+1;j++)for(let i=col-1;i<=col+1;i++){
      if(h2(i,j,2919)>=crowd)continue;
      const key=hi(i,j,2918),q=h2(i,j,2921),a=gbmLong(h2(i,j,2920),q,pal),
        c=discShare(hyp(x-(i+0.5+0.81*((key&65535)/65536-0.5))*10.6,y-(j+0.5+0.81*((key>>>16)/65536-0.5))*10.6),sqrt(a*gbmShort(a,q,h2(i,j,2922),pal)),px);
      gdN+=c;if(t&&c)gdM+=c*gbmTint(i,j)}
  }
  const uneven=px<150?1+0.4*speck(x/47,y/47)*det(px,60,150):1;
  gdN=mn(0.9,mix(mean*uneven,gdN,w));gdM=mix(mean*uneven*t,gdM,w);gdH=t&&gdN>1e-4?1-0.74*mn(1,gdM/gdN):1
}
// Site geometry is independent of the section scale and of neighbouring
// pixels. Cache the last few rows on demand, keyed by both cell indices.
let gbmSites=null;
function gbmSeed(x,y,i,j,data,slot){
  data[slot]=i;data[slot+1]=j;data[slot+2]=0;
  const gap=gbmGap(x,y);
  if(gap<10)return;
  const patch=gbmPatch(x,y),pal=sstep(56+124*patch,24,gap),front=gbmFront(x,y),
    dc=gbmDepth(x,y);
  const crowd=mix(0.33+0.42*patch,0.985,pal)*sstep(-4050,1980,front)*sstep(0.08,2.7,dc);
  if(h2(i,j,2919)>crowd||front>1740&&gap>30&&gbmVessels(x,y,0,true)<8.6)return;
  // At the infiltrating margin preserve the native neuronal somata.
  if(dc<2.86&&crowd<0.54&&(y<56000||sdf(S.callosum,x/1000,y/1000)>=0)){
    cxO=S.cortex;
    if(!cxClear(x,y,3.2))return
  }
  const z=h2(i,j,2920),q=h2(i,j,2921),k=h2(i,j,2922),divides=k<0.0055&&pal<0.34;
  // A dividing cell keeps its neighbors at a distance.
  if(!divides)for(let b=-1;b<2;b++)for(let a=-1;a<2;a++)if(h2(i+a,j+b,2922)<0.0055){
    const key=hi(i+a,j+b,2918);
    if(hyp((i+a+0.5+0.81*((key&65535)/65536-0.5))*10.6-x,(j+b+0.5+0.81*((key>>>16)/65536-0.5))*10.6-y)<9.4)return
  }
  let angle=PI*h2(i,j,2923);
  // Elongated, closely packed nuclei fan away from necrosis.
  if(z<pal)angle=atan2(gbmGap(x,y+9)-gap,gbmGap(x+9,y)-gap)+0.98*(k-0.5);
  const large=q>0.952&&pal<0.35,a=gbmLong(z,q,pal);
  data[slot+2]=divides?3:large?2:1;
  data[slot+3]=a;data[slot+4]=gbmShort(a,q,k,pal);
  data[slot+5]=cos(angle);data[slot+6]=sin(angle);data[slot+7]=q;data[slot+8]=z
}

// A tuft is a lobulated knot of capillary profiles. Each lumen has
// its own endothelial lining, with additional layers in the shared wall.
// Single vessels in the same lattice have only the first layer.
// Other tumors use the same tufts. A site says where one may stand (stands: 0 no, 1 yes; it gets the middle and whether this is a tuft), what its parts are
// called, and the share of the places that stay empty (few) or hold a single capillary (up to lone).
const gbmLoops=new Float64Array(15),GBM_TUFTS={name:'Glioblastoma · ',few:0.17,lone:0.834,
  stands:(x,y,tuft)=>gbmFront(x,y)>=2260&&gbmDepth(x,y)>=2.87&&gbmGap(x,y)>=(tuft?184:139)};
function gbmVessels(x,y,px,probe,site=GBM_TUFTS){
  voro(x,y,168,0.67,2924);
  if(vF>83)return 999;
  const i=vI,j=vJ,dx=vDx,dy=vDy,key=hi(i,j,2925),kind=h2(i,j,2926);
  if(kind<site.few)return 999;
  const tuft=kind>site.lone,scale=tuft?mn(1.1,(cellInr(i,j,168,0.67,2924)-1)/64):1;
  if(vF>(tuft?64*scale:19)+15)return 999;
  const cx=x-dx,cy=y-dy;
  if(!site.stands(cx,cy,tuft))return 999;
  const angle=h2(i,j,2927)*PI,c=cos(angle),s=sin(angle);
  let u=dx*c+dy*s,v=(dy*c-dx*s)*1.15;
  if(tuft){
    u+=1.48*sin(v/7+0.6);v+=1.09*sin(u/9)
  }
  const core=tuft?(7+6*h2(i,j,2928))*scale:4+9*h2(i,j,2928);
  let du=u,dv=v,r=core,dist=hyp(u,v)-r,outline=dist;
  const count=tuft?3+key%3:0;
  for(let k=0;k<count;k++){
    const t=TAU*(k+0.35*h2(k,key,2929))/count;
    const radius=scale*(3.8+6.4*h2(k,key,2931)),a=core+radius+scale*(11+3*h2(k,key,2930));
    const b=u-a*cos(t),f=v-a*sin(t),d=hyp(b,f)-radius;
    gbmLoops[3*k]=b;gbmLoops[3*k+1]=f;gbmLoops[3*k+2]=radius;
    outline=sMin(outline,d,11*scale);
    if(d<dist){dist=d;du=b;dv=f;r=radius}
  }
  const rim=tuft?14*scale:2.7;
  if(probe||outline>=rim)return outline-rim;
  gLab=site.name+(tuft?'glomeruloid microvascular proliferation':'capillary');
  const w=det(px,1.4,6);
  if(dist<0){
    // Place erythrocytes by their centres inside each lumen.
    let red=0;
    const seed=hi(floor(du-u+0.5),floor(dv-v+0.5),key);
    if(r>6.4){
      voro2(du,dv,6.9,0.62,seed);
      if(hyp(du-vDx,dv-vDy)<r-3.3)red=redFree(vDx,vDy,px,3.18,hi(vI,vJ,seed));
      if(hyp(du-wDx,dv-wDy)<r-3.3)red=mx(red,redFree(wDx,wDy,px,3.21,hi(wI,wJ,seed)))
    }else red=redFree(du,dv,px,mn(3.1,r-0.6),seed);
    oE+=0.073;oR+=mix(0.253,red*1.53,w);return -1
  }
  const t=atan2(dv,du);
  // Endothelium: plump and crowded in a tuft, flat and far between in a single capillary. The nuclei keep to the wall without standing in step.
  const inner=tuft?wallRow(t,r+2.43*scale,Math.round(TAU*(r+2.48*scale)/(8.9*scale)),dist-2.43*scale,0.5*scale,4.3*scale,2.05*scale,px,2.28,0.27,key&1023,0.97):
    wallRow(t,r+1.45,mx(3,Math.round(TAU*(r+1.45)/13)),dist-1.45,0.15,4.4,1.2,px,2.1,0.22,key&1023,0.66);
  let outer=0;
  if(tuft){
    // A second, more haphazard population fills the intervening septa.
    voro2(u/scale,v/scale,7.3,0.87,2936);
    for(let k=0;k<2;k++){
      const a=k?wDx:vDx,b=k?wDy:vDy,ff=k?vF2:vF;
      if(ff>5)continue;
      const dx=a*scale,dy=b*scale;
      let clear=hyp(u-dx,v-dy)-core,out=clear;
      for(let m=0;m<3*count;m+=3){
        const q=hyp(gbmLoops[m]-dx,gbmLoops[m+1]-dy)-gbmLoops[m+2];
        out=sMin(out,q,11*scale);clear=mn(clear,q)
      }
      if(clear<6.42*scale||out>10.65*scale)continue;
      const theta=PI*h2(k?wI:vI,k?wJ:vJ,2937);
      outer=mx(outer,nucl(a,b,3.93,2.91,cos(theta),sin(theta),px/scale,1.97,0.45))
    }
  }
  oH+=0.109+mix(0.387,mx(inner,outer)*(1-0.124*sstep(0.3,1.6,px)),w)-0.096*w*(1-w);
  oE+=0.488-0.056*(1-w)+0.266*sstep(rim-2.15,rim-0.61,outline);
  oY+=0.045*(1-w);
  if(gliStain===1)oMarker=0;
  else if(stainMode==='ki67'&&tuft)oMarker=w*mx(inner,outer)>0.5&&vnoise(u/3.1,v/3.1,17453)>0.66?0.8*w*c01(mx(inner,outer)):0;
  return -1
}
