// Active bacterial endocarditis on the inflow face of the anterior
// mitral leaflet. A friable platelet-fibrin mass over an eroded valve.
const ieLabel='Infective endocarditis · ';
function mitralVegetation(x,y,px,distance,o){
  if(px>=390)return false;
  const leaf=o.leaf,a=leaf.tip,dx=x-a.x,dy=y-a.y,
    u=-dx*a.c-dy*a.s-3350,v=dx*a.s-dy*a.c-202;
  if(v< -557||v>5000||u< -2830||u>3490)return false;
  // Use the actual leaflet surface at the attachment. Continue the
  // transverse coordinate out into blood and across the valve midline.
  const d=v<670?sdf(leaf.sh,x/1000,y/1000):0,
    z=mix(v,1000*d,sstep(-277,-200,v)*sstep(670,330,v));
  const rim=ieRim(x,y,u,z);
  if(rim>110||z<=0&&rim>0)return false;
  const loose=sstep(-126,-53,rim)*mx(sstep(0,72,z),sstep(0,56,rim));
  // Loss of endothelium and a variable depth of necrosis. A front of
  // acute inflammation extends into the surviving collagen beyond it.
  const depth=62+sstep(1520,240,abs(u-131))*(166+78*speck(u/287,53))+29*speck(x/58,y/48),
    gap=z+depth*sstep(0,-255,rim),lost=sstep(-48,0,gap);
  if(gap< -170)return false;
  if(lost<1)valveLeaflet(x,y,px,d,leaf);
  const w=det(px,1.2,5.8),patch=speck(x/123,y/147),grain=speck(x/37,y/35),
    base=sstep(485,70,gap-124*patch-49*grain),
    front=sstep(-170,-50,gap)*sstep(0,-44,rim),
    shell=sstep(-425,-36,rim)*sstep(30,217,z),
    focus=sstep(0.04,0.57,speck(x/315,y/264)+0.5*patch);
  if(lost){
    // Distorted laminae, with bands of red cells and alternating
    // compact pink fibrin and looser, paler strands.
    const h=z+0.00022*u*(u-0.33*z)+144*speck(u/303,z/389)+27*speck(u/78,z/83),
      wave=speck(u/257,h/77)+0.42*speck(u/88,h/29)+0.22*grain,
      trapped=sstep(0.34,0.84,wave)*(1-base)*(1-loose),
      fine=w?0.27*speck(u/24,h/3.6)+0.23*speck(x/5.1,y/4.7)+0.14*speck(x/1.7,y/2.9):0,
      density=0.74-0.22*wave+0.15*patch+0.14*grain+w*fine;
    oE=mix(oE,mx(0.04,density-0.44*trapped+0.19*base+0.061*lowGrain(x,y)),lost);
    oH=mix(oH,0.072+0.09*base+0.048*grain+0.049*focus,lost);
    if(trapped)oR+=trapped*mix(0.24,w?1.2*rbcM(x,y,px,13590,0.68):0,w)
  }
  const microbes=(shell+0.87*focus)*sstep(-74,12,gap)*sstep(68,0,rim);
  const colony=microbes?ieColonies(x,y,px,microbes):0;

  gLab=ieLabel+(colony>0.45?'bacterial colonies':z<0?'valve injury':
    base>0.54?'acute inflammation':'fibrin');
  const cell=front&&colony<1?ieInflammation(x,y,px,front*(1-colony),w,v,a):0;
  if(loose)ieFringe(x,y,px,rim,loose,mx(colony,cell),leaf);
  return true
}

// Fused lobes with deep clefts. Sample the same contour at the centres
// of passing erythrocytes so a fold in the surface cannot cut a cell.
function ieRim(x,y,u,z){
  let rim=hyp((u-65)*0.81,z-795)-1610;
  rim=sMin(rim,hyp(u-830,z-2130)-1250,282);
  rim=sMin(rim,hyp(u-1440,(z-3030)*0.74)-923,240);
  rim=sMin(rim,hyp(u-2310,(z-2960)*1.08)-567,145);
  rim=sMin(rim,hyp(u+881,(z-2380)*0.89)-704,218);
  rim=sMin(rim,hyp(u+1350,z-2910)-364,129);
  rim=mx(rim,192-hyp((u-2410)*0.19,z-1800+0.31*(u-2200)));
  if(rim>600)return rim;
  return rim+265*speck(x/317,y/440)+126*speck(x/131,y/109)+54*speck(x/44,y/63)+20*speck(x/17,y/14)+6*speck(x/4,y/5)
}
function ieFits(x,y,rank,leaf){
  const a=leaf.tip,dx=x-a.x,dy=y-a.y,u=-dx*a.c-dy*a.s-3350,v=dx*a.s-dy*a.c-202,
    z=v<670?mix(v,1000*sdf(leaf.sh,x/1000,y/1000),sstep(670,330,v)):v;
  const rim=ieRim(x,y,u,z);
  if(z<3||rank>=233*sstep(-81,62,rim+24*speck(x/31,y/28)))return false;
  if(rim<12){
    voro(x,y,10.6,0.69,13595);
    if(vF<7.2&&h2(vI,vJ,13596)<ieActivity(x-vDx,y-vDy,v-vDx*a.s+vDy*a.c))return false
  }
  return true
}
// Open the outer laminae into twisted threads, leaving plasma channels
// and progressively more intact red cells between them. Close to the
// leaflet keep the inflammatory front in the collagen.
function ieFringe(x,y,px,rim,t,solid,leaf){
  const w=det(px,1.35,4),fill=sstep(-81,62,rim+24*speck(x/31,y/28)),
    red=w?mn(1,cardiacRed(x,y,px,ieFits,leaf,0)):0;
  let strand=0;
  if(w){
    const a=y+0.39*x+63*vnoise(x/92,y/78,13603)+9*vnoise(x/21,y/24,13604),
      b=x-0.39*y,c=a+1.7*vnoise(x/5,y/5,13607);
    strand=w*(vnoise(b/13,c/1.63,13605)-0.5+0.35*speck(b/8,a/0.87)+0.25*speck(x/1.7,(y-x*0.8)/9))
  }
  const fibrin=sstep(34,-60,rim-88*strand-28*speck(x/18,y/16)),
    cover=mx(solid,fibrin),plasma=t*(1-cover),
    keep=1-t*(1-cover*(1-w*red*(1-solid)));
  oH*=keep;oE*=keep*(1+0.53*t*strand*(1-solid));oR*=keep;oMarker*=keep;
  oR+=mix(fill,0.28*(1-cover)-Math.log(1-0.71*red)/0.82,w)*t*(1-solid);
  oE+=plasma*mix(0.06,0.16,w);oY+=0.044*w*t*red*(1-solid);
  if(keep<0.32){gLab='Blood';gOrg='Left ventricle'}
  // Rejoin the native blood, including its platelets and leukocytes.
  if(rim>42){
    const h=oH,e=oE,r=oR,b=oY,name=gLab,f=sstep(42,110,rim);
    oH=oE=oR=oY=0;
    blood(x,y,px);
    oH=mix(h,oH,f);oE=mix(e,oE,f);oR=mix(r,oR,f);oY=mix(b,oY,f);oMarker*=1-f;
    if(f<0.5)gLab=name
  }
}

// Lobulated basophilic clumps, especially along the exposed face.
// Individual cocci resolve as fine dark granules only at high power.
function ieColonies(x,y,px,load){
  const q=0.74*speck(x/89,y/118)+0.53*speck(x/31,y/49)+0.29*speck(x/16,y/12)+0.34*load;
  if(q<0.43)return 0;
  let f=sstep(0.56,0.81,q+0.13*speck(x/4,y/4))*sstep(0.06,0.51,load);
  if(!f)return 0;
  // Narrow clefts separate packed groups within the larger colonies.
  // The same gaps and individual cocci appear in both stains.
  const split=abs(speck(x/16,y/21)+0.42*speck(x/6,y/8)+0.14*speck(x/1.8,y/2.4));
  f*=1-0.89*sstep(0.13,0.015,split)*sstep(-0.28,0.32,speck(x/29,y/34));
  const w=det(px,0.33,1.64);
  const grain=0.45*speck(x/9,y/7)+0.24*speck(x/3,y/3);
  let h=1.43+grain,uptake=0.47+0.29*grain;
  if(w){
    voro(x,y,1.05,0.97,13593);
    const size=0.26+0.29*h2(vI,vJ,13594),coccus=aa(size-vF,px+0.15);
    h+=1.59*w*(coccus-0.37);
    if(stainMode==='gram')uptake=mix(uptake,c01(0.045+0.12*grain+coccus*(0.82+0.27*h2(vI,vJ,13606)+0.23*grain)),w)
  }
  if(stainMode==='gram'){
    oMarker=f*uptake;
    h=0.06
  }
  oE=mix(oE,0.24,f);oH=mix(oH,h,f);oR*=1-f;
  return f
}

// Dense foci of neutrophils fade into fields of karyorrhectic debris.
// Choose cells at their centres and fit the lobes inside close contacts.
function ieActivity(x,y,v){
  const focal=sstep(-0.02,0.54,speck(x/315,y/264)+0.43*speck(x/115,y/172)),
    near=sstep(347,-118,v-149*speck(x/193,y/164));
  return c01(0.038+0.89*near+0.68*focal)*c01(0.78+0.51*speck(x/52,y/41)+0.38*speck(x/18,y/24))
}
function ieInflammation(x,y,px,front,w,v,a){
  const load=ieActivity(x,y,v),f=front*(1-w)*load;
  oH+=f*(0.22-0.47*oH);oE+=f*(0.16-0.37*oE);oR*=1-0.4*f;
  if(!w)return 0;
  voro(x,y,10.6,0.69,13595);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(h2(i,j,13596)<ieActivity(x-dx,y-dy,v-dx*a.s+dy*a.c)){
    // A variable fraction of cytoplasm remains discernible among
    // strands of fibrin. Some nuclei are pyknotic, others still lobated.
    const e=oE,h=oH,old=gLab,tilt=h2(i,j,13597),injury=h2(i,j,13598),
      k=mx(1.03+0.3*injury,5.15/cellInr(i,j,10.6,0.69,13595)),
      x1=(dx+dy*(tilt-0.5)*0.38)*k,y1=dy*k*(1.02+0.28*tilt),
      m=leuko(x1,y1,hyp(x1,y1),px*k,0.59*h2(i,j,13599)),
      t=w*front,cover=t*m*(0.65-0.27*injury);
    oH=h+t*((oH-h)*(1.02-0.31*injury)-h*m);
    oE=e*(1-cover)+cover*(0.33+0.18*speck(x/3,y/3));
    oR*=1-cover;
    gLab=t*m>0.46?ieLabel+'neutrophil':old;
    if(m>0.15)return t*m
  }
  voro(x,y,4.7,0.89,13600);
  if(h2(vI,vJ,13601)<0.29)oH+=1.72*front*w*load*aa(0.48+1.37*h2(vI,vJ,13602)-vF,px);
  return 0
}
