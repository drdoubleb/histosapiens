// Acute CPP crystal arthritis. Keep the medial articular surfaces and
// cortex intact. Crystals lie WITHIN the matrix and spill into fluid.
const cppLabel='CPPD · ';
function addCppd(K){
  NEW(add('Knee joint',EL(66.1,1254,2.92,6.44,0,1),0,cppRecess,{K,path:'cppd'}));
  NEW(add('Knee joint',EL(77.5,1265.8,12.2,6.48,0,1),0,cppKnee,{K,path:'cppd'}))
}
// Short rods and oblique rhomboids. Most are faint, even in a preserved
// sample. For positive elongation, horizontal is blue and vertical yellow.
function cppCrystal(x,y,px,a,z,key,scale,amount,room){
  const c=cos(a),s=sin(a),u=x*c+y*s,v=y*c-x*s,q=h2(key,4,15464),
    rod=q<0.59,l=(1.21+2.16*h2(key,5,15464))*scale,
    r=mn(0.69*l,(rod?0.4+0.39*z:0.81+0.58*z)*scale),
    tilt=rod?0.21:0.59,fit=room?mn(1,room/hyp(l+tilt*r,r)):1,
    b=mx(abs(u-v*tilt)-l*fit,abs(v)-r*fit),
    f=amount*aa(-b,px+0.17);
  if(f<=0)return;
  const rim=sstep(0.48,0,-b),visible=0.25+0.64*z+0.07*speck(gX*1.7,gY*1.5);
  oH=mix(oH,visible*(0.089+0.358*rim),f);
  oE=mix(oE,0.089+0.097*rim,f);
  if(stainMode==='urate')oMarker=f*(s*s-c*c)*(0.085+0.74*z)*(1-0.29*rim+0.12*speck(gX*1.9,gY*1.6));
  if(f>0.44)gLab=cppLabel+'CPP crystal'
}
// Patchy mineral follows bundles of meniscal fibrocartilage and arcs
// through the uncalcified hyaline cartilage beneath the smooth surface.
function cppKnee(x,y,px,dist,o){
  if(px>=390||x<68700||x>88200||y<1260800||y>1268930)return false;
  if(kneeJoint(x,y,px,dist,o)===false)return false;
  const men=gLab==='Medial meniscus'||gLab==='Radial tie fibres'||gLab==='Fibrochondrocyte'||gLab==='Fibroblast';
  if(!men&&gLab!=='Articular cartilage'&&gLab!=='Chondrocyte')return;
  let band;
  if(men){
    const u=x-72800,v=y-1264910-0.30*u+0.000021*u*u,
      d=v+109*speck(x/758,y/871)+45*speck(x/284,y/203);
    band=sstep(68900,70300,x)*sstep(77480,75000,x)*mx(sstep(614,66,abs(d)),0.74*sstep(235,0,abs(d+950+0.19*u)))
  }else{
    const d=1000*(KTT+o.K.dT(x/1000,y/1000));
    if(d<209||d>1590)return;
    band=sstep(70200,73700,x)*sstep(87800,84900,x)*sstep(568,68,abs(d-858+147*speck(x/937,y/770)+51*speck(x/225,y/303)))
  }
  if(!band)return;
  const cluster=band+0.53*speck(x/563,y/319)+0.44*speck(x/183,y/142)
    +0.29*speck(x/63,y/47)+0.23*speck(x/17,y/14),
    f=sstep(0.47,0.96,cluster)*sstep(0,0.46,band);
  if(!f)return;
  const grit=0.36*speck(x/11,y/17)+0.31*det(px,3,12)*speck(x/3.6,y/4.3)+0.24*lowGrain(x,y),
    load=f*c01(0.85+0.66*grit),w=det(px,0.65,3);
  // Replace the light from the pale crystal profiles as they recede.
  const far=stainMode==='urate'?0:1-w;
  oH=mix(oH,1.21+1.38*grit+0.05*w-0.06*far*(1-det(px,6,20)),load);
  oE=mix(oE,0.395-0.14*grit-0.072*far,load);oR*=1-load;
  if(w){
    voro(x,y,4.8,0.68,15465);
    // Mineral-rich clumps obscure many of the individual profiles in H&E.
    const key=hi(vI,vJ,15466),contrast=stainMode==='urate'?1:
      0.15+0.68*h2(vI,vJ,15469)*sstep(0.38,-0.38,grit);
    cppCrystal(vDx,vDy,px,PI*h2(vI,vJ,15467),h2(vI,vJ,15468),key,0.75,w*load*contrast,cellInr(vI,vJ,4.8,0.68,15465))
  }
  if(f>0.37)gLab=cppLabel+(men?'meniscal deposits':'chondrocalcinosis')
}
// Decide which cells are present at their centres, keeping the same
// outlines in both preparations. Most of the exudate is neutrophilic.
function cppExtent(x,y){
  return sstep(1249100,1251450,y)*sstep(1259400,1257010,y)*sstep(68300,67200,x)
}
function cppPatch(x,y){
  return speck(x/188,y/149)+0.49*speck(x/61,y/74)
}
function cppOccupied(x,y,fluid){
  return h2(vI,vJ,15103)<cppExtent(x,y)*c01((fluid?0.59:0.74)+0.41*cppPatch(x,y))
    &&cellInr(vI,vJ,19.3,0.71,15102)>5.74
}
function cppNeutrophil(x,y,px,w,fluid){
  voro(x,y,19.3,0.71,15102);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(vF>8.9||!cppOccupied(x-dx,y-dy,fluid))return false;
  const a=0.59*h2(i,j,15104),h=oH,e=oE,name=gLab,
    size=mn(cellInr(i,j,19.3,0.71,15102)/6.3,0.89+0.23*h2(i,j,15107)),
    m=leuko(dx/size,dy/size,vF/size,px/size,a),q=m*w;
  oH=h*(1-q)+(oH-h)*w;oE=e*(1-q)+(oE-e)*w;
  gLab=q>0.47?cppLabel+'neutrophil':name;
  if(fluid&&m>0&&h2(i,j,15105)<0.33){
    // A short inclusion beside the nuclear lobes.
    cppCrystal(dx/size+3.87*sin(40*a),dy/size-3.87*cos(40*a),px/size,40*a,
      h2(i,j,15108),hi(i,j,15106),0.79,q)
  }
  return m>0
}
function cppRecess(x,y,px,dist,o){
  if(px>=390||x<65100||x>68300||y<1249100||y>1259400)return false;
  if(kneeJoint(x,y,px,dist,o)===false)return false;
  const fluid=gLab==='Joint cavity';
  if(!fluid&&gLab!=='Synovial membrane'&&gLab!=='Subsynovial tissue'&&gLab!=='Synoviocyte')return;
  const extent=cppExtent(x,y),patch=cppPatch(x,y),w=det(px,1.3,5),
    load=extent*c01((fluid?0.59:0.74)+0.41*patch);
  if(!fluid){
    oH+=extent*0.055;oE+=0.041*load;
    if(extent>0.32)gLab=cppLabel+'acute synovitis'
  }else{
    oE+=extent*(0.102+0.043*patch+0.048*speck(x/61,(y+0.21*x)/7.1));
    oH+=0.024*load;
    if(extent>0.32)gLab=cppLabel+'joint fluid'
  }
  // At low power a neutrophil displaces some of the pink stroma.
  // Match the mean light of the resolved cells in each compartment.
  const far=(1-w)*(1-w)*load;
  if(stainMode==='urate'){
    oH+=0.137*(1-w)*load;oE+=0.042*(1-w)*load
  }else{
    oH+=(fluid?0.08:0.043)*far;
    oE+=(fluid?0.038:-0.028)*far
  }
  if(!w||cppNeutrophil(x,y,px,w,fluid)||!fluid||px>=2.8)return;
  voro(x,y,7.95,0.71,15459);
  if(vF>4.65||h2(vI,vJ,15460)>0.19*extent)return;
  // Keep the free crystals clear of cells. Scale them to fit their
  // available spaces so neighbouring profiles cannot cut them off.
  const i=vI,j=vJ,dx=vDx,dy=vDy,cx=x-dx,cy=y-dy,
    room=mn(4.5,cellInr(i,j,7.95,0.71,15459));
  voro(cx,cy,19.3,0.71,15102);
  if(vF<6.95+room&&cppOccupied(cx-vDx,cy-vDy,true))return;
  cppCrystal(dx,dy,px,PI*h2(i,j,15461),h2(i,j,15462),hi(i,j,15463),1,det(px,0.72,2.8),room)
}
