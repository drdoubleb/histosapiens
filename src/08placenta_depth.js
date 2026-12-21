// The same bed in sagittal section, s along the basal plate and z out
// through the muscle (µm). Lobules of different widths and depths meet
// along an irregular interface. The shoulders retain surface attachment.
// A row describes the two ends of an axis and the radius at each end.
function placentalLobules(){
  const bed=[
    [-8060,900,-8180,2250,890,540],[-6900,1120,-5650,2970,1460,1290],
    [-5750,1850,-7050,3650,820,480],[-4600,1130,-3120,3660,1860,1330],
    [-2910,2850,-4320,4700,1180,710],[-2080,990,-180,3280,1620,1370],
    [-370,1040,-150,4210,1890,910],[1350,1450,1720,3180,1260,1020],
    [3030,1320,3830,4030,1710,1650],[3530,4270,2460,5180,930,540],
    [5710,1230,5290,2500,1480,1070],[6750,920,7410,2490,1140,630],
    [9130,960,9350,3070,1850,1420],[9430,3250,8130,4100,880,540],
    [11170,1230,11700,2540,1330,975],[11700,1970,12320,3210,530,305]
  ],outer=[
    [-3250,3060,-2950,5420,1310,1270],[-2700,5120,-1950,7460,1330,1430],
    [-1940,3580,1540,6700,1690,2080],[3110,4570,2640,6270,1350,1310],
    [0,4620,-460,8090,2130,1720],[-1840,7500,-2280,8690,1260,1060],
    [-650,8270,1320,8670,1770,1390],[1720,7360,2780,8610,1380,850]
  ],bundles=[
    [-7150,1760,-6090,2330,133,260],[-5040,2940,-4230,3070,215,85],
    [-3590,4050,-2720,4780,137,237],[-3860,1410,-2750,2280,365,112],
    [-2580,2190,-1810,3080,240,141],[-1010,2000,155,2650,118,167],
    [1100,2410,490,2880,150,114],[-484,3910,60,3630,86,123],
    [1340,3920,2130,3150,302,171],[2340,1840,3730,2720,137,344],
    [3140,4460,4120,4580,180,253],[4760,2610,5500,4110,130,382],
    [6500,3180,7980,1450,410,173],[8390,3190,9380,2560,150,212],
    [10410,2170,11370,3160,200,119],[11760,1520,12090,1680,82,112]
  ],remnants=[
    [-2840,5940,-2240,6940,180,93],[-2300,4620,-1160,5680,358,169],
    [120,5950,820,6390,85,135],[1680,5080,2440,5840,240,118],
    [-1600,7390,-840,7230,145,85],[2450,7160,3660,7220,95,198]
  ];
  // Index once along the bed. Include the rounding distance and ample
  // clearance for capillaries, trophoblast and neighbouring uterine vessels.
  const strips=Array.from({length:28},()=>[]);
  for(const group of [bed,outer,bundles,remnants])for(const [a,b,c,d,r,t] of group){
    const u=c-a,v=d-b,pad=mx(r,t)+1030,
      axis={a,b,u,v,f:1/(u*u+v*v),r,dr:t-r,extra:group===outer||group===remnants,
        muscle:group===bundles||group===remnants,lo:mn(b,d)-pad,hi:mx(b,d)+pad};
    for(let j=mx(0,13+floor((mn(a,c)-pad)/1000));j<=mn(27,13+floor((mx(a,c)+pad)/1000));j++)
      strips[j].push(axis)
  }
  return strips
}
let villousStrips=null;
function villousExtent(s,z,through){
  if(!villousStrips)villousStrips=placentalLobules();
  const u=s+145*sin(z/582+0.37)+330*(vnoise(s/814,z/655,1878)-0.5),
    v=z+270*(vnoise(s/711,z/896,1879)-0.5),
    strip=villousStrips[13+floor(u/1000)];
  if(!strip)return -1e4;
  let h=-1e4;
  for(let i=0;i<strip.length;i++){
    const a=strip[i];
    if(v<a.lo||v>a.hi||a.extra&&!through)continue;
    const x=u-a.a,y=v-a.b,k=c01((x*a.u+y*a.v)*a.f),
      depth=a.r+a.dr*k-hyp(x-k*a.u,y-k*a.v);
    h=a.muscle?sMin(h,-depth,145):-sMin(-h,-depth,366)
  }
  return h+184*(vnoise(s/262,z/246,1880)-0.5)+72*(vnoise(s/94,z/84,1881)-0.5)
    +23*(vnoise(s/31,z/24,1882)-0.5)
}
// The first villi are continuous with the pre-existing intervillous
// space. Towards the outer surface a thin rim of fibrin covers the
// projecting lobule. It does not carry the cut ends of the serosa with it.
function deepBed(s,z,through){
  const extent=villousExtent(s,z,through);
  return z>1600?extent:-sMin(z-muscleBoundary(s),-extent,245)
}
// Restore the thin gap around free villi gradually at the shoulders of
// the defect. Round the protruding edge under a layer of surface fibrin.
function invasiveMargin(x,y,s,z,depth){
  if(z>8160)return depth-sstep(8160,8530,z)*(39+51*vnoise(s/158,z/195,1883));
  if(z<1500&&abs(s-1755)>11100)
    return depth-sstep(11100,11650,abs(s-1755))*sstep(1500,1200,z)*(8+21*vnoise(x/46,y/43,8194));
  return depth
}
function intramuralVilli(x,y,px,s,z,o,through){
  const depth=deepBed(s,z,through);
  if(depth<=0)return false;
  gOrg='Placenta';
  const margin=invasiveMargin(x,y,s,z,depth);
  if(z>8160&&margin<=0){
    gLab='Percreta · surface fibrin';
    oE=0.83+0.17*vnoise(s/86,z/46,1885)+(px<32?0.12*speck(x/8,y/8):0);oH=0.06;oR=0;
    return true
  }
  placentalVilli(x,y,px,margin,margin<290?o.invading:null);
  // Patchy basal fibrinoid lies between some villi and the muscle.
  if(z<8160&&px<47&&margin>=0&&margin<21&&gLab.startsWith('Intervillous')&&
      margin<21*vnoise(s/142,z/116,1886)&&!(z<1500&&abs(s-1755)>11100)){
    oH=0.065;oE=0.74+0.26*speck(x/8,y/8);oR=0;gLab='Fibrinoid'
  }
  gLab=(through?'Percreta · ':'Increta · ')+gLab;
  return true
}
