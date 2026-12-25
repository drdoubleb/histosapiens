// A single folded cavity in the two serous examples. The upper surface of
// the fold crosses the same field as a septum in the multilocular tumor.
// Keep the length of each contour to carry a row of cells around its bends.
function ovCystPrepare(o){
  if(o.ovLocules)return;
  retainFields(o,'ovLocules','ovFronds','ovNuclei');
  const lining=[[-56.9,833.02],[-57.8,833.01],[-58.95,833.13],[-62.3,833.18]];
  const locules=o.path==='ov-mucinous'?[
    [[-63.35,830.38],[-62.3,826.42],[-59.8,823.87],[-57.1,823.72],[-55.57,826.82],
      [-55.84,831.9],...lining],
    [[-55.7,822.38],[-51.67,822.58],[-48.7,824.64],[-47.71,827.8],[-48.53,829.67],
      [-51.47,830.41],[-54.53,829.53],[-55.08,826.59]],
    [[-54.7,830.56],[-51.38,830.74],[-48.05,830.19],[-47.15,833.21],[-47.52,835.68],
      [-49.61,836.57],[-53.83,835.78],[-55.32,833.6]],
    [[-63.35,834.91],[-60.7,833.97],[-56.59,833.78],[-54.44,836.29],[-55.1,840.27],
      [-57.17,842.18],[-61.4,842.39],[-63.53,840.75]],
    [[-63.06,843.02],[-59.44,842.93],[-55.88,842.33],[-54.76,845.11],
      [-55.01,848.9],[-56.57,849.65],[-60.23,848.03],[-62.4,845.74]],
    [[-54.53,840.48],[-53.66,836.84],[-50,836.99],[-47.17,839.48],[-47.68,842.12],
      [-51.92,842.95],[-54.31,842.31]],
    [[-54.23,843.58],[-51.86,843.71],[-50.62,845.53],[-50.84,849.74],[-52.08,850.97],
      [-54.13,849.74],[-54.06,846.63]],
    [[-49.76,844.59],[-46.9,842.65],[-42.36,842.49],[-40.48,845.5],[-40.86,850.02],
      [-45.47,851.62],[-49.62,850.15]],
    [[-48.49,837.34],[-46.84,836.6],[-46.46,838.51],[-45.01,840.21],[-46.34,841.45],[-46.73,839.21]]
  ]:[[
    [-63.45,830.5],[-62.4,826.4],[-59.8,823.4],[-55.2,822.14],[-51.1,822.7],[-48,825.4],
    [-47.35,828.85],[-47.4,833.5],[-46.5,838.4],[-42.3,841.9],[-40.5,844.63],
    [-40.35,848.65],[-41.7,851.3],[-49.2,851.5],[-55.1,850.5],[-60.5,847.5],
    [-63.17,843.61],[-63.8,839.42],[-62.6,835.3],[-59,834.15],[-56.2,833.7],[-55.74,833.24],...lining
  ]];
  o.ovLocules=locules.map(p=>mkShape(crSpline(p,true,0.36),0.48,0.074,true));
  if(o.path==='ov-mucinous'){
    // Smaller daughter locules sit in the wider septal junctions.
    for(const [x,y,r,a] of [[-44.3,841.2,0.77,0.31],[-50.3,851,0.82,-0.6],[-50.4,843.8,0.63,0.81],
      [-56.9,822.7,0.73,0.65],[-55.3,841.8,0.5,0.1],[-55.96,833.3,0.39,-0.79]])
      o.ovLocules.push(mkShape(ellP(x,y,r,0.68*r,a),0.48,0.034,true))
  }
  if(o.path==='sbot')ovBranches(o)
}
function ovCystFluid(x,y,px,muc,i,prefix){
  gLab=prefix+(muc?'luminal mucin':'cyst lumen');
  if(!muc){oE=0.029;oH=0.005;return}
  const strand=det(px,5,59),z=h2(i,0,16900),v=y+216*(vnoise(x/470,y/399,16937)-0.5);
  oE=0.032+0.154*z+0.028*(vnoise(x/380,y/291,16901)-0.5);
  oH=0.092-0.074*z+strand*0.029*sstep(0.45,0.9,vnoise(x/150,v/15,16902))
}
function ovCystStroma(x,y,px,o,depth,core,axis){
  gLab=o.prefix+(core>0.5?'fibrovascular core':'fibrous cyst wall');
  const loose=vnoise(x/212,y/179,16903),w=det(px,1.7,6);
  if(core&&axis<7.4&&depth>2){
    const width=2.47+1.83*vnoise(x/39,y/56,16942),
      lumen=line(axis,width,px),wall=line(abs(axis-width-0.74),0.91,px);
    if(lumen>0.5)gLab=o.prefix+'capillary';
    oE=mix(0.32+0.21*wall,0.078,lumen);oH=0.018+0.054*wall;
    oR=lumen*mix(0.29,1.32*(w?rbcM(x,y,px,16904,0.47):0),w);return
  }
  // Keep a small vessel entirely in the septum, clear of both linings
  // and of the fibrous capsule at the periphery of the mass.
  if(!core&&depth>36&&px<92){
    voro(x,y,249,0.8,16943);
    const r=13+15*h2(vI,vJ,16944);
    if(vF<r&&h2(vI,vJ,16945)<0.36){
      const a=(x-vDx)/1000,b=(y-vDy)/1000;
      if(sdf(o.sh,a,b)< -0.37&&o.ovLocules.every(sh=>sdf(sh,a,b)>0.24)){
        vesselRing(x,y,px,vDx,vDy,vF,r,r*0.34,16946);
        gLab=o.prefix+'stromal vessel';return
      }
    }
  }
  fibro(x,y,px,0.381-0.181*core+0.32*loose,16905);
  if(depth<8)oH*=sstep(1,8,depth);
  const density=0.42-0.11*core+0.35*sstep(174,0,depth);
  let h=0;
  if(w){
    voro(x,y,15.3,0.81,16906);
    if(h2(vI,vJ,16907)<density){
      const a=PI*vnoise((x-vDx)/70,(y-vDy)/70,16908)+h2(vI,vJ,16909);
      h=nucl(vDx,vDy,4.34,1.69,cos(a),sin(a),px,1.97,0.31)
    }
  }
  oH+=mix(0.09*density,h,w)*sstep(1.4,7.8,depth)
}
// Mildly undulating tubal lining with a patchy fringe of cilia, or tall
// cells with a single basal row of nuclei and mucin in their apical halves.
function ovSimpleLining(x,y,px,o,sh,i,b,muc){
  const arc=sarc(sh,x/1000,y/1000)*1000,L=sh.L*1000,count=Math.round(L/(muc?9.44:8.36)),
    pitch=L/count,k=floor(arc/pitch),t=arc-(k+0.5)*pitch,
    a=h2(k,i,16910),z=h2(k,i,16911),r=h2(k,i,16912),
    cilia=!muc&&r>0.27,crest=0.47*vnoise(x/87,y/73,16913)+0.53*vnoise(x/37,y/44,16914),
    high=(muc?21.2+16.4*crest:10.1+8.1*crest)+1.74*(z-0.5)-0.056*t*t,
    tip=high-b;
  if(tip<(cilia?-4.2:0))return ovCystFluid(x,y,px,muc,i,o.prefix);
  gLab=o.prefix+(muc?'mucinous columnar lining':cilia?'ciliated epithelium':'secretory cell');
  if(tip<0){
    let c=0.46;
    if(secFibre){
      const bend=0.62*sin(t*1.43+a*4)+0.23*tip*(a-0.45)+0.41*speck(x,y);
      c=aa(3.28+0.96*sin(5.7*t)+tip+0.62*speck(x*2.37,y),px)*
        (0.46+0.38*det(px,0.25,0.93)*sin(t*8.4+bend+0.78*tip))
    }
    oE=0.03+0.58*c;oH=0.018+0.139*c;return
  }
  const w=det(px,1.3,6),u=t+(a-0.5)*1.45+(z-0.5)*(b-8)*0.14,
    v=b-(muc?6.09+1.62*z:0.49*high+1.29*(r-0.5)),
    ih=stainMode==='p53',h=w&&a>0.045?
      nucl(u,v,2.26+0.69*z,muc?3.72+1.06*a:3.31+0.58*a,1,0,px,2.19+0.38*r,0.32+0.25*z):0;
  if(ih){
    const q=h2(k,i,16915);
    oMarker=mix(muc?0.005:0.012,h&&q<0.089?nM*(0.48+0.397*z):0,w)
  }
  const apical=muc?sstep(8,15,b)*sstep(0,1.6,tip)*sstep(0,1.38,pitch*0.5-abs(t)):0;
  oH=mix(muc?0.159:0.31,h*(1-0.1*sstep(0.64,1.6,px)),w)+0.047+0.055*apical;
  oE=0.423+0.093*(z-0.5)-0.351*apical+0.235*line(tip,0.88,px)+0.11*line(b,0.84,px);
  if(secFibre)oE+=secFibre*0.12*speck(x/1.83,y/1.91)
}
function ovCystWall(x,y,sh){
  const u=x+57800,v=y-833000;
  return -1000*sdf(sh,x/1000,y/1000)+44*(vnoise(u/219,v/213,16916)-h2(0,0,16916))+
    19*(vnoise(u/58,v/84,16917)-h2(0,0,16917))
}
function ovCysts(x,y,px,free,o){
  const muc=o.path==='ov-mucinous',trees=o.path==='sbot',X=x/1000,Y=y/1000;
  let gap=480;
  for(let i=0;i<o.ovLocules.length;i++){
    const sh=o.ovLocules[i];
    if(X<sh.bx0-0.48||X>sh.bx1+0.48||Y<sh.by0-0.48||Y>sh.by1+0.48)continue;
    const b=ovCystWall(x,y,sh);
    if(trees&&b> -130)return ovPapillae(x,y,px,o,sh,b);
    if(b<0){gap=mn(gap,-b);continue}
    if(b<42)return ovSimpleLining(x,y,px,o,sh,i,b,muc);
    return ovCystFluid(x,y,px,muc,i,o.prefix)
  }
  ovCystStroma(x,y,px,o,mn(free,gap),0,0)
}

// Index tapered axes once. A wide primary stalk carries successively
// shorter branches, ending in delicate fronds with small capillaries.
function ovBranches(o){
  const bins=o.ovFronds=new Map();
  o.ovNuclei=new Float64Array(256*3);
  let serial=0;
  function branch(x,y,a,L,r,order){
    const n=++serial,c=cos(a),s=sin(a),dx=c*L,dy=s*L,pad=1.27*r+176,
      arm={x,y,c,s,L,r,tip:r*(0.55+0.71*h2(n,1,16918)),vessel:order>0&&h2(n,0,16918)>0.27};
    for(let j=floor((y+mn(0,dy)-pad)/256);j<=floor((y+mx(0,dy)+pad)/256);j++)
      for(let i=floor((x+mn(0,dx)-pad)/256);i<=floor((x+mx(0,dx)+pad)/256);i++){
        const key=i+256*j;
        if(!bins.has(key))bins.set(key,[]);
        bins.get(key).push(arm)
      }
    if(!order||L<114)return;
    const count=order+3+floor(2.5*h2(n,2,16918));
    for(let i=0;i<count;i++){
      const f=0.13+0.87*(i+h2(n,i,16919))/count,
        bend=(0.51+1.11*h2(n,i,16920))*((i+n)&1?1:-1);
      branch(x+dx*f,y+dy*f,a+bend,L*(0.24+0.29*h2(n,i,16921)),mx(6.3,r*(0.28+0.22*h2(n,i,16922))),order-1)
    }
  }
  branch(-58172,833204,-1.79,1390,155,3);
  branch(-57360,833148,-1.29,2260,175,3);
  branch(-59020,833334,-1.96,2920,305,3);
  branch(-60810,833430,-1.53,1870,113,3);
  branch(-56140,833427,-0.72,3490,212,3);
  branch(-59530,833976,1.99,2310,139,3);
  branch(-56820,833376,1.23,3620,318,3);
  branch(-64010,838330,0.42,2830,190,3);
  branch(-41180,844230,2.85,3250,301,3);
  branch(-55010,850854,-1.03,3700,254,3);
  branch(-54010,851050,-1.49,2090,247,3);
  branch(-62870,841240,-0.1,2150,142,3);
  branch(-60210,834450,1.13,3810,259,3);
  branch(-58790,834370,1.65,3940,292,3);
  branch(-57820,834270,1.29,1570,156,2);
  branch(-54790,833136,0.36,2580,176,3);
  branch(-41340,850390,-2.25,3050,277,3)
}
let ovAxis=0,ovBase=0,ovHeight=0;
function ovSbtBand(x,y,o,b){
  const u=x+43*sin(y/127)+31*sin(x/237)+18*(vnoise(x/68,y/62,16923)-0.5),
    v=y+33*sin(x/116)+35*sin(y/243)+20*(vnoise(x/54,y/57,16924)-0.5),
    arms=o.ovFronds.get(floor(u/256)+256*floor(v/256));
  let dist=220,channel=220;
  if(arms){
    for(let j=0;j<arms.length;j++){
      const p=arms[j],dx=u-p.x,dy=v-p.y,
        t=c01((dx*p.c+dy*p.s)/p.L),a=hyp(dx-p.c*t*p.L,dy-p.s*t*p.L);
      dist=sMin(dist,a-mix(p.r,p.tip,t),19);
      if(p.vessel)channel=mn(channel,a)
    }
  }
  ovAxis=channel+10*sstep(-17,-98,b)+12*sstep(0.48,0.89,vnoise(x/118,y/83,16938));
  const ripple=28*(vnoise(x/78,y/74,16939)-0.5)+10*(vnoise(x/24,y/31,16940)-0.5);
  ovBase=sMin(b,dist+ripple*sstep(83,16,dist),78);
  // Vary the number of layers along each papilla. Small scalloped
  // projections rise above the stratified lining only on the luminal side.
  const crowded=sstep(0.2,0.76,vnoise(x/137,y/102,16925));
  ovHeight=16.7+14.3*crowded+3.6*(vnoise(x/41,y/38,16926)-0.5)+
    (10.9+14.5*crowded)*sstep(0.47,0.94,vnoise(x/20,y/22,16927));
  return mn(ovBase,ovHeight-ovBase)
}
// Fit the nuclei at their centers so the color, contour and stain of a
// marginal cell stay the same as the section is panned or magnified.
function ovSbtCells(x,y,px,o,sh,tuft=0,aX=0,aY=0){
  const w=det(px,1.5,4.75),ih=stainMode==='p53';
  let h=0;
  if(w){
    voro2(x,y,9.53,0.66,16928);
    const F=o.ovNuclei;
    for(let a=0;a<2;a++){
      if(a&&vF2>4.99+px)break;
      const i=a?wI:vI,j=a?wJ:vJ,dx=a?wDx:vDx,dy=a?wDy:vDy,k=((i+23*j)&255)*3;
      if(!tuft&&(F[k]!==i||F[k+1]!==j)){
        const seed=hi(i,j,16928),u=(i+0.5+0.66*((seed&65535)/65536-0.5))*9.53,
          v=(j+0.5+0.66*((seed>>>16)/65536-0.5))*9.53,
          depth=ovSbtBand(u,v,o,ovCystWall(u,v,sh));
        F[k]=i;F[k+1]=j;
        F[k+2]=mn(0.94*depth,mn(3.76+1.03*h2(i,j,16929),1.16*cellInr(i,j,9.53,0.66,16928)))
      }
      const r=tuft?mn(3.78,tuft-hyp(aX-dx,(aY-dy)*1.2)):F[k+2];
      if(r<2.53)continue;
      const t=h2(i,j,16930),z=h2(i,j,16931),p=PI*h2(i,j,16932),
        n=nucl(dx+0.19*(t-0.5)*dy,dy,r,r*(0.69+0.27*z),cos(p),sin(p),px,2.16+0.37*t,0.32+0.37*z);
      h=mx(h,n);
      if(ih&&n&&h2(i,j,16933)<0.22)oMarker=mx(oMarker,nM*(0.371+0.558*t))
    }
  }
  oH=0.087+mix(0.403,h*(1-0.109*sstep(0.65,1.75,px)),w);
  oE=0.32-0.066*mn(1,h);
  if(secFibre)oE+=0.15*secFibre*speck(x/3.25,y/3.17);
  if(ih)oMarker=mix(0.048,oMarker,w)
}
function ovPapillae(x,y,px,o,sh,b){
  const edge=ovSbtBand(x,y,o,b);
  if(ovBase<0)return ovCystStroma(x,y,px,o,-ovBase,sstep(-130,130,b),ovAxis);
  if(edge>0){
    gLab=o.prefix+(ovBase>23?'epithelial tuft':'stratified epithelium');
    return ovSbtCells(x,y,px,o,sh)
  }
  if(edge> -147){
    // Detached epithelial clusters shed into the fluid.
    voro(x,y,79,0.83,16934);
    if(vF<24&&h2(vI,vJ,16935)<0.44){
      const r=9.5+12*h2(vI,vJ,16936),u=x-vDx,v=y-vDy,
        a=hyp(vDx,vDy*1.2)+4.63*(vnoise(x/9,y/7,16941)-0.5);
      if(a<r&&ovSbtBand(u,v,o,ovCystWall(u,v,sh))< -r-10&&ovBase>0&&ovBase<98){
        gLab=o.prefix+'detached tuft';
        return ovSbtCells(x,y,px,o,sh,r,vDx,vDy)
      }
    }
  }
  ovCystFluid(x,y,px,false,0,o.prefix)
}
