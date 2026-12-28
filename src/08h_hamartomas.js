// PTEN hamartoma tumour syndrome. Each of these findings also has its own slide.

// Four thyroid nodules. Predominantly large colloid follicles in two,
// more cellular and microfollicular in the other two. Each has a thin,
// uneven collar of compressed stroma. Positions and lengths in µm.
const nodularSites=[[-22900,267400,7400,8190,518],[-19200,279500,3100,3560,116],
                    [23300,281100,4820,5670,406],[22200,258000,3850,4540,129]];
// At the close pair, keep distance continuous across the interval
// between the two nodules, for fitting normal follicles in the gap.
function noduleGap(x,y){
  const i=x<0?0:2,a=nodularSites[i],b=nodularSites[i+1];
  return mn(hyp(x-a[0],(y-a[1])*a[2]/a[3])-a[2],hyp(x-b[0],(y-b[1])*b[2]/b[3])-b[2])+150*(vnoise(x/1000,y/1000,1650)-0.5)
}
function thyroidNodules(x,y,px,gap){
  const pitch=nodularSites[(x<0?0:2)+(y>(x<0?275660:272000)?1:0)][4],small=pitch<200,
    d=-gap-32-55*vnoise(x/780,y/780,1651),w=detL(px,pitch/12,pitch*0.65);
  if(d<=0){gLab='Thyroid nodule · compressed stroma';fibro(x,y,px,0.74,1652);return}
  gLab=small?'Thyroid nodule · small follicles':'Thyroid nodule · distended follicles';
  const em=small?0.391:0.543,hm=small?0.104:0.044;
  if(w===0){oE+=em;oH+=hm;return}
  unitBorder(x,y,pitch,0.81,1653,pitch*0.245,1);
  let rad=cellInr(vI,vJ,pitch,0.81,1653),b=vBS;
  if(d<pitch*1.8){
    const u=x-vDx,v=y-vDy;
    rad=mn(rad,-noduleGap(u,v)-32-55*vnoise(u/780,v/780,1651));
    b=sMin(b,d,0.24*pitch)}
  const z=h2(vI,vJ,1654),t=h2(vI,vJ,1655),extra=mx(0,vF-rad),
    a=rad>15?b-0.46*extra*extra/rad-3:-1,ep=small?9+z*4:4.4+z*2.6;
  let E,H;
  if(a<0){
    gLab='Thyroid nodule · interfollicular stroma';
    fibro(x,y,px,0.44,1656);
    E=oE;cellsN(x,y,px,16,0.5,2.1,1.8,0.2,1657);H=oH
  }else if(a<ep){
    gLab=small?'Thyroid nodule · cuboidal lining':'Thyroid nodule · flattened lining';
    const n=mx(6,Math.round(TAU*(rad*1.1-3-ep/2)/(small?7.6:10.4)));
    E=small?0.49:0.52;
    H=0.12+mix(0.42,ringN(atan2(vDy,vDx),vF,a,ep/2,n,small?3.12:1.56,small?2.59:3.25,px,1.85,0.41,vI*31+vJ),det(px,1.6,5))
  }else{
    gLab='Thyroid nodule · colloid';
    const cleft=aa(a-ep-(1+5*t),px);
    H=0.04*cleft;E=(small?0.29+0.38*z:0.47+0.5*z)*cleft;
    if(!small&&px<6&&z>0.59){ // fissures in dense colloid
      const u=x*cos(5*t)-y*sin(5*t),v=x*sin(5*t)+y*cos(5*t),r=u/24+1.4*vnoise(u/75,v/43,1658);
      E*=1-0.95*line(abs(r-Math.round(r))*24,1.04,px)*sstep(0.41,0.69,vnoise(r*4,v/65,1659))
    }
  }
  oE=mix(em,E,w);oH=mix(hm,H,w)
}

// Lhermitte–Duclos disease. Follow the actual pial outline through
// successive folds in one hemisphere. Widen the granular layer inwards
// at the expense of the medullary core, preserving the fissures.
let dfCov=0;   // how far the point just drawn lies in a cell of the lesion
function dysplasticSpread(x,y){return sstep(0,3800,x-31300+0.11*(y-125000)+1630*(vnoise(x/4100,y/3400,1660)-0.5))}
function dysplasticFolia(x,y,px,um,o){
  const spread=um>1020?0:dysplasticSpread(x,y),load=spread*sstep(1020,845,um);
  if(!load)return false;
  if(px<CELL_PX)cellEdge=true;
  if(load>=1){dysplasticCortex(x,y,px,um,o,1,1);return true}
  // Towards the medial border and the white matter only the ground
  // blends. Granule cells, Purkinje cells and glia give way one by one
  // to ganglion cells, which leave out any cell they would cover in part.
  natGround(px,1-load);
  cerebellarLayers(x,y,px,um,o);
  const left=natShare(px,1-load),e=oE,h=oH,k=oY,label=gLab,seen=cellSeen;
  oE=oH=oY=0;cellSeen=false;
  dysplasticCortex(x,y,px,um,o,spread,load);
  const w=mx(dfCov,1-left);
  if(seen&&dfCov<0.5)cellSeen=true;
  oE=mix(e,oE,w);oH=mix(h,oH,w);oY=mix(k,oY,w);if(w<0.5)gLab=label;
  return true
}
// spread: how far the lesion has replaced the folia here. load: the same
// less what is left out towards the white matter.
function dysplasticCortex(x,y,px,um,o,spread,load){
  const few=mix(1,load,det(px,1.4,5.5));
  if(um<322){
    // Abnormal fibres run through the molecular layer parallel to the pia.
    gLab='Dysplastic folium · molecular layer';
    const q=um+17*vnoise(x/80,y/85,1661)+8*vnoise(x/32,y/29,1662);
    oE+=0.325+det(px,0.85,5)*(0.063*sin(q*1.43)+0.042*sin(q*2.34));
    oH+=0.026;
    dfCov=cellsN(x,y,px,26,0.43*few,2.34,1.86,0.2,1663);return}
  const w=detL(px,3,24),edge=sstep(321,363,um),tE=mix(0.325,0.396,edge),tH=mix(0.04,0.113,edge);
  gLab='Dysplastic folium · expanded granular layer';
  // A fine neuropil crossed by glial nuclei and large, variably sized
  // ganglion cells with pale nuclei, distinct nucleoli and Nissl clumps.
  let E=tE,H=tH;
  dfCov=0;
  if(w>0){
    E=mix(0.325,0.394,edge);H=mix(0.04,0.042,edge);
    voro(x,y,36,0.64,1664);
    const z=h2(vI,vJ,1665),t=h2(vI,vJ,1666),a=6*t,r=mn(10+z*8,cellInr(vI,vJ,36,0.64,1664)-0.72),
      q=h2(vI,vJ,1667);
    let m=0;
    if(vF<r+2&&q<0.91){
      const depth=cblUm(x-vDx,y-vDy,o);
      if(depth>322+r&&depth<1015-r&&q<0.91*sstep(1020,845,depth)*(spread<1?dysplasticSpread(x-vDx,y-vDy):1)){
        const u=vDx*cos(a)+vDy*sin(a),v=vDy*cos(a)-vDx*sin(a),
          b=hyp(u,v*(1.22+0.15*u/r)),grain=secDetail?speck(x/1.9,y/1.9)*secDetail:0,
          dn=hyp(u-0.21*r,v+1.32),rn=mn(5.7+1.6*t,0.54*r),n=aa(rn-dn,px);
        m=aa(r-b+1.1*grain,px);
        if(m>0.5)gLab='Dysplastic ganglion cell';
        const N=0.12+0.26*sstep(0.75,1,dn/rn)+0.13*grain+2.15*aa(1.45-hyp(u-0.17*r,v+0.5),px);
        H=mix(H,mix(0.24+0.36*grain+0.08*z,N,n),m);E=mix(E,mix(0.68,0.22,n),m)
      }
    }
    dfCov=m;
    if(m<0.5){const old=oH,n=cellsN(x,y,px,19,0.49*few*edge,2.31,1.9,0.29,1668);H+=(oH-old)*(1-m);oH=old;dfCov=mx(m,n)}
    dfCov*=w;E=mix(tE,E,w);H=mix(tH,H,w)
  }
  oE=E;oH=H
}

// Two different lobular profiles on the nasal slope. Coordinates in µm
// along the epidermis and inwards, following the lean of the follicles.
// Construct each local distance and arc-length grid only when visited.
const trichOutlines=[
  [[-920,-125],[-937,42],[-853,90],[-795,223],[-862,357],[-816,505],
   [-687,579],[-718,684],[-667,751],[-572,729],[-551,648],[-602,568],
   [-538,503],[-538,386],[-458,301],[-395,359],[-422,516],[-381,633],
   [-461,767],[-411,905],[-276,968],[-143,858],[-159,708],[-217,587],
   [-172,468],[-96,503],[-114,689],[-12,811],[-80,970],[18,1107],
   [163,1103],[257,990],[222,875],[139,785],[230,678],[192,526],
   [254,393],[342,449],[288,641],[375,738],[380,805],[295,876],[325,969],
   [418,961],[493,837],[573,779],[551,677],[582,576],[493,382],[562,277],
   [636,347],[588,505],[647,632],[798,601],[843,459],[767,253],
   [819,128],[914,55],[916,-125],[42,-193]],
  [[-506,-97],[-518,54],[-431,115],[-457,292],[-353,371],[-308,496],
   [-223,537],[-117,499],[-82,592],[39,685],[158,619],[165,484],
   [301,422],[273,257],[338,213],[340,136],[405,47],[394,-97],[-70,-147]]
];
const trichShapes=[];
function trichTop(u,d,i,inside){
  const flank=sstep(39,162,inside);
  const q=i?u+148+0.27*d:u+81-0.14*d+24*sin(d/69);
  const k=11+flank*(24+44*vnoise(u/124,d/130,1677)+10*sin(u/23));
  const funnel=ucap(q,d,i?75:121,i?36:75,i?130:252);
  return sMax(k-d,funnel,55)
}
function trichStroma(a,b,gap,top){
  const pocket=mn(mn(229-hyp(a+51,1.08*(b-344)),gap-30),-top-28);
  if(pocket<0)return pocket;
  // A meandering network of thin cords with a few thicker junctions.
  const n=vnoise((a+26*sin(b/36))/75,(b+12*sin(a/43))/94,1678);
  return sMin(pocket,111*abs(n-0.51)-10.1,13)
}
function trichWhorl(a,b,r){
  const t=atan2(b*1.085,a);
  return hyp(a,b*1.085)-r-4*sin(3*t)-1.9*cos(5*t)
}
function trichRim(a,b){return 4.3+8.3*vnoise(a/92,b/75,1672)}
function trichilemmoma(x,y,px,s,d){
  const i=s>201600?1:0,u=s-(i?202750:199825)-0.23*d;
  if(u<(i?-556:-989)||u>(i?429:982)||d>(i?809:1190))return false;
  const sh=trichShapes[i]||(trichShapes[i]=mkShape(crSpline(trichOutlines[i],true,8),119,8,true));
  const a=u+31*(vnoise(u/96,d/93,1670)-0.5),b=d+25*(vnoise(u/83,d/79,1671)-0.5);
  const inside=-sdf(sh,a,b);
  if(inside<0){
    // Remove the entire old pilosebaceous units, including their bulbs.
    if(d<133||d>790&&inside< -72)return false;
    gLab='Reticular dermis';
    if(d>193&&inside> -104){
      voro(u,d,77,0.87,1679);
      if(vF<9&&h2(vI,vJ,1673)<0.45&&sdf(sh,a-vDx,b-vDy)>14){
        gLab='Capillary';
        if(vF>5.7){oE+=0.43;oH+=0.089+nucl(vDx-7.1,vDy,1.28,4,1,0,px,1.76,0.23)}
        else{oE+=0.075;oR+=1.28*rbcM(x,y,px,1672,0.58)}
        return true
      }
    }
    fibro(x,y,px,mix(0.72,0.49,sstep(-99,-23,inside)),1671);
    return true
  }

  // A keratin plug extends down a funnel in the dominant lesion.
  // The smaller one has a shallower, eccentric infolding.
  const top=trichTop(a,b,i,inside);
  if(top>0){
    gLab=d>83?'Trichilemmoma · keratin plug':'Trichilemmoma · surface keratin';
    const w=det(px,0.8,5);
    const layer=top+3*vnoise(u/12,d/15,1680)+4*sin(u/27+d/24);
    oE+=0.59+w*(0.06+0.12*sin(layer*1.5)+0.11*sin(layer*0.64)-0.31*line(abs(sin(layer*0.29)),0.12,px*0.16));
    oH+=0.027;return true
  }

  // The pink basement membrane varies in thickness. The long axes
  // of the basal nuclei follow its normal around the lobule tips.
  const gap=inside-trichRim(a,b);
  if(gap<0){
    gLab='Trichilemmoma · thick basement membrane';
    oE+=1.023+det(px,0.7,4)*(0.067+0.14*sin(1.55*inside));oH+=0.052;return true
  }
  if(gap<12){
    gLab='Trichilemmoma · peripheral palisade';
    const t=sarc(sh,a,b)/6.84,j=floor(t),z=h2(j,i,1673);
    const h=nucl(gap-5.9+1.1*(z-0.5),(t-j-0.5)*6.84,3.7+0.59*z,2.32,1,0,px,2.06,0.32);
    const w=det(px,1,5);
    oH+=0.166+mix(0.401,h,w)-0.14*w*(1-w);
    oE+=mix(0.38,0.446,w);oY+=0.037*(1-w);return true
  }

  // Desmoplastic variant in the smaller papule only. Short strands and
  // islands of bland epithelial cells remain in a hyalinised centre.
  let strand=1;
  if(i){
    const stroma=trichStroma(a,b,gap,top);
    if(stroma>0){
      gLab='Trichilemmoma · desmoplastic stroma';
      fibro(x,y,px,0.81,1674);
      oE+=0.21*sstep(8,1,stroma);
      oE=mix(0.91,oE,0.6);return true
    }
    strand=sstep(161,237,hyp(a+51,b-344));
  }else{
    // Small round foci of abrupt keratinisation within the larger lobules.
    if(trichKeratin(a+672,b-383,56,px)||trichKeratin(a-63,b-952,45,px))return true
  }
  const z=vnoise(u/126,d/115,1677);
  const clear=sstep(14,69,gap)*sstep(9,139,-top)*sstep(0.06,0.49,z)*mix(0.18,1,strand);
  gLab=strand<0.7?'Trichilemmoma · epithelial strands':clear>0.5?'Trichilemmoma · clear cells':'Trichilemmoma · squamoid cells';
  trichCells(a,b,px,clear,strand,sh,i);
  return true
}
function trichCells(x,y,px,clear,strand,sh,i){
  const w=det(px,1.15,6),e=mix(0.423,0.105,clear),h=mix(0.312,0.158,clear);
  oY+=0.014*(1-w);
  if(!w){oE+=e;oH+=h;return}
  // Clear cells retain a thin pink rim and a little granular cytoplasm
  // near the nucleus. Irregular cell borders surround small bland nuclei.
  const size=i?11.3:14.75;
  unitBorder(x,y,size,0.74,1674,2.4,1);
  const z=h2(vI,vJ,1675),angle=PI*h2(vI,vJ,1676),grain=speck(x*0.88,y*0.88);
  const r=mn((i?2.83:3.05)+0.84*z,cellInr(vI,vJ,size,0.74,1674)-0.43);
  const pale=c01(clear+0.29*(z-0.5)),rim=line(vBS,0.59,px);
  // Fit a whole nucleus between the basal row and the nearest
  // focus of sclerosis or keratin, even where a lobule bends sharply.
  let nucleus=0;
  if(r>1.38&&vF<r+px){
    const a=x-vDx,b=y-vDy,inside=-sdf(sh,a,b),gap=inside-trichRim(a,b);
    const top=trichTop(a,b,i,inside);
    if(gap>16.5&&top< -7&&(i?trichStroma(a,b,gap,top)< -3.9:
        trichWhorl(a+672,b-383,56)>37&&trichWhorl(a-63,b-952,45)>37))
      nucleus=nucl(vDx,vDy,r,r*0.85,cos(angle),sin(angle),px,1.91,0.43)
  }
  const ring=sstep(r+2.7,r,vF)*(1-sstep(0.2,0.75,nucleus));
  const E=mix(0.46,0.058,pale)+mix(-0.11,0.29,pale)*rim+0.048*grain+0.09*ring;
  const H=mix(0.185,0.034,pale)+(0.13+0.13*(1-strand))*line(vBS,0.24,px)+nucleus;
  oH+=mix(h+(i?0.023:0.011),H,w)-0.07*w*(1-w);oE+=mix(e,E,w)
}
function trichKeratin(u,d,r,px){
  if(abs(u)>r+41||abs(d)>r+41)return false;
  const rad=hyp(u,d*1.085),t=atan2(d*1.085,u),depth=trichWhorl(u,d,r);
  if(depth>32)return false;
  if(depth<0){
    gLab='Trichilemmoma · compact keratin';
    oE+=0.89+det(px,0.8,4)*(0.06+0.16*cos(depth*1.4)*sstep(8,20,rad));oH+=0.03;return true
  }
  // Progressively flattened squamous cells wind around compact keratin.
  gLab='Trichilemmoma · squamous whorl';
  const row=floor(depth/8),arc=mx(8,Math.round(TAU*(r+8*row+4)/12));
  const w=det(px,1,5),n=ringN(t+0.12*row,rad,depth,4+8*row,arc,1.54+row*0.39,3.72,px,1.84,0.44,row);
  oH+=0.106+mix(0.218,n,w);oE+=0.60-0.072*row+0.044*w;return true
}

// Two patterns of oral papillomatosis, both measured along the host
// mucosa. Locations in these local grids are micrometres along the
// surface and height above it. Make a site's grids only on visiting it.
// Use the arc length of the epithelial junction for the basal row.
let dorsalPapules=null,palatalPapule=null;
function papuleContour(P,core){
  const q=crSpline(P,false,core?10:16);
  q.push(P[P.length-1][0],-780,P[0][0],-780);
  return mkShape(q,core?84:140,core?11:17,core)
}
function dorsalPapuleShape(){
  // Confluent lobules on broad bases, one bifid and one with a deep
  // cleft at its side. The papillae under a common cap branch at
  // different heights. A few lie nearly parallel to the surface.
  const surface=papuleContour([[-2320,0],[-1960,0],[-1860,34],[-1800,155],[-1740,358],[-1640,432],
    [-1485,471],[-1320,394],[-1260,346],[-1215,420],[-1240,580],[-1298,827],[-1221,1021],
    [-1050,1148],[-868,1163],[-752,1126],[-674,1165],[-553,1282],[-366,1319],[-206,1245],
    [-119,1107],[-110,912],[-150,725],[-153,551],[-101,494],[-60,577],[43,710],
    [204,762],[398,714],[530,592],[561,401],[563,212],[624,130],[698,184],[749,418],
    [742,692],[659,963],[719,1202],[843,1287],[978,1261],[1075,1331],[1181,1492],
    [1373,1515],[1595,1431],[1687,1269],[1680,1134],[1775,996],[1770,837],
    [1685,668],[1738,588],[1844,613],[1977,718],[2140,691],[2267,567],[2300,366],
    [2400,151],[2524,38],[2660,0],[2970,0]],false);
  const core=papuleContour([[-2310,-189],[-2070,-168],[-1927,-201],[-1774,-154],[-1639,182],
    [-1554,246],[-1519,148],[-1490,72],[-1442,86],[-1375,155],[-1334,98],[-1314,-21],
    [-1190,-133],[-1106,-77],[-1113,159],[-1024,444],[-1054,737],[-994,922],[-915,968],
    [-882,849],[-907,625],[-826,571],[-790,681],[-719,761],[-696,939],[-628,950],
    [-558,735],[-489,726],[-509,962],[-462,1085],[-397,1114],[-372,977],[-299,916],
    [-303,809],[-415,552],[-453,346],[-368,173],[-391,-66],[-282,-130],[-182,-87],
    [-75,153],[36,209],[80,451],[196,558],[254,510],[223,353],[292,268],[409,174],
    [380,-17],[395,-170],[514,-247],[742,-204],[884,-126],[962,97],[941,381],
    [966,646],[896,966],[929,1066],[1015,1063],[1082,946],[1174,1039],[1210,1204],
    [1277,1275],[1360,1258],[1381,1167],[1299,944],[1325,876],[1453,936],[1505,873],
    [1391,681],[1312,564],[1304,342],[1384,107],[1452,-53],[1556,-137],[1680,-112],
    [1777,75],[1981,231],[2011,380],[2072,475],[2130,449],[2100,237],[2141,126],
    [2255,57],[2417,-218],[2598,-184],[2920,-159]],true);
  return {surface,core,loops:[[-921,945],[-424,1072],[170,500],[937,1015],[1300,1238],[2065,430]]}
}
function palatalPapuleShape(){
  // The palatal focus is low and sessile, with a dense central stalk
  // and long, uneven rete ridges beneath a thicker keratin layer.
  const surface=papuleContour([[-2530,0],[-2050,0],[-1720,93],[-1454,341],[-1320,422],
    [-1202,435],[-1102,569],[-863,787],[-610,885],[-360,851],[-189,893],
    [133,888],[426,727],[627,732],[790,604],[1017,557],[1199,491],
    [1451,264],[1700,145],[1958,5],[2510,0]],false);
  const core=papuleContour([[-2510,-305],[-1950,-257],[-1814,-282],[-1711,-195],[-1609,-237],
    [-1485,-97],[-1375,2],[-1296,-113],[-1186,-91],[-1147,82],[-984,294],[-848,434],
    [-828,216],[-782,113],[-710,127],[-681,393],[-558,578],[-498,496],[-530,322],
    [-462,254],[-405,308],[-329,525],[-234,567],[-203,447],[-121,347],[-32,511],
    [92,533],[147,431],[109,201],[175,92],[256,167],[316,447],[404,438],
    [505,257],[556,44],[620,18],[742,255],[859,232],[848,79],[943,63],
    [1140,185],[1230,117],[1219,-104],[1290,-154],[1402,-54],[1577,-128],
    [1710,-299],[1844,-236],[1990,-329],[2110,-265],[2361,-306]],true);
  return {surface,core,loops:[[-903,377],[-566,524],[-251,508],[350,385]]}
}
// Same epithelial maturation at both sites. On the palate more cells
// retain small dark nuclei in the thickened surface keratin.
function oralPapuleEpithelium(x,y,px,t,h,shape,d,b,ker,palate){
  const w=det(px,1.4,6),z=d-ker;
  if(z<0){
    gLab='Oral papilloma · keratin';
    const lam=det(px,0.65,3),q=z+1.3*sin(t/19)+0.94*sin(h/14);
    oE+=mix(0.748,0.805,w)+lam*(0.112*sin(q*1.37)+0.062*speck(x/2,y/2));
    oH+=mix(palate?0.089:0.066,0.051,w);
    if(w&&d>2&&z< -2){
      voro(t,h,12,0.84,1681);
      if(h2(vI,vJ,1682)<(palate?0.58:0.19)){
        const dx=sdf(shape.surface,t+5,h)-sdf(shape.surface,t-5,h),
          dy=sdf(shape.surface,t,h+5)-sdf(shape.surface,t,h-5),r=hyp(dx,dy)||1;
        const n=nucl(vDx,vDy,3.91,0.94,dy/r,-dx/r,px,1.67,0.2);
        oH+=w*n;if(n*w>0.56)gLab='Oral papilloma · parakeratosis'
      }
    }
    return}
  if(b<9.6){
    gLab='Oral papilloma · basal layer';
    const q=sarc(shape.core,t,h)/6.48,k=floor(q),a=h2(k,9,1683),
      v=b-4.44-0.85*a,u=(q-k-0.5)*6.48+1.1*(h2(k,8,1684)-0.5);
    oE+=mix(0.448,0.512,w);oH+=0.153+mix(0.435,nucl(u,v,2.21+0.22*a,3.24+0.37*a,1,0,px,1.96,0.33),w);
    return}
  gLab='Oral papilloma · squamous epithelium';
  const sup=sstep(72,0,z),deep=sstep(71,12,b),gran=sstep(16,4,z)*(palate?0.7:0.43);
  oH+=0.068+0.08*deep+0.174*gran;
  oE+=(palate?0.57:0.51)-0.104*sup+0.082*gran;
  if(!w){oH+=0.132+0.05*deep;return}
  voro3(x,y,12.7,0.77,1685);
  const gap=(vF2-vF)*0.5,a=h2(vI,vJ,1686);
  oE+=w*(0.107+0.052*(a-0.5)-0.236*line(gap,0.43,px));
  let n=0;
  if(vF<4.1+px/2){
    // Test the centre at the basal and surface boundaries.
    const tx=t+(palate?-1:1)*vDx,hy=h+(palate?-1:1)*vDy;
    if((b>20||sdf(shape.core,tx,hy)>13.2)&&(z>11||-sdf(shape.surface,tx,hy)>ker+3.6)){
      const r=mn(3.21+0.44*a,cellInr(vI,vJ,12.7,0.77,1685)-0.23);
      let ca=1,sa=0;
      if(sup>0){
        const dx=sdf(shape.surface,t+5,h)-sdf(shape.surface,t-5,h),
          dy=sdf(shape.surface,t,h+5)-sdf(shape.surface,t,h-5),m=hyp(dx,dy)||1;
        ca=dy/m;sa=-dx/m}
      n=nucl(vDx,vDy,r,(0.88-0.57*sup)*r,ca,sa,px,1.78+sup*0.37,0.5-0.27*sup)
    }
  }
  if(gran>0&&px<2.1)oH+=gran*det(px,0.4,2.1)*(1.17*sstep(0.27,0.7,speck(x*1.4,y*1.37))-0.104);
  oH+=mix(0.132+0.05*deep,n,w)
}
function oralPapuleCore(x,y,px,t,h,shape,b,palate){
  // A few capillary loops are cut in their long axis. Whole transverse
  // profiles, including their endothelium, fit within the papillae.
  if(px<9&&h>0){
    for(const tip of shape.loops){
      if(abs(t-tip[0])<28&&abs(h-tip[1])<162&&papillaryLoop(t-tip[0],tip[1]-h,px,tip[0])){
        gLab='Oral papilloma · capillary loop';return}}
    voro(t,h,77,0.82,1687);
    const R=5.7+8.7*h2(vI,vJ,1688);
    if(vF<R&&h-vDy>R&&h2(vI,vJ,1689)<0.51&&-sdf(shape.core,t-vDx,h-vDy)>R+3&&
        !shape.loops.some(p=>abs(t-vDx-p[0])<R+21&&abs(h-vDy-p[1]+88)<R+78)){
      const sd=hi(vI,vJ,1690);
      vesselRing(x,y,px,vDx,vDy,vF,R,2.48,sd);
      gLab='Oral papilloma · small vessel';return}
  }
  gLab=palate?'Oral papilloma · fibrous core':'Oral papilloma · fibrovascular core';
  const loose=sstep(-420,-63,h)*(palate?0.37:1)*(0.76+0.24*sstep(70,8,b));
  fibro(x,y,px,0.66-0.287*loose,1684);
  oE-=0.023*(1-det(px,2,9));
  if(loose>0&&b>3)cellsN(x,y,px,13,0.47*loose,2.38,1.93,0.23,1685)
}
function oralPapillomas(x,y,px,t,g,palate=false){
  const u=palate?t-16082:t-tgCV-22280,h=-g;
  // Carry the edges through gaps between the residual leaning
  // papillae (slots 46 through 56 in tgField). The palate is flat.
  const a=mx(h,0),edge=palate?u:u+0.25*a+0.0003*a*a;
  if(g>500||h>1680||(palate?abs(edge)>2190:edge< -2040||edge>2800))return false;
  const shape=palate?(palatalPapule||(palatalPapule=palatalPapuleShape())):
                     (dorsalPapules||(dorsalPapules=dorsalPapuleShape()));
  const fade=palate?sstep(2170,1590,abs(u)):sstep(-2030,-1760,u)*sstep(2780,2360,u),
    s=u+fade*(95*(vnoise(u/430,h/380,1691)-0.5)+21*(vnoise(u/131,h/116,1692)-0.5)),
    v=h+fade*(65*(vnoise(u/330,h/254,1693)-0.5)+16*(vnoise(u/112,h/110,1694)-0.5)),
    d=-sdf(shape.surface,s,v);
  if(d<0){gOrg='Oral cavity';gLab='Lumen';return true}
  const J=(330+60*sin(TAU*t/260+3*vnoise(t/700,1,391)))*(palate?0.85:0.55)+(palate?18:0),
    b=mix(g-J,-sdf(shape.core,s,v),fade),
    ker=mix(palate?18:12,(palate?39:13)+(palate?25:16)*vnoise(s/181,v/126,1695),fade);
  if(b<0)oralPapuleEpithelium(x,y,px,s,v,shape,d,-b,ker,palate);
  else oralPapuleCore(x,y,px,s,v,shape,b,palate);
  // Match the native mucosa where the epithelial junction rejoins
  // it, and carry the normal collagen pattern through the deep base.
  const w=sstep(500,325,g)*(palate?sstep(2190,1940,abs(u)):sstep(-2040,-1900,u)*sstep(2800,2630,u));
  if(w<1&&g>=0){
    const e=oE,l=oH,r=oR,lab=gLab;
    oE=oH=oR=0;
    if(palate)palateMucosa(x,y,px,t,g,x/1000);
    else mucTongue(t,g,px,x,y,700);
    oE=mix(oE,e,w);oH=mix(oH,l,w);oR=mix(oR,r,w);oY*=1-w;
    if(w>=0.5)gLab=lab
  }
  return true
}

// Juvenile-type hamartomatous polyps. Columnar epithelium follows the
// lobulated outline down the stalk and joins the ordinary crypts at a
// gap between slots. The muscularis mucosae stays in the bowel wall.
function polypHead(u,v,r){
  const a=atan2(u,v);
  return r*(0.95+0.054*cos(6*a+1.2)+0.047*sin(4*a+0.3)+0.025*cos(11*a))+68*(vnoise(u/560,v/740,1690)-0.5)-hyp(u,v)
}
function hamartomatousPolyp(x,y,px,g,t){
  const small=y>759500,u=(small?763180:755840)-y,v=(small?-114880:-117390)-x,
    z=t-(small?203424:210756),neck=small?468:624,L=small?1610:2660,r=small?1170:1835,
    a=u-0.09*v-83*sin(v/370),b=v-L;
  if(abs(u)>r+820||v>L+r+310||g>478)return false;
  const head=polypHead(u-290,b,r);
  // Towards the base the stalk is measured along the folded surface.
  const s=mix(z,a,sstep(10,935,-g)),stalk=neck-abs(s);
  if(g>0&&abs(z)>neck+156)return false;
  const d=sMax(head,mn(stalk,L-v),340);
  if(d< -156&&head<0)return false;
  const wall=sMax(d,g,156);
  if(wall<0)return false;
  const nearHead=head>stalk||v>L;
  const wo=detL(px,44,245);
  gLab='Hamartomatous polyp · expanded lamina propria';
  if(!wo){oE+=0.211;oH+=0.133;return true}
  if(wall<21){
    const q=nearHead?r*atan2(u-290,b):d>g?v:abs(s);
    gLab='Hamartomatous polyp · surface';
    colEpi(q,wall,21,px,6.6,0.32,1691,0.5,0,0.025)
  }else if(!polypCrypt(x,y,px,u-290,b,r)){
    // Capillaries and small vessels follow the stalk into the head.
    const len=(L-r+110)/2;
    if(abs(v-len+132)<len&&gutVenule(v-len+132,a-39*sin(v/167),len,54,px,1692,false)){
      gLab='Hamartomatous polyp · vessel'
    }else{
      // Beside the last ordinary crypt the density and tone of the native lamina propria return. A native cell that reaches across the border is left
      // to the bowel, and none of these reaches out.
      const q=vnoise(x/175,y/175,1695),e=g>0?neck+156-abs(z):1e9,k=sstep(0,140,e);
      if(px<CELL_PX){
        if(e<15){voro(t,g,10.6,0.59,132);if(vF<7.4&&abs(z-vDx)>neck+148.6)return false}
        cellEdge=true
      }
      fibro(x,y,px,mix(0.33,0.16,q),1696);
      if(k<1){oE=mix(0.3,oE,0.3+0.7*k)}
      cellsN(x,y,px,9.24,mix(0.56,0.32+0.63*q,k),2.44,2.08,0.25,1697)
    }
  }
  oE=mix(0.211,oE,wo);oH=mix(0.133,oH,wo);oR*=wo;
  return true
}
function polypCrypt(x,y,px,u,b,r){
  // Fit each dilated gland to its neighbours and the outer surface
  // by its centre, including enough room for an intact goblet cell row.
  voro(x,y,292,0.62,1698);
  const rad=mn(cellInr(vI,vJ,292,0.62,1698)-9,(polypHead(u-vDx,b-vDy,r)-36)*0.72);
  if(rad<49||vF>rad)return false;
  const q=h2(vI,vJ,1699),a=atan2(vDy,vDx),soft=detL(px,6,44),
    lumen=mn(24+q*145,(rad-22)*0.83),d=vF-lumen*(1+0.135*sin(2*a+11*q)+0.051*cos(3*a+5*q));
  if(d>21)return false;
  if(d<0){
    gLab='Hamartomatous polyp · retained mucus';
    const z=vnoise(x/62,y/48,1700);
    oE+=0.049+0.095*z;oH+=0.035+0.081*z;
    if(z>0.66)cellsN(x,y,px,11,0.38,2.11,2.3,0.16,1701)
  }else{
    gLab='Hamartomatous polyp · cystic gland';
    const arc=6.6*Math.round(TAU*(lumen+16)/6.6)*(0.5+a/TAU);
    colEpi(arc,d,21,px,6.6,0.48,vI*31+vJ,0.49,0,0.015);
    oE=mix(0.425,oE,soft);oH=mix(0.236,oH,soft)
  }
  return true
}
