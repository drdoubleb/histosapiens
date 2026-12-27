// Invasive squamous carcinomas of the oral tongue and glottis. Coordinates
// in µm along the native mucosa and inwards from its surface. The tongue
// has thick interlocking trabeculae and deep islands between muscle bundles.
// A much smaller, less keratinized lesion on the vocal fold stops short
// of the ligament.
function sccRete(oral,t){
  return (330+60*sin(TAU*t/260+3*vnoise(t/700,1,391)))*(oral?0.55:0.42)
}
// Rasterize the nests once. The grid also serves the cell-centre tests.
function sccNestGrid(paths,x0,x1,y1,step,y0=0,band=169){
  const sh=mkShape([x0,y0,x1,y0,x1,y1,x0,y1],band,step);
  sh.d.fill(sh.band);
  for(const path of paths)for(let i=0;i<mx(1,path.length-3);i+=3){
    const [a,b,r,c=a,e=b,f=r]=path.slice(i),dx=c-a,dy=e-b,L=hyp(dx,dy),
      w=mx(r,f)+sh.band,h=sh.h,left=mx(0,floor((mn(a,c)-w-sh.x0)/h)),right=mn(sh.nx,(mx(a,c)+w-sh.x0)/h),
      top=mx(0,floor((mn(b,e)-w-sh.y0)/h)),bottom=mn(sh.ny,(mx(b,e)+w-sh.y0)/h);
    for(let j=top;j<bottom;j++)for(let k=left;k<right;k++){
      const u=sh.x0+k*h-a,v=sh.y0+j*h-b,p=j*sh.nx+k,
        d=L>abs(r-f)?ucap((u*dy-v*dx)/L,(u*dx+v*dy)/L,r,f,L):r<f?f-hyp(u-dx,v-dy):r-hyp(u,v);
      sh.d[p]=sMin(sh.d[p],-d,24)
    }
  }
  return sh
}
// Early and advanced glottic cases use exactly the same surface.
const vocalSurface={path:'larynxscc'};
function mucosalField(o,oral){
  const host=oral?o:vocalSurface;
  if(!host.nests){
    host.nests=mucosalNests(oral);
    retainFields(host,'nests')
  }
  return host.nests
}
// Each triplet gives the centre and radius of a lobule. Consecutive
// lobules in a row join through a tapering cord.
function mucosalNests(oral){
  const paths=oral?[
    [-2230,175,92,-2130,366,83,-2172,507,51],
    [-1770,135,174,-1750,362,109,-1595,530,136,-1540,731,76],
    [-1630,496,86,-1836,633,55,-1844,735,36],
    [-1370,142,117,-1300,363,73,-1165,439,99],
    [-1165,439,74,-1203,620,59,-1132,796,130,-946,850,85],
    [-901,163,139,-811,328,79,-892,491,113,-821,620,60],
    [-480,121,180,-475,375,132,-627,572,77,-499,734,118,-463,973,66],
    [-450,380,81,-232,460,61,-143,654,82],
    [-71,128,121,66,300,89,54,480,70],
    [401,143,113,452,399,145,274,565,59,307,747,121,144,877,76],
    [792,128,97,715,369,73,836,555,97,773,759,55],
    [1158,146,169,1275,380,99,1211,536,49],
    [-2040,594,43,-2051,757,66],[-1905,896,61,-1683,824,96,-1560,932,50],
    [-1418,599,45],[-1382,742,53,-1310,917,86],
    [-1090,1072,76,-960,1243,136,-813,1135,77,-759,927,97],
    [-578,1075,65,-465,1300,117,-224,1361,74],
    [-279,781,62,-191,932,110,-13,1081,68],
    [5,591,46,132,649,56],[316,1050,87,499,832,58,536,621,45],
    [616,1027,51,875,902,77,1009,678,66,1139,716,72],
    [-1530,1159,50,-1290,1116,68],[-1426,1330,50,-1528,1535,36],[-1631,1644,26,-1768,1626,36],[-1340,1532,19],
    [-867,1461,42,-840,1597,74,-709,1629,35],
    [-647,1399,39,-595,1486,29],[-575,1688,46,-432,1577,56],
    [-200,1120,42,-128,1219,36],[116,1283,74,368,1272,41,468,1175,45],
    [61,1448,25,-119,1575,53],[-358,1814,33,-188,1713,24],[-201,1990,20],[-295,2060,31,-413,2076,23],[-665,1961,19],
    [-1064,1532,29],[-33,753,24],[-340,611,42],[-1826,1244,53,-1697,1205,22],[-1364,423,35],[-1992,416,29],[-1032,582,38,-980,680,22],[-1631,1020,31],[790,1123,38],[1227,611,30]
  ]:[
    [-1052,135,53,-1093,262,47],
    [-705,128,63,-646,256,71,-680,379,44],
    [-380,168,94,-348,330,44,-426,444,65,-407,522,19],
    [-326,336,28,-222,373,17],
    [-8,119,91,23,255,68,-79,339,37,-57,448,54],
    [63,220,32,164,327,54,193,412,31],
    [338,122,52,354,285,68,449,373,31],
    [647,149,86,732,301,57,700,406,32],
    [-914,343,36,-794,430,22],[-569,356,21,-627,496,51],
    [-265,457,20,-214,536,38,-300,661,23],[-503,584,21],
    [-474,663,37,-378,732,18],[-183,424,16],
    [-87,568,31,28,526,46,68,396,23],[-48,687,26],[89,659,20],
    [288,384,18,341,511,42,499,488,33],[582,432,15,527,400,22],
    [235,587,21],[361,622,16],[837,383,23,923,317,36]
  ];
  const sh=oral?sccNestGrid(paths,-2800,2040,2310,6):sccNestGrid(paths,-1500,1500,940,4);
  // Precompute the surface and its base on the same grid as the nests.
  // Use the native rete pattern on both shoulders. The cap of surface
  // keratin tapers down to 12 µm on the tongue, to zero on the fold.
  const outer=new Float32Array(sh.nx),cap=new Float32Array(sh.nx),base=new Float32Array(sh.nx);
  for(let k=0;k<sh.nx;k++){
    const u=sh.x0+k*sh.h,t=oral?tgCV+22280-u:92880+u,
      weight=oral?sstep(-2710,-2200,u)*sstep(1950,1420,u):sstep(1400,1010,abs(u)),
      j=sccRete(oral,t);
    base[k]=(oral?j:mn(150,j))+weight*(oral?75:57)*(0.2+1.4*vnoise(u/152,1,9500));
    outer[k]=weight*((oral?178*bump(u,-1470,930)+113*bump(u,838,848):113*bump(u,72,1178))+
      93*vnoise(u/196,1,9505)+36*vnoise(u/59,1,9506));
    cap[k]=outer[k]-mix(oral?12:0,(oral?27:12)+49*vnoise(u/143,1,9507)+19*vnoise(u/49,1,9508),weight)
  }
  const read=(a,u)=>{
    const r=(u-sh.x0)/sh.h,i=floor(r);
    return mix(a[i],a[i+1],r-i)
  };
  const edge=(u,v)=>{
    const under=v+read(cap,u);
    if(v<0)return under;
    const x=u+52*(vnoise(u/71,v/102,9501)-0.5)+14*(vnoise(u/25,v/31,9502)-0.5),
      y=v+48*(vnoise(u/105,v/96,9503)-0.5)+13*(vnoise(u/28,v/26,9504)-0.5);
    const d=mn(under,sMax(read(base,u)-v,-sdf(sh,x,y),oral?93:45));
    return v>225&&abs(d)<12?mix(d,sccFront(u,v,d),sstep(225,265,v)):d
  };
  // Compress only the most superficial cells. Test their nuclei against
  // the same displaced boundary in the cell coordinates used below.
  const compression=u=>sstep(175,330,oral?mn(u+2800,2040-u):1500-abs(u))*
    sstep(8,34,read(outer,u)-read(cap,u));
  // Cells divide below the flattened surface and away from the shoulders, where
  // they still mature.
  const calm=(u,v)=>v+read(cap,u)>24&&
    sstep(164,0,sccShoulder(oral,u,v))*(0.22+0.67*sstep(oral?165:111,30,v))<0.4;
  return {edge,sh,compression,calm,flat:(u,v)=>v+read(cap,u)+27*compression(u),
    depth:(u,v)=>v+read(outer,u),end:(u,v)=>mn(edge(u,v),sccShoulder(oral,u,v))}
}

// The tongue fibres bend around the invading cords. A broad gradient
// of the nest field moves the whole fascicle. Follow each displaced
// fibre's actual endomysium as in muscle() to widen the intervening
// spaces, allowing tongues of inflamed collagen between surviving fibres.
function sccMuscle(x,y,u,v,px,d,nests,probe=false){
  const sh=nests.sh;
  const strain=sstep(148,16,d)*sstep(680,1010,v),
    bend=strain*0.41,X=x-bend*(sdf(sh,u+44,v)-sdf(sh,u-44,v)),
    Y=y-bend*(sdf(sh,u,v+44)-sdf(sh,u,v-44)),w=vnoise(X/1300,Y/1300,471),
    a=w<0.36?Y:X,b=w<0.36?-X:Y,
    across=b+44*(vnoise(a/700,b/260,23)-0.5),i=floor(across/54),p=across-i*54,
    gap=mn(abs(p-(h2(i,0,24)-0.5)*19.44),abs(54-p+(h2(i+1,0,24)-0.5)*19.44)),
    width=strain*(8+16*vnoise(a/67,b/57,9515)),
    cleft=w<0.68?sstep(width+8,width-4,gap)*sstep(0,0.70,strain):0,
    tip=9+36*vnoise(a/125,b/37,9516)+(px<390?8*speck(a/37,b/19):0),
    keep=sstep(tip,tip+37,d)*(1-cleft)*sstep(660,950,v),
    muscle=mix(keep,1,sstep(80,148,d));
  if(probe)return muscle;
  if(!muscle)return;
  const l=gLab,h=oH,e=oE;
  oH=oE=0;
  tongueM(X,Y,mx(px,0.91*strain));
  // Keep the lumen of an entrapped fat cell clear. For the inflammatory
  // infiltrate, taper the density by whole nuclei rather than pixels.
  const fat=gLab==='Adipose tissue'?sstep(9,32,d):0,keepTissue=mx(muscle,fat);
  let fixed=muscle;
  if(px<6&&h>0.17&&d>11&&d<134&&fat<1){
    voro(u,v,9.56,0.75,9419);
    const a=u-vDx,b=v-vDy;
    fixed=sccMuscle(x-vDx,y-vDy,a,b,px,-nests.edge(a,b),nests,true)
  }
  oH=mix(oH,h,sstep(0.99,0.26,mx(fat,fixed)));
  oE=mix(e,oE,keepTissue);
  if(keepTissue<0.5||h>0.9&&mx(fat,fixed)<0.8)gLab=l
}

// Pick whole cells on the normal side of each shoulder. On the fold,
// measure the last row in the flattened lattice used by squamous().
function sccShoulder(oral,u,v){
  const offset=oral?33+0.21*v+19*sin(v/28+1.5):106-0.53*v+20*sin(v/19+0.7);
  return (oral?mn(u+2800,2040-u):1500-abs(u))-offset-24*(vnoise(u/54,v/29,9509)-0.5)
}
function sccNormalCell(oral,u,v,t,x,y){
  const j=sccRete(oral,t);
  if(v>=j)return sccShoulder(oral,u,v)<0;
  if(oral){
    if(j-v<9)voro(x,y,6.3,0.92,657);
    else voro(x,y,12.5,0.85,655);
    return sccShoulder(true,u-vDx,v-vDy)<0
  }
  if(j-v<9){
    const k=floor(t/6.2);
    return sccShoulder(false,(k+0.5)*6.2-92880,j-4.5)<17*h2(k,1,9517)
  }
  const q=1-v/j;
  voro(t,v+2.2*j*(1-q*q*q)/3,12.5,0.85,392);
  return sccShoulder(false,u-vDx,v-vDy/(1+2.2*q*q))<0
}

function mucosalSCC(x,y,px,d,o){
  const oral=gPl===1,wall=o.wall,t=sAlong(wall,x,y),v=sdf(wall.sh,x/1000,y/1000)*1000,
    u=oral?tgCV+22280-t:t-92880,h=mx(-v,0),a=oral?u-0.25*h-0.0003*h*h:u,
    side=oral?mn(a+2800,2040-a):1500-abs(a);
  // Leave the leaning filiform papillae on each side intact, down to
  // the trough between them. The glottic lesion ends on flat epithelium.
  if(side<=0||v<(oral?-940:-460))return false;
  const atEnd=v>=0&&side<158&&v<250;
  if(atEnd&&sccNormalCell(oral,u,v,t,x,y))return false;
  const nests=mucosalField(o,oral),top=v< -340?v:nests.depth(u,v);
  const flake=abs(top)<8?nests.compression(u)*(6*squamousNoise(u/18,7)+1.9*squamousNoise(u/5,3)):0;
  if(top+flake<0){gOrg=oral?'Oral cavity':'Larynx · rima glottidis';gLab='Lumen';return}
  const edge=nests.edge,margin=edge(u,v);
  if(margin<0){
    if(top<112){
      // Compact keratin next to the cells. Short clefts separate the
      // looser flakes above. Vary their depth along the mucosal surface.
      const peel=sstep(2,42,-margin)*(oral?0.72:0.53);
      keratinSheets(u,0.54*v,top+0.07*v,px,peel);
      const rim=sstep(-15,0,margin);
      oE=mix(oE,0.96,rim);oH=mix(oH,0.09,rim);
      gLab='Squamous cell carcinoma · surface keratin';return
    }
    const spread=148*sstep(32,385,side);
    if(-margin>=spread)return false;
    sccStroma(u,v,px,-margin,edge);
    if(oral&&v>=700)sccMuscle(x,y,u,v,px,-margin,nests);
    else if(-margin>spread*0.48){
      // The stromal reaction subsides in the loose superficial lamina propria.
      const w=sstep(spread,spread*0.48,-margin),l=gLab,b=oH,c=oE;
      oH=oE=0;wall.fn(x,y,px,v/1000,wall);
      oH=mix(oH,b,w);oE=mix(oE,c,w);if(w>0.5)gLab=l
    }
    return
  }
  // At a shoulder, also test dysplastic nuclei against the lateral edge.
  const dysplasia=sstep(oral?353:267,oral?218:150,v),
    transition=side<310?sstep(164,0,sccShoulder(oral,u,v)):0,
    upper=transition?sstep(oral?165:111,30,v):0,
    mature=transition*(0.22+0.67*upper);
  const rim=margin<55&&v<56?nests.compression(u)*(1-margin/55)**2:0;
  sccCells(u,v-27*rim,px,atEnd?0:margin,atEnd?nests.end:rim?nests.flat:edge,o.pearls,
    dysplasia>0.5?'High-grade squamous dysplasia':'Squamous cell carcinoma · invasive nest',dysplasia,mx(mature,0.36*rim),nests.calm);
  if(rim){
    const pink=rim*sstep(17,0,margin+3*squamousNoise(u/17,v/8));
    oH=mix(oH,0.09,pink);oE=mix(oE+0.26*rim,0.96,pink)
  }
  if(!oral&&transition){
    oE-=0.29*transition*upper;
    oH*=1-0.13*transition*upper
  }
}

function addMucosalSCC(wall,oral){
  const field=oral?[-63,159.4,-57,159.4,-57,163.7,-63,163.7]:[0.6,237.3,3.4,237.3,3.4,241.3,0.6,241.3];
  const lesion=NEW({name:oral?'Tongue':'Vocal fold',sh:mkShape(field,1,0.25),ext:0,fn:mucosalSCC,
    wall,path:oral?'tonguescc':'larynxscc',pearls:oral?
    [[-1568,543,42],[-1132,796,64],[-892,491,29],[452,399,47],[-960,1243,57],
      [-207,907,32],[281,716,31],[310,780,23],[-1683,824,45],[875,902,39]]:[[-426,444,26]]});
  ORG.splice(ORG.indexOf(wall),0,lesion)
}
