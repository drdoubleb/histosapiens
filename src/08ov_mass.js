// Only the index box is shared. Build the actual outer boundary, as
// well as the internal contours, on the first visit to this diagnosis.
function addOvarianTumors(ov){
  const host={sh:ov,cx:-40,cy:846,sg:-1},box=mkShape([-77,811,-36,811,-36,858,-77,858],2,1);
  for(const [path,prefix] of [
    ['ov-serous','Serous cystadenoma'],['ov-mucinous','Mucinous cystadenoma'],
    ['sbot','Serous borderline tumor'],['ov-endometrioid','Ovarian endometrioid carcinoma'],
    ['ov-clear','Ovarian clear cell carcinoma'],['dermoid','Mature cystic teratoma'],
    ['dysgerminoma','Dysgerminoma'],['agct','Adult granulosa cell tumor']
  ])NEW(add('Right ovary',box,0,ovMass,{path,ov,host,sex:0,prefix:prefix+' · ',tcl:ovPrepare}))
}
function ovOutline(path){
  switch(path){
    // Rounded dermoid, with a crescent of cortex on its medial face.
    case 'dermoid':return SP([[-64.3,831.2],[-61.37,827.65],[-56.3,825.79],
      [-51.42,826.46],[-48.21,828.9],[-46.85,833.3],[-46.76,838.66],
      [-47.23,844.18],[-49.46,848.07],[-53.64,850.12],[-59.3,850.09],
      [-63.8,847.02],[-66.18,841.96],[-66.12,836.12]],1.2,false,0.13);
    // A low, oblique, partly hemorrhagic mass in the body of the ovary.
    case 'agct':return SP([[-54.8,842.97],[-53.87,840.65],[-50.62,839.31],
      [-46.88,839.87],[-43.5,841.22],[-40.61,842.91],[-39.49,845.42],
      [-40.67,848.06],[-43.59,848.94],[-47.17,848.2],[-50.35,847.89],
      [-53.41,846.27]],1.2,false,0.1);
    // Broad lobules separated by shallow notches. A small portion of
    // the solid tumor reaches the cortex beyond the corpus luteum.
    case 'dysgerminoma':return SP([[-67.1,837.68],[-66.41,832.82],[-63.52,830.42],
      [-62.94,827.06],[-59.34,823.45],[-53.83,823.01],[-50.45,826.41],
      [-50.23,829.07],[-47.34,831.98],[-47.58,836.69],[-45.39,839.48],
      [-42.05,840.98],[-39.66,843.41],[-39.66,846.86],[-42.38,848.73],
      [-45.88,849.07],[-48.79,848.19],[-51.18,850.42],[-54.35,853.84],
      [-60.27,852.76],[-63.43,849.01],[-63.89,844.58],[-66.36,842.24]],1.2,false,0.15);
    case 'ov-endometrioid':return SP([[-61.1,835.62],[-60.45,830.46],
      [-56.69,826.74],[-53.98,826.12],[-50.6,827.81],[-49,831.61],
      [-49.24,835.94],[-47.35,839.6],[-43.13,841.44],[-40.28,843.2],
      [-39.79,845.82],[-41.78,848.47],[-44.63,849.07],[-48.12,848.17],
      [-51.19,849.91],[-55.54,850.65],[-60.73,848.89],[-62.45,844.32],
      [-61.43,840.3]],1.2,false,0.118);
    case 'ov-clear':return SP([[-66.73,841.36],[-66.51,837.37],[-65.14,833.63],
      [-60.83,830.44],[-55.21,830.32],[-50.37,833.43],[-47.58,837.54],
      [-46.7,841.26],[-47.16,845.65],[-50.19,849.63],[-55.11,851.47],
      [-61.04,850.98],[-65.43,847.15]],1.2,false,0.138);
    default:return ovCystShape(path)
  }
}
function ovPrepare(o){
  if(o.contour)return;
  retainFields(o,'contour');
  o.contour=ovOutline(o.path);
  if(o.path==='ov-endometrioid'||o.path==='ov-clear'){
    retainFields(o,'ovSites');o.ovSites=new Float64Array(1024*6);
    if(o.path==='ov-clear')ovClearCyst(o)
  }else if(o.path==='dermoid')ovDermoidPrepare(o);
  else if(o.path==='sbot'||o.path==='ov-serous'||o.path==='ov-mucinous')ovCystPrepare(o)
}
function ovMass(x,y,px,d,o){
  const X=x/1000,Y=y/1000,sh=o.contour;
  let dep=-1000*sdf(sh,X,Y);
  if(dep< -605)return false;
  if(dep<138&&X> -50){
    // Compress the adjacent stroma along the local normal. Taper the
    // displacement to zero both away from the mass and at the free
    // surface of the host ovary, where the overlying tube stays put.
    const depth=-1000*sdf(o.ov,X,Y);
    if(depth>0){
      sdfD(sh,X,Y,-dep/1000);
      const push=161*sstep(12,559,depth),dx=push*sgX,dy=push*sgY,
        w=sstep(-605,0,dep),u=x-dx*w,v=y-dy*w;
      if(dep> -138)dep=slctMargin(u,v,dep,o,dx,dy);
      if(dep<=0&&push){
        gOrg='Ovary';
        return ovary(u,v,px,sdf(o.ov,u/1000,v/1000),o.host)
      }
    }
  }
  if(dep<=0)return false;
  const free=dep-149-85*vnoise(x/936,y/740,16500);
  if(free<=0){
    gLab=o.prefix+'fibrous capsule';fibroP(x,y,px,0.62,sh,dep);return
  }
  switch(o.path){
    case 'dermoid':return ovDermoid(x,y,px,free,o);
    case 'dysgerminoma':return ovDysgerminoma(x,y,px,free,o);
    case 'agct':return ovGranulosa(x,y,px,free,o);
    case 'ov-endometrioid':
    case 'ov-clear':return ovGlands(x,y,px,free,o);
    default:return ovCysts(x,y,px,free,o)
  }
}

// Inhibin alpha labels cytoplasm in the normal gonad and in both
// sex cord-stromal examples. Vary intensity over nests and within cells.
function sexCordDAB(x,y,px,strength,n){
  const coarse=vnoise(x/38,y/49,16501),fine=det(px,0.54,3);
  return (1-0.89*n)*c01(strength*(0.68+0.59*coarse+(fine?0.29*fine*speck(x/1.61,y/1.68):0)))
}
