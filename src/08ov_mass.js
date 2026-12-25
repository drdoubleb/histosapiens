// Localized ovarian tumors expand the lateral pole. The same cut through
// residual ovarian tissue is visible in the Sertoli–Leydig example.
function addOvarianTumors(ov,sh){
  const host={sh:ov,cx:-40,cy:846,sg:-1};
  for(const [path,prefix] of [
    ['ov-serous','Serous cystadenoma'],['ov-mucinous','Mucinous cystadenoma'],
    ['sbot','Serous borderline tumor'],['ov-endometrioid','Ovarian endometrioid carcinoma'],
    ['ov-clear','Ovarian clear cell carcinoma'],['dermoid','Mature cystic teratoma'],
    ['dysgerminoma','Dysgerminoma'],['agct','Adult granulosa cell tumor']
  ])NEW(add('Right ovary',sh,0.53,ovMass,{path,ov,host,sex:0,prefix:prefix+' · ',tcl:ovPrepare}))
}
function ovPrepare(o){
  if((o.path==='ov-endometrioid'||o.path==='ov-clear')&&!o.ovSites){
    retainFields(o,'ovSites');o.ovSites=new Float64Array(1024*6)
  }
  if(o.path==='dermoid')ovDermoidPrepare(o);
  else if(o.path==='sbot'||o.path==='ov-serous'||o.path==='ov-mucinous')ovCystPrepare(o)
}
function ovMass(x,y,px,d,o){
  let dep=-1000*d;
  // Flatten the intervening medulla, including its vessels, along the
  // medial face. Let the displacement die out before the antral follicle.
  if(x> -50000&&dep> -505&&dep<138){
    const push=152*sstep(2490,1480,abs(y-846000)),
      u=x-push*sstep(-505,0,dep);
    if(abs(dep)<138)dep=slctMargin(u,y,dep,o,push);
    if(dep<=0&&u!==x){
      gOrg='Ovary';
      return ovary(u,y,px,sdf(o.ov,u/1000,y/1000),o.host)
    }
  }
  if(dep<=0)return false;
  const free=dep-149-85*vnoise(x/936,y/740,16500);
  if(free<=0){
    gLab=o.prefix+'fibrous capsule';fibroP(x,y,px,0.62,o.sh,dep);return
  }
  switch(o.path){
    case 'dermoid':return ovDermoid(x,y,px,free,o);
    case 'dysgerminoma':return seminomaField(x,y,px,free,o.prefix);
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
