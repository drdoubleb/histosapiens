// Patchy deposits in abdominal subcutis. Move the whole adipocyte
// surface, including the flattened nucleus, inward from a deposit.
function amyloidFat(x,y,px,dep,ft){
  if(abs(y-744000)>102000||abs(x)>183000||dep<330||ft-dep<330)return false;
  const q=sstep(330,1260,mn(dep,ft-dep))*sstep(102000,72000,abs(y-744000))
    *sstep(0.33,0.73,vnoise(x/1390,y/1520,4650));
  if(q<0.001)return false;
  // Fade the displacement with the outlines. The unresolved fraction covers
  // the paired rims on each cell boundary and a smaller share in septa.
  const f=q*sstep(0.21,0.79,vnoise(x/295,y/347,4651)),detail=detL(px,4,16),mean=0.178*f+0.011*q;
  if(!detail){
    wallLobule(x,y,px);
    amyloidDeposit(x,y,px,mean);
    return true
  }
  const own=fatLobule(x,y),b=vBS,sept=b<13.5,
    t=f*(0.28+1.46*vnoise(x/51,y/74,4652));
  gOrg='Subcutis';
  let m;
  if(sept){
    gLab='Fibrous septum';
    septum(x,y,px,b,vNx,vNy,0.7,13.5,true);
    m=sstep(0.12,0.72,t+q*0.13)*sstep(0.5,0.08,oH)
  }else{
    gLab='Adipose tissue';
    // Use the same restricted set of cell centres beside a septum as fatLob.
    if(b<155)fatBank(x,y,own,b-13.5);
    if(b>=155||!flN)fatSeed(x,y);
    const width=3.53*t*(0.41+1.16*vnoise(x/22,y/34,4653));
    m=sstep(0,0.87,width)*aa(width-fcD,mn(px,4));
    fcD-=width*detail;
    fat(x,y,px);
    fcS=0   // do not reuse a shifted distance in normal fat
  }
  m=mix(mean,m,detail);
  amyloidDeposit(x,y,px,m);
  if(m>0.5)gLab=sept?'Amyloid · septal deposit':'Amyloid · pericellular deposit';
  return true
}
