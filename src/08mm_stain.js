// Membrane profiles through a section of finite thickness. A tangential
// cut spreads the deposit inward. Other arcs are thin, faint or interrupted.
// Keep these fluctuations in tissue coordinates and average away the
// granularity first as the viewer zooms out. d is positive inside the cell.
function surfaceDAB(d,px,uptake){
  if(d< -1.9-px*0.5)return 0;
  const x=gX,y=gY,shift=stainMode==='pd1'?29:0,
    patch=secFibre*speck(x*0.34+y*0.13+shift,y*0.34-x*0.13),
    fine=det(px,0.38,1.55)*speck(x*1.27,y*1.27+shift),
    fold=secFibre*speck(x*0.49,y*0.47),
    depth=d+0.72*fold+0.27*fine+0.21*patch,
    spread=0.94+0.52*patch+0.24*fold,
    band=aa(depth+0.22,px+0.93),
    cyto=stainMode==='cd3'?0.62:stainMode==='cd25'?0.28:0.23,
    peak=mix(cyto,1,aa(spread-depth,px+1.17)),
    density=(stainMode==='cd25'?0.76:0.93)+0.54*uptake+0.61*patch+0.43*fine;
  return band*c01(density*peak)
}
function immuneColor(x,y,px){
  // The clone secretes lambda. Some AL deposits retain weak, uneven
  // immunoreactivity in this example. The casts are much more avid.
  let m=oMarker;
  if(oAmy&&stainMode==='lambda'){
    m+=oAmy*(0.30+detL(px,4,48)*0.35*(vnoise(x/43,y/37,4830)-0.5))
  }
  // Blue nuclear counterstain with a faint warm background. Mix the
  // transmitted light from DAB-positive and negative fractions at edges.
  // Strong nuclear DAB obscures part of the blue counterstain.
  // Leave the nuclear contrast intact where the marker is absent.
  const h=oH*(nuclearStain?0.86*(1-0.78*mn(1,m)):
      nodeStain&&lnDabProjection()?0.68*(1-0.53*mn(1,m)):0.86),
    e=oE+0.68*oR;
  cR=250*exp(-0.82*h-0.075*e-oK-0.1*oY);
  cG=248*exp(-0.62*h-0.081*e-oK-0.31*oY);
  cB=248*exp(-0.34*h-0.105*e-oK-0.77*oY);
  if(m>0){
    const fine=secDetail?secDetail*(0.21*speck(x/1.5,y/1.5)+0.26*(vnoise(x/5,y/5,4831)-0.5)):0,
      surface=stainMode==='cd5'||stainMode==='cd23'||stainMode==='bcl2'||stainMode==='cd20'||stainMode==='cd3'||stainMode==='pd1'||stainMode==='cd25'||brsMode>3,
      d=1+fine+(surface&&px<2.5?det(px,0.48,2.5)*(0.27+0.36*speck(x*1.63,y*1.61)):0);
    m=mn(1,m);
    cR*=1-m*(1-exp(-0.77*d));
    cG*=1-m*(1-exp(-1.39*d));
    cB*=1-m*(1-exp(-2.27*d))
  }
}
