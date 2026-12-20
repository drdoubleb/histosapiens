// Each tissue supplies fractional marker coverage from the same profiles
// used in H&E. These are targeted teaching stains for the plasma cell cases.
let oCD138=0,oKappa=0,oLambda=0;
function immuneColor(x,y,px){
  // The clone secretes lambda. Some AL deposits retain weak, uneven
  // immunoreactivity in this example. The casts are much more avid.
  let m=stainMode==='cd138'?oCD138:stainMode==='kappa'?oKappa:oLambda;
  if(oAmy&&stainMode==='lambda'){
    m+=oAmy*(0.30+detL(px,4,48)*0.35*(vnoise(x/43,y/37,4830)-0.5))
  }
  // Blue nuclear counterstain with a faint warm background. Mix the
  // transmitted light from DAB-positive and negative fractions at edges.
  const h=oH*0.86,e=oE+0.68*oR;
  cR=250*exp(-0.82*h-0.075*e-oK-0.1*oY);
  cG=248*exp(-0.62*h-0.081*e-oK-0.31*oY);
  cB=248*exp(-0.34*h-0.105*e-oK-0.77*oY);
  if(m>0){
    const fine=secDetail?secDetail*(0.21*speck(x/1.5,y/1.5)+0.26*(vnoise(x/5,y/5,4831)-0.5)):0,
      d=1+fine;
    m=mn(1,m);
    cR*=1-m*(1-exp(-0.77*d));
    cG*=1-m*(1-exp(-1.39*d));
    cB*=1-m*(1-exp(-2.27*d))
  }
}
