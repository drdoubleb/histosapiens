// Hepatic AL amyloidosis. Expand the space of Disse along the native
// sinusoids. The heaviest deposits leave only a narrow cuff of hepatocyte
// cytoplasm about each surviving nucleus.
function amyLiver(x,y,px,z,w,depth,clear,hc,cells){
  const grade=sstep(0.24,0.8,0.46*vnoise(x/3500,y/2714,4721)+0.39*vnoise(x/287,y/221,4722)+0.15*z);
  if(!grade||gLab==='Probable Kupffer cell')return;
  // Measured fractional cover at low power. Deposits replace the more
  // eosinophilic cytoplasm, leaving pale channels and nuclei intact.
  let m=0.416*grade;
  oE-=0.17*m*(1-w);
  if(w){
    const thick=grade*(2.65+5.6*vnoise(x/39,y/48,4723));
    // A taper against the compressed plate spares both nuclei in a pair.
    // Keep the same mean exclusion once individual nuclei disappear.
    const spare=mix(0.93,sstep(0,1.8,clear),cells);
    const coat=bandC(depth,0.78,0.78+thick,px+1.15)*spare
      *(1-sstep(0.23,0.72,hc));
    m=mix(m,coat,w)
  }
  if(m>0){
    amyloidDeposit(x,y,px,m);
    if(m>0.5)gLab='Amyloid · perisinusoidal deposit';
    else if(w<0.5&&grade>0.42)gLab='Amyloid · hepatic deposits'
  }
}
