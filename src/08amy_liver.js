// Hepatic AL amyloidosis. Expand the space of Disse along the native
// sinusoids. The heaviest deposits leave only a narrow cuff of hepatocyte
// cytoplasm about each surviving nucleus.
function amyLiver(x,y,px,z,w,depth,room,cf,hb,hn,hc){
  const grade=sstep(0.24,0.8,0.46*vnoise(x/3500,y/2714,4721)+0.39*vnoise(x/287,y/221,4722)+0.15*z);
  if(!grade||gLab==='Probable Kupffer cell')return;
  // Measured fractional cover at low power. Deposits replace the more
  // eosinophilic cytoplasm, leaving pale channels and nuclei intact.
  let m=0.445*grade;
  oE-=0.17*m*(1-w);
  if(w){
    const thick=grade*(3.3+7*vnoise(x/39,y/48,4723));
    // Spare the sinusoidal lining, Kupffer cells and hepatocyte nuclei,
    // including pairs in a binucleate cell. A nucleus crowded out by the
    // limiting plate or central vein needs no such clearance.
    const paired=hb<0.12,clear=paired?7:5;
    const spare=room>(paired?9.5:5.6)?sstep(clear,clear+2.6,cf):1;
    const coat=bandC(depth,0.78,0.78+thick,px+1.15)*spare
      *(1-c01(hn))*(1-sstep(0.14,0.58,hc));
    m=mix(m,coat,w)
  }
  if(m>0){
    amyloidDeposit(x,y,px,m);
    if(m>0.5)gLab='Amyloid · perisinusoidal deposit';
    else if(w<0.5&&grade>0.42)gLab='Amyloid · hepatic deposits'
  }
}
