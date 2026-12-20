// Infiltration varies between bundles and over a few cells within a bundle.
// Use the borders of the native cardiomyocytes in both planes of section.
function amyHeartGrade(x,y){
  const q=0.36*vnoise(x/1430,y/1160,4480)+0.41*vnoise(x/264,y/171,4481)+0.23*vnoise(x/79,y/62,4482);
  return 0.02+0.98*sstep(0.21,0.83,q)
}
// In longitudinal muscle the two fibres bordering one interstitial space
// share its width. A pre-existing capillary keeps a narrow lumen.
function amyRibbon(u,b,de,half,cap,px,q){
  const w=vnoise(u/77,b,4483),s=vnoise(u/23,b,4484),
    t=q*(0.19+0.54*w+0.46*s)+0.14*cap,
    radius=mn(half-3.04,0.18+6.7*t*t+1.7*t),
    lumen=cap*line(de,2.48-1.22*q,px);
  return line(de,radius,px)*sstep(0.04,0.23,t)*(1-lumen)
}
// Round off the transverse profiles and leave small islands of surviving
// muscle even within broad pools of extracellular material.
function amyCuff(px,q){
  const h=h2(vI,vJ,4485),a=q*(0.61+0.78*h),
    r=0.19+4.9*a*a+0.7*a,
    t=mix(mx(0,vBS),9-vF,q*0.28);
  // Preserve a rim of sarcoplasm around the central nucleus.
  let edge=r-t;
  if(h2(vI,vJ,138)<0.3)edge=mn(edge,vF-3.8-h2(vI,vJ,4486));
  return aa(edge,px)*sstep(0.055,0.26,a)
}
// At lower power use the mean fraction of tissue occupied in each cut.
// This preserves stain density as the individual borders disappear.
function amyHeart(px,q,m,cross,cap){
  const d=det(px,2.5,10),far=cross?mn(0.81,q*(0.42+0.52*q)):q*(0.18+0.30*q);
  m=mix(far,m,d);
  if(d<0.5){
    if(q>0.5)gLab='Amyloid · myocardial deposits'
  }else if(m>0.5){
    if(cross)gLab=q>0.79?'Amyloid · confluent deposits':'Amyloid · pericellular deposit';
    else gLab=cap>0.72?'Amyloid · pericapillary deposit':'Amyloid · interstitial deposit'
  }
  amyloidDeposit(gX,gY,px,m)
}
