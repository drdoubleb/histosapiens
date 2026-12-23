// One right papillary tip remains attached. Measure from the irregular
// interface with viable medulla in µm, positive towards the minor calyx.
function scdPapillaGap(u,v){
  const t=v-0.16;
  return 8580-1000*u-352*t*t+406*(vnoise(u*1.4,v*2.2,12880)-0.5)
    +186*(vnoise(u*4,v*7,12881)-0.5)+59*(vnoise(u*12,v*24,12882)-0.5)
}

// Decide which cells sickle at the centre of each vessel segment. The
// first pyramid's origin for u lies 38 mm behind the renal sinus.
function scdVasaLoad(cu,k){
  const gap=scdPapillaGap(cu/1000-38,34*(k+0.5)*cu/58e6);
  return sstep(-600,-290,gap)*sstep(0,-110,gap)
}

// Coagulative necrosis preserves the contours of the original ducts and
// their lumens. The nuclei fade first, then the cell borders soften.
function scdPapilla(x,y,px,gap,congestion){
  const dead=sstep(-34,64,gap),fine=det(px,1.5,5);
  if(dead){
    const faded=sstep(48,980,gap),
      grain=0.17*(vnoise(x/108,y/85,12883)-0.5)+(fine?0.14*fine*speck(x*0.24,y*0.19):0);
    oH*=1-dead;oMarker*=1-dead;
    oE=mix(oE,0.067+(0.76-0.33*faded+grain)*oE,dead);
    oR*=1-dead*0.93;
    if(dead>0.5)gLab=scdLabel+(px<5&&(gLab==='Collecting duct'||gLab==='Papillary duct')?
      'ghost collecting duct':'papillary necrosis')
  }
  // The vasa recta themselves resolve in medSection. At their inner
  // edge, small streaks of extravasated blood outline parts of the infarct.
  if(congestion)oR+=0.021*congestion*(1-detL(px,1.5,16));
  if(abs(gap)>152||gLab===scdLabel+'congested vasa recta')return;
  const patch=vnoise(x/92,y/47,12884),rim=sstep(152,5,abs(gap))*sstep(0.19,0.86,patch);
  if(rim){
    const cells=fine?packedRed(x,y,px,210,false,false):0;
    const cover=rim*mix(0.52,cells,fine);
    oE*=1-0.66*cover;oH*=1-0.86*cover;oMarker*=1-0.86*cover;
    oR+=rim*mix(0.64,1.39*cells,fine);
    if(rim>0.5)gLab=scdLabel+'hemorrhagic margin'
  }
}
