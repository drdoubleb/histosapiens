// A thin section can cut across the paired nuclei, just one of them, or
// the shallow spoon-shaped side of a trophozoite on the brush border.
function giardiaVillus(px){
  const depth=-vD,rec=vRec,body=vnBody,k=vilR[rec+7];
  if(depth>38||tSc<0.84||vilJ<1||k<570||k>1782)return;
  const up=vV,side=vW;vilEnd(rec,body,0);   // (the radius of its round tip, vR)
  // Measure from the tip along the outline that vilAt has found. A few villi
  // carry many organisms, with long bare stretches between clusters. Keep
  // clear of the neighbouring villus on a tight fold.
  const tip=vR,arc=tip*PI/2,q=up>0?tip*atan2(side,up):(vnSide?1:-1)*(arc+vilR[body+36+vnSide]-vWall),
    pitch=20+5*h2(k,0,5623),shift=14*h2(k,0,5611),
    load=0.26+0.63*h2(k,0,5613),
    centre=floor((q+shift)/pitch);
  for(let j=centre-1;j<=centre+1;j++){
    const at=(j+0.5)*pitch-shift+10*(h2(k,j,5618)-0.5),
      dq=q-at;
    const top=vilR[body+36+(at<0?0:1)],down=abs(at)-arc;   // (where the side begins below the round tip, and how far down it the organism lies)
    if(abs(dq)>10||down>top-59||h2(k,floor(j/5),5612)>load||
      h2(k,j,5614)>0.39+0.61*load)continue;
    const lateral=h2(k,j,5615)<0.49,turn=h2(k,j,5616),
      angle=(turn-0.5)*(lateral?0.24:2.95),cut=h2(k,j,5622),
      size=h2(k,j,5619),gap=h2(k,j,5617),
      // Some organisms have separated from the surface into the lumen.
      off=lateral?1.69+0.58*size+2.42*gap*gap*gap:7.51+18.82*gap*gap,
      spread=mx(0,off-14)/78,
      v=depth-off;
    if(abs(v)>(lateral?5:9))continue;
    // It needs room on this side of the middle of the gap, or the next villus would cut it off.
    vilWall(rec,body,down>0?top-down:top);
    if((down>0?off:(tip+off)*sin(abs(at)/tip)-tip)+9>(at<0?wlX:wrX)*mn(1,tSc))continue;
    // A circle outside the rounded tip has a longer arc. Correct for
    // that length so the two nuclei retain their spacing above the tip.
    const u=dq*(1+off*sstep(arc+10,arc-9,abs(at))/tip),a=4.78+2.61*size,
      z=(h2(k,j,5620)<0.5?-1:1)*(u*cos(angle)+v*sin(angle)),
      s=z/a,bend=h2(k,j,5621)-0.5,
      t=v*cos(angle)-u*sin(angle)-(lateral?0.41-(1.51+bend)*s*s:1.89*bend*s*s),
      b=lateral?1.21+0.61*size:2.64+1.13*size,
      radius=b*mx(0.34,1-(0.29+0.4*cut)*s),
      d=(1-hyp(s,t/radius))*radius,
      c=aa(d,px+0.17)*det(px,2.1,9)*sstep(0.84+spread,0.92+spread,tSc);
    if(!c)continue;
    // A paler zone separates each dense karyosome from its nuclear rim.
    // The axonemes and curved median body are often indistinct.
    const fine=det(px,0.35,1.8),
      ny=lateral?t-0.15:(cut<0.23?t:abs(t))-0.418*b,
      r=hyp(z+0.41*a+0.31*bend*t,ny),nr=lateral?0.83:0.83+0.34*gap,
      clear=aa(nr-r,px+0.16),dot=aa(0.59*nr-r,px+0.13),
      edge=line(d,0.17,px+0.17),
      rod=sstep(-2,-0.5,z)*line(abs(t)-0.28,0.086,px+0.1),
      bar=sstep(0.61*b,0.26*b,abs(t))*
        line(abs(z-0.17*a-0.21*t+0.24*t*t),0.23,px+0.13),
      disc=lateral?0:line(abs(hyp((z+0.31*a)/(0.59*a),t/(b*0.87))-1)*b,0.13,px+0.08),
      dark=(0.42+0.63*cut)*(0.28*rod+0.51*bar+0.24*disc)+
        (0.78+0.73*cut)*dot+0.27*line(abs(r-nr),0.1,px+0.05);
    oH+=c*(0.14+0.16*size+fine*(dark+0.24*edge-0.14*clear)+0.1*(1-fine));
    oE+=c*(0.21+0.21*cut+fine*(0.13*edge-0.152*clear));
    if(stainMode==='giemsa')oMarker=c*(0.69+0.41*cut-0.35*clear*fine);
    if(c>0.4)gLab=lateral?'Giardia · lateral profile':
      cut<0.23?'Giardia · oblique profile':clear>0.5?'Giardia · nucleus':'Giardia · trophozoite'
  }
}
// Giemsa gives trophozoites blue cytoplasm against paler tissue, with
// purple chromatin in both parasite and host.
function giemsaColor(){
  const h=oH,e=oE;
  cR=250*exp(-0.72*h-0.19*e-1.14*oMarker-0.23*oR-oK-0.12*oY);
  cG=248*exp(-0.95*h-0.46*e-0.40*oMarker-0.72*oR-oK-0.32*oY);
  cB=248*exp(-0.41*h-0.26*e-0.10*oMarker-0.67*oR-oK-0.76*oY)
}
