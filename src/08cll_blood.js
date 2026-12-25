// Circulating CLL cells in section. Most are only slightly wider than
// a red cell, with clumped chromatin and a narrow rim of cytoplasm.
const cllBloodMix={step:6.46,red:226,pl:237,large:0,r:0.861,h:0.044,e:0.074,dab:0.007};
function cllCirculating(x,y,px){
  const d=voro(x,y,24,0.59,14621);
  if(d>9)return 0;
  const i=vI,j=vJ,k=hi(i,j,14622);
  if((k&255)>=126)return 0;
  // A few larger segmented cells need more space than the lymphocytes.
  // Test the same clearance from every red-cell and platelet center.
  const type=(k>>>8)&255,t=type<6,gran=type>=6&&type<20&&cellInr(i,j,24,0.59,14621)>7.9,
    z=h2(i,j,14624),r=2.69+0.81*z;
  if(!px)return d<(gran?8.6:r+2.9)?1:0;
  if(gran){
    const cover=leuko(vDx,vDy,d,px,0.6*h2(i,j,14623));
    if(cover>=0.5)gLab='CLL/SLL · neutrophil';
    return cover
  }
  const a=(k>>>16)*TAU/65536,c=cos(a),s=sin(a),u=vDx*c+vDy*s,v=vDy*c-vDx*s,
    rim=1.02+0.42*secFibre*speck(x*0.51,y*0.51),
    cover=aa(r+rim-hyp(u,v*1.045),px+0.27);
  if(!cover)return 0;
  let h=nucl(u-0.16-0.45*h2(i,j,14626),v,r,r*(0.9+0.09*z),1,0,px,2.26+0.27*h2(i,j,14625),0.13);
  if(!t)h*=1+0.73*det(px,0.4,1.35)*speck(0.81*u+i,0.81*v+j);
  oH+=cover*(h+(0.14+0.08*speck(x,y))*(1-nM));oE+=cover*0.043;
  if(cover>=0.5)gLab=t?'CLL/SLL · T lymphocyte':'CLL/SLL · circulating small lymphocyte';
  if(nodeStain){
    // Match the nodal phenotype, adjusting for this cell's variable rim.
    sbMark(u,v,r+rim-1.13,i,j,px,t?'T':'sll',false,10);
    oMarker*=cover;
    if(!nuclearStain&&!lnDabProjection())oMarker*=1-nM
  }
  return cover
}
function cllBlood(x,y,px){
  packedBlood(x,y,px,cllBloodMix,'CLL/SLL · ',cllCirculating);
  if(nodeStain){
    // Average the faint straw background as the red cells disappear,
    // and the marker with the white-cell profiles at their own scale.
    oY+=0.029*(1-det(px,1.3,4));
    const m=stainMode==='cd5'?0.022:stainMode==='cd23'?0.019:stainMode==='cd20'?0.007:
      stainMode==='pax5'?0.012:stainMode==='bcl2'?0.026:0;
    oMarker=mix(m,oMarker,det(px,1.65,3.6))
  }
}
