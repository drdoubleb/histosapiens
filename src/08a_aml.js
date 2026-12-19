// Acute myeloid leukemia with RUNX1::RUNX1T1. One illustrative case
// with granulocytic maturation and circulating blasts. The same cells
// occur in the marrow cords and in sections of blood-filled vessels.
// The genomic finding belongs to the case history, not the H&E image.

// Clear a small space for each circulating blast. The offset to the red
// cell centre comes from the rotated packed-red-cell lattice. Decide at
// that centre so the same red cell never leaves a sliver behind the blast.
const AML_STEP=41,AML_JITTER=0.5;
function amlBloodRadius(i,j){return 4.75+1.17*h2(i,j,1865)}
function amlCrowded(x,y,dx,dy){
  voro(x+0.8*dx-0.6*dy,y+0.6*dx+0.8*dy,AML_STEP,AML_JITTER,43);
  if(vF>11)return false;
  const h=h2(vI,vJ,44);
  return h>=0.12&&h<0.76&&vF<1.52*amlBloodRadius(vI,vJ)+1.4
}

// Profile of a myeloblast, in cell coordinates. The nucleus has a thin
// condensed rim, fine chromatin and one or two prominent nucleoli. Leave
// more cytoplasm at one pole for granules and an occasional Auer rod.
let amlH=0,amlE=0,amlRod=0;
function amlBlast(dx,dy,r,px,i,j,fade){
  if(hyp(dx,dy)>r*1.67+0.5*px)return 0;
  const a=h2(i,j,1860)*TAU,ca=cos(a),sa=sin(a),t=h2(i,j,1861),
    k=0.92+0.16*h2(i,j,1866),u=(dx*ca+dy*sa)*k/r,v=(dy*ca-dx*sa)/(k*r),
    c=aa((1.52-hyp(u,v))*r,px)*fade;
  if(!c)return 0;
  const z=v+0.06+0.16*t,w=u+0.07*sa*z,
    b=0.81+0.13*h2(i,j,1862),dens=1.44+0.38*t,
    n=nucl(w*r,z*r,r,b*r,1,0,px,dens,0.67),fine=det(px,0.45,1.5);
  let hn=n,cyt=0.265+0.117*t,e=0.235;
  amlRod=0;
  if(fine){
    if(nM>0){
      const a1=h2(i,j,1863),nu=mn(hyp(w+0.42-0.59*t,z-0.39*a1),
        a1<0.5?hyp(w-0.32,z+0.28-0.16*t)+0.028:2);
      hn+=1.16*aa((0.14+0.04*sa-nu)*r,px)*fine*nM}
    if(nM<1){
      const gran=sstep(0.34,0.8,speck(gX*2.5,gY*2.5))*fine*(0.4+t);
      cyt+=0.27*gran-0.11*fine*sstep(0.48,0.02,hyp(u,v-0.87));e+=0.54*gran;
      if(h2(i,j,1864)<0.052){
        // A single fine tapered needle on the wide side of the rim.
        const rod=aa((1-hyp((u-0.06)/0.72,(v-1.05+u*0.18)/0.07))*0.07*r,px)*fine;
        e+=1.55*rod;cyt+=0.15*rod;amlRod=rod}}}
  amlH=mwNuc(cyt*c,hn*fade,fade,px,dens*0.719,b*r*r);
  amlE=e*c;
  return c
}

// Fewer adipocytes in the axial skeleton, with less extensive replacement
// of fatty marrow distally. Keep all of the normal adipocyte geometry.
// The key (2 + original red marrow fraction) separates the two sets of
// radii, clearance tests and cellular sites across a case change.
function amlSet(red){
  const t=0.64-0.58*sqrt(red),u=lut(MWTU,t);
  MWP=t<0.208?0.5*t/0.208:lut(MWTP,t);MWC=1.3+2.7*u;MWQ=0.6;
  mwL=46;mwG=1;
  // Stain of the cords and the whole marrow, fitted to the light
  // transmitted at 0.3–1 µm, including the residual fat and sinuses.
  mwCE=0.24;mwCH=0.255+0.12*sqrt(red);mwCR=0.04;mwPF=t;
  const D=0.85*(mwCE-MWXE)+0.7*mwCH+0.82*mwCR,
    w=-Math.log(1-(1-t)*(1-exp(-D)))/D;
  mwFE=mix(MWXE,mwCE,w);mwFH=w*mwCH;mwFR=w*mwCR;
}
