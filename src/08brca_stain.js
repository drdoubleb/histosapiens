// Immunostains and probes for the four breast carcinomas (08b_breast.js and
// 08brca_lobular.js), with the lobules and ducts of the breast as controls.
//   ER, PR      nuclei. Strong in the receptor-positive ductal and in the lobular
//               tumor, patchier for PR. Normally a minority of luminal cells.
//   Ki-67       nuclei of cycling cells.
//   HER2        cell membrane: 3+ in the HER2-positive tumor, 2+ in the triple-negative
//               one, 1+ in the lobular one and 0 in the receptor-positive ductal one.
//   E-cadherin  cell membrane. Lost in lobular carcinoma, in situ and invasive.
// Kind 3 is the lobular carcinoma. Each cell decides once, by its own number.
let brsMode=0;   // 1 ER, 2 PR, 3 Ki-67, 4 HER2, 5 E-cadherin, 6 HER2 FISH, 0 anything else
const BRS=['','er','pr','ki67','her2','e-cadherin','her2-fish'];
// Shares of positive nuclei for each kind, and for the luminal cells of the breast.
const BRS_PART=[[],[0.96,0,0,0.95,0.27],[0.74,0,0,0.63,0.21],[0.085,0.33,0.79,0.065,0.02]];
// The nuclear stain of the cell (i,j): 0, or its strength.
function brsNucleus(kind,i,j,x,y){
  const p=BRS_PART[brsMode][kind];if(!p)return 0;
  const a=h2(i,j,42001);
  // Normal luminal cells that carry the progesterone receptor are among those with ER.
  if(kind===4)return a<p?0.42+0.5*h2(i,j,42002+brsMode):0;
  if(brsMode===1)return a<p?0.76+0.24*h2(i,j,42003):0;
  if(brsMode===2)return a<p*(0.62+0.7*vnoise(x/410,y/390,42011))?0.46+0.52*h2(i,j,42004):0;
  // Proliferation varies from place to place. Scale the odds, so that the share stays below one.
  const f=p*(0.45+1.1*vnoise(x/520,y/470,42012));
  return h2(i,j,42005)<f/(1-p+f)?0.7+0.3*h2(i,j,42006):0
}
// A membrane at m um. half: its half-width. Uneven along the way, and granular from near.
function brsMembrane(m,half,strength,gaps,px){
  const x=gX,y=gY,wave=vnoise(x/6.3,y/6.3,42013),fine=secFibre*speck(x*0.83+y*0.31,y*0.83-x*0.31),
    k=gaps?sstep(gaps-0.16,gaps+0.16,wave):0.78+0.3*wave;
  return strength*c01(k+0.12*fine)*line(m,half*(0.8+0.4*wave),px)
}
// What a cell of an invasive tumor or an in situ duct shows. (i,j): the cell, (p,q) the cell
// whose nucleus is here, m the coverage of that, mit 1 if it divides. mem: um to the
// nearest border, side: to that between two cells.
function brsCell(kind,i,j,p,q,m,mit,mem,side,px,w,far){
  if(brsMode<=3){
    const s=mit===1&&brsMode===3?1:mit?0:brsNucleus(kind,p,q,gX,gY);
    oMarker=mix(far,s*m,w);return}
  if(brsMode===4){
    const cell=h2(i,j,42007),edge=mem;let v=0;
    if(kind===1){   // 3+: thick, complete and intense in nearly every cell, with some stain in the cytoplasm
      v=mx(brsMembrane(edge,1.55,1.15,0,px),0.2+0.2*cell+0.3*sstep(4.6,0.8,edge));
      v*=cell<0.03?0.4:1;v*=1-0.88*m}
    else if(kind===2){   // 2+: thin and weak to moderate. Complete in under half of the cells, broken or missing in the others
      const c=cell+0.44*(vnoise(i/9,j/9,42015)-0.5),s=c>0.54?0.45+0.6*mn(0.46,c-0.54):c>0.2?0.39:0.15;
      v=mx(brsMembrane(edge,0.71,s,c>0.54?0:0.49,px),0.028)*(1-0.9*m)}
    else if(kind===3)v=mx(brsMembrane(edge,0.6,0.36,0.5+0.24*(cell<0.45?1:0),px),0.018)*(1-m);
    else v=0.012*(1-m);
    oMarker=mix(far,v,w);return}
  if(brsMode===5){
    if(kind===3){oMarker=0.012*(1-m)*w;return}
    const cell=h2(i,j,42008),s=kind===2?0.46+0.38*vnoise(gX/160,gY/150,42014)+0.12*cell:0.9+0.16*cell;
    // Adhesion is between cells, so the side toward the stroma stays paler.
    oMarker=mix(far,mx(brsMembrane(side,kind===2?0.8:1.12,s,0,px),0.12*s+0.17*s*sstep(3.6,0.6,side))*(1-0.86*m),w)
  }
}
// The same markers from far off, over an area of epithelium only (measured). Brown and blue
// mixed in one pixel let through other light than they do side by side, so the
// counterstain has a small correction, too.
const BRS_EPI=[[0,0,0,0],[0.273,0,0,0.17],[0.188,0,0,0.09],[0.055,0.11,0.243,0.015],[0.011,0.62,0.11,0.05],[0.415,0.395,0.233,0.011]],
  BRS_EPH=[[0,0,0],[-0.09,0,0],[-0.025,0,0],[0.055,-0.03,-0.105],[0,0.18,0.02],[0.19,0.1,0.06],[0,0,0]];
function idcCellMark(kind,i,j,p,q,m,mit,mem,side,px,w,site,ox,oy){   // site and (ox,oy): the record of that nucleus's cell and the offset from its place
  oH+=(1-w)*BRS_EPH[brsMode][kind];
  if(brsMode===6)herSignals(kind,site,ox,oy,m,mit,px,w);
  else brsCell(kind,i,j,p,q,m,mit,mem,side,px,w,BRS_EPI[brsMode][kind])
}
// The cells of a tubule. The free border toward the lumen has little of either membrane protein.
function idcRingMark(o,s,i,j,n,mem,side,e,apex,px,w){
  if(brsMode===6)return herRing(i,j,n,px,w);
  if(!brsMode)return;
  oH+=(1-w)*BRS_EPH[brsMode][0];
  const m=c01(1.6*n);
  brsCell(0,s+i*7,j,i,j,brsMode<4?nMRing(n):m,0,brsMode===5?side:mn(side,mn(e,apex+1.5)),side,px,w,BRS_EPI[brsMode][0])
}
function nMRing(n){return sstep(0.25,0.85,n)}
// share: how much of the point shows the far tone, w the rest.
function idcMarkFar(o,den,share,w){
  if(brsMode===6)return;
  const k=o.kind,cover=share*(k===2?0.94:k===1?0.2+0.45*den:0.15+0.4*den);
  oMarker=mix(BRS_EPI[brsMode][k]*cover,oMarker,w);oH+=(1-w)*BRS_EPH[brsMode][k]*cover
}
// Myoepithelial cells: no receptors, no HER2, weaker E-cadherin.
function idcMyoMark(th,n,h,px,w,sd){
  if(brsMode===5)oMarker=mix(0.3,(0.3+0.16*secFibre*speck(gX/1.7,gY/1.7))*(1-0.8*c01(1.6*h)),w)
}
// ----- lobular carcinoma -----
function ilcMark(cover,n,best,px,w){
  if(!brsMode)return;
  const p=ilP,T=ilT,i=T[p+1]*3+T[p],j=T[p+2],m=nMRing(n/1.05);
  if(brsMode===6){const c=ilcNucleusAt(p);if(c)herProbe(3,i,j,herU,herV,herA,herB,m*cover,px,w);return}
  brsCell(3,i,j,i,j,m,0,mx(0,best),mx(0,best),px,w,BRS_EPI[brsMode][3]);oMarker*=cover
}
function ilcMarkFar(c){if(brsMode&&brsMode<6)oMarker=mix(oMarker,BRS_EPI[brsMode][3],c)}
// held: how many cells lie here. (U,V): the offset from the middle of the nucleus along its axes A and B.
function ilcFatMark(i,j,n,body,cover,held,px,w,U,V,A,B){
  if(!brsMode)return;
  const m=nMRing(n/1.05);
  if(brsMode===6){if(n>0)herProbe(3,i,j,U,V,A,B,m*cover,px,w);return}
  brsCell(3,i,j,i,j,m,0,body>0?1.2:9,9,px,w,0.55*held*BRS_EPI[brsMode][3]);oMarker*=cover*mix(1,brsMode<4?1:body,w)
}
function lcisMark(i,j,n,side,px,w,U,V,A,B){
  if(!brsMode)return;
  const m=nMRing(n/1.05);
  if(brsMode===6){if(n>0)herProbe(3,i,j,U,V,A,B,m,px,w);return}
  brsCell(3,i,j,i,j,m,0,side,side,px,w,BRS_EPI[brsMode][3])
}
function lcisMarkFar(){oMarker=brsMode&&brsMode<6?0.4*BRS_EPI[brsMode][3]+(brsMode===5?0.02:0):0}
// Luminal cells left in an acinus are the control for E-cadherin.
function lcisLuminalMark(t,d,n,h,px,w,sd){brsLuminal(((t/TAU+0.5)*n),d,TAU*(d+8)/n,h,px,w,sd)}
function lcisMyoMark(t,n,h,px,w,sd){idcMyoMark(t,n,h,px,w,sd)}
// ----- the breast itself -----
// One row of luminal cells. t counts cells along the wall, d is the distance from the lumen
// and len the width of a cell (um).
function brsLuminal(t,d,len,h,px,w,sd){
  if(!brsMode)return;
  const k=floor(t),m=nMRing(h);
  if(brsMode<=3){oMarker=mix([0,0.037,0.028,0.004][brsMode],brsNucleus(4,k,sd,gX,gY)*m,w);return}
  if(brsMode===5){
    const side=(0.5-abs(t-k-0.5))*len;
    oMarker=mix(0.348,mx(brsMembrane(side,0.95,0.9,0,px),0.13+0.2*sstep(2.5,0.4,side))*(1-0.82*m),w)}
  else if(brsMode===4)oMarker=0.014*(1-m);
}
// Called by brWall for its two rows: inner and outer say how strongly each nucleus shows.
function brsWall(th,r,R,n,seed,px,w,inner,outer,duct){
  if(brsMode===6){if(inner>0||outer>0)herWall(th,r,R,n,seed,inner,outer,px,w,duct);return}
  const edge=R-(duct?4.4:3.9);
  if(r>edge||outer>inner)idcMyoMark(th,n,mx(inner,outer),px,w,seed);
  else brsLuminal((th/TAU+0.5)*n,r-R+(duct?14:11),TAU*r/n,inner,px,w,seed)
}
function brsWallFar(duct){if(brsMode&&brsMode<6)oMarker=[0,0.037,0.028,0.004,0.012,0.348][brsMode]}
// From far off a lobule is one tone. Its epithelium covers about a third of it.
function brsLobuleFar(){return brsMode&&brsMode<6?[0,0.012,0.009,0.0014,0.004,0.115][brsMode]:0}

// ----- HER2 and CEP17 probes -----
// Two colors on nuclei counterstained with DAPI, as for MDM2 (08wdlps.js). A section
// holds only part of each nucleus, so a normal pair of signals can show as one or two.
// In the amplified tumor many HER2 signals lie in clusters, with two to four for CEP17.
let herU=0,herV=0,herA=1,herB=1;
function ilcNucleusAt(p){
  const T=ilT,z2=T[p+9];if(z2<0.085)return false;
  const dx=gX-T[p+4],dy=gY-T[p+5],c=T[p+6],s=T[p+7],lone=T[p+3]===2;
  herU=dx*c+dy*s;herV=dy*c-dx*s;herA=lone?3.4:3.05+1.15*z2;herB=lone?2.9:mn(herA,2.62+0.95*T[p+10]);return true
}
function herSignals(kind,k,ox,oy,m,mit,px,w){
  const F=idcCache;if(!F[k+3]||mit||!m)return;
  const dx=ox-F[k+4],dy=oy-F[k+5],c=F[k+8],s=F[k+9];
  herProbe(kind,F[k],F[k+1],dx*c+dy*s,dy*c-dx*s,F[k+6],F[k+6]*F[k+7],m,px,w)
}
function herRing(i,j,n,px,w){
  const F=idcRings,k=floor(i/31);let best=1e9,a=-1;
  // The nucleus nearest to the point, in the tubule that was fitted last.
  const m=((vI*7+vJ*19)&(RINGS-1))*RING_LEN;
  if(F[m]!==vI||F[m+1]!==vJ||!F[m+3])return;
  for(let q=0,b=m+9+RING_RAYS;q<F[m+7];q++,b+=7){const d=(gX-F[b])**2+(gY-F[b+1])**2;if(d<best){best=d;a=b}}
  if(a<0||n<=0)return;
  const dx=gX-F[a],dy=gY-F[a+1],c=F[a+2],s=F[a+3];
  herProbe(0,floor(F[a]*3),floor(F[a+1]*3),dx*c+dy*s,dy*c-dx*s,F[a+4],F[a+5],c01(2*n),px,w)
}
function herWall(th,r,R,n,seed,inner,outer,px,w,duct){
  if(inner<=outer)return;
  const t=(th/TAU+0.5)*n,k=floor(t),arc=(t-k-0.5-(h2(k,seed,91)-0.5)*0.3)*TAU/n*r;
  herProbe(4,k,seed,r-R+(duct?8:6.7),arc,2.5,2.3,c01(2*inner),px,w)
}
function herProbe(kind,i,j,U,V,a,b,m,px,w){
  if(px>=2.4||m<=0)return;
  const g=m*det(px,0.44,2.4),h=hi(i,j,42021);let red=0,green=0;
  const amplified=kind===1,chrom=amplified?2+(h&1)+(h2(i,j,42022)<0.25?1:0):h2(i,j,42022)<0.24?1:kind===2&&h2(i,j,42022)>0.8?3:2;
  for(let k=0;k<chrom;k++){
    const t=TAU*(k/chrom+h2(i,j,42023)+0.14*(h2(i,j,42024+k)-0.5)),r=0.36+0.3*h2(i,j,42030+k),x=a*r*cos(t),y=b*r*sin(t);
    green+=wdSpot(U-x,V-y,px);
    // The gene lies on the same chromosome, close to the centromere.
    if(!amplified){
      const s=TAU*h2(i,j,42036+k),l=0.85+0.55*h2(i,j,42042+k),c=l*cos(s),e=l*sin(s),out=((x+c)/a)**2+((y+e)/b)**2>0.6?-1:1;
      red+=wdSpot(U-x-out*c,V-y-out*e,px)}
  }
  if(amplified){
    const count=13+((h>>>4)&15),two=h2(i,j,42048)<0.45,c=TAU*h2(i,j,42049);
    for(let k=0;k<count;k++){
      const e=hi(i,j,42050+k),r=sqrt((e&65535)/65536),t=TAU*(e>>>16)/65536,free=k<3,side=two&&k&1?-1:1,s=free?0.72:0.33;
      red+=wdSpot(U-a*((free?0:0.36*side*cos(c))+s*r*cos(t)),V-b*((free?0:0.36*side*sin(c))+s*r*sin(t)),px)}
  }
  wdLight.red=mx(wdLight.red,g*red);wdLight.green=mx(wdLight.green,g*green)
}
