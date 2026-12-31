// ===== intrahepatic cholangiocarcinoma, small duct type =====
// Small glands of cuboidal cells in collagen. Bands of collagen divide the tumor into lobules. Each has glands of its own size and direction, some
// of them fused, and about one lobule in eight consists of thin cords and ductules instead. Their density drifts across the tumor. The glands are close together at the growing edge, where
// hepatocytes are caught between them, and sparse in the hyaline middle.
const ICC='Intrahepatic cholangiocarcinoma · ';
//   icE: um inside the epithelium, negative in the stroma     icL: um inside a lumen     icI, icJ: the lobule, icB: um from the band around it
let icE=0,icL=0,icI=0,icJ=0,icB=0;
function iccMiddle(x,y){return sstep(4500,7000,hmDepth(x,y)+620*wave(x/640+3,y/590)+330*wave(y/255+8,x/270)+150*wave(x/98,y/104+5))}
function iccLobule(x,y){
  unitBorder(x+210*wave(x/520,y/480)+75*wave(y/170+3,x/176),y+210*wave(y/500+9,x/540)+75*wave(x/172+17,y/162),1250,0.9,9504,240,1);
  // Most lobules meet without a septum. In places the collagen between them widens to a band.
  icI=vI;icJ=vJ;return icB=vBS-1.5-52*sstep(0.46,0.92,0.7*vnoise((0.8*x+0.6*y)/980,(0.8*y-0.6*x)/900,9505)+0.3*vnoise(x/260,y/240,9509))+7*(vnoise(x/31,y/28,9508)-0.5)
}
const ICW=21,ICCORD=0.13;      // um from an edge within which the glands take notice of it, and the share of lobules that grow in cords
// How far apart the glands lie, 0 to 1. It drifts across the tumor, and only a little of it belongs to the lobule.
function iccLoose(x,y,I,J){
  const u=0.8*x+0.6*y+260*wave(x/700+5,y/640),v=0.8*y-0.6*x+260*wave(y/660+13,x/720);
  return c01(0.42+1.5*(0.50*vnoise(u/1900,v/1750,9526)+0.24*vnoise(v/610,u/570,9527)+0.26*h2(J,I,9507)-0.5))
}
// The share of a lobule that is epithelium
function iccShare(loose,cords){return cords?0.40:0.80-0.73*loose+0.15*loose*loose}
// mid: how far in the middle. edge: um to whatever closes the glands, which is the edge of the tumor, trapped hepatocytes or the band. All change slowly.
function iccNet(x,y,mid,edge,I,J){
  let e;icL=-99;
  if(h2(I,J,9506)<ICCORD){
    // Cords follow the seams of a net. Where it is broken they end in rounded tips. Small ductules lie between them.
    const X=x+38*wave(x/96,y/90)+15*wave(y/37+5,x/39),Y=y+38*wave(y/92+13,x/98)+15*wave(x/36+31,y/38);
    unitBorder(X*0.93,Y*1.08,70,0.9,9511,16,1);
    e=sMin(mix(8.6,6.6,mid)*(0.82+0.42*vnoise(x/43,y/47,9513))-vB,64*(vnoise(x/57,y/52,9512)-0.35-0.30*mid),9);
    const S=74,i0=floor(x/S),j0=floor(y/S);let l=-99;
    for(let b=-1;b<=1;b++)for(let c=-1;c<=1;c++){
      const i=i0+c,j=j0+b;if(h2(i,j,9521)>=0.62-0.50*mid)continue;
      hepSeed(i,j,S,0.7,9522);const u=x-hepX,v=y-hepY,r=hyp(u,v);if(r>52)continue;
      const z=h2(j,i,9521),t=PI*h2(i,j,9523),k=1+0.7*h2(i,j,9524),U=(u*cos(t)+v*sin(t))/k,V=(v*cos(t)-u*sin(t))*sqrt(k),R=12+13*z*z,
        g=R*(1+0.42*(vnoise(1.4*U/(r+0.1)+i,1.4*V/(r+0.1)+j,9525)-0.5))-hyp(U,V);
      e=sMax(e,g,7);l=mx(l,g-8.6-1.5*z)}
    e=mn(e,edge);icL=mn(l,e-8);return icE=e}
  // Glands on a lattice, longer in one direction, with gaps of collagen between them. Here and there two or three have fused.
  const t=PI*h2(J,I,9506),k=1+0.62*h2(I,J,9507),c=cos(t),s=sin(t),S=39+14*h2(I,J,9509),X=(x*c+y*s)/k,Y=y*c-x*s;
  unitBorder(X+0.36*S*wave(X/S*0.9,Y/S*0.9)+0.15*S*wave(Y/S*2.1+9,X/S*2.1),Y+0.42*S*wave(Y/S*0.9+31,X/S*0.9)+0.18*S*wave(X/S*2.1+57,Y/S*2.1),S,0.92,9516,S*0.34,1);
  const i=vI,j=vJ,u=vDx,v=vDy,m=vBS/hyp(vNx/k,vNy),loose=iccLoose(x,y,I,J),n=vnoise(x/52,y/48,9512),
    gap=mix((2.2+7.5*loose)*(0.5+n)-10*sstep(0.62,0.80,n)*(1-loose),9,mid)+3.2*(vnoise(x/13,y/12,9513)-0.5),q=h2(j,i,9518),z=h2(i,j,9518),a=TAU*h2(i,j,9519);
  // Some of the places are empty, most of them in the middle. Glands become small towards an edge, so that none is cut by it.
  e=(h2(i,j,9517)<mix(0.95-0.14*loose,0.24,mid)?m:-m)-gap-0.62*S*sstep(ICW,-3,edge);
  if(q>0.10){
    // Round lumens: one in the middle, or two or three with bridges of cells between them. In a small gland there is no room for one.
    const r=3.2+0.21*S*z*z+0.10*S*loose,l=q>0.86?3:q>0.62?2:1,f=l>1?0.15*S+0.55*r:0,o=l>1?0.72*r:r;let L=-99;
    for(let g=0;g<l;g++)L=mx(L,o*(1+0.25*(h2(i+g,j,9519)-0.5))-hyp(u-f*cos(a+g*TAU/l),v-f*sin(a+g*TAU/l)));
    icL=mn(L+1.3*speck(x/5,y/5.4),e-7.6)}
  return icE=e
}
// Hepatocytes caught at the edge. icH: um inside such an island.
function iccTrapped(x,y,D){return D>620?-99:83*(0.5+0.30*wave(x/31+7,y/28)+0.19*wave(y/14.5+3,x/15.5)+0.42*sstep(420,20,D)-0.94)-0.02*D+6*(vnoise(x/21,y/19,9532)-0.5)}
const ICT={id:2,size:21,net:36,seed:9541,nuc:3.6,ves:0.8,dens:1.6,room:(x,y)=>{const h=iccTrapped(x,y,massIn(x,y,'icca'));return mn(h,mx(trabecula(x,y,36,2.2,9542,1.7,0.4,0.6),4-h))}};
// um to whatever closes the glands around a place, and the glands there
function iccEdge(x,y,D){return mn(iccLobule(x,y),mn(D-3,-iccTrapped(x,y,D)-3))}
function iccField(x,y){const D=massIn(x,y,'icca'),w=iccEdge(x,y,D);return iccNet(x,y,iccMiddle(x,y),w,icI,icJ)}
let icN=null;
const ICS=7.4;
function iccOffer(i,j,A,p){
  hepSeed(i,j,ICS,0.66,9551);const X=hepX,Y=hepY,D=massIn(X,Y,'icca'),mid=iccMiddle(X,Y),w=iccEdge(X,Y,D),I=icI,J=icJ;
  // Near one of these edges it is asked for again at each place.
  const at=(P,Q)=>iccNet(P,Q,mid,w>ICW+6?w:iccEdge(P,Q,D),I,J),e=at(X,Y),L0=icL;if(e<0.4||L0>-1.2)return;
  const r=2.9+1.3*h2(i,j,9552),z=h2(j,i,9552),u=at(X+3,Y)-at(X-3,Y),v=at(X,Y+3)-at(X,Y-3),l=hyp(u,v)+1e-6,t=atan2(v,u)+1.6*(h2(i,j,9553)-0.5),k=0.74+0.2*h2(j,i,9554),
    s=mx(0,0.95*r+1.1-e)-mx(0,L0+0.95*r+1.3),X1=X+s*u/l,Y1=Y+s*v/l;   // a step to the middle of the lining
  fitInside(X1,Y1,r,k,cos(t),sin(t),(P,Q)=>at(P,Q)>0.7&&icL<-0.9,3.6,2.3);if(!fitR)return;
  A[p+3]=fitR;A[p+4]=X1+fitX;A[p+5]=Y1+fitY;A[p+6]=cos(t);A[p+7]=sin(t);A[p+8]=k;A[p+9]=z
}
// The share of places that hold a lymphocyte: clouds in the stroma, more of them at the edge
function iccLoad(x,y,D,mid){return (0.03+0.42*cloud(x,y,105,0.10))*mix(1,0.12,mid)*(0.7+0.9*sstep(500,60,D))}
function iccTumor(x,y,px,D){
  if(!hepBodies)hepTables();sheetTables();
  const mid=iccMiddle(x,y);
  if(px>=12){iccFar(x,y,px,mid,D);return}
  const h=iccTrapped(x,y,D);
  if(h>0){
    const b=mx(trabecula(x,y,36,2.2,9542,1.7,0.4,0.6),4-h),d=mn(b,h+2),w=sheetDraw(x,y,px,ICT,d,1.05,0.13);
    if(hepOpen<0.5)gLab=ICC+'trapped hepatocytes';
    oE+=mix(0.8,hepE+0.2*line(h-0.3,0.38,px+0.3)*det(px,0.6,1),w);oH+=mix(0.19,hepH,w);
    if(hepStain)sheetStain(x,y,px,d,w,40,(X,Y)=>mx(trabecula(X,Y,36,2.2,9542,1.7,0.4,0.6),4-iccTrapped(X,Y,massIn(X,Y,'icca'))));return}
  const band=iccLobule(x,y),e=iccNet(x,y,mid,mn(band,mn(D-3,-h-3)),icI,icJ),l=icL,e0=e,w=det(px,1.3,3.9),lab=ICC+(mid>0.5?'hyaline center':'tumor');
  if(e>0){
    gLab=ICC+'glands';
    const lum=aa(l,px)*(l>-3?1:0);
    let H=0.17,E=0.50+0.10*speck(x/2.2,y/2.4)*secFibre+0.16*line(e,0.5,px+0.2);
    if(w){
      if(!icN){icN=hepTable(256,11);retainGeometry('icca',()=>{icN=null})}
      H+=mix(0.38*stipple(x,y,px),epiNuclei(x,y,px,icN,ICS,iccOffer,1.7,0.55,0.55),w);E-=0.12*hepNuc*w}else{H+=0.38*stipple(x,y,px);hepNuc=0.3}
    oE+=mix(E,0.05,lum);oH+=mix(H,0.02,lum);if(lum>0.5)gLab=ICC+'lumen';
    if(hepStain)iccStain(x,y,px,1-lum);return}
  gLab=lab+(mid>0.5?'':' stroma');if(px<CELL_PX)cellEdge=true;
  const way=(X,Y,q)=>(q<0?18*exp(q/18)-18:0)+34*vnoise(X/58,Y/53,9561)+9*vnoise(X/21,Y/23,9563)+3.5*vnoise(X/11,Y/12,9562),f=(X,Y)=>{iccField(X,Y);return way(X,Y,icE)};
  const g=iccVessel(x,y),capillary=stK===1;if(stromaVenule(px,g,ICC))return;
  if(!capillary||g>-px){
    fibroF(x,y,px,mix(0.58,0.80,mid),way(x,y,e0),f,mix(1.45,0.7,mid),0.35,iccVessel);hepCollagen(1);
    roundCells(x,y,px,(X,Y)=>iccLoad(X,Y,massIn(X,Y,'icca'),iccMiddle(X,Y)),(X,Y)=>mn(iccFree(X,Y),iccVessel(X,Y)),9564)}
  if(capillary&&g<px){iccVessel(x,y);stromaCapillary(px,g,9566,ICC)}
}
// um of collagen between a place and the cords, the trapped hepatocytes and the edge
function iccFree(x,y){const d=massIn(x,y,'icca');return mn(mn(-iccField(x,y),-iccTrapped(x,y,d)),d)}
function iccVessel(x,y){return stromaVessel(x,y,9565,(X,Y)=>mix(0.75,0.40,iccMiddle(X,Y)),iccFree)}
// From farther off: the same lobules, bands, glands and trapped hepatocytes, each as the share of the pixel that it takes. The glands and the islands
// are looked up as long as a pixel can still show them. After that their average stands in, so that nothing appears or vanishes at one step of the zoom.
function iccFar(x,y,px,mid,D){
  gLab=mid>0.5?ICC+'hyaline center':'Intrahepatic cholangiocarcinoma';
  const h=iccTrapped(x,y,D),band=iccLobule(x,y),I=icI,J=icJ,edge=line(vBS,vBS-band+6,px),k=det(px,14,48);
  let t=mix(iccShare(iccLoose(x,y,I,J),h2(I,J,9506)<ICCORD),0.10,mid)*(1-0.9*edge),q=0.45*sstep(330,0,D);
  if(k>0){t=mix(t,aa(iccNet(x,y,mid,mn(band,mn(D-3,-h-3)),I,J),px),k);q=mix(q,aa(h,px),k)}
  const cells=0.42*(iccLoad(x,y,D,mid)-0.09)*(1-t)*det(px,14,90);
  oE+=mix(mix(mix(0.56,0.75,mid),0.46,t),0.80,q);oH+=mix(mix(mix(0.045,0.016,mid),0.46,t)+cells,0.19,q);if(px<230)oE+=0.12*lowGrain(x,y)*det(px,60,230);
  if(hepStain){const s=hepStain;oMarker=mix(s===1?0.92-0.72*t:s===2?0.30:s===6?mix(0.57,0.66,mx(0,k))*t:s===13?0.28*t:s===9?0.03:0.004,s===11?0.72:s===13?0.55:s===2?0.075:s===12?0.60:0.012,q)}
}
function iccStain(x,y,px,k){
  const s=hepStain,g=secDetail?0.10*secDetail*speck(x/1.7,y/1.8):0;
  oMarker=k*(s===6?(0.86+0.26*(vnoise(x/62,y/58,9581)-0.5)+g)*(1-0.35*hepNuc):s===13?albuminDots(x,y,px,0.12+0.75*sstep(0.30,0.62,vnoise(x/240,y/220,9582)),hepNuc):s===4?0.05:s===10||s===11?0.005:0)
}
