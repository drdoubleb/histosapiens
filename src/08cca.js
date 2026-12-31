// ===== intrahepatic cholangiocarcinoma, small duct type =====
// Winding, joining cords and small tubules of cuboidal cells in collagen. They are close together at the growing edge, where hepatocytes are caught
// between them, and sparse in the hyaline middle.
const ICC='Intrahepatic cholangiocarcinoma · ';
//   icE: um inside the epithelium, negative in the stroma     icL: um inside a lumen
let icE=0,icL=0;
function iccMiddle(x,y){return sstep(4500,7000,hmDepth(x,y)+620*wave(x/640+3,y/590)+330*wave(y/255+8,x/270)+150*wave(x/98,y/104+5))}
function iccField(x,y){return iccNet(x,y,iccMiddle(x,y),vnoise(x/780,y/730,9503))}
function iccNet(x,y,mid,p){ // mid: how far in the middle, p: how crowded the cords are. Both change slowly.
  const X=x+38*wave(x/96,y/90)+15*wave(y/37+5,x/39),Y=y+38*wave(y/92+13,x/98)+15*wave(x/36+31,y/38);
  // The cords follow the seams of a net. Where it is broken they end in rounded tips.
  unitBorder(X*0.93,Y*1.08,70,0.9,9511,16,1);
  let e=sMin(mix(8.6,6.6,mid)*(0.82+0.42*vnoise(x/43,y/47,9513))-vB,64*(vnoise(x/57,y/52,9512)-0.35-0.30*mid+0.12*(p-0.5)),9);
  // Small tubules between them
  const S=74,i0=floor(x/S),j0=floor(y/S);icL=-99;
  for(let b=-1;b<=1;b++)for(let c=-1;c<=1;c++){
    const i=i0+c,j=j0+b;if(h2(i,j,9521)>=0.62-0.50*mid)continue;
    hepSeed(i,j,S,0.7,9522);const u=x-hepX,v=y-hepY,r=hyp(u,v);if(r>52)continue;
    const z=h2(j,i,9521),t=PI*h2(i,j,9523),k=1+0.7*h2(i,j,9524),U=(u*cos(t)+v*sin(t))/k,V=(v*cos(t)-u*sin(t))*sqrt(k),R=12+13*z*z,
      g=R*(1+0.42*(vnoise(1.4*u/(r+0.1)+i,1.4*v/(r+0.1)+j,9525)-0.5))-hyp(U,V);
    e=sMax(e,g,7);icL=mx(icL,g-8.6-1.5*z)}
  return icE=e
}
// Hepatocytes caught at the edge. icH: um inside such an island.
function iccTrapped(x,y,D){return D>620?-99:83*(0.5+0.30*wave(x/31+7,y/28)+0.19*wave(y/14.5+3,x/15.5)+0.42*sstep(420,20,D)-0.94)-0.02*D+6*(vnoise(x/21,y/19,9532)-0.5)}
const ICT={id:2,size:21,seed:9541,nuc:3.6,ves:0.8,dens:1.6,room:(x,y)=>{const h=iccTrapped(x,y,massIn(x,y,'icca'));return mn(h,mx(trabecula(x,y,36,2.2,9542,1.7,0.4,0.6),4-h))}};
function iccSpace(x,y){return iccRoom(x,y,massIn(x,y,'icca'),iccMiddle(x,y),vnoise(x/780,y/730,9503))}
function iccRoom(x,y,D,mid,p){iccNet(x,y,mid,p);return mn(icE,mn(D-3,-iccTrapped(x,y,D)-3))}
let icN=null;
const ICS=7.4;
function iccOffer(i,j,A,p){
  hepSeed(i,j,ICS,0.66,9551);const X=hepX,Y=hepY,D=massIn(X,Y,'icca'),mid=iccMiddle(X,Y),q=vnoise(X/780,Y/730,9503),at=(P,Q)=>iccRoom(P,Q,D,mid,q),e=at(X,Y),L0=icL;if(e<0.4||L0>-1.2)return;
  const r=2.9+1.3*h2(i,j,9552),z=h2(j,i,9552),u=at(X+3,Y)-at(X-3,Y),v=at(X,Y+3)-at(X,Y-3),l=hyp(u,v)+1e-6,t=atan2(v,u)+1.6*(h2(i,j,9553)-0.5),k=0.74+0.2*h2(j,i,9554),
    s=mx(0,0.95*r+1.1-e)-mx(0,L0+0.95*r+1.3),X1=X+s*u/l,Y1=Y+s*v/l;   // a step to the middle of the lining
  fitInside(X1,Y1,r,k,cos(t),sin(t),(P,Q)=>at(P,Q)>0.7&&icL<-0.9,3.6,2.3);if(!fitR)return;
  A[p+3]=fitR;A[p+4]=X1+fitX;A[p+5]=Y1+fitY;A[p+6]=cos(t);A[p+7]=sin(t);A[p+8]=k;A[p+9]=z
}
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
  const e=mn(iccNet(x,y,mid,vnoise(x/780,y/730,9503)),mn(D-3,-h-3)),l=icL,e0=icE,w=det(px,1.3,3.9),lab=ICC+(mid>0.5?'hyaline center':'tumor');
  if(e>0){
    gLab=ICC+'cords and tubules';
    const lum=aa(l,px)*(l>-3?1:0);
    let H=0.17,E=0.50+0.10*speck(x/2.2,y/2.4)*secFibre+0.16*line(e,0.5,px+0.2);
    if(w){
      if(!icN){icN=hepTable(192,11);retainGeometry('icca',()=>{icN=null})}
      H+=mix(0.38*stipple(x,y,px),epiNuclei(x,y,px,icN,ICS,iccOffer,1.7,0.55,0.55),w);E-=0.12*hepNuc*w}else{H+=0.38*stipple(x,y,px);hepNuc=0.3}
    oE+=mix(E,0.05,lum);oH+=mix(H,0.02,lum);if(lum>0.5)gLab=ICC+'lumen';
    if(hepStain)iccStain(x,y,px,1-lum);return}
  gLab=lab+(mid>0.5?'':' stroma');if(px<CELL_PX)cellEdge=true;
  const way=(X,Y,q)=>(q<0?18*exp(q/18)-18:0)+34*vnoise(X/58,Y/53,9561)+9*vnoise(X/21,Y/23,9563)+3.5*vnoise(X/11,Y/12,9562),f=(X,Y)=>{iccField(X,Y);return way(X,Y,icE)};
  const g=iccVessel(x,y),capillary=stK===1;if(stromaVenule(px,g,ICC))return;
  if(!capillary||g>-px){
    fibroF(x,y,px,mix(0.58,0.80,mid),way(x,y,e0),f,mix(1.45,0.7,mid),0.35,iccVessel);hepCollagen(1);
    roundCells(x,y,px,(X,Y)=>{const d=massIn(X,Y,'icca');return (0.03+0.42*cloud(X,Y,105,0.10))*mix(1,0.12,iccMiddle(X,Y))*(0.7+0.9*sstep(500,60,d))},(X,Y)=>mn(iccFree(X,Y),iccVessel(X,Y)),9564)}
  if(capillary&&g<px){iccVessel(x,y);stromaCapillary(px,g,9566,ICC)}
}
// um of collagen between a place and the cords, the trapped hepatocytes and the edge
function iccFree(x,y){const d=massIn(x,y,'icca');return mn(mn(-iccField(x,y),-iccTrapped(x,y,d)),d)}
function iccVessel(x,y){return stromaVessel(x,y,9565,(X,Y)=>mix(0.75,0.40,iccMiddle(X,Y)),iccFree)}
function iccFar(x,y,px,mid,D){
  gLab=mid>0.5?ICC+'hyaline center':'Intrahepatic cholangiocarcinoma';
  oE+=mix(0.515,0.72,mid);oH+=mix(0.212,0.052,mid)*(1+0.22*(vnoise(x/520,y/490,9571)-0.5));if(px<230)oE+=0.12*lowGrain(x,y)*det(px,60,230);
  if(hepStain){const s=hepStain,t=mix(0.295,0.07,mid);oMarker=s===1?0.92-t:s===2?0.30:s===6?0.95*t:s===13?0.55*t:s===9?0.03:0.004}
}
function iccStain(x,y,px,k){
  const s=hepStain,g=secDetail?0.10*secDetail*speck(x/1.7,y/1.8):0;
  oMarker=k*(s===6?(0.86+0.26*(vnoise(x/62,y/58,9581)-0.5)+g)*(1-0.35*hepNuc):s===13?albuminDots(x,y,px,0.12+0.75*sstep(0.30,0.62,vnoise(x/240,y/220,9582)),hepNuc):s===4?0.05:s===10||s===11?0.005:0)
}
