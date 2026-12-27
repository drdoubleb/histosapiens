// Desmoplastic/nodular medulloblastoma in the right cerebellar hemisphere.
// The displaced folia follow this mass just as they do the cyst in VHL.
function addNodularMedulloblastoma(cb){
  const outline=[[-44.33,124.76],[-43.6,123.01],[-42.11,122.3],[-40.97,121.48],
    [-38.71,121.36],[-37.32,121.96],[-35.34,122.04],[-33.21,123.14],[-32.2,125.07],
    [-32.46,126.86],[-32.41,128.21],[-33.86,129.57],[-36.54,130.76],[-38.01,130.55],
    [-40.1,131.04],[-42.14,130.27],[-42.75,129.19],[-44.01,128.26],[-44.55,126.58]];
  NEW(add('Cerebellum',mkShape(crSpline(outline,true,0.32),2,0.15),1.7,dnMass,
    {path:'dnmb',cb,tcl:o=>{if(!o.pia)displaceFolia(o)}}))
}
const DNMB='Nodular medulloblastoma · ';
// Positive inside a pale island. Keep intervening cellular bands even
// where the centres lie close together. Both stains use the same contour.
function dnIsland(x,y){
  const a=0.8*x+0.6*y,b=0.8*y-0.6*x;
  voro2(a+106*vnoise(a/400,b/240,9720),b+117*vnoise(a/282,b/406,9721),414,0.91,9722);
  const r=69+143*h2(vI,vJ,9723);
  return sMin(r-hyp(vDx*1.18,vDy*0.91),0.5*(vF2-vF)-37,62)
}
// Silver outlines small groups and single cells in the internodular
// compartment. Two differently oriented sets of wavy fibres intersect.
function dnReticulin(x,y,px){
  const w=det(px,0.68,6);
  if(!w)return 0.18;
  const u=x+12*vnoise(x/23,y/21,9724)+2.7*vnoise(x/6,y/7,9725),
    v=y+16*vnoise(x/28,y/23,9726)+2.1*vnoise(x/8,y/5,9727);
  voroB(u,v,19,0.92,9728,2);
  const coarse=line(vB,0.59,px+0.12);
  voroB(0.6*u+0.8*v,0.8*u-0.6*v,12,0.84,9729,1.5);
  const fine=line(vB,0.35,px+0.12);
  return mix(0.18,mx(coarse,0.83*fine)*sstep(2.1,0.47,oH),w)
}
function dnMass(x,y,px,d,o){
  if(d>=0){cerebellum(x,y,px,-1,o);return}
  const depth=-1000*d,level=mn(dnIsland(x,y),depth-105),
    pale=sstep(-14,17,level),cells=det(px,1,6),w=det(px,3,14);
  gLab=pale>0.5?DNMB+'pale nodule':DNMB+'internodular tumor';
  // Reserve a space for each capillary before accepting a nucleus.
  let dx=0,dy=0,room=0,amount=1;
  if(w&&depth>14){
    voro(x,y,117,0.65,9730);
    dx=vDx;dy=vDy;
    const r=3.35+3.9*h2(vI,vJ,9731);
    if(vF<r+16&&h2(vI,vJ,9732)<0.75&&
        (depth>60||sdf(o.sh,(x-dx)/1000,(y-dy)/1000)<-0.036)){
      room=r+7;
      if(vF<r+3.5){
        medVessel(dx,dy,vF,r,hi(vI,vJ,9733),px,1);
        gLab=DNMB+'capillary';
        if(w===1)return;
        amount=1-w;oH*=w;oE*=w;oR*=w
      }
    }
  }
  const tint=vnoise(x/68,y/72,9734)-0.5;
  let H=mix(0.58,0.259,pale)+0.098*tint,E=mix(0.295,0.365,pale);
  if(cells){
    // In a nodule the cells become round and more widely spaced.
    // Delicate neurites run through the intervening pink neuropil.
    const grain=det(px,0.45,3)*(0.11*speck(x/7,y+0.6*sin(x/4))+
      0.12*speck(y/10,x+0.9*sin(y/6))+0.094*speck(x/2,y/2));
    voro(x+4.7*sin(y/23),y+4.1*sin(x/31),7.41,0.64,9735);
    const i=vI,j=vJ,u=vDx,v=vDy,z=h2(i,j,9736),q=h2(i,j,9737),
      mat=abs(level)<26?sstep(-14,17,mn(dnIsland(x-u,y-v),
        depth>130?1000:-1000*sdf(o.sh,(x-u)/1000,(y-v)/1000)-105)):pale;
    let h=0;
    if(h2(i,j,9738)<0.99-0.43*mat&&(!room||hyp(dx-u,dy-v)>room)&&
        (depth>16||sdf(o.sh,(x-u)/1000,(y-v)/1000)<-0.005)){
      const angle=PI*h2(i,j,9739),a=u*cos(angle)+v*sin(angle),b=v*cos(angle)-u*sin(angle),
        rad=mn(cellInr(i,j,7.41,0.64,9735),3.5+z);
      if(mat>0.5){
        h=nucl(a,b,rad*0.94,rad*0.87,1,0,px,1.71,0.56);
        if(nM>0.52)gLab=DNMB+'differentiating cell'
      }else if(q<0.008&&rad>3.2){
        unitBorder(x+4.7*sin(y/23),y+4.1*sin(x/31),7.41,0.64,9735);
        h=mitosis(a,b,mn(rad+0.4,4.1),h2(i,j,33925),px,2,vB);
        if(mitNear)gLab=DNMB+'mitotic figure'
      }else h=medNuc(a,b,px,rad,rad*(0.7+0.21*q),z,q)
    }
    H=mix(H,0.203-0.117*pale+0.098*tint+h,cells)-0.104*cells*(1-cells)-0.054*cells*sstep(0.4,1.45,px);
    E=mix(E,0.365+0.055*pale+grain-0.11*mn(1,h),cells)
  }
  oH+=amount*H;oE+=amount*E;oY+=amount*mix(0.042,0.013,pale)*(1-cells);
  if(stainMode==='reticulin'&&level<6)oMarker=amount*sstep(6,-12,level)*dnReticulin(x,y,px)
}
