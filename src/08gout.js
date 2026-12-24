// Tophaceous gout in the medial recess of the left knee. A narrow
// breach below a lip of cortex opens into a much wider erosion.
const goutLabel='Gout · ';
function addGout(K){
  NEW(add('Knee joint',EL(69.5,1254.9,6.4,7.2,0,1),0,goutKnee,{K,path:'gout'}))
}
function goutDepth(x,y,wall){
  const u=x-69000,v=y-1255050;
  let d=2400-hyp(u-696,0.83*(v+246));
  d=sMax(d,1590-hyp(u-2830,(v+733)*0.82),439);
  d=sMax(d,1190-hyp(u-166,(v-2098)*1.15),287);
  d=sMax(d,1320-hyp(u+495,(v+2289)*1.05),329);
  d=sMax(d,1570-hyp((u+1948)*1.1,(v-41)*0.77),520);
  d=sMax(d,682-hyp(u+2375,(v-1620)*0.88),303);
  // Only the large tophus displaces the opposite synovial wall. The
  // smaller nodule lies within the fat pad below the recess.
  if(!wall)d=sMax(d,531-hyp(u+2829,(v-3666)*0.81),189);
  d+=198*speck(x/701,y/670)+66*speck(x/185,y/211);
  return wall?d:d+21*speck(x/61,y/51)+7*speck(x/19,y/14)
}
// An irregular fibrous partition separates adjacent lobules. A looser
// cellular corona surrounds each deposit of monosodium urate.
function goutCore(x,y,d){
  const u=x+348*speck(x/677,y/613)+94*speck(x/193,y/182),
    v=y+293*speck(y/645,x/711)+104*speck(y/187,x/195);
  voroB(u,v,945,0.97,14900,76);
  const gap=86+149*speck(x/272,y/329)+44*speck(y/108,x/95)
      +sstep(0,184,vBS)*207*(h2(vI,vJ,14921)-0.43),
    septum=sMin(vBS-gap,144+167*speck(x/113,y/162)+109*speck(x/178,y/187),31);
  return sMin(septum,d-118-79*speck(x/197,y/215),78)+20*speck(x/35,y/39)+6.6*speck(x/11,y/9)
}
// Interlocking sprays of straight, tapered needles. At high power,
// use each needle's own axis and position in both preparations.
// The signed reaction retains the direction relative to the slow axis.
function goutAxis(x,y){
  const a=speck(x/48,y/55)+0.61*speck(y/24,x/21),
    b=speck(y/37,x/45)+0.42*speck(x/18,y/23);
  return 0.5*atan2(b,a)
}
function goutUrate(x,y,px,load){
  const w=det(px,0.62,3.1),grain=0.13*speck(x/56,y/64)+0.089*speck(x/18,y/19),
    texture=0.36*speck(x/36,y/42)+0.22*speck(x/11,y/9);
  let cleft=0,axis=0;
  if(w){
    const q=x/5.3,b=y/5.3,ix=floor(q),iy=floor(b);
    for(let j=iy-1;j<=iy+1;j++)for(let i=ix-1;i<=ix+1;i++){
      const h=hi(i,j,14902),dx=(q-i-0.16-0.68*(h&255)/255)*5.3,
        dy=(b-j-0.16-0.68*((h>>>8)&255)/255)*5.3,
        len=1.95+4.14*((h>>>16)&255)/255;
      if(dx*dx+dy*dy>(len+0.61*px)*(len+0.61*px))continue;
      const a=Math.round(64*goutAxis(x-dx,y-dy)/PI+0.054*((h>>>24)-128))&63,
        c=redAngles[a+32],s=redAngles[a],u=abs(dx*c+dy*s),v=abs(dx*s-dy*c),
        r=(0.16+0.35*h2(i,j,14903))*(1-0.84*sstep(0.57,1,u/len)),
        f=aa(len-u,px)*line(v,r,px+0.09);
      if(f>cleft){cleft=f;axis=c*c-s*s}
    }
  }
  const cover=mix(0.162,cleft,w)*c01(0.67+texture+0.33*speck(x/2.9,y/3.1)),
    fleck=w*(0.063*speck(x/1.4,y/1.4)+0.091*speck(x/6,y/4)),
    e=(0.313+grain+fleck)*(1-cover),h=(0.115-grain*0.38+0.48*fleck)*(1-cover);
  oE=mix(oE,e,load);oH=mix(oH,h,load);oR*=1-load;
  if(stainMode==='urate'){
    const hint=0.156*cos(2*goutAxis(x,y))*(1+0.47*speck(x/4,y/3))+0.152*speck(x/1.94,y/2.1);
    oMarker=load*mix(hint,cleft*axis*c01(0.94+0.29*texture+0.13*speck(x/1.7,y/1.85)),w)
  }
  if(load>0.5)gLab=goutLabel+'urate deposit'
}
// Simulated preserved tissue with a first-order red compensator.
// Positive marker values are yellow, negative values are blue.
// The crystal type determines the sign at a given orientation.
function crystalColor(){
  const m=oMarker,t=abs(m),d=exp(-0.24*oH-0.12*oE-0.16*oR-oK-0.13*oY);
  cR=mix(193*d,m>0?255:35,t);
  cG=mix(42*d,m>0?235:208,t);
  cB=mix(115*d,m>0?87:255,t)
}
// Macrophages and foreign body giant cells face the crystal deposits.
// Lymphocytes and small vessels lie farther back in fibrous septa.
function goutCorona(x,y,px,core,d){
  const w=det(px,1.15,5.9),patch=speck(x/88,y/95),cellular=sstep(-143,-32,core+39*patch),
    f=sstep(-0.07,0.72,speck(x/153,y/138)+0.53*patch)*(1-cellular),
    fib=0.61-0.21*cellular-0.22*f+0.11*patch;
  let h=0,e=fib;
  gLab=goutLabel+(cellular>0.56?'histiocytes':'fibrous septum');
  if(w){
    voro(x,y,11.6,0.74,14905);
    const i=vI,j=vJ,dx=vDx,dy=vDy,dist=vF,cx=x-dx,cy=y-dy,
      z=h2(i,j,14906),r=mn(4.53,cellInr(i,j,11.6,0.74,14905)),
      lim=0.5+0.51*cellular+0.48*f;
    // Choose the nucleus and check its clearance at the cell centre.
    if(r>2.1&&z<lim+0.12&&(d>20||goutDepth(cx,cy)>r)
      &&(core< -125||!goutCell(cx,cy)||goutEdge(cx,cy)< -r)){
      const b=1.35+1.19*cellular+0.41*h2(i,j,14909),
        lymph=z<0.05+0.56*sstep(0.05,0.79,speck(cx/153,cy/138)+0.53*speck(cx/88,cy/95)),
        a=4.92*vnoise(cx/84,cy/67,14908)+1.43*(h2(i,j,14907)-0.5),
        u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a);
      h=lymph?nucl(u,v,mn(r,3.38),mn(r,3.03),1,0,px,2.56,0.18):
        nucl(u,v+cellular*(z-0.4)*0.12*(u*u-4),r,mn(b,r),1,0,px,1.85+0.31*z,0.38+0.24*cellular);
      h*=sstep(lim+0.12,lim-0.09,z);
      e+=0.1*(z-0.5)*sstep(6,2,dist)-0.09*lymph*aa(4-dist,px)
    }
    e+=0.15*speck(x/6,y/6)+0.06*speck(y/2,x/2)
  }
  oH=0.044+mix(0.068+0.125*cellular+0.182*f,h,w)-0.05*w*(1-w);
  oE=mix(fib,e,w);
  if(core< -53&&w&&d>14){
    voro(x,y,105,0.91,14910);
    if(vF<7.3&&h2(vI,vJ,14911)<0.4){
      const r=aa(6.8-vF,px)*w,b=aa(5.3-vF,px);
      oH=mix(oH,0.51*(1-b),r);oE=mix(oE,0.34-0.28*b,r);oR=1.28*r*b*rbcM(x,y,px,14912,0.78);
      if(r>0.5)gLab=goutLabel+'capillary'
    }
  }
}
// Place intact giant cells at the boundary of a deposit. The same
// shared cytoplasm contains several scattered oval nuclei.
let goutGX=0,goutGY=0,goutCa=0,goutSa=0,goutRatio=0,goutRadius=0;
function goutCell(x,y){
  voro(x,y,74,0.49,14913);
  if(vF>43||h2(vI,vJ,14914)>0.68)return false;
  const i=vI,j=vJ,cx=x-vDx,cy=y-vDy,r=mn(19+10*h2(i,j,14915),cellInr(i,j,74,0.49,14913)-5.5);
  if(vF>r+14||r<16)return false;
  const depth=goutCore(cx,cy,goutDepth(cx,cy));
  if(depth>9||depth< -40)return false;
  const a=PI*h2(i,j,14920);
  goutGX=cx;goutGY=cy;goutCa=cos(a);goutSa=sin(a);
  goutRadius=r;goutRatio=1.03+0.51*h2(i,j,14916);
  return true
}
function goutEdge(x,y){
  const dx=x-goutGX,dy=y-goutGY;
  return goutRadius-hyp(dx*goutCa+dy*goutSa,(dy*goutCa-dx*goutSa)*goutRatio)
    +2.88*speck(x/9,y/6)+1.31*speck(y/3,x/4)
}
function goutGiant(x,y,px){
  const edge=goutEdge(x,y);
  if(edge< -px-1)return;
  const w=det(px,1.16,5.9),c=aa(edge,px+1.1)*detL(px,5.9,29);
  let h=0;
  if(w){
    voro(x,y,8.75,0.53,14917);
    const r=mn(3.48,cellInr(vI,vJ,8.75,0.53,14917)),t=h2(vI,vJ,14918);
    if(goutEdge(x-vDx,y-vDy)>5.1&&t<0.83){
      const angle=4.93*h2(vI,vJ,14919);
      h=nucl(vDx,vDy,r,mn(r,2.78),cos(angle),sin(angle),px,2.03+0.41*t,0.51)
    }
  }
  oH=mix(oH,0.048+mix(0.157,h,w),c);
  oE=mix(oE,0.68+0.16*speck(x/9,y/12)+0.106*w*speck(x/2,y/3),c);
  oR*=1-c;oMarker*=1-c;
  if(c>0.5)gLab=goutLabel+'giant cell'
}
function goutKnee(x,y,px,dist,o){
  if(px>=390)return false;
  const d=goutDepth(x,y);
  if(d< -780)return false;
  const fem=o.K.dF(x/1000,y/1000);
  if(d<0){
    if(fem<=0)return false;
    // Keep marrow fat whole beside the outer face of the reactive rim.
    if(d< -126){
      voro(x,y,78,0.9,36);
      const cx=x-vDx,cy=y-vDy,thick=381+173*speck(cx/421,cy/363)+77*speck(cx/149,cy/173);
      if(-goutDepth(cx,cy)>thick)return false
    }
    gOrg='Femur';boneM(x,y,px,0.07-d/1000,1.15);
    const f=sstep(9,73,-d);
    oH=mix(0.084,oH,f);oR*=f;oE=mix(1.12+0.052*speck(x/8,y/6),oE,f);
    gLab=goutLabel+'erosion margin';return
  }
  if(fem<0&&d<38&&y<1257900){
    synovium(x,y,px,0.026*d/38);
    gLab=goutLabel+'synovium';return
  }
  const core=goutCore(x,y,d),t=sstep(-9,8,core);
  if(t<1)goutCorona(x,y,px,core,d);
  if(t)goutUrate(x,y,px,t);
  if(core> -118&&core<89&&px<29&&goutCell(x,y))goutGiant(x,y,px);
  if(px>42)gLab=goutLabel+'tophus'
}
