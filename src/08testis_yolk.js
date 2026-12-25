// Irregular empty spaces separated by an attenuated reticulum, with
// thicker strands in cellular areas. Hyaline globules are interspersed.
function yolkWeb(x,y,tone){
  const u=x+9.1*sin(y/23)+7.9*cos((x+y)/23)+6.3*speck(x/29,y/37),
    v=y+14.1*cos(u/43)+7.6*speck(y/36,x/35);
  unitBorder(u,v,61.4,0.97,16260,29,1);
  return 1.26+11.8*tone+3.7*speck(x/41,y/51)-vBS
}
function yolkSacField(x,y,px,room,sh,mixed=false){
  const w=detL(px,4.1,29),fine=detL(px,1.42,6.4),
    tone=vnoise(x/302,y/268,16261),
    afp=stainMode==='afp',label='Yolk sac tumor · ',
    signal=afp?(0.092+0.81*sstep(0.19,0.83,vnoise(x/127,y/113,16262))):0;
  gLab=label+'reticular growth';
  if(w){
    // A section across a Schiller–Duval body and its surrounding space.
    let space=room,lining=11;
    if(room>32){
      voro(x,y,818,0.9,16263);
      if(vF<139&&h2(vI,vJ,16264)<0.19&&cellInr(vI,vJ,818,0.9,16263)>136&&
        (!mixed||mixedSide(x-vDx,y-vDy)>1000)){
        const q=h2(vI,vJ,16265),c=cos(TAU*q),s=sin(TAU*q),
          a=vDx*c+vDy*s,b=vDy*c-vDx*s,
          r=hyp(a,1.09*b)+4.9*cos(atan2(b,a)*4)+2.47*sin(b/14);
        if(room>880||sdf(sh,(x-vDx)/1000,(y-vDy)/1000)< -0.62){
          space=mn(space,r-104);lining=4;
          if(space<0)yolkBody(x,y,px,a,b,r,label,signal,fine)
        }
      }
    }
    if(space>=0){
      const edge=sMax(yolkWeb(x,y,tone),lining-space,8);
      if(edge<0){
        gLab=label+'microcyst';oH=0.016;oE=0.049+0.077*tone;
        if(px<4)oE+=0.056*speck(x/5.1,y/6)
      }else{
        if(fine){
          unitBorder(x+0.76*sin(y/12),y+0.88*cos(x/11),12.43,0.71,16266);
          const i=vI,j=vJ,dx=vDx,dy=vDy,z=h2(i,j,16267),q=h2(i,j,16268),
            rad=mn(3.41+1.08*z,cellInr(i,j,12.43,0.71,16266)-0.11),b=vB,
            full=edge>21||space<9||yolkWeb(x-dx,y-dy,vnoise((x-dx)/302,(y-dy)/268,16261))>rad*0.56,
            globule=full&&z<0.028&&rad>2.88,
            clear=sstep(0.28,3.05,edge),grain=secFibre*speck(x/1.42,y/1.49),
            hn=globule?0:full&&q>0.12?nucl(dx,dy,rad,rad*(0.65+0.31*q),cos(PI*z),sin(PI*z),px,2.19,0.42+0.51*q):0,
            mask=hn?clear*nM:0,
            glob=globule?aa(rad+0.19-hyp(dx,dy),px)*clear:0;
          oH=0.087+hn*clear;
          oE=0.253+0.14*tone+0.087*z+0.124*grain+0.891*glob+
             0.13*line(mn(edge,b),0.68,px)-0.24*sstep(0.51,0.89,speck(x/3.1,y/3.2))*secDetail;
          if(glob>0.46)gLab=label+'hyaline globule';
          if(afp)oMarker=c01(signal*(0.52+0.79*z+0.32*grain)*(1-0.84*mask)+0.49*glob)
        }
        if(fine<1){
          oE=mix(0.301+0.137*tone,oE,fine);oH=mix(0.236,oH,fine)-0.152*fine*(1-fine);
          if(afp)oMarker=mix(signal*0.664,oMarker,fine)
        }
      }
    }
  }
  if(w<1){
    oE=mix(0.121+0.253*tone,oE,w);oH=mix(0.075+0.144*tone,oH,w);oY=mix(0.021,oY,w);
    if(afp)oMarker=mix(signal*(0.21+0.43*tone),oMarker,w)
  }
  if(px>2&&px<390)oH+=0.072*(1-fine)*lowGrain(x,y)
}
function yolkBody(x,y,px,a,b,r,label,signal,fine){
  const u=a-14,v=(b+11)*0.91,th=atan2(v,u),
    rr=hyp(u,v)-4.7*sin(3*th)-2.4*cos(5*th+0.45),
    inner=rr<50;
  if(rr<30){
    const t=hyp(u-1,v+3);
    if(t<15.5){
      vesselRing(x,y,px,u-1,v+3,t,15.5,3.1,16271);
      gLab=label+'central vessel'
    }else{
      fibro(x,y,px,0.47,16272);cellsN(x,y,px,12.6,0.57,2.58,1.84,0.28,16273);
      gLab=label+'fibrovascular core'
    }
  }else if(!inner&&r<91){
    gLab=label+'perivascular space';oE=0.045+0.034*speck(x/2,y/2);oH=0.013
  }else{
    const d=inner?rr-40:r-97,
      n=ringN(inner?th:atan2(b,a),inner?40:97,d,0,inner?24:56,inner?5.92:3.45,3.73,px,2.21,0.71,16274);
    oE=0.342+0.11*secFibre*speck(x/2,y/2);
    oH=mix(0.31,0.059+n,fine);
    if(signal)oMarker=(0.39+0.54*signal)*(1-0.84*mix(0.22,n?nM:0,fine));
    gLab=label+(inner?'Schiller–Duval body':'outer lining')
  }
}
