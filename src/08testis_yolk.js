// Broad areas of compact growth grade into anastomosing cords, then
// attenuated linings around larger spaces. At the scale of a few cells,
// thicken individual segments or interrupt them to connect adjacent spaces.
function yolkWeb(x,y,tone,solid,open){
  const u=x+9.1*sin(y/23)+7.9*cos((x+y)/23)+6.3*speck(x/29,y/37),
    v=y+14.1*cos(u/43)+7.6*speck(y/36,x/35);
  unitBorder(u,v,61.4,0.97,16260,29,1);
  const cords=1.26+11.8*tone+3.7*speck(x/41,y/51)-vBS+
    12.6*(vnoise(x/37,y/61,17311)-0.4)+8.84*speck(x/44,y/61)+4.2*speck(x/16,y/13);
  let edge=cords+solid*(15.8+7.8*speck(x/112,y/99));
  if(open){
    const a=x+29*sin(y/91)+12.6*speck(y/63,x/57),b=y+41*cos(a/88)+22*speck(x/74,y/84);
    unitBorder(a,b,226,0.98,17176,72,1);
    edge=mix(cords,0.51*cords+5.41+14.3*tone+16.4*speck(x/51,y/72)-vBS,open)
  }
  // Scattered small vacuoles between the more conspicuous spaces.
  voro(x+2.6*sin(y/11),y+1.9*cos(x/8),37,0.86,17184);
  const z=h2(vI,vJ,17185);
  return (z<0.43?sMin(edge,vF-2.7-z*(22-14*solid),3.3):edge)+1.6*(1-solid)*speck(x/6.7,y/5.3)
}
// Irregular vascular partitions within broader strands and cellular areas.
// Red cells keep to the middle of their narrow channels.
function yolkSeptum(x,y){
  unitBorder(x+30*sin(y/83)+11*cos(x/24),y+22*cos(x/76)+18*sin(y/42),202,0.98,17175,42,1);
  return vnoise(x/111,y/174,17177)
}
function yolkWay(x,y){
  wayOut=5.9*yolkSeptum(x,y)-1.36;
  return vNx<0||vNx===0&&vNy<0?-vB:vB
}
function yolkRed(x,y,i,j){const room=h2(i,j,17523)>0.86?0:0.93*redMid(x,y,yolkWay,2.2);return room<1.09?0:mn(2.63,room)}
function yolkSepta(x,y,px,edge,solid,label){
  const z=yolkSeptum(x,y),
    depth=sMin(edge-12.1,13.3*z+3.1*solid-8.3-vBS,6);
  if(depth<0)return -depth;
  if(vB<5.9*z-1.36&&depth>1.8){
    const w=det(px,2,6);
    blood(x,y,px);oR*=0.62;
    if(w){oR=mix(oR,1.71*redRow(x,y,px,6.6,0.63,17522,3.1,yolkRed),w);oE=mix(oE,0.13,w);oH=mix(oH,0.02,w)}
    gLab=label+'capillary'
  }else{
    fibro(x,y,px,0.378,17178);
    cellsN(x,y,px,15.2,0.41,2.51,1.83,0.31,17179);
    gLab=label+'delicate stroma'
  }
  return 0
}
function yolkSacField(x,y,px,room,sh,mixed=false){
  const fine=detL(px,1.42,6.4),
    region=0.76*vnoise(x/1390+y/3364,y/1358-x/4196,17173)+0.24*vnoise(x/429,y/354,17174),
    solid=sstep(0.517,0.726,region),open=sstep(0.389,0.186,region),tone=vnoise(x/302,y/268,16261),
    w=detL(px,4.1+4.8*open,29+33*open),afp=stainMode==='afp',label='Yolk sac tumor · ',
    signal=afp?(0.092+0.81*sstep(0.19,0.83,vnoise(x/127,y/113,16262))):0;
  gLab=label+(solid>0.62?'solid growth':'reticular growth');
  if(w){
    // A section across a Schiller–Duval body and its surrounding space.
    let space=room,lining=11;
    if(room>32){
      voro(x,y,818,0.9,16263);
      if(vF<139&&h2(vI,vJ,16264)<0.19&&cellInr(vI,vJ,818,0.9,16263)>136&&
        (!mixed||mixedSide(x-vDx,y-vDy)>1000)){
        const q=h2(vI,vJ,16265),c=cos(TAU*q),s=sin(TAU*q),
          a=vDx*c+vDy*s,b=vDy*c-vDx*s,
          r=hyp(a,1.09*b)+7.9*cos(atan2(b,a)*4)+4.27*sin(b/14)+6.65*speck(x/41,y/52);
        if(room>880||sdf(sh,(x-vDx)/1000,(y-vDy)/1000)< -0.62){
          space=mn(space,r-104);lining=4;
          if(space<0)yolkBody(x,y,px,a,b,r,label,signal,fine)
        }
      }
    }
    if(space>=0){
      const edge=sMax(yolkWeb(x,y,tone,solid,open),lining-space,8),
        tissue=edge<0?0:yolkSepta(x,y,px,edge,solid,label);
      if(edge<0){
        gLab=label+(open>0.64?'cystic space':'microcyst');
        oH=0.016;oE=0.041+0.065*tone;
        if(px<4)oE+=0.054*speck(x/5.1,y/6);
        // Occasional erythrocytes collect in the irregular spaces.
        const leak=sstep(0.806,0.986,vnoise(x/47,y/57,17180));
        if(leak)oR=mix(0.33,fine?1.14*rbcM(x,y,px,17181,0.48):0,fine)*leak
      }else if(tissue){
        if(fine){
          unitBorder(x+0.76*sin(y/12)+1.86*speck(x/27,y/17),
            y+0.88*cos(x/11)+1.72*speck(y/21,x/32),12.43,0.71,16266);
          const i=vI,j=vJ,dx=vDx,dy=vDy,z=h2(i,j,16267),q=h2(i,j,16268),
            rad=mn(4.12+1.14*z+0.44*solid,1.11*cellInr(i,j,12.43,0.71,16266)),b=vB,
            full=edge>21||space<9||yolkWeb(x-dx,y-dy,vnoise((x-dx)/302,(y-dy)/268,16261),solid,open)>rad*0.31,
            globule=full&&z<0.028&&rad>2.88,
            clear=sstep(0.23,2.81,mn(tissue,edge)),grain=secFibre*speck(x/1.42,y/1.49),
            hn=globule?0:full&&q>0.061?nucl(dx+0.51*sin(dy*0.7),dy+0.32*cos(dx),rad,
              rad*(0.61+0.37*q),cos(PI*z),sin(PI*z),px,2.27,0.45+0.46*q):0,
            mask=hn?clear*nM:0,
            glob=globule?aa(rad*(0.71+0.5*q)-hyp(dx,dy),px)*clear:0;
          oH=0.12+0.052*solid+0.109*grain+hn*clear;
          oE=0.193+0.175*tone+0.089*z+0.195*grain+0.962*glob+
             0.094*line(mn(edge,b),0.68,px)-0.206*sstep(0.27,0.77,speck(x/3.1,y/3.2))*secDetail;
          if(glob>0.46)gLab=label+'hyaline globule';
          if(afp)oMarker=c01(signal*(0.52+0.79*z+0.32*grain)*(1-0.84*mask)+0.49*glob)
        }
        if(fine<1){
          oE=mix(0.236+0.149*tone,oE,fine);oH=mix(0.336+0.114*solid,oH,fine)-0.17*fine*(1-fine);
          if(afp)oMarker=mix(signal*0.664,oMarker,fine)
        }
      }
    }
  }
  if(w<1){
    const frac=0.33+0.41*tone+0.353*solid-0.248*open;
    oE=mix(0.066+frac*(0.151+0.146*tone),oE,w);
    oH=mix(0.025+frac*(0.301+0.106*solid),oH,w);
    oY=mix(0.018,oY,w);oR=mix(0.016+0.026*solid,oR,w);
    if(afp)oMarker=mix(signal*0.69*frac,oMarker,w)
  }
  if(px>2&&px<390)oH+=0.072*(1-fine)*lowGrain(x,y)
}
function yolkBody(x,y,px,a,b,r,label,signal,fine){
  const u=a-14,v=(b+11)*0.91,th=atan2(v,u),
    rr=hyp(u,v)-5.3*sin(3*th)-3.6*cos(5*th+0.45)+3.8*speck(x/23,y/31),
    tuft=sstep(0.26,0.78,vnoise(x/31,y/33,17182)),
    inner=rr<48+9*tuft;
  if(rr<27){
    const dx=0.79*(u-1),dy=1.32*(v+3)+1.63*sin(u/4),t=hyp(dx,dy);
    if(t<15.5){
      vesselRing(x,y,px,dx,dy,t,15.5,3.1,16271);
      gLab=label+'central vessel'
    }else{
      fibro(x,y,px,0.47,16272);cellsN(x,y,px,12.6,0.57,2.58,1.84,0.28,16273);
      gLab=label+'fibrovascular core'
    }
  }else if(!inner&&r<92-8*tuft){
    gLab=label+'perivascular space';oE=0.045+0.034*speck(x/2,y/2);oH=0.013
  }else{
    const d=inner?rr-39:r-97,theta=inner?th:atan2(b,a),
      n=ringN(theta,inner?40:97,d,0,inner?24:56,inner?5.75:3.91,3.73,px,2.33,0.71,16274),
      m=n?nM:0,
      coverage=sstep(0.27,0.66,tuft),
      extra=coverage?ringN(theta,inner?49:89,d,inner?10:-8,inner?28:53,3.67,3.22,px,2.18,0.53,17183):0,
      mask=mx(m,extra?nM*coverage:0);
    oE=0.303+0.15*secFibre*speck(x/2,y/2);
    oH=mix(0.31,0.106+mx(n,extra*coverage),fine);
    if(signal)oMarker=(0.39+0.54*signal)*(1-0.84*mix(0.22,mask,fine));
    gLab=label+(inner?'Schiller–Duval body':'outer lining')
  }
}
