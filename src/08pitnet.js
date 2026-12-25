// In the normal anterior lobe reticulin encloses groups of endocrine
// cells. The sinusoids and their fine silver-positive walls follow the
// same field as on H&E (pitCells). Fibres pass between adjacent acini.
function pitNetwork(x,y,px){
  const w=detL(px,1,9);
  if(!w)return 0.084;
  // Convert the local change in the sinusoid field to a distance.
  // A shallow gradient would otherwise fill the lumen with silver.
  const sn=abs(vnoise(x/46,y/46,466)-0.5),
    slope=hyp(vnoise((x+1)/46,y/46,466)-vnoise((x-1)/46,y/46,466),
      vnoise(x/46,(y+1)/46,466)-vnoise(x/46,(y-1)/46,466))*0.5,
    u=x+19*vnoise(x/38,y/53,14700)+3*vnoise(x/5,y/8,14701),
    v=y+21*vnoise(x/52,y/45,14702)+3*vnoise(x/8,y/5,14703);
  unitBorder(u,v,71,0.88,14704,13,1);
  const thickness=0.72+0.89*vnoise(x/23,y/21,14705),
    wall=line(abs(sn-0.039)/mx(0.0012,slope),0.65*thickness,px),
    net=line(abs(vBS),thickness,px)*sstep(0.03,0.065,sn);
  return mix(0.084,mx(wall,net)*0.94,w)
}

const PITNET='PitNET · ';
function pitGap(x,y){
  const a=x+15600,b=y-112080;
  return hyp(a+0.1*b,0.894*b)-1660+129*(vnoise(x/723,y/679,14706)-0.5)+19*(vnoise(x/102,y/97,14707)-0.5)
}
function pitNodule(x,y,px,o,s){
  const gap=pitGap(x,y);
  if(gap>465)return false;
  if(gap>=0){
    // Follow displaced acini through the compressed rim. Return to their
    // original positions before the intermediate lobe or outer capsule.
    const k=0.137*sstep(465,0,gap)*sstep(-560,-840,s),
      u=x-k*(x+15600),v=y-k*(y-112080);
    if(stainMode==='reticulin')oMarker=pitNetwork(u,v,px);
    pitLobe(u,v,px,o,s,false);
    if(gLab==='Lactotroph')gLab=PITNET+'residual lactotroph';
    else if(gap<165&&gLab!=='Sinusoid')gLab=PITNET+'compressed anterior lobe';
    return true
  }
  // Narrow, discontinuous pseudocapsule at the pushing margin.
  const rim=58*vnoise(x/320,y/297,14708)-10;
  if(-gap<rim){
    fibro(x,y,px,0.6,14709);
    if(stainMode==='reticulin')oMarker=0.067+0.82*line(abs(gap+rim*0.46),0.92,px);
    gLab=PITNET+'fibrous interface';
    return true
  }
  pitSheet(x,y,px,-gap-mx(rim,0));
  return true
}
// A delicate branching vascular network breaks up sheets of rather
// uniform cells. Silver persists along vessels inside the tumor.
function pitVessel(x,y){
  return 109*abs(vnoise(x/89,y/99,14710)+0.29*(vnoise(x/44,y/37,14718)-0.5)-0.5)-1.31-2.42*vnoise(x/176,y/133,14711)
}
// Weak granular cytoplasmic prolactin varies between cells. A section
// through the Golgi region adds a much darker, often broken polar focus.
function pitProlactin(x,y,px,r,n,tone){
  if(n>=1)return 0;
  const depth=h2(vI,vJ,15020),
    patch=secFibre*speck(x*0.37+y*0.19,y*0.37-x*0.19),
    grain=det(px,0.44,1.72)*speck(1.31*x-0.74*y,0.74*x+1.31*y),
    // Soften the change in uptake where adjacent cell profiles meet.
    edge=sstep(0,1.4,vB),
    uptake=0.33*h2(vI,vJ,15025)+0.105*depth,
    cyto=mn(0.40,mx(0,mix(0.145,uptake,edge)+0.14*tone+0.13*patch+0.13*grain));
  if(depth<0.12||r<1.94)return (1-n)*cyto;
  const a=TAU*h2(vI,vJ,15021),u=vDx*cos(a)+vDy*sin(a),v=vDy*cos(a)-vDx*sin(a);
  if(u< -1.5||abs(v)>7)return (1-n)*cyto;
  const size=h2(vI,vJ,15022),width=1.21+0.66*size,
    t=(u-r-0.89+0.128*v*v)/width,
    d=(1-hyp(t,v/(1.48+2.19*depth)))*width-0.62*patch+0.55*grain,
    spread=mix(cyto,0.42,0.59*edge*sstep(-2.85,0.5,d)),
    focus=aa(d,px+1.12)*(0.47+0.53*edge),
    peak=c01(0.61+0.47*size+0.17*tone-0.16*patch+0.38*grain);
  return (1-n)*mix(spread,mx(spread,peak),focus)
}
function pitSheet(x,y,px,depth){
  const w=det(px,1.65,6.4),a=detL(px,5,42),tone=vnoise(x/183,y/197,14712)-0.5,
    cga=stainMode==='chga',silver=stainMode==='reticulin',prl=stainMode==='prolactin',
    edge=a?pitVessel(x,y):20;
  gLab=PITNET+'sheets of tumor cells';
  if(edge<1.42){
    if(edge<0){
      gLab=PITNET+'sinusoid';oE=0.068;oH=0.014;
      oR=mix(0.2,w?rbcM(x,y,px,14713,0.51)*1.2:0,w)
    }else{
      gLab=PITNET+'capillary wall';oE=0.48;oH=0.09;
      if(w){
        voro(x,y,16,0.82,14714);
        oH+=nucl(vF,edge-0.7,5.4,1.04,1,0,px,1.86,0.19)*w
      }
    }
  }else{
    let e=0,h=0,m=0;
    if(w){
      unitBorder(x,y,10.22,0.69,14715);
      const z=h2(vI,vJ,14716),q=h2(vI,vJ,14717),r=mn(3.21+0.87*z,cellInr(vI,vJ,10.22,0.69,14715)-0.2);
      e=0.223+0.166*z+0.094*tone+0.084*line(vB,0.43,px)+0.1*speck(x/2,y/2);
      h=0.085+0.105*q;
      let n=0;
      if(r>1.94&&vF<r+px&&depth>vF+r&&pitVessel(x-vDx,y-vDy)>1.41+1.15*r){
        const b=PI*q;
        h+=nucl(vDx,vDy,r,r*(0.79+0.17*q),cos(b),sin(b),px,1.81+0.49*q,0.48);
        n=nM;h+=n*0.48*secFibre*speck(x,y);e*=1-0.61*n;
        if(n>0.5)gLab=PITNET+'tumor cell nucleus'
      }
      if(cga)m=chromogranin(x,y,px,0.91*n,0.25+0.52*z+0.31*tone);
      if(prl)m=pitProlactin(x,y,px,r,n,tone)
    }
    oE=mix(0.279+0.094*tone,e,w);oH=mix(0.413,h,w)-0.14*w*(1-w)-0.035*w*sstep(0.48,1.58,px);
    if(cga)oMarker=mix(0.33+0.21*tone,m,w);
    if(prl){
      oMarker=mix(0.208+0.086*tone,m,w);
      // The weaker cytoplasmic signal alone never identifies a Golgi focus.
      if(oMarker>0.48)gLab=PITNET+'Golgi staining'
    }
  }
  if(silver&&abs(edge-0.74)<px+2.8){
    const slope=hyp(pitVessel(x+1,y)-pitVessel(x-1,y),pitVessel(x,y+1)-pitVessel(x,y-1))*0.5;
    oMarker=(0.23+0.73*vnoise(x/30,y/33,14719))*line(abs(edge-0.74)/mx(0.14,slope),0.63,px)
  }
  if(a<1){
    oH=mix(0.374,oH,a);oE=mix(0.248+0.08*tone,oE,a);oR=mix(0.021,oR,a);
    if(cga||silver||prl)oMarker=mix(cga?0.29+0.19*tone:prl?0.181+0.075*tone:0.016,oMarker,a)
  }
}
