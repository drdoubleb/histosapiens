// Hereditary medullary thyroid carcinoma. The C-cell-rich upper and
// middle lobes contain four separate foci (centre and radii in µm).
const MTC='Medullary thyroid carcinoma · ';
const mtcFoci=[[-22400,264800,5000,6200],[-21200,278000,1690,1920],
  [22600,266000,3170,3980],[21100,255000,1390,1740]];
function mtcFocus(x,y){
  for(let i=x<0?0:2;i<(x<0?2:4);i++){
    const f=mtcFoci[i];
    if(abs(y-f[1])<f[3]+1500&&hyp(x-f[0],(y-f[1])*f[2]/f[3])<f[2]+1100)return f
  }
  return null
}
function mtcDepth(x,y,f){
  return f[2]-hyp(x-f[0],(y-f[1])*f[2]/f[3])+387*(vnoise(x/967,y/784,14900)-0.5)+
    127*(vnoise(x/217,y/243,14901)-0.5)
}
// Decide whether a whole native follicle survives at its original
// seed. Some are surrounded completely. The front insinuates itself
// into the interstitium without cutting through the remaining lining.
function mtcRoom(x,y,f){
  const depth=mtcDepth(x,y,f);
  if(depth>1290||depth< -495)return depth;
  if(secDetail)roundUnit(x,y,235,0.85,105,51);
  else unitBorder(x,y,235,0.85,105,51);
  const h=hi(vI,vJ,105),u=(vI+0.5+((h&65535)/65536-0.5)*0.85)*235,
    v=(vJ+0.5+((h>>>16)/65536-0.5)*0.85)*235,
    inr=cellInr(vI,vJ,235,0.85,105),ex=mx(0,vF-inr),wall=vBS-0.6*ex*ex/inr,
    keep=mtcDepth(u,v,f)< -56+928*h2(vI,vJ,14902)**7;
  if(keep)return mn(depth+45,-wall);
  let room=sMax(depth+45,wall-1,15);
  // Reach across the nearest side. The next follicle may survive even
  // when this one is lost. Leave a thin stromal cuff around it.
  if(vB<54&&room>0){
    const l=2*(vB+vNx*vDx+vNy*vDy),cx=u+l*vNx,cy=v+l*vNy,
      i=floor(cx/235),j=floor(cy/235);
    if(mtcDepth(cx,cy,f)< -56+928*h2(i,j,14902)**7){
      const r=cellInr(i,j,235,0.85,105),t=mx(0,hyp(x-cx,y-cy)-r);
      room=mn(room,vB+0.6*t*t/r)
    }
  }
  return room
}

// Native parafollicular cells are sparse. Use the basal part of
// existing profiles so their nuclei and the luminal lining stay put.
function mtcNative(x,y,px,i,j,k,ff,radial,nuc){
  if(abs(i)<71||abs(i)>119||j<1070||j>1190||radial>0.81||h2(k,i*31+j,14903)>0.018)return;
  const cover=sstep(1.05,0.92,hyp(1.9*(ff-0.5),1.71*(radial-0.29)));
  oMarker=cover*chromogranin(x,y,px,nuc,stainMode==='calcitonin'?0.84:0.72);
  if(px<5&&cover>0.5)gLab='Parafollicular C cell'
}
// In hyperplasia one or more basal rows build a crescent beneath the
// follicular cells. Neighbouring follicles vary in the arc involved.
function mtcCrescent(i,j,inr,th){
  if(abs(i)<74||abs(i)>118||j<1078||j>1185||inr<42)return 0;
  const t=h2(i,j,14904),p=vnoise(i/5.7,j/4.9,14905);
  if(t>0.064+0.62*sstep(0.32,0.89,p))return 0;
  const a=th-TAU*h2(i,j,14906),z=h2(i,j,14907);
  return mn(inr*0.39,13+22*z)*sstep(0.57-1.28*z,1-0.63*z,cos(a)+0.19*cos(3*a+4*t))
}
function mtcHyperplasia(x,y,px,i,j,inr){
  gLab='C-cell hyperplasia';
  const w=det(px,1.45,6.8);
  let n=0,m=0;
  if(w){
    voro(x,y,9.43,0.68,14908);
    if(vF<4.2+px){
      const u=vDx,v=vDy,q=h2(vI,vJ,14922),fit=cellInr(vI,vJ,9.43,0.68,14908);
      roundUnit(x-u,y-v,235,0.85,105,51);
      const ex=mx(0,vF-inr),dep=vBS-0.6*ex*ex/inr-3.7,
        lim=mtcCrescent(i,j,inr,atan2(vDy,vDx)),r=mn(mn(fit,2.96+0.73*q),mn(dep,lim-dep));
      if(vI===i&&vJ===j&&r>2.26){
        n=nucl(u,v,r,0.9*r,cos(q*PI),sin(q*PI),px,1.78+0.22*q,0.44);
        m=nM
      }
    }
  }
  oH=mix(0.337,0.125+n,w)-0.036*w*sstep(0.46,1.64,px);
  oE=mix(0.273,0.316+0.082*speck(x/2,y/2),w);oY=0.02*(1-w);
  if(stainMode==='calcitonin'||stainMode==='chga'){
    const ct=stainMode==='calcitonin',amount=(ct?0.76:0.69)+0.23*(vnoise(x/12,y/12,ct?14923:14924)-0.5);
    oMarker=mix(ct?0.626:0.57,chromogranin(x,y,px,m,amount),w)
  }
}

// Irregular groups and cords separated by fine vessels, fibrous septa
// and confluent pools of extracellular amyloid. The same outlines are
// used for H&E, both neuroendocrine markers and both Congo red views.
let mtcAmy=0,mtcCanal=0;
function mtcPattern(x,y,room){
  const a=vnoise(x/239,y/196,14909),b=vnoise(x/72,y/83,14910),
    c=vnoise(x/32,y/26,14911)-0.5;
  unitBorder(x+34*b+20*sin(y/79),y+16*c+17*sin(x/67),115,0.92,14912,29,1);
  const sept=vBS-3.8-19*(b-0.5)+7.7*c,edge=room-10-25*vnoise(x/310,y/219,14913);
  mtcCanal=mn(edge,2.8-vB+1.8*c-8*sstep(0.59,0.34,b));
  mtcAmy=mn(edge,sMax(92*(a-0.74)+45*(b-0.69)+14*c,42*(a-0.77)+11*c-sept,9));
  return mn(edge,mn(sept,-mtcAmy-2.4))
}
// Red cells keep to the middle of these narrow channels.
function mtcWay(x,y){
  mtcPattern(x,y,1e4);wayOut=mtcCanal+vB;
  return vNx<0||vNx===0&&vNy<0?-vB:vB
}
function mtcRed(x,y,i,j){
  if(h2(i,j,14925)>0.63||mtcRoom(x,y,redO)<41)return 0;
  const room=0.93*redMid(x,y,mtcWay,2.4);
  return room<1.17?0:mn(2.59,room)
}
function mtcTumor(x,y,px,room,f){
  const edge=mtcPattern(x,y,room),w=det(px,1.36,6.85);
  if(mtcAmy>0){
    gLab=MTC+'stromal amyloid';
    amyloidDeposit(x,y,px,1);return
  }
  if(edge<=0){
    if(mtcCanal>0){
      gLab=MTC+'capillary';
      let red=0;
      if(w){redO=f;red=redRow(x,y,px,6.9,0.61,14914,3.15,mtcRed)}
      oE=0.087;oH=0.018;oR=mix(0.39,1.72*red,w);return
    }
    gLab=MTC+'fibrous stroma';
    const nx=vNx,ny=vNy;
    let n=0;
    if(w){
      voro(x,y,18,0.73,14915);
      if(vF<6&&h2(vI,vJ,14916)<0.81){
        const u=vDx,v=vDy,a=x-u,b=y-v,space=room<110?mtcRoom(a,b,f):room;
        if(space>5&&mtcPattern(a,b,space)< -2.7&&mtcAmy< -3&&mtcCanal< -1.5)
          n=nucl(u,v,4.24,1.39,ny,-nx,px,1.82,0.21)
      }
    }
    const encroach=sstep(0,25,room),
      native=0.27+(secDetail?0.16*secDetail*speck(x*0.052+y*0.068,y*0.26-x*0.19):0);
    oH=mix(0.05,mix(0.092,0.035,w),encroach)+w*n;
    oE=mix(native,0.526+0.16*(vnoise(x/74,y/87,14917)-0.5)+(w?0.12*w*speck(x/3,y/4):0),encroach);
    return
  }
  gLab=MTC+'tumor nests';
  const tone=vnoise(x/179,y/208,14918),spindle=sstep(0.61,0.95,tone);
  let h=0,e=0,m=0;
  if(w){
    unitBorder(x,y,11.67,0.75,14919);
    const i=vI,j=vJ,q=h2(i,j,14920),z=h2(i,j,14921),
      angle=mix(PI*q,2.7*tone+0.29*(z-0.5),spindle),
      ca=cos(angle),sa=sin(angle),ecc=0.84*(1-spindle)*(2*z-1),
      dx=vDx-ca*ecc,dy=vDy-sa*ecc,
      r=mn(cellInr(i,j,11.67,0.75,14919)-abs(ecc),3.39+1.26*z+0.61*spindle),
      grain=speck(x/1.13,y/1.37),rim=line(vB,0.43,px);
    let cytQ=q,cytZ=z;
    if(stainMode==='calcitonin'||stainMode==='chga'){
      // Adjacent cytoplasms share a local stain level at their interface.
      // Recover each cell's uptake inward, keeping granules and nuclei sharp.
      if(vB<2.1){
        const inner=sstep(0,2.1,vB),local=vnoise(x/8,y/9,14926);
        cytQ=mix(local,q,inner);cytZ=mix(local,z,inner)
      }
      const fine=det(px,0.32,1.26)*speck(2.14*x+1.19*y,2.14*y-1.19*x);
      if(stainMode==='chga')m=chromogranin(x,y,px,0,0.57+0.36*cytZ+0.12*tone+0.16*fine);
      else m=c01(0.246+0.522*cytQ+0.248*tone+0.4*grain+0.27*fine+0.17*speck(x/3,y/3))
    }
    e=0.387+0.162*cytQ+0.151*grain-0.072*rim;
    h=0.163+0.079*cytZ+0.046*grain;
    if(r>2.29&&vF<r+1.3+px){
      const a=x-dx,b=y-dy,space=room<110?mtcRoom(a,b,f):room;
      if(space>r&&(edge>22||mtcPattern(a,b,space)>1.12*r)){
        const n=nucl(dx,dy,r,r*(0.85+0.12*q-0.33*spindle),ca,sa,px,1.83+0.42*z,0.54);
        h=h*(1-0.63*nM)+n+nM*0.83*det(px,0.37,1.78)*speck(x*1.03,y*1.16);
        e*=1-0.54*nM;m*=1-nM;
        if(nM>0.5)gLab=MTC+(spindle>0.65?'spindle cell':'tumor cell')
      }
    }
  }
  oH=mix(0.388-0.034*spindle,h,w)-0.032*w*(1-w)-0.031*w*sstep(0.41,1.5,px);
  oE=mix(0.384,e,w)-0.022*w*sstep(0.41,1.5,px);oY=0.013*(1-w);
  if(stainMode==='chga')oMarker=mix(0.629+0.08*tone,m,w);
  if(stainMode==='calcitonin')oMarker=mix(0.413+0.19*tone,m,w)
}
