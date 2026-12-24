// A rare second finding in the right kidney. The long axis follows
// the pyramid. Leave the infarct at its tip and the intervening ducts.
function addScdRmc(kid){
  NEW(add('Kidney',EL(-93.4,755,10,7,-0.30,0.4),0,rmcTumor,{path:'scd',kid}));
  ORG.splice(ORG.indexOf(kid),0,ORG.pop())
}
const rmcLabel='Renal medullary carcinoma · ';
function rmcFront(x,y){
  const a=x+93400,b=y-755000,u=0.955*a-0.296*b,v=0.296*a+0.955*b;
  // Long tongues infiltrate between the parallel medullary profiles.
  return 3650-hyp(0.57*u,v)+1820*(vnoise(u/1900,v/1020,12900)-0.5)
    +858*(vnoise(u/713,v/270,12901)-0.5)+285*(vnoise(u/178,v/67,12902)-0.5)
}
function rmcNecrosis(x,y){
  return 960-hyp(0.72*(x+95600),y-755300)+754*(vnoise(x/396,y/295,12903)-0.5)
    +207*(vnoise(x/77,y/84,12904)-0.5)
}

// A common epithelial mesh encloses irregular microcysts. Thickening
// and fusion of the strands leaves cribriform and solid areas. Where
// the nests taper into the stroma, narrow cords lose their lumina.
let rmcNest=0;
function rmcMesh(x,y,front){
  const u=x+38*(vnoise(x/65,y/74,12905)-0.5)+27*sin(y/87),
    v=y+42*(vnoise(x/91,y/69,12906)-0.5)+23*sin(u/56),
    bulk=vnoise(x/627,y/473,12907),n=vnoise(u/147,v/123,12908),
    fold=vnoise(x/43,y/36,12909),edge=sstep(1450,0,front);
  rmcNest=mn(front-24-42*fold,295*(n-0.46)+141*(bulk-0.42)+59*(fold-0.5)-83*edge);
  if(rmcNest<=0)return rmcNest;
  unitBorder(0.87*u,1.14*v,119,0.93,12910,45,1);
  const wall=9+16*fold+4.2*(vnoise(x/11,y/13,12925)-0.5)+23*sstep(0.59,0.88,bulk)+5*(h2(vI,vJ,12911)-0.5);
  return mn(rmcNest,sMax(wall-vBS,16+10*fold-rmcNest,14))
}

// Check the epithelial boundary at the nucleus itself. Keep chromatin
// out of lumina, collagen and necrotic debris even along thin strands.
function rmcRoom(o,i,j){
  if(!o.room){
    o.room=new Float64Array(256*3).fill(NaN);
    retainFields(o,'room')
  }
  const f=o.room,k=((i+37*j)&255)*3;
  if(f[k]!==i||f[k+1]!==j){
    const h=hi(i,j,12912),x=(i+0.5+0.67*((h&65535)/65536-0.5))*13.9,
      y=(j+0.5+0.67*((h>>>16)/65536-0.5))*13.9;
    f[k]=i;f[k+1]=j;
    f[k+2]=mn(-rmcNecrosis(x,y),rmcMesh(x,y,rmcFront(x,y)))
  }
  return f[k+2]
}
function rmcCells(x,y,px,o){
  // The mildly basophilic to amphophilic cytoplasm is an H&E feature.
  // Tumor nuclei take only the blue counterstain on INI1.
  const w=det(px,1.45,4.8),tint=stainMode?0:0.2+0.22*vnoise(x/179,y/195,12927);
  oE=0.362-0.23*tint;oH=0.34+0.81*tint;
  if(!w)return;
  voro2(x,y,13.9,0.67,12912);
  const i=vI,j=vJ,dx=vDx,dy=vDy,seam=(vF2-vF)*0.5,
    q=h2(i,j,12913),z=h2(i,j,12914),a=TAU*h2(i,j,12915),
    u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a),
    room=rmcRoom(o,i,j),radius=cellInr(i,j,13.9,0.67,12912),
    rhab=q>0.68&&radius>5.56&&room>8,
    r=mn(4.26+2.84*z*z,mn(room*0.82,1.05*radius));
  let cyt=tint*(0.67+0.66*z),h=0,e=0.362+0.163*q-0.125*line(seam,0.6,px)+0.064*speck(x/1.6,y/1.6);
  if(r>2.8){
    // Rhabdoid cells have a dense pink paranuclear globule pushing
    // the vesicular nucleus to one side.
    const t=rhab?0.92*r:r,p=u+(rhab?1.57:0),b=t*(0.69+0.29*h2(i,j,12916));
    if(rhab){
      const ball=aa(2.93-hyp(u-4.15,v),px);
      e+=0.21+0.57*ball;cyt*=0.68*(1-ball);
      if(px<2)gLab=rmcLabel+'rhabdoid cell'
    }
    h=nucl(p+0.16*v*(z-0.5),v+0.32*sin(p+6*q),t,b,1,0,px,2.16+0.67*z,0.32+0.68*q);
    e*=1-0.61*nM;cyt*=1-nM;
    if(nM>0.45&&px<2&&!rhab)gLab=rmcLabel+'tumor nucleus';
    if(nM>0&&q>0.23&&px<2){
      const dot=nM*aa(0.77+0.76*z-hyp(p-0.14*t,v+0.18*b),px)*det(px,0.5,2);
      h+=1.15*dot;e+=1.28*dot;
      if(dot>0.5)gLab=rmcLabel+'prominent nucleolus'
    }
  }
  oH=mix(oH,0.082+cyt+h*(1-0.14*sstep(0.5,1.65,px)),w)-0.093*w*(1-w);
  oE=mix(oE,e-0.28*cyt,w)
}

// At low power a positive nucleus already contributes its brown stain.
// Reduce the unresolved blue counterstain over the same area.
function ini1Control(mask,mean,w){
  oMarker=mix(mean,mask,w);
  oH*=0.45+0.55*w
}

// Lobulated neutrophils collect in some of the microcysts.
function rmcLumen(x,y,px){
  const w=det(px,1.1,4.8),load=sstep(0.42,0.75,vnoise(x/135,y/124,12917));
  const mean=stainMode==='ini1'?0.05:0.102;
  oH=0.014+mean*load*(1-w);oE=0.077+0.096*load*(1-w);
  if(stainMode==='ini1')oMarker=0.068*load*(1-w);
  if(!w)return;
  // Choose the whole cell at its center. Scale the lobes and cytoplasm
  // together at close contacts so adjacent sites never shear off a lobe.
  voro(x,y,14.5,0.52,12918);
  if(vF>6.4+px)return;
  const i=vI,j=vJ,dx=vDx,dy=vDy,r=vF,a=x-dx,b=y-dy,
    fill=sstep(0.42,0.75,vnoise(a/135,b/124,12917));
  if(h2(i,j,12919)>=0.74*fill||rmcMesh(a,b,rmcFront(a,b))> -9||rmcNest<=0)return;
  const k=mx(1.04,6.3/cellInr(i,j,14.5,0.52,12918)),
    m=leuko(dx*k,dy*k,r*k,px*k,0.59*h2(i,j,12920));
  oH=mix(0.014+mean*load,oH,w);oE=mix(0.077+0.096*load,oE,w);
  // leuko leaves the mask of the nuclear lobes in nM.
  if(stainMode==='ini1'&&m)oMarker+=w*m*nM;
  if(m>=0.5)gLab=rmcLabel+'neutrophil'
}
function rmcStroma(x,y,px){
  gLab=rmcLabel+'desmoplastic stroma';
  fibro(x,y,px,0.52+0.16*vnoise(x/113,y/129,12921),12922);
  // Capture the spindle nuclei before adding small inflammatory cells.
  const spindle=oH,load=0.23+0.52*vnoise(x/89,y/82,12923),
    lymph=cellsN(x,y,px,13,load,2.85,1.94,0.17,12924);
  if(stainMode==='ini1'){
    const nuclei=mx(sstep(0.045,0.98,spindle),lymph);
    ini1Control(0.96*nuclei,0.012+0.115*load,det(px,1.6,6))
  }
}
// Sample the native pyramid in displaced coordinates. The broad shoulders
// bow the bundles outwards. Leave the irregular infiltrating tongues free
// to cross the bundles. Following the noisy front itself would fold a duct
// back on itself. Fade before the cortical columns and the papilla.
function rmcMargin(x,y,px,o,front){
  const a=x+93400,b=y-755000,u=0.955*a-0.296*b,v=0.296*a+0.955*b,
    r=hyp(0.57*u,v);
  if(r>=5500)return false;
  const q=kjQ(o.kid,x,y);
  if(q>=-200)return false;
  const load=sstep(5500,3430,r)*sstep(-200,-1580,q)*sstep(8240,6880,u),
    bow=604+191*sin(u/860)+147*cos(u/510);
  // pyV runs across the pyramid, towards the top of this section. Move
  // the wall nuclei, luminal contents and INI1 together. Keep more wall
  // than lumen in compressed profiles, including the vasa recta.
  pyV+=load*bow*v/(pyS*hyp(1520,v));
  pyS*=1-0.22*load-0.072*sstep(-500,0,front);
  renalMedulla(x,y,px,o.kid,true);
  const h=oH,e=oE,rbc=oR,marker=oMarker,label=gLab,w=detL(px,1.5,16);
  if(front< -295){
    if(load>0.38)gLab=rmcLabel+(px>=16||label==='Medullary interstitium'?'displaced medulla':'bowed '+label.toLowerCase());
    return
  }
  // Fibrosis tracks between residual profiles. A few tubules extend
  // deeper into the stroma, tapering as the scar closes round them.
  let reach=0;
  if(w){
    const t=pyU,k=pyK*131,z=medOffset(x,y,t,pyV,k);
    let j=floor(z/34);
    if(z<medEdge(j,t,k))j--;
    else if(z>medEdge(j+1,t,k))j++;
    const edge=mn(z-medEdge(j,t,k),medEdge(j+1,t,k)-z)*pyS,
      strand=sstep(0.56,0.94,h2(j,k,12926));
    reach=w*(sstep(0,8,edge)*(79+196*strand)-71)
  }
  const scar=sstep(-134,-63,front-reach);
  if(scar){
    oH=oE=oR=0;
    rmcStroma(x,y,px);
    oH=mix(h,oH,scar);oE=mix(e,oE,scar);oR=rbc*(1-scar);
    if(stainMode==='ini1')oMarker=mix(marker,oMarker,scar)
  }
  if(scar<0.5)gLab=rmcLabel+(px>=16?'compressed medulla':
    (front>0?'entrapped ':'compressed ')+label.toLowerCase())
}
function rmcTumor(x,y,px,d,o){
  const front=rmcFront(x,y);
  if(front<0)return rmcMargin(x,y,px,o,front);
  const dead=rmcNecrosis(x,y);
  if(dead>0)return geographicNecrosis(x,y,px,-dead,rmcLabel+'tumor necrosis');
  const w=detL(px,8,94);
  if(w){
    const ep=rmcMesh(x,y,front);
    if(rmcNest<=0){
      if(front>=145||px>=16||rmcMargin(x,y,px,o,front)===false)rmcStroma(x,y,px)
    }
    else if(ep>0){
      gLab=rmcLabel+'anastomosing cords';
      rmcCells(x,y,px,o)
    }else{
      gLab=rmcLabel+'microcystic space';
      rmcLumen(x,y,px)
    }
    if(w===1)return
  }else gLab=rmcLabel+'infiltrating tumor';
  const bulk=vnoise(x/627,y/473,12907),edge=sstep(1450,0,front),
    cyt=stainMode?0:0.045+0.107*bulk-0.037*edge,
    control=stainMode==='ini1'?0.044-0.023*bulk+0.018*edge:0;
  oE=mix(0.405+0.076*edge-0.044*bulk-0.28*cyt,oE,w);
  oH=mix(0.115+0.179*bulk-0.098*edge+0.067*lowGrain(x,y)+cyt-0.55*control,oH,w);
  if(control)oMarker=mix(control,oMarker,w)
}
