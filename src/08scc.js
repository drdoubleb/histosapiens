// Squamous differentiation in skin, oral tongue and true vocal fold.
// Distances are in µm. t measures depth across the layers, u and d
// locate each patch so a split can close again along the same layer.
function squamousNoise(u,d){return 2*vnoise(u,d,9486)-1}
// Compact, anucleate sheets. Bundles buckle together, then peel apart
// along short, ragged clefts. Both axes break up the sheets so that the
// lamellae can curve from the floor straight up the sides of the cup.
function keratinSheets(u,d,t,px,loose){
  if(px>=32){oE=0.81-0.1*loose;oH=0.046;return}
  const z=t+loose*(26*squamousNoise(u/76,d/83)+9*squamousNoise(d/29,u/34))+
      1.7*squamousNoise(u/12,d/13)+0.48*speck(d/6,u/5),
    bank=squamousNoise(u/182+z/41,d/196-z/29),
    open=squamousNoise(d/91-z/16,u/98+z/19)+0.42*bank+0.26*speck(u/39,d/38+z/7);
  let eos=0.857+0.25*bank-0.16*open-0.05*loose,split=sstep(0.57,0.84,open)*loose;
  if(px<7){
    const w=det(px,0.8,7),
      bend=z+2.6*speck(u/24+z/16,d/36)+0.56*speck(d/9-z/8,u/11),
      flakes=speck(d/28+bend/5.8,u/47-bend/6.4),
      seam=speck(u/29+bend/4.3,d/21-bend/4.1)+0.38*flakes,
      sharp=speck(d/17-bend/2.1,u/14+bend/2.7);
    split=mx(split,w*sstep(0.49,0.79,seam+0.39*sharp)*loose);
    eos+=w*(0.093+0.05*loose+0.25*flakes-0.16*seam+0.254*sharp+
      0.18*det(px,0.4,2.9)*speck(u/8+bend/1.14,d/13-bend/1.6))
  }
  const balance=det(px,8,32);
  oE=mix(0.81-0.1*loose,mx(0.04,eos)*(1-0.94*split),balance);
  oH=mix(0.046,(0.046+0.027*bank)*(1-0.84*split),balance)
}
// The cells immediately around a pearl flatten against it, their long
// axes tangent to the whorl. Warp the whole whorl, including its centre.
function pearlDepth(u,v,r){
  return hyp(u+0.11*v+2.5*sin(v/11),1.09*v+3.1*sin(u/14))-r
}
function sccPearl(u,v,px,r,d){
  const rad=d+r,w=det(px,1,5);
  if(d<0){
    // Tight, largely fused whorls. Vary the layer thickness round each turn.
    keratinSheets(0.69*u,0.69*v,1.21*rad+0.044*v,px,0.075);
    oE=mx(0.68,oE+0.104);oR=0.065;
    gLab='Squamous cell carcinoma · keratin pearl';return
  }
  const outer=d>7,k=outer?1:0,mid=outer?11.5:3.5,n=Math.round(TAU*(r+mid)/14);
  // Some flattened cells have already lost their nuclei. Keep the
  // surviving nuclei tangential to the pearl, at varying depths.
  let h=0;
  if(w){
    const angle=atan2(v,u)+k*3*TAU/n,i=floor((angle/TAU+0.5)*n),
      seed=floor(r)*2+k,z=h2(i,seed,9536);
    if(z>(outer?0.12:0.29)){
      const offset=(h2(i,seed,9537)-0.5)*1.84;
      h=ringN(angle,rad,d,mid+offset,n,(1.28+0.83*k)*(0.74+0.41*z),3.4+1.42*z,px,1.63+0.55*z,0.43,seed)
    }
  }
  const flank=d-mid;
  oH=mix(0.196+0.078*k,0.093+h,w);
  oE=mix(0.668-0.12*k,0.78-0.12*k-0.25*line(abs(flank),0.44,px)-0.15*mn(1,h),w)
}
// margin and edge(u,v) are positive on the epithelial side. Check the
// centre of each candidate nucleus, including where two boundaries meet.
// 0 invasive, 1 dysplastic, 2 pale, more uniform keratoacanthoma cells.
// calm(u,v): whether a cell there may divide; calm(u,v,true): whether it is immature. whole: asks for a nucleus near the end of the lesion (see cellAsk).
function sccCells(u,v,px,margin,edge,pearls,label,mode=0,mature=0,calm=null,whole=null){
  gLab=label;
  let gap=1e6,near;
  for(let i=0;i<pearls.length;i++){
    const p=pearls[i],a=u-p[0],b=v-p[1],r=p[2];
    if(abs(a)>r+36||abs(b)>r+36)continue;
    const d=pearlDepth(a,b,r)-16;
    if(d<=0){sccPearl(a,b,px,r,d+16);return}
    if(d<gap){gap=d;near=p}
  }
  const ka=mode===2,outer=ka?sstep(65,7,margin):mix(sstep(65,7,margin),1,mode),
    tint=vnoise(u/66,v/53,9411)-0.5,w=det(px,1.1,6);
  oH=(ka?0.122+0.117*outer:0.277+0.158*outer)+0.087*tint;
  oE=(ka?0.297+0.102*outer:0.51-0.16*outer)-0.09*tint;
  if(mature){oH=mix(oH,0.18,mature);oE=mix(oE,0.562,mature)}
  oY=(ka?0.009:0.024)*(1-w);
  if(!w)return;
  const size=ka?17.8:12.85;
  unitBorder(u,v,size,0.81,9412,2.7);
  // The tests below may themselves query a different Voronoi cell.
  const radius=vF,i=vI,j=vJ,dx=vDx,dy=vDy,x=u-dx,y=v-dy,
    z=h2(i,j,9413),f=h2(i,j,9414),kind=h2(i,j,9415),fit=cellInr(i,j,size,0.81,9412)-0.24,
    // Decided at the middle of the cell, so that no mitosis is cut.
    cycling=!ka&&kind>0.981&&fit>3.5&&(!calm||calm(x,y)),
    a=mn(fit,cycling?3.25+2.74*z:ka?2.9+1.1*z:mix(3.25+2.74*z+0.48*outer,2.88,mature)),
    grain=speck(u/3.8,v/4.1);
  let h=0,clear=margin>17||edge(x,y)>a+0.48;
  if(clear&&gap<17){
    const t=x-near[0],b=y-near[1];
    clear=pearlDepth(t,b,near[2])>16+1.32*a
  }
  const red=!ka&&kind<0.041&&fit>3&&clear&&(calm?calm(x,y,true):mature<0.4),
    // A dividing cell is round. Its corners draw back from the neighbors.
    divides=cycling&&clear,
    side=divides?sMin(vBS,mx(0.53*size,1.29*fit)-radius,2):vBS;
  mitClear=1;
  if(a>1.36&&clear&&radius<(divides?1.14*fit:a)+px){
    const angle=PI*h2(i,j,9416)*(divides?1:1-mature),c=cos(angle),s=sin(angle);
    if(red)h=nucl(dx,dy,2,1.68,c,s,px,2.85,0.08);
    else if(divides){
      h=mitosis(dx*c+dy*s,dy*c-dx*s,mn(0.94*fit,mn(a+0.5,5.6)),h2(i,j,33923),px,2,mn(mn(side,margin),gap));
      if(radius<a&&px<2)gLab=(mode>0.5?label:'Squamous cell carcinoma')+' · mitotic figure'
    }else h=nucl(dx,dy,a,a*(ka?0.84:mix(0.57+0.39*f,0.62,mature)),c,s,px,ka?1.86:1.72+0.84*z,ka?0.49:0.18+0.71*f);
    if(whole&&(h>0||cellTry)&&!whole(i,j,dx,dy,red?2:a,red?1.68:a*0.8,c,s))h=0
  }
  // Pale intercellular spaces crossed by fine cytoplasmic bridges.
  const rim=line(side,ka?0.48:0.59,px+0.24),
    bridge=det(px,0.34,0.95)*sstep(0.13,0.48,speck(u*1.24,v*1.24)),
    eos=ka?0.31+0.107*outer:mix(0.587-0.152*outer,0.638,mature),
    base=ka?0.043+0.117*outer:mix(0.127+0.106*outer,0.101,mature);
  // Dyskeratotic cells round up and retract from their neighbours.
  const body=red?sstep(0,1.15,mn(vBS,fit+1.4-radius)):0;
  oH=mix(oH,mix(base,0.056,body)+0.052*grain+0.066*tint+h,w)-0.084*w*(1-w);
  oE=mix(oE,mix(eos,1.14,body)+0.22*(z-0.5)+0.1*grain-0.13*mn(1,h)+rim*(ka?0.17:0.29*bridge-0.25),w);
  if(divides)oE*=mix(1,mitClear,w);
  if(red){
    oR=0.25*w*body;
    if(px<2&&body>0.5)gLab=(mode>0.5?label:'Squamous cell carcinoma')+' · dyskeratosis'
  }
}
// Round the outermost row of cells away from the spaces between them.
// Use the same contour for the stroma and for testing nuclear clearance.
function sccFront(u,v,d){
  if(abs(d)>=12)return d;
  const r=voro(u,v,12.85,0.81,9412);
  return d+sstep(12,3,abs(d))*(0.71*(5.1-mn(10,r))+0.72*(vnoise(u/4,v/4,9447)-0.5))
}
// stands(a,b,i,j,seed): where another tissue shares the ground, whether a cell with its middle at (a,b) stands there. sccCell: the stain of the nucleus drawn.
let sccCell=0;
function sccStroma(u,v,px,distance,edge,infiltrating=true,stands=null){
  gLab='Squamous cell carcinoma · desmoplasia';
  const zone=sstep(148,22,distance),w=det(px,1.3,6),
    patch=sstep(0.19,0.77,vnoise(u/97,v/82,9417));
  fibro(u,v,px,(0.66-0.19*zone)*(1-0.043*sstep(3,7,px)),9418);
  if(px<5&&oH>FIBH){
    // Replace the usual sparse fibroblasts inside the reactive zone.
    if(infiltrating){
      if(distance<78||distance<98&&edge(u-vDx,v-vDy)>-88||stands&&!stands(u-vDx,v-vDy,vI,vJ,909))oH=FIBH
    }else if(distance<19&&edge(u-vDx,v-vDy)>-8)oH=FIBH;
    sccCell=oH-FIBH
  }else sccCell=0;
  // Compressed collagen follows the contour of the nearest cord. Its
  // direction disperses outwards into the ordinary interwoven bundles.
  if(infiltrating&&distance<68){
    const wrap=sstep(68,4,distance)*(0.63+0.37*patch),fine=det(px,1.7,11),
      t=fine?distance+4*speck(u/49,v/57)+1.3*speck(u/13,v/21):0,
      weave=fine?fine*(0.31*speck(t/4.3,21+u/64)+0.21*speck(t/2.5,v/38)+0.086*speck(u/7,v/7)):0;
    oE=mix(oE,0.57+weave,wrap);
    if(fine&&distance<4)oE*=1-sstep(4,0.3,distance)*fine*(0.27+0.23*speck(u/16,v/14));
    oH+=wrap*(0.021+0.038*(1-w))
  }
  oH+=(0.039+0.189*patch)*zone*(1-w);
  if(!w)return;
  voro(u,v,9.56,0.75,9419);
  const a=u-vDx,b=v-vDy,dx=vDx,dy=vDy,dice=h2(vI,vJ,9420),i=vI,j=vJ;
  if(vF>4+px||dice>0.87)return;
  const d=edge(a,b),ask=cellEdge&&u===gX;
  if(d> -4.6||stands&&!stands(a,b,i,j,9419))return;
  // In the first few layers the spindle cells turn with the collagen.
  // Small lymphocytes collect preferentially in pockets between them.
  if(infiltrating&&d> -63&&dice<0.30*sstep(-63,-9,d)){
    const nx=edge(a+7,b)-d,ny=edge(a,b+7)-d,len=hyp(nx,ny)||1,
      r=mn(4.35,cellInr(i,j,9.56,0.75,9419));
    if(!ask||cellAsk(i,j,9419,dx,dy,r,r*0.36,-ny/len,nx/len))oH+=sccCell=w*nucl(dx,dy,r,r*0.36,-ny/len,nx/len,px,1.52+0.58*h2(i,j,9451),0.32);
    return
  }
  if(dice>sstep(-148,-22,d)*(0.13+0.74*sstep(0.19,0.77,vnoise(a/97,b/82,9417))))return;
  const r=mn(3.1,cellInr(i,j,9.56,0.75,9419));
  if(ask&&!cellAsk(i,j,9419,dx,dy,r,0.94*r,1,0))return;
  oH+=sccCell=w*nucl(dx,dy,r,0.94*r,1,0,px,2.4,0.18);
  if(nM>0.5)gLab='Squamous cell carcinoma · stromal lymphocyte'
}
