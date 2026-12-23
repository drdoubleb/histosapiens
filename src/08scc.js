// Squamous differentiation in skin, oral tongue and true vocal fold.
// All distances here are in local micrometres. In compact keratin the
// second coordinate follows the lamellae inwards, across the flakes.
function sccKeratin(u,v,px){
  const w=det(px,0.8,5.5);
  oH=0.034;oE=0.79;
  if(!w)return;
  const z=v+1.36*speck(u/31,v/18)+0.55*speck(u/10,v/7),
    lam=speck(u/29,z/3.7),split=line(z-Math.round(z/5.6)*5.6,0.46,px+0.25);
  oH+=w*0.026*lam;
  oE+=w*(0.11+0.2*lam+0.12*speck(u/16,z/1.55)-split*(0.34+0.25*lam))
}
// The cells immediately around a pearl flatten against it, their long
// axes tangent to the whorl. Warp the whole whorl, including its centre.
function pearlDepth(u,v,r){
  return hyp(u+0.11*v+2.5*sin(v/11),1.09*v+3.1*sin(u/14))-r
}
function sccPearl(u,v,px,r,d){
  const rad=d+r,w=det(px,1,5);
  if(d<0){
    sccKeratin(u,rad+0.044*v,px);
    oE+=0.105+0.025*w+0.09*w*sin(rad*1.53);oR=0.065;
    gLab='Squamous cell carcinoma · keratin pearl';return
  }
  const outer=d>7,k=outer?1:0,mid=outer?11.5:3.5,n=Math.round(TAU*(r+mid)/14);
  const h=w?ringN(atan2(v,u)+k*3*TAU/n,rad,d,mid,n,1.28+0.83*k,4.1,px,1.95,0.43,k):0;
  const flank=d-mid;
  oH=mix(0.244+0.056*k,0.093+h,w);
  oE=mix(0.668-0.12*k,0.78-0.12*k-0.25*line(abs(flank),0.44,px)-0.15*mn(1,h),w)
}
// margin and edge(u,v) are positive on the epithelial side. Check the
// centre of each candidate nucleus, including where two boundaries meet.
// 0 invasive, 1 dysplastic, 2 pale, more uniform keratoacanthoma cells.
function sccCells(u,v,px,margin,edge,pearls,label,mode=0,mature=0){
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
  const z=h2(vI,vJ,9413),f=h2(vI,vJ,9414),kind=h2(vI,vJ,9415),
    fit=cellInr(vI,vJ,size,0.81,9412)-0.24,
    a=mn(fit,ka?2.9+1.1*z:mix(3.25+2.74*z+0.48*outer,2.88,mature)),dx=vDx,dy=vDy,
    x=u-dx,y=v-dy,grain=speck(u/3.8,v/4.1);
  let h=0,clear=margin>17||edge(x,y)>a+0.48;
  if(clear&&gap<17){
    const t=x-near[0],b=y-near[1];
    clear=pearlDepth(t,b,near[2])>16+1.32*a
  }
  const red=!ka&&mature<0.4&&kind<0.041&&fit>3&&clear;
  if(a>1.36&&clear&&vF<a+px){
    const angle=PI*h2(vI,vJ,9416)*(1-mature),c=cos(angle),s=sin(angle);
    if(red)h=nucl(dx,dy,2,1.68,c,s,px,2.85,0.08);
    else if(!ka&&mature<0.4&&kind>0.981&&a>3.5){
      // Two groups of condensed chromosomes with no nuclear envelope.
      const t=(dx*c+dy*s)/a,b=(dy*c-dx*s)/a,
        arm=hyp(abs(t)-0.43+0.32*b*b,0.43*b);
      h=3.1*aa(a*(0.272-arm+0.161*speck(t*4,b*6)),px);
      if(vF<a&&px<2)gLab=(mode>0.5?label:'Squamous cell carcinoma')+' · mitotic figure'
    }else h=nucl(dx,dy,a,a*(ka?0.84:mix(0.57+0.39*f,0.62,mature)),c,s,px,ka?1.86:1.72+0.84*z,ka?0.49:0.18+0.71*f)
  }
  // Pale intercellular spaces crossed by fine cytoplasmic bridges.
  const rim=line(vBS,ka?0.48:0.59,px+0.24),
    bridge=det(px,0.34,0.95)*sstep(0.13,0.48,speck(u*1.24,v*1.24)),
    eos=ka?0.31+0.107*outer:mix(0.587-0.152*outer,0.638,mature),
    base=ka?0.043+0.117*outer:mix(0.127+0.106*outer,0.101,mature);
  // Dyskeratotic cells round up and retract from their neighbours.
  const body=red?sstep(0,1.15,mn(vBS,fit+1.4-vF)):0;
  oH=mix(oH,mix(base,0.056,body)+0.052*grain+0.066*tint+h,w)-0.084*w*(1-w);
  oE=mix(oE,mix(eos,1.14,body)+0.22*(z-0.5)+0.1*grain-0.13*mn(1,h)+rim*(ka?0.17:0.29*bridge-0.25),w);
  if(red){
    oR=0.25*w*body;
    if(px<2&&body>0.5)gLab=(mode>0.5?label:'Squamous cell carcinoma')+' · dyskeratosis'
  }
}
function sccStroma(u,v,px,distance,edge){
  gLab='Squamous cell carcinoma · desmoplasia';
  const zone=sstep(148,22,distance),w=det(px,1.3,6),
    patch=sstep(0.19,0.77,vnoise(u/97,v/82,9417));
  fibro(u,v,px,(0.66-0.19*zone)*(1-0.043*sstep(3,7,px)),9418);
  if(px<5&&distance<19&&oH>FIBH&&edge(u-vDx,v-vDy)>-8)oH=FIBH;
  oH+=(0.039+0.189*patch)*zone*(1-w);
  if(!w)return;
  voro(u,v,9.56,0.75,9419);
  const a=u-vDx,b=v-vDy;
  if(vF>4+px||h2(vI,vJ,9420)>0.87)return;
  const d=edge(a,b);
  if(d> -4.6||h2(vI,vJ,9420)>sstep(-148,-22,d)*(0.13+0.74*sstep(0.19,0.77,vnoise(a/97,b/82,9417))))return;
  const r=mn(3.1,cellInr(vI,vJ,9.56,0.75,9419));
  oH+=w*nucl(vDx,vDy,r,0.94*r,1,0,px,2.4,0.18);
  if(nM>0.5)gLab='Squamous cell carcinoma · stromal lymphocyte'
}
