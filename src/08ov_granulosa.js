// A fixed-width longitudinal fold in some of the oval nuclei. The cleft
// lightens the center of the chromatin, leaving the ends of the fold intact.
function agNucleus(u,v,r,px,z,q){
  const n=nucl(u,v,r,r*(0.66+0.21*q),1,0,px,1.89+0.39*z,0.56+0.13*q);
  if(!n||z<0.76||px>1.8)return n;
  const groove=v+0.56*(z-0.84)+0.33*sin(u*0.77+4*q)+0.32*(q-0.5)*u;
  return n*(1-0.78*line(abs(groove),0.44,px)*sstep(r*0.91,r*0.4,abs(u))*det(px,0.57,1.8))
}
function agEdge(x,y,band){
  const u=x+54*sin(y/93)+28*sin((x-y)/76)+23*vnoise(x/57,y/76,16601),
    v=y+60*sin(u/119)+23*vnoise(y/96,x/58,16602);
  unitBorder(u,v,351,0.93,16603,66,1);
  return vBS-(74*band*band-9)-13*(vnoise(x/172,y/134,16604)-0.5)
}
// Larger follicle-like cavities vary in size and content. Blood collects
// in a cluster near the lateral pole. The intervening tissue retains the
// same small microfollicles as the solid part.
function agCavity(x,y,px,label){
  const u=x+52580,v=y-843380,drift=142*(vnoise(x/370,y/214,16620)-0.5),
    bloodPool=mn(hyp(u*0.82,v)-1080,hyp(u-828,v+941)-631)+drift,
    side=mn(hyp(x+50863,(y-841236)*1.28)-498,hyp(x+51045,y-845575)-788),
    inner=mn(hyp((x+43217)*0.93,y-845209)-1170,hyp(x+42128,y-846017)-638),
    space=mn(inner,side)+0.49*drift,d=mn(bloodPool,space);
  if(d>=0)return d;
  const striae=vnoise(x/176,y/276,16621),w=det(px,3,19);
  if(bloodPool<0){
    gLab=label+'hemorrhage';
    const clots=0.29+0.63*striae;
    oR=clots*mix(0.82,1.19*rbcM(x,y,px,16622,0.77),w);
    oH=0.043+0.03*striae;oE=0.16+0.31*striae;oY=0.11*clots
  }else{
    gLab=label+'cystic space';
    oE=0.045+0.114*striae+0.14*sstep(-128,0,d);
    oH=0.017
  }
  return d
}
function ovGranulosa(x,y,px,free,o){
  const lumen=agCavity(x,y,px,o.prefix);
  if(lumen<0)return;
  free=mn(free,lumen);
  const label=o.prefix,w=detL(px,8,61),fine=detL(px,1.5,7.2),
    band=vnoise(x/610,y/558,16600),inh=stainMode==='inhibin',
    coarse=0.46-0.18*sstep(0.38,0.89,band);
  gLab=label+'cellular lobule';
  if(w){
    const gap=sMin(free-2,agEdge(x,y,band),14);
    if(gap<=0){
      if(px<CELL_PX&&gap> -10)cellEdge=true;
      gLab=label+'fibrous septum';fibro(x,y,px,0.39+0.29*band,16605);
      cellsN(x,y,px,10.8,0.51,2.42,1.91,0.37,16606);
      if(px>=CELL_PX)oH*=sstep(0,3,-gap)
    }else{
      const nests=vnoise(x/174,y/143,16607);
      voro(x,y,70,0.88,16608);
      const sd=hi(vI,vJ,16609),r=vF,dx=vDx,dy=vDy,
        R=5.2+6.4*h2(sd,0,16610),
        follicle=r<R+18&&h2(sd,0,16611)<0.13+0.71*nests&&cellInr(vI,vJ,70,0.88,16608)>R+12&&
          agEdge(x-dx,y-dy,vnoise((x-dx)/610,(y-dy)/558,16600))>R+18&&
          (free>90||-1000*sdf(o.contour,(x-dx)/1000,(y-dy)/1000)>288),
        edge=follicle?r-R:1e3;
      if(edge<0&&gap>0){
        gLab=label+'Call–Exner body';
        oE=0.31+0.32*h2(sd,0,16612)+0.103*secFibre*speck(x/2,y/2);
        oH=0.021+0.17*line(edge,1,px)
      }else{
        let n=0,z=0,mask=0;
        if(fine){
          if(edge<11){
            gLab=label+'microfollicle';
            const count=Math.round(TAU*(R+5.6)/7.23),f=(atan2(dy,dx)/TAU+0.5)*count,
              j=floor(f)%count,q=h2(j,sd,16613);
            z=h2(j,sd,16614);
            n=agNucleus(edge-6.1+1.8*(q-0.5),(f-floor(f)-0.5)*7.23,3.65+0.66*q,px,z,q)
          }else{
            voro(x,y,8.1,0.68,16615);
            const q=h2(vI,vJ,16616),a=PI*q,rad=mn(4.15,cellInr(vI,vJ,8.1,0.68,16615)+0.27);
            z=h2(vI,vJ,16617);
            if(z>0.045&&(edge>22||hyp(dx-vDx,dy-vDy)>R+14))
              n=agNucleus(vDx*cos(a)+vDy*sin(a),vDy*cos(a)-vDx*sin(a),rad,px,z,q)
          }
          mask=n?nM*sstep(0,3,gap):0;
          if(mask>0.56&&z>0.76)gLab=label+'grooved nucleus'
        }
        oH=mix(0.462,0.079+n*sstep(0,3,gap)*(1-0.23*sstep(0.43,1.61,px)),fine)-0.31*fine*(1-fine);
        oE=mix(0.247,0.302-0.113*mask+0.095*secFibre*speck(x/2.1,y/2.3),fine);
        if(inh)oMarker=mix(0.347,(1-0.86*mask)*c01(0.23+0.43*z+0.32*nests+0.24*secFibre*speck(x*0.9,y*0.85)),fine)
      }
    }
  }
  if(w<1){
    oH=mix(coarse,oH,w);oE=mix(0.224+0.22*band*band,oE,w);
    oY+=0.039*(1-w);if(inh)oMarker=mix(coarse*0.78,oMarker,w)
  }
}


// The fibrous bands in dysgerminoma separate much larger lobules than
// the delicate lymphocyte-rich septa shared with testicular seminoma.
function ovBandDepth(x,y,thickness){
  const u=x+345*sin(y/973)+511*sin((x-y)/1890),v=y+361*sin(x/1237),
    d=68-555*thickness*thickness+68*(vnoise(x/321,y/309,16625)-0.5);
  unitBorder(u,v,3650,0.96,16624,740,1);
  return vBS+d
}
function ovDysgerminoma(x,y,px,free,o){
  const label=o.prefix,thickness=vnoise(x/1644,y/1416,16623),
    gap=ovBandDepth(x,y,thickness);
  if(gap>=0)return seminomaField(x,y,px,mn(free,gap),label);
  const lymph=sstep(0.43,0.82,vnoise(x/127,y/169,16626))*sstep(-193,-34,gap);
  if(px<74){
    voro(x,y,198,0.86,16627);
    const r=mn(13+21*h2(vI,vJ,16628),cellInr(vI,vJ,198,0.86,16627)-5);
    if(vF<r&&h2(vI,vJ,16629)<0.41){
      const dx=vDx,dy=vDy,a=x-dx,b=y-dy,dist=vF;
      if((free>160||sdf(o.contour,a/1000,b/1000)< -0.29)&&
        ovBandDepth(a,b,vnoise(a/1644,b/1416,16623))< -2.1*r){
        vesselRing(x,y,px,dx,dy,dist,r,0.18*r+3,16630);gLab=label+'septal vessel';return
      }
    }
  }
  if(px<CELL_PX&&gap> -10)cellEdge=true;
  gLab=label+'fibrous septum';
  fibro(x,y,px,0.58-0.27*thickness,16631);
  if(cellsN(x,y,px,8.82,0.084+0.78*lymph,2.92,2.05,0.24,16632)>0.56&&lymph>0.43)
    gLab=label+'lymphocyte';
  if(px>=CELL_PX)oH*=sstep(0,4,-gap)
}
