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
function ovGranulosa(x,y,px,free,o){
  const label=o.prefix,w=detL(px,8,61),fine=detL(px,1.5,7.2),
    band=vnoise(x/610,y/558,16600),inh=stainMode==='inhibin',
    coarse=0.46-0.18*sstep(0.38,0.89,band);
  gLab=label+'cellular lobule';
  if(w){
    const gap=sMin(free-2,agEdge(x,y,band),14);
    if(gap<=0){
      gLab=label+'fibrous septum';fibro(x,y,px,0.39+0.29*band,16605);
      cellsN(x,y,px,10.8,0.51,2.42,1.91,0.37,16606);
      oH*=sstep(0,3,-gap)
    }else{
      const nests=vnoise(x/174,y/143,16607);
      voro(x,y,70,0.88,16608);
      const sd=hi(vI,vJ,16609),r=vF,dx=vDx,dy=vDy,
        R=5.2+6.4*h2(sd,0,16610),
        follicle=r<R+18&&h2(sd,0,16611)<0.13+0.71*nests&&cellInr(vI,vJ,70,0.88,16608)>R+12&&
          agEdge(x-dx,y-dy,vnoise((x-dx)/610,(y-dy)/558,16600))>R+18&&
          (free>90||-1000*sdf(o.sh,(x-dx)/1000,(y-dy)/1000)>288),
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
