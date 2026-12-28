// A typical placental site nodule in the endometrium. Its undulating rim
// remains inside the same 985 µm envelope used to place the nearby glands.
function psnMargin(x,y,t,g){
  const q=hyp(0.61*(t-35500),g-1550);
  if(q>=985)return -1e3;
  return 875-q+154*(vnoise(x/418,y/356,9930)-0.5)
    +49*(vnoise(x/142,y/137,9931)-0.5)+12*(vnoise(x/41,y/56,9932)-0.5)
}

// A few ribbons and small groups of chorionic-type intermediate
// trophoblast embedded in abundant hyaline material. The cells thin out
// and their nuclei become smudged towards the centre. There are no large
// cohesive sheets, mitoses or geographic necrosis in this example.
function placentalSiteNodule(x,y,px,margin){
  const p63=stainMode==='p63',hpl=stainMode==='hpl',ki=stainMode==='ki67',
    a=0.837*x+0.547*y-4.5,b=0.837*y-0.547*x-38,
    u=a+44*vnoise(x/203,y/257,9933)+12*vnoise(x/65,y/88,9943),
    v=b+79*vnoise(x/296,y/318,9934)+21*vnoise(x/94,y/96,9935)+11*vnoise(x/66,y/76,9944),
    outer=sstep(610,295,margin),rim=sstep(61,18,margin),
    patch=vnoise(u/172,v/104,9936),cord=vnoise(u/182,v/49,9937),
    field=0.63*cord+0.37*patch,band=sstep(0.34,0.77,field),
    density=(0.067+0.67*band*band)*(0.36+0.64*outer)*(1-0.96*rim),
    lymph=rim*sstep(0.32,0.73,patch),
    fine=detL(px,2,13),w=det(px,1.3,6.3),
    pink=0.707+0.13*(patch-0.5)+0.137*(vnoise(x/73,y/61,9938)-0.5),
    H=0.037+(p63?0.075:0.171)*density+0.17*lymph,
    E=0.949*pink-0.373*density-0.14*lymph,
    M=(p63?0.112:hpl?0.04:ki?0.0027:0)*density;
  gLab=density>0.28?'PSN · chorionic-type trophoblast':'PSN · hyaline material';
  oH=H;oE=E;oMarker=M;
  if(!fine)return;

  const hyaline=pink+0.12*speck(x/6,y/6)+0.09*(vnoise(u/48,v/6,9939)-0.5);
  let e=hyaline,h=0.037,dab=0;
  if(fine>0.45)gLab='PSN · hyaline material';

  // A discontinuous scattering of small lymphocytes along the edge.
  if(margin<54){
    voro(x,y,10.2,0.54,9940);
    if(vF<4.2&&margin>0.65&&h2(vI,vJ,9941)<0.84*sstep(0.31,0.78,vnoise((x-vDx)/86,(y-vDy)/96,9953))){
      h+=nucl(vDx,vDy,3.18,3.09,1,0,px,2.75,0.07)*sstep(0.65,3.5,mn(margin,54-margin));
      e=0.189;
      if(w>0.5)gLab='PSN · lymphocyte'
    }
  }else{
    // Decide which cells survive at their centres. The borders limit
    // their nuclei and the same nuclei carry the nuclear stain masks.
    const size=19.6,jit=0.65,seed=9942;
    unitBorder(u,v,size,jit,seed,6.3,1);
    const i=vI,j=vJ,r=h2(i,j,9945),s=h2(i,j,9946),
      cluster=0.63*vnoise((u-vDx)/182,(v-vDy)/49,9937)+0.37*vnoise((u-vDx)/172,(v-vDy)/104,9936),
      f=sstep(0.34,0.77,cluster),
      core=sstep(576,250,hyp(0.61*(u-vDx-448466),v-vDy-724298)),
      inside=mn(margin-54,mn(vBS-0.41,9.5+4*r-hyp(0.92*vDx,1.18*vDy)));
    if(inside>0&&h2(i,j,9947)<(0.084+0.85*f*f)*(1-0.64*core)){
      const old=h2(i,j,9948)<0.13+0.32*core,
        angle=TAU*h2(i,j,9949),R=mn(cellInr(i,j,size,jit,seed)-1.15,(old?3.1:4.26)+1.62*s),
        ink=nucl(vDx,vDy,R,R*(old?0.69:0.85),cos(angle),sin(angle),px,old?3.16:2.36,old?0.03:0.42),
        m=nM,edge=sstep(0,1.55,inside);
      h=0.051+ink*edge;
      e=mix(0.135,(old?0.6:0.48)-0.26*r+0.12*speck(x/4,y/4)-0.184*m,edge);
      if(fine>0.45)gLab=old?'PSN · degenerating trophoblast':'PSN · chorionic-type trophoblast';
      if(!old){
        if(p63&&h2(i,j,9950)<0.92||ki&&h2(i,j,9951)<0.022)dab=0.929*m*edge;
        if(hpl&&h2(i,j,9952)<0.13)dab=(1-m)*edge*(0.39+0.17*s)
      }
    }
  }
  oE=mix(E,e,fine);
  oH=mix(H,h,w);
  oMarker=mix(M,dab,w)
}
