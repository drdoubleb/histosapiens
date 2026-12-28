// Two epithelial carcinomas in the same cut. Vary the amount of stroma
// across the field and let neighboring glands share a bend. In clear cell
// carcinoma the epithelium also lines larger cystic spaces.
function ovGlandDepth(x,y,clear){
  const u=x+37*sin(y/99)+28*sin((y+x)/76)+13*vnoise(x/67,y/52,16502),
    v=y+47*sin(u/98)+19*sin((x-y)/60)+16*vnoise(x/41,y/58,16503),
    s=clear?211:135,part=vnoise(x/374,y/391,16504);
  unitBorder(u,v,s,0.85,16505,clear?67:49,1);
  const septum=clear?6+12*part+20*sstep(0.61,0.92,part):
    0.72+4.3*part+14*sstep(0.62,0.92,part)-5.8*sstep(0.4,0.03,part);
  return vBS-septum
}
function ovGlandWall(x,y,clear){
  return (clear?15.2:27)+(clear?5.1:10.4)*(vnoise(x/62,y/76,16506)-0.45)
}
// Fit each elongated nucleus to the local slope. Clearance is evaluated
// at its center so that the same cell is seen in every stain and tile.
function ovGlandSite(i,j,clear,o){
  const k=(hi(i,j,16507)&1023)*6,p=o.ovSites;
  if(p[k]===i&&p[k+1]===j)return k;
  const size=clear?11.48:7.65,key=hi(i,j,16508),
    x=(i+0.5+0.64*((key&65535)/65536-0.5))*size,
    y=(j+0.5+0.64*((key>>>16)/65536-0.5))*size,
    base=ovGlandDepth(x,y,clear),wall=ovGlandWall(x,y,clear),
    ux=ovGlandDepth(x+0.65,y,clear)-base,uy=ovGlandDepth(x,y+0.65,clear)-base,
    a=atan2(uy,ux)+0.68*(h2(i,j,16509)-0.5);
  p[k]=i;p[k+1]=j;p[k+2]=base;p[k+3]=wall;p[k+4]=cos(a);p[k+5]=sin(a);
  return k
}
function ovMorule(x,y,px,label,d){
  gLab=label+'squamous morule';
  const w=detL(px,1.6,7.3);
  oE=0.49;oH=0.29;
  if(!w)return;
  voro(x,y,10,0.61,16511);
  const a=atan2(y,x)+PI/2+0.7*h2(vI,vJ,16512),
    z=h2(vI,vJ,16513),n=nucl(vDx,vDy,4.36,2.2+z*0.48,cos(a),sin(a),px,1.97,0.44);
  oH=mix(oH,0.071+n*sstep(0,3.5,d),w);oE+=0.09*w*speck(x/2,y/2)
}
function ovGlandDetail(x,y,px,space,clear,o){
  const base=ovGlandDepth(x,y,clear),label=o.prefix,sd=hi(vI,vJ,16514),
    dx=vDx,dy=vDy,wall=ovGlandWall(x,y,clear),fine=detL(px,1.6,7.2),
    limit=sMin(base,space-4,23),apex=wall-limit;
  if(limit<0){
    const hyaline=clear&&vnoise(x/112,y/133,16515)>0.36;
    gLab=label+(hyaline?'hyalinized stroma':'fibrous stroma');
    if(px<CELL_PX&&limit> -40)cellEdge=true;
    fibro(x,y,px,hyaline?0.77:0.49,16516);
    cellsN(x,y,px,12.4,hyaline?0.14:0.51,2.68,1.7,0.36,16517);
    if(px>=CELL_PX)oH*=sstep(0,3.2,-limit);
    return
  }
  if(!clear&&h2(sd,0,16518)<0.074){
    const mor=mn(limit-2,47+11*sin(atan2(dy,dx)*3)-hyp(dx,dy));
    if(mor>0)return ovMorule(dx,dy,px,label,mor)
  }
  const er=stainMode==='er'&&!clear,nap=stainMode==='napsin-a'&&clear,p53=stainMode==='p53';
  let n=0,mask=0,border=0,uptake=0,positive=0,hob=0,z=0;
  if(fine&&apex> -10){
    const size=clear?11.48:7.65;
    voro2(x,y,size,0.64,16508);
    const i=vI,j=vJ,u=vDx,v=vDy,dist=vF;
    border=line(0.5*(vF2-dist),0.38,px);
    const k=ovGlandSite(i,j,clear,o),p=o.ovSites,b=p[k+2],t=p[k+3],
      fit=mn(b,t-b),q=h2(i,j,16519),c=p[k+4],s=p[k+5];
    z=h2(i,j,16520);
    // In a hobnail cell the nucleus bulges above the rest of the row.
    // Carry its thin rim of cytoplasm and the granules with it.
    const bulge=clear&&b>t-2.7&&b<t+3.4&&q>0.28&&space>26;
    if(bulge)hob=mx(0,1.4*(5.8-dist)-apex)*sstep(8,5.8,dist);
    if((fit>(clear?3.7:3.6)||bulge)&&space>5){
      const r=mn(cellInr(i,j,size,0.64,16508)+(clear?0.02:1.04),clear?3.86+1.36*z:4.3+1.26*z);
      n=nucl(u,v,r,clear?r*(0.82+0.16*z):mn(r,2.29+0.45*q),c,s,px,
        clear?2.29+0.55*q:2.16+0.49*q,clear?0.86:0.4+0.3*z);
      mask=nM;
      if(er||p53)positive=h2(i,j,16521)<(er?0.88:0.21)?mask*(er?0.6+0.49*z:0.19+0.68*z):0
    }
    if(nap){
      const specks=secFibre*speck(x*0.82+y*0.53,y*0.76-x*0.39),
        clump=speck(x/3.4,y/3.2),region=vnoise(x/67,y/58,16522);
      uptake=(1-0.91*mask)*c01((0.68+0.56*z)*(0.064+0.26*region+0.15*clump+
        0.68*sstep(0.18,0.53,specks+0.46*clump+0.4*region-0.2)))
    }
  }
  if(apex+hob<0){
    gLab=label+(clear?'tubulocystic space':'gland lumen');
    oE=clear?0.037+0.19*h2(sd,0,16523):0.036;oH=0.012;return
  }
  const inside=sstep(0,2.5,mn(limit,apex+hob)),
    tint=vnoise(x/84,y/96,16524),mean=clear?0.178:0.423;
  gLab=label+(clear?(hob>1?'hobnail cell':'clear cell lining'):'crowded glands');
  oH=mix(mean,(clear?0.043:0.112)+n*inside*(1-0.14*sstep(0.42,1.6,px)),fine)-0.18*fine*(1-fine);
  oE=mix(clear?0.158:0.333,(clear?0.04+0.21*z*tint+0.165*border+0.16*mask:0.34+0.07*z-0.073*mask)+
    0.17*line(apex+hob,0.75,px)+0.14*line(limit,0.67,px)+0.068*secFibre*speck(x/2.1,y/2.3),fine);
  if(nap||er||p53)oMarker=mix(nap?0.329:er?0.262:clear?0.011:0.032,nap?uptake:positive*inside,fine)
}
// A large cyst with an eccentric mural nodule. Its upper lining crosses
// the same field as the smaller endometriotic cyst in the EnOC example.
function ovClearCyst(o){
  retainFields(o,'endo');
  o.endo=mkShape(crSpline([[-65.36,837.65],[-64.08,834.67],[-60.36,832.03],
    [-57.44,832.15],[-56.88,834.08],[-57.42,836.37],[-56.82,838.23],
    [-55.35,838.57],[-53.92,839.084],[-52.75,839.09],[-51.59,838.01],
    [-50.47,837.73],[-49.19,839.01],[-48.34,841.58],[-48.96,845.18],
    [-51.47,848.22],[-55.68,849.87],[-60.43,849.48],[-64.04,846.21],
    [-65.39,842.16]],true,0.23),0.86,0.074,true)
}
function ovBloodDepth(x,y,o){
  if(o.endo)return 1000*sdf(o.endo,x/1000,y/1000);
  const a=atan2(y-844000,(x+54000)*0.83);
  const r=4440+463*sin(3*a)+341*sin(4*a)+168*cos(7*a)+107*(vnoise(x/295,y/279,16531)-0.5);
  return hyp((x+54000)*0.83,y-844000)-r
}
function ovGlands(x,y,px,free,o){
  const clear=o.path==='ov-clear',w=detL(px,9,64),
    tint=vnoise(x/374,y/391,16504)-0.5;
  if(clear||abs(x+54000)<7750&&abs(y-844000)<6690){
    const d=ovBloodDepth(x,y,o);
    if(d<524)return ovEndometriosis(x,y,px,d,o);
    free=mn(free,d-524)
  }
  if(clear){
    // On the opposite wall there is only collagen over the stroma.
    const root=5460-hyp((x+53270)*0.99,y-835030)
      +764*(vnoise(x/628,y/479,16543)-0.5)+176*(vnoise(x/88,y/93,16544)-0.5);
    if(root<=0){
      gLab=o.prefix+'fibrous cyst wall';fibro(x,y,px,0.54,16545);return
    }
    free=mn(free,root)
  }
  if(w)ovGlandDetail(x,y,px,free,clear,o);
  if(w<1){
    if(!w)gLab=o.prefix+(clear?'tubulocystic growth':'crowded glands');
    oH=mix((clear?0.095:0.278)-0.066*tint,oH,w);
    oE=mix((clear?0.304:0.288)+0.125*tint,oE,w);
    oY=mix(clear?0.009:0.028,oY,w);
    const m=stainMode==='p53'?(clear?0.005:0.019):stainMode==='er'&&!clear?0.155:
      stainMode==='napsin-a'&&clear?0.08:0;
    oMarker=mix(m*(1-0.39*tint),oMarker,w)
  }
}

// An adjacent endometriotic cyst in these two examples. Follow the
// endometrial-type lining around the folds. Old blood fills the lumen,
// with iron in macrophages on either side of the partly denuded surface.
function ovEndometriosis(x,y,px,d,o){
  const label=o.prefix,fold=vnoise(x/364,y/419,16532),
    height=19*sstep(0.24,0.43,fold),depth=220+181*vnoise(x/215,y/227,16533),
    er=stainMode==='er',p53=stainMode==='p53',w=det(px,1.5,6);
  if(d>depth){
    if(px<CELL_PX&&d-depth<11)cellEdge=true;
    gLab=label+'cyst wall';fibro(x,y,px,0.61,16534);if(px>=CELL_PX)oH*=sstep(0,6,d-depth);
    return
  }
  if(d>=0&&d<height){
    gLab=label+'endometriotic lining';
    const t=o.endo?sarc(o.endo,x/1000,y/1000)*Math.round(o.endo.L/0.0075)/o.endo.L:
        (atan2(y-844000,(x+54000)*0.83)/TAU+0.5)*4078,
      k=floor(t),z=h2(k,0,16535),
      n=height>12?nucl((t-k-0.5)*7.5,9.35-d+2.4*(z-0.5),2.64,4.37,1,0,px,1.91,0.39):0;
    oE=0.44+0.17*line(d,0.64,px);oH=mix(0.31,0.047+n,w);
    if(er||p53)oMarker=mix(er?0.172:0.009,n&&z<(er?0.91:0.09)?nM*(0.45+0.42*z):0,w)
    return
  }
  const gap=d<0?-d:mn(depth-d,d-height);
  if(d> -117&&d<117&&gap>0){
    const far=detL(px,2.1,15);
    if(far){
      voro(x,y,17.7,0.65,16537);
      const i=vI,j=vJ,z=h2(i,j,16538),R=mn(9.4,cellInr(i,j,17.7,0.65,16537));
      const cx=x-vDx,cy=y-vDy,cd=ovBloodDepth(cx,cy,o),
        ch=19*sstep(0.24,0.43,vnoise(cx/364,cy/419,16532));
      if(vF<R&&R>4.73&&abs(cd)<106&&z<1.13*vnoise(cx/38,cy/57,16536)-0.21&&
        (cd< -1.4*R||cd>ch+1.4*R)){
        const n=nucl(vDx-0.39*R,vDy,2.91,2.56,1,0,px,1.86,0.49),
          iron=sstep(-0.42,0.34,speck(x/1.95,y/1.73)+0.64*speck(y*1.34,x*1.32))*(1-nM);
        gLab=label+'hemosiderin-laden macrophage';
        oH=0.085+n;oE=0.31;oY=(0.47+1.03*z)*iron;oK=0.17*iron;
        return
      }
    }
  }
  if(d<0){
    const pool=0.32+0.46*vnoise(x/548,y/479,16539)+0.18*vnoise(x/80,y/104,16540),
      cells=det(px,2,8)*sstep(0.57,0.2,fold);
    gLab=label+'old hemorrhage';
    oE=0.23+0.35*pool+(secFibre?0.11*secFibre*speck(x/4,y/4):0);
    oR=pool*mix(0.29,1.1*rbcM(x,y,px,16541,0.68),cells);
    oY=0.43*pool;oH=0.067+(secFibre?0.045*secFibre*speck(x/5,y/6):0);return
  }
  gLab=label+'endometrial stroma';
  const n=cellsN(x,y,px,8.17,0.89,2.87,1.94,0.3,16542);
  oE=0.274+0.07*fold;oH=0.079+oH*sstep(0,3,gap);
  if(er)oMarker=mix(0.134,n*(0.25+0.48*fold),w)
}
