// Thin, incompletely connected partitions between broad lobules in
// seminoma and dysgerminoma. Some partitions widen into lymphoid cuffs.
function germSepta(x,y,lymph,tone){
  const u=x+56*sin(y/114)+31*sin((x+y)/67)+17*vnoise(x/41,y/37,16200),
    v=y+57*sin(u/139)+18*sin((x-y)/58)+19*vnoise(x/36,y/54,16201);
  unitBorder(u,v,439,0.94,16204,91,1);
  return vBS+6-31*lymph-31*sstep(0.59,0.91,lymph)+10*(tone-0.5)
}
function seminomaField(x,y,px,room,label){
  const lymph=vnoise(x/216,y/195,16202),tone=vnoise(x/319,y/269,16203),
    edge=germSepta(x,y,lymph,tone),
    wide=8.9*sstep(0.43,0.94,tone)-2.9,   // half the width of the capillary. It closes soon after its walls have met.
    vessel=mx(edge+3,vB-wide+6*mx(0,1.7-wide)),
    w=detL(px,10,74),fine=detL(px,1.7,10);
  gLab=label+'clear germ cell';
  if(w){
    if(vessel<0&&edge<0&&room>8){
      if(vessel< -1.7){
        blood(x,y,px);gLab=label+'capillary'
      }else{
        gLab=label+'fibrous septum';oE=0.57;oH=0.037;
        if(fine)oH+=fine*ringN(atan2(vDy,vDx),vF,vessel,-0.8,91,0.73,4.11,px,1.72,0.17,16211)
      }
    }else if(edge<0){
      // Close up, the cells of a septum end whole at its edges and beside its vessels. From farther off their stain ends there.
      const rim=mn(-edge,vessel);
      if(px<CELL_PX&&rim<10)cellEdge=true;
      gLab=label+'fibrous septum';fibro(x,y,px,0.44,16212);
      if(cellsN(x,y,px,8.4,(0.23+0.72*lymph),3.29,2.52,0.15,16213)>0.48)
        gLab=label+'lymphocyte';
      if(px>=CELL_PX)oH*=sstep(0.3,4.8,rim)
    }else{
      if(fine){
        const a=x+1.81*sin(y/10)+4.7*sin(y/36),b=y+1.87*sin(a/13)+3.9*cos(a/43);
        unitBorder(a,b,15.9,0.77,16205);
        const i=vI,j=vJ,z=h2(i,j,16206),q=h2(i,j,16207),
          r=mn(4.83+1.55*z,cellInr(i,j,15.9,0.77,16205)-0.21),
          border=mn(vB,mn(edge,room)),sa=sin(q*PI),ca=cos(q*PI),
          du=vDx,dv=vDy,cy=b-dv-1.87*sin((a-du)/13)-3.9*cos((a-du)/43),
          cx=a-du-1.81*sin(cy/10)-4.7*sin(cy/36),
          full=edge>25||germSepta(cx,cy,vnoise(cx/216,cy/195,16202),vnoise(cx/319,cy/269,16203))>r*0.97,
          margin=sstep(0,3.81,mn(edge,room)),
          n=full&&q>0.031?nucl(du+0.76*(z-0.5)*sin(dv),dv,r,r*(0.79+0.21*q),ca,sa,px,
            2.09+0.47*q,0.8+0.2*z):0,mask=n?nM*margin:0;
        oH=0.034+n*margin+0.032*line(border,0.51,px);
        oE=0.048+0.13*tone+0.027*z+(0.12+0.12*q)*line(border,0.56,px)+0.066*mask+
          0.146*secFibre*speck(x/2.8,y/2.8);
        if(stainMode==='oct4')oMarker=mask*(0.75+0.35*h2(i,j,16208));
        if(stainMode==='cd117')oMarker=germKit(x,y,px,border,mask,h2(i,j,16209))
      }
      if(fine<1){
        oE=mix(0.113+0.119*tone,oE,fine);oH=mix(0.232,oH,fine)-0.093*fine*(1-fine);
        if(stainMode==='oct4')oMarker=mix(0.214,oMarker,fine);
        if(stainMode==='cd117')oMarker=mix(0.191,oMarker,fine)
      }
    }
  }
  if(w<1){
    oE=mix(0.139+0.112*tone,oE,w);oH=mix(0.219+0.073*lymph,oH,w);
    oY=mix(0.026,oY,w);oR=mix(0.012,oR,w);
    if(stainMode==='oct4'||stainMode==='cd117')
      oMarker=mix((stainMode==='oct4'?0.204:0.181)*(1.03-0.31*lymph),oMarker,w)
  }
  if(px>2&&px<390)oH+=0.069*(1-fine)*lowGrain(x,y);
  if(stainMode==='oct4')oH*=0.591+0.409*fine
}
function germKit(x,y,px,border,mask,z){
  const tilt=speck(x/7,y/6),part=sstep(-0.45,0.55,tilt),grain=secFibre*speck(x*0.75,y*0.71);
  return (1-0.89*mask)*c01((0.59+0.41*z)*(0.077+0.153*tilt+0.22*grain+
    0.28*sstep(2.1+3.1*part,0,border)+0.46*line(border,0.31+0.56*part,px+0.33)))
}

// Narrow blood-filled sinusoids separate cords and larger sheets of
// steroid-producing cells. A few cells contain rod-like Reinke crystals.
function leydigCord(x,y){
  const u=x+17*sin(y/68)+15*cos((x+y)/47)+7*speck(x/38,y/37),
    v=y+35*sin(u/98)+21*cos((x-y)/81)+6*speck(x/53,y/36);
  unitBorder(u,v,141,0.96,16231,25,1);
  return vBS+2.76-10.4*sstep(0.21,0.76,vnoise(x/126,y/103,16232))
}
function leydigTumor(x,y,px,free){
  const tone=vnoise(x/497,y/366,16230),f=detL(px,1.7,9),w=detL(px,7,39),inh=stainMode==='inhibin';
  gLab='Leydig cell tumor · polygonal cell';
  if(w){
    const gap=leydigCord(x,y),b=vB;
    if(gap<0){
      if(gap< -1.86&&b<6&&free>6){
        blood(x,y,px);gLab='Leydig cell tumor · sinusoid'
      }else{
        fibro(x,y,px,0.45,16233);gLab='Leydig cell tumor · vascular stroma'
      }
    }else{
      if(f){
        unitBorder(0.8*x+0.6*y+1.6*sin(y/12),0.8*y-0.6*x+1.4*sin(x/11),17.9,0.73,16234);
        const i=vI,j=vJ,z=h2(i,j,16235),q=h2(i,j,16236),
          r=mn(cellInr(i,j,17.9,0.73,16234)-0.35,3.62+0.98*q),
          border=mn(vB,mn(gap,free)),grain=secFibre*speck(x*0.9,y*1.32),
          dx=vDx,dy=vDy,full=gap>21||leydigCord(x-0.8*dx+0.6*dy,y-0.6*dx-0.8*dy)>r,
          hn=full&&z>0.083?nucl(dx,dy,r,r*(0.87+0.12*z),1,0,px,2.16,0.86):0,
          m=sstep(0,2.74,mn(gap,free)),n=hn?nM*m:0,
          lipid=sstep(0.56,0.88,speck(x/3.3,y/3.4))*sstep(0.5,0.94,z)*secDetail;
        oH=0.058+hn*m;
        oE=(0.41+0.42*z+0.22*tone+0.36*grain)*(1-0.51*n)*(1-0.89*lipid)+0.148*line(border,0.42,px);
        oY=0.07*sstep(0.38,1,q)*(1-n);
        if(inh)oMarker=c01((0.205+0.41*q+0.15*tone+0.29*grain+0.12*line(border,1.1,px))*
          (1-0.84*n)*(1-0.82*lipid));
        if(full&&r>3.75&&h2(i,j,16237)<0.015&&border>0.55){
          const u=cos(PI*z),v=sin(PI*z),a=dx*u+dy*v,b=dy*u-dx*v-5.71,
            crystal=aa(mn(5.8-abs(a),0.88-abs(b)),px);
          if(crystal>0.4)gLab='Leydig cell tumor · Reinke crystal';
          oE+=1.066*crystal
        }
      }
      if(f<1){
        oE=mix(0.555+0.202*tone,oE,f);
        oH=mix(0.149,oH,f)-0.076*f*(1-f);
        oY=mix(0.028,oY,f);
        if(inh)oMarker=mix(0.44,oMarker,f)
      }
    }
  }
  if(w<1){
    oE=mix(0.506+0.18*tone,oE,w);oH=mix(0.145,oH,w);oY=mix(0.026,oY,w);oR=mix(0.094,oR,w);
    if(inh)oMarker=mix(0.398,oMarker,w)
  }
  if(px>2&&px<390)oH+=0.063*(1-f)*lowGrain(x,y)
}
