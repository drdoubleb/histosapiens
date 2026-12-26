// Confluent nests with primitive lumina. The same epithelial population
// covers the solid sheets and the crowded layers around a gland.
function embryonalLumen(x,y){
  const u=x+12.9*sin(y/38)+9*speck(x/48,y/43),v=y+25.4*cos(x/54)+12*speck(y/57,x/66);
  voro(u,v,141,0.81,16240);
  const z=h2(vI,vJ,16241);
  if(z<0.22||vF>63)return 100;
  const r=mn(9+22*z,cellInr(vI,vJ,141,0.81,16240)-5),
    a=atan2(vDy,vDx);
  return hyp(vDx,vDy*(1.17+0.25*z))-r*(0.89+0.16*cos(4*a+4*z)+0.13*sin(3*a))
}
function embryonalField(x,y,px,room,label='Embryonal carcinoma · ',variant=''){
  const tone=vnoise(x/249,y/313,16242),embolus=variant==='embolus',
    // Necrosis lies within the embryonal portion of each primary.
    dist=variant==='mixed'?
      mn(hyp(x-8120,(y-953243)*0.79)-1392,hyp(x-9310,(y-965749)*0.88)-1561):
      mn(hyp(x-9080,(y-955143)*0.68)-1082,hyp(x-14390,(y-960719)*1.19)-1282),
    gap=dist+573*(tone-0.5)+145*(vnoise(x/68,y/85,16243)-0.5)+(px<84?24*speck(x/17,y/24):0);
  if(gap<0){
    if(gap< -138&&vnoise(x/501,y/341,16244)>0.62+(px<201?0.09*speck(x/65,y/62):0)){
      blood(x,y,px);gLab=label+'hemorrhage'
    }else geographicNecrosis(x,y,px,gap,label+'necrosis');
    return
  }
  const w=detL(px,7,49),fine=detL(px,1.45,9.6),oct=stainMode==='oct4',cd=stainMode==='cd30',
    dying=sstep(115,0,gap);
  gLab=label+'primitive cells';
  if(w){
    if(!embolus)unitBorder(x+43*cos(y/105)+18*sin(y/32),y+46*sin(x/111)+14*cos(x/52),298,0.9,16245,78,1);
    const septum=embolus?100:vBS+9-17*sstep(0.25,0.78,tone),vessel=vB+2-9*tone,
      wall=embolus?100:sMax(embryonalLumen(x,y),14-mn(room,septum),8),
      space=mn(mn(room,gap),mn(septum,wall));
    if(septum<0){
      if(septum< -3&&vessel<0){
        blood(x,y,px);gLab=label+'vessel'
      }else{
        fibro(x,y,px,0.493,16246);
        cellsN(x,y,px,13.7,0.61,2.77,2.14,0.23,16247);
        gLab=label+'fibrous stroma'
      }
    }else if(wall<0){
      gLab=label+'primitive gland lumen';oE=0.056+0.114*tone;oH=0.017;
      cellsN(x,y,px,14.1,0.084,2.32,2.48,0.12,16249)
    }else{
      if(wall<17)gLab=label+'glandular lining';
      if(fine){
        const u=x+1.68*cos(y/9)+2.1*sin((x+y)/17),v=y+1.37*cos(u/8)+4.19*sin(u/29);
        unitBorder(u,v,12.97,0.64,16250);
        const i=vI,j=vJ,z=h2(i,j,16251),q=h2(i,j,16252),
          radius=cellInr(i,j,12.97,0.64,16250),
          a=mn(4.72+2.13*z,radius*1.14),b=a*(0.62+0.31*q),
          theta=PI*h2(i,j,16253),ca=cos(theta),sa=sin(theta),
          du=vDx*ca+vDy*sa,dv=vDy*ca-vDx*sa,
          boundary=mn(space,vB),clear=sstep(0.7,4.5,space),
          dividing=q>0.979&&radius>5.04&&space>4,
          hn=dividing?gbmMitosis(du,dv,px,z):
            nucl(du+0.66*sin(dv*0.84+z),dv+0.57*cos(du*0.8),a,b,1,0,px,
              2.39+0.36*q,0.62+0.31*z),
          mask=clear*(dividing?c01(hn):nM);
        if(dividing)gLab=label+'mitotic figure';
        oE=0.274+0.172*tone+0.122*q+0.11*secFibre*speck(x,y);
        oH=0.111+(0.061+0.053*dying)*tone+hn*clear;
        if(oct)oMarker=mask*(0.77+0.3*q);
        if(cd){
          // Patchy perinuclear/Golgi accentuation and membrane staining.
          const dot=sstep(2.96,0,hyp(du-0.4,dv-b-0.71)),grain=secFibre*speck(x/1.9,y/2.33);
          oMarker=c01((0.5+0.61*h2(i,j,16254))*(0.291+0.28*grain+
            0.54*line(boundary,0.84,px+0.61)+0.62*dot)*(1-0.69*mask))
        }
      }
      if(fine<1){
        oE=mix(0.335+0.164*tone,oE,fine);oH=mix(0.51,oH,fine)-0.21*fine*(1-fine);
        if(oct||cd)oMarker=mix(oct?0.341:0.277,oMarker,fine)
      }
    }
  }
  if(w<1){
    oE=mix(0.294+0.14*tone,oE,w);oH=mix(0.474-0.082*tone,oH,w);
    oY=mix(0.034,oY,w);oR=mix(0.023,oR,w);
    if(oct||cd)oMarker=mix(oct?0.287:0.238,oMarker,w)
  }
  if(px>2&&px<390)oH+=0.084*(1-fine)*lowGrain(x,y);
  if(oct||cd)oH*=(oct?0.665+0.335*fine:0.763+0.17*fine);
  if(dying){
    oH*=1-0.45*dying;oE+=0.148*dying;oMarker*=1-0.91*dying
  }
}

// A cohesive plug in a venule away from the primary mass. Follow the
// flattened endothelium around the residual lumen and over the attachment.
// Both cases have an embolus of the embryonal component.
function testisVenousInvasion(x,y,px,dx,dy,mixed,room){
  const a=mixed?0.8*dx-0.6*dy:0.6*dx+0.8*dy,
    b=mixed?0.8*dy+0.6*dx:0.6*dy-0.8*dx,
    u=a+4.6*sin(b/17),v=b+19+6.9*sin(a/32)+2.4*sin((a-b)/17),
    th=atan2(1.34*v,0.81*u),r=hyp(0.81*u,1.34*v)+4.1*sin(3*th)+2.7*cos(5*th),
    side=82-r,fine=det(px,1.2,5),label='Embryonal carcinoma · ';
  if(side< -9){
    const c=a+23,d=b-83,t=hyp(c,1.1*d);
    if(t<27){
      vesselRing(x,y,px,c,d,t,27,8.6,16292);
      gLab=label+'adjacent arteriole'
    }else{
      fibro(x,y,px,0.49,16293);cellsN(x,y,px,13.94,0.37,2.52,1.97,0.24,16294);
      const fade=sstep(0,24,room);
      oH=mix(0.03,oH,fade);oE=mix(0.28,oE,fade);
      gLab=label+'perivascular stroma'
    }
  }else if(side<1.6){
    const endo=side> -1.74;
    oE=endo?0.415:0.586+0.069*cos(1.31*side);
    oH=0.049+mix(endo?0.218:0.093,
      endo?ringN(th,82,side,0,24,1.31,5.39,px,1.96,0.24,16295):
        ringN(th,87,side,-4.9,19,1.32,6.11,px,1.79,0.22,16296),fine);
    gLab=label+(endo?'endothelium':'venous wall')
  }else{
    const k=mixed?-1:1,
      plug=sMax(47-hyp(0.82*u+14,v-k*15),29-hyp(u-38,1.11*v-k*2),19)
        +5.2*sin(v/7+u/21)+2.91*sin(u/9);
    if(plug>0){
      embryonalField(x,y,px,mn(plug,side-1.6),label,'embolus');
      gLab=label+'intravascular tumor'
    }else{
      const clot=sstep(16,0,-plug)*sstep(0.29,0.74,vnoise(x/21,y/13,16297)),
        occ=0.17+0.59*sstep(-22,17,k*v+14*sin(u/13));
      oE=0.074+0.39*clot;oH=0.014;
      oR=mix(occ,fine?1.35*rbcM(x,y,px,16298,occ):0,fine)*(1-0.87*clot);
      gLab=label+'venous lumen'
    }
  }
}
