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
// Broad, crowded nuclear profiles flatten against one another. Keep the
// same envelope for chromatin and OCT3/4, including the more open nuclei.
function embryonalNucleus(u,v,a,b,z,q,t,edgeRoom,px){
  const p=(u+0.59*sin(v*0.68+z)+0.38*cos(0.53*u+4*t))/a,
    r=(v+0.47*cos(0.77*u)+0.39*sin(0.47*v+6*q))/b,
    d=hyp(p,r),indent=0.04+0.81*t*t,
    edge=sMin((1-d)*b,edgeRoom-indent,2.17),m=aa(edge,px+0.69);
  nM=m;
  if(!m)return 0;
  const ves=0.29+0.51*t+0.17*z,dens=2.38+0.75*q,base=dens*(0.929-0.475*ves);
  if(px>1.3)return m>=1?base:-Math.log(1-m*(1-exp(-0.66*base)))/0.66;
  const h=1-edge/b+0.1*speck(gX*0.51,gY*0.51);
  nM=mn(m,aa((1-h)*b,px+0.69));
  // One or two large nucleoli stand out in vesicular cells.
  const spot=hyp(u-2.9*(q-0.52),v+2.3*(z-0.56)),
    pair=t>0.73&&q>0.43?hyp(u+2.25,v-0.77):8,
    nucleolus=aa(0.82+0.83*z-mn(spot,pair+0.19),px)*sstep(0.16,0.66,t);
  return nM*mx(0.084,chromatin(p,r,h,dens,mn(ves,0.7),base,px)+
    det(px,0.53,1.3)*(1.91*nucleolus-0.95*t*sstep(0.88,0.52,h)))
}
// Cells bend together in the sheet.
function embryonalBendX(x,y){return 1.68*cos(y/9)+2.1*sin((x+y)/17)+4.45*speck(x/18,y/22)}
function embryonalBendY(x,y,u){return 1.37*cos(u/8)+4.19*sin(u/29)+5.73*speck(y/25,x/18)}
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
  // Regions of primitive glands give way to more solid growth. Between
  // groups of glands, the lumina converge into narrow, irregular slits.
  const ducts=embolus?0:sstep(0.37,0.87,vnoise(x/412,y/376,16257)),
    w=detL(px,7,49),fine=detL(px,1.45,9.6),oct=stainMode==='oct4',cd=stainMode==='cd30',
    dying=sstep(115,0,gap);
  gLab=label+'primitive cells';
  if(w){
    if(!embolus)unitBorder(x+44*cos(y/105)+18*sin(y/32)+13*speck(y/55,x/67),
      y+42*sin(x/111)+11*cos(x/52)+11*speck(x/49,y/52),298,0.9,16245,78,1);
    const split=6.3*speck(x/23,y/18),stroma=sstep(0.41,0.9,tone),
      septum=embolus?100:vBS+13-20*stroma+split-21*sstep(0.62,0.9,vnoise(x/85,y/121,16258)),
      vessel=vB+6.5-12*stroma+split*0.32,
      cleft=ducts?69-52*ducts+58*speck((x+32*cos(y/57)+8*sin(y/16))/54,(y+25*sin(x/42))/25):100,
      ripple=3.47*speck(x/8.7,y/9.21)+1.96*speck(y/4.12,x/5.14),
      wall=embolus?100:sMax(sMin(embryonalLumen(x,y)+9*(0.5-ducts),cleft,7)+ripple,11-mn(room,septum),7),
      space=mn(mn(room,gap),mn(septum,wall));
    mitRoom=space;
    if(septum<0){
      if(vessel<0&&septum< -1.7){
        blood(x,y,px);oR*=sstep(0,-1.21,vessel)*sstep(-1.7,-3.1,septum);gLab=label+'vessel'
      }else{
        fibro(x,y,px,0.428,16246);
        cellsN(x,y,px,12.14,0.62,2.85,1.93,0.41,16247);
        gLab=label+'fibrous stroma'
      }
    }else if(wall<0){
      gLab=label+'primitive gland lumen';oE=0.056+0.114*tone;oH=0.017;
      // Scattered clusters of apoptotic debris within the primitive glands.
      const debris=sstep(0.46,0.86,vnoise(x/32,y/27,16248));
      if(debris){
        oH+=0.054*debris;oE+=0.26*debris;
        if(fine){
          voro(x,y,6.95,0.93,16249);
          const r=h2(vI,vJ,16239);
          if(r<0.52)oH+=debris*fine*nucl(vDx,vDy,1+4*r,0.71+2.45*r,1,0,px,2.7,0.22)
        }
      }
    }else{
      if(wall<17)gLab=label+'glandular lining';
      if(fine){
        const u=x+embryonalBendX(x,y),v=y+embryonalBendY(x,y,u);
        unitBorder(u,v,12.97,0.64,16250,2.18,1);
        const i=vI,j=vJ,z=h2(i,j,16251),q=h2(i,j,16252),t=h2(i,j,16255),
          group=sstep(0.19,0.86,vnoise(x/38,y/41,16256)),
          a=5.73+4.47*z+2.41*(group-0.45),b=a*(0.47+0.44*q),
          theta=PI*(0.52*h2(i,j,16253)+vnoise((x-vDx)/46,(y-vDy)/36,16259)),
          ca=cos(theta),sa=sin(theta),du=vDx*ca+vDy*sa,dv=vDy*ca-vDx*sa,
          boundary=mn(space,vB),clear=sstep(0.25,3.29,space),side=vBS;
        let dividing=q>0.9745&&cellInr(i,j,12.97,0.64,16250)>5.04;
        if(dividing){
          // Find the middle of the cell on the slide.
          const U=u-vDx,V=v-vDy;
          let X=x,Y=y;
          for(let n=0;n<7;n++){const p=U-embryonalBendX(X,Y);Y=V-embryonalBendY(X,Y,U);X=p}
          dividing=mitosisFits(X,Y,i+65536+131072*(j+65536),6.7)
        }
        const hn=dividing?mitosis(du,dv,4.7+0.9*z,h2(i,j,33928),px,2,mn(space,side)):embryonalNucleus(du,dv,a,b,z,q,t,side,px),
          mask=clear*nM;
        if(dividing)gLab=label+'mitotic figure';
        // A few pale clefts between the cells interrupt the darker sheets.
        const pale=(1-mask)*sstep(0.18,0.73,speck(x/8.73,y/7.18)+0.23*q-0.29*group);
        oE=(0.175+0.118*tone+0.179*q+0.157*secFibre*speck(x,y)+0.18*mask)*(1-0.92*pale)*(dividing?mitClear:1);
        oH=(0.086+0.111*tone+0.196*group+0.053*dying)*(1-pale)+hn*clear;
        if(oct)oMarker=mask*(0.56+0.64*q);
        if(cd){
          // Patchy perinuclear/Golgi accentuation and membrane staining.
          const dot=sstep(2.96,0,hyp(du-0.4,dv-b-0.71)),grain=secFibre*speck(x/1.9,y/2.33);
          oMarker=c01((0.44+0.77*h2(i,j,16254))*(0.331+0.41*grain+
            0.51*line(boundary,1.02,px+0.87)+0.71*dot)*(1-0.75*mask)*(1-0.68*pale))
        }
      }
      if(fine<1){
        oE=mix(0.235+0.112*tone,oE,fine);oH=mix(0.854+0.071*tone,oH,fine)-0.23*fine*(1-fine);
        if(oct||cd)oMarker=mix(oct?0.486:0.303,oMarker,fine)
      }
    }
  }
  if(w<1){
    oE=mix(0.244+0.102*tone-0.058*ducts,oE,w);oH=mix(0.854-0.109*tone-0.18*ducts,oH,w);
    oY=mix(0.034,oY,w);oR=mix(0.023,oR,w);
    if(oct||cd)oMarker=mix(oct?0.444-0.071*ducts:0.281-0.052*ducts,oMarker,w)
  }
  if(px>2&&px<390)oH+=0.084*(1-fine)*lowGrain(x,y);
  if(oct||cd)oH*=(oct?0.665+0.335*fine:1.038-0.108*fine);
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
      !fine?0:endo?wallRow(th,82,26,side,0.2,6,1.28,px,1.96,0.24,16295,0.9):
        wallRow(th,87,20,side+4.9,1.2,6.9,1.3,px,1.79,0.22,16296,0.93),fine);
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
