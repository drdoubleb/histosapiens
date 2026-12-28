// A peripheral nonmucinous adenocarcinoma of the right upper lobe.
// The ellipse in the organ list is only a culling envelope. The outer
// front follows pre-existing alveolar septa. The inner one marks loss
// of those air spaces to a scar containing invasive glands.
let luEdge=0,luFront=0,luPap=0,luDensity=0;
function luZone(x,y){
  const u=x+114000,v=y-351500,r=hyp(u,1.06*v);
  luEdge=5350-r+1950*(vnoise(x/1374,y/1251,3501)-0.5)+
    682*(vnoise(x/398,y/470,3502)-0.5)+271*(vnoise(x/161,y/149,3503)-0.5);
  if(luEdge<0)return;
  luFront=luEdge-1660+1080*(vnoise(x/727,y/658,3504)-0.5)+
    254*(vnoise(x/194,y/156,3537)-0.5);
  // The nearby bronchioles and paired arteries are the cross sections
  // of lung(). Leave their walls and a cuff of alveolated lung intact.
  if(r>2900){
    voro(x,y,5200,0.85,91);
    const h=h2(vI,vJ,92);
    if(h<0.78){
      const R=190+430*h,L=1.55*R+6,
        gap=mn(vF-R,hyp(vDx-L*cos(70*h),vDy-L*sin(70*h))-0.55*R);
      luEdge=mn(luEdge,gap-60);
      luFront=mn(luFront,gap-330)
    }
  }
  luPap=mn(luFront-254,1050-hyp(u+1450,(v+460)*0.86)+553*(vnoise(x/450,y/520,3505)-0.5));
  luDensity=c01(0.59+0.97*(vnoise(x/622,y/710,3506)-0.5)+
    0.47*(vnoise(x/220,y/311,3507)-0.5)-0.61*sstep(1390,190,hyp(u-340,v-80)))
}
// Signed depth in epithelium, positive from the basal side toward
// the lumen. One clearance test thus fits cells to all three patterns.
let luWall=0,luForm=0,luChannel=0;
function luBranches(x,y){
  const a=x+28*sin(y/81)+27*(vnoise(x/65,y/61,3509)-0.5),
    b=y+33*sin(a/87)+29*(vnoise(x/82,y/59,3510)-0.5),
    tip=95+37*vnoise(a/152,b/188,3511)-voro(a,b,302,0.92,3512);
  unitBorder(a,b,159,0.94,3513,35,1);
  luChannel=hyp(vB,mx(0,tip+3));
  return hyp(mx(0,vBS),mx(0,tip))-10.5-8*vnoise(x/66,y/52,3514)-4*sstep(-28,0,tip)
}
function luField(x,y){
  luForm=0;luWall=0;
  if(luEdge<=0)return -999;
  let space=-999;
  if(luFront<100){
    // Exactly the warped alveolar lattice and duct openings of lung().
    // On a free septal tip the new lining curves around to the other side.
    const a=x+34*(vnoise(x/95,y/95,131)-0.5),b=y+34*(vnoise(x/95,y/95,132)-0.5);
    const rim=voro(a,b,820,0.8,95)-240;
    unitBorder(a+2.5*speck(a*0.082,b*0.082),b+2.5*speck(a*0.082+57,b*0.082+11),215,0.95,94,9,1);
    space=sMin(hyp(mx(0,vBS),mn(0,rim))-4.45,-0.68*luFront,27);
    if(space>=0||luFront< -42){
      luForm=1;
      luWall=(13.2+5.6*(vnoise(x/24,y/18,3508)-0.5))*sstep(0,209,luEdge);
      return space
    }
  }
  if(luPap> -100&&luFront>100){
    // Cut across a branching network of delicate fibrovascular stalks.
    // Interrupted segments give free tips and isolated profiles in section.
    space=sMin(luBranches(x,y),0.66*luPap,34);
    if(space>=0||luPap> -42){
      luForm=2;
      luWall=18.4+10*(vnoise(x/25,y/18,3515)-0.5);
      return space
    }
  }
  // Irregular acini separated by variable amounts of desmoplasia.
  // Constrain their outer margins to leave any adjacent air space whole.
  const a=x+33*sin(y/84)+23*(vnoise(x/63,y/72,3516)-0.5),
    b=y+35*sin(a/91)+26*(vnoise(x/64,y/53,3517)-0.5);
  unitBorder(a*0.91,b*1.13,133,0.92,3518,46,1);
  const gap=32-32*luDensity+22*(h2(vI,vJ,3519)-0.5),
    basal=mn(vBS-2.3,0.73*vBS+0.27*(68-vF)-gap+17*(vnoise(x/41,y/28,3520)-0.5));
  luWall=15+13*h2(vI,vJ,3521)+6*(vnoise(x/28,y/26,3522)-0.5);
  return sMin(basal,-space-13,16)
}
const luLabel='Lung adenocarcinoma';
function luMass(x,y,px){
  luZone(x,y);
  if(luEdge<=0)return false;
  const w=detL(px,10,112),den=luDensity,pap=sstep(-60,60,luPap),invasive=sstep(-12,24,luFront),
    edge=sstep(0,209,luEdge),pattern=mix(edge,0,invasive);
  if(w){
    const e=luField(x,y),form=luForm;
    if(e<0){
      if(form===1){
        if(w===1)return false;
        gLab='Alveolar septum';oE=0.32
      }else if(form===2&&luPap>0)luCore(x,y,px);
      else luScar(x,y,px,den)
    }else if(e>luWall){
      if(form===1)gLab='Alveoli';
      else if(form===2)gLab=luLabel+' · papillary space';
      else{
        gLab=luLabel+' · gland lumen';
        oE=0.025+0.22*sstep(0.62,0.86,h2(vI,vJ,3523));oH=0.009
      }
    }else{
      gLab=luLabel+(form===1?' · lepidic growth':form===2?' · papillary growth':' · acinar growth');
      luCells(x,y,px,form)
    }
    if(w===1)return
  }else gLab=luLabel+(invasive<0.5?' · lepidic growth':pap>0.5?' · papillary growth':'');
  // Area means of transmitted light in the three patterns.
  const H=mix(0.004,0.144+0.075*(den-0.5),invasive)+0.042*pattern,
    E=mix(0.021,0.374-0.273*(den-0.5),invasive)+0.04*pattern;
  oH=mix(mix(H,0.088,pap),oH,w)-0.018*w*(1-w);
  oE=mix(mix(E,0.15,pap),oE,w)-0.053*w*(1-w);
  oY=mix(0.018*invasive+0.01*pattern,oY,w);oR*=w
}
// A capillary follows each branch, with whole erythrocytes and
// flattened endothelial nuclei. Use the channel at each cell's centre.
function luCore(x,y,px){
  gLab=luLabel+' · fibrovascular core';
  const w=det(px,1.5,7),lumen=line(luChannel,4.15,px);
  fibro(x,y,px,0.423,3525);
  oE=mix(0.30,mix(oE,0.075,lumen),w);oH=0.01*(1-w);oR=0.046*(1-w);
  if(!w)return;
  voro(x,y,7.1,0.46,3524);
  if(vF<3.7+px*0.5){
    const dx=vDx,dy=vDy,h=hi(vI,vJ,3525);
    luBranches(x-dx,y-dy);
    if(luChannel<1.72)oR+=w*1.51*redFree(dx,dy,px,2.98,h);
    else if(luChannel>4.8&&luChannel<6.7&&(h&3)===1)
      oH+=w*nucl(dx,dy,3.74,1.15,vNy,-vNx,px,1.84,0.38)
  }
}
function luClear(x,y,r){
  luZone(x,y);
  return luField(x,y)< -r&&luForm===0
}
function luScar(x,y,px,den){
  gLab=luLabel+' · desmoplasia';
  const cuff=sstep(0.42,0.87,vnoise(x/138,y/172,3526));
  fibro(x,y,px,0.655-0.16*den-0.13*cuff,3527);
  if(px<5&&oH>0.018&&!luClear(x-vDx,y-vDy,9))oH=0;
  const w=det(px,1.2,5.1),occ=0.19+0.49*cuff;
  let h=0;
  if(w){
    voro(x,y,10.4,0.79,3528);
    if(vF<3.1+px/2&&h2(vI,vJ,3529)<occ){
      const dx=vDx,dy=vDy,r=mn(cellInr(vI,vJ,10.4,0.79,3528),2.35+0.69*h2(vI,vJ,3538));
      if(luClear(x-dx,y-dy,3.5))h=nucl(dx,dy,r,0.9*r,1,0,px,2.19,0.17)
    }
  }
  oH+=mix(0.135*occ,h*(1-0.14*sstep(0.5,2,px)),w);
  oE*=1-0.038*sstep(1,5,px);
  oY+=0.008*(1-w)
}
// Fit at the cell's own centre, independently of the tile and zoom.
// The larger vesicular nuclei often carry an eccentric nucleolus.
let luFits=null;
// The clearance at the centre is only an estimate. Close up, the whole
// outline of a nucleus is fitted into the epithelium (luInside).
let luKind=0;
function luInside(x,y){
  luZone(x,y);
  const e=luField(x,y);
  return e>0.2&&e<luWall-0.2&&luForm===luKind
}
function luNucleus(i,j,dx,dy,px,form){
  const F=luFits,k=((i+29*j)&255)*10;
  if(F[k]!==i||F[k+1]!==j){
    const h=hi(i,j,3530),x=9.3*(i+0.5+0.73*((h&65535)/65536-0.5)),
      y=9.3*(j+0.5+0.73*((h>>>16)/65536-0.5));
    luZone(x,y);
    const e=luField(x,y),room=mn(e,luWall-e),r=4.7+1.58*h2(i,j,3531),a=PI*h2(i,j,3532);
    F[k]=i;F[k+1]=j;F[k+2]=luForm;
    F[k+3]=room<3.2?0:mn(room*0.91,mn(r,mx(3.2,1.17*cellInr(i,j,9.3,0.73,3530))));
    F[k+4]=cos(a);F[k+5]=sin(a);F[k+6]=0.64+0.32*h2(i,j,3533);F[k+7]=-1
  }
  let r=F[k+3];if(!r||F[k+2]!==form)return 0;
  if(px<CELL_PX){
    if(F[k+7]<0){
      const h=hi(i,j,3530);luKind=form;
      fitInside(9.3*(i+0.5+0.73*((h&65535)/65536-0.5)),9.3*(j+0.5+0.73*((h>>>16)/65536-0.5)),r,F[k+6],F[k+4],F[k+5],luInside,2.4,2.7);
      F[k+7]=fitR;F[k+8]=fitX;F[k+9]=fitY
    }
    r=F[k+7];if(!r)return 0;
    dx-=F[k+8];dy-=F[k+9]
  }
  const u=dx*F[k+4]+dy*F[k+5],v=dy*F[k+4]-dx*F[k+5],
    p=h2(i,j,3534),q=h2(i,j,3535),
    n=nucl(u,v+(q-0.5)*0.079*(u*u-6),r,r*F[k+6],1,0,px,1.97+0.54*q,0.37+0.61*p);
  if(n>0&&r>4&&p>0.47&&px<1.35)
    return n+1.54*aa(0.94+0.31*q-hyp(u-1.32,v+0.46),px)*det(px,0.55,1.35);
  return n
}
function luCells(x,y,px,form){
  const w=det(px,1.1,4.4);
  let H=form===1?0.265:form===2?0.325:0.35,E=0.30;
  if(w){
    if(!luFits)luFits=new Float64Array(256*10).fill(NaN);
    voro2(x,y,9.3,0.73,3530);
    const second=vF2<(px<CELL_PX?8.9:6.5)+px,n=luNucleus(vI,vJ,vDx,vDy,px,form),
      h=second?mx(n,luNucleus(wI,wJ,wDx,wDy,px,form)):n;
    H=mix(H,0.084+h*(1-0.17*sstep(0.5,1.5,px)),w)-0.14*w*(1-w);
    E=mix(E,0.36+0.22*(vnoise(x/7,y/7,3536)-0.5)-0.11*mn(1,h),w)
  }
  oH+=H;oE+=E;oY+=0.023*(1-w)
}
