// Adenocarcinoma of the pancreatic head. In this section the distal
// common bile duct runs through the carcinoma. The pancreatic duct
// passes below the mass to the original, patent ampulla.
function pdacHead(pan,cbd){
  // Behind D1 the dilated duct can be drawn in two stretches. Keep the
  // original lattice and arc counts at the end nearest the cystic duct.
  const s=cbd.sh,p=s.poly.slice();
  for(let i=0;i<p.length;i+=2){
    const y=p[i+1];
    if(y>665&&y<695)p[i]+=(p[i]< -33?-1:1)*2.48*sstep(666,677,y)*sstep(695,685,y)
  }
  const top=mkShape(p,1.9,s.h,true,[s.x0,s.y0],s.cum,s.L);
  const dilated={...cbd,sh:top,path:'pdac',fn:pdacUpper};
  const bottom=mkShape(crSpline([[-36.75,680],[-36.4,685],[-35.9,690.5],[-35.25,693.6],
    [-34,695.3],[-33.22,695.7],[-32.81,696.5],[-32.2,696.83],[-32,697.68],
    [-31.61,697.97],[-31.41,697.19],[-30.79,696.48],[-30.58,695.52],
    [-28.85,694.27],[-27.44,692.74],[-27.06,690.33],[-27.72,685],[-28.15,680],[-32.4,678]],true,0.26),1.6,0.115,true);
  const duct={...dilated,sh:bottom,ext:0.85,mrg:null,join:null,fn:tube};
  ORG.splice(ORG.indexOf(cbd),0,NEW(dilated),NEW(duct));
  // Continue the two edges of the short distal remnant around the
  // shoulder of the stricture. Preserve the original lips, wall and
  // mucosal coordinates downstream, including the pancreatic junction.
  let a=0,b=p.length/2-1;
  while(p[2*a+1]<700.5)a++;
  while(p[2*b+1]<702.3)b--;
  const cuff=mkShape(p.slice(2*a,2*b+2).concat([-31.2,702.02,-31.32,701.57,
    -31.99,701.15,-32.68,700.96,-33.26,700.45,-33.89,700.24,-34.33,700.29]),
    1.6,s.h,true,[s.x0,s.y0]);
  cuff.sK=[-1,-s.cum[a]];
  // Inside the pancreas the same duct must be in front of the lobules.
  const mass=NEW({name:'Pancreas',sh:SP([[-35.83,697],[-34.8,694.43],[-29.7,692.6],[-27,692.9],
    [-25.3,692.6],[-22,693.6],[-18.4,692.45],[-19.27,694.22],[-16.49,694.6],
    [-14.4,696.05],[-15.3,696.7],[-12.1,698.42],[-16.96,698.45],[-16.51,700.36],
    [-20.14,700.09],[-22.5,702.22],[-25.17,701.64],[-27.5,703.9],
    [-28.83,702.88],[-31.27,703.32],[-32.72,702.52],[-32.68,701.68],[-33.38,700.83],[-34.68,700.89],[-35.81,699.87]],2),
    ext:0.65,fn:pdacMass,path:'pdac',duct,cuff});
  ORG.splice(ORG.indexOf(pan),0,NEW({...duct,fn:pdacLower}),NEW({...duct,sh:cuff,fn:pdacCuff}),mass)
}
function pdacUpper(x,y,px,d,o){
  if(y<664000||y>=680000)return false;
  return tube(x,y,px,d,o)
}
function pdacLower(x,y,px,d,o){
  if(y<691500)return false;
  return tube(x,y,px,d,o)
}
function pdacCuff(x,y,px,d,o){
  if(x< -36800||y>703850)return false;
  return tube(x,y,px,d,o)
}
const PDAC='Pancreatic ductal adenocarcinoma';
function pdacDepth(x,y,d){
  return -1000*d+516*(vnoise(x/587,y/492,3700)-0.5)+
    243*(vnoise(x/166,y/172,3701)-0.5)+136*(vnoise(x/64,y/67,3702)-0.5)
}
// Spare small groups of acini at the infiltrating margin. Resolve the
// question once per acinus and once per islet, on their native lattices.
function pdacInvades(x,y,o){
  voro(x,y,1150,0.9,183);
  if(vF<195&&h2(vI,vJ,184)<0.6){
    const R=mn(55+80*h2(vI,vJ,185),cellInr(vI,vJ,1150,0.9,183)-20);
    if(R>40&&vF<R+60&&vF<isletEdge(vDx,vDy,R)){
      const u=x-vDx,v=y-vDy;
      return pdacDepth(u,v,sdf(o.sh,u/1000,v/1000))>0
    }
  }
  if(secDetail)profileUnit(x,y,189);else voro(x,y,36,0.85,189);
  const k=(189&15)*80,u=secDetail?sides[k+78]:x-vDx,v=secDetail?sides[k+79]:y-vDy;
  return pdacDepth(u,v,sdf(o.sh,u/1000,v/1000))>0
}
function pdacMass(x,y,px,d,o){
  if(d> -0.68){
    if(!pdacInvades(x,y,o))return false;
    if(px<CELL_PX)cellEdge=true   // (no cell of the stroma is cut by an acinus)
  }
  // Cell-rich tongues alternate with hypocellular collagenous scar.
  const den=pdacCrowd(x,y);
  const w=detL(px,12,130);
  if(w){
    pdacDetail(x,y,px,den,pdacRoom(x,y,o,d),o);
    if(w===1)return
  }else gLab=PDAC;
  oH=mix(0.081+0.093*den,oH,w)-0.02*w*(1-w);
  oE=mix(0.499-0.231*den,oE,w);oY+=0.009*(1-w)
}
// A transverse nerve fascicle. On one side the perineurium is lifted
// away from the fibres by an arc of malignant epithelium.
function pdacSheath(a){
  return 10+sstep(2.33,1.69,abs(a))*(76+11*sin(a*4)+7*sin(a*9))
}
function pdacCrowd(x,y){
  return c01(0.57+0.85*(vnoise(x/957,y/741,3704)-0.5)+
    0.5*(vnoise(x/268,y/278,3705)-0.5)-(x> -23700?0:0.44*sstep(3200,0,hyp(x+26900,y-697050))))
}
// Depth into the epithelium from its stromal edge. The scattered
// tortuous glands have uneven angulated outlines and variable calibre.
let pdacWall=0,pdacWrap=0;
function pdacField(x,y,den,room){
  pdacWrap=0;
  const dx=x+22940,dy=1.19*(y-697730);
  if(abs(dx)<400&&abs(dy)<400){
    const a=atan2(dy,dx),r=hyp(dx,dy)-116,t=pdacSheath(a);
    if(r<t){
      pdacWrap=1;pdacWall=20+4*sin(6*a);
      return sMin(r-6,t-r-19,17)
    }
    room=mn(room,r-t-17)
  }
  const a=x+52*sin(y/106)+31*(vnoise(x/86,y/67,3706)-0.5),
    b=y+43*sin(a/83)+34*(vnoise(a/79,y/74,3707)-0.5);
  unitBorder(a*0.87,b*1.17,158,0.95,3708,39,1);
  const gap=44-31*den+39*(h2(vI,vJ,3710)-0.5),fold=vnoise(x/47,y/49,3711)-0.5;
  // Dense collagen draws some profiles into sharp points. A fold on
  // one side can indent both contours, deeper toward the lumen.
  // Undo the quadratic rounding in unitBorder (156 = 4 × 39).
  // Narrow the interval from 39 to as little as 9 µm according to
  // the profile, keeping a smooth turn at the very tip.
  const cut=sstep(0.12,0.71,h2(vI,vJ,3778)),tip=mx(0,sqrt(156*(vB-vBS))-30*cut),
    rim=vB-0.25*tip*tip/(39-30*cut);
  const u=h2(vI,vJ,3779)-0.5,v=h2(vI,vJ,3780)-0.5,k=mx(abs(u),abs(v))+0.03,
    z=abs(vDx*u+vDy*v+7*fold),wedge=cut*mx(0,1-z/(26*k))*sstep(-25*k,35*k,vDy*u-vDx*v);
  pdacWall=15+14*h2(vI,vJ,3712)+9*fold+6*wedge;
  const radial=0.16-0.13*cut,e=rim+radial*(80-vF-rim)+23*fold-gap;
  return sMin(mn(rim-3,e)-2*cut-14*wedge,0.32*room,25)
}
function pdacRoom(x,y,o,d){
  const X=x/1000,Y=y/1000;
  if(d===undefined)d=sdf(o.sh,X,Y);
  // Both duct fields saturate at 1.6 mm to the right of x = -25 mm, so
  // their cap is 1600 - 917 = 683 µm. Beyond 683 + 448 + 162 µm
  // even the largest displacement cannot bring the margin closer.
  const duct=x> -25000?683:1000*mn(sdf(o.duct.sh,X,Y),sdf(o.cuff,X,Y))-917;
  return d< -1.294?duct:mn(pdacDepth(x,y,d)-162,duct)
}
function pdacEdge(x,y,o){
  return pdacField(x,y,pdacCrowd(x,y),pdacRoom(x,y,o))
}
let pdacInflammation=null;
function pdacDetail(x,y,px,den,room,o){
  const dx=x+22940,dy=(y-697730)*1.19;
  if(abs(dx)<260&&abs(dy)<260){
    const r=hyp(dx,dy)-116,a=atan2(dy,dx),t=pdacSheath(a);
    if(r<0){
      gLab='Nerve fascicle';
      peripheralSeed(x,y,px);
      peripheralX(px,px<7?(116-hyp(dx-vDx,dy-1.19*vDy))/1.19:0);return
    }
    if(r<t){
      if(r>t-10){perineurium(px,r-t+10,10,a,164,0);return}
      if(r<3){gLab='Endoneurium';fibro(x,y,px,0.41,3713);oH=0;return}
    }
  }
  const e=pdacField(x,y,den,room),wall=pdacWall;
  if(e<0){
    gLab=PDAC+' · desmoplasia';
    const f=sstep(0.42,0.84,vnoise(x/240,y/220,3714)),occ=0.11+0.49*f;
    fibro(x,y,px,0.635-0.153*den-0.099*f,3715);
    if(px<5&&oH>0.018&&pdacEdge(x-vDx,y-vDy,o)> -9)oH=0;
    const w=det(px,1.25,5.6);
    let h=0;
    if(w){
      voro(x,y,10.2,0.83,3716);
      if(vF<3.4+px/2&&h2(vI,vJ,3717)<occ){
        // Reuse the fit to the gland edge. Derive the centre from the
        // lattice so the result is independent of the first pixel visited.
        if(!pdacInflammation)pdacInflammation=new Float64Array(256*3).fill(NaN);
        const F=pdacInflammation,i=vI,j=vJ,k=((i+19*j)&255)*3,u=vDx,v=vDy;
        if(F[k]!==i||F[k+1]!==j){
          const z=hi(i,j,3716),a=10.2*(i+0.5+0.83*((z&65535)/65536-0.5)),
            b=10.2*(j+0.5+0.83*((z>>>16)/65536-0.5));
          F[k]=i;F[k+1]=j;
          F[k+2]=pdacEdge(a,b,o)< -4.05?mn(2.35+0.63*h2(i,j,3718),cellInr(i,j,10.2,0.83,3716)):0
        }
        const r=F[k+2];
        if(r&&(!cellEdge||x!==gX||cellAsk(i,j,3716,u,v,r,r,1,0)))h=nucl(u,v,r,r*0.91,1,0,px,2.27,0.2)
      }
    }
    oH+=mix(0.137*occ,h*(1-0.13*sstep(0.5,2,px)),w);
    oE-=0.027*(1-w);
    oY+=0.007*(1-w);return
  }
  if(e>wall){
    const mucin=vnoise(x/43,y/34,3719),a=sstep(0.35,0.65,mucin);
    oH=0.013+0.049*a;
    oE=0.022+0.166*a*(1+0.36*det(px,1,6)*(vnoise(x/5,y/8,3720)-0.5));
    gLab=PDAC+(a>0.5?' · luminal mucin':' · gland lumen');return
  }
  gLab=PDAC+(pdacWrap?' · perineural invasion':' · malignant gland');
  pdacCells(x,y,px,o,e,wall)
}
// Keep large, irregular nuclei in the epithelium. The long axis
// usually points towards the lumen. Some cells have lost this polarity.
// Store the fit to the same gland for subsequent pixels in each cell.
let pdacFits=null;
function pdacNucleus(i,j,dx,dy,px,o){
  const F=pdacFits,k=((i+21*j)&255)*6;
  if(F[k]!==i||F[k+1]!==j){
    const h=hi(i,j,3721),x=9.2*(i+0.5+0.69*((h&65535)/65536-0.5)),
      y=9.2*(j+0.5+0.69*((h>>>16)/65536-0.5)),
      e=pdacEdge(x,y,o),wall=pdacWall,room=mn(e,wall-e),t=h2(i,j,3722);
    F[k]=i;F[k+1]=j;F[k+2]=0;
    if(room>3.1&&(e<wall*0.71||t>0.53)){
      // A fold can put the luminal face at a different angle from the
      // base. Orient the nucleus toward the nearer face and shorten
      // it where the depth field steepens across a point.
      const r=3.55+3.25*h2(i,j,3723),w=cellInr(i,j,9.2,0.69,3721),fit=!pdacWrap,
        u=pdacEdge(x+1,y,o)-e,lu=u+wall-pdacWall,
        v=pdacEdge(x,y+1,o)-e,lv=v+wall-pdacWall;
      const base=fit?e/mx(1,hyp(u,v)):e,apex=fit?(wall-e)/mx(1,hyp(lu,lv)):wall-e,
        a=(fit&&apex<base?atan2(lv,lu):atan2(v,u))+2.21*(t-0.5);
      F[k+2]=mn(0.9*mn(base,apex),mn(r,mx(3.35,1.42*w)));F[k+3]=cos(a);F[k+4]=sin(a);
      F[k+5]=0.58+0.33*h2(i,j,3724)
    }
  }
  const r=F[k+2];if(!r)return 0;
  const u=dx*F[k+3]+dy*F[k+4],v=dy*F[k+3]-dx*F[k+4],q=h2(i,j,3725),
    h=nucl(u,v+(q-0.5)*0.077*(u*u-7),r,r*F[k+5],1,0,px,2.12+0.46*q,0.31+0.66*h2(i,j,3726));
  if(h>0&&px<1.4&&r>4&&q<0.62){
    const b=aa(0.85+0.43*q-hyp(u-0.98,v+0.32),px)*det(px,0.56,1.4);
    if(b>0.48)gLab=PDAC+' · prominent nucleolus';
    return h+1.78*b
  }
  return h
}
function pdacCells(x,y,px,o,e,wall){
  const w=det(px,1.1,4.6),m=sstep(0.39,0.86,e/wall);
  oH=0.423-0.178*m;oE=0.291-0.085*m;oY=0.023*(1-w);
  if(w){
    if(!pdacFits)pdacFits=new Float64Array(256*6).fill(NaN);
    voro2(x,y,9.2,0.69,3721);
    const u=wDx,v=wDy,i=wI,j=wJ,k=vF2<7+px,n=pdacNucleus(vI,vJ,vDx,vDy,px,o),
      h=k?mx(n,pdacNucleus(i,j,u,v,px,o)):n;
    const pale=m*sstep(0.2,0.68,vnoise(x/8,y/9,3727));
    oH=mix(oH,0.083-0.048*pale+h*(1-0.18*sstep(0.5,2,px)),w)-0.164*w*(1-w);
    oE=mix(oE,0.377-0.225*pale-0.13*mn(1,h)+0.21*(vnoise(x/7,y/9,3728)-0.5),w)
  }
}
