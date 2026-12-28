// An intimal lesion occupies part of the old lumen. Reuse the arterial
// outlines in their own drawing order, with the media and adventitia
// still supplied by vessel(). Normal tiles skip these entries in cull.
function atheromaSites(){
  for(let i=ORG.length-1;i>=0;i--){
    const o=ORG[i],profile=o.name==='Right coronary artery'?coronaryPlaque:
      o.name==='Circumflex artery'?fattyStreak:
      o.name==='Common carotid artery'&&o.sh.bx0>0?carotidPlaque:
      o.name==='Abdominal aorta'?aorticPlaque:null;
    if(profile)ORG.splice(i,0,{name:o.name,sh:o.sh,ext:0.0024,fn:athPlaque,
      path:'athero',nameAt:o.nameAt,xs:o.xs,profile})
    if(profile===carotidPlaque)ORG.splice(i,0,{name:o.name,sh:o.sh,ext:0,fn:carotidClot,path:'acute-infarct',nameAt:o.nameAt});
  }
}
// Each profile leaves distances in microns. Z is depth from the new
// surface, S distance along it, TX and TY the direction of the spindle
// cells. Core and plate are positive within the necrotic and calcified
// regions. Evaluate the same profile for a cell and for its centre.
let athZ=0,athS=0,athTX=0,athTY=0,athCore=0,athPlate=0;
function fattyStreak(x,y,base){
  if(x>69300||base>320)return false;
  const a=atan2(y-441000,69300-x),
    h=bump(a,0.1,1.36)*(207+41*sin(7*a)+26*sin(15*a));
  if(h<0.01||h<base)return false;
  athZ=h-base;athS=1520*a;
  athTX=sin(a);athTY=cos(a);
  athCore=athPlate=-500;
  return true
}
// The eccentric residual lumen is independent of the shape of the
// media. This allows plaque to extend well past the arterial centre.
function coronaryPlaque(x,y,base){
  const u=x+34660,v=y-446560,p=(u-557+0.17*(v+125))*1.18,q=(v+125)*0.836,
    a=atan2(q,p),z=hyp(p,q)-636+29*sin(3*a)+17*cos(5*a-0.6);
  if(z<0)return false;
  athZ=z;athS=(a/TAU+0.5)*156*26;
  athTX=-q*0.836-p*0.2;athTY=p*1.18;
  const cap=296+48*sin(3*a+1.4);
  athCore=sMin(sMin(z-cap,base-185,235),172-u+0.15*v,271);
  athPlate=mx(149-hyp((u+613)*0.7,v-786+(u+613)*0.52),78-hyp(u+296,v-954));
  return true
}
// Long sections. Stay on the outer bank of the carotid bulb, clear of
// the flow divider. On the infrarenal aorta follow the opposite bank.
function carotidRise(t){return bump(t,0,5180)*(1260+98*sin(t/476)+64*cos(t/244))}
function carotidPlaque(x,y,base){
  if(x<39800||y<217000||y>229000)return false;
  const t=y-222600,h=carotidRise(t);
  if(h<base||h<0.01)return false;
  athZ=h-base;athS=y;athTX=0.12+0.46*sin(t/1660);athTY=1;
  athCore=sMin(athZ-191-66*sin(t/440),base-180,356);
  athPlate=-500;
  return true
}
function aorticPlaque(x,y,base){
  if(x>3600||y<776500||y>790000)return false;
  const t=y-783200,h=bump(t,0,6280)*(2180+152*sin(t/602)+109*cos(t/356));
  if(h<base||h<0.01)return false;
  athZ=h-base;athS=y;athTX=-0.42*sin(t/1810);athTY=1;
  athCore=sMin(athZ-450-80*sin(t/335),base-282,355);
  const bar=333-hyp(base-661-80*sin(t/316),t/7.6);
  athPlate=mx(bar,mx(185-hyp(base-1194,(t+931)/2.48),227-hyp(base-1131,(t-953)/2)));
  return true
}
function athProfile(x,y,base,o){
  if(!o.profile(x,y,base))return false;
  if(o.profile!==fattyStreak){
    const broad=vnoise(x/246,y/269,2701)-0.5,fine=vnoise(x/65,y/68,2702)-0.5;
    athCore+=171*broad+63*fine;
    if(athPlate> -150){
      athPlate=mn(athPlate,athZ-90)+167*broad+104*fine+40*(vnoise(x/17,y/19,2703)-0.5);
      athPlate=mn(athPlate,base-35)
    }
  }
  return true
}
// Patchy infiltrates at the shoulder of the core. Elsewhere the cap
// consists of relatively paucicellular, dense collagen.
function athFoam(x,y,base,early){
  const w=sstep(5,32,athZ)*sstep(2,27,base);
  if(early)return w*(0.81+0.22*vnoise(x/66,y/92,2700));
  return w*sstep(-150,-27,athCore)*sstep(0.31,0.66,vnoise(x/214,y/179,2704))
}
function athPlaque(x,y,px,d,o){
  const base=-d*1000;
  if(!athProfile(x,y,base,o))return false;
  if(o.nameAt)gOrg=o.nameAt(x/1000,y/1000);
  // Keep the scallops of the native internal elastic lamina (vsTex).
  // The plaque replaces only the old lining on their luminal side.
  if(o.xs&&base<4&&px<4){
    const s=vsS(o,x/1000,y/1000);
    if(3.2*(1+sin(s/2.1+1.6*vnoise(s/37,0.5,953)))*det(px,2,4)-base>=2.4)return false
  }
  if(athZ<2.4&&px<3.5){gLab='Atheroma · endothelium';vsEndothelium(athS,athZ,px);return}
  if(athPlate>0){athCalcium(x,y,px,athPlate);return}
  if(athCore>0){athNecrosis(x,y,px,mn(athCore,-athPlate));return}
  const early=o.profile===fattyStreak,t=athFoam(x,y,base,early),cap=athZ<base;
  gLab=early?'Atherosclerosis · fatty streak':t>0.24?'Atheroma · inflamed shoulder':
    cap?'Atheroma · fibrous cap':'Atheroma · fibrous intima';
  // The strata of the cap follow the new luminal contour. In the
  // deeper fibrous tissue they run along the original media.
  const z=sMin(athZ,base,72),detail=detL(px,2,15),
    H=0.054+0.071*t,E=0.526-0.302*t+0.049*(vnoise(x/183,y/147,2705)-0.5);
  if(detail){
    const p=z+13*vnoise(x/77,y/87,2706)+4*vnoise(x/23,y/21,2707);
    oE+=0.56-0.13*t-0.029*sstep(0.65,4,px)+0.34*(vnoise(p/5,2,2708)-0.5)+0.19*(vnoise(p/2.5,x/60+y/80,2709)-0.5);
    oH+=0.014;
    athCell(x,y,px,o,early)
  }
  oH=mix(H,oH,detail);oE=mix(E,oE,detail);oY+=(0.005+0.011*t)*(1-detail)
}
// Admit each whole cell by its own centre. Measure its nucleus against
// the inradius so a small or crowded cell never clips a neighbour.
function athCell(x,y,px,o,early){
  unitBorder(x,y,19.8,0.62,2712,7,1);
  const i=vI,j=vJ,dx=vDx,dy=vDy,edge=vBS,
    u=x-dx,v=y-dy,base=-sdf(o.sh,u/1000,v/1000)*1000;
  if(base<8||!athProfile(u,v,base,o)||athZ<11||athCore> -11||athPlate> -11)return;
  const occ=h2(i,j,2713),t=athFoam(u,v,base,early),fine=det(px,1.1,5.6),
    rad=cellInr(i,j,19.8,0.62,2712),
    attenuation=1-0.132*sstep(0.35,1.4,px);
  if(occ<0.79*t&&edge>0){
    // Pale macrophage with a vesicular, eccentric nucleus and many
    // minute empty spaces where intracellular lipid was extracted.
    const a=TAU*h2(i,j,2714),r=mn(5.3,mx(0,rad-4.08)),f=dx-r*cos(a),g=dy-r*sin(a);
    let h=0,m=0;
    if(fine){
      h=nucl(f,g,4.25,3.41,cos(a+1.2),sin(a+1.2),px,1.94,0.72);
      voro(x,y,3.52,0.96,2715);
      m=aa(0.64+1.68*h2(vI,vJ,2716)-vF,px)*sstep(0,1.25,edge)*sstep(3,4.8,hyp(f,g))
    }
    oH=mix(0.116,0.043+h*attenuation-0.033*m,fine);
    oE=mix(0.158,0.286-0.273*m+0.083*line(abs(edge),0.68,px),fine);
    gLab=early?'Atherosclerosis · foam cell':'Atheroma · foam cell'
  }else if(occ<t){
    const h=nucl(dx,dy,3.27,3.1,1,0,px,2.42,0.1);
    oH+=mix(0.082,h*attenuation,fine);
    if(fine*h>0.4)gLab='Atheroma · lymphocyte'
  }else if(occ<t+(1-t)*0.49){
    if(o.xs&&base<athZ){
      sdfD(o.sh,u/1000,v/1000,-base/1000);
      athTX=-sgY;athTY=sgX
    }
    const l=hyp(athTX,athTY)||1,b=(h2(i,j,2711)-0.5)*0.74,c=cos(b),s=sin(b),
      tx=(c*athTX-s*athTY)/l,ty=(s*athTX+c*athTY)/l;
    oH+=mix(0.079,attenuation*nucl(dx,dy,mn(7.82,rad),1.36+0.48*occ,tx,ty,px,1.93,0.32),fine)
  }
}

// Slit-like empty spaces left by dissolved cholesterol crystals. Nearby
// blades share an axis but can cross, particularly between clusters.
function athCleft(x,y){
  const ix=floor(x/121),iy=floor(y/121);
  let best=-100;
  for(let i=ix-1;i<=ix+1;i++)for(let j=iy-1;j<=iy+1;j++){
    const h=hi(i,j,2720),u=x-(i+0.1+0.8*(h&65535)/65536)*121,
      v=y-(j+0.1+0.8*(h>>>16)/65536)*121;
    if(u*u+v*v>113*113||h2(i,j,2721)<0.18)continue;
    const a=PI*h2(i,j,2722),n=1+floor(5*h2(i,j,2723)),pitch=8+10*h2(i,j,2734);
    for(let k=0;k<n;k++){
      const q=hi(h,k,2724),skew=h2(h,k,2735)-0.5,
        b=a+((q&255)/256-0.5)*(0.27+0.94*abs(skew)),c=cos(b),s=sin(b),
        t=u*c+v*s+49*(((q>>8)&255)/256-0.5),
        l=18+59*((q>>16)&255)/256,w=1.5+4.4*(q>>>24)/256,
        d=abs(u*s-v*c+pitch*(k-(n-1)/2)+9*(h2(h,k,2729)-0.5));
      // Some slivers have parallel sides and squared ends, others taper
      // to fine points. Keep the widest part off the midline.
      const f=t/l,taper=abs(f-skew)/(1-skew*(f>skew?1:-1)),end=h2(h,k,2736);
      best=mx(best,mn(l-abs(t),w*mn(1,1.02+0.53*end*end-taper)-d))
    }
  }
  return best
}
function athNecrosis(x,y,px,deep){
  gLab='Atheroma · necrotic core';
  const detail=detL(px,2.5,24),broad=vnoise(x/79,y/95,2725)-0.5;
  let H=0.048,E=0.263+0.17*broad,Y=0.034;
  if(detail){
    const fine=det(px,0.7,5),edge=mn(deep,athCleft(x,y)+0.52*fine*speck(x/3.2,y/3.4)),
      clear=aa(edge,px);
    let h=0.054,e=0.302+0.016*fine+0.17*broad+0.247*(vnoise(x/12,y/14,2726)-0.5);
    if(fine){
      voro(x,y,7.1,0.99,2727);
      const dust=h2(vI,vJ,2728);
      const m=dust<0.23+0.35*broad?nucl(vDx,vDy,0.94+2.91*dust,0.93,1,0,px,1.59,0.08):0;
      h=mix(h,0.036+m,fine);
      e+=fine*(0.26*speck(x/2,y/2)+0.19*(dust-0.5))
    }
    H=mix(H,h*(1-clear),detail);
    E=mix(E,(e+0.117*line(abs(edge),1.6,px))*(1-clear),detail);
    Y*=1-detail*clear;
    if(edge>0)gLab='Atheroma · cholesterol cleft'
  }
  oH+=H;oE+=E;oY+=Y
}
function athCalcium(x,y,px,plate){
  gLab='Atheroma · dystrophic calcification';
  const mottling=vnoise(x/104,y/87,2730),detail=detL(px,2,18);
  const fade=sstep(0.4,4.5,px);
  let H=0.735+0.58*mottling-0.034*fade,E=0.33-0.071*fade;
  if(detail){
    const grain=vnoise(x/9,y/8,2731);
    H+=detail*(0.67*(grain-0.5)+0.35*speck(x/2.8,y/2.8));
    if(plate>7){
      const cracks=sstep(0.57,0.82,vnoise(x/174,y/163,2733));
      if(cracks){
        voroB(x+9*sin(y/37)+1.37*sin(x/7),y+8*sin(x/42)+1.7*sin(y/11),173,0.92,2732,0);
        const split=detail*line(vB,(0.81+grain)*cracks,px)*sstep(7,24,plate);
        H*=1-split;E*=1-split
      }
    }
  }
  oH+=H;oE+=E
}
