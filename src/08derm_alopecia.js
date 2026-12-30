// Alopecia areata. Follow the slots of a single patch on the coronal
// scalp. The openings stay in place. Alternate injured anagen bulbs with
// shorter, finer follicles, most numerous toward the centre of the patch.
const AREATA='Alopecia areata · ';
function areataFine(k){
  return k>=12635&&k<=12654&&h2(k,0,8900)<0.59&&h2(k,5,HKSD[3])<0.72
}
// Distance from the glassy membrane in follicle coordinates. Round the
// cuff under the foot of the bulb as well as up its two flanks.
function areataGap(h,r,R){
  const b=1.5*R;
  return h>=97?r-bulbRadius(h,R)-9:b*(hyp(r/b,(h-97)/117)-1)-9
}
function areataDensity(h,d,rho,k){
  const side=vnoise(h/64,rho/53,8901+k),lobes=vnoise(h/31,rho/28,8902+k);
  return sstep(345,130,h)*sstep(88+52*side,16,d)*(hfLow?sstep(94,52,d):1)*   // (a narrower cuff where the bulb lies in the fat)
    sstep(0.05,0.57,0.55*side+0.45*lobes+0.18*sstep(52,5,d))
}
// Small, crowded, dark lymphocytes with scant cytoplasm. Assess the
// clearance of each whole cell at its centre on the outside of the bulb.
function areataCuff(x,y,px,h,rho,R,k,fd,strength){
  if(hfKeep)return false;
  const d=areataGap(h,hyp(rho,fuZ),R);
  // Below 12 µm/px the rounded foot is drawn separately. At lower
  // magnification carry the mean stain right up to the flat column.
  if(d>149||h>350||d< -4&&px<12)return false;
  const a=strength*areataDensity(h,d,rho,k),w=det(px,1.25,5);
  if(!w&&!a)return false;
  let stain=0,cover=0;
  if(w){
    voro(h,rho,7.1,0.62,8903+k);
    const u=h-vDx,v=rho-vDy,b=areataGap(u,hyp(v,abs(fuZ+fuM*vDx)),R),
      occ=strength*areataDensity(u,b,v,k);
    if(b>2.9&&h2(vI,vJ,8904+k)<occ){
      const r=mn(2.73+0.52*h2(vI,vJ,8905),cellInr(vI,vJ,7.1,0.62,8903+k)-0.08);
      stain=nucl(vDx,vDy,r,0.95*r,1,0,px,2.81,0.11);
      cover=aa(r+0.65-vF,px)
    }
  }
  if(!a&&!cover)return false;
  const f=(1-fd)*a,h0=oH;
  fibro(x,y,px,(1-0.047*sstep(4,22,px))*(0.74-0.31*f),219);
  // The dense cuff displaces the ordinary dermal spindle cells.
  oH=mix(oH,h0,w*sstep(0.015,0.31,a));
  // Match the mean stain of the dark cells as their edges soften.
  oH+=mix(0.465*f,stain*(1-0.11*sstep(0.5,2,px))+0.04*a,w);
  oE-=0.087*cover*w;
  gLab=AREATA+(cover>0.5?'Peribulbar lymphocyte':'Peribulbar infiltrate');
  return true
}
// Damaged matrix cells release irregular clumps of pigment. Follow the
// clumps up into the newly forming shaft.
function areataCast(a,rho,h,px,k){
  const v=h-247-26*(h2(k,0,8906)-0.5),u=rho-5*sin(v/24)-34*(h2(k,0,8910)-0.5);
  if(abs(v)>83||abs(u)>26)return false;
  const d=1-hyp(u/14,v/56)+0.38*speck(a/7,rho/5)+0.3*speck(a/3,rho/2);
  if(d< -0.15)return false;
  const w=det(px,0.48,2.3),grain=w*speck(rho/1.8,a/1.9),q=det(px,16,36)*sstep(-0.09,0.15,d+0.32*grain);
  oY+=q*(1.8+1.25*grain);oK+=q*(0.65+0.74*grain);oH+=q*0.35;
  return q>0.52
}
// Within the bulb use the same sites as the matrix cells, so an invading
// lymphocyte sits between matrix nuclei without painting on top of one.
function areataMatrix(a,rho,h,R,px,k){
  if(px>=5)return false;
  voro(a,rho,6.55,0.52,233);
  const u=h+vDx,v=hyp(rho-vDy,abs(fuZ-fuM*vDx)),gap=bulbRadius(u,R)-v;
  if(u<3||u>matrixTop(v/R)-4||v<hairPapilla(u,R)+3||gap<3||
    h2(vI,vJ,8907)>0.38*sstep(62,4,gap)*sstep(0.17,0.63,vnoise(u/39,(rho-vDy)/39,8908+k)))return false;
  const r=mn(2.8,cellInr(vI,vJ,6.55,0.52,233)-0.08),w=det(px,1.4,5)*aa(r+0.55-vF,px),
    n=nucl(vDx,vDy,r,r*0.98,1,0,px,2.92,0.08);
  oE=mix(oE,0.21,w);oH=mix(oH,0.08+n,w);oY*=1-w;
  return w>0.5
}
// A narrow fibrous streamer marks the old depth of a shortened follicle.
// This delicate tract still contains nuclei and loose pigment.
function areataTract(x,y,a,rho,px,k,L,fd){
  const u=a-L,v=rho-5.4*sin(u/52)-3.3*sin(u/23);
  const r=(20+6*speck(a/62,k))*sstep(-12,53,u)*sstep(hsL-L+30,hsL-L-88,u),
    d=r-abs(v);
  if(d<0)return false;
  const w=det(px,1,6),t=sstep(0,8,d)*(1-fd),e0=oE,h0=oH;
  fibro(x,y,px,0.74*(1-0.047*sstep(4,22,px)),219);
  oE=mix(oE,e0+0.45+0.1*w*speck(a/36,v/3),t);
  oH=mix(oH,h0+0.029+0.034*(1-w),t);
  gLab=AREATA+'Follicular streamer';
  if(w){
    voro(a,v,13,0.64,8909);
    if(h2(vI,vJ,k)<0.36&&abs(v-vDy)<r-3){
      oH+=w*t*nucl(vDx,vDy,4.9,1.55,1,0,px,1.9,0.22)
    }else if(h2(vI,vJ,k)<0.41&&vF<4){
      const m=w*t*sstep(4,1.4,vF+1.7*speck(a/1.6,rho/1.3));
      oY+=1.75*m;oK+=0.54*m
    }
  }
  return true
}
function areataUnit(x,y,px,a,rho,dep,j,L,rs,fd,k,fine){
  // Keep the sebaceous insertion above the shortening. Below it the root
  // sheath tapers towards the proportions of a vellus follicle.
  if(fine){fuP*=hsL/L;fuN=1;fuW=1-0.79*sstep(0.76*L,0.89*L,a)}
  const f=follicleU(x,y,px,a,rho,dep,j,L,rs,true,fd);
  if(f===1){
    // At low power the standard hair column loses its dark matrix.
    // Keep its contribution while the inflamed bulb is still visible.
    if(gLab==='Hair follicle'&&!fine){
      oH+=0.25*(1-fd)*sstep(236,134,L-a);
      oY+=0.26*(1-fd)*sstep(74,158,L-a)*sstep(rs+49,rs,abs(rho))*sstep(405,250,L-a)
    }
    if(fine){
      if(gLab==='Sebaceous gland'||gLab==='Sebocyte')gLab=AREATA+'Preserved sebaceous gland';
      else if(gLab==='Hair shaft')gLab=AREATA+'Fine hair shaft';
      else if(gLab==='Hair matrix'||gLab==='Hair follicle'||gLab==='Outer root sheath'||gLab==='Inner root sheath')
        gLab=AREATA+'Miniaturized follicle'
    }else{
      const h=L-a;
      if(fuZ<9&&!fuT&&fuW>0.5&&px<36&&(gLab==='Hair shaft'||gLab==='Hair matrix'||gLab==='Hair follicle')&&
        areataCast(a,rho,h,px,k))gLab=AREATA+'Pigment cast';
      else if(gLab==='Hair matrix'&&areataMatrix(a,rho,h,rs+55,px,k))gLab=AREATA+'Intrabulbar lymphocyte';
      else if(gLab==='Hair matrix'||gLab==='Hair follicle')gLab=AREATA+'Anagen follicle'
    }
    return 1
  }
  if(fine){
    if(fuZ<18&&a>L&&areataTract(x,y,a,rho,px,k,L,fd))return 1
  }else if(!fuT&&fuX>1e8&&a>L-350&&areataCuff(x,y,px,L-a,rho,rs+55,k,fd,0.26+0.74*sstep(0.04,0.89,h2(k,0,8900))))return 1;
  return f
}
