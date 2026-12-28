// Repeated infarction has left a contracted, scalloped remnant around
// the four hilar branches. Return the rest of the original footprint
// to the surrounding peritoneal fat without moving the hilar vessels.
function addScdSpleen(spl){
  NEW(add('Spleen',spl.sh,0,scdSpleen,{path:'scd',spl,pc:{cav:spl.sh},pcS:[]}));
  ORG.splice(ORG.indexOf(spl),0,ORG.pop())
}
function scdSplenicFace(spl,m){
  // Replace the free surface on the original outline along with the pulp.
  spl.free=m;
  return (X,Y)=>pathOn('scd')?0:m(X,Y)
}
function scdSplenicRemnant(o){
  const sh=SP([[128,610.3],[131.8,612.6],[132.4,616.1],[131.1,619.5],
    [133.7,622.4],[134.6,627.2],[132.3,630.1],[134.2,632.8],[133.6,637.3],
    [131.9,640.7],[132.4,645.4],[130.6,648.1],[132,652.8],[131.4,656.7],
    [128.6,660.1],[125.5,658],[123.2,652.5],[124.1,645],[124.4,639],
    [123.4,635.5],[125.3,631.3],[125.5,625.7],[124.3,618.8],[125,614.1]],1.5,true,0.16);
  o.remnant={sh,seroAt:o.spl.free};
  o.pcO=[{sh,T:0,m:o.spl.free,bx:[sh.bx0-1,sh.by0-1,sh.bx1+1,sh.by1+1]}];
  retainFields(o,'remnant','pcO')
}
// Iron stains short stretches of collagen and collects in coarse
// golden granules in patches of the old organizing hemorrhage.
function scdSplenicIron(x,y,px,load){
  const detail=det(px,1,5);
  let iron=load*0.88;
  if(detail){
    const granules=0.8*speck(x/2.3,y/2.3)+0.45*speck(y*1.5,x*1.5),
      q=sstep(0.05,0.54,granules+0.49*load);
    iron=mix(iron,load*(0.23+1.86*q)*sstep(0.65,0.05,oH),detail)
  }
  oE*=1-0.23*mn(1,iron);
  oY+=iron;oK+=(0.16-0.045*detail)*iron;
  if(iron>0.4)gLab=scdLabel+'hemosiderin'
}
// The narrow arterial profile within a fibrosed nodule. An eccentric
// ring of hyaline material surrounds the residual lumen.
function scdSplenicArteriole(x,y,px,u,v,r,h){
  const a=u+0.225*r,b=v-0.08*r,inner=hyp(a,b),rad=hyp(u,v),
    k=det(px,1.6,6),t=inner-0.23*r;
  gLab=scdLabel+'sclerosed arteriole';
  if(t<0){
    // Fit one or two intact red cells in the eccentric residual lumen.
    const offset=r>33?3.62:0;
    oR=0.24;
    if(k){
      const dir=h&63,dx=offset*redAngles[dir],dy=offset*redAngles[dir+32];
      let blood=redFree(a-dx,b-dy,px,3.22,h);
      if(offset)blood=mx(blood,redFree(a+dx,b+dy,px,3.23,h>>>1));
      oR=mix(oR,1.28*blood,k)
    }
    oE=0.14;return
  }
  oE=0.87+(k?0.095*k*speck(x/10,y/10):0);
  oH=0.06;
  if(k)oH+=k*(wallRow(atan2(b,a),0.23*r+2.1,4,t-2.1,0.2,3.5,1.08,px,1.92,0.32,h,1)+
    wallRow(atan2(v,u),0.84*r,11,rad-0.84*r,0.035*r,4.6,1.46,px,1.73,0.3,h+1,0.93))
}
function scdCapsuleDepth(x,y){
  return 220+260*vnoise(x/840,y/1180,7160)+48*(vnoise(x/130,y/150,7161)-0.5)
}
function scdSpleen(x,y,px,d,o){
  const hilum=o.spl.sheath(x,y);
  if(hilum<165)return false;
  if(!o.remnant)scdSplenicRemnant(o);
  const rem=o.remnant,dep=-1000*sdf(rem.sh,x/1000,y/1000);
  if(dep<=0){
    gOrg='Mesentery';
    return periF(x,y,px,d,o)
  }
  const capsule=scdCapsuleDepth(x,y);
  if(dep<capsule){
    upperCapsule(x,y,px,0.87,rem,dep);
    gLab=scdLabel+'thickened splenic capsule';return
  }
  const band=abs(vnoise(x/1760,y/2450,7162)-0.5),
    scar=sstep(0.19,0.02,band),tone=vnoise(x/310,y/291,7163);
  gLab=scdLabel+'splenic fibrosis';
  // Siderotic nodules vary in size, shape and degree of mineralization.
  // Keep them clear of the thick capsule and of the native hilar sheaths.
  voro(x,y,1190,0.85,7164);
  const i=vI,j=vJ,u=vDx,v=vDy,r=vF,h=h2(i,j,7165),a=h2(i,j,7166),
    size=mn(180+487*h,cellInr(i,j,1190,0.85,7164)-14),
    edge=mn(dep-capsule,hilum-165);
  let load=0;
  if(size>115&&a>0.19&&r<size){
    const shade=vnoise(x/115,y/117,7167),coarse=vnoise(x/280,y/338,7168),
      fine=vnoise(x/39,y/43,7169),wall=mn(edge,size*(0.51+0.41*coarse+0.08*shade)-r),
      vessel=21+19*h2(i,j,7170);
    if(wall>0){
      // Keep an entire arterial profile or omit it at the capsule.
      if(a>0.47&&r<vessel){
        const cx=x-u,cy=y-v;
        if(-1000*sdf(rem.sh,cx/1000,cy/1000)>scdCapsuleDepth(cx,cy)+vessel*2&&o.spl.sheath(cx,cy)>165+vessel*2)
          return scdSplenicArteriole(x,y,px,u,v,vessel,hi(i,j,7173))
      }
      const iron=sstep(0,86,wall)*sstep(0.18,0.74,shade*0.68+0.32*fine);
      load=iron*(0.49+0.63*vnoise(x/14,y/17,7171));
      gLab=scdLabel+'siderotic nodule';
      const deposit=mn(wall-12,420*(coarse*0.63+shade*0.28+fine*0.21-0.74+0.12*h)),
        plate=deposit+13*(vnoise(x/15,y/12,7172)-0.5)+5*(vnoise(x/4,y/5,7176)-0.5);
      if(plate>0){
        athCalcium(x,y,px,plate);gLab=scdLabel+'dystrophic calcification';return
      }
    }
  }
  fibro(x,y,px,0.48+0.24*scar+0.19*tone+0.073*(vnoise(x/65,y/71,7177)-0.5),7162);
  if(load)scdSplenicIron(x,y,px,load)
}
