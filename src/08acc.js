// Right adrenocortical carcinoma. Most of the adrenal, including the
// vein entering the cava, remains visible below the mass. The fine
// outline of the invasive tongue is only needed on an open case.
function addACC(){
  const sh=mkShape(crSpline([[-64.4,669.3],[-60.1,660.8],[-56,656.4],[-51.8,654.8],
    [-47.1,655.9],[-44.8,659.8],[-44.2,664.1],[-45.4,670.1],[-47.6,673.4],
    [-50.5,675.8],[-51.8,678.7],[-55.1,680.2],[-60.6,681.9],[-64.8,681.6],
    [-67.9,678.1],[-67.1,673.8]],true,0.36),2.4,0.21);
  NEW(add('Adrenal gland',sh,2.1,accMass,{path:'acc',tcl:accPrepare}));
  NEW(add('Adrenal gland',S.adR,0,accRemnant,{path:'acc',mass:sh,tcl:accCortex}))
}
function accPrepare(o){
  if(o.tip)return;
  retainFields(o,'tip');
  // A narrow tongue passes through the fibrous capsule and expands
  // again in the adjacent fat.
  o.tip=mkShape(crSpline([[-45.25,663.43],[-44.8,663.6],[-44.51,663.84],[-44.16,663.79],
    [-43.94,663.65],[-43.71,663.43],[-43.39,663.42],[-43.25,663.56],[-43.1,663.47],
    [-42.86,663.56],[-42.78,663.75],[-42.89,663.93],[-42.63,664.15],[-42.75,664.43],
    [-43.04,664.56],[-43.08,664.76],[-43.32,664.83],[-43.57,664.66],[-43.79,664.31],
    [-44.11,664.23],[-44.56,664.35],[-44.91,664.62],[-45.36,664.72]],true,0.055),0.72,0.032)
}
// Trace the residual gland once for this case. The cortical zones
// follow the underside of the capsule all the way across the apex.
function accCortex(o){
  if(o.cortex)return;
  retainFields(o,'cortex');
  const edge=traceF((X,Y)=>mx(sdf(o.sh,X,Y),-sdf(o.mass,X,Y)),-73,680,-55,698,0.065,true);
  o.cortex={sh:mkShape(thin(edge,0.0006),3,0.09,true)}
}
function accRemnant(x,y,px,d,o){
  const depth=sdf(o.cortex.sh,x/1000,y/1000);
  // The medullary vein cache is indexed only by position. The same
  // coordinates on the normal slide can be deeper in the medulla.
  if(depth< -1.7)adVI=1e9;
  adrenal(x,y,px,mn(0,depth),o.cortex);
  if(depth< -1.7)adVI=1e9
}
const ACC='Adrenocortical carcinoma';
function accRim(x,y){
  return 314+240*vnoise(x/1340,y/1690,7320)+85*vnoise(x/344,y/513,7321)
}
function accTip(x,y,o){
  return x> -45900&&y>662900&&y<665400?-1000*sdf(o.tip,x/1000,y/1000):-1000
}
// Gap to necrosis and to a pool of blood, in approximate microns.
// Check the same fields at the center of each nearby tumor cell.
function accGap(x,y,broad,patch,fine){
  const u=x+56300,v=y-669400;
  return hyp(1.19*u+0.48*v,0.84*v)-4560+6430*(broad-0.5)+1980*(patch-0.5)+597*(fine-0.5)
}
function accPool(x,y,patch,fine,gap){
  return mx(gap-2560,1000*(0.693-0.52*vnoise(x/1340,y/1221,7326)-0.32*patch-0.16*fine))
}
function accRoom(x,y,o,r){
  const dep=sMax(-1000*sdf(o.sh,x/1000,y/1000)-accRim(x,y),accTip(x,y,o),148);
  if(dep<1.46*r)return false;
  const patch=vnoise(x/675,y/544,7324),fine=vnoise(x/298,y/174,7325),
    gap=accGap(x,y,vnoise(x/2180,y/1540,7323),patch,fine);
  return gap>8*r&&accPool(x,y,patch,fine,gap)>2.6*r
}
function accMass(x,y,px,d,o){
  const tip=accTip(x,y,o),dep=sMax(-1000*d-accRim(x,y),tip,148);
  if(dep<=0){
    const outer=sMax(-1000*d,tip+31,89);
    if(outer<0){
      // Let each adjacent adipocyte close against the fibrous rim.
      if(outer< -108||y>680000&&sdf(S.adR,x/1000,y/1000)<0)return false;
      fatLob(x,y,px,-outer);gOrg='Perirenal fat';return
    }
    fibroD(x,y,px,(0.63+0.2*vnoise(x/171,y/196,7322))*(1-0.05*sstep(1,8,px)),tip+31> -1000*d?o.tip:o.sh,outer);
    gLab=ACC+' · fibrous capsule';return
  }
  const breach=tip>0&&d> -0.49;
  gLab=breach?ACC+' · capsular invasion':ACC;
  // Geographic necrosis with hemorrhage in and around the dead areas.
  const broad=vnoise(x/2180,y/1540,7323),patch=vnoise(x/675,y/544,7324),
    fine=vnoise(x/298,y/174,7325),
    gap=accGap(x,y,broad,patch,fine),pool=accPool(x,y,patch,fine,gap);
  if(pool<0){
    blood(x,y,px);oR*=1-0.055*sstep(1,4,px);gLab=ACC+' · hemorrhage';return
  }
  if(gap<0)return geographicNecrosis(x,y,px,gap,ACC+' · geographic necrosis');
  const clear=sstep(0.51,0.82,0.58*broad+0.26*patch+0.16*fine);
  accSheets(x,y,px,clear,dep<30||gap<270||pool<170?o:null,breach)
}

// Broad, irregular trabeculae merge into sheets where the sinusoidal
// network thins out. Measure the space again at each nucleus.
function accChannel(x,y){
  const a=0.84*x+0.54*y,b=0.84*y-0.54*x;
  unitBorder(a+17*sin(b/48)+11*sin((b+a)/39),0.58*b+18*sin(a/63),85,0.93,7327,15,1);
  return vBS+5.7-16*vnoise(x/194,y/246,7328)-2.5*sin(y/65+x/77)+1.3*(vnoise(x/16,y/16,7338)-0.5)
}
function accSheets(x,y,px,clear,shell,breach){
  const architecture=detL(px,6,52),cells=detL(px,1.3,10);
  if(architecture){
    const channel=accChannel(x,y);
    if(channel<0){
      if(!breach)gLab=ACC+' · sinusoid';
      oE=0.095;oH=0.018;
      let red=0;
      if(cells){
        voro(x,y,6.78,0.49,7329);
        const dx=vDx,dy=vDy,key=hi(vI,vJ,7330),room=-accChannel(x-dx,y-dy);
        if(room>1.45&&(key&255)>27){
          const a=0.84*dx+0.54*dy,b=0.84*dy-0.54*dx;
          red=redCut(a*vNy-b*vNx,a*vNx+b*vNy,px,3.25,key,mn(0.87,room/4))
        }
      }
      oR=mix(0.286,1.96*red,cells)-0.11*cells*(1-cells)
    }else if(channel<1.5){
      const t=atan2(vDy,vDx)*2.7+8.5,k=floor(t),a=(t-k-0.5)*vF/2.7;
      oE=0.62;oH=mix(0.21,0.046+(h2(vI+k,vJ,7331)<0.62?nucl(a,channel-0.76,4.4,0.74,1,0,px,2.1,0.25):0),cells)
    }else accCells(x,y,px,clear,cells,shell,breach)
  }
  if(architecture<1){
    oH=mix(0.187,oH,architecture);oE=mix(0.476-0.20*clear,oE,architecture);
    oY=mix(0.035,oY,architecture);oR*=architecture
  }
}

// Granular eosinophilic cytoplasm with patches of finely vacuolated
// cells. Coarse chromatin, deep nuclear folds and prominent nucleoli
// distinguish the tumor from the preserved cortex along its lower edge.
function accCells(x,y,px,clear,w,shell,breach){
  let h=0,e=0;
  if(w){
    unitBorder(0.8*x-0.6*y,0.6*x+0.8*y,17.3,0.84,7332);
    const i=vI,j=vJ,dx=vDx,dy=vDy,edge=vB,f=vF,
      cx=x-0.8*dx-0.6*dy,cy=y+0.6*dx-0.8*dy,
      z=h2(i,j,7333),q=h2(i,j,7334),a=PI*h2(i,j,7335),
      c=cos(a),s=sin(a),u=dx*c+dy*s,v=dy*c-dx*s,
      r=mn(cellInr(i,j,17.3,0.84,7332)-0.17,3.58+2.68*q+3.18*q*q*q),
      lipid=c01(clear+0.93*(z-0.64));
    e=0.55+0.18*z-0.33*lipid+0.19*speck(x/1.84,y/1.97)+0.22*line(edge,0.56,px)-0.075*sstep(0.25,1.36,edge);
    h=0.062+0.064*z;
    if(lipid>0.08&&px<2.6){
      voro(x,y,3.9,0.91,7336);
      e+=lipid*det(px,0.71,2.6)*(0.139-0.41*aa(1.42-vF,px))
    }
    if(f<r+px&&r>2.62&&accChannel(cx,cy)>1.6+1.3*r&&(!shell||accRoom(cx,cy,shell,r))){
      const t=h2(i,j,7337);
      if(t<0.013&&r>5.14){
        // Two or three ragged chromosome groups in anaphase.
        const b=t<0.005?mx(u,0.866*abs(v)-0.5*u):abs(u),
          l=t<0.005&&b>u?abs(0.5*abs(v)+0.866*u):abs(v),
          m=aa(1.32-hyp(b-0.62*r+0.035*l*l,0.51*l)+0.94*speck(0.73*u,v)+0.35*sin(5*l+2*b),px);
        h+=3.61*m;
        if(m>0.36&&px<2&&!breach)gLab=ACC+(t<0.005?' · atypical mitosis':' · mitotic figure')
      }else{
        const b=r*(0.65+0.31*z),
          n=nucl(u,v+0.91*q*sin(0.68*u+5*t),r,b,1,0,px,1.83+0.93*t,0.24+0.74*q);
        h+=n;e-=0.31*nM;
        if(nM>0.5&&px<2&&!breach)gLab=ACC+(r>6.23?' · pleomorphic nucleus':' · tumor nucleus');
        if(nM>0&&q>0.43&&px<1.9){
          const dot=aa(0.64+0.73*q-hyp(u+0.18*r,v-0.23*b),px)*det(px,0.44,1.9);
          h+=1.08*dot;e+=0.68*dot;
          if(dot>0.4&&!breach)gLab=ACC+' · prominent nucleolus'
        }
      }
    }
  }
  oH=mix(0.219,h,w)-0.091*w*(1-w);oE=mix(0.498-0.225*clear,e,w);oY=0.015*(1-w)
}
