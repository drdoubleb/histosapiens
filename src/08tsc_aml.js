// Multifocal classic angiomyolipomas. Each expands from the cortex
// into the adjoining parenchyma, clear of the capsule and renal sinus.
function amlKidneys(right,left){
  function nodule(kid,x,y,a,b,t,lipid){
    const p=ellP(x,y,a,b,t);
    for(let i=0;i<p.length;i+=2){
      const u=TAU*i/p.length,s=1+0.055*sin(3*u+x)+0.033*cos(5*u+y)+0.018*sin(7*u);
      p[i]=x+s*(p[i]-x);p[i+1]=y+s*(p[i+1]-y)
    }
    NEW(add('Kidney',mkShape(p,1.31,0.24),0.94,tscRenal,
      {path:'aml-renal',kid,cx:x*1000,cy:y*1000,lipid}));
    ORG.splice(ORG.indexOf(kid),0,ORG.pop())
  }
  nodule(right,-78.4,710.7,8.9,7.9,0.2,0.02);
  nodule(right,-100,747.3,4.8,3.75,0.2,0.12);
  nodule(right,-96.6,781,5.55,4.66,0.2,-0.065);
  nodule(left,91,705,7.4,5.8,0.3,0.065);
  nodule(left,101.4,738.6,4.8,5.1,0.2,-0.025);
  nodule(left,87,782,6.9,5.3,-0.4,0.105)
}
const tscRenalLabel='Angiomyolipoma · ';
function tscRenal(x,y,px,d,o){
  let D=-1000*d;
  if(D<178){
    // Inverse radial displacement. The first 100 µm outside the mass
    // contain nearly 170 µm of the original tubules. The shift and its
    // derivative reach zero together in undisturbed parenchyma.
    const u=x-o.cx,v=y-o.cy,f=1+D/940,pull=330*f*f/hyp(u,v),
      a=x-u*pull,b=y-v*pull,k=o.kid;
    if(D> -178&&kjQ(k,a,b)>180){
      // Bend the boundary around displaced glomeruli. Test the centre
      // in the original tissue, then return it to the compressed rim.
      voro(a,b,650,0.85,80);
      if(vF<156&&h2(vI,vJ,81)<0.72){
        const r=mn(86+24*h2(vI,vJ,82),cellInr(vI,vJ,650,0.85,80)-14)+16,
          X=a-vDx,Y=b-vDy,offset=330/hyp(X-o.cx,Y-o.cy),
          outside=sdf(o.sh,(X+(X-o.cx)*offset)/1000,(Y+(Y-o.cy)*offset)/1000)>0;
        D=outside?sMin(D,vF-r,23):sMax(D,r-vF,23)
      }
      if(D<=0){renalCortex(a,b,px,k,60-D,false);tscRim(D);return}
    }
    if(D<=0){
      kidney(a,b,px,sdf(k.sh,a/1000,b/1000),k);
      // In the medulla the ends of the displaced strips taper into
      // a little wavy interstitial collagen against the mass.
      if(D> -64){
        const edge=sstep(-42*vnoise(x/162,y/157,13408)-15,0,D),e=oE,h=oH;
        oE=oH=0;fibroD(x,y,px,0.64,o,-D);
        oE=mix(e,oE,edge);oH=mix(h,oH,edge);oR*=1-edge;
        if(edge>0.5)gLab='Compressed interstitium'
      }
      tscRim(D);return
    }
  }
  const detail=detL(px,18,114);
  if(detail){
    tscTriphasic(x,y,px,D,o);
    oE*=1-0.052*sstep(0.5,6,px)
  }
  if(detail<1){
    if(detail<0.5)gLab='Renal angiomyolipoma';
    const adipose=0.76*sstep(0.32,0.71,tscLipid(x,y)+o.lipid);
    oE=mix(0.621-0.685*adipose,oE,detail);
    oH=mix(0.114-0.104*adipose,oH,detail);
    oR=mix(0.031,oR,detail);
    if(stainMode==='sma'||stainMode==='hmb45')
      oMarker=mix((stainMode==='sma'?0.68:0.156)*(1-adipose),oMarker,detail)
  }
}
function tscRim(D){
  if(D> -410&&(gLab==='Proximal tubule'||gLab==='Distal tubule'||gLab==='Collecting duct'))
    gLab=tscRenalLabel+'compressed '+gLab.toLowerCase()
}
function tscLipid(x,y){
  return 0.57*vnoise(x/928,y/740,13400)+0.43*vnoise(x/235,y/313,13401)
}
// Extend a patch of positive cytoplasm along its own spindle nucleus.
// Within 10 µm of the wall, tscWallN just cached both contributing
// sites within 9 µm. Elsewhere use the direction of the smusF bundle.
function tscMyoidCell(x,y,dx,dy,i,j,atVessel){
  const d=dx*dx+dy*dy;
  if(d>=81)return 0;
  let side;
  if(atVessel){
    const s=tscSites,k=((i+7*j)&31)*10;
    if(!s[k+4])return 0;
    side=dy*s[k+7]-dx*s[k+8]
  }else{
    if(h2(i,j,53)>=0.6)return 0;
    fibDir(x-dx,y-dy);side=dy*fbC-dx*fbS
  }
  return sstep(81,28,d+2.75*side*side)*(0.44+0.56*h2(i,j,13415))
}
// Mask the spindle nuclei drawn by smusF or tscWallN, then fade to
// the fraction of cytoplasm left in an unresolved bundle. Hyalinized
// regions have fewer myoid cells available to bind either antibody.
function tscMyoidMarker(x,y,px,gap,glass){
  const sma=stainMode==='sma';
  if(!sma&&stainMode!=='hmb45')return;
  const wall=sstep(2,-26,gap),w=det(px,2,5),
    cyto=mix(0.92-0.09*wall,1-sstep(0.11,0.84,oH),w)*(1-0.88*glass),
    bundle=vnoise(x/61,y/77,13414),fibres=det(px,3,12)*(oE-0.668-0.162*wall);
  let cell=0;
  if(w){
    cell=tscMyoidCell(x,y,vDx,vDy,vI,vJ,gap<=10);
    if(vF2<9)cell=mx(cell,tscMyoidCell(x,y,wDx,wDy,wI,wJ,gap<=10))
  }
  if(sma){
    oMarker=cyto*c01(0.49+0.41*bundle+0.104*wall+1.52*fibres+0.21*mix(0.246+0.122*wall,cell,w))
  }else{
    // Patchy melanocytic differentiation in perivascular myoid
    // cells and scattered fascicles. The inner media favors SMA.
    const rim=sstep(129,8,abs(gap+4)),field=sstep(0.38,0.89,bundle+0.22*rim),
      focus=(0.018+0.77*field+0.19*rim)*(1-0.67*wall);
    let stain=0.57*focus;
    if(w){
      const grain=0.32+0.68*sstep(-0.56,0.59,speck(x/0.84,y/0.78)),
        broad=0.43+0.54*vnoise(x/11,y/12,13416)+1.6*fibres;
      stain=mix(stain,c01(focus*grain*(broad+cell*0.97)),w)
    }
    oMarker=cyto*stain
  }
}
function tscMyoid(x,y,px,gap=220){
  gLab=tscRenalLabel+'smooth muscle';
  smusF(x,y,px,true);oH+=0.046;oE+=0.048;
  if(immuneStain)tscMyoidMarker(x,y,px,gap,0)
}
// Pick the component at each fat cell's centre. The rounded corners
// leave room for fine bundles of spindle cells between adipocytes.
function tscTriphasic(x,y,px,D,o){
  const gap=tscVessel(x,y,px,o);
  if(gap<=0)return;
  if(D>8&&gap>10){
    fatSeed(x,y,10);
    const a=fcX,b=fcY;
    if(tscLipid(a,b)+o.lipid>0.505+0.225*(h2(fcI,fcJ,13402)-0.5)
        &&(gap>156||tscVessel(a,b,0,o)>61)
        &&(D>240||sdf(o.sh,a/1000,b/1000)<-0.086)){
      fatIn(x,y,px,tscRenalLabel+'mature fat',tscMyoid);
      if(immuneStain)oMarker*=aa(-fcD,mn(12,px));
      return
    }
  }
  tscMyoid(x,y,px,gap)
}
// The outer contour and its eccentric lumen each have their own folds.
// Keep their slopes so muscle bundles can turn with either surface and
// the endothelium stays thin even on the steep side of a fold.
let tscInner=0,tscInnerSlope=0,tscOuterSlope=0;
function tscProfile(a,R,phase,seed,fill){
  const n=6+Math.round(R/30),t=n*a/TAU,m=0.085+0.075*(seed&255)/255,
    outer=R*(1+m*cos(2*a)+0.055*sin(3*a+phase)+0.15*(vn1pd(t,n,seed)-0.5));
  if(fill){
    tscOuterSlope=R*(-2*m*sin(2*a)+0.165*cos(3*a+phase)+0.15*vnD*n/TAU);
    const k=3+(seed>>>8)%3,
      q=fill*(1+0.21*cos(a+2)+0.105*sin(k*a)+0.36*(vn1pd(t,n,seed+2)-0.5));
    tscInner=outer*q;
    tscInnerSlope=tscOuterSlope*q+outer*fill*(-0.21*sin(a+2)+0.105*k*cos(k*a)+0.36*vnD*n/TAU)
  }
  return outer
}
function tscGlass(x,y,seed){
  return sstep(0.53,0.87,vnoise(x/87,y/79,seed+4))
}
// Use the same jittered sites as smusF on both sides of the wall. Set
// each nucleus's orientation and dimensions once, at its own centre.
// Bundles split and turn into the adjacent fascicles at different depths.
// Cache a few nearby sites across a row of pixels. Reconstruct both
// centres from the lattice so the first pixel to visit a site is immaterial.
const tscSites=new Float64Array(32*10);
function tscWallN(px,dx,dy,i,j,I,J,R,phase,seed,fill){
  const d=dx*dx+dy*dy;
  if(d>81)return 0;
  const s=tscSites,k=((i+7*j)&31)*10;
  if(s[k]!==i||s[k+1]!==j||s[k+2]!==seed||s[k+3]!==R){
    s[k]=i;s[k+1]=j;s[k+2]=seed;s[k+3]=R;
    s[k+4]=tscSite(k,i,j,I,J,R,phase,seed,fill)
  }
  return d<s[k+4]?nucl(dx,dy,s[k+5],s[k+6],s[k+7],s[k+8],px,s[k+9],0.3):0
}
function tscSite(k,i,j,I,J,R,phase,seed,fill){
  const h=hi(i,j,52),z=hi(I,J,13403),s=tscSites,
    x=(i+0.5+((h&65535)/65536-0.5)*0.9)*13,y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*13,
    u=x-(I+0.5+((z&65535)/65536-0.5)*0.9)*732,v=y-(J+0.5+((z>>>16)/65536-0.5)*0.9)*732,
    th=atan2(v,u),r=hyp(u,v),outer=tscProfile(th+phase,R,phase,seed,fill),occ=h2(i,j,53);
  if(r>=outer){
    if(occ>=0.6)return 0;
    fibDir(x,y);s[k+5]=5.2;s[k+6]=1.4;s[k+7]=fbC;s[k+8]=fbS;s[k+9]=1.75;
    return 6.7*6.7
  }
  const clearance=(r-tscInner)*tscInner/hyp(tscInner,tscInnerSlope)-1.24;
  if(clearance<1.92)return 0;
  const glass=tscGlass(x,y,seed),depth=(r-tscInner)/(outer-tscInner),
    bundle=vnoise(x/42,y/39,seed+5),w=1-sstep(0.32+0.48*bundle,1,depth);
  if(occ>=0.6+w*(0.37-0.71*glass))return 0;
  const slope=mix(tscInnerSlope,tscOuterSlope,sstep(0.12,0.89,depth)),
    tangent=th+atan2(r,slope),turn=(bundle-0.5)*0.89+(h2(i,j,13410)-0.5)*0.51;
  let angle=tangent+turn*sstep(0,0.32,depth);
  if(w<1){
    fibDir(x,y);
    angle+=0.5*(1-w)*wrapA(2*(atan2(fbS,fbC)-angle))
  }
  const a=mix(5.2,nucFit(i,j,13,0.9,52,5.4+1.75*h2(i,j,13411)),w),
    b=1.4+w*0.88*h2(i,j,13412);
  if(clearance<8&&clearance<hyp(b,a*sin(angle-th-atan2(tscInner,tscInnerSlope)))+0.55)return 0;
  s[k+5]=a;s[k+6]=b;s[k+7]=cos(angle);s[k+8]=sin(angle);s[k+9]=1.75+w*(0.68*h2(i,j,13413)-0.29);
  return 81
}
// A vessel must fit within its own territory and within the nodule.
// With px = 0, only measure the distance to muscle.
function tscVessel(x,y,px,o){
  voro(x,y,732,0.9,13403);
  if(vF>490)return 220;
  const i=vI,j=vJ,u=vDx,v=vDy,z=h2(i,j,13404),
    reach=mn(cellInr(i,j,732,0.9,13403),-1000*sdf(o.sh,(x-u)/1000,(y-v)/1000)),
    R=mn(51+207*z*z,0.72*(reach-22));
  if(R<33||vF>R*1.29+156)return 220;
  const phase=TAU*h2(i,j,13405),th=atan2(v,u),r=vF,seed=hi(i,j,13407),
    fill=px&&r<R*1.29+10?0.29+0.33*h2(i,j,13406):0,
    outer=tscProfile(th+phase,R,phase,seed,fill),g=r-outer;
  if(!fill||g>10)return g;
  const speed=hyp(tscInner,tscInnerSlope),h=(r-tscInner)*tscInner/speed;
  if(h< -1.24){
    blood(x,y,px);gLab=tscRenalLabel+'vascular lumen';return g
  }
  if(h<1.24){
    const count=mx(4,Math.round(TAU*R*fill/19)),w=det(px,1.4,5);
    oE=0.48;oH=0.024+mix(0.19,w?ringN(th,speed,h,0,count,0.95,mn(4.2,0.31*TAU*speed/count),px,1.9,0.24,seed):0,w);
    gLab=tscRenalLabel+'endothelium';return g
  }
  const wall=sstep(0,mn(19,0.47*(outer-tscInner)),-g),glass=wall*tscGlass(x,y,seed),
    w=det(px,2,5);
  oE=0.668+0.162*wall+0.137*glass;
  if(px<12){
    const fold=vnoise((r-tscInner)/(outer-tscInner)*R*(1-fill)/5.5,(x+y)/43,seed+3);
    oE+=det(px,3,12)*((0.26-0.16*wall)*(fibTex(x,y)-0.5)+0.34*wall*(fold-0.5))
  }
  if(px>4)oE+=0.083*sstep(4,8,px)*lowGrain(x,y);
  let H=0;
  if(w){
    voro2(x,y,13,0.9,52);
    H=tscWallN(px,vDx,vDy,vI,vJ,i,j,R,phase,seed,fill);
    if(vF2<9)H=mx(H,tscWallN(px,wDx,wDy,wI,wJ,i,j,R,phase,seed,fill))
  }
  oH=0.046+mix(0.085+0.069*wall-0.104*glass,H,w);
  if(immuneStain)tscMyoidMarker(x,y,px,g,glass);
  gLab=tscRenalLabel+(g<=0?'thick vessel wall':'smooth muscle');
  return mn(0,g)
}
