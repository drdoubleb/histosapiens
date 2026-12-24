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
    oR=mix(0.031,oR,detail)
  }
}
function tscRim(D){
  if(D> -410&&(gLab==='Proximal tubule'||gLab==='Distal tubule'||gLab==='Collecting duct'))
    gLab=tscRenalLabel+'compressed '+gLab.toLowerCase()
}
function tscLipid(x,y){
  return 0.57*vnoise(x/928,y/740,13400)+0.43*vnoise(x/235,y/313,13401)
}
function tscMyoid(x,y,px){
  gLab=tscRenalLabel+'smooth muscle';
  smusF(x,y,px,true);oH+=0.046;oE+=0.048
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
      fatIn(x,y,px,tscRenalLabel+'mature fat',tscMyoid);return
    }
  }
  tscMyoid(x,y,px)
}
// A vessel must fit within its own territory and within the nodule.
// Vary the thickness eccentrically and carry the muscle layers around
// the lobulated lumen. With px = 0, only measure the distance to muscle.
function tscVessel(x,y,px,o){
  voro(x,y,732,0.9,13403);
  if(vF>490)return 220;
  const i=vI,j=vJ,u=vDx,v=vDy,z=h2(i,j,13404),
    reach=mn(cellInr(i,j,732,0.9,13403),-1000*sdf(o.sh,(x-u)/1000,(y-v)/1000)),
    R=mn(51+207*z*z,0.72*(reach-22));
  if(R<33||vF>R*1.29+156)return 220;
  const phase=TAU*h2(i,j,13405),th=atan2(v,u),a=th+phase,r=vF,
    outer=R*(1+0.134*cos(2*a)+0.071*sin(3*a+phase)+0.048*cos(5*a)),
    g=r-outer;
  if(!px||g>0)return g;
  const fill=0.29+0.33*h2(i,j,13406),
    lumen=outer*fill*(1+0.215*cos(a+2)+0.15*sin(4*a)+0.063*cos(7*a)),
    h=r-lumen;
  if(h< -1.24){
    blood(x,y,px);gLab=tscRenalLabel+'vascular lumen';return g
  }
  const w=det(px,1.4,5),seed=hi(i,j,13407);
  if(h<1.24){
    oE=0.48;oH=0.024+mix(0.19,w?ringN(th,r,h,0,mx(5,Math.round(TAU*R*fill/19)),0.96,4.2,px,1.9,0.24,seed):0,w);
    gLab=tscRenalLabel+'endothelium';return g
  }
  const layers=mx(2,Math.round(R*(1-fill)/7.5)),width=(outer-lumen-1.24)/layers,
    t=(h-1.24)/width,l=mn(layers-1,floor(t)),
    mean=R*(fill+(1-fill)*(l+0.5)/layers),count=mx(5,Math.round(TAU*mean/27));
  const glass=sstep(0.54,0.87,vnoise(x/118,y/111,13409));
  oE=0.765+0.12*glass+(px<12?(0.2*(fibTex(x,y)-0.5)-0.074*cos(TAU*t))*det(px,2,12):0);
  oH=0.043+(1-0.73*glass)*mix(0.13,w?ringN(th,r,h,1.24+(l+0.5)*width,count,mn(1.68,0.36*width),6.7,px,1.8,0.31,seed+l+1):0,w);
  gLab=tscRenalLabel+'thick vessel wall';return g
}
