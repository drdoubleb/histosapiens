// Nodular sclerosis classic Hodgkin lymphoma. Four contiguous stations
// on the left, from the deep cervical chain to the mediastinum.
function chlNodes(){
  function node(name,x,y,a,b,angle,pitch){
    NEW(add(name,mkShape(ellP(x,y,a,b,angle),0.9,0.1),0,chlNode,
      {path:'chl',pitch,hil:nodeHilum(x,y,b,angle)}))
  }
  node('Level IV · Left lower jugular node',55.69,269,8.08,3.36,1.48,1742);
  node('Level VB · Left supraclavicular node',64.65,286.8,9.38,5.37,0.21,2131);
  node('Station 2L · Upper paratracheal node',15,320.75,7.54,3.81,1.84,1558);
  // The node curves around the subclavian artery alongside the arch.
  NEW(add('Station 6 · Para-aortic node',SP([[38.64,334.2],[39.25,331.71],[41.6,331.27],[43.87,332.36],
    [45.72,335.61],[46.5,339.74],[46,343.6],[43.37,344.25],[39.74,343.24],
    [37.96,341],[36.88,339.42],[36.44,337.82],[36.68,336.82],[37.62,336.12]],0.9,false,0.1),0,chlNode,
    {path:'chl',pitch:1949,hil:[43.37,344.25,0.15,-0.989]}))
}
const CHL='Hodgkin lymphoma · ';

// Irregular bands of collagen split the node into unequal nodules,
// continuous with a thick capsule. The same geometry at every power.
function chlField(x,y,o,depth){
  const u=x+768*(vnoise(x/1564,y/1337,3800)-0.5)+207*(vnoise(x/381,y/371,3826)-0.5),
    v=y+818*(vnoise(x/1430,y/1214,3801)-0.5)+181*(vnoise(x/342,y/318,3827)-0.5);
  unitBorder(0.8*u-0.6*v,0.6*u+0.8*v,o.pitch,0.94,3802,0.39*o.pitch,1);
  const band=-126+365*vnoise(x/1140,y/1002,3803)+65*(vnoise(x/175,y/181,3804)-0.5);
  return sMin(vBS-band,depth-128-188*vnoise(x/815,y/806,3805),228)
}

// Open nuclei with a dark membrane. One large inclusion-like pink
// nucleolus with a halo in each half of the classic binucleate cell.
function chlNucleus(u,v,a,b,px,z,lac){
  const q=hyp(u/a,v/b),rim=sstep(0.72,0.97,q);
  let h=nucl(u,v,a,b,1,0,px,1.34,0.7);
  const d=hyp(u+0.94*(z-0.5),v-1.36*(z-0.5)),radius=(lac?1.25:1.68)+0.37*z,
    n=aa(radius-d,px)*nM,f=det(px,0.64,3);
  h=mix(h,0.66*h+0.65*rim*nM,f);
  h*=1-0.64*aa(radius+0.62-d,px)*f;
  oE+=n*(lac?0.65:0.98);oR+=0.27*n;
  return h+0.53*n
}

// Only scattered large cells are neoplastic. In the lacunar variant
// pale cytoplasm shrinks back from an irregular clear space on fixation.
function chlLarge(x,y,px,dx,dy,i,j,r){
  const a=TAU*h2(i,j,3806),c=cos(a),s=sin(a),z=h2(i,j,3807),k=h2(i,j,3808),
    lac=k<0.56,mono=k>0.84,u=(dx*c+dy*s)*16/r,v=(dy*c-dx*s)*16/r,
    edge=hyp(u,v*(1.04+0.18*z))+1.52*(vnoise(x/7,y/7,3809)-0.5),
    m=aa(15.1-edge,px),gap=lac?aa(edge-12.2-0.09*u-3.16*(vnoise(x/4,y/4,3810)-0.5),px):0;
  if(!m)return;
  if(m>0.5)gLab=CHL+(lac?'lacunar cell':mono?'mononuclear Hodgkin cell':'Reed–Sternberg cell');
  oE=mix(oE,lac?0.227-0.212*gap:0.45,m);
  oH=0.076*m*(1-gap);
  if(mono){
    oH+=chlNucleus(u+0.97,v+0.12*u,6.1,6.98,px,z,false);
  }else{
    const sign=u<0?-1:1;
    if(lac){
      const b=v+1.12+(z-0.5)*0.87*u,p=hyp(u,0.91)-3.46+(0.22+0.084*z)*b-0.012*b*b,
        side=sstep(-1,1,u);
      oH+=chlNucleus(p,b,3.53,5.18+2.26*(side-0.5)*(z-0.5),px,mix(z,1-z,side),true)
    }else{
      const tilt=v+sign*(z-0.5)*2.84,p=abs(u)-5.15+0.39*sin(0.51*tilt);
      oH+=chlNucleus(p,tilt,4.63,6.02+sign*(z-0.5),px,sign<0?z:1-z,false)
    }
  }
}

// At each size, leave out a whole profile if its centre would place
// part of it in a larger cell. Cache these decisions at fixed slide
// coordinates so that even nuclei across a cell boundary stay intact.
let chlSites=null;
function chlClear(x,y,o,r){
  voro(x,y,89,0.56,3815);
  if(vF>=18.3+r)return true;
  const d=vF,rad=chlRadius(vI,vJ,2,o);
  return !rad||d>rad+r
}
function chlRadius(i,j,kind,o){
  const k=3*(kind*256+((i+17*j)&255));
  if(!chlSites)chlSites=new Float64Array(3*256*3);
  const p=chlSites;
  if(p[k]===i&&p[k+1]===j)return p[k+2];
  const size=kind===2?89:kind?22:6.43,jit=kind===2?0.56:kind?0.48:0.83,sd=kind===2?3815:kind?3818:3812,
    h=hi(i,j,sd),u=(i+0.5+((h&65535)/65536-0.5)*jit)*size,
    v=(j+0.5+((h>>>16)/65536-0.5)*jit)*size,x=kind===1?0.6*u-0.8*v:u,y=kind===1?0.8*u+0.6*v:v;
  let r=0;
  if(!kind){
    const z=h2(i,j,3811);
    if(z<chlDensity(x,y)&&chlClear(x,y,o,2.72)){
      voro(0.6*x+0.8*y,0.6*y-0.8*x,22,0.48,3818);
      const d=vF,rad=d>11?0:chlRadius(vI,vJ,1,o);
      if(!rad||d>rad+2.65)r=nucFit(i,j,size,jit,sd,2.84+0.51*(h2(i,j,3813)-0.5))
    }
  }else if(kind===2){
    if(h2(i,j,3816)<0.55&&chlRoom(x,y,o)>64)r=13.7+4.58*h2(i,j,3817)
  }else{
    const t=h2(i,j,3819);
    if(t<0.55){
      const rad=t<0.054+0.235*vnoise(x/98,y/132,3821)?6.3:t<0.36?5:t<0.53?7.2:8.2;
      if(cellInr(i,j,size,jit,sd)>rad&&chlClear(x,y,o,rad)&&chlRoom(x,y,o)>26)r=rad
    }
  }
  p[k]=i;p[k+1]=j;p[k+2]=r;
  return r
}
function chlRoom(x,y,o){
  return sMin(chlField(x,y,o,-1000*sdf(o.sh,x/1000,y/1000)),hyp(x-o.hil[0]*1000,y-o.hil[1]*1000)-819,189)
}
function chlDensity(x,y){
  return 0.59+0.36*vnoise(x/233,y/271,3824)+0.28*vnoise(x/82,y/101,3825)
}
function chlSmall(dx,dy,i,j,px,o){
  const r=chlRadius(i,j,0,o);
  if(!r)return 0;
  const h=nucl(dx,dy,r,r*(0.83+0.16*h2(i,j,3811)),1,0,px,2.18+0.49*h2(i,j,3814),0.14);
  if(nM>0.5&&px<1.65)gLab='Small lymphocyte';
  return h
}

// A second, independently rotated scatter of cells. Vary the proportion
// of eosinophils across the field and include scattered small vessels.
function chlInfiltrate(x,y,px,o){
  oE+=0.283;
  voro(x,y,89,0.56,3815);
  if(vF<18.3){
    const dx=vDx,dy=vDy,i=vI,j=vJ,d=vF,r=chlRadius(i,j,2,o);
    if(d<r){chlLarge(x,y,px,dx,dy,i,j,r);return}
  }
  voro(0.6*x+0.8*y,0.6*y-0.8*x,22,0.48,3818);
  if(vF<8.2){
    const u=0.6*vDx-0.8*vDy,v=0.8*vDx+0.6*vDy,i=vI,j=vJ,d=vF,rad=chlRadius(i,j,1,o);
    if(d<rad){
      const a=TAU*h2(i,j,3820);
      if(rad===6.3){oE=0;leuko(u,v,d,px,0.945+0.046*h2(i,j,3822));oR*=0.84;return}
      if(rad===5){oH=plasmaCell(u,v,px,1,5,a);return}
      if(rad===7.2){
        const b=u*cos(a)+v*sin(a),c=v*cos(a)-u*sin(a);
        oH=0.066+nucl(b+1.34,c-0.102*b*(b+2.9),3.89,2.71,1,0,px,1.64,0.69);
        oE=0.405+0.135*speck(x,y);gLab='Histiocyte';return
      }
      oE=0;vesselRing(x,y,px,u,v,d,rad,2.1,i+j*17);gLab='Small blood vessel';return
    }
  }
  voro2(x,y,6.43,0.83,3812);
  const u=wDx,v=wDy,i=wI,j=wJ,f=vF2;
  let hn=chlSmall(vDx,vDy,vI,vJ,px,o);
  if(f<4.9)hn=mx(hn,chlSmall(u,v,i,j,px,o));
  oH+=hn*(1-0.15*sstep(0.44,1.3,px)-0.08*sstep(1.3,3.7,px))
}

function chlNode(x,y,px,d,o){
  const depth=-1000*d,q=hyp(x-o.hil[0]*1000,y-o.hil[1]*1000);
  if(q<750){lnHilum(x,y,px,q,o);return}
  const f=sMin(chlField(x,y,o,depth),q-819,189),k=sstep(-28,56,f);
  if(k<1){
    if(depth<135){gLab=CHL+'thickened capsule';fibroD(x,y,px,0.78-0.042*sstep(4,16,px),o,depth)}
    else{gLab=CHL+'collagen band';fibro(x,y,px,0.737-0.035*sstep(4,16,px),3823)}
    if(!k)return
  }
  const bh=oH,be=oE,base=gLab,
    density=chlDensity(x,y),
    w=det(px,1.24,6.8);
  oH=0;oE=0;gLab=CHL+'cellular nodule';
  if(w)chlInfiltrate(x,y,px,o);
  if(k<0.5)gLab=base;
  const h0=0.39*density,e0=0.261;
  oH=mix(bh,mix(h0,oH,w)+0.088*lowGrain(x,y),k);
  oE=mix(be,mix(e0,oE,w),k);
  oR*=w*k;oY+=0.051*(1-w)*k
}
