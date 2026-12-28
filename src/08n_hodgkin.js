// Nodular sclerosis classic Hodgkin lymphoma. Four contiguous stations
// on the left, from the deep cervical chain to the mediastinum.
function chlNodes(){
  function node(name,x,y,a,b,angle,pitch){
    return NEW(add(name,mkShape(ellP(x,y,a,b,angle),0.9,0.1),0,chlNode,
      {path:'chl',pitch,hil:nodeHilum(x,y,b,angle)}))
  }
  node('Level IV · Left lower jugular node',55.69,269,8.08,3.36,1.48,1742);
  // Reuse the very same outline and hilum for the other enlarged nodes at this station.
  const shared=node('Level VB · Left supraclavicular node',64.65,286.8,9.38,5.37,0.21,2131);
  NEW(add(shared.name,shared.sh,0,flNode,{path:'fl',pitch:588,hil:shared.hil}));
  for(const path of ['mcl','sll','nmzl'])
    NEW(add(shared.name,shared.sh,0.42,smallBNode,{path,hil:shared.hil}));
  NEW(add(shared.name,shared.sh,0.42,lplNode,{path:'lpl',hil:shared.hil}));
  NEW(add(shared.name,shared.sh,0.42,lpNode,{path:'nlphl',hil:shared.hil}));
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
  // The large nucleolus is paler than the surrounding nuclear stain.
  if(stainMode==='pax5')oMarker=(nM-0.81*n)*(0.49+0.12*z);
  else if(stainMode==='ki67')oMarker=0.98*nM-0.22*n;
  return h+0.53*n
}

// Only scattered large cells are neoplastic. In the lacunar variant
// pale cytoplasm shrinks back from an irregular clear space on fixation.
function chlLarge(x,y,px,dx,dy,i,j,r){
  const a=TAU*h2(i,j,3806),c=cos(a),s=sin(a),z=h2(i,j,3807),k=h2(i,j,3808),
    lac=k<0.56,mono=k>0.84,u=(dx*c+dy*s)*16/r,v=(dy*c-dx*s)*16/r,
    edge=hyp(u,v*(1.04+0.18*z))+1.52*(vnoise(x/7,y/7,3809)-0.5),
    m=aa(15.1-edge,px),margin=lac?edge-12.2-0.09*u-3.16*(vnoise(x/4,y/4,3810)-0.5):edge-15.1,
    gap=lac?aa(margin,px):0;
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
  if(stainMode==='ki67'&&h2(i,j,3830)>0.91)oMarker=0;
  if(stainMode==='cd30'||(stainMode==='cd15'&&h2(i,j,3838)<0.77)){
    // The rim follows the contracted cytoplasm in a lacunar cell. Place
    // the Golgi crescent beside the single nucleus or between the two lobes.
    const cd30=stainMode==='cd30',gu=mono?v:u+3.1*(z-0.5),
      gv=(mono?u-8.43:v-(lac?5.2:5.83))+(mono?-0.079:0.074)*gu*gu,
      grain=speck(x,y),golgi=aa(2.33+0.69*grain-hyp(0.59*gu,gv),px+0.65),
      rim=aa((cd30?1.28:1.04)+0.58*speck(x/2,y/2)+margin,px+0.51),
      strength=cd30?0.98:0.59+0.21*z+0.15*grain,
      cyto=(cd30?0.24:0.11)*(0.75+0.58*z+0.28*grain);
    oMarker=m*(1-gap)*(1-nM)*mix(cyto,strength,mx(rim,golgi))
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
// Beside a band of collagen the small lymphocytes thin out one by one,
// each by its own place.
let chlO=null,chlEdge=false;
function chlStands(x,y,i,j){return h2(i,j,3840)<sstep(-28,56,chlRoom(x,y,chlO))}
function chlDensity(x,y){
  return 0.59+0.36*vnoise(x/233,y/271,3824)+0.28*vnoise(x/82,y/101,3825)
}
function chlSmall(dx,dy,i,j,px,o){
  const r=chlRadius(i,j,0,o);
  if(!r||chlEdge&&!cellOnce(i,j,3812,gX-dx,gY-dy,chlStands))return 0;
  const b=0.83+0.16*h2(i,j,3811),
    h=nucl(dx,dy,r,r*b,1,0,px,2.18+0.49*h2(i,j,3814),0.14);
  if(nodeStain){
    // Most small lymphocytes are T cells. Keep the small B cells in
    // register between CD20 and PAX5 as an internal intensity control.
    const isB=h2(i,j,3831)<0.22;
    if(stainMode==='pax5'?isB:stainMode==='ki67'&&h2(i,j,3832)<0.046){
      oMarker=mx(oMarker,nM*(0.94+0.06*h2(i,j,3833)))
    }else if(stainMode===(isB?'cd20':'cd3')||stainMode==='pd1'&&!isB&&h2(i,j,13718)<0.062){
      oMarker=mx(oMarker,surfaceDAB(r+1.03-hyp(dx,dy/b),px,h2(i,j,3834)))
    }else if(stainMode==='bcl2'){
      const cyto=aa(r+1.01-hyp(dx,dy/b),px+0.52);
      oMarker=mx(oMarker,cyto*(0.55+0.37*h2(i,j,3835)+0.14*speck(gX,gY)))
    }
  }
  if(nM>0.5&&px<1.65)gLab='Small lymphocyte';
  return h
}

// A second, independently rotated scatter of cells. Vary the proportion
// of eosinophils across the field and include scattered small vessels.
// Returns 1 inside a cell or vessel that hides the ground.
function chlInfiltrate(x,y,px,o){
  oE+=0.283;
  voro(x,y,89,0.56,3815);
  if(vF<18.3){
    const dx=vDx,dy=vDy,i=vI,j=vJ,d=vF,r=chlRadius(i,j,2,o);
    if(d<r){chlLarge(x,y,px,dx,dy,i,j,r);return 1}
  }
  voro(0.6*x+0.8*y,0.6*y-0.8*x,22,0.48,3818);
  if(vF<8.2){
    const u=0.6*vDx-0.8*vDy,v=0.8*vDx+0.6*vDy,i=vI,j=vJ,d=vF,rad=chlRadius(i,j,1,o);
    if(d<rad){
      const a=TAU*h2(i,j,3820);
      if(rad===6.3){
        oE=0;
        const c=leuko(u,v,d,px,0.945+0.046*h2(i,j,3822));
        // Granular CD15 in admixed eosinophils, sparing the nuclear lobes.
        if(stainMode==='cd15')oMarker=c*(1-c01(oH))*(0.32+0.53*c01(oR));
        oR*=0.84;return 1
      }
      if(rad===5){oH=plasmaCell(u,v,px,1,5,a);return 1}
      if(rad===7.2){
        const b=u*cos(a)+v*sin(a),c=v*cos(a)-u*sin(a);
        oH=0.066+nucl(b+1.34,c-0.102*b*(b+2.9),3.89,2.71,1,0,px,1.64,0.69);
        oE=0.405+0.135*speck(x,y);gLab='Histiocyte';return 1
      }
      oE=0;vesselRing(x,y,px,u,v,d,rad,2.1,i+j*17);gLab='Small blood vessel';return 1
    }
  }
  voro2(x,y,6.43,0.83,3812);
  const u=wDx,v=wDy,i=wI,j=wJ,f=vF2;
  let hn=chlSmall(vDx,vDy,vI,vJ,px,o);
  if(f<4.9)hn=mx(hn,chlSmall(u,v,i,j,px,o));
  // Keep membrane or cytoplasmic signal off either adjacent nucleus.
  if(stainMode==='cd20'||stainMode==='cd3'||stainMode==='pd1'||stainMode==='bcl2')oMarker*=1-c01(hn*(0.79-0.23*sstep(0.48,1.4,px)));
  oH+=hn*(1-0.15*sstep(0.44,1.3,px)-0.08*sstep(1.3,3.7,px));
  return 0
}

// Average DAB coverage in the mixed infiltrate as cells become unresolved.
function chlMeanMarker(x,y,px,o,density){
  switch(stainMode){
    case 'cd20':return 0.047*density;
    case 'cd3':return 0.201*density;
    case 'pd1':return 0.009*density;
    case 'pax5':return 0.033*density;
    case 'bcl2':return 0.169*density;
    case 'ki67':case 'cd15':case 'cd30':break;
    default:return 0
  }
  // Large positive cells remain visible after individual lymphocytes
  // disappear. Spread their signal into neighboring pixels as power falls.
  const cd15=stainMode==='cd15',ki=stainMode==='ki67',
    base=cd15?0.014:ki?0.012*density:0,
    mean=cd15?0.006:ki?0.008:0.011,w=det(px,14,40);
  if(!w)return base+mean;
  voro(x,y,89,0.56,3815);
  const i=vI,j=vJ,d=vF;
  let signal=0;
  if(d<15+px*0.5&&(!cd15||h2(i,j,3838)<0.77)&&(!ki||h2(i,j,3830)<=0.91)){
    const r=chlRadius(i,j,2,o);
    if(r){
      const radius=r*(h2(i,j,3808)<0.56?0.58:0.76);
      signal=aa(radius-d,px)*(ki?0.35:cd15?0.33:0.48)
    }
  }
  return base+mix(mean,signal,w)
}
function chlNode(x,y,px,d,o){
  const depth=-1000*d,q=hyp(x-o.hil[0]*1000,y-o.hil[1]*1000);
  if(q<750){lnHilum(x,y,px,q,o);return}
  const f=sMin(chlField(x,y,o,depth),q-819,189),k=sstep(-28,56,f);
  if(k<1){
    // Only the ground blends into the infiltrate. The fibroblasts give
    // way one by one, like the lymphocytes on the other side.
    if(f>-38&&px<CELL_PX)cellEdge=true;
    fibFew=1-k;
    if(depth<135){gLab=CHL+'thickened capsule';fibroD(x,y,px,0.78-0.042*sstep(4,16,px),o,depth)}
    else{gLab=CHL+'collagen band';fibro(x,y,px,0.737-0.035*sstep(4,16,px),3823)}
    fibFew=1;cellEdge=cellTry;
    if(!k)return
  }
  const bh=oH,be=oE,base=gLab,spindle=k<1?fibNuclei(px):0,
    density=chlDensity(x,y),
    w=det(px,1.24,6.8);
  oH=0;oE=0;gLab=CHL+'cellular nodule';chlEdge=f<64;chlO=o;
  const cell=w?chlInfiltrate(x,y,px,o):0;
  if(nodeStain)oMarker=w===1?oMarker:mix(k*chlMeanMarker(x,y,px,o,density),oMarker,w);
  if(k<0.5&&gLab===CHL+'cellular nodule')gLab=base;
  const h0=0.39*density,e0=0.261;
  if(!cell&&k<1){oH+=spindle+(bh-spindle)*(1-k);oE=mix(be,oE,k)}
  oH=mix(mix(bh,h0,k),oH,w)+0.088*lowGrain(x,y)*k;
  oE=mix(mix(be,e0,k),oE,w);
  oR*=w;oY+=0.051*(1-w)*k
}
