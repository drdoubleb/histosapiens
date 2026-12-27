// Five independent examples in the lower corpus after pregnancy. Borrow
// the uterine contour and keep the opposite wall and serosa fixed.
// Insert only after the ordinary organs have their seeds. The resting
// uterus and other slides never visit a lesion or allocate a new grid.
function addTrophoblastSites(list,uterus){
  const at=list.indexOf(uterus);
  for(const path of ['eps','pstt','ett','psn','choriocarcinoma'])list.splice(at,0,
    {name:'Uterus',path,sex:0,sh:uterus.sh,ext:12.9,uterus,fn:trophoblastSite})
}

// The lining is displaced most over the crown of the nodule. Both the
// epithelial openings and the gland bases use this same raised surface.
function siteLift(s){
  return 640*sstep(4780,240,abs(s))
}

// The end of a coiled tube is rounded in section. Hold its radius fixed
// as the nuclear row turns the corner.
function siteRadius(g,h,j,p){
  return 7+19*p+12*sin(g/106+h*7)+5*sin(g/37+j*6)
}

// Follow whole gland profiles. Measure along the same arc as endoGland,
// but bend the rows together before picking a gland. Its extent, loss or
// entrapment belongs to the gland, never to a pixel of the tumor front.
// Return the clearance for the neighbouring cells. At <=0 the epithelium
// or lumen has already been drawn.
function siteGland(x,y,px,t,g,tm,kind,probe){
  const eps=kind==='eps',ett=kind==='ett',psn=kind==='psn',s=t-35500,
    outer=psn?3180:ett?8600:11100,inner=psn?1680:ett?5000:6000,
    w=sstep(outer,inner,abs(s)),
    bow=ett?0.16*s*sstep(8000,2150,abs(s))*sstep(0,2430,g):
      psn?0.42*s*sstep(3040,1570,abs(s))*sstep(1520,0,abs(g-1550)):0,
    bend=(ett?163:198)*(vnoise(t/830,g/436,9760)-0.5)
      +(ett?46:81)*(vnoise(t/380,g/198,9761)-0.5),
    u=t-bow+w*bend,k=floor((u+170)/210),centre=(k+0.5)*210-170,
    hk=h2(k,0,361),v=h2(k,1,361),p=h2(k,0,9762),j=h2(k,1,9762),
    dist=abs(centre-35500),a=sstep(outer,inner,dist),
    r=11+5*hk,base=tm-170-370*v-r;
  let lo=0,hi=base,rad=r;
  if(eps){
    // A coiled secretory gland may pass out of the plane several times.
    // The short, sometimes nearly transverse profiles have two rounded ends.
    // Shorten the bases locally around the large remodeled arteries.
    const space=mn(abs(centre-34921),mn(abs(centre-39486),abs(centre-40941)));
    const end=base-a*(176*j+663*sstep(601,172,space));
    if(a>0.45&&p<0.83){
      const span=435+666*j,i=floor(g/span),h=h2(k,i,9763);
      lo=i?span*i+83+h*0.43*span:0;
      hi=mn(end,span*(i+1)-85-0.23*span*h2(k,i,9764));
      if(hi<lo)hi=-1000
    }else hi=end;
    rad+=a*siteRadius(mn(hi,mx(lo,g)),hk,j,p)
  }else if(ett){
    // The roof of the nodule in this gland's slot. Glands splay out
    // towards its shoulders, and the shortest sit over its crown.
    const roof=5520-sqrt(mx(0,5360*5360-0.69*0.69*dist*dist))+siteLift(dist);
    hi=mix(base,mn(base,mx(0,roof-204)*(0.53+0.3*j)),a);
    if(p<0.32*sstep(4700,900,dist))hi=-1000;
    rad*=1-a*(0.33+0.34*p)
  }else if(psn){
    // Glands curve around the nodule. A section through its centre can
    // catch both an opening above it and a short profile at the base.
    // Reserve the entire scalloped border, including the epithelium on
    // each blind end, before drawing either segment.
    if(dist<1300){
      const half=sqrt(985*985-(0.61*dist-108)**2);
      if(g<1550)hi=1550-half-92-181*j;
      else lo=1550+half+108+165*p
    }
    rad*=1-0.22*a
  }else if(kind==='choriocarcinoma'){
    // No residual gland mouths in the ulcer. A few displaced, shortened
    // profiles survive at its lips before the intact rows resume.
    const pressure=sstep(10700,3250,dist);
    hi=dist<3690||p<pressure*0.74?-1000:base*(1-pressure*(0.54+0.32*v));
    rad*=1-pressure*(0.33+0.38*j)
  }else{
    // PSTT leaves scattered compressed glands, sometimes entirely
    // enclosed by tumor. Confluent sheets efface the intervening rows.
    const pressure=sstep(10900,1600,dist);
    hi=base*(1-pressure*(0.38+0.5*v));
    if(p<0.59*pressure)hi=-1000;
    else if(j<0.52*pressure)lo=hi*(0.36+0.52*hk);
    rad*=1-pressure*(0.44+0.28*j)
  }
  // Reserve the width of the broadest secretory profile on both sides
  // of each slot. Neighbours never meet in a cut through a lumen.
  const jitter=-(hk-0.5)*46+24*sin(g/190+hk*9)+40*(vnoise(x/850,y/850,360)-0.5),
    dx=u-centre+(1-0.69*a)*jitter,
    dz=mx(lo-g,g-hi),dl=hyp(dx,mx(0,dz))-rad,
    thick=19-(eps?0:psn?3*a:7*a),room=mn(dl-thick,g-19);
  if(room>0||probe)return room;
  if(dl<0){
    gLab='Gland lumen';
    if(eps){
      const fill=a*sstep(18,210,g)*sstep(0.19,0.63,vnoise(x/80,y/86,9765));
      oE+=fill*(0.12+0.09*secDetail*speck(x/5,y/5));oH+=0.018*fill
    }
  }else if(g-19<dl-thick){
    gLab='Surface epithelium';colEpi(t,g,19,px,5.6,0,0,0.5)
  }else{
    gLab='Endometrial gland';
    // Fit an integral number of cells between the two poles. Otherwise
    // one row of nuclei would be sliced where the two arcs meet.
    const cw=eps?7.5:6.3,
      lower=(eps?r+a*siteRadius(hi,hk,j,p):rad)+0.64*thick,
      upper=(eps?r+a*siteRadius(lo,hk,j,p):rad)+0.64*thick,
      length=hi-lo+PI*0.5*(lower+upper),
      q=lo>0&&g<lo?(dx<0?-length:length)-uterineQ(-g,dx,-lo,upper,0):uterineQ(g,dx,hi,lower,0);
    colEpi(q*Math.round(length/cw)*cw/length,dl,thick,px,cw,0,k,eps?0.36:0.45);
    if(eps&&dl<9)oE-=a*0.142*sstep(9,3,dl)
  }
  return room
}

// Preserve native spiral arterioles in the decidua wherever there is
// still space. Check the vessel centre against the bent gland, as in
// mucEndo, so a change in the gland course cannot slice the vessel.
function siteArteriole(x,y,px,sh,tm){
  voro(x,y,340,0.9,363);
  if(vF>=15||h2(vI,vJ,364)>=0.3)return false;
  const X=x-vDx,Y=y-vDy,g=1000*sdf(sh,X/1000,Y/1000);
  if(g<=40||g>2680||siteGland(X,Y,px,1000*sarc(sh,X/1000,Y/1000),g,tm,'eps',true)<46)return false;
  vesselRing(x,y,px,vDx,vDy,vF,15,7,vI*5+vJ);
  const w=det(px,4,16);
  oH=mix(0.14,oH,w);oE=mix(0.36,oE,w);oR*=w;
  gLab='Spiral arteriole';return true
}

// A shallow ulcer in a raised, hemorrhagic mass. Lift the shoulders into
// the canal, with clot exposed in the eroded centre. Taper the clot to
// the surviving epithelium at each lip, well clear of the next gland.
function choriocarcinomaLift(s){
  const d=abs(s);
  return sstep(7900,2400,d)*(373-282*sstep(2700,500,d)
    +92*(vnoise(s/418,0,9970)-0.5)+37*(vnoise(s/90,0,9971)-0.5))
}
function trophoblastSite(x,y,px,d,o){
  // u along the anterior wall, z depth from the resting surface. Project
  // raised mucosa back to the near wall before measuring arc length. The
  // distance field in the middle of the canal belongs to both walls.
  const a=x+19450,b=y-849600,u=-0.837*a-0.547*b,z=d*1000,
    kind=o.path,ett=kind==='ett',psn=kind==='psn',cc=kind==='choriocarcinoma';
  mitSite=trophoblastSite;mitO=o;
  if(z<(ett||cc?-645:0)||psn&&(z>=3600||abs(u)>4270)||abs(u)>14400||!curveAt(o.uterus.cv,x/1000,y/1000)||cvN>=0)return false;
  const tm=3600-400*sstep(7,0,cvS-21);
  let t=0,g=z,lining=false;
  if(z<tm){
    if(cvS<=21)return false;
    const h=mx(-z,0);
    t=1000*sarc(o.sh,(x+0.547*h)/1000,(y-0.837*h)/1000);
    const s=t-35500;
    lining=abs(s)<(psn?3320:ett?8850:11400);
    if(!lining)return false;
    if(ett)g+=siteLift(s);
    if(cc)g+=choriocarcinomaLift(s);
    if(g<0)return false;
    if(cc){
      const lip=3180-abs(s)+66*(vnoise(x/67,y/75,9972)-0.5);
      if(lip>0&&g<19+sstep(0,265,lip)*(35+138*vnoise(x/157,y/248,9973))){
        if(vnoise(x/133,y/96,9974)+0.22*(vnoise(x/35,y/23,9975)-0.5)>0.74){
          trophoblastFibrin(x,y,px,false);gLab='Choriocarcinoma · surface fibrin'
        }else{
          blood(x,y,px);gLab='Choriocarcinoma · surface clot'
        }
        return
      }
    }
    if(psn){
      const margin=psnMargin(x,y,t,z);
      if(margin>=0){placentalSiteNodule(x,y,px,margin);return}
    }
  }
  if(ett){
    const margin=ettMargin(x,y,z,u,t);
    if(margin>=0){ettNodule(x,y,px,margin);return}
    if(z>=tm&&margin> -2000){
      const w=o.bundles||(retainFields(o,'bundles'),o.bundles=ettBundles(o));
      if(margin<= -60){mbSh=o.sh;if(detrusor(x,y,px,'Myometrium',w,z-tm,14100-z)!==false)return}
      ettSwept(x,y,px,w,z,u,margin);return
    }
    if(!lining)return false
  }
  const implantation=kind==='eps'||kind==='pstt';
  if(implantation&&z>2600&&z<5300&&implantationVessels(x,y,px,kind))return;
  let clearance=1e5;
  if(lining&&px<30){
    clearance=siteGland(x,y,px,t,g,tm,kind,false);
    if(clearance<=0)return;
    if(kind==='eps'&&px<16&&siteArteriole(x,y,px,o.sh,tm))return
  }
  if(cc&&choriocarcinoma(x,y,px,u,z,tm,clearance))return;
  if(implantation&&implantationBed(x,y,px,kind,z,tm,u,clearance))return;
  // Even in gaps between cords, use the same displaced endometrium.
  // Falling through to the resting slide here would resurrect cut glands.
  if(!lining)return false;
  if(px>=30){gLab='Mucosa';oH+=0.2;oE+=0.23;return}
  const saved=arcD;
  arcD=cvS-21;
  uterineStroma(x,y,px,z>tm-750,false);
  arcD=saved
}

function implantationBed(x,y,px,kind,z,tm,u,clearance){
  const eps=kind==='eps',height=eps?2950:5320,
    edge=height-hyp(u*(eps?0.288:0.45),z-(eps?3070:5520))
       +920*(vnoise(x/1475,y/1272,9723)-0.5)+370*(vnoise(x/392,y/655,9724)-0.5);
  if(edge< -1340)return false;
  const along=0.79*x+0.61*y,across=0.61*x-0.79*y,
    wave=across+160*vnoise(x/757,y/726,9725)+39*vnoise(x/114,y/160,9726),
    bundle=vnoise(along/647,wave/199,9727)-0.5,
    cord=vnoise(along/173,wave/58,9728)-0.5,
    small=vnoise(x/31,y/34,9729)-0.5,
    front=edge+1290*bundle+561*cord+114*small;
  if(front<0||z<24)return false;
  if(eps){
    const groups=54*bundle+87*cord+61*small+19*vnoise(x/252,y/203,9730)
        -20-16*sstep(3300,5840,z)-19*sstep(680,0,front);
    if(groups>0){trophoblastCells(x,y,px,kind,mn(clearance,mn(front,groups*1.65)));return true}
    if(z>=tm)return false;
    gLab='EPS · decidua';
    placentalCells(x,y,px,false,mn(clearance,-groups*2));
    if(px>=30){oH+=0.016;oE-=0.059}
    return true
  }
  const confluent=sstep(80,3060,front),
    seam=116*bundle+91*cord+32*small+13+90*confluent
        -72*sstep(4700,8200,z)*sstep(0.27,0.75,vnoise(x/1350,y/921,9736));
  // In places a thin, irregular cuff of endometrial stroma survives
  // around a trapped gland. Elsewhere cells come up to its basal surface.
  const gap=clearance<90?clearance-mx(0,97*(vnoise(x/170,y/148,9767)-0.41)-23*confluent+26*cord):clearance;
  if(seam<0||gap<0)return false;
  const room=mn(gap,mn(front,1.6*seam));
  // Thin intercellular deposits become coarser next to maternal vessels.
  if(vnoise(x/405,y/327,9731)+0.26*cord>0.836){
    trophoblastFibrin(x,y,px,false);return true
  }
  trophoblastCells(x,y,px,kind,room);return true
}

// Maternal channels cut at different angles. Each wall is mapped from a
// patent lumen through a band of fibrinoid to the outer smooth muscle.
// Keep intact media along part of the circumference, especially in EPS.
const SITE_ARTERIES=[
  [-19260,849380,224,0.76,0.65],[-21830,848260,158,0.61,-0.33],
  [-16080,851780,138,0.52,0.8],[-23620,848140,104,0.84,0.5],
  [-19300,850680,94,0.65,-0.92],[-17540,850135,89,0.79,0.34],
  [-14250,853880,133,0.72,-0.64],[-24980,847140,162,0.66,0.24]
];
function implantationVessels(x,y,px,kind){
  for(const row of SITE_ARTERIES){
    const cx=row[0],cy=row[1],r=row[2],dy=y-cy,dx=x-cx;
    if(abs(dx)>r*4||abs(dy)>r*4)continue;
    const f=row[3],s=row[4];
    const c=sqrt(1-s*s),a=f*(c*dx+s*dy),b=c*dy-s*dx,
      R=hyp(a,b),th=atan2(b,a),t=r*th,
      h=R-r*(0.93+0.099*sin(3*th)+0.055*sin(7*th+cx)),
      outside=1.69*r-R+24*sin(th*5)+33*(vnoise(x/82,y/88,9734)-0.5);
    if(outside<=0)continue;
    if(h<0){
      blood(x,y,px);if(gLab==='Blood')gLab='Maternal blood';return true
    }
    if(h<2.4){vsEndothelium(t,h,px);gLab='Maternal endothelium';return true}
    const eps=kind==='eps',q=vnoise(x/73,y/69,9732),
      muscle=0.46*sin(3*th+cy)+0.34*cos(4*th+cx)+0.71*(q-0.5);
    if(muscle>(eps?0.18:0.59)&&outside<r*(0.19+0.46*muscle)){
      smusL(t,h,px);gLab='Maternal artery · residual media';return true
    }
    const gap=0.42*sin(4*th+cx)+q+0.39*(vnoise(x/32,y/34,9733)-0.5)
      +0.47*(0.56-h/r)-(eps?0.53:0.32);
    if(gap>0){
      trophoblastCells(x,y,px,kind,mn(gap*60,mn(h-2.4,outside)));
      gLab=eps?'EPS · mural trophoblast':'PSTT · mural trophoblast'
    }else{
      trophoblastFibrin(x,y,px,false);
      if(eps)gLab='EPS · fibrinoid'
    }
    return true
  }
  return false
}

function trophoblastFibrin(x,y,px,hyaline){
  gLab=hyaline?'ETT · hyaline material':'PSTT · fibrinoid';
  const fine=detL(px,1,13),v=vnoise(x/60,y/46,9737);
  oE+=(hyaline?0.82:0.95)+0.25*(v-0.5)+fine*(0.24*(fibTex(x,y)-0.5)+0.093*speck(x/4,y/4));
  oH+=0.033+0.02*v
}

// How far inside the nodule of an ETT a place lies, um. u, t and z: see
// trophoblastSite. Under the lining the dome follows the bent surface.
function ettMargin(x,y,z,u,t){
  const push=sstep(3250,540,z);
  return 4930+430*push-hyp(0.69*mix(u,t-35500,push),z-5520)
    +(1-0.72*push)*(590*(vnoise(x/1380,y/1670,9720)-0.5)
    +186*(vnoise(x/321,y/242,9721)-0.5)+61*(vnoise(x/88,y/54,9722)-0.5))
}
// The bundles of muscle around it. One that comes close to the margin is
// swept along it. The others keep their places and stay whole.
function ettBundles(o){
  const b=o.uterus.weave,edge=(x,y)=>ettMargin(x,y,mx(3250,1000*sdf(o.sh,x/1000,y/1000)),
    -0.837*(x+19450)-0.547*(y-849600),0);
  return Object.assign(weave(),b,{seam:true,fill:null,seeds:new Map(),blocks:[],near:[],vessels:[],
    keep(X,Y,p){
      const m=edge(p.x,p.y);
      if(m> -110||m< -1700)return m< -110;
      // Walk from its middle to its outline all round.
      for(let k=0;k<16;k++){
        const u=cos(k*PI/8)*p.len/b.size,v=sin(k*PI/8)/p.lip,
          dx=u*p.c-v*p.s,dy=u*p.s+v*p.c;
        for(let r=0.3*b.size;r<1.5*b.size;r+=0.12*b.size){
          const x=p.x+r*dx,y=p.y+r*dy;
          if(mbOwner(this,x,y)!==p)break;
          if(edge(x,y)> -110)return false}}
      return true}})
}
// Swept muscle runs round the dome. A nucleus that would reach into a whole
// bundle or the nodule is left out.
const ettRun={x:0,y:0,c:1,s:0,turn:1,len:1e9,ou:0,ov:0};
function ettSwept(x,y,px,w,z,u,margin){
  const q=hyp(0.69*u,z-5520),th=atan2(0.69*u,z-5520),h=oH;
  gLab='Myometrium';
  mbAlong(w,ettRun,5230*(1.2346*th+0.1073*sin(2*th)),q,px,1e3,0,0);
  if(px>=5)return;
  const a=vDx*7,b=vDy,l=6.1+5*h2(vI,vJ,1820);
  if(abs(a)>l+px+1||abs(b)>2+0.09*l+px)return;
  // Along the dome and across it, first in (u,z), then on the slide.
  const c=cos(th),s=sin(th),n=hyp(c/0.69,s),m=hyp(0.69*s,c),
    au=c/0.69/n,az=-s/n,bu=0.69*s/m,bz=c/m,du=a*au+b/m*bu,dz=a*az+b/m*bz,
    X=x+0.837*du-0.547*dz,Y=y+0.547*du+0.837*dz,ax=-0.837*au+0.547*az,ay=-0.547*au-0.837*az;
  let clear=ettMargin(X,Y,z-dz,u-du,0)< -5;
  for(let k=-1;clear&&k<2;k++){
    mbAt(w,X+k*(l+2)*ax,Y+k*(l+2)*ay,z-3600,14100-z);if(mbE<1e3)clear=false}
  if(!clear)oH=h+0.049*(1-det(px,2,5))
}

// Chorionic-type trophoblast forms a circumscribed proliferation of
// cohesive nests. A network of viable cells survives round small vessels
// between irregular zones of necrosis. Pink hyaline material collects at
// nest margins and between groups of viable cells.
function ettNodule(x,y,px,margin){
  const a=x+19260,b=y-849380,
    t=x+174*(vnoise(x/519,y/372,9740)-0.5)+28*(vnoise(x/64,y/71,9741)-0.5),
    u=y+139*(vnoise(x/289,y/432,9742)-0.5)+32*(vnoise(x/78,y/65,9743)-0.5);
  voroB(t,u,535,0.94,9744,39);
  const anchor=hyp(a*0.79,b),fine=vnoise(t/69,u/87,9745)-0.5,
    marginGap=margin-57-64*fine,
    vessel=h2(vI,vJ,9752)<0.38&&hyp(t-vDx+19260,u-vDy-849380)>430,
    central=!vessel||anchor<vF,
    radius=central?anchor:vF,vein=central?64:12+26*h2(vI,vJ,9747);
  if(marginGap>0&&radius<vein){
    vesselRing(x,y,px,central?0.79*a:vDx,central?b:vDy,radius,vein,vein*0.18,9748);
    gLab=radius>0.82*vein?'ETT · small vessel':'Blood in tumor vessel';return
  }
  // Coalescent nests have discontinuous stromal septa. Necrosis crosses
  // these borders in irregular swaths, sparing the viable perivascular rim.
  const coarse=vnoise(t/1190,u/875,9749),mid=vnoise(t/354,u/241,9750),
    dead=mn(marginGap-172,mn(radius-123-58*fine,835*(coarse-0.59)+333*(mid-0.5)+67*fine));
  if(dead>0){
    geographicNecrosis(x,y,px,-dead,'ETT · geographic necrosis');return
  }
  const gap=vBS-12+124*(vnoise(x/633,y/412,9753)-0.5)+27*fine,
    edge=mn(marginGap,mx(gap,216-anchor));
  if(edge<0){
    gLab='ETT · fibrous stroma';fibro(x,y,px,0.51,9746);return
  }
  const rim=mn(edge-11-24*fine,-dead-13-20*fine),
    hyaline=mn(rim,136*(0.792-vnoise(t/119,u/96,9751))-35*fine);
  if(hyaline<0){trophoblastFibrin(x,y,px,true);return}
  trophoblastCells(x,y,px,'ett',mn(hyaline,radius-vein))
}
