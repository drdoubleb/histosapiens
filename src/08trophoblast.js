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

// The gland of slot k at a depth of g um: from sgLo to sgHi below the surface, sgRad wide, its axis sgAt um off the point's place along the lining.
// Its extent, loss or entrapment belongs to the gland, never to a pixel of the tumor front. sgA: how far the lesion affects it. drift: the slow
// wander that all glands share. For its mouth: where it meets the surface, how wide, and whether it opens there at all.
let sgLo=0,sgHi=0,sgRad=0,sgAt=0,sgA=0,sgMouth=0,sgWide=0,sgOpen=false;
function siteSlot(k,g,tm,kind,drift){
  const eps=kind==='eps',ett=kind==='ett',psn=kind==='psn',
    centre=(k+0.5)*210-170,hk=h2(k,0,361),v=h2(k,1,361),p=h2(k,0,9762),j=h2(k,1,9762),
    dist=abs(centre-35500),a=sstep(psn?3180:ett?8600:11100,psn?1680:ett?5000:6000,dist),
    r=11+5*hk,base=tm-170-370*v-r;
  let lo=0,hi=base,rad=r,mouth=0;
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
    if(g<2*SHR)mouth=rad+a*siteRadius(0,hk,j,p);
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
  const swing=1-0.69*a,wave=24*sin(g/190+hk*9);
  sgLo=lo;sgHi=hi;sgRad=rad;sgA=a;sgWide=mouth||rad;sgOpen=lo===0&&hi>SHR;
  sgAt=swing*(wave-(hk-0.5)*46+drift)-centre;
  sgMouth=centre+swing*((hk-0.5)*46-24*sin(hk*9))
}
// Follow whole gland profiles. Measure along the same arc as endoGland,
// but bend the rows together before picking a gland.
// Return the clearance for the neighbouring cells. At <=0 the epithelium
// or lumen has already been drawn.
function siteGland(x,y,px,t,g,tm,kind,probe){
  const eps=kind==='eps',ett=kind==='ett',psn=kind==='psn',s=t-35500,
    w=sstep(psn?3180:ett?8600:11100,psn?1680:ett?5000:6000,abs(s)),
    bow=ett?0.16*s*sstep(8000,2150,abs(s))*sstep(0,2430,g):
      psn?0.42*s*sstep(3040,1570,abs(s))*sstep(1520,0,abs(g-1550)):0,
    bend=(ett?163:198)*(vnoise(t/830,g/436,9760)-0.5)
      +(ett?46:81)*(vnoise(t/380,g/198,9761)-0.5),
    u=t-bow+w*bend,k=floor((u+170)/210),drift=40*(vnoise(x/850,y/850,360)-0.5);
  siteSlot(k,g,tm,kind,drift);
  const lo=sgLo,hi=sgHi,rad=sgRad,a=sgA,at=sgMouth,wide=sgWide,open=sgOpen,dx=u+sgAt,
    dc=hyp(dx,mx(0,mx(lo-g,g-hi)))-rad,thick=19-(eps?0:psn?3*a:7*a),turn=open&&g<SHR&&dc<SHR;
  // The mouth is rounded like that of any gland here (see shoulder). The lining is thicker than the epithelium of a compressed gland.
  const te=!turn||thick===19?19:mix(thick,19,atan2(SHR-g,SHR-dc)/(PI/2));
  if(turn)shoulder(dc,g,SHR,4);
  const dl=turn?shD:dc,room=turn?shD-te:mn(dc-thick,g-19);
  if(room>0||probe)return room;
  if(dl<0){
    gLab='Gland lumen';
    if(eps){
      const fill=a*sstep(18,210,g)*sstep(0.19,0.63,vnoise(x/80,y/86,9765));
      oE+=fill*(0.12+0.09*secDetail*speck(x/5,y/5));oH+=0.018*fill
    }
  }else if(turn){
    gLab='Surface epithelium';
    const c=4*(2*k+(dx>0?1:0))+shC,h=0.62-0.55*(shC&1)+0.28*h2(c,k,358),f=(shC+0.5)/4,q=mix(thick,19,f)/19;
    oE+=0.46+0.08*h+0.17*line(dl,1.3,px);
    oH+=0.07+mix(0.20,nucl(shA-q*(9+5.4*h),shF,2.05*(1+q),1.74,1,0,px,2,0.32),det(px,1.5,5))
  }else if(g-19<dc-thick){
    gLab='Surface epithelium';
    if(secDetail){
      // A whole number of cells from one mouth to the next.
      const s=dx>0?1:-1,far=open?wide+SHR:0,e=abs(dx)-(open?rad+SHR:0);
      siteSlot(k+s,g,tm,kind,drift);
      const b=sgOpen?sgWide+SHR:0,i=abs(u+sgAt)-(sgOpen?sgRad+SHR:0);
      levelCell(s>0?e:i,s>0?i:e,abs(sgMouth-at)-far-b,5.6);
      shC+=64*(s>0?k:k+s)}
    colCell(shC,shF,g,19,px,mn(shW,6),0,0,0.5,0,g)
  }else{
    gLab='Endometrial gland';
    // Fit an integral number of cells between the two poles, or round
    // the one pole of a gland that opens on the surface.
    const cw=eps?7.5:6.3,r=11+5*h2(k,0,361),hk=h2(k,0,361),p=h2(k,0,9762),j=h2(k,1,9762),
      lower=(eps?r+a*siteRadius(hi,hk,j,p):rad)+0.64*thick,
      upper=(eps?r+a*siteRadius(lo,hk,j,p):rad)+0.64*thick,
      length=open?2*(hi-SHR)+PI*lower:hi-lo+PI*0.5*(lower+upper),n=Math.round(length/cw),
      q=lo>0&&g<lo?(dx<0?-length:length)-uterineQ(-g,dx,-lo,upper,0):uterineQ(g,dx,hi,lower,0);
    // Pale secretory cells. In the neck of a gland they turn into those of the lining.
    const pale=eps?open?sstep(SHR-9,115,g):1:0;
    colEpi(open?(q/length+0.5)*n*cw:q*n*cw/length,dl,thick,px,cw,0,k,eps?mix(0.48,0.36,pale):0.45);
    if(pale>0&&dl<9)oE-=a*pale*0.142*sstep(9,3,dl)
  }
  return room
}

// Preserve native spiral arterioles in the decidua wherever there is
// still space. Check the vessel centre against the bent gland, as in
// mucEndo, so a change in the gland course cannot slice the vessel.
// How far a place lies from the middle of the nearest one, in um.
function siteArteriole(x,y,sh,tm){
  voro(x,y,340,0.9,363);
  if(vF>=45||h2(vI,vJ,364)>=0.3)return 1e5;
  const f=vF,dx=vDx,dy=vDy,k=vI*5+vJ,X=x-dx,Y=y-dy,g=1000*sdf(sh,X/1000,Y/1000);
  if(g<=40||g>2680||siteGland(X,Y,1,1000*sarc(sh,X/1000,Y/1000),g,tm,'eps',true)<46)return 1e5;
  vF=f;vDx=dx;vDy=dy;vI=k;return f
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
  if(kind==='eps'||kind==='pstt')return implantationSite(x,y,px,d,o);
  if(z<(ett||cc?-645:0)||psn&&(z>=3600||abs(u)>4270)||abs(u)>14400||!curveAt(o.uterus.cv,x/1000,y/1000)||cvN>=0)return false;
  const tm=3600-400*sstep(7,0,cvS-21);
  let t=0,g=z,lining=false,near=false;   // (near: a cell of the stroma here may reach the lesion or a gland)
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
      if(margin> -24)near=true
    }
  }
  if(ett){
    const margin=ettMargin(x,y,z,u,t);
    if(margin>=0){if(margin<16&&px<CELL_PX)cellEdge=true;ettNodule(x,y,px,margin);return}
    if(margin> -24)near=true;
    if(z>=tm&&margin> -2000){
      const w=o.bundles||(retainFields(o,'bundles'),o.bundles=ettBundles(o));
      if(margin<= -60){mbSh=o.sh;if(detrusor(x,y,px,'Myometrium',w,z-tm,14100-z)!==false)return}
      ettSwept(x,y,px,w,z,u,margin);return
    }
    if(!lining)return false
  }
  let clearance=1e5;
  if(lining&&px<30){
    clearance=siteGland(x,y,px,t,g,tm,kind,false);
    if(clearance<=0)return;
    if(clearance<12)near=true   // (measured across the rows of glands, so up to twice the true distance where they bend)
  }
  if(cc&&choriocarcinoma(x,y,px,u,z,tm,clearance))return;
  // Even in gaps between cords, use the same displaced endometrium.
  // Falling through to the resting slide here would resurrect cut glands.
  if(near&&px<CELL_PX)cellEdge=true;
  if(!lining)return false;
  if(px>=30){gLab='Mucosa';oH+=0.2;oE+=0.23;return}
  const saved=arcD;
  arcD=cvS-21;
  uterineStroma(x,y,px,basalShare(x,y,z,tm),false);
  arcD=saved
}


// ----- EPS and PSTT -----
// Where a point lies in the wall, um: bedU along it, bedZ below the resting
// surface, bedT along the lumen, bedTm the depth of the lining here. bedIn: in
// the stretch of the lining that is redrawn. The middle of a cell asks as well.
let bedU=0,bedZ=0,bedT=0,bedTm=0,bedIn=false;
function bedPlace(x,y,o,d=sdf(o.sh,x/1000,y/1000)){
  const a=x+19450,b=y-849600;
  bedU=-0.837*a-0.547*b;bedZ=1000*d;bedT=0;bedIn=false;
  if(bedZ<0||abs(bedU)>14400||!curveAt(o.uterus.cv,x/1000,y/1000)||cvN>=0)return false;
  bedTm=3600-400*sstep(7,0,cvS-21);
  if(bedZ>=bedTm)return true;
  if(cvS<=21)return false;
  bedT=1000*sarc(o.sh,x/1000,y/1000);
  return bedIn=abs(bedT-35500)<11400
}
// What the implantation bed holds at a point that is clear (um) of the
// glands: 0 nothing, 1 trophoblast, 2 fibrinoid, 3 decidua. bedFront: how far
// inside its outline, bedRoom: inside the cord or group of cells, bedDec: above
// the basal stroma, which is spared. All three rise and fall unevenly.
// bedEdge: the broad outline that they are drawn on.
let bedFront=0,bedRoom=0,bedDec=0;
function bedEdge(x,y,eps){
  return (eps?2950:5320)-hyp(bedU*(eps?0.288:0.45),bedZ-(eps?3070:5520))
    +920*(vnoise(x/1475,y/1272,9723)-0.5)+370*(vnoise(x/392,y/655,9724)-0.5)
}
function bedForm(x,y,eps,clear,edge){
  const z=bedZ;
  bedFront=bedDec=-1e4;
  if(edge< -1340)return 0;
  const along=0.79*x+0.61*y,across=0.61*x-0.79*y,
    wave=across+160*vnoise(x/757,y/726,9725)+39*vnoise(x/114,y/160,9726),
    bundle=vnoise(along/647,wave/199,9727)-0.5,
    cord=vnoise(along/173,wave/58,9728)-0.5,
    small=vnoise(x/31,y/34,9729)-0.5,
    front=edge+1290*bundle+561*cord+114*small;
  bedFront=front;
  if(front< -500)return 0;
  if(eps){
    // The stroma next to the muscle responds least. Decidua reaches down
    // to it unevenly and leaves a band that is wide in one place and
    // almost absent in another.
    bedDec=bedTm-z-106+172*(vnoise(along/390,wave/330,9768)-0.5)+58*(vnoise(x/77,y/69,9769)-0.5);
    if(front<0||z<24)return 0;
    const groups=54*bundle+87*cord+61*small+19*vnoise(x/252,y/203,9730)
        -20-16*sstep(3300,5840,z)-19*sstep(680,0,front);
    if(groups>0){bedRoom=mn(clear,mn(front,groups*1.65));return 1}
    bedRoom=mn(clear,-groups*2);
    return bedDec>0?3:0
  }
  if(front<0||z<24)return 0;
  const confluent=sstep(80,3060,front),
    seam=116*bundle+91*cord+32*small+13+90*confluent
        -72*sstep(4700,8200,z)*sstep(0.27,0.75,vnoise(x/1350,y/921,9736));
  // In places a thin, irregular cuff of endometrial stroma survives
  // around a trapped gland. Elsewhere cells come up to its basal surface.
  const gap=clear<90?clear-mx(0,97*(vnoise(x/170,y/148,9767)-0.41)-23*confluent+26*cord):clear;
  if(seam<0||gap<0)return 0;
  bedRoom=mn(gap,mn(front,1.6*seam));
  // Thin intercellular deposits become coarser next to maternal vessels.
  return vnoise(x/405,y/327,9731)+0.26*cord>0.836?2:1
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
// What lies at a point of such a vessel: 0 nothing, 1 blood, 2 endothelium,
// 3 residual media, 4 trophoblast, 5 fibrinoid. sarH: um from the lumen,
// sarOut: inside the outer border, sarA: along the wall, sarGap: how far the
// trophoblast outweighs the fibrinoid.
let sarH=0,sarOut=0,sarA=0,sarGap=0;
function siteArtery(x,y,eps){
  sarOut=-1e4;
  if(bedZ<=2600||bedZ>=5300)return 0;
  for(const row of SITE_ARTERIES){
    const cx=row[0],cy=row[1],r=row[2],dy=y-cy,dx=x-cx;
    if(abs(dx)>r*4||abs(dy)>r*4)continue;
    const f=row[3],s=row[4];
    const c=sqrt(1-s*s),a=f*(c*dx+s*dy),b=c*dy-s*dx,
      R=hyp(a,b),th=atan2(b,a),
      h=R-r*(0.93+0.099*sin(3*th)+0.055*sin(7*th+cx)),
      outside=1.69*r-R+24*sin(th*5)+33*(vnoise(x/82,y/88,9734)-0.5);
    if(outside>sarOut){sarOut=outside;sarH=h;sarA=r*th}
    if(outside<=0)continue;
    if(h<0)return 1;
    if(h<2.4)return 2;
    const q=vnoise(x/73,y/69,9732),
      muscle=0.46*sin(3*th+cy)+0.34*cos(4*th+cx)+0.71*(q-0.5);
    if(muscle>(eps?0.18:0.59)&&outside<r*(0.19+0.46*muscle))return 3;
    sarGap=0.42*sin(4*th+cx)+q+0.39*(vnoise(x/32,y/34,9733)-0.5)
      +0.47*(0.56-h/r)-(eps?0.53:0.32);
    return sarGap>0?4:5
  }
  return 0
}

// A cell belongs to the bed as a whole, by where its middle lies, so the bed
// ends along the outlines of its cells. bedCell answers for the cell that
// tropCell has found: 0 none, 1 a cell, 2 fibrinoid. bedSpace: the radius (um)
// that its nucleus may have before it meets a gland or the lumen of a vessel.
const bedCells={o:null,i:new Int32Array(4096),j:new Int32Array(4096),s:new Int8Array(4096),r:new Float32Array(4096)};
let bedSpace=0;
function bedCell(x,y,eps,o){
  const c=bedCells,k=(tcI&63)+64*(tcJ&63);
  if(c.o!==o){c.o=o;c.s.fill(-1)}
  if(c.s[k]>=0&&c.i[k]===tcI&&c.j[k]===tcJ){bedSpace=c.r[k];return c.s[k]}
  tropMiddle(x,y);
  const X=tmX,Y=tmY;let s=0,r=30;
  if(bedPlace(X,Y,o)){
    if(bedIn){
      r=siteGland(X,Y,1,bedT,bedZ,bedTm,o.path,true)-0.7;
      if(eps)r=mn(r,siteArteriole(X,Y,o.sh,bedTm)-15.7)
    }
    const wall=siteArtery(X,Y,eps),near=sarOut> -12;
    if(wall)s=wall===4?1:0;
    else{s=bedForm(X,Y,eps,bedIn?r+0.7:1e5,bedEdge(X,Y,eps));if(s===3)s=0}
    if(s===1&&near){
      // Look round the middle, farther and farther out.
      r=mn(r,10);
      for(let m=0;m<18;m++){
        const q=m<6?4.3:m<12?6.6:9.2,t=(m+(m<6?0:m<12?0.33:0.67))*PI/3;
        if(q>r)break;
        const w=siteArtery(X+q*cos(t),Y+q*sin(t),eps);
        if(w>0&&w<4)r=m<6?0:m<12?4.3:6.6
      }
    }
    if(s===1&&r<4.1)s=0
  }
  c.i[k]=tcI;c.j[k]=tcJ;c.s[k]=s;c.r[k]=r;bedSpace=c.r[k];return s   // (as the cache has rounded it)
}
// Whether the decidual cell at a point stands, likewise.
const decCells={o:null,i:new Int32Array(4096),j:new Int32Array(4096),s:new Int8Array(4096)};
function decidualCell(x,y,o){
  const a=x+17*vnoise(x/107,y/93,1874),b=y+18*vnoise(y/110,x/116,1873),c=decCells;
  voro(a,b,21,0.88,1832);
  const i=vI,j=vJ,k=(i&63)+64*(j&63);
  if(c.o!==o){c.o=o;c.s.fill(-1)}
  if(c.s[k]>=0&&c.i[k]===i&&c.j[k]===j)return c.s[k]===1;
  placentalMiddle(i,j,21);
  let s=0;
  if(bedPlace(pmX,pmY,o)&&bedIn){bedForm(pmX,pmY,true,1e5,bedEdge(pmX,pmY,true));if(bedFront>0&&bedDec>0)s=1}
  c.i[k]=i;c.j[k]=j;c.s[k]=s;return s===1
}

function implantationSite(x,y,px,d,o){
  const kind=o.path,eps=kind==='eps';
  if(!bedPlace(x,y,o,d))return false;
  const u=bedU,z=bedZ,t=bedT,tm=bedTm,lining=bedIn,s21=cvS-21,wall=siteArtery(x,y,eps),out=sarOut,h=sarH;
  if(wall===1){blood(x,y,px);if(gLab==='Blood')gLab='Maternal blood';return}
  if(wall===2){vsEndothelium(sarA,h,px);gLab='Maternal endothelium';return}
  if(wall===3){smusL(sarA,h,px);gLab='Maternal artery · residual media';return}
  const gap=wall?mn(sarGap*60,mn(h-2.4,out)):0;
  let clear=1e5,ring=1e5;
  if(lining&&px<30&&!wall){
    clear=siteGland(x,y,px,t,z,tm,kind,false);
    if(clear<=0)return;
    if(eps&&px<16){
      ring=siteArteriole(x,y,o.sh,tm);
      if(ring<15){
        vesselRing(x,y,px,vDx,vDy,vF,15,7,vI);
        const w=det(px,4,16);
        oH=mix(0.14,oH,w);oE=mix(0.36,oE,w);oR*=w;
        gLab='Spiral arteriole';return
      }
    }
  }
  bedU=u;bedZ=z;bedTm=tm;
  const edge=wall?1e4:bedEdge(x,y,eps);
  let form=0,room=0;
  if(px<6.5&&edge> -1340){
    // Close enough to see cells. Whole ones make up the bed. Far beyond its
    // front there is none to look for.
    const first=!wall&&edge<660;
    let front=1e4,dec=0,free=0,c=0;
    if(first){bedForm(x,y,eps,clear,edge);front=bedFront;dec=bedDec;free=bedRoom}
    if(front> -330){
      tropCell(x,y,kind);
      c=bedCell(x,y,eps,o);
      if(c===1){
        trophoblastCells(x,y,px,kind,wall?h-2.4:out> -12?mn(clear,h):mn(clear,ring-15),bedSpace);
        if(wall)gLab=eps?'EPS · mural trophoblast':'PSTT · mural trophoblast';
        return
      }
    }
    if(wall||c===2)form=2;
    else if(!eps){if(px<CELL_PX&&front> -330)cellEdge=true}
    else{
      if(!first){bedU=u;bedZ=z;bedTm=tm;bedForm(x,y,true,clear,edge);front=bedFront;dec=bedDec;free=bedRoom}
      const near=free<110||front<330||dec<60;
      if(lining&&front> -700&&(front>700&&dec>40||dec> -40&&decidualCell(x,y,o)))form=3;
      if(px<CELL_PX&&front> -330&&(near||form!==3))cellEdge=true;
      room=px<CELL_PX?mn(clear,ring-15):mn(clear,front)
    }
  }else{
    form=wall?wall===4?1:2:bedForm(x,y,eps,clear,edge);room=bedRoom;
    if(form===1){
      trophoblastCells(x,y,px,kind,wall?gap:bedRoom);
      if(wall)gLab=eps?'EPS · mural trophoblast':'PSTT · mural trophoblast';
      return
    }
  }
  if(form===2){trophoblastFibrin(x,y,px,false);if(wall&&eps)gLab='EPS · fibrinoid';return}
  if(form===3){
    gLab='EPS · decidua';
    placentalCells(x,y,px,false,room);
    if(px>=30){oH+=0.016;oE-=0.059}
    return
  }
  if(px<CELL_PX&&clear<12)cellEdge=true;
  if(!lining)return false;
  if(px>=30){gLab='Mucosa';oH+=0.2;oE+=0.23;return}
  const saved=arcD;
  arcD=s21;
  uterineStroma(x,y,px,basalShare(x,y,z,tm),false);
  arcD=saved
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
