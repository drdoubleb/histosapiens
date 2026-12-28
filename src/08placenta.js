// A midgestation sagittal section. All views use the same two contours.
// The distance between them is the thickness of the anterior placental disc.
// Keep the grids out of ordinary slide setup, even on the sagittal slide.
function gravidIndex(P){
  const a=P.gravid;
  if(a.index)return a.index;
  // All matched placental views share the uterus and its displaced
  // neighbours. The case index can still reference it in another plane.
  retainGeometry('placenta',()=>{
    if(P.caseIndex===a.index){P.indexedCase=null;P.caseIndex=null}
    a.index=null;moleComplete=molePartial=null
  });
  const back=[[-10.3,866],[-10.6,864],[-11.2,859],[-9.2,850],[-8,833],[-11,814],
    [-15,794],[-16.5,773],[-21,758],[-30,749],[-42,745]],
    lower=[[-48,850],[-33,854],[-22,857],[-16,860.5],[-12.45,864],[-11.8,866],[-11,866.9]],
    wall=[[-54,744.5],[-64,749],[-71,758],[-74,771],[-74.6,787],[-73,804],[-69,821],[-61,839]],
    sac=[[-53,745.3],[-59.6,750],[-61.5,758],[-60,771],[-58.6,787],[-58.2,803],[-56,821],[-54,839]];
  const sh=mkShape(crSpline(back.concat(wall,lower),true,0.45),18,0.4,true),
    am=mkShape(crSpline(back.concat(sac,lower),true,0.45),18,0.4,true,[sh.x0,sh.y0]);
  const o={name:'Gravid uterus',sex:0,fn:gravidWall,sh,am,ext:14.9,
    bed:sarc(sh,-71,814),cord:sarc(am,-59,784),native:a.uterus,weave:uterineWeave(sh)};
  o.weave.rim=(x,y,px)=>{gLab='Myometrium';smusF(x,y,px,0)};
  // At the cervix the muscle ends bundle by bundle in the stroma.
  o.weave.keep=(X,Y,p)=>{
    if(Y<844||X< -35)return true;
    const dc=sdf(o.native.sh,X,Y);
    return dc>=13.5||!curveAt(o.native.cv,X,Y)||sstep(29,21,cvS)*sstep(13.5,6,dc)<0.24+0.42*(0.55*h2(p.g,3,1829)+0.45*h2(p.i,p.j,1829))
  };
  o.weave.fill=(x,y,px)=>{gLab='Cervical stroma';fibro(x,y,px,0.7,581)};
  // Check fetal vessel fit at its centre, even near a bent attachment.
  o.anchor=(x,y)=>{
    const u=x/1000,v=y/1000,s=1000*(sarc(sh,u,v)-o.bed),z=1000*sdf(sh,u,v);
    return anchorDepth(x,y,s,mix(plateRelief(s),muscleBoundary(s),attachment(s))-z)
  };
  // Fit vessels and trophoblast nuclei to the actual villous contour,
  // including the border that follows the bundles of myometrium.
  o.invading=(x,y)=>{
    const u=x/1000,v=y/1000,s=1000*(sarc(sh,u,v)-o.bed),z=1000*sdf(sh,u,v);
    return sMin(villusDepth(x,y),invasiveMargin(x,y,s,z,deepBed(s,z,pathOn('percreta'))),34)
  };
  o.invading.invasive=true;
  finishPlane({ORG:[o],apps:[]});
  // Keep the native endocervical glands and cervicovaginal junction.
  // The displaced loops are still present if a worker selects male anatomy.
  const list=P.normalIndex.all.map(u=>a.displaced.has(u)?{...u,sex:1}:u);
  list.splice(list.indexOf(a.uterus),0,o);
  return a.index=stripIndex(list)
}
function muscleBoundary(s){
  return 1060+230*(vnoise(s/1260,1,1810)-0.5)+95*(vnoise(s/238,1,1811)-0.5)
    +29*(vnoise(s/55,1,1812)-0.5)
}
function plateRelief(s){
  return 120*(vnoise(s/491,1,1816)-0.5)+42*(vnoise(s/90,1,1817)-0.5)
}
function attachment(s){
  if(s< -16600||s>21000||!(pathOn('accreta')||pathOn('increta')||pathOn('percreta')))return 0;
  // A broad area of absent decidua. At either end, short runs of
  // residual decidua alternate with more superficial attachment.
  if(s>=-10800&&s<=15300){
    // In the adherent section a little decidua survives at two septal
    // roots. The corresponding sites lie within the deeper lobules.
    if(pathOn('accreta'))return 1-0.32*bump(s,-6710,1390)-0.54*bump(s,5430,1030)
      -0.23*bump(s,-3170,590)-0.37*bump(s,10800,815);
    return 1
  }
  const u=s+1190*(vnoise(s/1290,0,1918)-0.5)+390*(vnoise(s/470,0,1919)-0.5);
  return sstep(-15700,-11600,u)*sstep(20100,16100,u)
}
function gravidWall(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  // Follow the existing curved canal over the last few mm and hand
  // back to its own glands and stroma exactly at the internal os.
  let ca=0,z=d*1000,wall=8300,os=-1e5;
  if(Y>844&&X>-35){
    const dc=sdf(o.native.sh,X,Y);
    if(dc<13.5&&curveAt(o.native.cv,X,Y)){
      if(dc<4)os=1000*(21-cvS)-310*sqrt(mx(0,-dc*(1.6+dc)));
      if(cvS<21&&(os>=0||dc>=4)){
        // The membranes bulge slightly over the upper end of the
        // closed, mucus-filled canal. Keep its own gland openings.
        if(dc>=0||cvS<8)return false;
        const depth=sstep(8,14,cvS)*sstep(0,-0.09,dc),
          strand=cvN+0.12*sin(cvS*1.7)+0.07*vnoise(cvN*5,cvS*3,1850);
        gOrg='Cervix';gLab='Endocervical mucus';
        oE+=depth*(0.091+0.124*vnoise(strand*19,cvS*2,1851));
        oH+=depth*(0.051+0.064*vnoise(strand*33,cvS*3,1852));return
      }
      const k=sstep(13.5,6,dc);
      ca=sstep(29,21,cvS)*k;
      z=mix(z,1000*dc,ca);
      wall=mix(wall,12250,ca)
    }
  }
  const through=pathOn('percreta'),deep=through||pathOn('increta');
  if(z>=wall&&!(through&&z<11400&&Y>808&&Y<825&&X< -73))return false;
  const s=1000*(sarc(o.sh,X,Y)-o.bed);
  // End between anchoring villi at either shoulder of the intramural bed.
  const within=s> -9945&&s<13455;
  if(deep&&within&&z>230&&z<(through?11400:6740)){
    if(intramuralVilli(x,y,px,s,z,o,through))return
  }
  if(z>=wall)return false;
  if(through&&z>4200&&z<8115&&s> -13000&&s<16000&&bedVessel(x,y,px,s,z,o))return;
  if(z>wall-185&&Y<851){
    const dep=wall-z;
    if(dep<2.5)serosalFace(s,dep,px);
    else{fibroL(s,dep,px,0.63);gLab='Serosa'}
    return
  }
  // A slightly undulating deciduomuscular junction. Myometrium and the
  // entire outer contour are identical in normal implantation and accreta.
  const muscle=mix(muscleBoundary(s),3200,ca),invasive=pathOn('invasive-mole'),
    breach=invasive&&s> -6600&&s<13300&&z<7300&&z> -5500?molarBreach(s,z):-1e5;
  if(z>=muscle){
    if(breach>0){invadingMole(x,y,px,breach,z);return}
    if(ca>0.8){o.weave.fill(x,y,px);return}
    if(z-muscle>205&&wall-z>205&&maternalVessel(x,y,px,1250,o))return;
    // A band cut along the long axis of the bundles next to the placental bed.
    const band=z-muscle-445-380*(vnoise(x/470,y/451,1877)-0.5);
    if(band<0){
      gLab='Myometrium';smusF(x,y,px,0);return
    }
    if(detrusor(x,y,px,'Myometrium',o.weave,band,wall-185-z,sstep(0.08,0.3,ca))===false)o.weave.fill(x,y,px);
    return
  }
  // The complete mole fills the cavity, including the space occupied
  // by amnion and cord in the other specimens. Retain the same maternal
  // implantation site, septa and smooth junction at the internal os.
  // Ignore sub-nanometre roundoff where wall and sac contours coincide.
  const complete=invasive||pathOn('complete-mole'),
    inner=ca?z:mx(z,1000*sdf(o.am,X,Y)),g=250-sMin(-inner,-os,510),
    disc=sstep(0.001,1650,inner-z),coat=250+900*disc;
  if(!complete&&g<coat){
    if(g>-14100){
      // Use the width across the os and the distance up each lip
      // for the epithelial row where the sac turns over the cervix.
      const t=os> -6400?1000*cvN+(cvN>0?1:-1)*mx(0,-os-260):1000*(sarc(o.am,X,Y)-o.cord);
      if(placentalSurface(x,y,px,t,g,disc)!==false){
        if(!disc)gOrg='Fetal membranes';
        return
      }
    }
    gOrg='Gravid uterus';gLab='Amniotic cavity';return
  }
  if(!disc){
    // Off the disc the decidua meets the outer edge of the membranes.
    // In the complete mole use this edge to keep the villi above the
    // closed, mucus-filled canal, even around the curve of either lip.
    if(complete&&g<250){
      gOrg='Placenta';molarVilli(x,y,px,250-g,false);return
    }
    if(os> -600&&os> -150-410*vnoise(x/258,y/283,1854)){
      const save=arcD;arcD=-os/1000;uterineStroma(x,y,px,0,true);arcD=save;return
    }
    decidualCells(x,y,px,z,muscle,false,o);return
  }
  // Maternal edge of the villous tissue. A few incomplete septa rise
  // from the basal plate between neighbouring groups of villous trees.
  const focus=attachment(s);
  let septum=0;
  if(z>-5000){
    const i=Math.round((s+6750)/11400),p=s+6750-i*11400+(h2(i,1,1813)-0.5)*2600;
    const t=p+z*(h2(i,2,1813)-0.5)*0.55+90*(vnoise(z/540,i,1815)-0.5);
    septum=(1900+2700*h2(i,3,1813))*bump(t,0,440+380*h2(i,4,1813))
  }
  const limit=mn(1,(inner-z)/6000),ridge=plateRelief(s);
  const base=mix(limit*(ridge-septum),muscle,focus),h=base-z;
  // Round the breach into the undisturbed basal plate, including the
  // septal roots. Do not draw a second surface through the invasive focus.
  if(breach> -280&&breach>h-280){
    const room=-sMin(-h,-breach,280);
    if(room>0){invadingMole(x,y,px,room,z);return}
  }
  if(h<=0){
    if(h>-disc*(1-focus)*(47+73*vnoise(s/168,3,1819))){
      gOrg='Placenta';gLab='Basal plate · fibrinoid';fibro(x,y,px,0.89,1820);oE+=0.12;return
    }
    decidualCells(x,y,px,-h,muscle-base,true,o);return
  }
  gOrg='Placenta';
  const gap=g-coat;
  // In the partial mole the chorionic plate also limits each villus.
  if(complete||pathOn('partial-mole')){
    molarVilli(x,y,px,complete?h:mn(gap,h),!complete);return
  }
  if(px<62&&(!deep||!within)&&h<1050&&gap>0&&limit===1&&septum<10){
    if(placentalFoot(x,y,px,s,h,gap,focus,o)&&px>12)unresolvedVilli(x,y,detL(px,12,62));
    return
  }
  placentalVilli(x,y,px,mn(gap,h))
}

// Maternal vessels in the decidua and among bundles of smooth muscle.
function maternalVessel(x,y,px,spacing,o,basal){
  if(px>spacing*0.32)return false;
  const deep=spacing>500;
  voro(x,y,spacing,0.64,deep?1825:1826);
  const q=h2(vI,vJ,1827),R=spacing*(0.055+0.112*q);
  if(vF>R||h2(vI,vJ,1828)>(deep?0.59:0.43))return false;
  // Test clearance once per vessel centre. A threshold on the sample
  // itself would leave half a vascular profile along the muscle edge.
  const u=(x-vDx)/1000,v=(y-vDy)/1000,z=1000*sdf(o.sh,u,v);
  if(deep){
    if(z<1660||z>7600||y-vDy>849000)return false
    if(pathOn('invasive-mole')&&abs(v-817)<19&&u< -62&&
      molarBreach(1000*(sarc(o.sh,u,v)-o.bed),z)> -2*R-120)return false;
    const through=pathOn('percreta');
    if((through||pathOn('increta'))&&abs(v-817)<20&&u< -64){
      const s=1000*(sarc(o.sh,u,v)-o.bed);
      if(villousExtent(s,z,through)> -2*R-80)return false;
      if(through&&z>3870&&s> -13400&&s<16400&&bedVesselGap(s,z)<1.9*R+90)return false
    }
  }else{
    if(z<120||v>849&&u> -35)return false;
    const s=1000*(sarc(o.sh,u,v)-o.bed),muscle=muscleBoundary(s),
      base=basal?mix(plateRelief(s),muscle,attachment(s))+120:0;
    if(pathOn('invasive-mole')&&s> -6700&&s<13500&&molarBreach(s,z)> -2*R-160)return false;
    if(z<base+1.6*R+25||z>muscle-1.6*R-25)return false
  }
  const artery=h2(vI,vJ,1829)<0.35;
  vesselRing(x,y,px,vDx,vDy,vF,R,deep&&artery?R*0.32:3+0.065*R,hi(vI,vJ,1830));
  gLab=deep?(artery?'Myometrial artery':'Myometrial vein'):'Decidual vessel';
  return true
}
function decidualCells(x,y,px,h,thick,basal,o){
  if(maternalVessel(x,y,px,390,o,basal))return;
  gLab=basal?'Decidua basalis':'Decidua parietalis';
  placentalCells(x,y,px,false,mn(h,thick-h))
}
// The mosaic of these cells is warped, so each point of a cell places its
// middle a little differently. Whether the cell may stand is decided at one
// place for all of them: the one that the warp carries to the cell's seed.
let pmX=0,pmY=0;
function placentalMiddle(i,j,size){
  const h=hi(i,j,1832),a=size*(i+0.5+((h&65535)/65536-0.5)*0.88),b=size*(j+0.5+((h>>>16)/65536-0.5)*0.88);
  let x=a-8.5,y=b-9;
  for(let n=0;n<9;n++){const u=a-17*vnoise(x/107,y/93,1874);y=b-18*vnoise(y/110,x/116,1873);x=u}
  pmX=x;pmY=y
}
// Large pale polygonal decidual cells with vesicular nuclei. Trophoblast
// columns have more crowded, darker nuclei and smaller cell bodies.
function placentalCells(x,y,px,column,room){
  const detail=detL(px,2,12),w=det(px,1.6,5.5),q=vnoise(x/113,y/103,1831)-0.5;
  let H=column?0.29:0.098,E=column?0.49:0.36,marker=0;
  // Nuclear DAB obscures much of the blue counterstain at low power.
  if(stainMode==='p57')H=column?0.063:0.043;
  if(detail){
    const size=column?14:21;
    voroB(x+17*vnoise(x/107,y/93,1874),y+18*vnoise(y/110,x/116,1873),size,0.88,1832,1.52);
    const r=h2(vI,vJ,1833),t=h2(vI,vJ,1834),ang=TAU*t,
      cleft=sstep(1.4,-0.5,vBS),rim=line(abs(vBS-1),0.61,px);
    E+=detail*(0.19*(r-0.5)-0.14*cleft+0.125*rim+0.095*speck(x/6,y/7));
    if(w){
      const lymph=!column&&t<0.046,b=lymph?3.45:mn(cellInr(vI,vJ,size,0.88,1832),3.36+1.41*t);
      let n=0;
      if(vF<8&&room>0.4&&h2(vI,vJ,1846)<0.86){
        const a=lymph?b:b*(1.05+0.19*r);
        n=nucl(vDx,vDy,a,b,cos(ang),sin(ang),px,lymph?2.85:column?2.27:1.78,lymph?0.12:0.61);
        if(cellEdge&&(n>0||cellTry)){
          const old=cellWait;
          if(!cellAsk(vI,vJ,1832,vDx,vDy,a,b,cos(ang),sin(ang)))n=nM=0;
          if(cellWait&&!old){placentalMiddle(vI,vJ,size);cellQ.x=pmX;cellQ.y=pmY}
        }
        if(stainMode==='p57'&&!lymph)marker=nM*(0.85+0.14*r)*sstep(0.4,3.2,room);
        if(n>0&&!lymph)n+=0.85*aa(0.93-hyp(vDx-b*0.38,vDy+b*0.19),px)
      }
      H=mix(H,0.025+n*sstep(0.4,3.2,room),w)
    }
  }
  // Internal nuclear controls in decidua and implantation-site trophoblast.
  if(stainMode==='p57')oMarker=mix(column?0.174:0.09,marker,w);
  oH+=H;oE+=E+0.11*q
}

// Anchoring villi are cut lengthwise. Their rounded ends follow the
// decidual surface, or the muscle itself where the decidua is deficient.
// h is height above that surface. Deeper villi use intramuralVilli.
function anchorDepth(x,y,s,h){
  const i=Math.round(s/1170),r=h2(i,0,1821),width=i?105+107*r:183,
    u=s-1170*i-(i?280*(h2(i,1,1821)-0.5):0),
    v=h/(i?0.64+0.55*h2(i,2,1821):1),tilt=0.38*(h2(i,3,1821)-0.5),
    t=u+v*tilt+38*sin(v/91+i*3.2);
  // A flared foot, a thinner stem, and two obliquely cut branches.
  const stem=width*(0.91-0.42*sstep(33,197,v))-hyp(t,mx(0,v-355)),
    lobes=sMin(hyp(t-102,v-298)-96,hyp(t+78,v-406)-85,42),
    tip=sMin(-stem,lobes,67),
    edge=tip+33*(vnoise(x/66,y/55,1823)-0.5)+8*(vnoise(x/19,y/21,1824)-0.5);
  return sMin(-edge,h,76)
}
function placentalFoot(x,y,px,s,h,gap,focus,o){
  const depth=anchorDepth(x,y,s,h);
  if(depth<=0){placentalVilli(x,y,px,mn(gap,mn(-depth,h)));return}
  const contact=focus===1;
  if(!contact&&h<65*(1-focus)+5){
    gLab='Anchoring villus · trophoblast column';
    placentalCells(x,y,px,true,h);return true
  }
  placentalVillus(x,y,px,depth,true,o.anchor);
  gLab=(contact?(pathOn('increta')?'Increta · ':pathOn('percreta')?'Percreta · ':'Accreta · '):'')+'Anchoring villus'+(px<6?' · '+(gLab.endsWith('Hofbauer cell')?'Hofbauer cell':gLab.replace('Stem villus · ','').toLowerCase()):'');
  return true
}
