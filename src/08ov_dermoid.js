// Ovarian mature cystic teratoma. Skin folds back over the mural nodule.
// The cut through this nodule includes fat, a small respiratory-type cyst
// and two lobules of cartilage. Adnexa cluster on its broader shoulders.
function ovDermoidPrepare(o){
  if(o.cavity)return;
  retainFields(o,'cavity','mucosa','plates');
  o.cavity=mkShape(crSpline([[-63.14,831.94],[-60.68,828.95],[-56.3,827.25],
    [-52.12,827.86],[-49.6,829.92],[-48.33,833.89],[-48.24,839.08],
    [-48.82,843.75],[-50.72,846.86],[-54.24,848.48],[-58.66,848.48],
    [-62.2,846.22],[-62.85,843.17],[-60.49,842.19],[-56.82,841.88],
    [-53.35,840.13],[-52.39,836.3],[-54.26,833.8],[-57.8,833],[-60.41,833.44],
    [-62.94,834.48]],true,0.28),1.92,0.104,true);
  o.cavity.hz=hairZones(o.cavity,(sex,X,Y)=>X> -61.7&&X< -53.8&&Y>832.8&&Y<835?
    (X< -58.35?5:3):X> -55.9&&X< -51.8&&Y>837&&Y<842?5:0,()=>1);
  o.mucosa=mkShape(crSpline([[-59.39,837.91],[-59.07,837.41],[-58.46,837.5],
    [-58.18,837.38],[-57.83,837.54],[-57.26,837.74],[-57.15,838.02],
    [-57.59,838.11],[-57.92,838.41],[-58.76,838.37],[-59.12,838.5]],true,0.043),0.48,0.035,true);
  o.plates=[mkShape(crSpline([[-59.8,838.41],[-59.48,838.71],[-59.13,838.92],[-58.34,838.81],[-57.84,839.24],
    [-57.92,839.66],[-58.74,840.05],[-59.74,839.87],[-60.13,839.37],[-60.09,838.61]],true,0.092),0.61,0.052),
    mkShape(crSpline([[-57.52,836.87],[-57.08,836.56],[-56.49,836.96],[-56.53,837.47],[-56.98,837.43]],true,0.082),0.46,0.05)]
}
// Hair shafts in cross and oblique section embedded in flakes of shed
// keratin. The extracted sebum between them leaves much of the lumen pale.
function ovLooseHair(px,u,v,b,r,pig){
  hairShaft(px,u,v,b,r,true,280);
  oY*=pig;oH+=0.09+0.27*line(r-b,2,px);
  gLab='loose hair shaft'
}
function ovDermoidContents(x,y,px,d,sh){
  const debris=vnoise(x/1010,y/880,16700),pack=sstep(0.21,0.82,debris+0.34*sstep(570,110,d));
  // Two shafts lie almost in the plane of section, the others fall
  // away from it. Keep each cut clear of the squamous lining.
  if(abs(x+57920)<1070&&abs(y-832640)<450){
    const u=x+57920,v=y-832713+63*sin(u/196)+0.11*u,
      t=u<-53?(u+53)/869:(u+53)/700,
      b=hyp(v,28*t*t);
    if(b<28)return ovLooseHair(px,u,v,b,28,1.21);
    const a=u-36,w=v-92-22*sin(a/140),r=hyp(w,18*(a/425)**2);
    if(r<18)return ovLooseHair(px,a,w,r,18,1.58)
  }
  if(px<87){
    voro(x,y,306,0.91,16701);
    const r=13+21*h2(vI,vJ,16702),z=h2(vI,vJ,16703),len=mn(cellInr(vI,vJ,306,0.91,16701)-3,r+144*z*z*z*z),
      cx=x-vDx,cy=y-vDy;
    if(vF<len&&len>=r&&h2(vI,vJ,16704)<0.07+0.54*sstep(0.2,0.81,vnoise(cx/1010,cy/880,16700))&&
       (abs(cx+57920)>1090||abs(cy-832685)>320)&&sdf(sh,cx/1000,cy/1000)<-(len+52)/1000){
      const a=PI*h2(vI,vJ,16705),u=(vDx*cos(a)+vDy*sin(a))*r/len,
        v=vDy*cos(a)-vDx*sin(a),b=hyp(u,v);
      if(b<r)return ovLooseHair(px,u,v,b,r,1.02+1.18*h2(vI,vJ,16706))
    }
  }
  const w=det(px,9,69),drift=0.79*sstep(235,17,d),
    rib=mn(d,824)+sstep(196,1300,d)*(158*sin(y/196+x/321)+136*sin(x/211-y/562)),
    flake=w?sstep(0.29,0.74,vnoise(x/163,y/141,16707)+0.31*speck(x/132,rib/57)):0,
    t=mix(0.23*pack+0.39*drift,(0.09+0.48*pack+0.32*drift)*flake+0.18*drift,w);
  gLab=t>0.19?'shed keratin':'cyst contents';
  keratinSheets(x,y,rib,px,1);
  oE=0.015+t*oE;oH*=t
}
function ovDermoid(x,y,px,free,o){
  const X=x/1000,Y=y/1000,dist=1000*sdf(o.cavity,X,Y),
    d=dist+sstep(822,90,abs(dist))*(58*(vnoise(x/327,y/214,16708)-0.5)+18*(vnoise(x/67,y/72,16709)-0.5));
  if(d<0)ovDermoidContents(x,y,px,-d,o.cavity);
  else{
    // The fat rises much closer to the lining in the thin wall than
    // beneath the hairy skin of the mural nodule.
    const pad=738*sstep(-50600,-53000,x)*sstep(-64200,-60400,x)*sstep(846200,841900,y)*sstep(830000,832800,y),
      dermis=380+350*vnoise(x/1078,y/659,16722)+pad;
    if(d>=dermis)ovDermoidNodule(x,y,px,d-dermis,free,o);
    else{
      // Use the same maturing epidermis and pilosebaceous units as skin.
      // Here the positive depth runs outwards from the cavity.
      skTk=0.74+0.22*vnoise(x/371,y/392,16710);
      skin(x,y,px,d,X,Y,0,o.cavity,1440);
      skTk=1;gOrg=o.name;
      if(gLab==='Reticular dermis'||gLab==='Dermis')oE*=1-0.25*sstep(180,dermis,d)
    }
  }
  gLab=o.prefix+gLab
}
function ovDermoidNodule(x,y,px,d,free,o){
  const X=x/1000,Y=y/1000,g=1000*sdf(o.mucosa,X,Y);
  if(g<112){
    if(g< -6.5){
      gLab='respiratory cyst lumen';oE=0.041+0.053*vnoise(x/143,y/103,16711);oH=0.024;return
    }
    mucTracheal(sarc(o.mucosa,X,Y)*1000,g,px,x,y,112);
    return
  }
  const cartilageD=1000*mn(sdf(o.plates[0],X,Y),sdf(o.plates[1],X,Y));
  if(cartilageD<0)return cartilage(x,y,px,-cartilageD,false);
  const gap=mn(mn(d,free),mn(g-112,cartilageD)),
    lobule=930*(vnoise(x/639,y/527,16716)-0.41)+183*(vnoise(x/288,y/173,16717)-0.5),
    bridge=67+91*vnoise(x/390,y/336,16720)+57*(vnoise(x/100,y/169,16721)-0.5);
  let fatRoom=mn(gap-bridge,lobule);
  // Admit a vessel by its center. Keep its whole wall clear of the
  // cartilage and leave a cuff of collagen between it and the fat.
  voro(x,y,407,0.97,16712);
  const r=mn(17+63*h2(vI,vJ,16713),cellInr(vI,vJ,407,0.97,16712)-11),
    u=(x-vDx)/1000,v=(y-vDy)/1000;
  if(vF<r+53&&h2(vI,vJ,16714)<0.26&&sdf(o.cavity,u,v)>1.5+r/1000&&sdf(o.contour,u,v)<-(240+r)/1000&&
    sdf(o.mucosa,u,v)>(115+r)/1000&&sdf(o.plates[0],u,v)>r/1000&&sdf(o.plates[1],u,v)>r/1000){
    if(vF<r){
      vesselRing(x,y,px,vDx,vDy,vF,r,0.21*r+5,16715);
      gLab='stromal vessel';return
    }
    fatRoom=mn(fatRoom,vF-r-12-38*vnoise(x/110,y/85,16723))
  }
  if(fatRoom>0)return fatLob(x,y,px,fatRoom);
  gLab='fibrous stroma';
  fibro(x,y,px,mix(0.54,0.45+0.21*vnoise(x/560,y/317,16718),sstep(0,140,d)),16719)
}
