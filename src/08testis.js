// Coronal left testis. A short shared lateral border keeps a field of
// displaced tubules in view across the comparison. The opposite margins,
// poles and relative amounts of residual parenchyma differ in each case.
function testisTumors(junction){
  const mass=(path,pts,lvi)=>{
    const sh=mkShape(crSpline(pts,true,0.31),2,0.113,false,[0,0]);
    NEW(add('Testis',sh,1.47,testisMass,{sex:1,app:1,junction,path,lvi}))
  };
  const edge=[[17.225,955.98],[17.311,956.53],[17.344,956.814],[17.377,957.098],
    [17.409,957.382],[17.416,957.66],[17.411,957.937]];
  mass('seminoma',[[5.96,955],[6.58,952.5],[9.2,950.18],[12.5,949.8],
    [15.2,951.5],[16.6,954.1],...edge,[16.65,961],[13.2,963.7],
    [10.4,964.6],[7.56,963],[6.13,960.25]]);
  mass('embryonal',[[5.84,954.8],[6.14,952.75],[7.56,951.45],[9.62,951.67],
    [11.37,951.47],[12.44,952.62],[14.42,952.92],[15.33,954.94],...edge,
    [16.63,959.63],[17.21,960.6],[16.87,962.17],[17.94,964.07],
    [16.37,966.28],[14.23,966.51],[12.91,968.97],[10.03,969.14],[8.98,967.08],
    [7.5,966.92],[6.37,965.24],[6.46,963.79],[5.34,962.87],[4.81,959.46],
    [6.44,957.56],[7.08,956.12]],{x:5470,y:953280,i:27,j:4650});
  mass('yst',[[7.37,951.41],[8.81,949.32],[11.45,948.67],[13.39,949.45],
    [14.09,951.26],[15.76,952.26],...edge,[16.93,959.57],
    [14.42,960.78],[11.05,959.61],[10.04,957.51],[7.67,955.77]]);
  mass('leydig',[[10.3,957.95],[10.78,955.88],[12.2,954.57],[14.61,954.26],
    [16.58,955.37],[17.4,957.3],[16.52,959.51],[14.1,960.83],[11.58,960.18]]);
  mass('mixed-gct',[[5.94,951.42],[8.45,949.26],[12.18,948.76],[15.06,950.47],
    [15.87,952.63],...edge,[18.4,960.06],[18.2,963.38],
    [16.43,967.57],[14.31,970.21],[11.38,970.69],[9.22,969.35],[7.13,966.54],
    [5.61,962.8],[4.68,960.01],[5.22,956.93]],{x:5010,y:962490,i:25,j:4694});
}
function testisMass(x,y,px,d,o){
  mitSite=testisMass;mitO=o;
  const ley=o.path==='leydig',emb=o.path==='embryonal',mixed=o.path==='mixed-gct';
  let depth=-1000*d;
  if(depth<570){
    // The inverse displacement compresses entire seminiferous tubules,
    // fading to zero outside the mass. Assign the whole profile by the
    // location of its original center, including its myoid layer.
    // Average the normal over several tubule diameters. At a lobular
    // notch, a sharp turn of the local normal would stretch the cells.
    const X=x/1000,Y=y/1000,h=0.36,lvi=o.lvi,
      shift=257*sstep(-1470,0,depth)/(2*h);
    let u=x-shift*(sdf(o.sh,X+h,Y)-sdf(o.sh,X-h,Y)),
      v=y-shift*(sdf(o.sh,X,Y+h)-sdf(o.sh,X,Y-h));
    // Broaden one interstitial septum just outside the invasive front.
    // It takes the place of one whole profile, bowing adjacent tubules.
    if(lvi&&abs(x-lvi.x)<350&&abs(y-lvi.y)<350){
      const a=x-lvi.x,b=y-lvi.y,s=0.391*sstep(350,98,hyp(a,b));
      u-=s*a;v-=s*b
    }
    const inr=ductUnit(u,v,205,332),dx=vDx,dy=vDy,i=vI,j=vJ,
      rb=ductDepth(dx,dy,inr,332);
    if(lvi&&i===lvi.i&&j===lvi.j&&rb>=0)
      return testisVenousInvasion(x,y,px,x-lvi.x,y-lvi.y,mixed,rb);
    const outside=1000*sdf(o.sh,(u-dx)/1000,(v-dy)/1000)+257,
      patch=h2(i,j,16216),preserve=outside>0||(!ley&&outside> -292&&patch<(emb||mixed?0.65:0.22));
    if(preserve){
      if(rb>=0){
        // Scattered GCNIS-bearing tubules between ordinary profiles.
        if(!ley&&inr>42&&outside<920&&h2(i,j,16217)<
          sstep(920,485,outside)*(0.16+0.87*vnoise((u-dx)/668,(v-dy)/583,16218)))
          return germInSitu(u,v,px,rb,inr,dx,dy,i,j);
        return testis(u,v,px,-2,o)
      }
      // Thin tongues of embryonal carcinoma track between intact
      // tubules beyond the solid mass. Vary the width of the front.
      if(emb&&depth> -241)
        depth+=229*sstep(0.22,0.75,vnoise(x/292,y/321,16286))*sstep(0.12,0.56,vnoise(x/106,y/83,16287));
      depth=sMin(depth,-rb-(emb?1.2:5),emb?6:19)
    }else depth=sMax(depth,rb+6,16);
    if(depth<=0&&preserve)return testis(u,v,px,-2,o)
  }
  const band=vnoise(x/353,y/317,16219),free=depth-(ley?26+77*band:emb?1+8*band:5+24*band);
  if(free<=0){
    fibroP(x,y,px,ley?0.72:0.54,o.sh,depth);
    gLab=mixed?'Mixed germ cell tumor · reactive stroma':ley?'Leydig cell tumor · compressed stroma':emb?'Embryonal carcinoma · reactive stroma':
      o.path==='yst'?'Yolk sac tumor · reactive stroma':'Seminoma · fibrous septum';
    return
  }
  if(mixed)mixedGermCell(x,y,px,free,o.sh);
  else if(ley)leydigTumor(x,y,px,free);
  else if(emb)embryonalField(x,y,px,free);
  else if(o.path==='yst')yolkSacField(x,y,px,free,o.sh);
  else seminomaField(x,y,px,free,'Seminoma · ')
}

// In the mixed tumor, irregular tongues and islands of each component
// extend between the other. A thin stromal strand separates some groups.
function mixedSide(x,y){
  const v=y-957500,
    folds=(x-11500)*0.78+610*sin(v/994)+136*sin(v/307),
    bay=sMax(folds,1813-hyp(0.84*(x-9690),y-960430),504),
    tongues=sMin(sMin(bay,hyp(x-13670,(y-960831)*0.74)-1756,490),
      hyp(0.86*(x-13512),y-954365)-1381,517);
  return tongues+
    759*(vnoise(x/266,y/201,16280)-0.5)+211*(vnoise(x/88,y/73,16281)-0.5)+
    45*(vnoise(x/24,y/23,16282)-0.5)
}
function mixedGermCell(x,y,px,room,sh){
  const side=mixedSide(x,y),
    space=mn(room,abs(side)*0.56-16*sstep(0.34,0.82,vnoise(x/107,y/121,16283)));
  if(space<=0){
    fibro(x,y,px,0.398,16284);
    cellsN(x,y,px,15.6,0.46,2.71,1.94,0.2,16285);
    gLab='Mixed germ cell tumor · intervening stroma'
  }else if(side<0)embryonalField(x,y,px,space,undefined,'mixed');
  else yolkSacField(x,y,px,space,sh,true)
}

// Enlarged atypical germ cells along the basement membrane, interspersed
// with Sertoli cells. There are no maturing spermatocytes or sperm tails.
function germInSitu(x,y,px,rb,inr,dx,dy,i,j){
  const w=detL(px,10,83),fine=det(px,1.7,9),c=h2(i,j,16220),
    basal=rb-5.1-4.8*c,thick=27+13.3*c+(w?7.3*speck(x/26,y/33):0),
    kit=stainMode==='cd117',oct=stainMode==='oct4',inh=stainMode==='inhibin';
  gLab='GCNIS · involved tubule';
  if(w){
    if(basal<0){
      gLab='GCNIS · basement membrane';oE=0.665;
      oH=mix(0.092,0.034+ringN(atan2(dy,dx),vF,rb,1.98,Math.round(TAU*inr/31),
        0.88,4.8,px,1.91,0.18,i+j*31),fine)
    }else{
      const lining=sstep(thick+14,thick-4,basal);
      oE=0.084+0.106*lining+0.078*speck(x/4,y/4)*secFibre;
      if(fine&&basal<thick+17){
        unitBorder(x,y,14.74,0.64,16221);
        const a=vDx,b=vDy,k=vI,l=vJ,z=h2(k,l,16222),
          f=ductDepth(dx-a,dy-b,inr,332)-5.1-4.8*c,
          sertoli=h2(k,l,16223)<0.21,
          cell=f>(sertoli?4:5.5)&&f<26+13.3*c+5.4*speck((x-a)/26,(y-b)/33),
          r=mn(cellInr(k,l,14.74,0.64,16221)-0.28,4.43+1.08*z),
          hn=cell?nucl(a,b,r,r*(sertoli?0.55:0.88),cos(PI*z),sin(PI*z),px,2.22,sertoli?0.64:0.89):0,
          mask=hn?nM:0;
        if(cell&&lining>0.29)gLab=sertoli?'GCNIS · Sertoli cell':'GCNIS · atypical germ cell';
        oH=0.028+hn;oE+=lining*(0.151*line(vB,0.44,px)+0.075*z)+(sertoli?0.14*lining:0);
        if(cell){
          if(oct&&!sertoli)oMarker=(0.73+0.39*z)*mask;
          if(kit&&!sertoli)oMarker=germKit(x,y,px,mn(vB,basal),mask,z)*lining;
          if(inh&&sertoli)oMarker=(0.37+0.32*z)*(1-0.91*mask)*lining
        }
      }else oH=0.03;
      if(fine<1){
        oH=mix(0.025+0.212*lining,oH,fine);
        if(kit||oct||inh)oMarker=mix((inh?0.066:kit?0.129:0.159)*lining,oMarker,fine)
      }
    }
  }
  if(w<1){
    oE=mix(0.232,oE,w);oH=mix(0.148,oH,w);
    if(kit||oct||inh)oMarker=mix(inh?0.039:kit?0.078:0.107,oMarker,w)
  }
}
