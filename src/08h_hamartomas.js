// PTEN hamartoma tumour syndrome. Each of these findings also has its own slide.

// Four thyroid nodules. Predominantly large colloid follicles in two,
// more cellular and microfollicular in the other two. Each has a thin,
// uneven collar of compressed stroma. Positions and lengths in µm.
const nodularSites=[[-22900,267400,7400,8190,518],[-19200,279500,3100,3560,116],
                    [23300,281100,4820,5670,406],[22200,258000,3850,4540,129]];
// At the close pair, keep distance continuous across the interval
// between the two nodules, for fitting normal follicles in the gap.
function noduleGap(x,y){
  const i=x<0?0:2,a=nodularSites[i],b=nodularSites[i+1];
  return mn(hyp(x-a[0],(y-a[1])*a[2]/a[3])-a[2],hyp(x-b[0],(y-b[1])*b[2]/b[3])-b[2])+150*(vnoise(x/1000,y/1000,1650)-0.5)
}
function thyroidNodules(x,y,px,gap){
  const pitch=nodularSites[(x<0?0:2)+(y>(x<0?275660:272000)?1:0)][4],small=pitch<200,
    d=-gap-32-55*vnoise(x/780,y/780,1651),w=detL(px,pitch/12,pitch*0.65);
  if(d<=0){gLab='Thyroid nodule · compressed stroma';fibro(x,y,px,0.74,1652);return}
  gLab=small?'Thyroid nodule · small follicles':'Thyroid nodule · distended follicles';
  const em=small?0.391:0.543,hm=small?0.104:0.044;
  if(w===0){oE+=em;oH+=hm;return}
  unitBorder(x,y,pitch,0.81,1653,pitch*0.245,1);
  let rad=cellInr(vI,vJ,pitch,0.81,1653),b=vBS;
  if(d<pitch*1.8){
    const u=x-vDx,v=y-vDy;
    rad=mn(rad,-noduleGap(u,v)-32-55*vnoise(u/780,v/780,1651));
    b=sMin(b,d,0.24*pitch)}
  const z=h2(vI,vJ,1654),t=h2(vI,vJ,1655),extra=mx(0,vF-rad),
    a=rad>15?b-0.46*extra*extra/rad-3:-1,ep=small?9+z*4:4.4+z*2.6;
  let E,H;
  if(a<0){
    gLab='Thyroid nodule · interfollicular stroma';
    fibro(x,y,px,0.44,1656);
    E=oE;cellsN(x,y,px,16,0.5,2.1,1.8,0.2,1657);H=oH
  }else if(a<ep){
    gLab=small?'Thyroid nodule · cuboidal lining':'Thyroid nodule · flattened lining';
    const n=mx(6,Math.round(TAU*(rad*1.1-3-ep/2)/(small?7.6:10.4)));
    E=small?0.49:0.52;
    H=0.12+mix(0.42,ringN(atan2(vDy,vDx),vF,a,ep/2,n,small?3.12:1.56,small?2.59:3.25,px,1.85,0.41,vI*31+vJ),det(px,1.6,5))
  }else{
    gLab='Thyroid nodule · colloid';
    const cleft=aa(a-ep-(1+5*t),px);
    H=0.04*cleft;E=(small?0.29+0.38*z:0.47+0.5*z)*cleft;
    if(!small&&px<6&&z>0.59){ // fissures in dense colloid
      const u=x*cos(5*t)-y*sin(5*t),v=x*sin(5*t)+y*cos(5*t),r=u/24+1.4*vnoise(u/75,v/43,1658);
      E*=1-0.95*line(abs(r-Math.round(r))*24,1.04,px)*sstep(0.41,0.69,vnoise(r*4,v/65,1659))
    }
  }
  oE=mix(em,E,w);oH=mix(hm,H,w)
}

// Lhermitte–Duclos disease. Follow the actual pial outline through
// successive folds in one hemisphere. Widen the granular layer inwards
// at the expense of the medullary core, preserving the fissures.
function dysplasticFolia(x,y,px,um,o){
  const shift=x-31300+0.11*(y-125000)+1630*(vnoise(x/4100,y/3400,1660)-0.5);
  if(shift<=0||um>1100)return false;
  // Fade through a short transition at the medial border. No normal
  // Purkinje row under the affected molecular layer.
  const load=sstep(0,3800,shift);
  if(load<1){
    cerebellarLayers(x,y,px,um,o);
    const e=oE,h=oH,k=oY,label=gLab;oE=0;oH=0;oY=0;
    dysplasticCortex(x,y,px,um,o);
    oE=mix(e,oE,load);oH=mix(h,oH,load);oY=mix(k,oY,load);if(load<0.5)gLab=label
  }else dysplasticCortex(x,y,px,um,o);
  return true
}
function dysplasticCortex(x,y,px,um,o){
  if(um<322){
    // Abnormal fibres run through the molecular layer parallel to the pia.
    gLab='Dysplastic folium · molecular layer';
    const q=um+17*vnoise(x/80,y/85,1661)+8*vnoise(x/32,y/29,1662);
    oE+=0.325+det(px,0.85,5)*(0.063*sin(q*1.43)+0.042*sin(q*2.34));
    oH+=0.026;
    cellsN(x,y,px,26,0.43,2.34,1.86,0.2,1663);return}
  if(um>1020){whiteM(x,y,px);return}
  const w=detL(px,3,24),edge=sstep(321,363,um)*sstep(1020,845,um);
  gLab='Dysplastic folium · expanded granular layer';
  // A fine neuropil crossed by glial nuclei and large, variably sized
  // ganglion cells with pale nuclei, distinct nucleoli and Nissl clumps.
  let E=0.396,H=0.113;
  if(w>0){
    E=0.394;H=0.042;
    voro(x,y,36,0.64,1664);
    const z=h2(vI,vJ,1665),t=h2(vI,vJ,1666),a=6*t,r=mn(10+z*8,cellInr(vI,vJ,36,0.64,1664)-0.72),
      ok=vF<r+2&&h2(vI,vJ,1667)<0.91;
    let m=0;
    if(ok){
      const depth=cblUm(x-vDx,y-vDy,o);
      if(depth>322+r&&depth<1015-r){
        const u=vDx*cos(a)+vDy*sin(a),v=vDy*cos(a)-vDx*sin(a),
          b=hyp(u,v*(1.22+0.15*u/r)),grain=secDetail?speck(x/1.9,y/1.9)*secDetail:0,
          dn=hyp(u-0.21*r,v+1.32),rn=mn(5.7+1.6*t,0.54*r),n=aa(rn-dn,px);
        m=aa(r-b+1.1*grain,px);
        if(m>0.5)gLab='Dysplastic ganglion cell';
        const N=0.12+0.26*sstep(0.75,1,dn/rn)+0.13*grain+2.15*aa(1.45-hyp(u-0.17*r,v+0.5),px);
        H=mix(H,mix(0.24+0.36*grain+0.08*z,N,n),m);E=mix(E,mix(0.68,0.22,n),m)
      }
    }
    if(m<1){const old=oH;cellsN(x,y,px,19,0.49,2.31,1.9,0.29,1668);H+=(oH-old)*(1-m);oH=old}
    E=mix(0.396,E,w);H=mix(0.113,H,w)
  }
  if(edge<1){
    if(um>845)whiteM(x,y,px);
    else {oE=0.325;oH=0.04}
    E=mix(oE,E,edge);H=mix(oH,H,edge);
    if(um<845||edge>=0.5)gLab='Dysplastic folium · expanded granular layer'
  }
  oE=E;oH=H
}

// Lobules of clear outer-root-sheath cells descend from the epidermis.
// These replace three neighbouring sebaceous units on the bridge of
// the nose. One smaller papule lies farther down the same surface.
const trichNests=[[-472,410,281],[-242,726,192],[42,645,293],[362,423,241],
                  [526,704,161],[151,962,151],[-590,574,143]];
function trichilemmoma(x,y,px,s,d){
  const small=s>201600,scale=small?0.46:1,u=(s-(small?202750:199825)-0.23*d)/scale,v=d/scale;
  if(abs(u)>(small?900:1040)||v>1200)return false;
  // Merge the necks of the lobules, leaving rounded clefts between their bases.
  let b=ucap(u,v-15,785,617,258),best=b,arc=u;
  for(const q of trichNests){
    const a=u-q[0],c=v-q[1],r=q[2],gap=r-hyp(a,c);
    b=sMax(b,gap,87);
    if(gap>best){best=gap;arc=atan2(a,c)*r}
  }
  b=b*scale+9*(vnoise(x/79,y/79,1670)-0.5);
  if(b<0){
    if(d<165||v>900)return false;
    gLab='Reticular dermis';fibro(x,y,px,0.72,1671);return true}
  const k=21+(55+17*sin(u/43))*sstep(756,384,abs(u))+143*sstep(159,31,abs(u+78));
  if(d<k*scale){
    gLab='Trichilemmoma · surface keratin';
    oE+=0.66+det(px,0.6,3)*0.17*sin((d-k*scale)*1.7);oH+=0.032;return true}
  const gap=b-(6+6*vnoise(x/95,y/95,1672));
  if(gap<0){gLab='Trichilemmoma · thick basement membrane';oE+=1.13;oH+=0.08;return true}
  if(gap<11){
    gLab='Trichilemmoma · peripheral palisade';
    const t=arc*scale/6.44,k=floor(t);
    oH+=0.19+mix(0.63,nucl(gap-4.82-1.1*h2(k,9,1673),(t-k-0.5)*6.44,3.71,2.32,1,0,px,2.02,0.32),det(px,1,5));
    oE+=0.47;return true}
  const clear=sstep(12,75,gap)*sstep(0,141,v-k),w=det(px,1.3,6);
  gLab=clear>0.5?'Trichilemmoma · clear cells':'Trichilemmoma · squamoid cells';
  let H=mix(0.32,0.185,clear),E=mix(0.432,0.115,clear);
  if(w>0){
    unitBorder(x,y,14.1,0.75,1674);
    const n=mn(3.24+0.73*h2(vI,vJ,1675),cellInr(vI,vJ,14.1,0.75,1674)-0.39);
    H=mix(H,mix(0.17,0.047,clear)+nucl(vDx,vDy,n,n*0.9,1,0,px,1.89,0.46),w);
    E+=w*(mix(0.098,0.035,clear)+0.07*(h2(vI,vJ,1676)-0.5)-0.042+line(vB,0.58,px)*mix(-0.05,0.26,clear))
  }
  oH+=H;oE+=E;return true
}

// Confluent broad-based papules amid the filiform papillae. The tangent
// coordinate follows the dorsal tongue. The epithelial covering turns
// over lobulated stromal cores, with vessels in their papillary tips.
const oralPapules=[[-1410,357,305,658],[-840,433,423,791],[-113,528,457,895],
                   [526,364,302,699],[1134,395,358,842],[1752,350,259,602]];
function oralPapillomas(x,y,px,t,g){
  const u=t-tgCV-22280,h=-g;
  // Carry each end through the gap between two leaning papillae
  // (slots 46 through 56 in tgField) to avoid cutting either one.
  const a=mx(h,0),edge=u+0.25*a+0.0003*a*a;
  if(edge< -2040||edge>2800||h>1470||g>500)return false;
  let outer=g,core=g-0.55*(330+60*sin(TAU*t/260+3*vnoise(t/700,1,391)));
  for(const p of oralPapules){
    const a=u-p[0],b=p[3],r=p[2];
    outer=sMax(outer,ucap(a,h+128,p[1],r,b+128),103);
    for(let i=-1;i<=1;i++){
      const v=a-i*r*0.51,w=b-(i?95:0)+19*sin(p[0]+i);
      core=sMax(core,ucap(v,h+123,r*0.267,r*0.19,w+123),116)
    }
  }
  if(outer<0){gOrg='Oral cavity';gLab='Lumen';return true}
  const j=12+4*sin(t/24);
  if(outer<j){gLab='Oral papilloma · keratin';oE+=0.76;oH+=0.037;return true}
  if(core<0){
    tgV=outer-j;tgC=core;
    tgEpi(x,y,px,0.27);
    const w=det(px,1.5,7);
    oH=mix(core> -9?0.581:0.218,oH,w);oE=mix(core> -9?0.445:0.422,oE,w);
    gLab=core> -9?'Oral papilloma · basal layer':'Oral papilloma · squamous epithelium';
    return true}
  if(core>16&&px<9&&g<125){
    voro(x,y,63,0.9,1681);
    if(vF<7.4&&h2(vI,vJ,1682)<0.55){
      gLab='Oral papilloma · capillary';
      if(vF>5.8){oE+=0.45;oH+=0.56}else{oE+=0.09;oR+=1.39*rbcM(x,y,px,1683,0.67)}
      return true}}
  gLab='Oral papilloma · fibrovascular core';
  const wd=sstep(157,430,g);
  fibro(x,y,px,mix(0.43,0.66,wd),1684);
  cellsN(x,y,px,13,0.5*(1-wd),2.34,1.9,0.2,1685);
  return true
}

// Juvenile-type hamartomatous polyps. Columnar epithelium follows the
// lobulated outline down the stalk and joins the ordinary crypts at a
// gap between slots. The muscularis mucosae stays in the bowel wall.
function polypHead(u,v,r){
  const a=atan2(u,v);
  return r*(0.95+0.054*cos(6*a+1.2)+0.047*sin(4*a+0.3)+0.025*cos(11*a))+68*(vnoise(u/560,v/740,1690)-0.5)-hyp(u,v)
}
function hamartomatousPolyp(x,y,px,g,t){
  const small=y>759500,u=(small?763180:755840)-y,v=(small?-114880:-117390)-x,
    z=t-(small?203424:210756),neck=small?468:624,L=small?1610:2660,r=small?1170:1835,
    a=u-0.09*v-83*sin(v/370),b=v-L;
  if(abs(u)>r+820||v>L+r+310||g>478)return false;
  const head=polypHead(u-290,b,r);
  // Towards the base the stalk is measured along the folded surface.
  const s=mix(z,a,sstep(10,935,-g)),stalk=neck-abs(s);
  if(g>0&&abs(z)>neck+156)return false;
  const d=sMax(head,mn(stalk,L-v),340);
  if(d< -156&&head<0)return false;
  const wall=sMax(d,g,156);
  if(wall<0)return false;
  const nearHead=head>stalk||v>L;
  const wo=detL(px,44,245);
  gLab='Hamartomatous polyp · expanded lamina propria';
  if(!wo){oE+=0.211;oH+=0.133;return true}
  if(wall<21){
    const q=nearHead?r*atan2(u-290,b):d>g?v:abs(s);
    gLab='Hamartomatous polyp · surface';
    colEpi(q,wall,21,px,6.6,0.32,1691,0.5,0,0.025)
  }else if(!polypCrypt(x,y,px,u-290,b,r)){
    // Capillaries and small vessels follow the stalk into the head.
    const len=(L-r+110)/2;
    if(abs(v-len+132)<len&&gutVenule(v-len+132,a-39*sin(v/167),len,54,px,1692,false)){
      gLab='Hamartomatous polyp · vessel'
    }else{
      const z=vnoise(x/175,y/175,1695);
      fibro(x,y,px,mix(0.33,0.16,z),1696);
      cellsN(x,y,px,9.24,0.32+0.63*z,2.44,2.08,0.25,1697)
    }
  }
  oE=mix(0.211,oE,wo);oH=mix(0.133,oH,wo);oR*=wo;
  return true
}
function polypCrypt(x,y,px,u,b,r){
  // Fit each dilated gland to its neighbours and the outer surface
  // by its centre, including enough room for an intact goblet cell row.
  voro(x,y,292,0.62,1698);
  const rad=mn(cellInr(vI,vJ,292,0.62,1698)-9,(polypHead(u-vDx,b-vDy,r)-36)*0.72);
  if(rad<49||vF>rad)return false;
  const q=h2(vI,vJ,1699),a=atan2(vDy,vDx),soft=detL(px,6,44),
    lumen=mn(24+q*145,(rad-22)*0.83),d=vF-lumen*(1+0.135*sin(2*a+11*q)+0.051*cos(3*a+5*q));
  if(d>21)return false;
  if(d<0){
    gLab='Hamartomatous polyp · retained mucus';
    const z=vnoise(x/62,y/48,1700);
    oE+=0.049+0.095*z;oH+=0.035+0.081*z;
    if(z>0.66)cellsN(x,y,px,11,0.38,2.11,2.3,0.16,1701)
  }else{
    gLab='Hamartomatous polyp · cystic gland';
    const arc=6.6*Math.round(TAU*(lumen+16)/6.6)*(0.5+a/TAU);
    colEpi(arc,d,21,px,6.6,0.48,vI*31+vJ,0.49,0,0.015);
    oE=mix(0.425,oE,soft);oH=mix(0.236,oH,soft)
  }
  return true
}
