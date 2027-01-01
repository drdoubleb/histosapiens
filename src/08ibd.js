// Two H&E examples of inflammatory bowel disease. Follow the native
// surface through the folds. t is distance along the lining, in µm.
// Phase the ends of each field over many crypts. A whole pair of crypts
// shares the same activity, even where its base has turned to one side.
const IBD_UC='UC · ',IBD_CD='Crohn’s · ';
function ibdActivity(nm,t,uc){
  const s=(floor(t/156)+0.5)*156;
  if(uc){
    const k=nm==='Descending colon'?sstep(27800,35400,mn(s,269800-s)):1;
    return k*(0.76+0.24*vnoise(s/2330,3,8711))
  }
  // Two separate colonic segments. Even in an involved segment,
  // activity can vary considerably between adjacent groups of crypts.
  const d=nm==='Descending colon'?mx(12100-abs(s-60800),6080-abs(s-224000)):
    mx(16100-abs(s-82300),4870-abs(s-180900));
  return sstep(0,3200,d)*sstep(0.19,0.68,vnoise(s/1660,1,8712))
}
function ibdLabel(prefix){
  if(gLab!=='Lumen')gLab=prefix+gLab
}
// Exposed fibrin over an ulcer bed. Intact neutrophils alternate with
// karyorrhectic debris. Use the same segmented nucleus as in blood.
function ibdSlough(x,y,px,bare){   // (bare: something of the caller's own lies over the cell here)
  const w=det(px,1.5,6),z=vnoise(x/47,y/56,8713);
  gLab='Fibrinopurulent exudate';
  oE+=0.23+0.2*z+0.21*(vnoise(x/16,y/5,8714)-0.5);
  oH+=0.05+(1-w)*(0.085+0.21*z);
  if(!w||bare)return;
  voro(x,y,10.8,0.55,8715);
  const i=vI,j=vJ,u=h2(i,j,8716),a=vDx,b=vDy,l=vF;
  if(u<0.22+0.68*vnoise((x-a)/47,(y-b)/56,8713)){
    // Crowded cells are a little smaller, so that a neighbor does not clip their lobes.
    const r=mn(5,mx(4.1,cellInr(i,j,10.8,0.55,8715)+0.9));
    if(cellEdge&&(l<r||cellTry)&&!cellAsk(i,j,8715,a,b,r,r,1,0))return;
    const e=oE,h=oH,k=6.3/r,c=leuko(a*k,b*k,l*k,px*k,0.59*h2(i,j,8717));
    oH=h+(oH-h)*w;oE=mix(e,oE-c*e,w);
    if(c>=1)return
  }
  // Fragments of nuclei between them, each clear of the cell beside it.
  voro(x,y,5,0.8,8718);
  const q=vF,r=0.6+1.1*h2(vI,vJ,8720),X=x-vDx,Y=y-vDy;
  if(q>=r+px||h2(vI,vJ,8719)>=0.32)return;
  voro(X,Y,10.8,0.55,8715);
  if(vF>5+r||h2(vI,vJ,8716)>=0.22+0.68*vnoise((X-vDx)/47,(Y-vDy)/56,8713))oH+=w*aa(r-q,px)*1.67
}
// Granulation tissue extends below the debris and up the shoulders.
// Open capillary loops, plump fibroblasts and a mixed inflammatory infiltrate.
function ibdRepair(x,y,px,d,bed){
  gLab='Granulation tissue';
  const w=det(px,2,8);
  if(w&&d>0){
    voro(x,y,58,0.7,8721);
    const a=vDx,b=vDy,i=vI,j=vJ,r=5+6*h2(i,j,8722);
    if(vF<r&&h2(i,j,8723)<0.52){
      const c=sstep(0,18,d)*sstep(0,25,bed-d-24)*w;
      if(c){
        gLab='Capillary';vesselRing(x,y,px,a,b,vF,r,1.9,i+17*j);
        oE=mix(0.41,oE,c);oH=mix(0.20,oH,c);oR*=c;
        if(c<0.5)gLab='Granulation tissue';
        return
      }
    }
  }
  const k=vnoise(x/77,y/91,8724);
  fibro(x,y,px,0.36+0.15*k,8725);
  oH+=(1-w)*(0.14+0.14*k);oR+=(1-w)*0.047;
  if(w){
    voro(x,y,10.7,0.53,8726);
    const i=vI,j=vJ,a=vDx,b=vDy,u=h2(i,j,8727),z=h2(i,j,8728),ask=cellEdge&&(vF<5.4||cellTry);
    if(u<0.27+0.26*vnoise((x-a)/77,(y-b)/91,8724)){
      const r=u<0.13?5.3:3.7;
      if(ask&&!cellAsk(i,j,8726,a,b,r,r,1,0))return;
      const h=oH,e=oE,c=leuko(a*1.18,b*1.18,vF*1.18,px*1.18,u<0.13?z*0.59:0.68);
      oH=mix(h,oH-c*h,w);oE=mix(e,oE-c*e,w);
      if(c>=0.5)gLab=u<0.13?'Neutrophil':'Lymphocyte'
    }else if(u<0.81){
      const angle=z*PI;
      if(ask&&!cellAsk(i,j,8726,a,b,4.3,1.64,cos(angle),sin(angle)))return;
      oH+=w*nucl(a,b,4.3,1.64,cos(angle),sin(angle),px,1.67,0.27)
    }
  }
}
// Signed distance into a defect, measured from the injured surface.
// Use a common bed and exudate on both sides of the comparison.
function ibdUlcer(x,y,px,d,bed,uc,t,z,cap){
  d+=29*(vnoise(x/49,y/60,8729)-0.5)+8*(vnoise(x/9,y/11,8730)-0.5);
  if(px<CELL_PX&&d> -bed-30)cellEdge=true;
  if(d< -bed)return false;
  if(d>0){
    if(d>cap*(0.72+0.56*vnoise(x/108,y/117,8731)))gLab='Lumen';
    else ibdSlough(x,y,px)
  }else{
    ibdRepair(x,y,px,-d,bed);
    // Let individual cells of the damaged glands persist into the
    // granulation tissue instead of shearing off the rows of nuclei.
    if(d+bed<38&&z<478){
      const e=oE,h=oH,r=oR,label=gLab;
      oE=oH=oR=0;
      if(ibdCrypts(t,z,px,ibdActivity('Descending colon',t,uc),uc)){
        const k=sstep(0,38,d+bed);
        oH=mix(oH,h,k);oE=mix(oE,e,k);oR=mix(oR,r,k);
        if(k>0.5)gLab=label
      }else{oE=e;oH=h;oR=r;gLab=label}
    }
  }
  if(px>=6&&gLab!=='Lumen')gLab=uc?'Superficial ulcer':'Fissuring ulcer';
  return true
}
// UC. Shallow, broad ulcers leave islands of surviving mucosa.
// Most of the injury lies above muscularis mucosae. Only the deepest
// part of the main defect extends into superficial submucosa.
function ibdSurface(x,y,px,t,z){
  if(z<0||z>850)return false;
  const main=t<64230,mid=main?62280:t<73000?64850:t<175000?89800:215340,
    r=main?1700:mid===64850?578:1160,u=(t-mid)/r;
  if(abs(u)>1.15)return false;
  const k=1-u*u,h=main?630:410,
    floorD=h*k+113*(vnoise(t/277,z/390,8732)-0.5)+46*(vnoise(t/95,z/80,8733)-0.5);
  return ibdUlcer(x,y,px,(floorD-z)/hyp(1,2*h*u/r),114*sstep(0,150,z),true,t,z,78)
}
// Crohn's. The cleft cuts through submucosal fibrosis and ends between
// the muscle bundles. It has a wide mouth, uneven sides, a short lateral
// branch and a blind, rounded tip. s and g follow the underlying wall.
function ibdFissure(x,y,px,s,g,t,gm){
  if(gm<0||abs(s-62280)>1280)return false;
  const u=s-62280,z=g-70,
    a=u-108*sin(z/480)+56*sin(z/151)-110*sstep(1700,2490,z),
    width=132+390*sstep(920,0,z)-71*sstep(1920,2800,z)+93*(vnoise(z/185,0,8734)-0.5),
    tip=width-hyp(a,mx(0,z-2790)),
    b=c01((z-1610)*0.00081+(u+57)*0.00129),
    branch=89-38*b-hyp(u+57-559*b,z-1610-354*b+51*sin(PI*b)),
    d=mx(tip,branch)+74*(vnoise(s/120,g/164,8735)-0.5);
  return ibdUlcer(x,y,px,d,164*sstep(0,185,gm),false,t,gm,45+42*sstep(1250,0,g))
}
function ibdMucosa(x,y,px,o,nm,t,z,tm,uc,edge){
  if(nm==='Ileum'||z<0)return false;   // (the ileum draws its own short villi: see ibdVilli)
  const k=ibdActivity(nm,t,uc);
  if(!k)return false;
  // Where the sigmoid turns out of plane its own staggered rows keep
  // the oblique geometry. Preserve them through this cut.
  if(obOn){
    if(z>tm-42)return false;
    const w=det(px,9,26);
    if(!w){oH+=0.235;oE+=0.34;gLab='Inflamed mucosa'}
    else{
      mucColon(t,z,px,x,y,tm);
      if(gLab==='Lamina propria'){
        gLab='Inflamed lamina propria';
        cellsN(x,y,px,9,0.8,2.9,2.6,0.15,8736)
      }
      oH=mix(0.235,oH,w);oE=mix(0.34,oE,w);oR*=w
    }
    return true
  }
  return ibdCrypts(t,z*520/tm,px,k,uc,edge)
}

// Distinct segments expand inward. Leave the serosal outline and the
// muscular coats in place. The extra depth belongs to submucosa.
function ibdSwelling(nm,x,y){
  if(nm==='Descending colon')return 1150*sstep(11400,3400,abs(y-752000));
  if(nm==='Ascending colon'){
    // The medial wall returns to its native depth before the upper
    // ileocecal lip. The opposite wall stays thick around the granuloma.
    const lip=sstep(-124000,-119000,x)*sstep(791000,796000,y);
    return 758*sstep(11800,4200,abs(y-790000))*(1-lip)
  }
  return 0
}
// Lymphoid aggregates are scattered across the muscle and out to its
// outer border. Some have pale germinal centers. Beyond each aggregate
// its lymphocytes grow fewer and fewer among the cells of the wall.
// In the descending colon: middle, nominal radius, germinal center.
const ibdLeft=[[117456,750836,291,true],[116675,751139,236,false],[115885,751586,318,true],[115525,750717,180,false],
  [116366,753628,232,false],[116980,754482,273,true],[117851,755296,177,false],[115580,749218,185,false]];
let ibX=0,ibY=0,ibR=0,ibGC=false,ibO=null;   // the aggregate at hand
function ibdIn(x,y){return ibR*lyO(x,y)-hyp((x-ibX)*0.86,y-ibY)}   // um inside its outline
function ibdCuff(x,y){return sstep(0,93,ibR)*sstep(-84,14,ibdIn(x,y))}   // the share of its lymphocytes that stand at a place
function ibdClose(x,y){return abs(x-ibX)<1.54*ibR+95&&abs(y-ibY)<1.54*ibR+95}
function ibdPick(a){ibX=a[0];ibY=a[1];ibR=a[2];ibGC=a[3]}
// How active the disease is where the outline of the ascending colon has
// the length s. Each aggregate takes one size from this at its middle.
function ibdAscending(s){
  const p=ibO.sh.poly,n=p.length;
  let X=p[n-2]*1000,Y=p[n-1]*1000,a=sAlong(ibO,X,Y);
  for(let i=0;i<n;i+=2){
    const x=p[i]*1000,y=p[i+1]*1000,b=sAlong(ibO,x,y);
    if((a-s)*(b-s)<=0&&abs(b-a)<5000){
      const t=(s-a)/(b-a||1);
      return ibdSwelling('Ascending colon',mix(X,x,t),mix(Y,y,t))/758}
    X=x;Y=y;a=b}
  return 0
}
function ibdIleal(s){return mx(sstep(7700,3700,abs(s-11200)),sstep(5800,3100,abs(s-53900)))}
// Elsewhere an interrupted band follows the wall, in its coordinates.
// Limit each center to a corridor through the muscle, clear of the
// serosal surface.
function ibdBand(nm,s,o){
  const ile=nm==='Ileum',step=ile?1080:1530,i=floor(s/step),h=h2(i,0,8743);
  if(h<=0.32)return false;
  ibX=(i+0.33+0.34*h)*step;ibY=ile?1250+196*h:990+950*h;ibGC=h<0.61;ibO=o;
  const k=ile?ibdIleal(ibX):nm==='Ascending colon'?unitOnce(i,1,8743,ibX,0,ibdAscending):1;
  ibR=(ile?108+41*h:125+89*h)*sstep(0.1,0.75,k);
  return k>0.1
}
// Before the wall is drawn: the nuclei of its own layers end where half
// of the lymphocytes stand. There each asks whether it is whole.
function ibdRim(x,y){
  if(ibdClose(x,y)){const k=ibdCuff(x,y);if(k>0&&k<0.85)cellEdge=true}}
function ibdAhead(x,y,nm,s,z,o){
  if(nm==='Descending colon'&&x<124000)for(const a of ibdLeft){ibdPick(a);ibdRim(x,y)}
  else if(ibdBand(nm,s,o))ibdRim(s,z)
}
function ibdAggregate(x,y,px){
  if(!ibdClose(x,y))return;
  const f=ibdIn(x,y),share=ibdCuff(x,y);
  if(f< -88)return;
  const h=oH,e=oE,label=gLab,few=share<0.5,w=det(px,1.5,5);
  // The lymphocytes leave the vessels and ganglia at the rim alone.
  if(few&&px<8&&label!=='Muscularis propria'&&label!=='Submucosa'&&label!=='Serosa'&&!label.startsWith(IBD_CD))return;
  if(cellTry&&!few)cellSeen=false;
  oH=0;oE=0;LY.sq=0.86;lwOwn=ibdCuff;
  lymphWall(x,y,px,f,ibGC?ibR*0.42:1e9,ibR,(x-ibX)*0.86,y-ibY,180);
  LY.sq=1;lwOwn=null;
  oH=w===1?few?mx(h,oH):oH:oH+h*mix(1-share,few?1:0,w);
  oE=mix(e,oE,share);oR*=1-share;
  gLab=f>0?IBD_CD+(ibGC&&f>0.42*ibR?'Germinal center':'Mural lymphoid aggregate'):label
}
// The share of the submucosa's own fibroblasts that a scar has replaced.
function ibdScar(nm,lift){return nm==='Ileum'?0:lift/(nm==='Descending colon'?1150:758)}
// Draw the existing layer first, then work around its vessels and
// ganglia. Deep aggregates also occur away from the fissuring ulcer.
function ibdDeep(x,y,px,nm,s,g,tot,lift,o){
  const ile=nm==='Ileum',left=nm==='Descending colon',
    active=ile?ibdIleal(s):ibdScar(nm,lift);
  if(!active||tot-g<14)return;
  const z=g-lift,margin=sstep(14,138,tot-g);
  if((gLab==='Submucosa'||gLab==='Muscularis propria'||gLab==='Serosa')&&(!ile||z>850)){
    const stroma=gLab==='Submucosa',a=active*margin,k=vnoise(x/182,y/241,8738),
      density=a*(0.063+0.4*sstep(0.3,0.92,k));
    if(stroma&&!ile){
      // The fibers blend with those of the submucosa. Of the fibroblasts
      // either the old or the new one is there.
      const w=a*(0.6+0.4*k),e=oE;
      oE=0;fibroL(s,g,px,0.53+0.16*vnoise(x/67,y/116,8739),active);
      oH-=FIBH*(1-det(px,2,5));oE=mix(e,oE,w);
      if(w>0.47)gLab=IBD_CD+'Submucosal fibrosis'
    }
    if(px<CELL_PX)cellEdge=true;
    if(cellsN(x,y,px,10.3,density,3.04,2.6,0.11,8740)>0.54)gLab=IBD_CD+'Lymphocyte'
  }
  if(left&&x<124000){
    for(const a of ibdLeft){ibdPick(a);ibdAggregate(x,y,px)}
    if(abs(x-117730)<190&&abs(y-754350)<190&&ibdGranuloma(x,y,px,117730,754350,17))ibdLabel(IBD_CD)
  }else{
    // The right colon, the far wall of the descending colon and the
    // terminal ileum.
    if(ibdBand(nm,s,o))ibdAggregate(s,z,px);
    if(nm==='Ascending colon'&&abs(x+134870)<190&&abs(y-794200)<190&&ibdGranuloma(x,y,px,-134870,794200,28))ibdLabel(IBD_CD)
  }
}
