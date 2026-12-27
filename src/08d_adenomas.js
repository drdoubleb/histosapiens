// Low-grade adenomas retain basal polarity. At the transition to high-grade
// dysplasia near a carcinoma, vary the depth, tilt and width of nuclei
// and deplete the remaining goblet cells. Check the neighbour too so a nucleus can
// cross the pitch boundary without being cut off.
const adenomaPitch=3.93;
function adenomaNucleus(k,u,d,seed,px,grade){
  const z=h2(k,seed,2062),h=h2(k,seed,2063),m=h2(k,seed,2064),gob=m<0.094*(1-0.86*grade),
    depth=gob?21:9.15+10.5*z+1.6*(h2(floor(k/6),seed,2065)-0.5)+grade*(3.2*z-3.6),
    a=gob?3.55:mn(5.65+1.93*h+grade*(1.5*m-0.9),mn(25.5-depth,depth-0.3)),
    v=d-depth,dx=u+0.97*(h-0.5)+(0.32+0.69*grade)*v*(m-0.53);
  return nucl(v,dx,a,gob?1.85:1.66+0.52*m+grade*(0.15+0.52*h),1,0,px,2.6+0.82*h-0.22*grade,0.11+0.2*z+0.19*grade*h)
}
function adenomaCells(t,d,px,seed,grade=0){
  const fine=det(px,1.15,4.6),cw=adenomaPitch;
  let E=0.31,H=0.614+0.154*grade;
  if(fine){
    const k=floor(t/cw),u=t-(k+0.5)*cw,side=u>0?1:-1,
      n=mx(adenomaNucleus(k,u,d,seed,px,grade),adenomaNucleus(k+side,u-side*cw,d,seed,px,grade)),
      muc=h2(k,seed,2064)<0.094*(1-0.86*grade)?aa((1-hyp(u/1.97,(d-9.1)/7.7))*1.97,px):0;
    E=mix(E,0.42+0.126*(h2(k,seed,2063)-0.5)-0.14*mn(1,n)-0.32*muc+0.18*line(d,0.89,px),fine);
    H=mix(H,0.11+n*(1-0.11*sstep(0.33,1.2,px))-0.066*muc,fine)-0.15*fine*(1-fine)
  }
  oE+=E;oH+=H;oY+=0.059*(1-fine)
}

// Position each stromal nucleus in the same coordinates as the glands.
// A whole nucleus is admitted only if its own centre clears the lining.
function adenomaLamina(x,y,px,q,d,tm,edge,field,earlyV){
  // The lamina propria is continuous across the change in epithelium.
  // Keep the normal mix of mucosal cells and let the matrix become
  // slightly more eosinophilic over the next few adenomatous tubules.
  if(crcAsk){crcSays=7;return}
  const w=det(px,1.35,5.5),m=edge?sstep(0,290,abs(q-edge)):1;
  oE+=0.3+0.041*m+0.166*secDetail*speck(x*0.05-y*0.06,y*0.27+x*0.21);
  let h=0;
  if(w){
    if(tm){
      const early=earlyV!==undefined;
      if(early){q=earlyV+49335;d-=earlyRise(earlyV)}
      voro(q,d,10.6,0.59,132);
      if(vF<5+0.5*px&&h2(vI,vJ,133)<0.73){
        const a=q-vDx,b=d-vDy;
        let space;
        if(early)space=earlyRoom(a-49335,b);
        else{
          space=mn(tm-b,sMin(adenomaTube(a,b,tm),b,24)-26);
          // The arc can run either way from the last normal crypt.
          if(edge)space=mn(space,q<edge?edge-a:a-edge)
        }
        if(space>1.4&&field&&px<1.5){
          // The space left where high-grade glands have replaced some of these.
          const i=vI,j=vJ,r=vF,dx=vDx,dy=vDy;
          space=mn(space,field(x,y,i,j,a,b));
          vI=i;vJ=j;vF=r;vDx=dx;vDy=dy
        }
        if(space>1.4)h=mucosalCell(px,w,space,cellInr(vI,vJ,10.6,0.59,132),false)
      }
    }else{
      voro(q,d,9.3,0.74,2066);
      if(vF<3+px&&h2(vI,vJ,2077)<0.67){
        const dx=vDx,dy=vDy,a=q-dx,b=d-dy;
        unitBorder(a,b,116,0.56,2075,38,1);
        const space=field?fapLaminaSpace(a,b,field):mx(5.6-vBS,vF-62);
        if(space>2.66)h=nucl(dx,dy,2.51,2.24,1,0,px,2.16,0.21)
      }
    }
  }
  oH+=0.02+0.004*m+mix(0.076+0.01*m,h,w);
  gLab='Tubular adenoma · lamina propria'
}

let adenomaOffset=0,adenomaEnd=0,adenomaIndex=0,adenomaLength=0;
function adenomaTube(q,depth,thickness){
  const pitch=89,pair=floor(q/(pitch*2)),s=q-(2*pair+1)*pitch,
    branch=h2(pair,5,2068)<0.37,fork=0.48*h2(pair,6,2068),
    a=branch?sstep(fork,fork+0.32,depth/thickness):1,
    k=pair*2+(s>0?1:0),z=h2(k,1,2069),
    dx=s-(s>0?1:-1)*(pitch/2+5*(z-0.5))*a,
    r=mix(19,mn(15.8,10.1+5.1*z+1.85*sin(depth/43+6*z)),a);
  let end=thickness-55-mn(120,0.17*thickness)*h2(k,2,2070);
  // Some tubules leave the section and re-enter at an angle. Give
  // each closed profile a fixed length as the local mucosa thickens,
  // so the number of nuclei round it cannot jump halfway across.
  adenomaLength=0;
  if(!branch&&h2(k,3,2070)<0.65){
    const length=6+72*h2(k,4,2070);
    // Leave a short open segment even in a thin remnant on a cancer.
    end=mx(end,mn(thickness-47,length+145));
    if(depth<end-length-45)end-=length+90;
    else adenomaLength=length
  }
  adenomaOffset=dx;adenomaEnd=end;adenomaIndex=k;
  return hyp(dx,mx(depth-end,adenomaLength?mx(0,end-adenomaLength-depth):0))-r
}
function adenomaArc(depth){
  const dx=adenomaOffset,b=depth-adenomaEnd,r=25;
  if(!adenomaLength)return cryptQ(depth,dx,adenomaIndex,adenomaEnd,-6);
  const half=adenomaLength+PI*r,s=dx>0?1:-1,
    arc=b>=0?r*atan2(dx,b):b>=-adenomaLength?s*(PI*r/2-b):
      s*half-r*atan2(dx,-b-adenomaLength);
  return adenomaPitch*Math.round(2*half/adenomaPitch)*(0.5+arc/(2*half))
}
function adenomaQ(t,depth,fine=secDetail){
  return t+41*sin(depth/115+t/236)+17*sin(depth/63-t/163)+
    28*(vnoise(t/152,depth/96,2067)-0.5)+1.52*fine*speck(t/34,depth/32)
}

// t and depth are in µm along the exposed surface and perpendicular
// to it. Pairs of tubes occasionally share an opening and then fork.
// Use the same lining on a remnant beside an invasive carcinoma.
function adenomaGlands(x,y,px,depth,t,thickness=550,warp=1,edge=0,earlyV,grade=0){
  const detail=detL(px,8,58);
  gLab='Tubular adenoma · low-grade dysplasia';
  if(detail){
    let q=adenomaQ(t,depth);
    if(warp<1)q=mix(t,q,warp);
    const crypt=adenomaTube(q,depth,thickness),d=sMin(crypt,depth,24);
    if(d<0){
      gLab='Tubular adenoma · gland lumen';oH+=0.026;oE+=0.029
    }else if(d<26){
      const surface=depth<crypt;
      gLab=surface?'Tubular adenoma · dysplastic surface':'Tubular adenoma · dysplastic gland';
      // Fan the cells round the lip of an opening, tapering the turn
      // away at the junction with the adjoining normal epithelium.
      let arc=surface?q:adenomaArc(depth);
      if(abs(crypt-depth)<24)arc+=(adenomaOffset>0?0.46:-0.46)*(surface?20-depth:crypt-20)*
        sstep(24,0,abs(crypt-depth))*(edge?sstep(0,15,abs(q-edge)):1);
      if(surface&&edge)arc+=(adenomaPitch*Math.round(edge/adenomaPitch)-edge)*sstep(35,0,abs(q-edge));
      adenomaCells(arc,d,px,surface?509:adenomaIndex,grade)
    }else adenomaLamina(x,y,px,q,depth,thickness,edge,null,earlyV)
  }
  if(detail<1){
    oH=mix(0.311+0.075*grade,oH,detail);oE=mix(0.22,oE,detail);oY=mix(0.048,oY,detail)
  }
}

// Descending colon. One broad sessile elevation and one polyp on a
// stalk. Both stop at the muscularis mucosae, 478 µm below the original
// folded surface. Start and end between normal crypts, spaced 78 µm.
const adenomaDome={start:-2262,width:4524,rise:1140};
function adenomaRise(u){
  return sstep(2262,390,abs(u))*(1140+96*sin(u/303)+71*cos(u/148))
}
function adenomaHead(u,v){
  const a=atan2(u,v);
  return 2220+109*sin(4*a+1.6)+136*cos(3*a)+49*sin(10*a+1)-hyp(u,v)
}
// Long and short groups alternate around the lobules. A slower drift
// in the axes lets tangential profiles reach up between their bases.
function adenomaTaper(a){
  return mx(350,570+141*sin(5*a+1.6)+134*cos(7*a+1.1)+113*sin(13*a))
}
function colonicAdenomas(x,y,px,g,t){
  if(g>478)return false;
  if(y>754000&&y<761000&&x>129500){
    // Count transverse cell rows from the base of the mucosa. Both
    // depths include the same rise, so it cannot stretch the nuclei.
    const u=mix(t-212238,757450-y,sstep(-100,-950,g));
    if(abs(u)>=2262)return false;
    const h=adenomaRise(u);
    if(g+h<0)return false;
    // The deeper tubules turn across the section, as in larger
    // sessile polyps in the field of familial adenomatous polyposis.
    const core=fapCore(u,adenomaDome),z=u/2262;
    if(g>478-core)fapProfiles(x,y,px,u,g,adenomaDome);
    else adenomaGlands(x,y,px,g+h,2136*z*(1-0.16*(1-z*z)*sstep(100,-750,g)),
      478+h-core,sstep(0,245,2262-abs(u)),u<0?-2136:2136);
    return true
  }
  if(y<741500||y>749000||x<119000||x>127000)return false;
  const u=y-745250,v=x-119880,z=t-55146,
    a=u+0.081*v+81*sin(v/530),b=v-4400,h=adenomaHead(u+410,b),
    s=mix(z,a,sstep(0,720,-g)),stalk=mn(780-abs(s),4360-v);
  const fillet=234;
  if(g>0&&abs(z)>780+fillet)return false;
  const union=sMax(h,stalk,370);
  if(union< -fillet)return false;
  // Turn the glands smoothly over a quarter-circle at the root of the
  // stalk. Count them from a gap in the neighbouring ranks of crypts.
  const wall=g> -fillet?hyp(g+fillet,union+fillet)-fillet:union;
  if(wall<0)return false;
  // The difference of the two local depths measures travel round each
  // shoulder. Meet between complete crypts (pitch 78 µm) and tube pairs
  // (178 µm), so the turn can't slice a gland or stall its cell rows.
  const theta=atan2(u+410,b),tm=adenomaTaper(theta),turn=h-stalk,side=s<0?-1:1;
  if(h>=stalk&&wall<tm){
    let tHead=2220*theta+wall*(0.29*sin(3*theta+0.22)+0.13*cos(7*theta)),length=tm,warp=1,edge=0;
    if(v<3700){
      // Ease the first few glands into the deeper, wavier rows. Keep
      // the original clearance for tangential profiles under the rim.
      warp=sstep(0,1060,turn);
      edge=side*(s<0?37:33)*178;
      tHead=mix(tHead,edge-side*0.97*turn,1-warp);
      length=sMin(tm,410+0.30*turn,114)
    }
    adenomaGlands(x,y,px,wall,tHead,length,warp,edge);
    return true
  }
  if(h<stalk&&wall<478){
    // Follow the stalk itself once clear of the root. Projection onto
    // the folded bowel surface is no longer unique this far out.
    const arc=g> -fillet?(fillet+104)*atan2(union+fillet,g+fillet):
        (fillet+104)*PI/2-g-fillet,
      length=mix(arc-780-fillet,v-660,sstep(420,1160,v)),
      end=55146-side*(s<0?20:23)*78,edge=6.6*Math.round(end/6.6),
      q=mix(55146-side*length,end-side*0.89*turn,sstep(-1100,0,turn)),
      mt=mix(520,346,sstep(0,490,arc));
    if(wall<mt-42){
      if(px>=32){oE+=0.335;oH+=0.16}
      else mucColon(q+(edge-end)*sstep(35,0,abs(q-end)),wall,px,x,y,mt,edge);
      gLab='Tubular adenoma · stalk mucosa';
      return true
    }
  }
  if(h>=tm&&v>2440&&adenomaProfiles(x,y,px))return true;
  gLab='Tubular adenoma · fibrovascular stalk';
  if(v> -260&&v<3760&&gutVenule(v-1750,a-87*sin(v/460),1980,94,px,2072,false)){
    gLab='Tubular adenoma · stalk vessel'
  }else if(v>0&&v<3360&&gutVenule(v-1680,a-257-39*sin(v/239),1650,41,px,2078,false)){
    gLab='Tubular adenoma · stalk vessel'
  }else{
    fibro(x,y,px,0.47+0.09*sin(a/93),2073);
    cellsN(x,y,px,12,0.42,2.51,2.13,0.23,2074)
  }
  return true
}

// Profiles deeper in the head are cut across and obliquely. Check
// the centre before admitting a gland, leaving its entire rim inside.
function adenomaProfiles(x,y,px){
  const v=y+42*sin(x/165),u=0.79*x+68*sin(v/197);
  unitBorder(u,v,116,0.56,2075,38,1);
  const cx=(u-vDx-68*sin((v-vDy)/197))/0.79,cy=v-vDy-42*sin(cx/165),
    margin=adenomaHead(cy-744840,cx-124280);
  if(margin<adenomaTaper(atan2(cy-744840,cx-124280))+103||
    (cx<124000&&hyp(mx(0,cx-122470)/1530,(cy-744920)/622)<1))return false;
  return adenomaOblique(x,y,px,u,v)
}
function adenomaOblique(x,y,px,u,v,field){
  const i=vI,j=vJ,r=cellInr(i,j,116,0.56,2075),w=detL(px,7,86),
    basal=mn(vBS-5.6,62-vF),
    // Let a narrow sector lose some of its height. This keeps the
    // lumen open without forcing all the nuclei into a single point.
    height=mix(25,mx(13,vF+basal-0.48*r),0.56),
    d=24+2.7*h2(i,j,2076)-25*basal/height;
  if(basal<0)adenomaLamina(x,y,px,u,v,0,0,field);
  else if(d<0){gLab='Tubular adenoma · gland lumen';oE+=0.04;oH+=0.03}
  else{
    const arc=adenomaPitch*Math.round(TAU*(0.5*r+13)/adenomaPitch)*(0.5+atan2(vDy,vDx)/TAU);
    gLab='Tubular adenoma · oblique gland';adenomaCells(arc,d,px,i+73*j)
  }
  oH=mix(0.386,oH,w);oE=mix(0.255,oE,w);oY=mix(0.057,oY,w);
  return true
}
