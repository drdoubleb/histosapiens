// Low-grade dysplasia in tubular adenomas. A crowded row of narrow,
// hyperchromatic nuclei at staggered heights retains basal polarity.
// Some goblet cells remain, including at the surface.
function adenomaCells(t,d,px,seed){
  const fine=det(px,1.15,4.6),cw=4.93;
  let E=0.322,H=0.388;
  if(fine){
    const k=floor(t/cw),u=t-(k+0.5)*cw,z=h2(k,seed,2062),h=h2(k,seed,2063),m=h2(k,seed,2064),
      gob=m<0.097,shift=gob?20:10.3+9.1*z,
      v=d-shift,dx=u+0.41*(h-0.5)+0.12*v*(m-0.5),
      n=nucl(v,dx,gob?3.55:5.1+1.11*h,1.78+0.44*m,1,0,px,2.29+0.34*h,0.15+0.22*z),
      muc=gob?aa((1-hyp(u/2.36,(d-9.2)/7.2))*2.36,px):0;
    E=mix(E,0.404+0.104*(h-0.5)-0.126*mn(1,n)-0.32*muc+0.18*line(d,0.89,px),fine);
    H=mix(H,0.081+n*(1-0.11*sstep(0.33,1.2,px))-0.048*muc,fine)-0.105*fine*(1-fine)
  }
  oE+=E;oH+=H;oY+=0.038*(1-fine)
}

// Position each stromal nucleus in the same coordinates as the glands.
// A whole nucleus is admitted only if its own centre clears the lining.
function adenomaLamina(x,y,px,q,d,tm,edge,field){
  gLab='Tubular adenoma · lamina propria';
  const w=det(px,1,5);
  let h=0;
  if(w){
    voro(q,d,9.3,0.74,2066);
    if(vF<3+px&&h2(vI,vJ,2077)<0.67){
      const dx=vDx,dy=vDy,a=q-dx,b=d-dy;
      let space;
      if(tm){
        space=adenomaTube(a,b,tm)-26;
        if(edge)space=mn(space,abs(edge)-abs(a))
      }
      else{
        unitBorder(a,b,116,0.56,2075,38,1);
        space=field?fapLaminaSpace(a,b,field):mx(5.6-vBS,vF-62)
      }
      if(space>2.66)h=nucl(dx,dy,2.51,2.24,1,0,px,2.16,0.21)
    }
  }
  oE+=0.341+(w?0.154*w*speck(x*0.18,y*0.27):0);
  oH+=0.024+mix(0.086,h,w)
}

let adenomaOffset=0,adenomaEnd=0,adenomaIndex=0;
function adenomaTube(q,depth,thickness){
  const pitch=89,pair=floor(q/(pitch*2)),s=q-(2*pair+1)*pitch,
    branch=h2(pair,5,2068),a=branch<0.32?sstep(0.15,0.54,depth/thickness):1,
    k=pair*2+(s>0&&a>0?1:0),z=h2(k,1,2069),
    dx=s-(s>0?1:-1)*(pitch/2+8*(z-0.5))*a,
    end=thickness-61-mn(113,0.23*thickness)*h2(k,2,2070),
    r=9.4+6.7*z+1.99*sin(depth/63+4*z),crypt=hyp(dx,mx(0,depth-end))-r;
  adenomaOffset=dx;adenomaEnd=end;adenomaIndex=k;
  return crypt
}

// t and depth are in µm along the exposed surface and perpendicular
// to it. Pairs of tubes occasionally share an opening and then fork.
// Use the same lining on a remnant beside an invasive carcinoma.
function adenomaGlands(x,y,px,depth,t,thickness=550,warp=1,edge=0){
  const detail=detL(px,8,58);
  gLab='Tubular adenoma · low-grade dysplasia';
  if(detail){
    let q=t+23*sin(depth/96+t/246)+11*sin(depth/65-t/184)+
        18*(vnoise(t/186,depth/91,2067)-0.5)+1.52*secDetail*speck(t/34,depth/32);
    if(warp<1)q=mix(t,q,warp);
    const crypt=adenomaTube(q,depth,thickness),d=sMin(crypt,depth,11);
    if(d<0){
      gLab='Tubular adenoma · gland lumen';oH+=0.026;oE+=0.029
    }else if(d<26){
      const surface=depth<crypt;
      gLab=surface?'Tubular adenoma · dysplastic surface':'Tubular adenoma · dysplastic gland';
      // Align a cell boundary with the change in surface epithelium.
      let arc=surface?q:cryptQ(depth,adenomaOffset,adenomaIndex,adenomaEnd,-6);
      if(surface&&edge)arc+=(4.93*Math.round(edge/4.93)-edge)*sstep(35,0,abs(q-edge));
      adenomaCells(arc,d,px,surface?509:adenomaIndex)
    }else adenomaLamina(x,y,px,q,depth,thickness,edge)
  }
  if(detail<1){
    oH=mix(0.224,oH,detail);oE=mix(0.218,oE,detail);oY=mix(0.031,oY,detail)
  }
}

// Descending colon. One broad sessile elevation and one polyp on a
// stalk. Both stop at the muscularis mucosae, 478 µm below the original
// folded surface. Start and end between normal crypts, spaced 78 µm.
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
  return 635+192*sin(5*a+1.6)+114*cos(7*a+1.1)+77*sin(13*a)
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
    adenomaGlands(x,y,px,g+h,u,478+h);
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
    let tHead=2220*theta+0.206*wall*sin(3*theta+0.22),length=tm,warp=1,edge=0;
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
  const v=y+54*sin(x/165),u=0.72*x+94*sin(v/197);
  unitBorder(u,v,116,0.56,2075,38,1);
  const cx=(u-vDx-94*sin((v-vDy)/197))/0.72,cy=v-vDy-54*sin(cx/165),
    margin=adenomaHead(cy-744840,cx-124280);
  if(margin<adenomaTaper(atan2(cy-744840,cx-124280))+74||
    (cx<124000&&hyp(mx(0,cx-122470)/1530,(cy-744920)/622)<1))return false;
  return adenomaOblique(x,y,px,u,v)
}
function adenomaOblique(x,y,px,u,v,field){
  const i=vI,j=vJ,r=cellInr(i,j,116,0.56,2075),w=detL(px,7,86),
    basal=mn(vBS-5.6,62-vF),d=24+2.7*h2(i,j,2076)-basal;
  if(basal<0)adenomaLamina(x,y,px,u,v,0,0,field);
  else if(d<0){gLab='Tubular adenoma · gland lumen';oE+=0.04;oH+=0.03}
  else{
    const arc=4.93*Math.round(TAU*(r-13)/4.93)*(0.5+atan2(vDy,vDx)/TAU);
    gLab='Tubular adenoma · oblique gland';adenomaCells(arc,d,px,i+73*j)
  }
  oH=mix(0.246,oH,w);oE=mix(0.267,oE,w);oY=mix(0.031,oY,w);
  return true
}
