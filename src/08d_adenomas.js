// Low-grade adenomas retain basal polarity. At the transition to high-grade
// dysplasia near a carcinoma, vary the depth, tilt and width of nuclei
// and deplete the remaining goblet cells. Check the neighbour too so a nucleus can
// cross the pitch boundary without being cut off.
const adenomaPitch=3.93,adenomaTone=0.47;   // (adenomaTone: β-catenin of the epithelium from afar)
// lo, hi: um from the axis of the cell to where its row ends on either side. room: how deep the cell reaches, less where two linings meet back to back.
// A nucleus moves in from an end of the row, and is shorter and higher in a shallow cell. size: the last cell of a row takes what is left there, down
// to nothing.
function adenomaNucleus(k,u,d,seed,px,grade,lo,hi,room,size){
  const z=h2(k,seed,2062),h=h2(k,seed,2063),m=h2(k,seed,2064),gob=m<0.094*(1-0.86*grade),b=size*(gob?1.85:1.66+0.52*m+grade*(0.15+0.52*h)),
    tilt=(0.32+0.69*grade)*(m-0.53);
  let depth=gob?21:9.15+10.5*z+1.6*(h2(floor(k/6),seed,2065)-0.5)+grade*(3.2*z-3.6),
    a=size*(gob?3.55:mn(5.65+1.93*h+grade*(1.5*m-0.9),mn(25.5-depth,depth-0.3))),off=0.97*(h-0.5);
  if(depth+a>room-0.5){
    a=mn(a,mx(2.7,(room-0.5-depth+a)/2));depth=room-0.5-a;
    if(gob||depth-a<2.2){nM=0;return 0}
  }
  if(lo<9||hi<9){const w=hyp(tilt*a,b);off=mn(mx(off,w-hi),lo-w)}
  const v=d-depth;
  return nucl(v,u+off+tilt*v,a,b,1,0,px,2.6+0.82*h-0.22*grade,0.11+0.2*z+0.19*grade*h)
}
// t: um along the row of cells, d below its free border. The row holds the cells from up to (not including) to; if loop, it closes on itself. A row that
// runs both ways from 0, round the blind end of a tube, ends at last. Seen from another place along the row that end lies a little differently (by slip for
// each um): each cell takes it as seen from its own middle, so all its points agree.
function adenomaCells(t,d,px,seed,grade=0,from=-1e9,to=1e9,room=1e9,cw=adenomaPitch,loop=false,last=1e9,slip=0){
  const fine=det(px,1.15,4.6);
  const cat=stainMode==='beta-catenin';
  let n=0,muc=0,h=0,b=0;
  bcN=bcQ=bcP=0;
  if(fine){
    const fork=adenomaFork<1e9,e=fork?adenomaWall:d;
    let own=room;
    const k=floor(t/cw),u=t-(k+0.5)*cw,side=u>0?1:-1;
    for(let i=0;i<(last-abs(t)<20?3:2);i++){
      const w=i>1?-side:i*side;
      let q=k+w;
      if(loop)q=q<from?to-1:q>=to?from:q;
      const at=abs(q+0.5)*cw,left=last<1e9?last+slip*(abs(t)-at)-at:1e9,size=c01((left+cw/2-0.5)/1.2);
      if(q<from||q>=to||size<0.3)continue;
      let lo=loop?1e9:(q-from+0.5)*cw,hi=loop?1e9:(to-q-0.5)*cw;
      if(left<9){if(q<0)lo=left;else hi=left}
      const deep=fork?adenomaRoom(adenomaFork-at):room;
      if(!i)own=deep;
      if(!fork||deep>12.5){
        n=mx(n,adenomaNucleus(q,u-w*cw,e,seed,px,grade,lo,hi,deep,size));
        if(cat)bcSeen(bcRare(q,seed,grade))
      }
    }
    b=u<0?u+cw/2:u-cw/2;
    h=h2(k,seed,2063);
    if(own>27&&k>=from&&k<to&&last-abs(t)>5&&h2(k,seed,2064)<0.094*(1-0.86*grade))muc=aa((1-hyp(u/1.97,(e-9.1)/7.7))*1.97,px)
  }
  adenomaStain(n,muc,h,d,px,grade,fine);
  if(cat)bcCell(b,0.94,0.57+0.04*grade,mx(muc,0.5*aa(0.9-d,px)),px,adenomaTone+0.05*grade,fine)
}
function adenomaStain(n,muc,h,d,px,grade,fine){
  let E=0.31,H=stainMode==='beta-catenin'?1.18+0.36*grade:0.614+0.154*grade;
  if(fine){
    E=mix(E,0.42+0.126*(h-0.5)-0.14*mn(1,n)-0.32*muc+0.18*line(d,0.89,px),fine);
    H=mix(H,0.11+n*(1-0.11*sstep(0.33,1.2,px))-0.066*muc,fine)-0.15*fine*(1-fine)
  }
  oE+=E;oH+=stainMode==='beta-catenin'?bcPale*H:H;oY+=0.059*(1-fine)
}
// The lip of an opening: a ring of cells with straight axes about a point R um inside both the wall and the surface, 18 degrees to a cell, their nuclei in
// two rows that fit between each other. (r,a): the point about that middle, counted from the wall. turn: how far the ring goes round; it changes a little
// along a curved surface, so the last cell takes what is left, down to nothing.
function adenomaLip(r,a,turn,R,seed,px,grade){
  const fine=det(px,1.15,4.6),w=PI/10,cat=stainMode==='beta-catenin';
  let n=0,h=0,b=0;
  bcN=bcQ=bcP=0;
  if(fine){
    const k=floor(a/w),left=turn/w-k,u=a-(k+0.5*mn(1,left))*w,j=Math.round(a/w),v=a-j*w,z=h2(k,seed,2062),f=c01(left*1.6-0.4),g=j>0&&R>23?c01((turn/w-j)*6-2):0;
    h=h2(k,seed,2063);
    if(f>0.45){n=nucl(R-r*cos(u)-9.4-1.5*z,r*sin(u),(5+0.9*h)*(0.4+0.6*f),(1.62+0.3*z)*f,1,0,px,2.6+0.82*h,0.11+0.2*z);if(cat)bcSeen(bcRare(k,seed,grade))}
    if(g>0.4){
      n=mx(n,nucl(R-r*cos(v)-17.2-h2(j,seed,2065),r*sin(v),4.1*g,1.42*g,1,0,px,2.6+0.82*h2(j,seed,2066),0.2));
      if(cat)bcSeen(bcRare(j+331,seed,grade))
    }
    b=v*r
  }
  adenomaStain(n,0,h,R-r,px,grade,fine);
  if(cat)bcCell(b,0.94,0.57+0.04*grade,0.5*aa(0.9-R+r,px),px,adenomaTone+0.05*grade,fine)
}

// Position each stromal nucleus in the same coordinates as the glands.
// A whole nucleus is admitted only if its own centre clears the lining.
// lean: how fast the depth grows along q, curl: how that changes (see adenomaLining).
function adenomaLamina(x,y,px,q,d,tm,edge,field,earlyV,lean=0,curl=0){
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
          space=mn(tm-b,sMin(adenomaTube(a,b,tm),b/hyp(1,lean+curl*(a-q)),24)-26);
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

// The tube nearest to a point, as adenomaTube finds it. adenomaGain: how fast its blind end sinks as the mucosa thickens.
let adenomaOffset=0,adenomaEnd=0,adenomaIndex=0,adenomaLength=0,adenomaGain=1;
// Tube k at this depth: the middle of its lumen (adenomaMid) and its radius. Until a pair has forked the two are one. The mouths are straight.
let adenomaMid=0,adenomaRadius=0;
function adenomaAxis(k,depth,thickness){
  if(depth<30)depth=30;
  const pair=floor(k/2),fork=0.48*h2(pair,6,2068),a=h2(pair,5,2068)<0.37?sstep(fork,fork+0.32,depth/thickness):1,z=h2(k,1,2069);
  adenomaMid=(2*pair+1)*89+(k&1?1:-1)*(44.5+5*(z-0.5))*a;
  adenomaRadius=mix(19,mn(15.8,10.1+5.1*z+1.85*sin(depth/43+6*z)),a)
}
// How deep the cells reach at this depth on the side of a forked tube that faces its twin. Set while such a wall is drawn: adenomaFork, the depth at which
// its row would begin, so that each cell takes the room at its own place, and adenomaWall, um from the wall as it would be if the partition had no
// rounded tip, which would draw the nuclei out towards it.
let adenomaFork=1e9,adenomaForkT=0,adenomaWall=0;
function adenomaRoom(depth){
  adenomaAxis(adenomaIndex,depth,adenomaForkT);
  return abs(adenomaMid-(2*floor(adenomaIndex/2)+1)*89)-adenomaRadius-0.8
}
function adenomaTube(q,depth,thickness){
  const pair=floor(q/178),k=pair*2+(q>(2*pair+1)*89?1:0),branch=h2(pair,5,2068)<0.37;
  adenomaAxis(k,depth,thickness);
  const dx=q-adenomaMid,r=adenomaRadius;
  const share=h2(k,2,2070);
  let end=thickness-55-mn(120,0.17*thickness)*share;
  adenomaGain=0.17*thickness<120?1-0.17*share:1;
  // Some tubules leave the section and re-enter at an angle. Give
  // each closed profile a fixed length as the local mucosa thickens,
  // so the number of nuclei round it cannot jump halfway across.
  adenomaLength=0;
  if(!branch&&h2(k,3,2070)<0.65){
    const length=6+72*h2(k,4,2070);
    // Leave a short open segment even in a thin remnant on a cancer.
    const open=mn(thickness-47,length+145);
    if(end<open){end=open;adenomaGain=thickness-47<length+145?1:0}
    if(depth<end-length-45)end-=length+90;
    else adenomaLength=length
  }
  adenomaOffset=dx;adenomaEnd=end;adenomaIndex=k;
  const c=hyp(dx,mx(depth-end,adenomaLength?mx(0,end-adenomaLength-depth):0))-r;
  if(!branch)return c;
  // Between the two tubes of a pair: round the tip of the partition.
  const mid=(2*pair+1)*89,at=adenomaMid,w=abs(at-mid)-r;
  if(abs(q-mid)>15||(q-mid)*dx>0||w>30)return c;
  adenomaAxis(k^1,depth,thickness);
  const o=adenomaRadius,b=abs(q-adenomaMid)-o,wide=24*c01((26-0.5*(w+abs(adenomaMid-mid)-o))/12);
  adenomaMid=at;adenomaRadius=r;
  return wide>0?sMin(c,b,wide):c
}
// The tubes sway, but stand square on the surface where they open.
function adenomaQ(t,depth,fine=secDetail){
  if(depth<60)depth=30+depth*depth/120;
  return t+41*sin(depth/115+t/236)+17*sin(depth/63-t/163)+
    28*(vnoise(t/152,depth/96,2067)-0.5)+1.52*fine*speck(t/34,depth/32)
}

// Every stretch of the lining holds whole cells: the lip of each opening, the surface between two of them, and the wall of a tube. The tubes stand on the
// base of the mucosa, so on the side of an elevation they meet the surface at an angle. lean, swell: how fast the depth grows along q there, and the thickness of the mucosa.
const ADR=28;
function adenomaLining(px,q,depth,crypt,thickness,edge,grade,lean,t,warp,swell){
  const cb=1/hyp(1,lean),p=depth*cb;
  if(crypt>=ADR&&p>=ADR)return false;
  let k=adenomaIndex,s=adenomaOffset>0?1:-1,c=crypt,m=lean*s,g=depth-m*c,low=1e9;   // (g: depth of the place on the wall beside the point; low: where the row of the wall ends)
  const at=adenomaMid,r=adenomaRadius,closed=adenomaLength,end=adenomaEnd,offset=adenomaOffset,tube=k;
  let last=1e9,slip=0,bend=0,grow=0;
  if(!closed&&px<4.6&&depth<230&&crypt<26){
    // The blind ends follow the base of the mucosa. Where it thickens along the surface, a row counted from there leans against the wall: straighten it
    // toward the mouth (bend). As the tube sways, the length of its wall changes a little along the row (slip).
    grow=swell*adenomaGain;bend=(grow-lean)*offset;last=25*PI/2+end-bend-m*c;bend*=sstep(230,70,depth)
  }
  if(!closed&&depth<130){
    adenomaAxis(k+s,depth,thickness);
    // L: from this wall to the next one along the surface, or to the edge of the adenoma. The two shoulders share a narrow one. On a slope one of them
    // is wider, and may reach past the middle.
    const cut=edge&&(edge-at)*(edge-adenomaMid)<=0,L=cut?abs(edge-at)-r:abs(adenomaMid-at)-r-adenomaRadius,R=mx(4,mn(ADR,cut?L:L/2));
    low=R/cb-m*R;last=g<low||last>=1e9?1e9:last-low;
    if(last<1e9&&g<low+22){const sway=grow*warp*(adenomaQ(t,depth+1)-adenomaQ(t,depth-1))/2;slip= -sway/(1+sway)}
    let e=((c-R)-m*(g-low))*cb;   // (along the surface from the end of the shoulder)
    if(g<low||c>=R){
      const flat=(L-(cut?R*(1-m*cb):2*R))/cb;
      if(e>flat&&!cut){k+=s;s=-s;m=-m;c=L-c;g=depth-m*c;low=R/cb-m*R;e=((c-R)-m*(g-low))*cb}
      if(e<0){
        const a=R-c,b=low-g,w=hyp(a,b);
        if(w>=R){gLab='Tubular adenoma · gland lumen';oH+=0.026;oE+=0.029;return true}
        if(w<R-26||b<0&&c>=26)return false;
        if(b>=0){
          gLab='Tubular adenoma · dysplastic surface';
          adenomaLip(w,atan2(b,a),PI/2-Math.atan(m),R,2*k+(s>0?1:0),px,grade);return true}
      }else{
        if(p>=26)return false;
        gLab='Tubular adenoma · dysplastic surface';
        adenomaCells(mx(0,s<0&&!cut?flat-e:e),p,px,20000+2*(s>0?k:k-1)+(cut&&s<0?1:0),grade,0,1e9,1e9,adenomaPitch,false,flat);return true
      }
    }
  }
  if(crypt<p){
    // The wall of a tube, counted from its blind end. In a fork the lining reaches only to the middle of the partition.
    if(crypt>=26)return false;
    gLab='Tubular adenoma · dysplastic gland';
    const mid=(2*floor(tube/2)+1)*89,room=closed&&depth<52?(crypt+depth)/2:1e9,
      b=depth-end+bend,arc=25*PI/2-b,w=offset>0?1:-1;
    if(closed){
      const l=closed+25*PI,n=mx(1,Math.round(2*l/adenomaPitch)),a=b>=0?25*atan2(offset,b):b>=-closed?w*arc:w*l-25*atan2(offset,-b-closed);
      adenomaCells(adenomaPitch*n*(0.5+a/(2*l)),crypt,px,tube,grade,0,n,room,adenomaPitch,true)
    }else{
      if((q-mid)*(q-at)<=0&&abs(at-mid)-r<45){adenomaFork=25*PI/2+end-bend;adenomaForkT=thickness;adenomaWall=abs(offset)-r}
      adenomaCells(b>=0?25*atan2(offset,b):w*arc,crypt,px,tube,grade,-1e9,1e9,room,adenomaPitch,false,depth<130?last:1e9,slip);
      adenomaFork=1e9
    }
    return true
  }
  if(p>=26)return false;
  gLab='Tubular adenoma · dysplastic surface';
  adenomaCells(q,p,px,509,grade,-1e9,1e9,(crypt+p)/2);return true
}

// t and depth are in µm along the exposed surface and perpendicular
// to it. Pairs of tubes occasionally share an opening and then fork.
// Use the same lining on a remnant beside an invasive carcinoma.
function adenomaGlands(x,y,px,depth,t,thickness=550,warp=1,edge=0,earlyV,grade=0,lean=0,swell=0,curl=0){
  const detail=detL(px,8,58);
  gLab='Tubular adenoma · low-grade dysplasia';
  if(detail){
    let q=adenomaQ(t,depth);
    if(warp<1)q=mix(t,q,warp);
    const crypt=adenomaTube(q,depth,thickness);
    if(depth<0||crypt<0){
      gLab='Tubular adenoma · gland lumen';oH+=0.026;oE+=0.029
    }else if(!adenomaLining(px,q,depth,crypt,thickness,edge,grade,lean,t,warp,swell))adenomaLamina(x,y,px,q,depth,thickness,edge,null,earlyV,lean,curl)
  }
  if(detail<1){
    const cat=stainMode==='beta-catenin';
    oH=mix(cat?0.35+0.09*grade:0.311+0.075*grade,oH,detail);oE=mix(0.22,oE,detail);oY=mix(0.048,oY,detail);
    if(cat)oMarker=mix(0.216-0.05*grade,oMarker,detail)
  }
}

// Descending colon. One broad sessile elevation and one polyp on a
// stalk. The first stops at the muscularis mucosae, 478 µm below the original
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
// The muscularis mucosae of the polyp on a stalk. It turns up from the wall with the crypts, thins along the stalk, and parts into strands that end beneath the
// first glands of the head. The core between is submucosa. d: how far below its upper border a place lies, th: how thick it is there, turn: how far past the
// border of stalk and head, u: the place along it. Returns the share of the pixel that it fills.
let stalkUp=0,stalkLow=0;
function stalkMuscle(px,d,th,turn,u){
  const f=sstep(-700,300,turn);let free=1;
  for(let j=0;j<3;j++){
    const h=th*(1-0.5*f)*sstep(760-320*j,160-320*j,turn),z=d-f*(37*j+9*sin(u/120+2*j));
    if(h<4)continue;
    if(px<6){if(z>=0&&z<h){stalkUp=z;stalkLow=h-z;return 1}}
    else free=mn(free,1-mx(0,mn(z+px/2,h)-mx(z-px/2,0))/px)}
  return 1-free
}
function stalkAt(x,y){return x}
function colonicAdenomas(x,y,px,g,t){
  if(g>520)return false;
  if(y>754000&&y<761000&&x>129500){
    if(g>478)return false;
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
    else{
      const k=0.16*sstep(100,-750,g),near=g+h<130&&px<16,f=2262/(2136*(1-k+3*k*z*z)),a=near?adenomaRise(u+3):0,b=near?adenomaRise(u-3):0;
      adenomaGlands(x,y,px,g+h,2136*z*(1-k*(1-z*z)),478+h-core,sstep(0,245,2262-abs(u)),u<0?-2136:2136,undefined,0,
        f*(a-b)/6,near?f*(a-fapCore(u+3,adenomaDome)-b+fapCore(u-3,adenomaDome))/6:0,near?f*f*(a-2*h+b)/9:0)
    }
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
  // (the place along the muscularis mucosae: round the turn at its own depth, then up the stalk)
  const up=mix(g> -fillet?733*atan2(union+fillet,g+fillet):733*PI/2-g-fillet,v+974,sstep(420,1160,v)),along=55146+side*(1014-up);
  let muscle=0,deep=tm;   // (deep: where the mucosa of the head ends. Its first glands are short)
  if(h>=stalk&&v<3700){
    const l=sMin(tm,410+0.30*turn,114),base=mx(424,l+14);deep=mix(base,l,sstep(400,1000,turn));
    muscle=stalkMuscle(px,wall-base,gutMM(vilO,55146-side*(s<0?20:23)*78,27),turn,along);
    if(muscle&&px<6){gLab='Muscularis mucosae';smusCoat(along,wall,px,stalkUp,stalkLow);return true}}
  if(h>=stalk&&wall<deep){
    let tHead=2220*theta+wall*(0.29*sin(3*theta+0.22)+0.13*cos(7*theta)),length=tm,warp=1,edge=0,swell=wall<230&&px<5&&tm>350?(705*cos(5*theta+1.6)-938*sin(7*theta+1.1)+1469*cos(13*theta))/2220:0;   // (swell: the slope of tm)
    if(v<3700){
      // Ease the first few glands into the deeper, wavier rows. Keep
      // the original clearance for tangential profiles under the rim.
      warp=sstep(0,1060,turn);
      edge=side*(s<0?37:33)*178;
      tHead=mix(tHead,edge-side*0.97*turn,1-warp);
      length=sMin(tm,410+0.30*turn,114);
      swell=tm<410+0.30*turn?swell*warp:-0.31*side
    }
    adenomaGlands(x,y,px,wall,tHead,length,warp,edge,undefined,0,0,swell);
    if(muscle){oE=mix(oE,0.78,muscle);oH=mix(oH,0.055,muscle)}
    return true
  }
  if(h<stalk&&wall<640){
    // Follow the stalk itself once clear of the root. Projection onto
    // the folded bowel surface is no longer unique this far out.
    const arc=g> -fillet?(fillet+104)*atan2(union+fillet,g+fillet):
        (fillet+104)*PI/2-g-fillet,
      length=mix(arc-780-fillet,v-660,sstep(420,1160,v)),
      end=55146-side*(s<0?20:23)*78,edge=6.6*Math.round(end/6.6),
      q=mix(55146-side*length,end-side*0.89*turn,sstep(-1100,0,turn)),
      // (the last crypts before the head are longer, like its first glands)
      mm=gutMM(vilO,q,42),mt=mix(mix(520,346,sstep(0,490,arc)),424+mm,sstep(820,0,abs(q-end)));
    muscle=stalkMuscle(px,wall-mt+mm,mm*mix(1,27/42,sstep(300,1700,up)),turn,along);
    if(muscle&&px<6){gLab='Muscularis mucosae';smusCoat(along,wall,px,stalkUp,stalkLow);return true}
    if(wall<mt-mm){
      if(px>=32){oE+=0.335;oH+=0.16;if(stainMode==='beta-catenin'){oH-=0.035;oMarker=0.128}}
      else mucColon(q+(edge-end)*sstep(35,0,abs(q-end)),wall,px,x,y,mt,edge);
      if(muscle){oE=mix(oE,0.78,muscle);oH=mix(oH,0.055,muscle)}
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
    // The submucosa of the wall runs on into the core, where it holds more cells.
    if(g>430)gLab='Submucosa';
    fibro(x,y,px,mix(0.4,0.47+0.09*sin(a/93),sstep(520,-380,g)),2073);
    cellsG(x,y,px,12,0.42,2.51,2.13,0.23,2074,x,119450,120250,stalkAt)
  }
  if(muscle){oE=mix(oE,0.78,muscle);oH=mix(oH,0.055,muscle)}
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
    const n=Math.round(TAU*(0.5*r+13)/adenomaPitch);
    gLab='Tubular adenoma · oblique gland';
    adenomaCells(adenomaPitch*mn(n-1e-6,n*(0.5+atan2(vDy,vDx)/TAU)),d,px,i+73*j,0,0,n,1e9,adenomaPitch,true)
  }
  if(stainMode==='beta-catenin'){oH=mix(0.39,oH,w);oMarker=mix(0.232,oMarker,w)}
  else oH=mix(0.386,oH,w);
  oE=mix(0.255,oE,w);oY=mix(0.057,oY,w);
  return true
}
