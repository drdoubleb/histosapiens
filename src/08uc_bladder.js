// Invasive carcinoma of the left side of the bladder. The base spans two
// folds, from trough to trough, so the folds beside it keep their places.
// Cords cross the lamina propria and part the bundles of the detrusor. The
// deepest reach the fat outside it.
function ucBladderFront(u){
  return 420+5480*exp(-(((u-350)/3050)**4))*(0.9+0.24*vnoise(u/780,1,9640))
}
// Deep clefts divide the papillary part into lobules.
let ucLobe=0;
function ucCleft(u,t,clefts,seed){
  const spread=(t+3900)/3900,s=u/spread+0.16*t*(vnoise(u/900,t/1300,seed)-0.5);
  let near=1e9,k=0;
  while(k<clefts.length&&s>clefts[k])k++;
  for(const c of clefts)near=mn(near,abs(s-c));
  ucLobe=k+1;
  return near*spread
}
const ucBladderClefts=[-3650,-2050,-640,1120,2580,3900];
// Height of the papillary part above the wall, in µm.
function ucBladderTop(u,t){
  const cleft=ucCleft(u,t,ucBladderClefts,9645);
  return 5900*sqrt(mx(0,1-(u/6100)**2))*(0.82+0.27*vnoise(ucLobe,2,9641))-0.00018*mx(0,1500-cleft)**2
}
// The branches keep clear of the untouched fold at each end.
function ucBesideFold(o,u,v){
  for(let k=0;k<8;k++){
    const a=u+450*cos(k*PI/4),b=v+450*sin(k*PI/4);
    if(o.edge(a,b)<120&&o.depth(a,b)> -1760)return true
  }
  return false
}
function ucBladderGrow(o){
  const fronds=ucBranches(345,-6300,6300,-7000,0,9642,(u,v,a,b)=>{
      const t=-o.depth(u,v),top=ucBladderTop(u,t);
      if(t<150||t>top-150||abs(u)>4250+0.24*t||t>1100&&ucCleft(u,t,ucBladderClefts,9645)<140||ucBesideFold(o,u,v))return null;
      const low=t<470;
      return {u,v,rank:low?0:1000+hyp(u*0.9,t+3400),kin:t>1100?ucLobe:0,r:low?26+38*a:8+17*a*a+(b>0.86?22:0),
        root:{u:u*0.97,v:v+t+70,r:44+40*b},alone:!low&&a<0.15}
    }),
    share=(u,v)=>o.depth(u,v)/ucBladderFront(u+ucDrift(v,9675)),
    nests=ucBranches(330,-5300,5300,-900,7300,9643,(u,v,a,b)=>{
      const g=o.depth(u,v),q=share(u,v);
      if(g<130||q>0.97||abs(u)>4500||b>0.97-0.3*sstep(0.35,1,q))return null;
      return {u,v,rank:g+620*(vnoise(u/700,v/600,9646)-0.5),r:mix(150,46,sstep(0.05,0.95,q))*(0.5+0.8*a),
        alone:b<0.45*sstep(0.2,0.8,q),neck:mix(74,20,sstep(0.05,0.8,q)),root:g<420&&a>0.3?{u,v:v-g+40,r:70}:null}
    }),
    cords=ucBranches(128,-5000,5000,-900,7600,9647,(u,v,a,b)=>{
      const g=o.depth(u,v),q=share(u,v);
      if(g<200||q>1.06||b>0.16+0.42*sstep(0.35,0.95,q)*vnoise(u/520,v/480,9648))return null;
      return {u,v,rank:g+500*(vnoise(u/330,v/290,9649)-0.5),r:7+26*a*a,neck:6+9*b,alone:a>0.62}
    });
  // A link that would cross the untouched fold is left out.
  o.fronds=sccNestGrid(fronds.map(p=>p[3]&&ucBesideFold(o,p[3],p[4])?p.slice(6):p),-6400,6400,400,14,-7000,250);
  o.nests=sccNestGrid(nests.concat(cords),-5600,5600,8000,9,-1300,300)
}
function ucBladder(x,y,px,d,o){
  const wall=o.wall,g=1000*sdf(wall.sh,x/1000,y/1000);
  if(g>7900)return false;
  ucFrame(o,x,y);
  const u=ucU,v=ucV,q=o.edge(u,v);
  if(q<0&&g>=0)return false;
  gOrg='Urinary bladder';
  // The nearest normal cells keep their places at each end of the tumor.
  if(g>=0&&g<64&&q<420){
    const t=sarc(wall.sh,x/1000,y/1000)*1000;
    if(ucNormalCell(t,g,s=>mn(s-68470,78670-s)-330)){flatUro(x,y,px,g,wall,1500);return}
  }
  const e=ucPaint(o,u,v,px,g,q);
  // Tumor beyond the muscle takes the name of the fat it has reached.
  if(!(e<=0)){if(g>5200)gOrg='Extraperitoneal fat';return q<0&&e!==e?false:undefined}
  // Lay the reaction over the wall in its native place.
  const all=ucTakes(o,u,v,px,e,g,q)===1;
  if(g<5200){
    if(all&&g<4800)gLab='';
    else if(g<600)flatUro(x,y,px,mx(g,66),wall,1500);
    else if(g<4800)detrusor(x,y,px,'Detrusor muscle',wall.weave,g-600,4800-g,0,o.spare);
    else wall.fn(x,y,px,g/1000,wall);
    gOrg='Urinary bladder'
  }else{
    // Leave the fat to its own organ unless the tumor is near.
    if(-e>ucReach+300&&g>5290||ucBladderFree(wall,x/1000,y/1000)>0)return false;
    gOrg='Extraperitoneal fat';
    if(!ucFatBeside(o,x,y,px,g-5200)){gOrg='Urinary bladder';fibroL(1000*sarc(wall.sh,x/1000,y/1000),g,px,0.45)}
  }
  ucReact(o,u,v,px,e,g,g-5200);
  if(ucShare>0&&g<600&&g>64&&px<64&&q<2300)ucSpared(o,x,y,u,v,px,e,g)
}
// Near each end of the tumor strands of muscularis mucosae survive in the
// scar. They thin out beside the nests, which grow between them. Where the
// scar is thin the wall has drawn part of them already.
function ucSpared(o,x,y,u,v,px,e,g){
  const wall=o.wall,t=1000*sarc(wall.sh,x/1000,y/1000);
  uroFind(wall,t,g,0);
  if(umE<=-px||o.ends(umAt)>1750)return;
  const c=uroCover(px,7*sstep(46,9,-e)),m=c*ucShare/(1-c*(1-ucShare)),E=oE,H=oH;
  uroMuscle(px);
  if(px<4){
    let n=mx(0,oH-0.15);
    if(n>0&&-e<34){
      // A nucleus stays whole or goes with its cell.
      const h=20,X=sdf(wall.sh,(x+h)/1000,y/1000)-sdf(wall.sh,(x-h)/1000,y/1000),Y=sdf(wall.sh,x/1000,(y+h)/1000)-sdf(wall.sh,x/1000,(y-h)/1000),l=hyp(X,Y),
        a=x+(umDu*Y-umDy*X)/l,b=y-(umDu*X+umDy*Y)/l,p=(a-o.ox)*o.ux+(b-o.oy)*o.uy,r=((a-o.ox)*o.uy-(b-o.oy)*o.ux)*o.side;
      if(ucMass(o,p,r,g-umDy)>-11)n=0
    }
    oH=mix(mn(H,0.15),mn(oH,0.15),m)+mx(mx(0,H-0.15),n)
  }else oH=mix(H,oH,m);
  oE=mix(E,(1+0.17*ucShare)*oE,m);oR*=1-m;   // (a deeper pink than the collagen of the scar)
  if(c>0.5)gLab='Muscularis mucosae'
}
// How far the slit of peritoneal cavity outside this part of the bladder is
// open. Scar unites the wall and the fat where the tumor crosses it.
function ucBladderFree(wall,X,Y){return sstep(2050,2420,abs(1000*sarc(wall.sh,X,Y)-73800))}
// A vessel between the bundles of the detrusor (middle and radius, um) stands
// clear of the tumor and its scar, or not at all.
function ucVesselClear(o,x,y,r){
  const a=x-o.ox,b=y-o.oy,u=a*o.ux+b*o.uy,v=(a*o.uy-b*o.ux)*o.side,g=1000*sdf(o.wall.sh,x/1000,y/1000),c=ucC,slit=ucSlit,
    e=ucMass(o,u,v,g);
  ucC=c;ucSlit=slit;
  return -e>r+12+o.reach(u,v,g,o.edge(u,v))
}
function addBladderUC(wall){
  const free=wall.seroAt;
  wall.seroAt=(X,Y)=>{const m=free(X,Y);return m>0&&pathOn('uc-bladder')&&X>0?m*ucBladderFree(wall,X,Y):m};
  const o=NEW({name:'Urinary bladder',path:'uc-bladder',ext:0,wall,fn:ucBladder,sex:1,
    ox:9180,oy:870990,ux:0.901,uy:0.4339,side:1,uc:0,bed:()=>62,fronds:null,nests:null,grow:ucBladderGrow,
    depth:(u,v)=>1000*sdf(wall.sh,ucX(o,u,v),ucY(o,u,v)),
    ends:t=>mn(t-68470,78670-t),
    edge:(u,v)=>o.ends(1000*sarc(wall.sh,ucX(o,u,v),ucY(o,u,v))),
    outside:(x,y)=>1000*sdf(wall.sh,x/1000,y/1000)-5200,
    base:()=>64,also:null,
    reach:(u,v,g,q)=>(g<600?170+ucBase(g):g<4800?55+165*vnoise(u/310,v/270,9650)*sstep(1.05,0.45,g/ucBladderFront(u)):g<5200?110:95)*sstep(60,700,q),
    lining:(u,v,g)=>mix(64,ucThick(u,v,sstep(0.45,0.9,-g/mx(600,ucBladderTop(u,-g)))),ucFull(o.edge(u,v),g)),
    sh:mkShape([1.2,869,3.1,875.6,8.2,879.4,14.2,879.4,17.6,875.4,17.9,868.6,13.4,862.4,7.4,861.2,2.2,863.4],0.6,0.2)});
  o.spare=(x,y,r)=>ucVesselClear(o,x,y,r);
  ORG.splice(ORG.indexOf(wall),0,o)
}
// Carcinoma in situ of the trigone, where the mucosa has no folds. k runs
// along the wall in µm from the middle of the lesion. The atypical cells
// replace the urothelium between two sharp borders and enter some of the
// nests beneath it. Both lie within an intact basement membrane.
const ucCisAt=25600,ucCisEnd=3004,
  ucCisNests=[[-1990,58,30,-1930,215,72],[-1930,215,72,-1845,318,58],[-1540,240,88,-1430,305,70],[-1130,176,57,-1130,176,57],[2250,60,26,2290,205,81]],
  ucOldNests=[[-3780,214,94,-3690,232,83],[-3420,60,24,-3440,190,62],[-3290,300,69,-3235,268,60],[3420,205,77,3490,245,66]];
function ucCisThick(k){
  return mix(72+42*vnoise(k/240,5,9671)+20*(vnoise(k/57,6,9672)-0.5),64,sstep(ucCisEnd-170,ucCisEnd,abs(k)))*
    (1-sstep(655,770,k)*sstep(1775,1660,k))
}
// Depth beneath the surface. Where the lining breaks off, cells come away
// whole and leave lumps around the centers of those that remain.
function ucCisTop(k,g){
  const d=ucCisThick(k)-64+g;
  if(k<600||k>1830)return d;
  const p=floor(k/ucSize),q=floor(g/ucSize);
  let best=-20;
  for(let j=q-1;j<=q+1;j++)for(let i=p-1;i<=p+1;i++){
    const h=hi(i,j,9612),a=(i+0.5+((h&65535)/65536-0.5)*ucJit)*ucSize,b=(j+0.5+((h>>>16)/65536-0.5)*ucJit)*ucSize;
    if(b<60.5&&64-b<ucCisThick(a)*1.1-13+16*h2(i,j,9754))best=mx(best,7.7-hyp(k-a,g-b))
  }
  return mix(d,best,sstep(600,650,k)*sstep(1830,1780,k))
}
// On the bare stretch single cells cling to the basement membrane or stand in
// short rows, each a dome of its own height. y is the height above it.
function ucClingAt(i){
  const at=(i+0.5+0.36*(h2(i,1,9755)-0.5))*13.6;
  return at<775||at>1655||vnoise(i/3.1,3,9756)<0.6&&h2(i,4,9755)>0.07?NaN:at
}
function ucClingLean(i){return 0.5*(h2(i,1,9755)-0.5)}
function ucCling(k,y,px){
  if(px>20||y>23+px)return false;
  const p=floor(k/13.6);
  let e=-1e3,n=0,x=1e3,next=1e3,w=0,mid=0,half=0;
  for(let i=p-1;i<=p+1;i++){
    const at=ucClingAt(i);
    if(at!==at)continue;
    const H=12.5+9.5*h2(i,2,9755),m=(0.3+0.12*h2(i,1,9755))*H,W=6.1+2.5*h2(i,3,9755),X=k-at-ucClingLean(i)*y,
      d=(1-hyp(X/W,(y-m)/(H-m)))*mn(W,H-m);
    e=mx(e,d);
    // Cells that overlap meet halfway between their centers.
    if(d>-px&&abs(X)<abs(x)){next=x;x=X;n=i;w=W;mid=m;half=H-m}else if(d>-px&&abs(X)<abs(next))next=X
  }
  const m=aa(e+0.45*speck(k/5,y/5),px);
  if(m<=0||x===1e3)return false;
  const a=h2(n,5,9755),b=h2(n,6,9755),up=mid+0.8,own=ucClingAt(n)+ucClingLean(n)*up;
  let room=1e3;
  for(const i of [n-1,n+1]){const at=ucClingAt(i);if(at===at)room=mn(room,abs(at+ucClingLean(i)*up-own)/2-0.7)}
  const turn=room<99?0:1.5*(b-0.5),
    h=nucl(x,y-up,mn(mn(w-1.5,room),4+2.1*a),mn(mn(half-1.7,up-1),3.5+1.9*b),cos(turn),sin(turn),px,1.9+0.5*b,0.5);
  gLab=ucSitu;
  oE=(0.42-0.1*mn(1,h)-0.1*line((abs(next)-abs(x))/2,0.35,px))*m;oH=(0.2+0.05*speck(k/3.6,y/3.9))*m+h;
  if(immuneStain){ucMark(k-x,64-up,n,0,nM,1,0,true);oMarker*=m}
  return true
}
function ucCisMass(k,g,top=ucCisTop(k,g)){
  const n=ucBrunn(ucCisNests,k,g);
  if(abs(k)>ucCisEnd+26)return n;
  const flat=mn(64-g,top);
  return n> -40&&flat> -40?sMax(n,flat,18):mx(n,flat)
}
// A nucleus also needs room beside the first normal cells.
function ucCisRoom(o,k,g){
  const m=ucCisMass(k,g);
  return g<64?mn(m,0.9*(ucCisEnd-abs(k)-(g<16?15:9))):m
}
function ucCisClear(k,g){return mx(mx(ucBrunn(ucCisNests,k,g),ucBrunn(ucOldNests,k,g)),64-g)}
function ucCisAmount(k){return sstep(ucCisEnd+500,ucCisEnd-400,abs(k))}
// Its center lies far enough from what is left of the lining and from the
// limits of the area drawn.
function ucCisShed(k,g){
  return g> -215&&g<20&&55-g>mx(ucCisThick(k),mx(ucCisThick(k-9),ucCisThick(k+9)))?0.85*sstep(500,900,k)*sstep(2100,1500,k):0
}
function ucCis(x,y,px,d,o){
  const wall=o.wall,g=1000*sdf(wall.sh,x/1000,y/1000);
  if(g< -230||g>900)return false;
  const t=1000*sarc(wall.sh,x/1000,y/1000),k=t-ucCisAt,a=abs(k);
  if(a>4500)return false;
  gOrg='Urinary bladder';
  const inside=a<ucCisEnd+(g<0?0:26)&&!(g>=0&&g<64&&a>ucCisEnd-30&&ucNormalCell(t,g,s=>ucCisEnd-abs(s-ucCisAt)));
  if(g<0&&!inside)return false;
  const top=inside&&g<80?ucCisTop(k,g):1e3,
    m=top< -14&&g<64?-14:inside?ucCisMass(k,g,top):ucBrunn(ucCisNests,k,g),e=ucScallop(k,g,m,0.35);
  if(e>0){
    ucCells(o,k,g,px,g<84?mn(e,mx(0.5,ucCisEnd-a-10)):e,ucCisRoom,'Urothelial carcinoma in situ'+(g>72?' · von Brunn nest':''),0);
    return
  }
  if(g<64&&top<64-g){
    // Loose cells drift off where the surface is bare.
    if(k>740&&k<1690&&ucCling(k,64-g,px)||g<30&&ucShed(k,g,px,ucCisShed))return;
    if(g<0)return false;
    gLab='Lumen';return
  }
  flatUro(x,y,px,inside?mx(g,64.5):g,wall,1500);
  if(g<64&&!inside)return;
  const old=ucBrunn(ucOldNests,k,g);
  if(old>0){
    oE=oH=oR=0;
    const c=hyp(k+3735,(g-222)*1.15)-34+9*vnoise(k/40,g/40,9674);
    if(c<0){gLab='Von Brunn nest · lumen';oE=0.09;return}
    ucQuietCells(ucOldNests,k,g,px,mn(old,c+9));return
  }
  // A thin membrane and a quiet cuff of collagen outline every nest.
  const near=mx(m,old);
  if(near> -3.2&&g>70&&px<6)oE+=0.22*line(near+1.4,0.8,px);
  if(a<ucCisEnd+510&&g<430)ucInflamed(k,g,px,ucCisAmount,ucCisClear)
}
function addBladderCIS(wall){
  const o=NEW({name:'Urinary bladder',path:'uc-bladder',ext:0,uc:4,wall,fn:ucCis,sex:1,
    sh:mkShape([1.6,889.9,1.6,892.2,-4,892.4,-9.6,890.6,-9.4,888.2,-4,889.7],0.6,0.2)});
  ORG.splice(ORG.indexOf(wall),0,o)
}
