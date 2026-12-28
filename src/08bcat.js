// ----- β-catenin in the bowel -----
// Normal epithelium holds it along the membranes between neighbouring cells, strongest at the surface. Loss of APC lets it build up in the
// cytoplasm of adenomas, whose nuclei mostly stay blue. In carcinoma it reaches the nuclei as well, above all at the invasive front and in buds,
// where the membranes lose it. The epithelium of the other organs is not modelled.
const bcGut=new Set(['Duodenum','Jejunum','Small intestine','Ileum','Appendix','Caecum','Ascending colon','Hepatic flexure','Transverse colon',
  'Splenic flexure','Descending colon','Sigmoid colon','Rectum','Anal canal','Ileocecal valve · upper lip','Ileocecal valve · lower lip']);
// How much of the point any nucleus covers, and one that stains, and how strongly that one does. A stained nucleus is seen whole over the others.
let bcN=0,bcQ=0,bcP=0;
const bcPale=0.76;   // the nuclei of the stained epithelium take a lighter counterstain
function bcSeen(p){   // (after nucl)
  if(nM>bcN)bcN=nM;
  if(nM*p>bcQ*bcP){bcQ=nM;bcP=p}
}
// b: um past the nearest membrane between two cells. A membrane may bend slightly (bend) where b is negative on one side of it, so that both sides see
// the same. side, cyto: the stain along it and in the cytoplasm. free: the share of the point that is mucin or belongs to another cell. mean: the tone
// from afar, w: how much detail shows.
function bcCell(b,side,cyto,free,px,mean,w,bend=0.5){
  let m=mean;
  if(w){
    const u=gX,v=gY,a=secFibre*speck(u*0.33+v*0.11,v*0.33-u*0.11),c=secFibre*speck(u*1.21,v*1.21),
      s=cyto*(1+0.24*a+0.13*c),l=line(abs(b+bend*secFibre*speck(u*0.17-v*0.08,v*0.17+u*0.08)),0.58+0.12*a,px+0.25)*(1+0.13*a+0.1*c);
    m=mix(mean,mix(mix(s+(side-s)*l,0.2*cyto,mn(1,bcN)),bcP,mn(1,bcQ))*(1-free),w)
  }
  oMarker=mn(1,m)
}
// How far a point lies from the edge of its cell in a row of columnar cells, by the way the row is laid out (colK): 0 side by side or in staggered rows,
// 1 fanned round a shoulder, 2 between two shoulders, 3 along a villus, 4 in rings round a gland, 5 round the shoulder of its mouth, 6 round a villus.
// bcEdge: how strongly the membrane there stains. It is paler, and wider, where the section runs along it. That depends on how the wall is cut (obZ, obNn)
// and on the place round the gland or villus, rgA.
let bcEdge=1;
function bcTilt(){return obZ/hyp(obZ,obNn)}   // 0: the section is square to the wall, 1: it runs along the wall
function bcGap(f,cw,px){
  const u=abs(f),a=abs(bkU),b=abs(bkV),fan=(SHR-shA)*0.2588;   // (30 degrees to a cell)
  bcEdge=1;
  if(colK===1)return fan-u*0.9659;
  if(colK===2)return shW/2-u;
  if(colK===3)return vfHalf-u;
  if(colK===5){
    const e=fan-a*0.9659,h=PI*rgR/(2*mx(2,Math.round(PI*rgR/6.5)))-b;
    if(h<e)bcEdge=hyp(sin(rgA),cos(rgA)*bcTilt());
    return mn(e,h)
  }
  if(colK)return bcRings(px);
  if(!b)return cw/2-u;
  const d=(0.625*cw-0.5*a-b)/1.118;   // (staggered rows: each cell has six neighbours)
  if(d<cw/2-a)bcEdge=hyp(0.447,0.894*bcTilt());
  return d<0?-d:mn(d,cw/2-a)
}
// The radius of a ring of cells c um from the pole, as in cryptRing and mucSmallRows.
function bcRadius(c){
  if(colK===4)return c<10*PI?19*sin(c/20):19;
  const tip=vrLo>-8?atan2(vrU,vrLo+8):PI/2,q=36*tip+mx(0,-8-vrLo);
  return c<36*tip?33*sin(c/36):c<q?33:vrU-25*cos((c-q)/25+PI/2-tip)
}
// Cells in rings meet halfway between their middles, with neighbours in their own ring and the next on either side. Of the borders of the nearest cell
// the one that shows most at the point counts.
const bcRg=new Float64Array(24);   // for each of these cells the distance to its middle and the direction from there
function bcRings(px){
  const s=bcTilt(),p=sqrt(1-0.91*s*s),q=hyp(sin(rgA),cos(rgA)*s);
  let k=0,m=0,best=-1,at=9;
  for(let e=-1;e<2;e++){
    const i=rgI+e,u=bkU-e*rgW;
    if(i<0)continue;
    const n=i?2*mx(2,Math.round(PI*(e?bcRadius(i*rgW):rgR)/6.5)):1,t=rgA/TAU*n+0.44*(h2(i,rgS,1187)-0.5)+n+0.5,l=TAU*rgR/n,v=i?(t-floor(t)-0.5)*l:0;
    for(let j=0;j<(i?2:1);j++){
      const w=j?v>0?v-l:v+l:v,d=hyp(u,w)+1e-6;
      bcRg[k]=d;bcRg[k+1]=u/d;bcRg[k+2]=w/d;
      if(d<bcRg[m])m=k;
      k+=3
    }
  }
  for(let j=0;j<k;j+=3)if(j!==m){
    const x=bcRg[m+1]-bcRg[j+1],y=bcRg[m+2]-bcRg[j+2],h=hyp(x,y)+1e-6,b=(bcRg[j]-bcRg[m])/mx(0.3,h),e=hyp(x*p,y*q)/h,z=e*line(b,0.58,px+0.25);
    if(z>best){best=z;at=b;bcEdge=e}
  }
  return at
}
// The cells below the surface of the anal transition (after nucl; see analRows).
function bcRows(t,g,j,px,w){
  const n=j>39?3:j>33?2:1,h=(j-22)/n;
  bcN=nM;bcQ=bcP=0;bcA=bcB=1e3;
  for(let r=-1;r<=n;r++){
    const c=r<0?7.4:r<n?9:6.2,y=r<n?13+(r+0.5)*h-g:j-9+h/2-g,p=(t+(r>=0&&r<n&&r&1?4.5:0))/c,u=(p-floor(p)-0.5)*c;
    if(abs(y)<14){bcRound(u,y);bcRound(u>0?u-c:u+c,y)}
  }
  bcCell(bcSide(),0.8,0.2,0,px,0.34,w,0)
}
// Brunner's glands stain faintly. The cells of an acinus meet halfway between their nuclei, as seen from its middle. at: where acinusN keeps these.
function bcAcinus(dx,dy,at,px){
  const n=nM,w=det(px,1.5,5);
  bcReset();
  if(w)for(let p=at;p<at+6*ACN;p+=6){
    const u=acVal[p],v=acVal[p+1],l=hyp(u,v),q=(dy*u-dx*v)/l;
    if(dx*u+dy*v>0)bcNext(abs(q),q<0?v/l:-v/l,q<0?-u/l:u/l)
  }
  bcN=n;
  bcCell(bcSide(),0.44,0.07,0,px,0.09,w)
}
// The lining of the bowel from afar, where its cells blend. h: how blue it is there. Most of the anal transition is lamina propria.
function bcBand(muc,s,h,w){
  const small=muc===mucSmall;
  let k=small?1.1:muc===mucColon?0.83:0,p=small?0.13:0.23;
  if(muc===mucAnal){
    const a=analDistance(s),b=sstep(550,-550,a),z=(1-b)*sstep(1420,-170,a-analSpan(s));
    k=0.83*b+0.14*z;p*=b+z
  }
  if(k){oMarker=mix(k*h,oMarker,w);oH-=p*h*(1-w)}
}
// A few nuclei of low-grade dysplasia stain, more where it is high-grade.
function bcRare(k,seed,grade){return h2(k,seed,2067)<0.035+0.4*grade*grade?0.42+0.5*h2(k,seed,2068):0}
// Carcinoma. The share of the nuclei about (x,y) that stain: patches differ from gland to gland in the middle of the tumour, and nearly all stain at
// its front. set: as for crcCells, or 4 for solid and cribriform growth.
let bcA=0,bcB=0,bcAx=0,bcAy=0,bcBx=0,bcBy=0;   // how far the two nearest cells of the tumour lie, and the directions away from them
function bcFront(x){return crcHost.primary?crcDeep(x):0.6}
function bcShare(x,y,set){
  const w=bcFront(x);
  return c01(mix(set===4?0.34:set===0?0.27:set===1?0.12:0.2,0.93,w)+0.85*(1-w)*(vnoise(x/125,y/125,2171)-0.5))
}
// z, s: two numbers between 0 and 1 that belong to the nucleus.
function bcTumor(x,y,set,z,s){return z<bcShare(x,y,set)?mix(0.52+0.4*s,0.76+0.24*s,bcFront(x)):0}
function bcReset(){bcN=bcQ=bcP=0;bcA=bcB=1e3}
function bcNext(d,x,y){
  if(d<bcA){bcB=bcA;bcBx=bcAx;bcBy=bcAy;bcA=d;bcAx=x;bcAy=y}
  else if(d<bcB){bcB=d;bcBx=x;bcBy=y}
}
// The membrane between two cells runs where they are equally near. (across: how fast the difference grows there, so that it is as wide everywhere)
function bcSide(){return (bcB-bcA)/mx(0.3,hyp(bcAx-bcBx,bcAy-bcBy))}
// A cell reaches further along its nucleus than beside it. dx, dy: from its middle, l: half the length of the nucleus, which points along (c,s).
function bcLong(dx,dy,l,c,s){
  const r=bcB/0.7+0.6*l;
  if(dx*dx+dy*dy>r*r)return;   // (farther than the second nearest so far)
  const u=dx*c+dy*s,v=dy*c-dx*s,e=0.7*mx(0,abs(u)-0.6*l),d=hyp(v,e)+1e-6,a=v/d,b=(u<0?-0.7:0.7)*e/d;
  bcNext(d,b*c-a*s,b*s+a*c)
}
// The nuclei of crcNear and those whose cells may meet within the patch, to find the membranes. In each quarter of it only cells hardly farther than the
// second nearest can. They have a store of their own, since more rows of cells are asked about at once.
const bcWd=new Float64Array(196),bcWe=new Float64Array(8),bcWs=new Int32Array(49);
function crcWide(i,j,set){
  const all=crcLists[set+4],k=crcKey(i,j),old=all[k];
  if(old&&old[0]===i&&old[1]===j)return old;
  const F=crcSlots(set+8,28),p=crcPitch(set),list=old||[],r=0.354*p;
  let n=0,count=2;
  list[0]=i;list[1]=j;bcWe.fill(1e3);
  for(let b=j-3;b<=j+3;b++)for(let a=i-3;a<=i+3;a++){
    const m=crcSlot(F,a,b,set),l=F[m+4],x=F[m+2],y=F[m+3];
    if(!l||!F[m+13]||hyp(x-mx(p*i,mn(x,p*i+p)),y-mx(p*j,mn(y,p*j+p)))>l+14)continue;
    if(F[m+13]<0&&!crcStands(F,m,a,b,set))continue;
    for(let q=0;q<4;q++){
      const u=p*(i+(q&1?0.75:0.25))-x,v=p*(j+(q>1?0.75:0.25))-y,c=F[m+6],s=F[m+7],
        d=hyp(v*c-u*s,0.7*mx(0,abs(u*c+v*s)-0.6*l));
      bcWd[n*4+q]=d;
      if(d<bcWe[q]){bcWe[q+4]=bcWe[q];bcWe[q]=d}else if(d<bcWe[q+4])bcWe[q+4]=d
    }
    bcWs[n++]=m
  }
  for(let e=0;e<n;e++){
    const m=bcWs[e],l=F[m+4],x=F[m+2],y=F[m+3];
    let in0=hyp(x-mx(p*i,mn(x,p*i+p)),y-mx(p*j,mn(y,p*j+p)))<=l+2;
    for(let q=0;q<4&&!in0;q++)in0=bcWd[e*4+q]<mn(bcWe[q+4]+r,11+r/2);
    if(in0)for(let a=2;a<12;a++)list[count++]=F[m+a]
  }
  list.length=count;
  return all[k]=list
}
function bcRound(dx,dy){
  const q=dx*dx+dy*dy;
  if(q>bcB*bcB)return;
  const d=sqrt(q)+1e-6;bcNext(d,dx/d,dy/d)
}
function bcStain(x,y,set,px,w){
  // Far from any nucleus of the section the membranes are not known. They fade out before the search for the nearest cells ends.
  const f=bcFront(x),c=mix(0.46,0.6,f);
  bcCell(bcSide(),mix(c,mix(0.93,0.7,f),set===4?sstep(17.5,13,bcB):sstep(11,8.5,bcB)),c,0,px,
    set===5?0.76:set===2?0.34:set===4?0.476+0.227*f:(set===1?0.424:0.452)+0.32*f,w)
}
// How blue the same epithelium is from afar. Brown between the nuclei hides less of them than eosin does.
function bcBlue(x,set){return set===5?0.71:set===4?0.764-0.075*bcFront(x):set===2?1.44:set===1?1.1:1.03}
// The whole tumour from afar, fitted to the mean light of its glands and stroma as in crcGrowth. h: how blue it is in H&E.
function bcGrowth(x,y,crowd,h,w){
  let m=0.6*h;
  if(crcHost.primary){
    const early=crcEarly(x),central=crcCentral(x,y),deep=crcDeep(x);
    h=0.21+0.072*crowd-0.014*early+0.174*central-0.113*deep;
    m=0.146+0.079*crowd-0.033*early+0.215*central-0.037*deep
  }
  oMarker=mix(m,oMarker,w);
  return h
}
