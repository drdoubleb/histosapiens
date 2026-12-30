// ===== hair: where each follicle stands and how it differs from its neighbors =====
// Follicles stand in rows of slots along the skin, one row for each kind of hair. The kinds and their measures (HKP and what follows it) are in
// 03_tissues_basic.js, which also draws a growing follicle. This file settles what a slot holds. Follicles of one kind differ in where they open, how
// they lean and bend, how deep they reach, whether they grow or rest, how the plane of section crosses them, and in their gland and muscle. All of it
// follows from the place of the slot in its row, so every tile, magnification and worker finds the same follicle there.
//
// What else sets the kinds apart, in the order of HKP:
//   HKU, HKV: a second row that stands between the follicles of a region, and the share of its slots that are filled. Androgens make fine hairs coarse
//     and add no follicle, so skin with body hair holds as many follicles as the same skin without it. Only the share of coarse hairs differs.
//   HKE: the share of neighbors that open side by side, as in a follicular unit. HKQ: the share of follicles at rest (telogen).
//   HKN1: the hairs of the trunk and limbs, whose number varies by place (see hairZones).
//   HKX: how much longer than the common length (HKL0 to HKL1) the longest grow, in um, where there is fat to hold them. HKLB: how much longer the bulb is for its breadth than that of a scalp hair in the textbook
//     cut. The broad bulbs of coarse hairs would look flattened without it.
const HKU=[0,0,1,1,1,0,0,0,5,1,0],HKV=[0,0,0.14,0.5,0.25,0,0,0,0.5,0.27,0],HKE=[0,0.3,0.25,0.55,0,0.15,0.45,0.2,0.3,0.25,0.1],
  HKQ=[0,0,0.5,0.1,0.4,0,0.25,0.15,0.25,0.55,0],HKX=[0,0,0,1250,1100,0,0,0,900,0,0],
  HKLB=[1,1,1.08,1.14,1.32,1,1.12,1.34,1.36,1.04,1],HKN1=[0,1,1,0,0,0,0,0,0,1,0];
const HKTH=HKC.map((c,i)=>atan2(HKN[i],c));   // the common lean of each kind, as an angle
// Follicles that a stop, a label or a case points at. They keep the plain cut of a textbook drawing: in the plane, straight, growing, with a gland of the
// first pattern (HKG0: its size). A list of kinds by place can ask the same of all its follicles (plain). HBARE: slots left empty because a stop shows
// something else there. (k*16+kind, k: the slot in its row.)
const HPIN=new Set([[12649,3],[12650,3],[8047,1],[8048,1],[8049,1],[1852,4],[277,10],[176,7],[188,5],[191,5],[198,5],[200,5],[201,5],[1766,2],[1766,9],[1767,2],[1767,9],[2736,1],[2738,1],[575,2],[575,9]].map(([k,i])=>k*16+i)),
  HBARE=new Set([[1632,2],[1633,2],[495,1],[9778,1],[4954,2],[199,5],[2737,1],[253,10]].map(([k,i])=>k*16+i)),HKG0=[1,0.36,0.72,1,1.05,1.5,0.85,0.8,1.05,0.6,1.5];
// The seed of the numbers that set a follicle apart. The two planes draw their own, so that the scalp of one is not the scalp of the other over again
// (6, 7, 10: the brow and the nose, which only one plane shows).
function hairSeed(k,kind){return HKSD[kind]+(gPl===1&&kind!==6&&kind!==7&&kind!==10&&!HPIN.has(k*16+kind)?4100:0)}
// Where the follicle of slot k opens, um along the skin.
function hairOpen(k,kind){
  const P=HKP[kind],sd=hairSeed(k,kind),p=k^1,u=k+0.5+0.36*(h2(k,0,sd)-0.5);
  if(h2(k>>1,20,sd)>=HKE[kind]||HPIN.has(k*16+kind)||HPIN.has(p*16+kind))return u*P;
  const gap=2*(HKR1[kind]+HKI[kind]+HKT[kind])+44+80*h2(k>>1,21,sd);
  return ((u+p+0.5+0.36*(h2(p,0,sd)-0.5))*P+(k&1?gap:-gap))/2
}
// How it leans: hlA, the angle from the upright, and hlD, 1 if its bulb lies further along the skin than its opening, else -1. A few degrees either way from
// the lean of the place, and the two of a pair a little apart below.
let hlA=0,hlD=1;
function hairLean(k,kind,sk,tab,dR){
  const P=HKP[kind],sd=hairSeed(k,kind),dl=0.13*(h2(k,4,sd)-0.5),lam=tab?tab.l[mn(tab.length-1,mx(0,((sk+dR)*0.004)|0))]/100:1;
  hlD=lam<0?-1:1;
  if(tab&&tab.plain||HPIN.has(k*16+kind)){hlA=atan2(HKN[kind]+HKC[kind]*dl,HKC[kind]-HKN[kind]*dl);return}
  const o=hairOpen(k^1,kind)-sk;
  hlA=HKTH[kind]*abs(lam)+dl-(abs(o)<0.45*P?hlD*(o>0?1:-1)*(0.6*(HKR1[kind]+HKI[kind]+HKT[kind])+20+60*h2(k,22,sd))/HKL1[kind]:0);
  if(hlA<0){hlA=-hlA;hlD=-hlD}
}
// A place on an outline, a mm along it: (hpX, hpY) in mm, (hpU, hpV) the direction into the skin, (hpS, hpT) the direction in which the count grows.
let hpX=0,hpY=0,hpU=0,hpV=0,hpS=0,hpT=0;
function hairPlace(sh,a){
  const P=sh.poly,C=sh.cum,n=P.length/2;let i=0,j=n-1;
  while(i<j){const m=(i+j+1)>>1;if(C[m]<=a)i=m;else j=m-1}
  const e=(i+1)%n,t=c01((a-C[i])/((C[i+1]-C[i])||1)),u=P[e*2]-P[i*2],v=P[e*2+1]-P[i*2+1],l=hyp(u,v)||1;
  hpX=P[i*2]+u*t;hpY=P[i*2+1]+v*t;hpS=u/l;hpT=v/l;
  const side=sdf(sh,hpX-0.4*hpT,hpY+0.4*hpS)<sdf(sh,hpX+0.4*hpT,hpY-0.4*hpS)?1:-1;hpU=-side*hpT;hpV=side*hpS
}
// Is a place on the outline of the body, or of a part joined to it, covered by the other, or does a canal open there, or is it the red margin of a lip
// (which has lw)? No hair stands there.
function hairHidden(sh){
  const P=plane();
  if(sh===P.body){
    for(const a of P.apps)if((a.sex===undefined||a.sex===gSex)&&sdf(a.sh,hpX,hpY)<0.1)return true;
    for(const o of P.hairMouth||(P.hairMouth=P.ORG.filter(o=>o.name==='External acoustic meatus'||o.name==='Anal canal'||o.lw!==undefined)))
      if((o.sex===undefined||o.sex===gSex)&&sdf(o.sh,hpX+0.6*hpU,hpY+0.6*hpV)<o.ext+0.12)return true;
    return false}
  for(const a of P.apps)if(a.sh===sh)return [P,...(P.more||[]).filter(m=>m.sex===undefined||m.sex===gSex)].some(m=>{const s=m.body||m.sh;return sdf(s,hpX,hpY)<0.25||sdf(s,hpX+0.9*hpU,hpY+0.9*hpV)<0.05});
  return false
}
// How far down (um along its axis) a follicle can go before it meets bone, or something else that lies close under hairy skin. (c, s): its direction, down
// and along the outline.
const HSTOP=new Set(['Skull','Frontal bone','Temporal bone','Mandible','Upper lip','Lower lip','Oral vestibule','Oral cavity','Lower central incisor','External acoustic meatus',
  'Cartilage of the acoustic meatus','Bulb of penis','Bulbospongiosus muscle','External anal sphincter','Rectum']);
function hairRoom(c,s,L){
  const P=plane(),list=P.hairStop||(P.hairStop=P.ORG.filter(o=>!o.path&&HSTOP.has(o.name)));
  for(let a=300;a<L+140;a+=90){   // (above 1.2 mm the skin is drawn over whatever lies there, but for an organ that is open to the surface: see tissueAt)
    const X=hpX+(hpU*c+hpS*s)*a/1000,Y=hpY+(hpV*c+hpT*s)*a/1000;
    for(const o of list)if((o.open||a*c>=1200)&&(o.sex===undefined||o.sex===gSex)&&X>o.x0&&X<o.x1&&Y>o.y0&&Y<o.y1&&sdf(o.sh,X,Y)<o.ext+0.03)return a-140
  }
  return L
}
// Each follicle is drawn in a frame of its own, set at its opening: straight, however the skin curves around it. Pixels find it by their place along the
// skin (hairUnit), which in a fold or at a corner of the lip or chin is soon far from that frame. There a follicle ends, or is left out. Call after hairPlace.
function hairCourse(sh,sk,dR,D,c,s,L){
  const X0=hpX,Y0=hpY,u=hpU*c+D*hpS*s,v=hpV*c+D*hpT*s;
  for(let a=150;a<L+75;a+=150){
    const X=X0+u*a/1000,Y=Y0+v*a/1000;sarc(sh,X,Y);
    if(abs(D*(sarcR*1000-dR-sk)*c+sdf(sh,X,Y)*1000*s)>190)return mn(L,a-190)}
  return L
}
// A neighbor that opens p um along the outline and whose axis moves T um along the skin for each um of depth, seen from the frame of the follicle being
// worked out (hqX to hqV): hqE, where its axis would meet the line of the skin here, um along from this follicle, and hqF, its slope from there.
let hqX=0,hqY=0,hqS=1,hqT=0,hqU=0,hqV=1,hqE=0,hqF=0;
let hqL=0,hqO=0;   // for the pixel being drawn. hqL: how far (um) a lesion has raised the skin there. hqO: 1 if the outline is the one that the list of kinds belongs to, so
  // that the frames hold. (A hand has an outline of its own but the body's list, and its follicles are drawn in the skin's coordinates.)
function hairOn(sh,tab,X,Y,dep){hqO=tab&&sh.poly&&tab.sh===sh?1:0;hqL=hqO?dep+sdf(sh,X,Y)*1000:0}
function hairSeen(sh,p,T,P){
  hairPlace(sh,p/1000);
  const e=((hpX-hqX)*hqS+(hpY-hqY)*hqT)*1000,f=((hpX-hqX)*hqU+(hpY-hqY)*hqV)*1000,u=hpU+T*hpS,v=hpV+T*hpT,q=u*hqU+v*hqV;
  if(q<0.3||abs(e)>2*P||e===0){hqE=p-hqP;hqF=T}else{hqF=(u*hqS+v*hqT)/q;hqE=e-hqF*f}
}
let hqP=0;
// What a slot holds is worked out once and kept, for 128 slots at a time. It is given again only if every argument is the same.
//   0-3 the arguments, 4 whether there is a follicle, 5 where it opens, 6 its length, 7-8 cosine and sine of its lean, 9 the radius of the shaft,
//   10 how far it is from the edge of its region (1: clear of it) and 11 the kind that grows beyond, 12 on which side of its opening the bulb lies,
//   13 the length by which gland and muscle are placed, 14 whether it rests, 15-16 how far the plane passes from its axis at the opening and how fast that
//   changes on the way down, 17 its bend at the foot, 18 the depth of the duct, 19-20 the size of the gland on the side of the muscle and on the other,
//   21 the pattern of its lobes, 22 the breadth of the muscle, 23 how far the muscle can be followed, 24 the room beside it, 25 pigment, 26 keratin in the
//   canal, 27 the size of the bulb, 28-29 the measures of a gland of the first pattern, 30 the half-breadth of everything that belongs to it, 31 how far down (um) the plane can follow it,
//   32 how far (um) it wavers about its course, 33 whether the plane follows the duct of its gland, 34 whether the skin is
//   straight enough here for the coil of an apocrine gland, 35 whether it has a frame of its own: 36-37 its origin (um), 38-39 along the skin, 40-41 into
//   it (textbook follicles, and those with an apocrine gland, are drawn in the skin's own coordinates)
const HRN=42,HSM=new Float64Array(128*HRN).fill(NaN),HST=[],HSW=new Float64Array(HRN);
function hairRec(k,kind,lim,tab,dR){
  const i=(k*16+kind)&127,o=i*HRN,M=HSM;
  if(M[o]!==k||M[o+1]!==kind||M[o+2]!==lim||M[o+3]!==dR||HST[i]!==tab){
    const keep=sarcR,on=hairMake(k,kind,lim,tab,dR);sarcR=keep;   // (which callers go on to read)
    M.set(HSW,o);M[o]=k;M[o+1]=kind;M[o+2]=lim;M[o+3]=dR;M[o+4]=on?1:0;HST[i]=tab
  }
  return M[o+4]?o:-1
}
// The same for code outside this file, which reads the registers.
let hsK=0,hsL=0,hsC=1,hsS=0,hsR=0,hsW=1,hsN=1,hsD=1,hsB=0,hsV=0,hsP=0,hsG=0,hsF=0,hsX=0;
function hairSlot(k,kind,lim,tab,dR){const o=hairRec(k,kind,lim,tab,dR);if(o<0)return false;hairLoad(o);return true}
function hairLoad(o){const M=HSM;hsK=M[o+5];hsL=M[o+6];hsC=M[o+7];hsS=M[o+8];hsR=M[o+9];hsW=M[o+10];hsN=M[o+11];hsD=M[o+12];hsB=M[o+13];hsV=M[o+17];hsP=M[o+18];hsG=M[o+19];hsF=M[o+20];hsX=M[o+34]}
function hairMake(k,kind,lim,tab,dR){
  if(HBARE.has(k*16+kind)&&tab&&tab.sh===plane().body)return false;
  const P=HKP[kind],sd=hairSeed(k,kind),pin=tab&&tab.plain||HPIN.has(k*16+kind),sk=tab&&tab.plain?(k+0.5+0.36*(h2(k,0,sd)-0.5))*P:hairOpen(k,kind),hO=tab&&tab.plain?h2(k,1,sd):hairLot(k,kind);
  let main=kind,q=0,tw=1,kn=1,occ=HKO[kind];
  if(tab){
    q=mn(tab.length-1,mx(0,((sk+dR)*0.004)|0));main=tab[q];
    if(main!==kind&&HKU[main]!==kind)return false
  }else if(kind===2)occ=0.62;
  const second=main!==kind,few=tab&&HKN1[main]?tab.f[q]/100:1;
  if(second)occ=HKV[main];
  occ*=few;
  // Towards the edge of its region the hair stands further apart, and each is shorter and finer, down to the measures of the hair beyond.
  if(tab){const w=hzW(tab,(sk+dR)*0.004);
    if(w<1){kn=tab.n[q];
      if(second)occ=mix(kn===kind?HKO[kind]:occ,occ,w);
      else{occ=mix(kn?mn(occ,HKO[kn]*(HKN1[kn]?tab.f[q]/100:1)*P/HKP[kn]):0,occ,w);tw=w}}}
  if((!pin||tab.plain)&&hO>occ)return false;
  // Two long hairs that open side by side draw one length between them. The bulb of one then stands well above the other's (below).
  const twin=!pin&&HKX[kind]&&!HPIN.has((k^1)*16+kind)&&abs(hairOpen(k^1,kind)-sk)<0.45*P;
  let B=mn(mix(HKL0[kind],HKL1[kind],twin?h2(k>>1,40,sd):h2(k,2,sd)),lim-110),rs=HKR0[kind]+(HKR1[kind]-HKR0[kind])*h2(k,3,sd);
  if(B<HKLM[kind])return false;
  if(tw<1){const g=kn||1;kn=g;
    B=mix(mn(B,mix(HKL0[g],HKL1[g],h2(k,2,sd))),B,tw);rs=mix(mn(rs,HKR0[g]+(HKR1[g]-HKR0[g])*h2(k,3,sd)),rs,tw)}
  // One in ten follicles of the scalp makes a fine hair.
  if(kind===3&&!pin&&h2(k,32,sd)<0.1){tw=0;kn=1;B=mix(HKL0[1],HKL1[1],h2(k,2,sd));rs=mix(HKR0[1],HKR1[1],h2(k,3,sd))}
  const placed=tab&&tab.sh.poly;
  if(placed){hairPlace(tab.sh,(sk+dR)/1000);if(hairHidden(tab.sh))return false}
  const X0=hpX,Y0=hpY,S0=hpS,T0=hpT,U0=hpU,V0=hpV;
  const R0=rs+mix(HKI[kn],HKI[kind],tw)+mix(HKT[kn],HKT[kind],tw),axil=placed&&kind===4&&apoZone(hpX,hpY);
  // its lean, and how far away its neighbors are on the side of the muscle (left) and on the other, at a depth
  let near=hairOpen(k-1,kind),next=hairOpen(k+1,kind);
  hairLean(k-1,kind,near,tab,dR);let tn=hlD*sin(hlA)/cos(hlA);const Dn=hlD;hairLean(k+1,kind,next,tab,dR);let tx=hlD*sin(hlA)/cos(hlA);const Dx=hlD;
  if(placed){
    hqX=X0;hqY=Y0;hqS=S0;hqT=T0;hqU=U0;hqV=V0;hqP=sk+dR;
    hairSeen(tab.sh,near+dR,tn,P);near=sk+hqE;tn=hqF;hairSeen(tab.sh,next+dR,tx,P);next=sk+hqE;tx=hqF;
    hpX=X0;hpY=Y0;hpS=S0;hpT=T0;hpU=U0;hpV=V0}
  hairLean(k,kind,sk,tab,dR);const D=hlD,dl=0.13*(h2(k,4,sd)-0.5),c=pin?HKC[kind]-HKN[kind]*dl:cos(hlA),s=pin?HKN[kind]+HKC[kind]*dl:sin(hlA),T=D*s/c,
    // (the count along an outline begins and ends at one place, such as the vertex, and may jump at another (sh.sK): nothing reaches across either)
    cut=placed&&tab.sh.sK?tab.sh.sK[0]*1000:0,from=placed?dR?cut:0:-1e9,end=placed?cut&&!dR?cut:tab.sh.L*1000:1e9,
    low=d=>mn(sk-near+(T-tn)*d,sk+dR-from+T*d),high=d=>mn(next-sk+(tx-T)*d,end-sk-dR-T*d),
    left=d=>(D>0?low(d):high(d))*c-2*R0-40,right=d=>(D>0?high(d):low(d))*c-2*R0-40;
  const reach=((T>0?end-sk-dR:sk+dR-from)-1.5*R0-30)/mx(1e-6,abs(T))/c;
  if(reach<B||sk+dR<from+R0+30||sk+dR>end-R0-30)return false;
  // (The same goes for a hair at the edge of its region, if a coarser kind grows beyond.)
  let over=second?main:0;
  if(tab&&!over&&!pin)for(const d of [-5,5]){const o=tab[mn(tab.length-1,mx(0,q+d))];if(HKRK[o]>HKRK[kind])over=o}
  if(over&&!hairFits(sk,T,B*c,R0,over,lim,tab,dR,X0,Y0,S0,T0,U0,V0))return false;
  const roomA=over?(D>0?hfLo:hfHi)-R0-24:1e9,roomB=over?(D>0?hfHi:hfLo)-R0-24:1e9;
  // Long hairs of the scalp, the beard and the pubis root in the fat, at uneven depths. A bone close under the skin leaves less room.
  let L=B;
  const under=placed&&tab.sh.hz.deep;
  if(!pin&&under&&HKX[kind]&&tw>0.3&&under.at(hpX,hpY)){
    const z=twin?h2(k>>1,41,sd):h2(k,16,sd);
    L=mx(B,mn(B+HKX[kind]*(0.3+0.7*z),(under.low(hpX,hpY)-230)/c))
  }
  L=mn(L,reach);
  if(!pin&&placed&&HKA[kind])L=hairCourse(tab.sh,sk,dR,D,c,s,L);
  if(L<(HKX[kind]?0.5:0.75)*B&&placed&&!pin)return false;
  // Two follicles that lean together do not grow into one another. The bulb stops short of its neighbor. Where they would meet before the bulb has any
  // depth, one of the two is left out.
  for(let i=0;i<2;i++){
    const o=i?k+1:k-1,gap=i?next-sk:sk-near,rate=i?tx-T:T-tn;if(rate>=0)continue;
    const d=(gap-3*R0-20)/-rate/c;
    if(d>0.75*mx(B,HKL0[kind]))L=pin?L:mn(L,d);
    else if(!pin&&hairStands(o,kind,tab,dR)&&(HPIN.has(o*16+kind)||h2(k,31,sd)>h2(o,31,sd)))return false}
  B=mn(B,L);
  if(placed&&!pin&&tab.sh===plane().body){L=hairRoom(c,D*s,L);if(L<(HKX[kind]?520:0.75*B))return false;B=mn(B,L)}
  const mate=k^1,by=mate>k?next-sk+(tx-T)*L*c:sk-near+(T-tn)*L*c;
  if(!pin&&by*c<3*R0+60&&hairStands(mate,kind,tab,dR)&&(HPIN.has(mate*16+kind)||h2(k,31,sd)>h2(mate,31,sd))){   // (the bulbs of a close pair lie at two levels)
    L*=0.76;B=mn(B,L);
    if(HKX[kind]&&(mate>k?next-sk+(tx-T)*L*c:sk-near+(T-tn)*L*c)*c<2.5*R0+30)return false}
  // So do two long hairs that lean together and end side by side, each a little bent.
  const o=D>0?k+1:k-1,to=(D>0?next-sk+(tx-T)*L*c:sk-near+(T-tn)*L*c)*c;
  if(!pin&&o!==mate&&HKX[kind]&&L>1.35*HKL0[kind]&&to<2.5*R0+50&&hairStands(o,kind,tab,dR)&&(HPIN.has(o*16+kind)||h2(k,31,sd)>h2(o,31,sd))){L*=0.86;B=mn(B,L)}
  const rest=!pin&&kind===5&&tab&&tab.bare?2:!pin&&h2(k,13,sd)<HKQ[kind]?1:0;   // (2: no hair, only the gland, whose short canal opens on the surface)
  if(rest===1)L=mn(L,0.68*B+115*restSize(rs)+70*h2(k,15,sd));
  // The cut. Half of the follicles lie in the plane from the opening to the bulb. The plane crosses the others at a slant: some leave it on the way down,
  // some come into it below the surface, and some show only an oval of their wall.
  const hz=h2(k,5,sd)*(rest?0.62:kind===6||kind===7?0.78:1);let Z=0,m=0;
  if(pin)Z=hz<0.5?0:(rs+HKI[kind])*(hz<0.82?mix(0.35,1,(hz-0.5)/0.32):mix(1,1.9,(hz-0.82)/0.18));
  else if(hz<0.5){m=0.5*rs*(h2(k,11,sd)-0.5)/L;Z=-m*L*h2(k,12,sd)}
  else{const half=L*mix(0.74,0.17,2*hz-1);m=R0/half*(h2(k,12,sd)<0.5?-1:1);Z=-m*L*(0.04+0.96*h2(k,11,sd))}
  // Where the plane leaves the sheath above the bulb or in its upper part, the sheath tapers off there and the bulb, which the plane would only graze, is
  // let go: no ball hangs under a tapered end.
  let gone=1e9;
  if(!pin&&m){const e=((m<0?-R0:R0)-Z)/m;if(e>0&&e<L-100*HKS[kind]*HKLB[kind]*(0.9+0.24*h2(k,28,sd)))gone=e}
  // its gland, on the side of the muscle if there is room for it there
  const lobes=hairLobes(kind,h2(k,14,sd)),turn=pin?h2(k,9,sd):sebTurn(kind,lobes,h2(k,9,sd)),out=pin?258:sebReach(lobes,turn);   // (how its gland is turned, and how far that reaches at size 1)
  let duct=(0.25+0.13*h2(k,7,sd))*B,G=h2(k,6,sd)<0.14?0:(0.72+0.5*h2(k,8,sd))*(pin?HKG0[kind]/HKG[kind]:1),F=0;
  // Its highest lobe stays below the epidermis: the duct leaves the hair as deep as that takes, or the gland is smaller. On the side to which the hair leans
  // back (F) the lobes lie nearer to the surface. The skin of the nipple is folded besides, and hardly thicker than such a gland.
  const g=mix(HKG[kn],HKG[kind],tw),top=140-(placed?36*sstep(255,170,Y0):0)+(rest>1?70:0),
    clear=(w,q)=>placed?sebUnder(tab.sh,lobes,turn,w*g,duct,R0,c,q*s,-q*D,top):c*(duct+20)+q*s*(R0+14)-w*g*sebReach(lobes,turn,-c,-q*s)>top,
    short=(w,q)=>rest<2||c*(duct+20)+q*s*(R0+14)+w*g*sebReach(lobes,turn,c,q*s)<625;
  if(!pin&&G){
    if(placed){hpX=X0;hpY=Y0;hpS=S0;hpT=T0;hpU=U0;hpV=V0}
    while(duct<0.6*B&&!clear(G,1))duct+=24;
    while(G>=0.42&&!(clear(G,1)&&short(G,1)))G*=0.9}
  const off=(Z+m*duct)/(R0+130),seen=sqrt(mx(0,1-off*off));
  if(!pin){
    // Two glands that face each other across a gap share it: the one on the side of its muscle comes first, or else one of the two by lot.
    const fit=w=>mn(1,mx(0,(w-14)/(out*g*(G||1)))),o1=D>0?k-1:k+1,o2=D>0?k+1:k-1,
      theirs=(o,first)=>{const so=hairSeed(o,kind);return h2(o,6,so)>=0.14&&hairStands(o,kind,tab,dR)&&(first||HPIN.has(o*16+kind))?sebReach(hairLobes(kind,h2(o,14,so)),sebTurn(kind,hairLobes(kind,h2(o,14,so)),h2(o,9,so)))*mx(g,HKG[kind])*(0.72+0.5*h2(o,8,so))+14:0},lot=o=>h2(mn(k,o),33,sd)<0.5===o<k,
      // (over the whole height of the gland, and beside the bulbs of its neighbors where those are as short)
      all=f=>mn(f(duct*c),f((duct+300*g*G)*c))-(L<1000?0.5*R0:0),l=mn(all(left),roomA),r=mn(all(right),roomB),
      a=fit(l-theirs(o1,(D>0?Dn:Dx)!==D&&lot(o1))),b=fit(mn(0.8*r,r-theirs(o2,(D>0?Dx:Dn)===D||lot(o2))));
    G=seen<0.5?0:G*(0.7+0.3*seen);
    if(a<0.45){F=b>=0.45?G*b:0;G=0}
    else{if(h2(k,17,sd)<(kind===5||kind===10?0.45:0.28)&&b>=0.45)F=G*b*(0.5+0.4*h2(k,18,sd));G*=a}
    while(F>=0.42&&!(clear(F,-1)&&short(F,-1)))F*=0.9;
    if(G<0.42)G=0;if(F<0.42)F=0;
    if(axil)F=0;   // (the duct of the apocrine gland runs there)
  }
  if(rest>1&&!G&&!F)return false;
  // the muscle: it needs the room on that side and is cut where the follicle is
  const ab=0.68*B,zm=abs(Z+m*ab),side=mn(left(150),mn(left(0.5*ab*c),left(ab*c))),muscle=HKA[tw<0.5?kn:kind]&&(pin?hz<0.82:zm<0.85*(rs+mix(HKI[kn],HKI[kind],tw))+12&&side>170);
  const bent=pin||axil?0:L*(0.1*(vnoise(sk/2700,kind+0.5,2802)-0.5)+0.045*(h2(k>>1,19,sd)-0.5));
  const W=HSW;W[5]=sk;W[6]=L;W[7]=c;W[8]=s;W[9]=rs;W[10]=tw;W[11]=kn;W[12]=D;W[13]=B;W[14]=rest;W[15]=Z;W[16]=m;W[17]=bent;W[18]=duct;W[19]=G;W[20]=F;
  W[21]=pin?-1:lobes;W[22]=muscle?pin?1:0.75+0.9*h2(k,23,sd):0;W[23]=pin||h2(k,24,sd)<0.6?1:0.3+0.45*h2(k,25,sd);
  W[24]=pin?0.4*P:mn(0.55*P,(mx(0,left(150))+R0)/c);W[25]=pin?1:0.68+0.5*h2(k,26,sd);W[26]=pin?0:h2(k,27,sd);W[27]=pin?1:HKLB[kind]*(0.9+0.24*h2(k,28,sd));W[28]=turn;W[29]=h2(k,10,sd);
  W[31]=gone;W[32]=pin?0:0.14*rs*(0.6+0.8*h2(k,29,sd));W[33]=pin||h2(k,30,sd)<0.62?1:0;
  if(axil){hairPlace(tab.sh,(sk+dR)/1000-0.7);const u=hpU,v=hpV;hairPlace(tab.sh,(sk+dR)/1000+0.7);W[34]=u*hpU+v*hpV>0.97?1:0}else W[34]=0;
  W[35]=placed&&!pin&&!W[34]?1:0;W[36]=X0*1000;W[37]=Y0*1000;W[38]=S0;W[39]=T0;W[40]=U0;W[41]=V0;
  W[30]=R0+55+(pin?285:out*mx(G,F)*mix(HKG[kn],HKG[kind],tw));
  return true
}
// Is this slot filled, as far as its number goes?
function hairStands(k,kind,tab,dR){
  if(HPIN.has(k*16+kind))return true;
  const q=tab?mn(tab.length-1,mx(0,((hairOpen(k,kind)+dR)*0.004)|0)):0,main=tab?tab[q]:kind;
  return hairLot(k,kind)<=(main===kind?HKO[kind]:HKU[main]===kind?HKV[main]:0)*(tab&&HKN1[main]?tab.f[q]/100:1)
}
// The number (0 to 1) that decides whether a slot is filled: it is if this lies below the share of slots filled there. The sparse hairs of the trunk and
// limbs draw theirs four at a time, one from each quarter of the range, so that they stand less in clumps and leave no very long stretch bare.
function hairLot(k,kind){
  const sd=hairSeed(k,kind),h=h2(k,1,sd);if(!HKN1[kind])return h;
  const g=k-(k&3),own=h2(k,34,sd);let r=0;for(let i=g;i<g+4;i++)if(i!==k&&h2(i,34,sd)<own)r++;
  return (r+h)/4
}
// Does a follicle of the second row, opening at sk, stand clear of the coarse hairs around it, their glands and their muscles, and does it cross none of
// them? T: the slope of its lean; low: the depth of its foot. (X0, Y0) and the four after it are its frame. It is measured at the surface, halfway and
// at its foot. hfLo, hfHi: how much room (um from its axis) they leave on the side from which the count comes and on the other.
let hfLo=1e9,hfHi=1e9;
function hairFits(sk,T,low,R0,main,lim,tab,dR,X0,Y0,S0,T0,U0,V0){
  const P=HKP[main],M=HSM;let lo=1e9,hi=1e9;
  for(let k=floor((sk-1500)/P)-1;k<=(sk+1500)/P+1;k++){
    const o=hairRec(k,main,lim,tab,dR);if(o<0)continue;
    const g=mix(HKG[M[o+11]],HKG[main],M[o+10]),out=M[o+21]<0?258:sebReach(M[o+21],M[o+28]),one=M[o+30]-out*g*mx(0,M[o+19]-M[o+20]),
      two=mx(M[o+30]-out*g*mx(0,M[o+20]-M[o+19]),M[o+22]?M[o+24]+110:0);let was=0;
    for(let i=0;i<3;i++){
      const d=low*i/2;let e=sk+T*d-M[o+5],q=d;
      if(M[o+35]){const X=X0*1000+T*d*S0+d*U0-M[o+36],Y=Y0*1000+T*d*T0+d*V0-M[o+37];e=X*M[o+38]+Y*M[o+39];q=X*M[o+40]+Y*M[o+41]}
      e=M[o+12]*e-M[o+8]/M[o+7]*q;
      const room=e>0?e*M[o+7]-one:-e*M[o+7]-two;
      if(room<1.5*R0||e*was<0)return false;
      if(M[o+12]*e>0)lo=mn(lo,room);else hi=mn(hi,room);
      was=e}
  }
  hfLo=lo;hfHi=hi;return true
}
// Which way the hairs of an outline lie, and which kind grows where, a quarter of a millimeter at a time, for female and male anatomy: at(sex,X,Y)
// names the kind at a place. Hairs point down the body, on both sides alike. dir(X,Y), if given, says otherwise: 1 if the bulb lies further along the
// outline than the opening, -1 if it lies further back. The lean dies away and turns over a centimeter where two streams part or meet. few(X,Y), if
// given, is the share of the usual number of body hairs that stand at a place.
function hairZones(sh,at,dir,few){const P=sh.poly,C=sh.cum,n=P.length/2,N=Math.ceil(sh.L*4),T=[new Uint8Array(N),new Uint8Array(N)],px=new Float32Array(N),py=new Float32Array(N),l=new Int8Array(N),f=new Uint8Array(N).fill(100);
  for(let q=0,i=0;q<N;q++){const a=mn(sh.L,(q+0.5)/4);while(i<n-1&&C[i+1]<a)i++;
    const j=(i+1)%n,t=(a-C[i])/((C[i+1]-C[i])||1);px[q]=P[i*2]+(P[j*2]-P[i*2])*t;py[q]=P[i*2+1]+(P[j*2+1]-P[i*2+1])*t;if(few)f[q]=Math.round(100*few(px[q],py[q]))}
  const way=q=>{q=(q+N)%N;return dir&&dir(px[q],py[q])||(py[(q+4)%N]>py[(q-4+N)%N]?-1:1)},H=mn(20,N>>3);
  let sum=0;for(let d=-H;d<=H;d++)sum+=way(d);
  for(let q=0;q<N;q++){l[q]=Math.round(100*sum/(2*H+1)*(0.76+0.48*vnoise(q/31,3.7,2803)));sum+=way(q+H+1)-way(q-H)}
  for(let sx=0;sx<2;sx++){
    // Hair does not stop at a line. Where a region meets one whose hair is slighter (HKRK ranks the kinds), its own hair thins out and grows finer
    // over the last HZD quarter-millimetres: w is how far a place is from that edge (0 at it, 1 clear of it), n the kind beyond.
    const K=T[sx],w=K.w=new Float32Array(N).fill(1),nb=K.n=new Uint8Array(N);K.l=l;K.f=f;K.sh=sh;
    for(let q=0;q<N;q++)K[q]=at(sx,px[q],py[q]);
    for(let q=0;q<N;q++){const r=HKRK[K[q]];for(let d=1;d<=HZD;d++){const a=K[(q+d)%N],b=K[(q-d+N)%N],c=HKRK[a]<r&&HKRK[b]<r?(HKRK[a]<HKRK[b]?a:b):HKRK[a]<r?a:HKRK[b]<r?b:-1;
      if(c>=0){w[q]=(d-0.5)/HZD;nb[q]=c;break}}}}
  return T}
const HKRK=[0,1,3,5,4,2,4,4,4,2.5,2.2],HZD=14;
function hzW(tab,p){p-=0.5;const n=tab.length,i=mn(n-1,mx(0,floor(p))),f=c01(p-i),w=tab.w,v=w[i]+(w[mn(n-1,i+1)]-w[i])*f;return v>=1?1:sstep(0,1,v)}
// ----- drawing a unit -----
let hrE=0,hrH=0,hrY=0;   // the tone of the tissue around the follicles, into which they fade from far off
let fuE=1,fuM=0,fuT=0,fuJ=-1,fuF=0,fuH=0,fuY=1,fuL=1,fuX=1e9;   // more of a follicle's own measures (see fuP): how fast the cut leaves the axis, whether it rests, its gland's
  // pattern and the gland on the other side, keratin in the canal, pigment, the size of the bulb, and how far down the plane can follow it
// A long follicle is not quite straight: a slow waver of a few um about its course, none of it at the opening.
function hairWaver(a,w,k){return w&&a>0?w*sstep(0,420,a)*(sin(a/210+2.4*k)+0.5*sin(a/87+k)):0}
// The ways on the slide down the follicle now being drawn and out from its axis on the side of the point, and its number, for the cells of its gland
// (-1: not known).
let fuQ=-1,fuAx=0,fuAy=0,fuRx=0,fuRy=0;
function hairPlain(){fuK=-1;fuQ=-1;fuW=1;fuP=0.3;fuG=1;fuA=0.5;fuB=0.5;fuZ=0;fuM=0;fuT=0;fuJ=-1;fuF=0;fuH=0;fuY=1;fuL=1;fuX=1e9}
// Draws the point if it lies in a follicle of this row, its gland or its muscle. s: um along the skin; dep: um below its surface; j: where the epidermis
// ends; lim: how much depth there is to hold a follicle; fd: how far the follicles have faded into the tone around them (0 to 1); tab, dR: the kinds
// of hair by place, and what to add to s to look a place up in the list; low: the point lies in the fat, where only the lower part of a long follicle is.
function hairUnit(x,y,px,s,dep,j,lim,kind,fd,tab,dR,low){
  const P=HKP[kind],M=HSM,lam=tab?tab.l[mn(tab.length-1,mx(0,((s+dR)*0.004)|0))]/100:1,
    c=s-dep*HKTN[kind]*lam,W=(dep<1700?HKW[kind]:270)+0.12*dep,kb=floor((c+W)/P-0.32);
  for(let k=Math.ceil((c-W)/P-0.68);k<=kb;k++){
    const o=hairRec(k,kind,lim,tab,dR);if(o<0)continue;
    let ds=s-M[o+5],dq=dep;if(hqO&&M[o+35]){const X=x-M[o+36],Y=y-M[o+37];ds=X*M[o+38]+Y*M[o+39];dq=X*M[o+40]+Y*M[o+41]+hqL}ds*=M[o+12];
    const hc=M[o+7],hs=M[o+8],a=ds*hs+dq*hc,L0=M[o+6],B=M[o+13],rest=M[o+14],r0=ds*hc-dq*hs,far=M[o+30]+130+abs(M[o+17]);
    if(r0>far||r0<-far&&(!M[o+22]||r0<-M[o+24]-420))continue;
    const patch=kind===3&&!gPl&&k>=12632&&k<=12655&&pathOn('alopecia'),fine=patch&&areataFine(k)&&M[o+10]>0.5,
      L=fine?B*0.66:L0,rs0=fine?M[o+9]*0.3:M[o+9],bend=M[o+17],t=a>0?a/L0:0,rho=r0-bend*t*t-hairWaver(a,M[o+32],k),ar=abs(rho);let f=0;   // a: um down the follicle from its opening; rho: um to one side of its axis
    if(low&&fine||kind===10&&gPl===1&&trichYield(M,o,kind))continue;
    if(a>-85&&a<mx((rest?mx(L,B):L0)+(patch?164:25),M[o+18]+400*mx(M[o+19],M[o+20])*mix(HKG[M[o+11]],HKG[kind],M[o+10])+30)&&ar<M[o+30]+(patch?120:0)){
      const z=M[o+15]+M[o+16]*mx(0,a),tw=M[o+10];
      fuP=M[o+18]/L0;fuG=M[o+19];fuF=M[o+20];fuJ=M[o+21];fuA=M[o+28];fuB=M[o+29];fuZ=abs(z);fuM=z<0?-M[o+16]:M[o+16];
      fuX=M[o+31];fuK=kind;fuW=tw;fuN=M[o+11];fuT=fine&&rest<2?0:rest;fuE=M[o+33];fuH=M[o+26];fuY=M[o+25];fuL=M[o+27];
      if(px<CELL_PX&&hqO){
        const D=M[o+12],g=rho<0?-1:1;fuQ=k*16+kind;
        fuAx=D*hs*M[o+38]+hc*M[o+40];fuAy=D*hs*M[o+39]+hc*M[o+41];fuRx=g*(D*hc*M[o+38]-hs*M[o+40]);fuRy=g*(D*hc*M[o+39]-hs*M[o+41])}
      if(patch||gWs===TSC_FACE||plaqueLoad){hairLoad(o);hfLow=low?1:0}
      f=plaqueLoad?plaqueFollicle(x,y,px,a,rho,dep,j,L,rs0,fd,k):
        patch?areataUnit(x,y,px,a,rho,dep,j,L,rs0,fd,k,fine):
        gWs===TSC_FACE&&kind===10?afFollicle(x,y,px,a,rho,dep,j,L,rs0,fd,k):
        follicleU(x,y,px,a,rho,dep,j,L,rs0,false,fd);
      if(!f&&rest&&!low&&!fd&&a>L&&restStreamer(x,y,px,a-L,rho,mx(L,B)-L,rs0))f=1;
      hairPlain()
    }
    if(f===1)return true;
    if(f===2||px>=24||low||!M[o+22])continue;
    // The arrector pili runs from the follicle below the gland up to the papillary dermis, on the side to which the hair leans. It ends against the
    // sectioned sheath. Its upper end keeps clear of the next follicle, and some leave the plane of section before they get there.
    const kn=M[o+11],tw=M[o+10],ab=(fine?0.76:0.68)*B,rm=fine?rs0+55:rs0+mix(HKI[kn],HKI[kind],tw)+mix(HKT[kn],HKT[kind],tw),ty=150+plaqueLoad*mn(167,mx(0,ab*hc-244));
    if(dq>ty&&dq<ab*hc+rm*hs+60&&ds<ab*hs-rm*hc+110){
      const dz=M[o+15]+M[o+16]*ab,b=sqrt(mx(0,rm*rm-dz*dz)),g=bend*(ab/L0)**2-b,bx=ab*hs+g*hc,by=ab*hc-g*hs;
      const t0=bx-(kind===6?1.39:kind===2||kind===9?0.9:0.8)*(by-ty),tx=M[o+21]<0?t0:mx(t0,-M[o+24]),ex=tx-bx,ey=ty-by,el=hyp(ex,ey);
      const h=(dq-by)/ey,off=M[o+21]<0?mx(0,-M[o+24]-tx)*h*h*h:0;
      const u=((ds-bx-off)*ex+(dq-by)*ey)/el,v=((ds-bx-off)*ey-(dq-by)*ex)/el+(M[o+21]<0?0:0.1*el*h*(1-h)),end=el*M[o+23];
      if(u>0&&u<end&&abs(v)<M[o+22]*mix(24,11,u/el)*sqrt(mn(1,(end-u)/54))&&ar>=b+9){
        gLab='Arrector pili muscle';smusL(u,v,px);oE+=0.05;oH+=0.035;
        if(px>12){const w=det(px,12,24);oE=mix(DRE-0.035,oE,w);oH=mix(FIBH,oH,w)}
        return true}}}
  return false;
}
const HKW=[0,440,830,530,560,540,580,560,630,750,690];   // how far to either side the search for a follicle goes in the dermis: its gland, its muscle, and the shift of a pair
// Loose flakes of keratin in the canal, wound around the hair in thin sheets. b: um from the hair; d: um from the wall.
function canalKeratin(a,b,d,px){
  const w=det(px,0.8,5),few=0.42*fuH*fuH*sstep(-20,60,a);
  if(!w){oE+=few*0.32;return}
  const t=b+3*speck(a/44,b/9)+1.6*speck(a/15,b/5),n=vnoise(a/70,t/3.1,2808),f=line(abs(n-0.5),0.05+0.2*fuH*fuH,0.05+0.05*px)*sstep(0.5-0.6*fuH,0.95-0.6*fuH,vnoise(a/190,b/30,2809))*sstep(-2,2,d+2);
  oE+=mix(few*0.32,0.55*f,w)
}
// The facial trichilemmomas have taken the place of the follicles they touch, glands and all.
function trichYield(M,o,kind){
  if(!pathOn('trichilemmoma'))return false;
  const D=M[o+12],R0=M[o+9]+HKI[kind]+HKT[kind],g=G=>R0+(G?16+262*G*HKG[kind]:40),a=g(M[o+19]),b=g(M[o+20])+M[o+6]*M[o+8],lo=M[o+5]-(D>0?a:b),hi=M[o+5]+(D>0?b:a);
  return lo<201090&&hi>198830||lo<203370&&hi>202190
}
// ----- follicles in the fat -----
// The lower parts of long follicles stand in the fat, each in its sheath of collagen. A fat cell beside one ends at the sheath with its own membrane. One
// whose middle would lie in the sheath gives way to loose connective tissue. sh.hz.deep tells where on an outline this happens (at) and how deep the fat
// goes there (low). Returns true if it has drawn the point.
let hfLow=0,hfKeep=0;   // for the infiltrate of alopecia areata: the point lies in the fat, and in a fat cell that stays
// Most of the fat is nowhere near a follicle. That is settled for blocks of 160 um, and kept.
const hfBlock=new Float64Array(512*4).fill(NaN);
function hairClear(x,y,sh,sk){
  const i=floor(x/160),j=floor(y/160),o=((i&31)+(j&15)*32)*4,A=hfBlock,age=cellAge*4+gSex+2*gPl;
  if(A[o]!==i||A[o+1]!==j||A[o+2]!==age){
    const u=(i+0.5)*160,v=(j+0.5)*160,X=u/1000,Y=v/1000,dep=-sdf(sh,X,Y)*1000,s=sarc(sh,X,Y)*1000,tab=sh.hz[gSex];
    hairOn(sh,tab,X,Y,dep);A[o]=i;A[o+1]=j;A[o+2]=age;A[o+3]=hairRim(u,v,s,dep,sk,tab,Math.round(sarcR*1000-s))>300?1:0}   // (hairFat measures the pixel's own place next)
  return A[o+3]===1
}
function hairFat(x,y,px,dep,X,Y,sh,sk,ft){
  if(px<30&&hairClear(x,y,sh,sk))return false;
  const s=sarc(sh,X,Y)*1000,dR=Math.round(sarcR*1000-s),tab=sh.hz[gSex],q=(sarcR*4)|0,n=tab.length-1,fd=sstep(36,56,px),K=tab[mn(n,q)];hairOn(sh,tab,X,Y,dep);
  // From far off they take up a share of the fat, which falls with depth.
  const w=fd*HKFF[K]*sstep(760,0,dep-sk);
  if(px>36){hrE=mix(FLE,HCE,w);hrH=mix(FLH,HCH+0.16,w);hrY=w*HKFY[K]}
  const sick=!gPl&&pathOn('alopecia'),rim=px<56?hairRim(x,y,s,dep,sk,tab,dR):1e9;
  if(rim<(sick?150:1)){
    hfKeep=sick&&px<30&&rim<115&&hairFatCell(x,y,rim,sh,sk,tab,dR)>0?1:0;
    for(let i=0,seen=0;i<3;i++){const kind=tab[mn(n,mx(0,i?i>1?q+7:q-7:q))];if(!HKX[kind]||kind===seen)continue;
      seen=kind;gOrg='Skin';if(hairUnit(x,y,px,s,dep,0,sk,kind,fd,tab,dR,true))return true}
  }
  if(px>=30){
    if(w<=0)return false;
    wallLobule(x,y,px);oE=mix(oE,HCE,w);oH=mix(oH,HCH+0.16,w);oY+=w*HKFY[K];return true   // (mostly bulbs, darker than the rest)
  }
  if(rim>115||dep>sk+ft-160)return false;
  const by=hairFatCell(x,y,rim,sh,sk,tab,dR);
  if(by<0)return false;   // (a cell at the margin of the dermis: see wallCell)
  if(!by){gOrg='Skin';gLab='Connective tissue sheath';fibro(x,y,px,0.62,219);return true}
  gOrg='Subcutis';gLab='Adipose tissue';
  if(by===2)fat(x,y,px,rim);else fatLob(x,y,px,rim);
  fcS=0;return true
}
// Beside a follicle, rim um from its sheath: is this place in a fat cell (1), in one that has closed up to the sheath (2), in the sheath (0), or at the
// margin of the dermis (-1)? A cell whose middle would lie in the sheath is left out, and its neighbors take the room as they do beside a septum.
function hairFatCell(x,y,rim,sh,sk,tab,dR){
  if(rim<0)return 0;
  fatPatch(x,y);
  const side=hairFatSide(fcX,fcY,sh,sk,tab,dR);
  if(side<0)return -1;
  const own=fatLobuleAt(x,y),sb=vBS;if(sb<13.5)return 1;
  const ix=floor(x/84),iy=floor(y/84);let n=0,best=1e9,m=0;
  for(let j=iy-2;j<=iy+2;j++)for(let i=ix-2;i<=ix+2;i++){
    const o=((i&31)+(j&31)*32)*7,A=hfSite;
    if(A[o]!==i||A[o+1]!==j||A[o+6]!==cellAge||A[o+5]!==gSex+2*gPl){
      const h=hi(i,j,11),u=(i+0.5+((h&65535)/65536-0.5)*0.9)*84,v=(j+0.5+((h>>>16)/65536-0.5)*0.9)*84,b=fatLobule(u,v);
      A[o]=i;A[o+1]=j;A[o+2]=u;A[o+3]=v;const z=hairFatSide(u,v,sh,sk,tab,dR);A[o+4]=z<0?-1e9:vBS>20&&z?b:NaN;A[o+5]=gSex+2*gPl;A[o+6]=cellAge}
    if(A[o+4]!==own&&A[o+4]!==-1e9)continue;
    const d=(x-A[o+2])**2+(y-A[o+3])**2;hfList[n++]=o;if(d<best){best=d;m=o}}
  if(best>110*110)return 0;if(hfSite[m+4]===-1e9)return -1;
  const A=hfSite;fcPX=x;fcPY=y;fcS=5;fcI=A[m];fcJ=A[m+1];fcX=A[m+2];fcY=A[m+3];fcDx=x-fcX;fcDy=y-fcY;fcF=sqrt(best);
  let d=sb-13.5,sum=d<15?exp(-d/5)-0.049787:0;
  for(let i=0;i<n;i++){const o=hfList[i];if(o===m)continue;
    const u=x-A[o+2],v=y-A[o+3],b=(u*u+v*v-best)/(2*hyp(u-fcDx,v-fcDy));
    if(b<d)d=b;if(b<15)sum+=exp(-b/5)-0.049787}
  fcB=d;fcD=sum>0?mn(d,-5*Math.log(sum*1.052396)):d;return 2
}
const hfSite=new Float64Array(1024*7).fill(NaN),hfList=new Uint16Array(25);   // the middles of fat cells near follicles, and which of them stand
function hairFatSide(u,v,sh,sk,tab,dR){ // of the middle of a fat cell: -1 in the dermis, 0 in a sheath, 1 clear of both
  const X=u/1000,Y=v/1000,dep=-sdf(sh,X,Y)*1000+hqL;
  return dep<sk+260*(vnoise(u/900,v/900,203)-0.5)?-1:hairRim(u,v,sarc(sh,X,Y)*1000,dep,sk,tab,dR)<13?0:1
}
// A sweat gland keeps clear of the follicles.
function hairAway(cx,cy,sh,lim){
  const tab=sh.hz&&sh.hz[gSex];if(!tab)return true;
  const X=cx/1000,Y=cy/1000,keep=sarcR,s=sarc(sh,X,Y)*1000,dR=Math.round(sarcR*1000-s);sarcR=keep;hairOn(sh,tab,X,Y,0);hqL=0;return hairRim(cx,cy,s,-sdf(sh,X,Y)*1000,lim,tab,dR)>134
}
const HKFF=[0,0,0,0.145,0.038,0,0,0,0.052,0,0];   // the share of the fat just under the dermis that follicles take up, from far off (measured)
// How far (um) a place is from the sheath of the nearest long follicle, below zero inside it.
function hairRim(x,y,s,dep,lim,tab,dR){
  const M=HSM,q=((s+dR)*0.004)|0,n=tab.length-1;let best=1e9,seen=0;
  for(let i=0;i<3;i++){const kind=tab[mn(n,mx(0,i?i>1?q+7:q-7:q))];if(!HKA[kind]||kind===seen)continue;
    seen=kind;
    const P=HKP[kind],lam=tab.l[mn(n,mx(0,q))]/100,c=s-dep*HKTN[kind]*lam,W=360+0.12*dep,kb=floor((c+W)/P-0.32);
    for(let k=Math.ceil((c-W)/P-0.68);k<=kb;k++){
      const o=hairRec(k,kind,lim,tab,dR);if(o<0)continue;
      let ds=s-M[o+5],dq=dep;if(hqO&&M[o+35]){const X=x-M[o+36],Y=y-M[o+37];ds=X*M[o+38]+Y*M[o+39];dq=X*M[o+40]+Y*M[o+41]+hqL}ds*=M[o+12];
      const hc=M[o+7],hs=M[o+8],a=ds*hs+dq*hc,L=M[o+6];if(a>L+260||abs(ds*hc-dq*hs)>480)continue;
      if(a>M[o+31]+20)continue;
      const sick=kind===3&&!gPl&&k>=12632&&k<=12655&&pathOn('alopecia');if(sick&&areataFine(k)&&M[o+10]>0.5)continue;
      const t=mx(0,a/L),ar=abs(ds*hc-dq*hs-M[o+17]*t*t-hairWaver(a,M[o+32],k)),z=abs(M[o+15]+M[o+16]*a),S=HKS[kind]*M[o+27],R0=M[o+9]+HKI[kind]+HKT[kind],h=(L-a)/S;
      let d=0;
      if(h>97||M[o+14]){const R=h<240&&!M[o+14]&&M[o+31]>1e8?bulbRadius(h,R0):R0;d=R>z?ar-sqrt(R*R-z*z):hyp(ar,(z-R)/mx(0.03,abs(M[o+16])))}
      else{const b=1.5*R0;d=b*(hyp(hyp(ar,z)/b,(h-97)/117)-1)}
      d-=sick&&!M[o+14]&&h<330?66:10;if(d<best)best=d}}   // (around an inflamed bulb the fat gives way to the infiltrate)
  return best
}
// ----- a follicle at low power -----
// Beyond 12 um per pixel the cells are gone, but the shaft, the pale sheaths and the dark bulb of a coarse hair still show. Each layer is laid down by the
// share of the pixel that it covers. The whole eases into one tone, the mean of the section, as the layers blur, and then into the tissue around it.
function hairColumn(px,a,ar,h,ro,ri,rs,ro3,gP,rs0,fd){
  const fine=sstep(16,6,rs0),v=sstep(30,56,ro3)*det(px,20,40),fy=hkv(HKFY)*fuY;
  let E=HCE+0.066*fine,H=HCH+0.064*fine,Y=fy;
  if(v){
    const cs=line(ar,rs,px),ci=mx(cs,line(ar,ri,px)),bulb=fuT?0:sstep(172,150,h);
    let e=0.35,b=0.2,y=0;
    if(bulb){const p=fuT?0:line(ar,sqrt(mx(0,hairPapilla(h,ro3)**2-fuZ*fuZ)),px),k=1-p;
      e=mix(e,0.44*k+0.34*p,bulb);b=mix(b,0.5*k+0.1*p,bulb);y=bulb*k*hkv(HKM)*fuY*0.42*sstep(30,130,h)*sstep(1,0.3,ar/mx(1,ro))}
    if(bulb<1){const up=a<gP||fuT>1,k=1-bulb,iE=up?0.03+0.1*fuH:0.72,iH=up?0:0.1;
      e+=k*((ci-cs)*(iE-0.35)+cs*(0.5-0.35));b+=k*((ci-cs)*(iH-0.2)+cs*(0.055-0.2));y+=k*cs*hkv(HKY)*fuY}
    E=mix(E,e,v);H=mix(H,b,v);Y=mix(Y,y,v)
  }
  gLab='Hair follicle';oE+=mix(E,hrE,fd);oH+=mix(H,hrH,fd);oY+=mix(Y,hrY,fd)
}
// ----- resting follicles -----
// A resting (telogen) follicle has drawn up to the level of its muscle. Its hair ends in a pale club, held by a sleeve of dense pink keratin in a sac of
// the outer sheath. The inner sheath and the bulb are gone. Below the sac lie the small dark cells of the secondary germ and then the papilla, a round
// cluster of its own. A fibrous streamer runs on from there to where the bulb used to be.
function restSize(rs){return mx(0.55,mn(1,rs/30))}
let rsO=0,rsI=0,rsS=0,rsU=0,rsQ=1;   // the radii of the outer sheath, of the keratin and of the hair at a depth; um above the end of the club; the scale
function restShape(a,L,gP,rs0,ro0,IR){
  const q=rsQ=restSize(rs0),u=rsU=L-112*q-a,cl=1.34*rs0+2,sl=mix(IR,9*q+5*sstep(200,40,u),sstep(gP,gP+170,a)),v=36*q-u;
  rsS=u<=0?0:mix(rs0,cl,sstep(165*q,45*q,u))*(v>0?sqrt(1-(v/(36*q))**2):1);
  rsI=v>0?v<48*q?(cl+sl)*sqrt(1-(v/(48*q))**2):0:mix(rs0,cl,sstep(165*q,45*q,u))+sl;
  rsO=v>0?v<78*q?(cl+sl+27*q)*sqrt(1-(v/(78*q))**2):0:mix(ro0,cl+sl+27*q,sstep(330*q,90*q,u))
}
// What lies below the club: the germ and the papilla, each an ellipse. Returns 1 if it drew the point.
function restFoot(a,rho,px){
  const q=rsQ,r=hyp(rho,fuZ),v=-rsU,g=1-hyp(r/(22*q),(v-52*q)/(31*q)),p=1-hyp(r/(20*q),(v-97*q)/(15*q)),w=det(px,1.2,5);
  if(g<=0&&p<=0)return 0;
  let n=0;const germ=g>0,size=germ?6.7:6.2;
  if(w){
    voro(a,rho,size,0.55,germ?2804:2805);
    const cr=hyp(rho-vDy,abs(fuZ-fuM*vDx)),cv=v-vDx,b=mn(germ?2.75:2.3,cellInr(vI,vJ,size,0.55,germ?2804:2805)-0.1);
    if(1-hyp(cr/((germ?22:20)*q),(cv-(germ?52:97)*q)/((germ?31:15)*q))>(germ?0.13:0.16))n=nucl(vDx,vDy,b,b*(germ?0.78:0.7),1,0,px,germ?2.1:1.9,0.24)}
  gLab=germ?'Secondary hair germ':'Dermal papilla';
  oE+=germ?0.42:0.4;oH+=(germ?0.16:0.07)+mix(germ?0.42:0.3,n,w);return 1
}
function restStreamer(x,y,px,u,rho,len,rs0){
  if(u>len||px>=16)return false;
  const v=rho-6*sin(u/61)-3*sin(u/24+1),r=mix(17,8,sstep(0,len,u))*restSize(rs0)*sstep(-10,24,u)*sstep(len,len-90,u)*sqrt(mx(0,1-(fuZ/40)**2)),d=r-abs(v);
  if(d<0)return false;
  const w=det(px,1,6),t=sstep(0,5,d),e0=oE,h0=oH;
  fibro(x,y,px,0.72,219);
  oE=mix(oE,e0+0.44+0.13*w*speck(u/38,v/2.6),t);oH=mix(oH,h0+0.055+0.03*(1-w),t);gLab='Follicular streamer';
  if(w){voro(u,v,14,0.7,2806);if(h2(vI,vJ,2807)<0.5&&abs(v-vDy)<r-2.4)oH+=w*nucl(vDx,vDy,5.1,1.4,1,0,px,1.9,0.22)}
  return true
}
// ----- glands -----
// The lobes of a sebaceous gland beside a follicle that runs down the page: um down from its duct, um out from the sheath, half axes and tilt. The first of
// each is the neck, where the duct begins.
const SBL=[
  [10,64,50,50,0, 96,58,88,50,0.05, 70,144,66,50,-0.25, 186,112,96,58,0.18],
  [6,58,46,46,0, 118,62,116,52,0.06, 226,122,92,56,0.24],
  [12,64,56,54,0, -58,126,62,44,-0.55, 52,152,66,54,-0.1, 138,92,104,60,0.16],
  [20,66,66,56,0, 118,84,92,64,0.2],
  [8,60,50,48,0, 98,56,82,48,0, 22,148,60,50,-0.15, 116,152,78,54,0.08, 214,98,90,56,0.12, 204,198,72,50,0.3],
  [14,62,58,52,0, 104,122,84,56,0.45]].map(q=>{const r=[];for(let i=0;i<q.length;i+=5)r.push(q[i],q[i+1],q[i+2],q[i+3],cos(q[i+4]),sin(q[i+4]));return r});
// Large clusters on the face, small ones on the trunk and limbs.
function hairLobes(kind,h){const L=kind===10?[4,4,0,2]:kind===5?[4,0,2,4]:kind===3||kind===4||kind===8?[0,1,2,3,4,0]:[3,5,1,5];return L[floor(h*L.length)]}
// Do all the lobes of the follicle at (hpX, hpY) lie deeper than top um, where the skin may bend? G: the size of the gland; duct: um down to its duct; R: the
// radius of the sheath; c, s: its lean (s below zero: the lobes lie on the side that is nearer to the surface); D: 1 if they lie further along the skin than
// the hair, else -1.
function sebUnder(sh,n,b,G,duct,R,c,s,D,top){
  const q=SBL[n],tc=cos(0.8*(b-0.5)),ts=sin(0.8*(b-0.5)),x=-c*tc-s*ts,y=c*ts-s*tc;   // (x, y: the way up in the measure of the pattern)
  for(let i=0;i<q.length;i+=6){
    const p=(x*q[i+4]+y*q[i+5])*q[i+2],r=(y*q[i+4]-x*q[i+5])*q[i+3],h=hyp(p,r),P=p*q[i+2]/h,Q=r*q[i+3]/h,
      e=q[i]+P*q[i+4]-Q*q[i+5]-q[0],w=q[i+1]+P*q[i+5]+Q*q[i+4]-q[1],a=duct+20+G*(q[0]+e*tc-w*ts),o=R+14+G*(q[1]+e*ts+w*tc),
      d=D*(o*c-a*s)/1000,z=(a*c+o*s)/1000;
    if(-1000*sdf(sh,hpX+d*hpS+z*hpU,hpY+d*hpT+z*hpV)<top)return false}
  return true
}
// In the neck, how far (at size 1) a place lies from the nearest of the ways by which the lobes empty into it.
function sebNeck(q,u,v){let w=1e9;for(let i=6;i<q.length;i+=6)w=mn(w,segD(u,v,q[i],q[i+1],q[0],q[1]));return w}
// The seam between two lobes runs about straight between the two places where their outlines cross. For each two lobes of a pattern: the middle of that
// line and its direction, worked out when the pattern is first drawn.
const SBS=SBL.map(()=>null);
function sebSeams(n){
  const q=SBL[n],N=q.length/6,S=new Float64Array(N*N*4),at=(i,u,v)=>{const e=u-q[i],w=v-q[i+1];return ellIn(e*q[i+4]+w*q[i+5],w*q[i+4]-e*q[i+5],q[i+2],q[i+3])};
  for(let a=0;a<N;a++)for(let b=0;b<N;b++){
    if(a===b)continue;
    const i=mn(a,b)*6,j=mx(a,b)*6,P=[];let was=0;
    for(let k=0;k<=240;k++){
      const c=q[i+2]*cos(k*TAU/240),s=q[i+3]*sin(k*TAU/240),u=q[i]+c*q[i+4]-s*q[i+5],v=q[i+1]+c*q[i+5]+s*q[i+4],d=at(j,u,v);
      if(k&&d*was<0)P.push(u,v);was=d}
    const two=P.length>3,X=two?P[2]-P[0]:q[i+1]-q[j+1],Y=two?P[3]-P[1]:q[j]-q[i],l=hyp(X,Y)||1,o=(a*N+b)*4;
    S[o]=two?(P[0]+P[2])/2:(q[i]+q[j])/2;S[o+1]=two?(P[1]+P[3])/2:(q[i+1]+q[j+1])/2;S[o+2]=X/l;S[o+3]=Y/l}
  return SBS[n]=S
}
// How a gland is turned about its neck (fuA: 0.5, not at all; 1, its lower lobes away from the hair). They turn towards the hair only as far as they all stay
// clear of its sheath. On a short follicle, where they lie beside the bulb, they turn only away from it.
const SBT=[];
function sebTurn(kind,n,h){
  let b=SBT[n];if(b===undefined){b=0;while(b<0.5&&sebReach(n,b,0,-1)>6)b+=0.02;SBT[n]=b}
  if(HKL1[kind]<1000)b=0.5;
  return b+(1-b)*h
}
// How far (um, at size 1) the lobes of a pattern reach once the gland is turned about its neck: x um down the follicle and y um out from its sheath make
// the direction (a unit long). b: fuA of that follicle.
function sebReach(n,b,x=0,y=1){
  const q=SBL[n],c=cos(0.8*(b-0.5)),s=sin(0.8*(b-0.5)),u=x*c+y*s,v=y*c-x*s;let m=-1e3;   // (the same way in the measure of the pattern)
  for(let i=0;i<q.length;i+=6)m=mx(m,(q[i]-q[0])*u+(q[i+1]-q[1])*v+hyp((u*q[i+4]+v*q[i+5])*q[i+2],(v*q[i+4]-u*q[i+5])*q[i+3]));
  return m+q[0]*x+q[1]*y
}
// How fast the difference in depth between lobes m and n of the pattern q grows across their seam at (u, v): by 2 where their walls face each other, by less
// where they meet at an angle.
function sebApart(q,m,n,u,v){
  let e=u-q[m],w=v-q[m+1],p=(e*q[m+4]+w*q[m+5])/q[m+2]**2,r=(w*q[m+4]-e*q[m+5])/q[m+3]**2;const h=hyp(p,r)||1,x=(p*q[m+4]-r*q[m+5])/h,y=(p*q[m+5]+r*q[m+4])/h;
  e=u-q[n];w=v-q[n+1];p=(e*q[n+4]+w*q[n+5])/q[n+2]**2;r=(w*q[n+4]-e*q[n+5])/q[n+3]**2;const k=hyp(p,r)||1;
  return hyp(x-(p*q[n+4]-r*q[n+5])/k,y-(p*q[n+5]+r*q[n+4])/k)
}
// The gland now being drawn: its pattern (lbQ; null: none of these) and its seams, its size, its turn about the neck (cosine and sine), the radius of the
// sheath beside it, and its duct from the canal to the neck: the way it takes, its length (0: not in this plane), where it starts, its lumen and wall.
let lbQ=null,lbB=null,lbG=1,lbC=1,lbS=0,lbO=0,lbX=0,lbY=0,lbH=0,lbA=0,lbR=0,lbW=0,lbT=0;
// What lies at a place (u, v: um at size 1) of that gland. -1: nothing of it. -2: its duct. Otherwise a number for the border whose row of nuclei runs there:
// the outline of a lobe, or the seam between two. It also sets lbM and lbN (the lobe deepest in which the place lies, and the next), lbI, lbJ, lbK and lbL
// (how deep in these, in the third, and in the neck, or in the next lobe if this is the neck), lbP (from the seam with the next lobe), lbD (um below the border), lbU and lbV (um along the duct and to its side) and lbF (from its mouth).
let lbM=0,lbN=0,lbL=0,lbI=0,lbJ=0,lbK=0,lbD=0,lbP=0,lbU=0,lbV=0,lbF=0;
function sebSpot(u,v){
  const q=lbQ,G=lbG;let a=-1e3,b=-1e3,c=-1e3,m=0,n=0;
  for(let i=0;i<q.length;i+=6){
    const e=u-q[i],w=v-q[i+1],d=ellIn(e*q[i+4]+w*q[i+5],w*q[i+4]-e*q[i+5],q[i+2],q[i+3]);
    if(!i)lbL=d;
    if(d>a){c=b;b=a;n=m;a=d;m=i}else if(d>b){c=b;b=d;n=i}else if(d>c)c=d}
  lbM=m;lbN=n;lbI=a;lbJ=b;lbK=c;lbF=1e3;if(!m)lbL=b;
  if(lbH&&u<60){
    const e=u-q[0],w=v-q[1],y=20+G*(q[0]+e*lbC-w*lbS)+lbA,x=lbO+14+G*(q[1]+e*lbS+w*lbC)-lbR;
    lbU=(y*lbX+x*lbY)/lbH;lbV=(y*lbY-x*lbX)/lbH;lbF=hyp(lbV,mx(0,lbU-lbH+lbW));
    if(abs(lbV)<lbW+lbT&&lbU<lbH&&lbU>-20&&(lbF<lbW||a*G<6))return -2}
  if(a<=0)return -1;
  // The rim follows the seam where that is nearer than the outline of the lobe itself. In the neck, and near the mouth of the duct, there is none.
  const s=lbP=mn(a,(a-b)/mx(1,sebApart(q,m,n,u,v))),l=mx(0,10/G-abs(lbL-s));
  lbD=mx(mn(a,mx(lbL,s)+0.025*G*l*l)*G,24-lbF);
  return m*8+(lbD<a*G?n+1:0)
}
// Nucleus k of the row along the border that sebSpot gave the number key stands only where the whole of it finds room, clear of the corners where borders
// meet. Its middle follows from its number, so all of its points get the same answer. s: its place in the count; d: um below the border; n: how many
// nuclei go round the lobe, whose half axes are ru and rv; g: 1 or -1, the side of the seam on which its lobe lies.
function sebWhole(key,s,d,n,ru,rv,g){
  const q=lbQ,m=floor(key/48)*6,o=(m/6*(q.length/6)+(key-m*8-1)/6)*4,seam=key>m*8,back=(key-m*8-1)*8+m+1;let U,V,tu,tv;   // (tu, tv): the way the row runs
  // from a place beside the seam across to one that lies z um below it (the seam bends a little, away from its chord)
  const across=z=>{const k=sebSpot(U,V),w=(z-(k===key?lbD:k===back?-lbD:1e3))/lbG;U+=g*tv*w;V-=g*tu*w;return abs(w*lbG)<30};
  if(seam){
    tu=lbB[o+2];tv=lbB[o+3];U=lbB[o]+(s*6.9*tu+g*tv*d)/lbG;V=lbB[o+1]+(s*6.9*tv-g*tu*d)/lbG;
    if(!across(d)||!across(d))return false;
  }else{
    const e=(rv-ru)/(ru+rv)*0.5;let a=0;
    for(let i=0;i<5;i++)a=TAU*(s/n-0.5)-e*sin(2*a);
    const c=cos(a),z=sin(a),f=1-d*hyp(c/ru,z/rv),x=f*ru*c,y=f*rv*z,h=hyp(z/rv,c/ru);
    U=q[m]+(x*q[m+4]-y*q[m+5])/lbG;V=q[m+1]+(x*q[m+5]+y*q[m+4])/lbG;
    tu=(-z/rv*q[m+4]-c/ru*q[m+5])/h;tv=(-z/rv*q[m+5]+c/ru*q[m+4])/h;g=-1}
  const X=U,Y=V;
  for(let i=0;i<9;i++){
    const f=i<8?1:0,x=3.1*f*cos(i*TAU/8)/lbG,y=2.55*f*sin(i*TAU/8);U=X+x*tu+y/lbG*g*tv;V=Y+x*tv-y/lbG*g*tu;
    if(seam&&!across(d+y)||sebSpot(U,V)!==key||abs(lbD-d-y)>0.9)return false}
  return true
}
// Does the wall of the duct still run where the middle of one of its nuclei lies, p um along the duct and r to its side?
function sebWallRuns(p,r){
  const y=(p*lbX+r*lbY)/lbH-lbA,x=(p*lbY-r*lbX)/lbH+lbR,e=(y-20)/lbG-lbQ[0],w=(x-lbO-14)/lbG-lbQ[1];
  return sebSpot(lbQ[0]+e*lbC+w*lbS,lbQ[1]+w*lbC-e*lbS)===-2&&lbI*lbG<2.6
}
// a: um down from the duct; r: um from the axis of the follicle, whose sheath and canal have the radii ro and ri; G: its size; n: its pattern; duct: the
// plane follows the duct into the canal. Lobes that touch keep their own rows of small dark cells but open into one neck.
function sebGland(x,y,px,a,r,ro,ri,G,n,duct,fd){
  const q=SBL[n],e1=(a-20)/G-q[0],e2=(r-ro-14)/G-q[1];
  lbC=cos(0.8*(fuA-0.5));lbS=sin(0.8*(fuA-0.5));
  const u=q[0]+e1*lbC+e2*lbS,v=q[1]+e2*lbC-e1*lbS;   // (turned about its neck)
  if(u<-150||u>340||v>262||r<ro+3&&!duct)return false;
  lbQ=q;lbG=G;lbO=ro;lbH=0;
  if(duct){lbX=34+40*fuB+q[0]*G;lbY=ro+14+q[1]*G-ri;lbH=hyp(lbX,lbY);lbA=14+40*fuB;lbR=ri;lbW=mn(12,5+7*G);lbT=mn(13,6+7*G)}
  const key=sebSpot(u,v),e0=oE,h0=oH;
  if(key===-1){lbQ=null;return false}
  if(key===-2){
    gLab='Sebaceous duct';
    if(lbF<lbW)sebOil(x,y,px);else sebWall(lbU,lbV,px,lbW,lbT)
  }else{
    gLab='Sebaceous gland';
    const m=lbM,m2=lbN,d=lbD,d0=lbL,c=0.5*(lbI-lbK)*G,seam=lbP*G,
      e=u-q[m],w=v-q[m+1],p=e*q[m+4]+w*q[m+5],t=w*q[m+4]-e*q[m+5],into=m?sstep(-6,6,d0*G-seam):1,own=m?segD(u,v,q[m],q[m+1],q[0],q[1]):0,   // (into: whether the place is open to the neck, and so to the ways of the other lobes)
      way=mn((into?mix(own,mn(m?own:1e9,sebNeck(q,u,v)),into):own)*G,mx(0,lbF-7));
    let along=NaN,side=0;   // (the place along the seam, and on which side of it the lobe lies)
    // Where two borders meet, or a seam ends at the neck, the nuclei of the rim ask before they stand.
    const corner=d<8&&(mn(lbI*G,c)<21||abs(d0*G-seam)<23||lbF<50);
    if(key>m*8){
      const S=lbB=SBS[n]||sebSeams(n),o=(m/6*(q.length/6)+m2/6)*4,X=S[o+2],Y=S[o+3];
      along=((u-S[o])*X+(v-S[o+1])*Y)*G;side=(q[m2]-q[m])*-Y+(q[m2+1]-q[m+1])*X<0?-1:1}
    sbAsk=fuQ>=0&&x===gX;sebAcinus(x,y,px,p*G,t*G,q[m+2]*G,q[m+3]*G,d,way,true,false,along,corner?key:-1,side);sbAsk=false
  }
  lbQ=null;
  if(fd){oE=mix(oE,e0+hrE,fd);oH=mix(oH,h0+hrH,fd);oY+=fd*hrY}
  return true
}
