// ===== bowel: villi and crypts, no two alike =====
// t: um along the lining. g: um below its floor between the villi, z = -g the height above that floor.
// Crypts stand every 62 um. Some of them open between two villi, and from one such gap to the next it is two, three or four crypts, seldom one. So the villi
// differ in width, and each has a height, taper, lean and outline of its own. Some are cut so that their foot lies outside the section, or that they leave it
// and come back, and some share a trunk. Under them many crypts are cut obliquely or across.
// Every twelfth crypt is an anchor. It always opens, straight and at its exact place, and so do those that a lesion, a dome or a junction needs (o.fix).
// Whatever replaces part of the lining therefore starts and ends in an open crypt, as neighbours do that know nothing of each other.
const VC=62,VS=12*VC;
// How the villi follow each other from one anchor to the next: the crypts from gap to gap.
const vilSets=['3333','2343','4233','3432','3243','2433','4332','3324','3342','444','23232','32322','4224','2442','31332','33123','3333','2334'].map(p=>{
  let m=0,c=0;for(const n of p){m|=1<<c;c+=+n}return m});
let vilO=null,vilH=1;   // the bowel being drawn, and how tall its villi stand
let vilIll=0;   // 1 in an ileum with Crohn's disease, 2 in a duodenum with celiac disease. Over some stretches the villi are then blunted and the stroma is full of cells.
// How far a place lies inside such a stretch (um along the lining, negative outside it), and how severe the disease is there. Each stretch begins and ends at a
// crypt that always opens straight to the surface, so no villus stands across its border.
function illPast(t){return vilIll===1?ibdStretch(t):celPast(t)}
function illMuch(t){return vilIll===1?ibdVilli(t):celReach(t)}
let vilJ=1;   // the share of their height that villi reach here: less than 1 towards a junction with another tube (jt in the tube)
let tSc=1;   // above a folded surface: how far apart two points really are, for each micrometre between them along the surface they stand on
let vilKap=0;   // how fast that changes with the depth
function vilCurve(g){return g<-1?(tSc-1)/g:0}   // (g: the depth for which tSc was found, below the surface before celiac disease lifts it)
function vilScale(g){return g<-18?mx(0.3,1+vilKap*g*sstep(-18,-60,g)):1}
// ----- where the pattern has to be regular -----
// Once for each bowel: its fixed crypts (o.fix, by number), o.hold and, where it leaves the plane of section, o.tilt.
function gutPrep(o){
  const n=o.name,L=o.sh.L*1000,H=[],F=[];
  if(n==='Small intestine'||gPl===1&&n==='Duodenum'){
    // The lining of a loop closes on itself after a whole number of anchors.
    o.cs=VS*Math.round(L/VS)/L;o.wrap=L*o.cs;H.push(0,o.wrap)
  }else if(n==='Duodenum'){
    // The pylorus and the papilla, then the ends of the two adenomas and of the three stretches of celiac disease.
    H.push(8215,405077,5022.5*VC,5041*VC,5059.5*VC,1605*VC,1635*VC,1695*VC,1755*VC);   // (villi stand straight there; next to an adenoma none may lean across its edge)
    F.push(5022,5060,1605,1635,1695,1755,522,2412,4320,4923,5283,6120)
  }else if(n==='Ileum'){
    // Its outline begins and ends at the blind end of this section. The last few villi close up a little, so that there too a villus follows a whole gap.
    const c=Math.round(L/VC);o.wrap=c*VC;o.seam=o.wrap-L;H.push(0,o.wrap);F.push(c);
    o.bare=[];   // (no villus stands on a dome)
    for(let i=0;i<6;i++){const d=gutDomeAt(i,2,6882),a=Math.round((d[0]-31)/VC),b=Math.round((d[1]+31)/VC);F.push(a,b);o.bare.push(a,b)}
  }else if(n==='Rectum'){const e=4*156;H.push(e,Math.round(L/156)*156+e)}
  else if(n==='Transverse colon')H.push(0,L*o.cryptScale,49335-2145,49335+2145,4290,39468);   // (its ring closes there; the two carcinomas meet it at the others)
  else H.push(0,L);
  gutJoins(o,H,F);
  if(o.valve)for(const l of [o.valve.top,o.valve.bottom]){const t=o.muc===mucSmall?l.ti:l.tc;H.push(t);if(o.muc===mucSmall)F.push(3*Math.round((t-31)/186))}
  if(o.ob&&o.muc===mucSmall){
    // Between these two places its crypts and villi are cut at an angle (see mucSmallRows). Each lies midway between two crypts, on a floor where no villus stands.
    const b=o.ob,T=o.tilt=[];
    for(let j=1;j<=b.nL;j++){
      const on=b.LI[j]>b.l0,s=j/b.nL*b.Lo;
      if(on===b.LI[j-1]>b.l0)continue;
      // (On the side of a fold crypts and villi stand square to its surface. So far along the wall they reach back over the place where it begins to tilt.)
      vilBend(o,s);const u=(s+(on?1:-1)*(vbSlope>0===on?1100:330)*1.25*abs(vbSlope)/hyp(1,vbSlope))/VC-0.5;
      T.push(VC*((on?Math.ceil(u):floor(u))+0.5))}
    o.ends=T.concat(o.ends||[]);H.push(...T)}
  o.fix=F;o.hold=H
}
// Two tubes that meet end to end (J.ee) have almost the same outline round the join, so that now the one lumen is nearer and now the other. In the lining a single line on
// either wall divides them, where both are equally near. It is kept with the place of the join and serves both tubes: for each wall where it crosses the bowel at the surface
// (mm along it from the join), how that changes with the distance from the axis, and how far from the axis the surface lies. J.ew: on which side of the line the tube o is.
function endLine(o,J){
  const E=J.ee,at=(u,p)=>{const x=E[0]-E[3]*p+E[2]*u,y=E[1]+E[2]*p+E[3]*u;return sdf(o.sh,x,y)-sdf(J.sh,x,y)};
  let L=E.line;
  if(!L){
    L=[];
    for(const q of [-1,1]){
      let r=0;while(r<40&&sdf(o.sh,E[0]-E[3]*q*r,E[1]+E[2]*q*r)<0)r+=0.005;
      const s=at(-0.4,q*(r+0.25))<0,cross=g=>{let u=-0.4;while(u<0.4&&at(u,q*(r+g))<0===s)u+=0.002;return u},u=cross(0.02),k=(cross(0.48)-u)/0.46;
      L.push(u-0.02*k,k,r)}
    E.line=L}
  J.ew=at(0.4,L[2]+0.25)<0?1:-1
}
function endOwn(o,J,X,Y){
  if(!J.ew)endLine(o,J);
  const E=J.ee,L=E.line,x=X-E[0],y=Y-E[1],p=E[2]*y-E[3]*x,i=p<0?0:3,v=x*E[2]+y*E[3]-L[i]-L[i+1]*(abs(p)-L[i+2]);
  return J.ew>0?v>=0:v<0
}
// Where that line crosses the two walls of the tube o (J.at, um along its outline), and how far from the nearer of the two places s lies.
function endDist(o,J,s){
  const E=J.ee,W=1000*o.sh.L;let q=1e9;
  if(!J.at){if(!J.ew)endLine(o,J);J.at=[0,3].map(i=>{const p=(i?1:-1)*E.line[i+2],u=E.line[i];return 1000*sarc(o.sh,E[0]-E[3]*p+E[2]*u,E[1]+E[2]*p+E[3]*u)})}
  for(let i=0;i<2;i++){let d=s-J.at[i];if(d>W/2)d-=W;else if(d< -W/2)d+=W;if(abs(d)<abs(q))q=d}
  return q
}
// Inside a sharp turn the outer coats of the two limbs lie back to back. About the middle of the turn many places of the curved wall are equally near, closer together than the grid of the
// outline can tell. Depth (ltG) and place (ltU) are told there from the straight wall of either limb, and between the limbs as an angle about the middle (times 130 um: so far from it a
// nucleus keeps its length). ltW: how far they replace those of the outline. S: the middle (x, y); for either limb (a, b) where its straight wall meets the turn, the direction of that wall, the count there (n), its distance from the middle (r)
// and its direction from there (t); and the line halfway between the limbs: a point on it (mx, my), the direction across it (nx, ny) and, within the turn, its angle (t).
// Returns whether the point is on the side of the first limb, or of the second. ltQ: how far off that line it is, um.
let ltG=0,ltU=0,ltW=0,ltQ=0,ltS=null,ltE=0;
function turnR(S,t){return mix(S.a.r,S.b.r,c01((t-S.a.t)/(S.b.t-S.a.t)))}
function turnSide(S,X,Y,first){
  const A=S.a,B=S.b,u=(X-A.x)*A.c+(Y-A.y)*A.s,v=(X-B.x)*B.c+(Y-B.y)*B.s,L=first?A:B;
  ltS=S;ltE=first?-1:1;
  if(u>0&&v<0){
    const p=X-S.x,q=Y-S.y,t=atan2(q,p);
    ltQ=130*ltE*(t-S.t);ltW=1;ltU=L.n+130*(t-L.t);ltG=1000*(turnR(S,t)-hyp(p,q))
  }else{
    ltQ=1000*ltE*((X-S.mx)*S.nx+(Y-S.my)*S.ny);ltW=first?sstep(-2,-1.3,u):sstep(2.2,1.3,v);
    ltU=L.n+1000*(first?u:v);ltG=1000*((Y-L.y)*L.c-(X-L.x)*L.s)}
  return ltQ>=0
}
// The fibres of the two limbs meet along that line. No nucleus crosses it or lies within 48 um of the middle of the turn. In the muscle coat that is told of a nucleus by its place and depth,
// in the outer coat with the gate.
function turnMay(u,g){
  const S=ltS,L=ltE<0?S.a:S.b,w=u-L.n;
  if(w*ltE<0&&g<1000*L.r){const t=L.t+w/130;return 130*ltE*(t-S.t)>11&&1000*turnR(S,t)-g>48}
  return ltE*((1000*(L.x-S.mx)+w*L.c-g*L.s)*S.nx+(1000*(L.y-S.my)+w*L.s+g*L.c)*S.ny)>7
}
function turnGate(){const S=ltS,L=ltE<0?S.a:S.b;cgOn=1;cgA=ltE*(L.c*S.nx+L.s*S.ny);cgB=ltE*(L.c*S.ny-L.s*S.nx);cgR=ltQ-6.5}
// The crypts of the colon are counted from that line, so that it runs between two crypts on both sides. Kept for each wall: its place along the lining (t) and in the pattern (e: a
// whole number of pairs, so that the crypts of colitis end there too), which way the lining runs from there (d), where it is on the slide (x, y), the direction into this tube
// (a, b) and its slant (k). The lining may begin and end within reach of it. It is then counted as it is farther from the line.
// In the small bowel the pattern is shifted a little, so that the line runs up the middle of a gap between two villi, half way between the crypts on either side of it.
function gutJoins(o,H,F){
  for(const J of o.mrg||[])if(J.ee){
    if(o.muc===mucSmall){
      endDist(o,J,0);
      for(const a of J.at){
        const t=a*o.cs,m=mx(0,Math.round(t/VC-0.5)),e=VC*(m+0.5);
        (o.joins=o.joins||[]).push({t,e,leafy:true});(o.ends=o.ends||[]).push(e);F.push(m,m+1)}
      continue}
    if(!J.ew)endLine(o,J);
    const E=J.ee,L=E.line,w=J.ew,W=1000*o.sh.L;
    for(const i of [0,3]){
      const p=(i?1:-1)*L[i+2],u=L[i],s=v=>1000*sarc(o.sh,E[0]-E[3]*p+E[2]*(u+w*v),E[1]+E[2]*p+E[3]*(u+w*v)),near=(q)=>q-W*Math.round(q/W),
        d=near(s(0.3)-s(0.2))>0?1:-1,f=s(1.25),t=(f-d*1250+near(s(0.2)-200*d-f+1250*d))*o.cs;
      (o.joins=o.joins||[]).push({t,e:156*Math.round(t/156),d,c:0,x:1000*(E[0]-E[3]*p+E[2]*u),y:1000*(E[1]+E[2]*p+E[3]*u),a:E[2]*w,b:E[3]*w,k:L[i+1]*w})}}
  // Round the mouth of the appendix the line between the two walls halves the corner. c: how fast the place along the lining changes with the difference between the distances
  // from the two lumens (measured on the slide, as is the place of the line).
  const c=o.name==='Ascending colon'?[138484,138528,1,0.7,136012,136032,-1,0.62]:o.name==='Appendix'?[82142,82134,-1,0.73,5275,5304,1,0.65]:[];
  for(let i=0;i<c.length;i+=4)(o.joins=o.joins||[]).push({t:c[i],e:c[i+1],d:c[i+2],c:c[i+3],x:0,y:0,a:0,b:0,k:0});
  for(const j of o.joins||[])H.push(j.t)
}
// The place along the pattern near such a line, for a point at t and g um deep. m: by how much it is nearer to this tube than to the other, where they share a corner.
// Leaves the place of the line, if its crypts are within reach, or 0.
let gjE=0;
function gutJoin(o,t,g,x,y,m){
  gjE=0;
  const W=1000*o.sh.L*o.cs;
  for(let i=0;i<o.joins.length;i++){
    const j=o.joins[i];let q=t-j.t;if(q>W/2)q-=W;else if(q<-W/2)q+=W;
    if(abs(q)>1300)continue;
    if(j.leafy)return j.t+q+(j.e-j.t)*sstep(1100,100,abs(q));
    if(j.c&&m>1400)break;
    const v=mx(0.01,j.c?m*j.c:(x-j.x)*j.a+(y-j.y)*j.b-j.k*g);   // (um into this tube)
    if(v<160)gjE=j.e;
    return mix(j.e+j.d*v,j.t+q,sstep(j.c?30:100,j.c?900:1100,v))}
  return t
}
// Where the lining passes from one way of drawing to another: the nearest such place, or 0 if none is within reach.
function gutEnd(t,reach){const T=vilO.ends;if(T)for(let i=0;i<T.length;i++)if(abs(t-T[i])<reach)return T[i];return 0}
// Distance along an outline is told by its nearest point, and beside a corner of its polyline that is one and the same for a whole wedge. Out in the lumen, as
// far off as the tip of a villus, the count then moves in steps. Here each point of the grid is placed by the normals to the outline, which turn smoothly from
// corner to corner (see cvAlong). Returns how sharply the outline bends, every quarter of a millimetre (per um, above 0 where the lumen is on the inner side):
// that far the places along it draw together with every um out into the lumen.
function smoothCount(sh){
  const P=sh.poly,C=sh.cum,n=P.length/2,T=new Float64Array(2*n),{x0,y0,h,nx,ny,d,cs,sn,band,L}=sh;
  for(let i=0;i<n;i++){
    const a=(i+n-1)%n,b=(i+1)%n,ux=P[2*i]-P[2*a],uy=P[2*i+1]-P[2*a+1],vx=P[2*b]-P[2*i],vy=P[2*b+1]-P[2*i+1],u=hyp(ux,uy)||1,v=hyp(vx,vy)||1,
      x=ux/u+vx/v,y=uy/u+vy/v,l=hyp(x,y)||1;
    T[2*i]=x/l;T[2*i+1]=y/l}
  // (only as far as the folds and villi reach, and the crypts on the other side)
  for(let k=0,j=0;j<ny;j++)for(let q=0;q<nx;q++,k++){
    const e=d[k];
    if(e>0.6||e< -2.9||abs(e)>=band-1e-4)continue;
    const X=x0+q*h,Y=y0+j*h,c=cs[k],w=sn[k];
    let s=atan2(w,c)/TAU*L;if(s<0)s+=L;
    let i=mn(n-1,floor(s/L*n));
    while(C[i]>s)i--;
    while(i<n-1&&C[i+1]<=s)i++;
    let r=i+1<n?i+1:0,a=(X-P[2*i])*T[2*i]+(Y-P[2*i+1])*T[2*i+1],b=(X-P[2*r])*T[2*r]+(Y-P[2*r+1])*T[2*r+1],m=0;
    for(;m<8;m++){
      if(a<0){r=i;b=a;i=i?i-1:n-1;a=(X-P[2*i])*T[2*i]+(Y-P[2*i+1])*T[2*i+1]}
      else if(b>0){i=r;a=b;r=i+1<n?i+1:0;b=(X-P[2*r])*T[2*r]+(Y-P[2*r+1])*T[2*r+1]}
      else break}
    if(m===8||a-b<1e-9)continue;
    let z=(C[i]+(C[i+1]-C[i])*a/(a-b)-s)/L;z-=Math.round(z);z*=TAU;
    const g=1-z*z/2;   // (a turn by a small angle)
    cs[k]=c*g-w*z;sn[k]=w*g+c*z}
  const N=Math.ceil(L*4),K=new Float32Array(N),X=(P[2]+P[0])/2-T[1]*0.3,Y=(P[3]+P[1])/2+T[0]*0.3,side=sdf(sh,X,Y)<0?1:-1,
    dir=s=>{s-=L*floor(s/L);let i=mn(n-1,floor(s/L*n));while(C[i]>s)i--;while(i<n-1&&C[i+1]<=s)i++;
      const f=(s-C[i])/(C[i+1]-C[i]),r=i+1<n?i+1:0;return atan2(mix(T[2*i+1],T[2*r+1],f),mix(T[2*i],T[2*r],f))};
  for(let i=0;i<N;i++){const s=(i+0.5)*L/N;K[i]=side*wrapA(dir(s+0.45)-dir(s-0.45))/900}
  return K
}
// o.hold: places (um along the lining) where its pattern meets that of another tissue, or its own beginning. The sway of the crypts and the lean of the villi
// die out towards them.
let ghS=-1,ghA=0,ghB=0;   // (the free stretch round the last place asked about, and its bowel)
function gutHold(o,t,reach){
  if(o.seed===ghS&&t>ghA&&t<ghB)return 1;
  const h=o.hold;let k=1,a=-1e9,b=1e9;
  for(let i=0;i<h.length;i++){
    const d=abs(t-h[i]);if(d<reach)k=mn(k,sstep(0,reach,d));
    if(h[i]<=t)a=mx(a,h[i]);else b=mn(b,h[i])}
  ghS=o.seed;ghA=a+1100;ghB=b-1100;
  return k
}
// What changes slowly along the lining is worked out every 20 um and read between: how free the pattern is there (see gutHold), how far the crypts are shifted along
// the lining and how they lean towards their base, how uneven the surface is, how far the base stands above its usual depth, and how thick the muscularis mucosae.
const GWN=256,gwK=new Float64Array(GWN).fill(NaN),gwV=new Float64Array(GWN*12);
let gwHold=0,gwShift=0,gwLean=0,gwLift=0,gwRidge=0,gwThick=0;
function gutWave(o,t){
  const n=floor(t/20),k=(n+o.seed*31)&(GWN-1),i=k*12,V=gwV,key=n*8192+o.seed;
  if(gwK[k]!==key){gwK[k]=key;gutNode(o,n*20,i);gutNode(o,n*20+20,i+6)}
  const f=t/20-n;
  gwHold=V[i]+f*(V[i+6]-V[i]);gwShift=V[i+1]+f*(V[i+7]-V[i+1]);gwLean=V[i+2]+f*(V[i+8]-V[i+2]);
  gwLift=V[i+3]+f*(V[i+9]-V[i+3]);gwRidge=V[i+4]+f*(V[i+10]-V[i+4]);gwThick=V[i+5]+f*(V[i+11]-V[i+5])
}
function gutNode(o,t,i){
  const y=o.seed*0.618,h=gutHold(o,t,900),V=gwV;
  V[i]=h;V[i+1]=h*62*(vnoise(t/830,y,1960)-0.5);V[i+2]=h*(vnoise(t/1430,y,1961)-0.5);
  V[i+3]=o.muc===mucSmall?0:h*(20*(vnoise(t/340,y,1967)-0.5)+13*(vnoise(t/136,y,1967)-0.5));
  V[i+4]=h*(13*vnoise(t/520,y,1964)+5*vnoise(t/170,y,1965));V[i+5]=1+h*(0.5*vnoise(t/340,y,1963)-0.32)
}
// Neighbouring crypts lean and bend together, stand closer in one place and wider apart in another. Returns how far (um) the lining at t is shifted along
// itself at the depth g. deep: the depth of its base.
function gutSway(o,t,g,deep){
  gutWave(o,t);
  if(!gwHold)return 0;
  const w=g>0?sstep(0,deep,g):0;
  return w?gwShift+w*(mn(150,deep*0.27)*gwLean+gwHold*mn(24,deep*0.08)*(vnoiseK(59,t/410,g/(0.45*deep)+o.seed*0.618,1962)-0.5)):gwShift
}
// How thick the muscularis mucosae is here, and how far its outer border lies above the nominal one.
function gutMM(o,t,w){gutWave(o,t);return w*gwThick}
// The depth in a mucosa of even thickness (tm) that belongs to the depth g here. Its base lies at tm, and further down the two agree again.
function gutDepth(o,t,g,tm){
  gutWave(o,t);
  // The surface of the colon and of the stomach is not quite even either.
  if(gwLift&&g<300&&g>-700)g+=gwLift*(g<0?sstep(-700,-120,g):sstep(300,0,g));
  if(g<=0)return g;
  const r=gwRidge;
  return g<tm-r?g*tm/(tm-r):g+r*sstep(tm+260,tm-r,g)
}
// ----- crypts -----
const CYN=512,CYF=8,cryK=new Float64Array(CYN).fill(-1),cryR=new Float64Array(CYN*CYF);
const vmK=new Float64Array(64).fill(-1),vmM=new Int32Array(64),vmF=new Int32Array(64);
// Which of the twelve crypts from an anchor on open between villi: a bit for each.
function vilMask(S){
  const o=vilO,key=(S+16)*8192+o.seed,k=(S*5+o.seed)&63;
  if(vmK[k]!==key){
    let f=1;const x=o.fix;
    if(x)for(let i=0;i<x.length;i++){const p=x[i]-12*S;if(p>=0&&p<12)f|=1<<p}
    vmK[k]=key;vmF[k]=f;vmM[k]=vilSets[hi(S,o.seed,1950)%vilSets.length]|f}
  return k
}
function vilGap(c){const S=floor(c/12);return vmM[vilMask(S)]>>(c-12*S)&1}
function vilFixed(c){const S=floor(c/12);return vmF[vilMask(S)]>>(c-12*S)&1}
// The crypt c: its axis, the radius of its lumen, where its lumen begins (far up if it opens) and ends, how far up it has Paneth cells; and for one that
// leaves the section and comes back, where the second profile begins and ends. The depths are for a mucosa 300 um thick.
function cryptOf(c){
  const o=vilO,key=(c+64)*8192+o.seed,k=(c*7+o.seed*3)&(CYN-1),i=k*CYF,R=cryR;
  if(cryK[k]===key)return i;
  cryK[k]=key;
  if(vilFixed(c)){R[i]=c*VC;R[i+1]=4.2;R[i+2]=-1e3;R[i+3]=225.8;R[i+4]=49;R[i+5]=R[i+6]=0;return i}
  const s=o.seed,a=h2(c,s,1970),b=h2(c,s,1971),d=h2(c,s,1972),q=h2(c,s,1973),e=h2(c,s,1974);
  R[i]=c*VC+7*(a-0.5);R[i+1]=1.6+2.9*b;R[i+4]=24+38*e;R[i+5]=R[i+6]=0;
  let end=227-26*d*d,top=-1e3;
  if(!vilGap(c)){
    if(q<0.09)top=1e3;   // (it lies beside the section)
    else if(q<0.52)top=55+66*e;
    else if(q<0.73)top=end-6-62*e;
    else if(q<0.86){end=118+52*a;top=mx(54,end-5-52*e);R[i+4]=-1e3}
    else{top=54+9*a;R[i+5]=top+70+26*e;R[i+6]=end;end=top+3+15*b}}
  R[i+2]=top;R[i+3]=end;return i
}
// The nearest crypt to a point: how far outside its lumen the point lies. The lumen is a little wider in one place than in another.
let cyI=0,cyC=0,cyX=0,cyTop=0,cyEnd=0,cyLong=0;   // (cyLong: the depth of its base at its own axis, by which its cells are counted)
// On a lip of the ileocecal valve the mucosa thickens from that of the ileum to that of the colon. A crypt there is as long as the mucosa is deep at its own axis, t um
// along the lining: its cells are counted along that length. lipD: 1 or -1 there, as the count runs, and 0 elsewhere; lipT: where the margin lies.
let lipD=0,lipT=0,lipA=0,lipB=0;
function gutLip(t,tm){return lipD?mix(lipA,lipB,sstep(-820,820,lipD*(t-lipT))):tm}
// Where the bowel shares its wall with another tube its mucosa is thinner or thicker (o.mrg in the tube). How deep it is at the axis of the crypt c, um.
function gutThin(o,c){
  const small=o.muc===mucSmall,G=small?VC:CO,L=o.thin||(o.thin=new Float32Array(Math.ceil(o.sh.L*1000/G)+80));
  if(c<0||c>=L.length)return o.tm;
  if(!L[c]){
    const P=o.sh.poly,C=o.sh.cum,n=P.length/2;let s=(small?c:c+0.5)*G/o.cs,i=0,k=n-1,v=o.tm;if(o.sK&&s>o.sK[0])s+=o.sK[1];
    while(i<k){const m=(i+k+1)>>1;if(C[m]*1000<=s)i=m;else k=m-1}
    const e=(i+1)%n,x=P[2*e]-P[2*i],y=P[2*e+1]-P[2*i+1],l=hyp(x,y)||1,u=s/1000-C[i],A=P[2*i]+x/l*u,B=P[2*i+1]+y/l*u,q=sdf(o.sh,A-y/l*0.17,B+x/l*0.17)>0?1:-1;
    for(let h=0;h<2;h++){   // (told well down the crypt: its length depends on the thickness, so once more)
      const d=0.00065*v*q,X=A-y/l*d,Y=B+x/l*d;v=o.tm;
      for(const J of o.mrg||[]){
        if(J.bx&&(X<J.bx[0]||Y<J.bx[1]||X>J.bx[2]||Y>J.bx[3]))continue;
        if(J.pyl){v=300+700*sstep(-1.5,2.5,pylorusBack(X,Y));continue}
        const b=sdf(J.sh,X,Y)*1000,a=abs(b-sdf(o.sh,X,Y)*1000),lim=(J.sh.band-0.1)*1000,far=sstep(lim,lim-600,b);
        if(b<lim)v=J.mt?mix(v,J.tm,sstep(J.mt,0,a)*far):mix(v,J.tm,(o.mrgW===undefined?0.5:o.mrgW)*sstep(o.mrgL||2500,0,a)*far)}}
    L[c]=v}
  return L[c]
}
let vilDeep=0;   // how much deeper than 300 um the mucosa is here: towards a junction with another tube the crypts are longer or shorter
function cryptNear(t,g,edge){
  const m=floor(t/VC),R=cryR;let dl=1e9;
  for(let c=m;c<=m+1;c++){
    if(edge&&(c*VC-edge)*(t-edge)<0)continue;   // (none beyond the free margin of a lip)
    const i=cryptOf(c),x=t-R[i],r=R[i+1];let top=R[i+2],end=R[i+3];
    if(top>500)continue;
    let long=end;if(vilDeep){const own=!vilIll&&!lipD;if(own)long+=gutThin(vilO,c)-300;end+=vilIll===2?celRise(c*VC):gutLip(c*VC,300+vilDeep)-300;top=mn(top,end-4);if(!own)long=end}   // (in celiac disease and on the valve each crypt has a length of its own)
    let d=hyp(x,mx(0,mx(top-g,g-end)))-r;if(vilFine)d-=0.24*r*sin(g/16.3+2.1*c);
    if(R[i+5]&&!vilDeep){const d2=hyp(x,mx(0,mx(R[i+5]-g,g-R[i+6])))-r;if(d2<d){d=d2;top=R[i+5];long=end=R[i+6]}}
    if(d<dl){dl=d;cyI=i;cyC=c;cyX=x;cyTop=top;cyEnd=end;cyLong=long}}
  return dl
}
// The cells of an open crypt, a whole number from the shoulder on one side round the base to that on the other. a, b: where these begin (um below the floor).
function cryptOpenQ(g,x,k,end,a,b){
  const l=end-a+10*PI,m=end-b+10*PI,q=g>=end?atan2(x,g-end)*20:(x>0?1:-1)*(end-g+10*PI);
  return 6.6*((q+l)/(l+m)*Math.round((l+m+2*(cyLong-end))/6.6)+k*148)
}
// ----- villi -----
// Between two gaps lie one or two bodies: a villus, two that share a trunk, one cut free of its foot, or the stump of one with its upper part above it.
// A gap has a middle line that leans and bends, much as its neighbours do. The two walls of a body keep their distances from the lines on either side of it,
// so that neighbours never touch. All of this is worked out once and kept.
const VLN=128,VHD=38,VBD=42,VLF=VHD+2*VBD,vilK=new Float64Array(VLN).fill(-1),vilR=new Float64Array(VLN*VLF);
// The head of a record. 0, 1: where the gaps begin; 2 to 5: lean and bend of their lines; 6: kind (0 one villus, 1 a cleft between two, 2 a stump, where the
// villus leaves the section, and a piece above it, where it comes back, 4 none); 7: number of the first crypt, 8 of the last; 9: height of the middle of the round end of the cleft, or between
// stump and piece; 10: place of the cleft; 11: its share of the way between the gaps; 12: its half-width. From 14 and from 24 the two feet (see vilFoot).
// 13: the share of goblet cells. 34, 35: slope and shift of the cleft at its round end. 36: how severe the disease is there. 37: how sharply the wall bends, in steps.
// A body. 0: height; 1: where its taper ends; 2: middle of its round end; 3 to 8 the left wall: line, share of the way between the gaps, distance from the
// line, taper, two phases; 9 to 14 the right wall; 15, 16: the lines at the round end; 17: slope of the axis there; 18, 19: distances from the lines there;
// 20: how the width follows a bend of the wall; 21: middle of the round lower end, or -1; 22 to 26 the same as 15 to 19 there; 27, 28: cells of either row;
// 29: lacteal, half its width; 30, 31: from where to where; 32: a seed; 33: height of its lowest point; 34, 35: how strongly and how closely its outline ripples;
// 36 to 39: the heights at which either wall meets the round end above it and, in turn, the one below; 40, 41: where the taper of either wall begins.
let wlX=0,wlS=0,wrX=0,wrS=0,wlL=0,wrL=0;   // both walls of a body at a height: distance from the line, slope; the lines
function vilLines(k,z){   // where the lines of the two gaps run at the height z, and how steeply
  const R=vilR,d=z>20?z-20:0,f=d*d/(d+70),e=d*(d+140)/((d+70)*(d+70)),u=f/vilH;
  vlA=R[k+2]*f+4*R[k+3]*u*(1-u);vlB=R[k+4]*f+4*R[k+5]*u*(1-u);
  vlP=e*(R[k+2]+4*R[k+3]*(1-2*u)/vilH);vlQ=e*(R[k+4]+4*R[k+5]*(1-2*u)/vilH)
}
let vlA=0,vlB=0,vlP=0,vlQ=0;
// The walls of a body are asked about at almost every point. For the closer views (vilFine) they are worked out once, every 8 um up its height. From farther off
// their ripple is finer than a pixel and is left out.
const VWN=136,vwT=new Float32Array(VLN*2*VWN*6),vwK=new Uint8Array(VLN*2);
let vilFine=true;
function vilWall(k,m,z){
  if(!vilFine){vilWalls(k,m,z,1,false);return}
  const T=vwT,b=k/VLF*2+(m>k+VHD?1:0),o=b*VWN*6;
  if(!vwK[b]){
    vwK[b]=1;
    for(let i=0,q=o;i<VWN;i++,q+=6){vilWalls(k,m,i*8,1,true);T[q]=wlL-vilR[k];T[q+1]=wlX;T[q+2]=wlS;T[q+3]=wrL-vilR[k];T[q+4]=wrX;T[q+5]=wrS}}
  const u=mn(z,1074)*0.125,i=u|0,f=u-i,q=o+i*6,g=1-f,x=vilR[k];
  wlL=x+T[q]*g+T[q+6]*f;wlX=T[q+1]*g+T[q+7]*f;wlS=T[q+2]*g+T[q+8]*f;
  wrL=x+T[q+3]*g+T[q+9]*f;wrX=T[q+4]*g+T[q+10]*f;wrS=T[q+5]*g+T[q+11]*f
}
function vilWalls(k,m,z,j,fine){
  const R=vilR;vilLines(k,z);
  const lo=R[m+40]*j,ro=R[m+41]*j,to=mx(lo+4,R[m+1]*j),tr=mx(ro+4,R[m+1]*j),e=c01((z-lo)/(to-lo)),E=e*e*(3-2*e),E1=e>0&&e<1?6*e*(1-e)/(to-lo):0,
    r=c01((z-ro)/(tr-ro)),Q=r*r*(3-2*r),Q1=r>0&&r<1?6*r*(1-r)/(tr-ro):0,wl=R[m+4],wr=R[m+10];
  wlL=R[m+3]+mix(vlA,vlB,wl);wrL=R[m+9]+mix(vlA,vlB,wr);
  wlX=R[m+5]+R[m+6]*E;wrX=R[m+11]+R[m+12]*Q;
  wlS=mix(vlP,vlQ,wl)+R[m+6]*E1;wrS=mix(vlP,vlQ,wr)-R[m+12]*Q1;
  if(fine){
    const b=R[m+21],w=R[m+34]*(b<0?sstep(24,84,z):sstep(b,b+50,z))*sstep(4,60,R[m+2]*j-z);
    if(!w)return;
    const f=R[m+35],p=z*f/15.1,q=z*f/27.3,a=p+R[m+7],b1=q+R[m+8],c=p+R[m+13],d=q+R[m+14];
    wlX+=w*(1.9*sin(a)+1.7*sin(b1));wlS+=w*f*(0.126*cos(a)+0.062*cos(b1));
    wrX+=w*(1.9*sin(c)+1.7*sin(d));wrS-=w*f*(0.126*cos(c)+0.062*cos(d))}
}
// The foot of a wall, a um from the axis of the crypt that opens beside it (its lumen r wide): a hollow, then the floor, then the shoulder of the crypt.
// Where the gap is narrow the two arcs run straight into each other, and neither turns by a full quarter. i: where its measures are kept: radius of the
// hollow, height of its middle, depth of the middle of the shoulder, cosine, sine and the angle itself by which both turn, distance of the middle of the hollow
// from the axis, length of the floor, cells of the shoulder, radius of the lumen.
function vilFeet(i,a,r,k){   // (k: 1, falling to 0 where the villi are short: their gaps widen, so that a floor is left between them)
  const R=vilR;a=mx(a,mix(r+28,a,k));
  const A=a-r,h=A>=42?18:mix(mx(4,mn(18,A-24)),18,k),s=24+h,c=A>=s?0:1-A/s,n=sqrt(1-c*c),p=Math.acos(c);
  R[i]=h;R[i+1]=h*n;R[i+2]=24*n;R[i+3]=c;R[i+4]=n;R[i+5]=p;R[i+6]=a-h;R[i+7]=mx(0,A-s);R[i+8]=mx(1,Math.round(p*6/PI));R[i+9]=r
}
const vilTmp=VLN*VLF-VLF;   // (the last record is kept for feet that change from point to point)
function vilSlot(c){
  let a=c;while(!vilGap(a))a--;
  const o=vilO,key=(((a+64)*8192+o.seed)*2+(vilH>o.height-1?1:0))*2+vilIll,n0=((a*5+floor(a/132)*37+o.seed)&(VLN-1))%(VLN-1),k=n0*VLF;
  if(vilK[n0]===key)return k;
  vilK[n0]=key;vwK[2*n0]=vwK[2*n0+1]=0;vilNew(k,a,o);return k
}
function vilLine(i,c,o){
  const t=c*VC,y=o.seed*0.618,w=gutHold(o,t,1100);
  vilR[i]=w*(0.40*(vnoise(t/2300,y,1952)-0.5)+0.24*(vnoise(t/690,y,1953)-0.5)+0.06*(h2(c,o.seed,1954)-0.5));
  vilR[i+1]=w*40*(vnoise(t/1500,y,1955)-0.5)
}
// Where the villi are short their pattern stays simple: none is cut free of its foot there.
function vilPlain(o,a,b){
  const L=o.low||(o.low=vilLow(o));
  for(let c=a;c<=b;c++)if(L[c]<1)return true;
  return false
}
function vilBare(o,a,b){
  const d=o.bare;
  if(d)for(let i=0;i<d.length;i+=2)if(a>=d[i]&&b<=d[i+1])return true;
  return false
}
// For each crypt along the wall, the share of their height that villi keep there (jt in the tube): 1, or just less where they soon begin to shorten.
function vilLow(o){
  const L=new Float32Array(Math.ceil(o.sh.L*1000/VC)+80).fill(1);
  if(!o.mrg)return L;
  const P=o.sh.poly,C=o.sh.cum,n=P.length/2;let was=-1,had=1;
  for(let i=0;i<n;i++){
    const j=(i+1)%n,l=C[i+1]-C[i],m=Math.ceil(l/0.06);
    for(let q=0;q<m;q++){
      const X=P[2*i]+(P[2*j]-P[2*i])*q/m,Y=P[2*i+1]+(P[2*j+1]-P[2*i+1])*q/m;let v=1;
      for(const J of o.mrg){
        if(J.ee||J.bx&&(X<J.bx[0]||Y<J.bx[1]||X>J.bx[2]||Y>J.bx[3]))continue;
        const lim=(J.sh.band-0.1)*1000,to=J.j1||mn(6800,lim-700),d=sdf(J.sh,X,Y)*1000;
        if(d<to+500)v=mn(v,mn(0.9999,o.valve?1:sstep(J.j0||900,to,d)))}
      const s=(C[i]+l*q/m)*1000,c=(o.sK?sKs(o.sK,s):s)*(o.cs||1)/VC;
      for(let k=Math.ceil(was);k<=c;k++)if(k>=0&&k<L.length)L[k]=was<0?v:mix(had,v,(k-was)/(c-was||1));
      was=c;had=v}}
  return L
}
function vilShare(o,t){
  const L=o.low||(o.low=vilLow(o)),u=t/VC,i=floor(u);
  return i<0||i>L.length-2?1:mix(L[i],L[i+1],u-i)
}
// How sharply the folded wall bends at t (per um, above 0 in a valley, where the villi draw together towards their tips). In a tight valley they are shorter.
let vbSlope=0,vbRoom=0;   // (how steeply the fold rises there, and how much room there is beyond it)
function vilFold(o,s,r){   // how high the fold stands at s (r: the same place as its outline is counted)
  const h=foldRoom(o,r,o.fA,0,o.tight>0);
  return h*(0.5+0.5*sin(TAU*s/o.fP+2.4*vn1pd(s/o.fP*0.5,o.fN/2,o.seed)))
}
function vilBend(o,t){
  const s=t/o.cs,r=o.sK&&s>o.sK[0]?s+o.sK[1]:s;let k=o.bend?foldBend(o,r):0;vbSlope=0;vbRoom=1e4;
  if(o.fA&&o.sh.poly){
    const f=vilFold(o,s,r),a=vilFold(o,s-120,r-120),b=vilFold(o,s+120,r+120),e=(b-a)/240;
    vbSlope=e;vbRoom=1000*(CLV+o.clr[mx(0,mn(o.clr.length-1,floor(r/(o.sh.L*1000)*o.clr.length)))])-f;
    k=k/mx(0.4,1-f*k)+(a+b-2*f)/14400/(1+e*e)**1.5}
  return k
}
function vilNew(k,a,o){
  const R=vilR,s=o.seed,z=i=>h2(a*16+i,s,1951),h=vilH;
  let b=a+1;while(!vilGap(b))b++;
  const n=b-a,T0=R[k]=cryR[cryptOf(a)],T1=R[k+1]=cryR[cryptOf(b)],r0=cryR[cryptOf(a)+1],r1=cryR[cryptOf(b)+1],W=T1-T0,
    ill=R[k+36]=vilIll?illMuch((T0+T1)/2):0,flat=vilIll===2?sstep(0.58,0.93,ill):0,simple=n<2||h<150||ill>0.12||vilPlain(o,a,b),v=z(0);
  vilLine(k+2,a,o);vilLine(k+4,b,o);
  let kind=n<2||vilBare(o,a,b)||z(14)<0.76*flat?4:simple?0:n===2?(v<0.04?2:0):n===3?(v<0.05?2:v<0.125?1:0):(v<0.05?2:v<0.38?1:0);
  R[k+7]=a;R[k+8]=b;R[k+9]=0;R[k+13]=0.62+0.86*z(1);
  let al=n===2?17.5+10*z(2):kind===1?21+(n===3?8:20)*z(2):n===3?24+25*z(2):28+27*z(2),
    ar=n===2?17.5+10*z(3):kind===1?21+(n===3?8:20)*z(3):n===3?24+25*z(3):28+27*z(3);
  if(n===4&&kind!==1&&z(4)<0.5){const e=9*z(5);al+=e;ar+=9-e}
  if(ill){R[k+13]*=1-(vilIll===2?0.42:0.72)*ill;al=mix(al,17+0.35*(al-17),ill);ar=mix(ar,17+0.35*(ar-17),ill)}   // (broad and short, with few goblet cells)
  // As tall as the villi of this bowel are, unless a bend of the wall or the space in front of it leaves less room (and in celiac disease they begin higher up).
  const bend=vilBend(o,(T0+T1)/2);R[k+37]=Math.round(bend*4e4);
  const free=mn(mn(0.5/mx(1e-4,bend),vbRoom-40),o.vil-6-(vilIll===2?celRise((T0+T1)/2):0)),
    tall=(vilIll===2&&ill?mix(h,550,sstep(0,0.3,ill)):h)*(0.665+0.345*z(6))*(vilIll===2&&ill?mix(1-0.42*ill,0.2,flat):1-ill*(0.62+0.22*z(12)))*(1+0.24*(vnoise(a*VC/1700,s*0.618,1956)-0.5)),
    H=mn(free,mx(tall,ill?(W-al-ar)/2+26:0)),room=W-al-ar-63,
    most=mn(n===2?4:n===3?14:25,room/2),fan=kind===1?9:n===2?7:n===3?20:23;
  if(free<(W-al-ar)/2+30)kind=4;
  let el=mn(most,most-fan*z(7)),er=mn(most,most-fan*z(8));
  if(ill){el=mn(el,0.05*H);er=mn(er,0.05*H)}   // (a short one hardly tapers)
  const m=k+VHD,M=m+VBD,ph=i=>TAU*z(i),
    body=(i,H,lo,l,r,seed)=>{
      R[i]=H;R[i+3]=l[0];R[i+4]=l[1];R[i+5]=l[2];R[i+6]=l[3];R[i+7]=ph(seed);R[i+8]=ph(seed+1);
      R[i+9]=r[0];R[i+10]=r[1];R[i+11]=r[2];R[i+12]=r[3];R[i+13]=ph(seed+2);R[i+14]=ph(seed+3);
      R[i+1]=H*0.8;R[i+2]=H;R[i+40]=l[4]||20;R[i+41]=r[4]||20;R[i+21]=lo<0?-1:lo+30;R[i+33]=lo<0?0:lo;
      R[i+34]=0.25+0.8*h2(a*16+seed,s,1959);R[i+35]=0.7+0.6*h2(a*16+seed,s,1960);
      const w=r[0]-l[0];R[i+20]=0.5*(w-0.35*(w-l[2]-r[2]));
      // Its round end: as wide as the body is there.
      let y=H-40,g=0;
      for(let q=0;q<5;q++){R[i+2]=y;vilWalls(k,i,y,1,false);g=(wrL-wrX-wlL-wlX)/2;y=H-g/hyp(1,(wlS+wrS)/2)}
      R[i+2]=y;vilWalls(k,i,y,1,false);R[i+15]=wlL;R[i+16]=wrL;R[i+17]=(wlS+wrS)/2;R[i+18]=wlX;R[i+19]=wrX;
      if(lo>=0){
        for(let q=0,u=lo+30;q<5;q++){R[i+21]=u;vilWalls(k,i,u,1,false);g=(wrL-wrX-wlL-wlX)/2;u=lo+g/hyp(1,(wlS+wrS)/2);R[i+21]=u}
        vilWalls(k,i,R[i+21],1,false);R[i+22]=wlL;R[i+23]=wrL;R[i+24]=(wlS+wrS)/2;R[i+25]=wlX;R[i+26]=wrX}
      // The place on the wall beside the last nucleus of the round end: the count of the cells goes on from there.
      for(let e=0;e<(lo<0?1:2);e++){
        const f=i+15+7*e,q=hyp(1,R[f+2]),w=(R[f+1]-R[f+4]-R[f]-R[f+3])/2/q-17,x=(R[f]+R[f+1]+R[f+3]-R[f+4])/2,Y=R[i+2+19*e];
        vV=-1e3;
        for(let u=0;u<2;u++){
          const v=u?w:-w,Z=Y-v*R[f+2]/q;
          vilWalls(k,i,Z,1,true);vilSides(i,x+v/q,Z,1);R[i+36+2*e+u]=u?viQ:viP}}
      // The lacteal is wide in some villi, a slit in others, and in many the section passes beside it.
      const q=h2(i&1?a:a+7919,s*4+(i-k>VHD?1:0),1957),g0=(R[i+16]-R[i+19]-R[i+15]-R[i+18])/2-23,long=y-mx(0,R[i+21]);
      R[i+29]=long<70||g0<9?0:q<0.34?0:q<0.8?2.2+7*(q-0.34):mn(g0-9.5,5.5+52*(q-0.8));
      R[i+30]=(lo<0?19:lo+34)+50*mx(0,q-0.5);R[i+31]=y-8-44*h2(a,seed,1958);R[i+32]=a*2+(i-k>VHD?1:0)};
  const L=[T0,0,al,el],Q=[T1,1,ar,er];
  if(kind===1){
    // The two halves share the breadth unequally, and one of them is often shorter.
    const f=0.5+0.16*(z(9)-0.5),x=T0+al+f*(W-al-ar),w=6+4*z(10),up=mx(46,H*(0.22+0.50*z(11))),d=[x,(x-T0)/W,w,5*z(12),up+w+10],
      B=mx(up+90,H*(0.78+0.30*z(13)));
    const u=mx(0,(mn(f,1-f)*(W-al-ar)-w-68)*0.4);   // (each half keeps room for a core)
    if(H<up+110||mn(f,1-f)*(W-al-ar)-w<62)kind=0;
    else{
      L[3]=mn(L[3],u);Q[3]=mn(Q[3],u);d[3]=mn(d[3],0.6*u);
      R[k+9]=up+w;R[k+10]=x;R[k+11]=d[1];R[k+12]=w;
      vilLines(k,up+w);R[k+34]=mix(vlP,vlQ,d[1]);R[k+35]=mix(vlA,vlB,d[1]);
      body(m,H,-1,L,d,3);body(M,mn(o.vil-6,B),-1,d,Q,8);
      R[m+30]=mx(R[m+30],up+2*w+18);R[M+30]=mx(R[M+30],up+2*w+34)}}
  if(kind===2){
    const l=44+H*0.46*z(9)*z(9),wide=W-al-ar-L[3]-Q[3]+8,u=mn(l+20+46*z(10),H-wide);
    if(u<l+18)kind=0;
    else{R[k+9]=(l+u)/2;body(m,l,-1,L,Q,3);body(M,H,u,L,Q,8)}}
  if(kind===0)body(m,H,-1,L,Q,3);
  R[k+6]=kind;
  vilFeet(k+14,al,r0,1);vilFeet(k+24,ar,r1,1);
  // A whole number of cells from the tip down to the shoulder of the crypt, or round the end of a cleft to its middle.
  for(let i=m;i<=(kind===1||kind===2?M:m)&&kind<4;i+=VBD){
    const r=(R[i+16]-R[i+19]-R[i+15]-R[i+18])/2/hyp(1,R[i+17]);
    for(let e=0;e<2;e++){
      const f=k+14+10*e,y=R[i+36+e],tip=(r-14)*PI/2;let l;
      if(R[i+21]>=0){const q=(R[i+23]-R[i+26]-R[i+22]-R[i+25])/2/hyp(1,R[i+24]);l=tip+y-R[i+38+e]+(q-14)*PI/2}
      else if(kind===1&&e===(i===m?1:0))l=tip+y-vilCleftTop(k,e)+(R[k+12]+17)*PI/2;
      else l=tip+y-R[f+1]+(R[f]+17)*R[f+5]+R[f+7];
      R[i+27+e]=mx(1,Math.round(l/6.4))}}
}
// The place of a point in the villus or on the floor. vD: um below the surface (negative in the lumen). vZone: what is nearest: 0 the side or the round end
// of a villus, 1 the hollow at its foot, 2 the floor, 3 the shoulder of a crypt, 4 the wall of that crypt, 5 the round end of a cleft, 6 the round lower end of
// a profile. vRec is the record, vnBody the body in it (-1: none), vnSide the side of it (0 left, 1 right), vnMid um from the middle between its walls.
let vD=0,vZone=0,vRec=0,vnBody=0,vnSide=0,vnMid=0,vFoot=0;
// For the row of cells. The round end: its radius, the place along its axis and across it, the height of its middle. The side: the height of the place on the wall
// beside the point, and where the wall begins below the round end. An arc: the place about its middle, and how far from the crypt that lies.
let vR=0,vV=0,vW=0,vHigh=0,vWall=0,vTop=0,vX=0,vnY=0,vE=0;
let veS=0,veA=0,veF=0,veH=0,veQ=1;   // the slope of its axis at the round end, the place of its middle; the measures of the two feet, how far they are those of tall villi
let vlN=0,vlK=-1,vlS=-1;   // the record found last, its key and its bowel: the next point mostly lies in the same
function vilAt(t,g,edge){
  const z=-g,o=vilO,R=vilR,j=vilJ,sg=vilScale(g),own=2*o.seed+vilIll;
  let k=vlN*VLF;
  if(vlS!==own||vilK[vlN]!==vlK||abs(t-R[k])>400)k=vilSlot(floor((z>20?t-vilShift(o,t,z):t)/VC));
  else if(z>20&&j===1&&!edge&&R[k+6]===0){
    // Most points lie in the same single villus as the last one, or in one of the gaps beside it. Its walls tell.
    const m=k+VHD;
    vilWall(k,m,z);
    if(t>=wlL&&t<wrL){
      vRec=k;vnBody=m;veQ=1;veF=k+14;veH=k+24;vFoot=0;vV=-1e3;vHigh=R[m+2];
      if(z>vHigh-34&&vilTip(k,m,t,z,sg))return;
      vilSides(m,t,z,sg);return}}
  // The line of a gap decides to which side of it a point belongs.
  for(let i=0;i<8;i++){
    if(z>20)vilLines(k,z);else vlA=vlB=0;
    if(t<R[k]+vlA)k=vilSlot(R[k+7]-1);
    else if(t>=R[k+1]+vlB)k=vilSlot(R[k+8]);
    else break}
  vlN=k/VLF;vlK=vilK[vlN];vlS=own;
  const kind=R[k+6];let m=k+VHD;
  vRec=k;
  if(kind===4||vilEnds(k,edge)){vilFloor(t,g,k,edge);return}
  if(kind===2&&z>R[k+9]||kind===1&&t>R[k+10]+(z>20?mix(vlA,vlB,R[k+11]):0))m+=VBD;
  const low=R[m+21];
  if(low>=0&&z<=0){vilFloor(t,g,k,0);return}
  vnBody=m;veF=k+14;veH=k+24;veQ=1;
  if(j<1){veQ=sstep(0.25,0.9,j);vilFeet(vilTmp,R[m+5],R[k+23],veQ);vilFeet(vilTmp+10,R[m+11],R[k+33],veQ);veF=vilTmp;veH=vilTmp+10}
  const f=veF,h=veH,tall=mx(R[f+1],R[h+1]);
  vFoot=0;
  // Its round end, where that can be near.
  if(j<1||z>R[m+2]-34||R[m+2]<tall){if(vilTip(k,m,t,z,sg)&&(vHigh>=tall||z>=tall))return}
  else{vV=-1e3;vHigh=R[m+2]}
  if(low>=0||z>=tall){
    if(low>=0&&z<low+34){   // the round lower end of a profile
      const s1=R[m+24],n1=hyp(1,s1),s2=sg===1?1:mx(0.3,1+(sg-1)*low/z);let a=R[m+25],b=R[m+26];
      if(s2!==1){a=mx(5,a+(s2-1)*R[m+20]);b=mx(5,b+(s2-1)*R[m+20])}
      const x1=(t-(R[m+22]+R[m+23])/2)*sg-(a-b)/2*sg/s2,Z1=z-low,v1=(x1*s1+Z1)/n1,w1=(x1-Z1*s1)/n1;
      if(v1<0){vE=((R[m+23]-R[m+22])*s2-a-b)/2/n1;vZone=6;vnSide=w1<0?0:1;vD=vE-hyp(w1,v1);vnMid=w1;vX=abs(w1);vnY=-v1;return}}
    if(j<1){
      vilWalls(k,m,z,j,true);
      wlX=mx(wlX,mix(R[f+9]+28,wlX,veQ));wrX=mx(wrX,mix(R[h+9]+28,wrX,veQ))
    }else vilWall(k,m,z);
    vilSides(m,t,z,sg);
    if(kind===1&&z<R[k+9]+30){
      // Below the cleft the two halves are one trunk. The side towards the cleft ends in its round end.
      const side=m===k+VHD?1:0,q=R[k+34],p=1/hyp(1,q),X=(t-R[k+10]-R[k+35])*sg,Z=z-R[k+9],v=(X*q+Z)*p,w=(X-Z*q)*p;
      if(v<0){
        const e=hyp(w,v)-R[k+12],d=side?viL:viR;
        if(e<d){vnSide=side;vZone=5;vD=e;vX=abs(w);vnY=-v}
        else{vnSide=1-side;vD=d;vWall=side?viP:viQ}}}
    return}
  // At its foot, and below it: whichever of the two feet is nearer.
  const el=t-R[k],er=R[k+1]-t,y=vHigh,at=y<tall?veA:0,dl=vilFootAt(f,el,g,y,vR,at-R[k]),zl=vZone,xl=vX,yl=vnY,ql=vE,dr=vilFootAt(h,er,g,y,vR,R[k+1]-at);
  vnMid=(el-er)/2;
  if(dl<dr){vnSide=0;vD=dl;vZone=zl;vX=xl;vnY=yl;vE=ql;vFoot=f}else{vnSide=1;vD=dr;vFoot=h}
  vWall=z;
  if(kind===1){   // (a cleft may reach down so far that its end is nearer than the foot)
    const q=R[k+34],p=1/hyp(1,q),X=t-R[k+10]-R[k+35],Z=z-R[k+9],v=(X*q+Z)*p,w=(X-Z*q)*p,e=hyp(w,v)-R[k+12];
    if(e<vD){vZone=5;vnSide=m===k+VHD?1:0;vD=e;vX=abs(w);vnY=-v}}
}
// The nearer of the two walls that vilWall or vilWalls has just found. Leaves the depth below either, and the height of the place beside the point on either.
let viL=0,viR=0,viP=0,viQ=0;
function vilSides(m,t,z,sg){
  let a=wlX,b=wrX;
  if(sg!==1){const f=(sg-1)*vilR[m+20];a=mx(5,a+f);b=mx(5,b+f)}
  const ul=(t-wlL)*sg-a,ur=(wrL-t)*sg-b,p=1/(1+wlS*wlS),q=1/(1+wrS*wrS);
  viL=ul*sqrt(p);viR=ur*sqrt(q);viP=z+ul*wlS*p;viQ=z-ur*wrS*q;
  if(vV>-30&&vV<=0){const f=sstep(-30,0,vV);viL=mix(viL,vR+vW,f);viR=mix(viR,vR-vW,f)}   // (just below its round end a villus passes into that without a step)
  vnMid=(ul-ur)/2;vZone=0;
  if(viL<viR){vnSide=0;vD=viL;vWall=viP}else{vnSide=1;vD=viR;vWall=viQ}
}
// Is the point nearest to the round end? Leaves its place there.
function vilTip(k,m,t,z,sg){
  vilEnd(k,m,vilKap);
  const n=1/hyp(1,veS),x=(t-veA)*sg,Z=z-vHigh,w=(x-Z*veS)*n;
  vV=(x*veS+Z)*n;vW=w;
  if(vV<=0)return false;
  vnSide=w<0?0:1;vD=vR-hyp(w,vV);vZone=0;vnMid=w;return true
}
// The round end of a body: its radius, the height and place of its middle, the slope of the axis there. On a bend of the wall (kap) it is wider or narrower.
function vilEnd(k,m,kap){
  const R=vilR,j=vilJ;let y=R[m+2],la=R[m+15],lb=R[m+16],s=R[m+17],a=R[m+18],b=R[m+19];
  if(j<1){
    const p=R[veF+9]+28,q=R[veH+9]+28;
    y=mx(0,R[m]*j-34);
    for(let i=0;i<3;i++){
      vilWalls(k,m,mx(0,y),j,false);a=mx(wlX,mix(p,wlX,veQ));b=mx(wrX,mix(q,wrX,veQ));
      s=(wlS+wrS)/2;la=wlL;lb=wrL;y=R[m]*j-(lb-b-la-a)/2/hyp(1,s)}}
  const c=kap&&y>18?mx(0.3,1-kap*y*sstep(18,60,y)):1;
  if(c!==1){a=mx(5,a+(c-1)*R[m+20]);b=mx(5,b+(c-1)*R[m+20])}
  veS=s;veA=(la+lb)/2+(a-b)/2/c;vHigh=y;vR=((lb-la)*c-a-b)/2/hyp(1,s)
}
// How far the lines of the gaps have moved at this height, as a first guess at which gap is which.
function vilShift(o,t,z){
  const y=o.seed*0.618,d=z-20;
  return gutHold(o,t,1100)*(0.40*(vnoiseK(55,t/2300,y,1952)-0.5)+0.24*(vnoiseK(56,t/690,y,1953)-0.5))*d*d/(d+70)
}
// Below one foot: the depth under the hollow, the floor or the shoulder. i: its measures, c: um from the axis of the crypt. y, r: middle and radius of the round
// end of the villus, at: how far from the crypt that lies. Of a villus shorter than its hollow is deep only the top of the round end is left.
function vilFootAt(i,c,g,y,r,at){
  const R=vilR,h=R[i],H=R[i+1],flat=R[i+3]===0,Y=g+H;let e=R[i+6],o=0;
  if(y<H){const u=mx(1,sqrt(mx(0,(r+h)*(r+h)-(H-y)*(H-y))));e=at-u;o=(H-y)/u}
  const X=c-e;
  vX=X;vnY=Y;vE=e;
  if(X>0){
    if(o&&Y<X*o&&c<=at){vZone=0;return r-hyp(c-at,mx(0,-g-y))}
    if(Y<0){vZone=0;return X-h}
    if(flat||Y*R[i+3]<=X*R[i+4]){vZone=1;return hyp(X,Y)-h}}
  const a=R[i+9]+24-c,b=R[i+2]-g;
  if(a<=0&&(flat||o)){vZone=2;return g}
  if(b<=0){vZone=4;return a<=0?mn(c-R[i+9],hyp(X,Y)-h):c-R[i+9]}
  if(a<=0){vZone=1;return hyp(X,Y)-h}
  vZone=3;vX=a;vnY=b;
  return 24-hyp(a,b)
}
// The floor where no villus stands: between two crypts that open side by side, or up to a margin (edge).
// vX and vnY then count um from either shoulder.
function vilEnds(k,edge){return !!edge&&(vilR[k]-edge)*(vilR[k+1]-edge)<0}   // does the lining end between these two gaps?
function vilFloor(t,g,k,edge){
  const R=vilR;let el=t-R[k],er=R[k+1]-t;edge=vilEnds(k,edge)?edge:0;
  if(edge){if(t<edge)er=1e4+edge-t;else el=1e4+t-edge}   // (beyond its end there is no crypt)
  const l=el<er,c=l?el:er,r0=R[k+23],r1=R[k+33],a=(l?r0:r1)+24-c,b=24-g;
  vnSide=l?0:1;vnBody=-1;vFoot=0;vnMid=0;
  if(a<=0){vZone=2;vD=g;vX=el-r0-24;vnY=er-r1-24;if(edge){if(l)vnY=edge-t;else vX=t-edge}}
  else if(b<=0){vZone=4;vD=24-a}
  else{vZone=3;vX=a;vnY=b;vD=24-hyp(a,b)}
}
// ----- the row of cells -----
// Where the wall on this side of a cleft (e: 1 of the left half, 0 of the right) runs into its round end: the place beside the last nucleus there.
function vilCleftTop(k,e){return vilR[k+9]+(e?1:-1)*vilR[k+12]*vilR[k+34]/hyp(1,vilR[k+34])}
let vfC=0,vfD=0,vfX=0,vfW=0,vfHalf=0,vfTight=false;   // the cell, counted from the shoulder up; depth along its axis, distance beside it, its width, half of it at that depth; does it stand in the hollow, narrow at its free end
// Each cell has a straight axis of its own. The row runs from the tip down the side, round the hollow and over the floor to the shoulder, or round the end of a
// cleft or of a profile to its middle. Returns false for the part of a cell at the tip of a villus that shortens.
function vilCell(){
  const R=vilR,k=vRec,m=vnBody;
  vilEnd(k,m,vilKap);
  const r=vR,half=mx(6,r-14),y=vHigh,free=R[m+21]>=0,cleft=R[k+6]===1&&vnSide===(m===k+VHD?1:0),i=vnSide?veH:veF;
  vTop=vilJ<1?y+(vnSide?-1:1)*r*veS/hyp(1,veS):R[m+36+vnSide];   // (where the wall begins on this side, below the round end)
  let rad=R[i],to=R[i+1],turn=R[i+5],fl=R[i+7],tip=PI/2,a0=0,sign=1;
  if(cleft){rad=R[k+12];to=vilCleftTop(k,vnSide);turn=PI/2;fl=0}
  else if(free){rad=vZone===6?vE:(R[m+23]-R[m+26]-R[m+22]-R[m+25])/2/hyp(1,R[m+24]);to=R[m+38+vnSide];turn=PI/2;fl=0;sign=-1}
  else if(y<to){   // (the hollow then lies closer in: see vilFootAt)
    const u=sqrt(mx(0,(r+rad)*(r+rad)-(to-y)*(to-y)));tip=atan2(u,to-y);a0=PI/2-tip;fl=mx(0,(vnSide?R[k+1]-veA:veA-R[k])-mx(1,u)-R[i+9]-24)}
  const ar=sign>0?rad+17:mx(6,rad-14),q1=half*tip+(a0?0:mx(0,vTop-to)),q2=q1+ar*mx(0,turn-a0),L=q2+fl,n=vilJ<1?0:R[m+27+vnSide],w=n?L/n:6.4,
    q=vZone===2?q2-vX:vZone===0?vV>0||a0?half*atan2(abs(vW),vV):half*PI/2+vTop-vWall:q1+(atan2(vnY,vX)-a0)*ar;
  vfC=mx(0,floor((L-q)/w));vfW=w;vfHalf=w/2;
  const c=L-(vfC+0.5)*w;   // the middle of the cell on the row, and how its axis stands there
  vfTight=c>=q1&&c<q2&&sign>0;vfD=vD;vfX=q-c;
  if(c<half*tip&&vZone===0){const a=c/half,s=sin(a),b=cos(a),x=abs(vW);vfD=r-x*s-vV*b;vfX=x*b-vV*s;vfHalf*=(r-vfD)/half}
  else if(c>=q1&&c<q2&&vZone!==0&&vZone!==2){const a=a0+(c-q1)/ar,s=sin(a),b=cos(a),e=vX*b+vnY*s;vfD=sign*(e-rad);vfX=vnY*b-vX*s;vfHalf*=e/ar}
  return n?true:c>0.36*w
}
// The shoulder of a crypt whose lining turns by less than a quarter (a: the angle, n: its cells).
function vilShoulder(a,n){
  const r=hyp(vX,vnY),s=n/a,t=atan2(vnY,vX)*s,i=t<n-1?floor(t):n-1,w=(t-i-0.5)/s;
  shD=24-r;shA=24-r*cos(w);shF=r*sin(w);shC=i;shHalf=0.5/s
}
// ----- the core -----
// Capillaries lie under the epithelium on either side, and in many villi the section runs along the lacteal. Returns how far (um) the nearest of them is, or -1
// once it has drawn one. e: um inside the basal border of the epithelium, u: from the middle of the core. px 0 asks at the middle of a cell.
function vilVessel(e,u,g,m,px){
  const R=vilR,H=R[m]*vilJ,B=R[m+33],k=R[m+32];
  if(H-B<=90)return 1e9;
  const a=g/37+k,lac=mn(R[m+29],e+abs(u)-9.5),shift=-1.28*sin(a),radius=lac*(1+0.17*sin(2.1*a));
  const gap=lac>1.5?hyp(u-shift,mx(0,mx(R[m+30]+g,-g-R[m+31]*vilJ)))-radius:1e9;
  if(px<5.5&&e<21&&vZone!==5){
    const i=Math.round(g/58),j=2*k+(u<0?1:0),q=hi(i,j,1953),z=i*58+((q&255)-128)*0.065,l=1+(q>>>8&255)/18;
    if(z+l< -B-(B?24:0)&&z-l>51-H){
      const v=g-z,w=27-e-16.7-(q>>>16&255)/100-((q>>>24)/765-0.166)*v,d=hyp(w,mx(0,abs(v)-l))-4.48-0.31*sin(v/4+(q&31));
      if(!px)return mn(gap,d);
      if(d<0){
        const f=det(px,1.35,5.5),r=mn(1,-d/0.95);
        if(f>0.5)gLab='Villus capillary';
        oE+=mix(0.3,0.43-0.31*r,f);
        const cell=Math.round(v/9),b=hi(cell,q,1954);
        if(abs(cell)*9<=l+0.5&&b>>>24<182)oR+=f*1.32*redFree(w,v-9*cell+((b&255)-128)*0.006,px,2.76,b);
        oH+=mix(0.096,0.03+(l>8?nucl((q&1?w:-w)-3.43,v,0.95,4.6,1,0,px,1.9,0.2):0),f);
        return -1}}}
  if(gap<0&&px){
    gLab='Lacteal';oE+=0.04;
    const j=Math.round(g/97),c=hi(j,k,1957),z=j*97+((c&255)-128)/6;
    if(z< -R[m+30]-10&&z>10-R[m+31])oH+=nucl((c&256?u-shift:shift-u)-radius+1.1,g-z,0.94,4.9,1,0,px,1.8,0.28)*det(px,1.5,5)}
  return gap
}
// Room for a cell of the lamina propria: um from its middle to the nearest epithelium, vessel or muscle.
function vilRoom(t,g,tm,edge){
  let f=tm-gutMM(vilO,t,38)-1-g;
  if(g<62){
    vilAt(t,g,edge);f=mn(f,vD-23);
    if(g<10&&vnBody>=0&&f>0)f=mn(f,vilVessel(vD-23,vnMid,g,vnBody,0))}
  if(g>4)f=mn(f,cryptNear(t,g,edge)-23.2);
  return f
}
// The same for the cell (i, j) of the lamina propria, or -1 where none stands. Every point of it asks, so the answer is kept: it follows from the cell, from the
// villus and from how sharply the wall bends there, in steps.
const LPN=2048,lpI=new Int32Array(LPN),lpJ=new Int32Array(LPN),lpA=new Int32Array(LPN).fill(-1),lpB=new Int32Array(LPN),lpV=new Float64Array(LPN);
function vilSeat(i,j,a,b,c,G,tm,edge,ill){
  const n=(i*31+j*877+a)&(LPN-1);
  const keep=!edge&&(!vilDeep||vilIll===2)&&vilJ===1;
  if(keep&&lpA[n]===a&&lpB[n]===b&&lpI[n]===i&&lpJ[n]===j)return lpV[n];
  let v=-1;
  if(ill?h2(i,j,9709)<mix(0.5,0.72+0.5*vnoise(c/95,G/80,9708),sstep(0,0.3,illMuch(c))):h2(i,j,133)<0.60+0.26*vnoise(c/270,G/210,1975)){
    const deep=vilDeep;
    if(vilIll===2){vilDeep=celRise(c);tm=300+vilDeep}   // (the mucosa is as deep as it is at the middle of the cell)
    v=mn(vilRoom(c,G,tm,edge),ill?illInr(i,j):cellInr(i,j,10.6,0.59,132));vilDeep=deep;
    if(edge)v=mn(v,c<edge?edge-c:c-edge);   // (it must fit on its side of the ileocecal junction)
    if(vilIll)v=mn(v,ill?illPast(c):-illPast(c))}   // (and on its side of the border of a diseased stretch, where the infiltrate has cells of its own)
  if(keep){lpI[n]=i;lpJ[n]=j;lpA[n]=a;lpB[n]=b;lpV[n]=v}
  return v
}
// The cells of an infiltrate stand closer than the native ones. Many of those of celiac disease are plasma cells, which need more room.
function illInr(i,j){return vilIll===1?cellInr(i,j,8.8,0.64,9710):cellInr(i,j,10,0.52,8537)}
function illCells(t,g){if(vilIll===1)voro(t,g,8.8,0.64,9710);else voro(t,g,10,0.52,8537)}
function vilLamina(x,y,px,t,g,tm,edge){
  const ill=vilIll&&illPast(t)>=0?1:0,much=ill?illMuch(t):0;
  oE+=secDetail?0.3+0.166*speck(x*0.05-y*0.06,y*0.27+x*0.21)*secDetail:0.3;
  const w=det(px,1.35,5.5);let n=0;
  if(w){
    // Over a bend of the wall each villus keeps its own width, and so do the cells in it. (One measure for the whole villus: a step within it would cut them.)
    const R=vilR,k=vRec,up=g<-18,T=up?(R[k]+R[k+1])/2:0,bend=up?R[k+37]:0,kap=vilKap;
    vilKap=bend/4e4;
    const u=bend?T+(t-T)*vilScale(g):t;
    if(ill)illCells(u,g);else voro(u,g,10.6,0.59,132);
    if(vF<5+0.5*px){
      const i=vI,j=vJ,dx=vDx,dy=vDy,G=g-dy,c=bend?T+((t-T)*vilScale(g)-dx)/vilScale(G):t-dx,
        fit=vilSeat(i,j,bend?R[k+7]*256+bend:0,6*vilO.seed+2*vilIll+ill,c,G,tm,edge,ill);
      if(fit>1.4){vI=i;vJ=j;vDx=dx;vDy=dy;vF=hyp(dx,dy);n=vilIll===1&&ill&&fit>3.42&&h2(i,j,9711)<0.29*ibdVilli(c)?ibdGranulocyte(fit,px,w):vilIll===2&&ill&&fit>3.4&&h2(i,j,9711)<0.62*sstep(0,0.4,much)?plasmaCell(dx,dy,px,w,fit,TAU*h2(i,j,1102)):mucosalCell(px,w,fit,fit,false)}}
    vilKap=kap}
  oH+=0.02+mix(0.076+0.092*much,n,w)
}
// ----- drawing -----
// A crypt of the small bowel, 23 um deep. Paneth cells are decided cell by cell: they fill the base, from the depth `base` down. (left: q runs down this side)
function crypt23(g,q,dl,px,gob,k,base,left,v,x,y){
  brick(q,v,6.6);
  if(g-(left?bkU:-bkU)>base+18*(h2(bkC,k,137)-0.5)){
    gLab='Paneth cell';colEpi(q,dl,23,px,6.6,0,k,0.9,v);
    if(dl<13&&px<3)oR+=0.55*sstep(0.45,0.7,vnoise(x/1.2,y/1.2,136))*det(px,1,3);return}
  if(vilIll===2&&celMitosis(g-(left?bkU:-bkU),dl,px,k))return;
  gLab='Crypt of Lieberkühn';colEpi(q,dl,23,px,6.6,0.86*gob,k,0.55+0.05*sstep(100,24,g),v,vilIll===2?celIel(g-(left?bkU:-bkU),k):0.026)
}
function mucSmall(t,g,px,x,y,tm,height,gob,edge){
  vilH=height;
  if(obOn&&t>vilO.tilt[0]&&t<vilO.tilt[1]){mucSmallRows(t,g,px,x,y,tm,height,gob);return}
  if(!edge)edge=gutEnd(t,300);
  vilDeep=tm-300;vilKap=vilCurve(vilIll===2?g-vilDeep:g);vilFine=px<6;
  const R=vilR,o=vilO;let k=0,m=-1;
  if(g<62){
    vilAt(t,g,edge);k=vRec;m=vnBody;
    if(vD<0){
      gLab=g>0?'Crypt lumen':'Lumen';
      if(px<9&&g< -25&&vZone===0&&m>=0&&o.name==='Duodenum'&&!gPl&&pathOn('giardia'))giardiaVillus(px);
      return}
    if(vD<23&&vZone!==4){
      const d=vD,goblet=gob*R[k+13],seed=2*R[k+7]+(m>k+VHD?1:0)+50,iel=vilIll===2&&R[k+36]?0.19+0.34*R[k+36]:0;   // (celiac disease: lymphocytes crowd the epithelium)
      gLab=g<0?'Villus epithelium':'Surface epithelium';
      if(vZone===3){
        const i=vFoot||0;
        if(i&&R[i+3])vilShoulder(R[i+5],R[i+8]);else vilShoulder(PI/2,3);
        colK=1;colCell(3*(2*R[k+7+vnSide]+1-vnSide)+shC,shF,shA,shC===1?15.5:18.5,px,5.8,0.86*goblet,49,0.6,0,shD)
      }else if(m<0){
        const a=mx(0,vX),b=mx(0,vnY),L=a+b;
        levelCell(a,b,L,6.4);colK=2;colCell(R[k+7]*8+shC,shF,g,23,px,mn(shW,6.8),goblet,49,0.6,L<4.4?-1:iel||0.05,g)
      }else{
        const whole=!secDetail||vilCell();
        colK=3;colCell(vfC+(vnSide?1024:0),vfX,secDetail?vfD:d,23,px,mn(vfW,6.8),secDetail&&vfTight&&vfC&1?0:goblet,seed,0.6,whole?iel||0.082:-1,d)}
      if(d<1.7)oE+=0.3*det(px,0.5,2.5);
      return}
  }
  const e=vD-23,u=vnMid;
  if(g>4){
    const d=cryptNear(t,g,edge);
    if(d<0){gLab='Crypt lumen';return}
    if(d<23){
      const i=cyI,c=cyC,open=cyTop<0;let q;
      if(open){
        // The row of cells runs from one shoulder to the other, which may lie at different depths.
        const a=vilSlot(c-1),b=vilSlot(c),h=(n,f)=>vilJ<1||R[n+6]===4||vilEnds(n,edge)?24:R[f+2];
        q=cryptOpenQ(g,cyX,c,cyEnd,h(a,a+24),h(b,b+14))
      }else q=cryptQ(g,cyX,c,cyEnd,cyTop,false,cyLong);
      crypt23(g,q,d,px,gob*(0.7+0.6*h2(c,o.seed,1976))*(vilIll?1-(vilIll===2?0.42:0.72)*illMuch(c*VC):1),c,cyEnd-vilDeep>190?cyEnd+4-cryR[i+4]:1e9,cyX<0,0,x,y);
      return}}
  const mm=gutMM(o,t,38);
  if(g>tm-mm){gLab='Muscularis mucosae';smusCoat(t,vilIll===2?g-vilDeep:g,px,g-tm+mm,tm-g);return}
  if(g>tm-mm-6&&px<CELL_PX)cellEdge=true;
  gLab=g<8?'Villus core':'Lamina propria';
  if(g<8&&m>=0&&(px<5.5||abs(u)<R[m+29]+2)&&vilVessel(e,u,g,m,px)<0)return;
  vilLamina(x,y,px,t,g,tm,edge)
}
// Where the tube leaves the plane of section (see mucColon) villi and crypts stand in staggered rows round the wall too, and each row has its own part of the
// pattern. The row in the plane has the one it would have there anyway. Each villus is a leaf, broader round the wall than along it.
let roX=0,roW=0,roY=0,roR=0,roF=0,roK=0,roM=0,roV=1,roQ=0;   // um from the middle of the villus; its half-width here; height of the middle of its round end, radius of that; its half-width at the foot; where it is kept; how much broader it is round the wall than along it (1/roV); the radius of its end on an even wall
let rwR=0,rwU=0,rwY=0,rwW=0;   // the same of the villus being drawn, and how far from its axis the hollow at its foot lies: for the rings of cells (bcRadius)
let roJ=1;   // the share of its height that it keeps near a junction: one for the whole villus, so that the rings of its cells can be counted
function vilRod(t,g,at){   // (at: how far along the wall from there its part of the pattern was taken)
  const z=-g,R=vilR,sg=vilScale(g);let k=vilSlot(floor((z>20?t-vilShift(vilO,t,z):t)/VC));
  for(let i=0;i<4;i++){
    if(z>20)vilLines(k,z);else vlA=vlB=0;
    if(t<R[k]+vlA)k=vilSlot(R[k+7]-1);
    else if(t>=R[k+1]+vlB)k=vilSlot(R[k+8]);
    else break}
  const kind=R[k+6],e=gutEnd(t-at,700);
  if(kind===4)return false;
  if(e){vilLines(k,R[k+VHD]);if(R[k]+mn(0,vlA)-at<e&&R[k+1]+mx(0,vlB)-at>e)return false}   // (nor does one stand or lean across the place where the wall begins to tilt)
  // Towards a junction the villus is cut short, and its end is as wide as it is there. Of two halves beside a cleft one is drawn, and what the plane of the
  // other lining cuts free of its foot is one whole villus here.
  roJ=vilShare(vilO,(R[k]+R[k+1])/2-at);
  const m=k+VHD+(kind===2?VBD:0);
  if(at)roJ=mn(roJ,vilTall(vilO,(R[k]+R[k+1])/2-at)/R[m]);
  const y=R[m+2]-R[m]*(1-roJ);
  if(roJ===1){wlL=R[m+15];wrL=R[m+16];wlS=wrS=R[m+17];wlX=R[m+18];wrX=R[m+19]}   // (kept with the villus)
  else vilWalls(k,m,mx(0,y),1,false);
  const la=wlL,lb=wrL,lean=(wlS+wrS)/2,c=vilKap&&y>18?mx(0.3,1-vilKap*y*sstep(18,60,y)):1;   // (on a bend of the wall it is wider or narrower: see vilEnd)
  let a=wlX,b=wrX,h=hyp(1,lean);
  roQ=(lb-la-a-b)/2/h;
  if(c!==1){const d=(c-1)*R[m+20];a=mx(5,a+d);b=mx(5,b+d)}
  roR=((lb-la)*c-a-b)/2/h;roY=y;roK=k;roM=m;
  roF=((kind===1?R[k+10]-R[k+12]:R[k+1]-R[m+11])-R[k]-R[m+5])/2;
  const v=mx(0.4,mx(roF+8,roQ+2)/107);   // (so that it ends short of the next row, whatever its breadth on a bend)
  if(z>y){roX=((t-(la+lb)/2-(a-b)/2/c)*sg-lean*(z-y))/h;roW=roR;roV=v*roR/roQ;return true}   // (across its axis, which may lean)
  vilRodWalls(k,m,z,y,roJ);a=wlX;b=wrX;h=hyp(1,(wlS+wrS)/2);
  const w=wrL-wlL-a-b;
  if(sg!==1){const d=(sg-1)*R[m+20];a=mx(5,a+d);b=mx(5,b+d)}
  const ul=(t-wlL)*sg-a,ur=(wrL-t)*sg-b;
  roX=(ul-ur)/2/h;roW=(ul+ur)/2/h;roV=v*(ul+ur)/w;
  return true
}
// Its walls at the height z. Their outline ripples, but not beside its round end, at y. j: the share of its height that it keeps.
function vilRodWalls(k,m,z,y,j){
  z=mx(0,z);
  if(j===1){vilWall(k,m,z);return}
  const f=sstep(4,60,y-z);
  if(f<1)vilWalls(k,m,z,1,false);
  if(f>0){
    const a=wlX,b=wrX,p=wlS,q=wrS;vilWalls(k,m,z,1,true);
    if(f<1){wlX=mix(a,wlX,f);wrX=mix(b,wrX,f);wlS=mix(p,wlS,f);wrS=mix(q,wrS,f)}}
}
// How tall a villus can be there, above a bend of the wall (see vilNew). Kept for each crypt along the tilted stretch.
function vilTall(o,t){
  const n=Math.round(t/VC),L=o.tall||(o.tall=new Float32Array(Math.ceil(o.sh.L*1000/VC)+80));
  if(n<0||n>=L.length)return 1e3;
  if(!L[n]){const b=vilBend(o,n*VC);L[n]=mx(1,mn(0.5/mx(1e-4,b),vbRoom-40))}
  return L[n]
}
// Half the girth of such a rod at the height z.
function vilRodWide(k,m,z,y,j){vilRodWalls(k,m,z,y,j);return (wrL-wrX-wlL-wlX)/2/hyp(1,(wlS+wrS)/2)}
// Does a villus stand over the mouth of crypt c of row j, or so near that the crypt would open into its foot? Found once for each crypt.
const obuK=new Float64Array(512).fill(-1),obuV=new Uint8Array(512);
function obCryptAt(j,sd){return (j||sd?VS*(j*13+sd*31+5):0)-(j&1)*VC*0.5}   // (how far along the wall from there a row of crypts has its pattern, and a row of villi)
function obVillusAt(j,sd){return (j||sd?VS*(j*11+sd*29+3):0)-(j&1)*93}
function obUnder(c,j,sd){
  const n=(c*7+j*61+sd*29+vilO.seed*3)&511,key=(((c+4096)*128+j)*2+sd)*8192+vilO.seed;
  if(obuK[n]===key)return obuV[n];
  const t=cryR[cryptOf(c)]-obCryptAt(j,sd),v=j*obRow(VC*0.866),P=obRow(220),j0=Math.round(v/P);let r=0;
  for(let q=mx(0,j0-1);q<=j0+1;q++){const at=obVillusAt(q,sd);if(vilRod(t+at,0,at)&&roW-hyp(roX,(v-q*P)*roV)>-17)r=1}
  obuK[n]=key;obuV[n]=r;return r
}
function mucSmallRows(t,gm,px,x,y,tm,height,gob){
  vilKap=gm<-1?(tSc-1)/gm:0;vilDeep=0;vilFine=px<6;
  const R=vilR,z=-gm,best=obRod(t,gm),[X,V,K,Y,r,r0,W,F,k,m,J]=obR;
  // Towards a junction it is the rod that shortens: the end stays round. Shorter than its own half-width, it is the top of that round end, a low mound.
  const rv=hyp(X,V),U=Y<8?sqrt(mx(0,(r+8)*(r+8)-(8-Y)*(8-Y))):F+8;
  let di=best,zone=0;
  if(m<0){di=gm;zone=2}
  else if(gm>=-8){
    if(rv>=U){di=gm;zone=2}
    else if((gm+8)*U>=(U-rv)*mx(0,8-Y)){di=hyp(U-rv,gm+8)-8;zone=1}}
  rwR=r0;rwU=U;rwY=Y;rwW=W;
  let dcap=1e9,kc=0,dxc=0,dvc=0,tc=0,ec=0,rl=4.2,pz=0;const rim=gutEnd(t,80);
  if(gm>-18){const Pr=obRow(VC*0.866),C=cryR;
    for(let sd=0;sd<2;sd++){if(sd&&obVm-obV>40)break;const vv=sd?obV2:obV,tt=sd?t+obDU:t,j0=Math.round(vv/Pr);
      for(let j=j0-1;j<=j0+1;j++){const dj=vv-j*Pr;if(j<0||j*Pr>obVm||abs(dj)>40)continue;
        const tj=tt+obCryptAt(j,sd),c0=Math.round(tj/VC);
        for(let c=c0-1;c<=c0+1;c++){
          const i=cryptOf(c),dx=tj-C[i],q=hyp(dx,dj),o=C[i+1];let top=C[i+2],end=C[i+3];
          if(top>500)continue;
          if(q>o+40||rim&&!sd&&abs(t-dx-rim)<30)continue;   // (none where the wall begins to tilt)
          if(top<0&&obUnder(c,j,sd))top=mn(end-4,58+30*h2(c,j,2091));   // (a crypt under a villus does not reach the floor)
          let d=hyp(q,mx(0,mx(top<0?-gm:top-gm,gm-end)))-o;
          if(C[i+5]){const d2=hyp(q,mx(0,mx(C[i+5]-gm,gm-C[i+6])))-o;if(d2<d){d=d2;top=C[i+5];end=C[i+6]}}
          if(d<dcap){dcap=d;kc=c;dxc=dx;dvc=dj;tc=top;ec=end;rl=o;pz=C[i+4]}}}}}
  const turn=tc<0&&dcap<SHR&&di<SHR&&di>0;
  if(turn)shoulder(dcap,di,SHR,3);
  const d=turn?shD:di<0?di:mn(di,dcap);
  if(d<0){gLab=gm>0&&dcap<(turn?SHR:0)?'Crypt lumen':'Lumen';return}
  if(d<23){
    const a=atan2(dvc,dxc);
    if(!turn&&dcap<di){
      const c=cryptRing(hyp(dxc,dvc),a,gm,ec,tc,kc),f=hyp(bkU,bkV);
      colK=4;
      if(ec>190&&c>ec+4-pz+18*(h2(bkC,kc,137)-0.5)){
        gLab='Paneth cell';colCell(bkC,f,d,23,px,6.6,0,kc,0.9,0,d);
        if(d<13&&px<3)oR+=0.55*sstep(0.45,0.7,vnoise(x/1.2,y/1.2,136))*det(px,1,3);return}
      gLab='Crypt of Lieberkühn';colCell(bkC,f,d,23,px,6.6,0.86*gob,kc,0.55+0.05*sstep(100,SHR,gm),0.026,d);return}
    gLab=gm<0?'Villus epithelium':'Surface epithelium';
    if(turn)shoulderRing(rl,a,kc,px,0.86*gob,49,0.6);
    else if(zone===2){brick(t,obV,6.4);
      colK=0;colCell(bkC,hyp(bkU,bkV),d,23,px,6.4,gob,49,0.6,m>=0&&hyp(X-bkU,V-K*bkV)<U+2.6||tc<0&&hyp(dxc-bkU,dvc-bkV)<rl+SHR+2.6||rim&&abs(t-bkU-rim)<3.4?-1:0.082,d)}
    else{
      // Rings from the tip of the villus to the edge of the hollow at its foot.
      const n=bcTurn(),h=mx(6,r0-14),q1=h*n+mx(0,Y-8),L=q1+n*25,w=L/(mx(1,Math.round(L/6.4-0.5))+0.5),
        q=zone?q1+(atan2(gm+8,U-rv)-PI/2+n)*25:z>Y?h*atan2(rv,z-Y):h*PI/2+Y-z,i=Math.round(q/w),c=i*w;
      // (a ring counts its cells by the girth of the villus at its own middle)
      if(c>h*n&&c<q1)rwW=vilRodWide(k,m,Y-c+h*n,Y,J);
      ringCell(i,q-c,vilRing(c),atan2(V,X),R[k+7]);
      // (beside the mouth of a crypt its own rings take over, and no nucleus is cut there)
      const e=rgA-(rgR?bkV/rgR:0),cut=tc<0&&q>q1-20&&hyp(rgR*cos(e)-X+dxc,(rgR*sin(e)-V)/K+dvc)<rl+SHR+2.6;
      rgW=w;colK=6;colCell(bkC,hyp(bkU,bkV),d,23,px,6.4,gob*R[k+13],2*R[k+7]+50,0.6,cut?-1:0.082,d)}
    if(d<1.7)oE+=0.3*det(px,0.5,2.5);return}
  if(px<CELL_PX&&(d<32||gm>tm-44||rim&&abs(t-rim)<12))cellEdge=true;
  if(gm<8&&m>=0){
    gLab='Villus core';
    const l=R[m+29];
    if(l>1.5&&rv<l+6&&r>30){const c=hyp(rv,mx(0,mx(gm+33.2,z-Y+9)));if(c<l){gLab='Lacteal';oE+=0.04;return}if(c<l+6&&px<CELL_PX)cellEdge=true}
    lamina(x,y,px);return}
  if(gm>tm-38){gLab='Muscularis mucosae';smusCoat(obT0,gm,px,gm-tm+38,tm-gm);return}
  gLab='Lamina propria';lamina(x,y,px)
}
function bcTurn(){return rwY<8?atan2(rwU,8-rwY):PI/2}   // how far the round end turns down to the hollow
// The radius of a ring of cells c um from the tip.
function vilRing(c){
  const n=bcTurn(),h=mx(6,rwR-14),q1=h*n+mx(0,rwY-8);
  return c<h*n?mx(3,rwR-17)*sin(c/h):c<q1?mx(4,rwW-17):rwU-25*cos((c-q1)/25+PI/2-n)
}
// The villus nearest to a point above such a wall: how far inside it the point lies, um (below 0: outside it; -1e9: there is none). Leaves its measures in obR: the place of the
// point across it, in both directions, and how the second is drawn together; the middle of its round end, and the radius there on a bend and off it; half its girth; how far
// beyond that its foot reaches; its slot and its profile (-1: none); and the share of its height that it keeps.
const obR=new Float64Array(11);
function obRod(t,gm){
  const z=-gm,Pr=obRow(220);let best=-1e9;
  obR[2]=0.46;obR[9]=-1;obR[10]=1;obR[0]=obR[1]=obR[3]=obR[4]=obR[5]=obR[6]=obR[7]=obR[8]=0;
  for(let sd=0;sd<2;sd++){if(sd&&obVm-obV>140)break;const vv=sd?obV2:obV,tt=sd?t+obDU:t,j0=Math.round(vv/Pr);
    for(let j=j0-1;j<=j0+1;j++){const dv=vv-j*Pr;if(j<0||j*Pr>obVm||abs(dv)>(gm< -30?118:150))continue;   // (none is broader than that; on the floor the nearest counts)
      const at=obVillusAt(j,sd);
      if(!vilRod(tt+at,gm,at))continue;
      const dj=dv*roV,q=hyp(roX,dj),e=z>roY?roR-hyp(q,z-roY):roW-q;
      if(e>best){best=e;obR[0]=roX;obR[1]=dj;obR[2]=roV;obR[3]=roY;obR[4]=roR;obR[5]=roQ;obR[6]=roW;obR[7]=roF;obR[8]=roK;obR[9]=roM;obR[10]=roJ}}}
  return best
}
// How much of a place above the floor is tissue, from far off: the outlines of the villi themselves while they can be told apart, then their mean. (Where the tube leaves the
// plane they stand in rows, and fill less of the section the farther they are from the floor.)
function vilCover(t,g,px,height,edge){
  if(g>=0)return 1;
  const u=-g/height/vilJ/(vilIll?1-0.73*illMuch(t):1),rows=obOn&&t>vilO.tilt[0]&&t<vilO.tilt[1],far=rows?mix(vilMean(u),0.4*sstep(1.15,0.1,u),sstep(100,400,obV)):vilMean(u);
  if(px>=105)return far;
  vilH=height;
  if(rows){vilKap=g<-1?(tSc-1)/g:0;vilFine=false;return mix(far,aa(obRod(t,g),px),sstep(105,26,px))}
  vilKap=vilCurve(vilIll===2?g-celRise(t):g);vilFine=px<6;vilAt(t,g,edge||gutEnd(t,300));
  return mix(far,aa(vD,px),sstep(105,26,px))
}
function vilMean(u){return 0.46*sstep(1.06,0.6,u)+0.05*sstep(0.15,0,u)}
// The mean stain of a lining at each depth, from far off: haematoxylin, eosin and brown after every depth (um), measured in the close view, and then the running
// totals of the three. The last row is the whole depth.
function gtMake(T){
  const n=T.length/4,R=new Float64Array(7*n);
  for(let i=0;i<n;i++)for(let q=0;q<4;q++)R[7*i+q]=T[4*i+q];
  return gtTotals(R)
}
function gtTotals(R){
  for(let i=7;i<R.length;i+=7){const d=(R[i]-R[i-7])/2;for(let q=4;q<7;q++)R[i+q]=R[i+q-7]+d*(R[i+q-3]+R[i+q-10])}
  return R
}
let gsH=0,gsE=0,gsY=0,gtH=0,gtE=0,gtY=0;
function gtSum(T,g){ // the totals from the surface down to the depth g
  const n=T.length-7;let i=0;
  while(i<n&&T[i+7]<=g)i+=7;
  const d=g-T[i],j=i<n?i+7:i,q=i<n?d*d/(T[j]-T[i])/2:0;
  gsH=T[i+4]+d*T[i+1]+q*(T[j+1]-T[i+1]);gsE=T[i+5]+d*T[i+2]+q*(T[j+2]-T[i+2]);gsY=T[i+6]+d*T[i+3]+q*(T[j+3]-T[i+3])
}
// The mean from r um above the depth g to r um below it, reflected at both faces of the lining. So a thin layer, such as the muscularis mucosae, fades into its
// neighbours rather than breaking into dots, and from far enough away the whole lining has one tone.
function gtMean(T,g,r){
  const n=T.length-7,D=T[n];g=mn(mx(g,0),D);r=mn(r,D);
  const a=g-r,b=g+r,k=0.5/r,s=a<0?1:-1,z=b>D?-1:1,u=b>D?2:0,p=1-0.04*sstep(0,0.5*D,r);   // (p: a mean of light is a little paler than the mean of the stain)
  gtSum(T,abs(a));gtH=s*gsH;gtE=s*gsE;gtY=s*gsY;
  gtSum(T,b>D?2*D-b:b);
  gtH=k*(gtH+z*gsH+u*T[n+4]);gtE=k*p*(gtE+z*gsE+u*T[n+5]);gtY=k*(gtY+z*gsY+u*T[n+6])
}
// The bowel: the villi and the free ends of the crypts are pale, their bases darker, and the muscularis mucosae is pink.
const gtSmall=gtMake([0,0.18,0.355,0.026, 160,0.181,0.365,0.028, 188,0.2,0.51,0.055, 232,0.228,0.53,0.062, 254,0.13,0.37,0.019, 264,0.044,0.745,0.007, 300,0.044,0.745,0.007]),
  gtColon=gtMake([0,0.17,0.313,0.028, 45,0.17,0.293,0.025, 440,0.174,0.299,0.025, 470,0.16,0.32,0.021, 484,0.05,0.722,0.008, 520,0.05,0.722,0.008]);
// (t: along the lining. The lumens of the crypts of the colon stay visible as pale stripes for a while.)
function gutTone(small,g,px,c,tm,t){
  const ill=small&&vilIll?0.05*illMuch(t):0;   // (inflammation adds cells)
  if(small&&g<0){gtH=(0.162+ill)*c;gtE=0.36*c;gtY=0.028*c;return}
  if(!small&&px<60&&g>0&&!obOn){
    const k=floor(t/CO),q=colCrypt(k);
    c*=1+sstep(60,20,px)*(0.14-1.05*aa(-colDist(q,t-(k+0.5)*CO-coR[q],g,colDeep(k,tm)),px))}
  gtMean(small?gtSmall:gtColon,g>tm/2?g+(small?300:520)-tm:g,px);   // (the deeper half is counted from the base)
  gtH=(gtH+ill)*c;gtE*=c;gtY*=c
}
// The stomach, whose lining is 1000 um deep. In the body the pits are pale, the parietal cells below them pink and the chief cells at the base purple. The
// mucous glands of the antrum and the cardia are pale throughout, and gastritis fills the antrum with lymphoid cells.
const gtBody=gtMake([0,0,0,0, 37,0.106,0.161,0.02, 60,0.118,0.212,0.02, 205,0.118,0.214,0.02, 268,0.113,0.38,0.022, 315,0.125,0.523,0.027, 370,0.137,0.602,0.027, 460,0.168,0.65,0.026,
    620,0.175,0.65,0.026, 680,0.194,0.625,0.021, 760,0.241,0.568,0.021, 830,0.263,0.53,0.018, 895,0.255,0.48,0.018, 935,0.17,0.34,0.016, 950,0.16,0.36,0.015, 962,0.046,0.742,0.007, 1000,0.046,0.742,0.007]),
  gtAntrum=gtMake([0,0,0,0, 37,0.048,0.064,0.009, 75,0.09,0.135,0.015, 110,0.108,0.168,0.018, 560,0.108,0.168,0.018, 620,0.125,0.194,0.02, 800,0.127,0.2,0.02, 890,0.118,0.25,0.016,
    950,0.111,0.28,0.014, 962,0.048,0.745,0.007, 1000,0.048,0.745,0.007]),
  gtCardia=gtMake([0,0,0,0, 37,0.088,0.109,0.016, 65,0.112,0.168,0.018, 320,0.11,0.168,0.018, 400,0.132,0.195,0.022, 800,0.129,0.2,0.021, 890,0.121,0.25,0.017, 950,0.106,0.28,0.013,
    962,0.045,0.741,0.007, 1000,0.045,0.741,0.007]),
  gtInflamed=gtMake([0,0.01,0.01,0.001, 37,0.115,0.145,0.019, 70,0.194,0.218,0.026, 110,0.235,0.264,0.029, 480,0.235,0.264,0.029, 560,0.195,0.24,0.027, 660,0.178,0.23,0.027, 880,0.18,0.236,0.028,
    950,0.19,0.274,0.026, 962,0.049,0.744,0.007, 1000,0.049,0.744,0.007]);
// The esophagus: an epithelium that is pale above and dark below, on a pale lamina propria. It is deeper in one place than in the next, so its table is written anew
// for every point.
const gtEso=gtMake([0,0.325,0.254,0.019, 100,0.29,0.26,0.017, 200,0.233,0.54,0.015, 321,0.25,0.578,0.016, 321,0.746,0.48,0.038, 330,0.746,0.48,0.038, 330,0.091,0.294,0.009,
  530,0.091,0.294,0.009, 530,0.048,0.774,0.005, 600,0.048,0.774,0.005]);
function esoTone(t,g,px,tm){
  const T=gtEso,j=mx(20,(330+(px<130?esoWave(t)*sstep(130,45,px):0))*esoK);
  T[7]=0.3*j;T[14]=0.65*j;T[21]=T[28]=j-9;T[35]=T[42]=j;T[49]=T[56]=tm-esoMuscle(t);T[63]=tm;
  gtTotals(T);gtMean(T,g,px)
}
// z: the zone (see gastricZone). load: the share of the full infiltrate of gastritis. t: as in mucStomach.
function gastricTone(z,g,px,tm,t,load){
  const a=abs(z),d=1000*g/tm;
  gtMean(gtBody,d,px);
  if(a){
    const h=gtH,e=gtE,y=gtY;gtMean(z>0?gtAntrum:gtCardia,d,px);
    gtH=mix(h,gtH,a);gtE=mix(e,gtE,a);gtY=mix(y,gtY,a)}
  if(load){
    const h=gtH,e=gtE,y=gtY;gtMean(gtInflamed,d,px);hpFar(t,g,px,tm);
    gtH=mix(h,gtH,load);gtE=mix(e,gtE,load);gtY=mix(y,gtY,load)}
  // The pits stay visible as pale stripes for a while. The paired glands below them are too fine for that.
  if(px<61&&load<1){
    const k=floor(t/92),q=pitOf(k),h=pitR[q],D=mix(pitBody(h),pitMucous(z,h,tm),a),n=6.4+6*pitR[q+2],
      f=sstep(D+60,D-60,g)*sstep(61,30,px)*(1-load);
    if(f){const c=1+f*(2*n/92-(pitR[q+5]?0:1.06*aa(n-abs(t-(k+0.5)*92-pitR[q+1]*12.5),px)));gtH*=c;gtE*=c;gtY*=c}}
}

// ----- the colon, rectum and appendix -----
// Crypts stand side by side in slots of 78 um, straight and down to the muscularis mucosae. Within its slot each keeps a little to one side, and is narrower or
// wider, deeper or shallower than the next. A few are cut obliquely, so that the section misses the mouth, or leaves the crypt for a stretch. None branches: that
// belongs to colitis (see ibdWall). Lesions and joins begin and end between two slots.
const CO=78,CON=256,COF=8,coK=new Float64Array(CON).fill(NaN),coR=new Float64Array(CON*COF);
// The crypt in the slot k: its axis, um from the middle of the slot; the radius of its lumen; how far above the base of the mucosa the lumen ends; and as shares
// of the depth of the mucosa where the lumen begins (0: at the surface), and where it ends and begins again (0: nowhere). Then the share of goblet cells.
function colCrypt(k){
  const i=(k&(CON-1))*COF,R=coR;
  if(coK[i/COF]===k)return i;
  coK[i/COF]=k;
  const a=h2(k,0,133),b=h2(k,1,1980),c=h2(k,2,1980),q=h2(k,3,1980),e=h2(k,4,1980);
  R[i]=13*(a-0.5);R[i+1]=3.7+4.2*b;R[i+2]=72+R[i+1]+42*c*c;R[i+3]=R[i+4]=R[i+5]=0;R[i+6]=0.8+0.42*h2(k,5,1980);
  if(q>=0.15||h2(k-1,3,1980)<0.15)return i;   // (never two of these side by side)
  if(q<0.1)R[i+3]=0.14+0.24*e;
  else{R[i+4]=0.14+0.2*e;R[i+5]=R[i+4]+0.16+0.06*h2(k,6,1980)}
  return i
}
// How deep the mucosa is at the axis of the crypt in slot k, if it is tm at the point that asks. Where it thins towards another tube a crypt has one depth throughout.
function colDeep(k,tm){
  if(lipD)return gutLip((k+0.5)*CO,tm);
  if(tm===vilO.tm||obOn)return tm;
  const v=gutThin(vilO,k);return v!==vilO.tm&&abs(v-tm)<8?v:tm   // (elsewhere it thins for reasons of its own, as towards the anal canal)
}
// How far a point lies outside the lumen of the crypt in slot k, x um from its axis. Leaves the ends of the profile it is nearest to.
let coTop=0,coEnd=0;
function colDist(i,x,g,tm){
  const R=coR,r=R[i+1],o=R[i+3];coTop=o?o*tm:-1;coEnd=tm-R[i+2];
  if(R[i+5]){
    const a=R[i+4]*tm,b=mx(R[i+5]*tm,a+2*r+68);   // (each part keeps its round end, with stroma between them)
    if(g<(a+b)/2)coEnd=a;else coTop=b}
  return hyp(x,mx(0,mx(coTop<0?0:coTop-g,g-coEnd)))-r
}
// Match the rounded ends of the crypts. Between two adjacent crypts either one can limit the size of a stromal cell.
function cryptRoom(t,g,tm){
  const k=floor(t/CO),x=t-(k+0.5)*CO,i=colCrypt(k),s=x>0?1:-1,d=colDist(i,x-coR[i],g,colDeep(k,tm)),j=colCrypt(k+s);
  return mn(mn(g-21,tm-gutMM(vilO,t,42)-1-g),mn(d,colDist(j,x-s*CO-coR[j],g,colDeep(k+s,tm)))-21)
}
function colonLamina(x,y,px,t,g,tm,edge){
  // Where the mucosa leaves the plane the glands have a second coordinate.
  // Retain the original background in those tangential profiles.
  if(obOn){lamina(x,y,px);return}
  oE+=secDetail?0.3+0.166*speck(x*0.05-y*0.06,y*0.27+x*0.21)*secDetail:0.3;
  const w=det(px,1.35,5.5);let n=0;
  if(w){
    voro(t,g,10.6,0.59,132);
    if(vF<5+0.5*px){
      const i=vI,j=vJ,u=t-vDx,v=g-vDy,keep=!edge&&tm===520,m=(i*31+j*877+5)&(LPN-1);let fit=-1;
      if(keep&&lpA[m]===-2&&lpB[m]===vilO.seed&&lpI[m]===i&&lpJ[m]===j)fit=lpV[m];
      else{
        if(h2(i,j,133)<0.61+0.24*vnoise(u/330,v/260,1981)){
          fit=mn(cryptRoom(u,v,tm),cellInr(i,j,10.6,0.59,132));
          if(edge)fit=mn(fit,t<edge?edge-u:u-edge)}   // the cell must fit on its side of the join
        if(keep){lpI[m]=i;lpJ[m]=j;lpA[m]=-2;lpB[m]=vilO.seed;lpV[m]=fit}}
      if(fit>1.4)n=mucosalCell(px,w,fit,fit,false)}}
  oH+=0.02+mix(0.076,n,w)
}
// The nearest crypt from slot k on, to the left (s: -1) or right, that opens on the surface.
function colOpen(k,s){for(let n=0;n<9;n++,k+=s)if(!coR[colCrypt(k)+3])return k;return k}
function mucColon(t,gm,px,x,y,tm,edge){
  if(gm<0){gLab='Lumen';return}
  if(secDetail)t+=(edge?sstep(0,45,abs(t-edge)):1)*secDetail*(2.9*speck(t/54,gm/42)+0.83*speck(t/11,gm/8));
  const R=coR;let k=floor(t/CO),i=colCrypt(k),dx=t-(k+0.5)*CO-R[i],dv=0,dc=0;
  if(obOn){dv=1e4;let best=1e9;const Pr=obRow(CO*0.866);
    for(let sd=0;sd<2;sd++){if(sd&&obVm-obV>40)break;const vv=sd?obV2:obV,tt=sd?t+obDU:t,j0=Math.round(vv/Pr);
      for(let j=j0-1;j<=j0+1;j++){const dj=vv-j*Pr;if(j<0||j*Pr>obVm||abs(dj)>40)continue;
        const tj=tt-(j&1)*CO*0.5,q=floor(tj/CO),m=q+j*7919+sd*3571,n=colCrypt(m),u=tj-(q+0.5)*CO-R[n],e=colDist(n,hyp(u,dj),gm,tm);
        if(e<best){best=e;k=m;i=n;dx=u;dv=dj}}}}
  dc=colDist(i,obOn?hyp(dx,dv):dx,gm,colDeep(k,tm))-0.17*R[i+1]*sin(gm/24+2.1*k);
  const rl=R[i+1],end=coEnd,top=coTop,open=top<0,gob=0.55*R[i+6];
  if(obOn){
    const r=hyp(dx,dv),a=atan2(dv,dx),turn=open&&dc<SHR&&gm<SHR;
    if(turn)shoulder(dc,gm,SHR,3);
    const d=turn?shD:mn(dc,gm);
    if(d<0){gLab='Crypt lumen';oH+=0.04*sstep(0,44,gm);return}
    if(d<21){
      if(turn){gLab='Surface epithelium';shoulderRing(rl,a,k,px,0.3,8,0.55)}
      else if(dc<gm){gLab='Crypt of Lieberkühn';cryptRing(r,a,gm,end,top,k);colK=4;colCell(bkC,hyp(bkU,bkV),dc,21,px,6.6,gob,k,0.55,0.018,dc)}
      else{gLab='Surface epithelium';brick(t,obV,6.6);
        colK=0;colCell(bkC,hyp(bkU,bkV),gm,21,px,6.6,0.22,7,0.55,open&&hyp(dx-bkU,dv-bkV)<rl+SHR+2.6?-1:0.033,gm)}
      return}
    if(px<CELL_PX&&d<30)cellEdge=true
  }else{
    if(open&&dc<SHR&&gm<SHR){
      shoulder(dc,gm,SHR,3);
      if(shD<0){gLab='Crypt lumen';oH+=0.04*sstep(0,44,gm);return}
      if(shD<21){gLab='Surface epithelium';shoulderCell(k*2+(dx>0?1:0),px,0.3,8,0.55);return}
    }else if(dc<21){
      if(dc<0){gLab='Crypt lumen';oH+=0.04*sstep(0,44,gm);return}
      gLab='Crypt of Lieberkühn';colEpi(cryptQ(gm,dx,k,end,open?SHR:top,open),dc,21,px,6.6,gob,k,0.55,0,0.018);return
    }else if(gm<21){
      // The floor between two shoulders holds a whole number of cells, and so does what is left of it beside a join with another lining.
      gLab='Surface epithelium';
      const right=!R[i+3]&&dx<0,l=colOpen(right?k-1:k,-1),m=colOpen(right?k:k+1,1),A=(l+0.5)*CO+R[colCrypt(l)],B=(m+0.5)*CO+R[colCrypt(m)];
      let u=A+R[colCrypt(l)+1]+SHR,v=B-R[colCrypt(m)+1]-SHR,n=l*2;
      if(edge&&(edge-A)*(edge-B)<0){if(t<edge)v=edge;else{u=edge;n=m*2-1}}
      levelCell(mx(0,t-u),mx(0,v-t),v-u,6.4);
      colK=2;colCell(n*32+shC,shF,gm,21,px,mn(shW,6.8),0.22,7,0.55,v-u<4.4?-1:0.033,gm);return}
  }
  const mm=obOn?42:gutMM(vilO,t,42);
  if(gm>tm-mm){gLab='Muscularis mucosae';smusCoat(obOn?obT0:t,gm,px,gm-tm+mm,tm-gm);return}
  if(gm>tm-mm-6&&px<CELL_PX)cellEdge=true;   // (no cell of the lamina propria is cut by the muscle)
  gLab='Lamina propria';colonLamina(x,y,px,t,gm,tm,edge)
}
