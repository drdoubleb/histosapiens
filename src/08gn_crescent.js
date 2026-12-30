// ===== crescents: cells and fibrin in the urinary space =====
// Where the capillaries break, fibrin leaks into the urinary space. The cells of the capsule multiply round it and press the tuft together. A crescent
// belongs to the layout of its tuft (04b_tissues_tuft.js), so every stain and the electron microscope show the same one.
//   T.cres  a: the direction of its middle, half: how far it reaches to either side, t: its thickness (um), base: the share of that at its ends
//   T.gaps  breaks in the basement membrane, four numbers each: the place (u,v), half the width, and how far fibrin spreads from it (um)
function crescentDepth(c,a){ // how thick it is in the direction a
  let w=abs(a-c.a);if(w>PI)w=TAU-w;
  w/=c.half;return w<1?c.t*(c.base+(1-c.base)*(1-w*w)**0.55):0
}
// um inside the inner border of the crescent, negative in the tuft and beyond its ends.
function crescentIn(T,u,v){
  const V=v*T.flat,a=atan2(V,u),d=crescentDepth(T.cres,a);
  return d<3?-99:hyp(u,V)-T.R+d+1.7*sin(4*a+T.p1)+1.3*sin(9*a+T.p2)
}
// Lay it out before the tuft is packed: most loops give way, those next to it collapse, and some are filled with fibrin.
function crescentLay(T,S,D,c){
  T.sick=1;T.eff=1;T.cres=c;
  const drop=[],R=T.R,room=(x,y)=>{const V=y*T.flat,e=crescentDepth(c,atan2(V,x));return e<3?R:R-e-3.5};
  for(let k=0;k<S.length;k++){
    const q=S[k];if(q.held)continue;
    const e=crescentDepth(c,atan2(q.y*T.flat,q.x)),p=e/R,near=sstep(0.15,0.8,hyp(q.x,q.y*T.flat)/R),z=D(),f=D();
    if(e<3)continue;
    const s=1-(e+3.5)/R*near;q.x*=s;q.y*=s;q.r*=1-1.3*p*near;
    if(z<1.0*p*near&&!q.mes)drop.push(k);
    else if(!q.mes&&near>0.55&&f<0.40)q.fill=FILL.fibrin}
  crescentDrop(S,drop);
  tuftSettle(S,R,T.flat,T.pole,26,0,room)
}
function crescentDrop(S,drop){
  const out=new Set(drop.map(k=>S[k])),pair=S.map(q=>q.with>=0?S[q.with]:null),old=S.slice(),kept=old.filter(q=>!out.has(q)),at=new Map(kept.map((q,k)=>[q,k]));
  old.forEach((q,k)=>{q.with=pair[k]&&at.has(pair[k])&&at.has(q)?at.get(pair[k]):-1});
  for(const q of kept)if(q.with>=0)kept[q.with].fill=q.fill;
  S.length=0;S.push(...kept)
}
// Once the membrane is known: the breaks, then the cells of the crescent, each whole. They lie along the capsule and lose their order farther in.
function crescentCells(T,D,add,free){
  const o=T.site,c=T.cres,G=[];
  for(let k=0;k<T.n;k++){
    const e=k*TFS;if(o[e+9]||T.fill[o[e+7]]!==FILL.fibrin)continue;
    let best=-1e9,U=0,V=0;
    for(let m=0;m<20;m++){ // where this loop faces the crescent
      const a=TAU*m/20,x=cos(a),y=sin(a);let d=o[e+2]*0.6;
      for(let i=0;i<7;i++){tuftField(T,o[e]+d*x,o[e+1]+d*y);d-=tfF*0.9;if(d>15||d<0)break}
      if(d<=0||d>14)continue;
      const u=o[e]+d*x,v=o[e+1]+d*y;tuftField(T,u,v);if(abs(tfF)>0.15||tfG!==o[e+7])continue;
      const z=crescentIn(T,u+4*x,v+4*y);if(z>best){best=z;U=u;V=v}}
    if(best>-9&&G.length<24&&D()<0.75)G.push(U,V,1.3+1.6*D(),12+15*D())}
  T.gaps=G.length?new Float64Array(G):null;
  // Throw the cells in, large ones first, and keep those that find room. How close they lie changes from place to place.
  const R=T.R,tries=Math.round(R*R*0.16);
  for(let k=0;k<tries;k++){
    const a=TAU*D(),r=R*sqrt(D()),x=r*cos(a),y=r*sin(a)/T.flat,z=D(),f=D(),g=D(),t=D();
    if(r>R-5.2)continue;
    const d=crescentIn(T,x,y);if(d<2.2)continue;
    tuftField(T,x,y);if(tfF<4.2||T.pole&&poleRoom(x,y,R)<5)continue;
    // Next to the capsule the cells are spindles along it.
    const out=sstep(16,5,R-r),big=k<tries*0.5,loose=1.05+1.5*vnoise(x*0.055,y*0.055,2424),dir=atan2(y*T.flat*T.flat,x)+PI/2+(2.6-2.2*out)*(t-0.5);
    if(z<0.05){if(free(x,y,3.6))add(x,y,2.95,2.95,0,4,1.95,0.28);continue}
    const A=(big?2.9:2.4)+0.95*f+0.8*out,B=(big?2.25:1.75)+0.6*g-0.65*out;
    if(free(x,y,B+loose))add(x,y,A,B,dir,7,(big?1.12:1.4)+0.5*g*g,big?0.74:0.5)}
}
// The cells near a point of the crescent. Give each cell in turn, then crescentEdge is how far (um) the point lies inside the nearest one.
let crN1=9,crN2=9,crU=0,crV=0;
function crescentBend(u,v,px){ // (crU,crV): a small shift that makes their borders wavy
  crN1=crN2=9;const w=px<0.4?0.55*det(px,0.1,0.4):0;
  crU=2.6*(vnoise(u*0.19,v*0.19,2447)-0.5)+(w?w*(vnoise(u*1.1,v*1.1,2448)-0.5):0);
  crV=2.6*(vnoise(u*0.19+7,v*0.19,2447)-0.5)+(w?w*(vnoise(u*1.1+9,v*1.1,2448)-0.5):0)
}
function crescentNear(dx,dy,Q,q){
  dx+=crU;dy+=crV;
  const c=Q[q+4],s=Q[q+5],k=Q[q+2]/Q[q+3],m=hyp((dx*c+dy*s)/(0.62+0.38*k),dy*c-dx*s);
  if(m<crN1){crN2=crN1;crN1=m}else if(m<crN2)crN2=m
}
// Fibrin: strands between the cells, dense next to a break. u and v in the frame of the tuft.
function crescentFibrin(T,u,v){
  const G=T.gaps;if(!G)return 0;let m=0;
  for(let k=0;k<G.length;k+=4){const d=hyp(u-G[k],v-G[k+1]);if(d<G[k+3])m=mx(m,1-d/G[k+3])}
  if(!m)return 0;
  const n=0.55*vnoise(u*0.13+1.4*vnoise(u*0.08,v*0.08,2422),v*0.31,2421)+0.45*vnoise(u*0.36,v*0.17,2423);
  return sstep(0,0.18,m)*sstep(0.56,0.74,n+0.40*m)*(0.55+0.45*sstep(0.35,0.55,vnoise(u*0.6+0.4*v,v*0.22,2436)))
}
// Whether the membrane is broken here: 0 whole to 1. px: size of a pixel.
function crescentGap(T,u,v,px){
  const G=T.gaps;let m=0;
  if(G)for(let k=0;k<G.length;k+=4){const d=G[k+2]-hyp(u-G[k],v-G[k+1]);if(d>-px-0.3)m=mx(m,aa(d+0.12*speck(u*2.1,v*2.1),px+0.05))}
  return m
}
// ----- under the electron microscope -----
// Fibrin: a dense, finely granular ground with darker spindles (tactoids) in every direction. Close up they show a cross striation.
function emFibrin(x,y,px){
  let D=0.55+0.12*(vnoise(x*1.3,y*1.3,2440)-0.5)+0.10*(vnoise(x*6,y*6,2450)-0.5)*det(px,0.03,0.12)+0.08*(vnoise(x*24,y*24,2439)-0.5)*det(px,0.012,0.04);
  const w=det(px,0.08,0.4);
  if(w)for(let k=0;k<3;k++){
    voro(x+k*5.3,y-k*3.1,1.3,0.75,2437+k);
    const h=hi(vI,vJ,2438+k),t=(h&1023)/1024*PI,c=cos(t),q=sin(t),L=0.36+0.34*((h>>>10)&63)/63,W=0.05+0.07*((h>>>16)&63)/63,
      u=vDx*c+vDy*q,v=vDy*c-vDx*q+0.14*(((h>>>22)&15)/15-0.5)*u*u,d=(1-u*u/(L*L))*W-abs(v);
    if(d>-px&&(h>>>28)<13)D=mix(D,0.78+0.07*sin(u*TAU/0.0225)*det(px,0.003,0.009),aa(d,px)*0.8*w)}
  gLab='Fibrin';
  return D
}
// Where the membrane is torn, with ragged ends. d: um inside the gap.
function emTear(T,u,v){
  const G=T.gaps;let m=-9;
  for(let k=0;k<G.length;k+=4){const d=G[k+2]-hyp(u-G[k],v-G[k+1]);if(d>m)m=d}
  return m>-1?m+0.55*(vnoise(u*0.9,v*0.9,2441)-0.5)+0.22*(vnoise(u*3.1,v*3.1,2442)-0.5):m
}
// The cells of a crescent, each with its own membrane. cr: um inside the crescent; crN1 and crN2 as crescentNear left them.
function emCrescent(x,y,px,T,u,v,cr){
  const b=(crN2-crN1)*0.5,n=0.45*(vnoise(x*0.9,y*0.9,2443)-0.5)+0.16*(vnoise(x*3.2,y*3.2,2444)-0.5),
    d=mn(mn(b+n*sstep(0,0.6,b)-0.014,b+0.5+n-2.1*sstep(0.50,0.80,vnoise(x*0.085,y*0.085,2425))),mn(8.4-crN1,cr+0.4)+n),c=aa(d,px),fib=T.gaps?crescentFibrin(T,u,v):0;
  let D=mix(0.045,0,c);
  if(fib>0.3)D=mix(D,emFibrin(x,y,px),sstep(0.30,0.31+0.25*px,fib)*(1-c));else gLab='Urinary space';
  if(c>0){D=mix(D,emCytoplasm(x,y,px,d-0.04,0.47,0.95)+0.36*emSkin(d,px),c);if(c>0.5)gLab='Cell of the crescent'}
  return D
}
// Membranoproliferative disease: what lies between the old membrane and the lumen. in1: um from the old membrane, in2: um from the lumen; s and id: the
// place along the old membrane. Beneath the endothelium a new membrane has formed. Between the two lie deposits and the arms of mesangial cells.
function emSplit(x,y,px,O,in1,in2,s,id,nuc){
  const m=0.13+0.11*vnoise(s*0.9,id*1.7,2445),fresh=sstep(m+0.02,m-0.02,in2)*sstep(0.18,0.34,in1+in2);
  let D;
  const lump=O?emBeneath(x,y,O,s,id,in1,0.78):in1-0.5;
  if(lump>0&&nuc>0.12&&in2>m*0.8){D=emDeposit(x,y,px,0.74);gLab='Subendothelial deposit'}
  else{
    D=emMesangium(x,y,px,mn(in1,in2-m),nuc,-0.13+(lump>-0.4?0.5*sstep(-0.4,-0.08,lump):0));
    if(gLab==='Mesangial cell')gLab='Interposed mesangial cell'}
  if(fresh>0){D=mix(D,0.415+0.05*(vnoise(x*15,y*15,2446)-0.5)*det(px,0.02,0.08),fresh);if(fresh>0.5)gLab='New basement membrane'}
  return D
}
