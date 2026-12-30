// ===== the glomerular tuft =====
// Each tuft is laid out once, from the place of its corpuscle, and every stain reads the same layout. That is also what the electron microscope
// shows (04c), so a capillary found on H&E is the same capillary there.
// Capillaries lie round the stalks of the mesangium. Both are sites with a radius, in um from the center of the corpuscle, u towards the vascular
// pole. The outline round a lobule is the basement membrane. As in life it surrounds each capillary up to the place where the loop is attached, and
// there passes over the mesangium to the next. Podocytes sit on its outer side, in the urinary space and in the narrow clefts between the loops.
const TFS=10,TFB=5,TFK=2.5,TFM=1.7;   // numbers kept for a site; side of a square of the index; how far (um) two sites of a stalk, and a stalk and a capillary,
// flow together
const tfSlots=[];
let tfT=null;
// tfF: um from the outer face of the basement membrane, negative inside. tfC: the same from the outer face of the nearest capillary (its whole
// circumference, also where it borders on the mesangium). tfG: that capillary.
let tfF=99,tfC=99,tfG=-1,tfM=99;   // tfM: um from the surface of the nearest stalk
function tuftAt(i,j,R,h,pole){
  const n=(i*5+j*11)&31,t=tfSlots[n];
  if(t&&t.i===i&&t.j===j&&t.R===R&&t.pole===pole&&t.of===activeDisease)return tfT=t;
  return tfT=tfSlots[n]=layTuft(i,j,R,h,pole)
}
// A row of random numbers of its own for each tuft and purpose.
function tuftDice(i,j,s){
  let z=hi(i,j,s)|1;
  return ()=>{z^=z<<13;z^=z>>>17;z^=z<<5;return (z>>>0)/4294967296}
}
// How far (um) a point of the tuft lies from the two arterioles and the cells between them, where the section passes through the pole.
function poleRoom(u,v,R){
  const a=u-R,b=abs(v),dx=a+12,dy=b-13,t=0.96*dx+0.28*dy;
  return mn(hyp(dy*0.96-dx*0.28,t<0?t:t>24?t-24:0)-(v>0?13.4:10.6),hyp((a-5)*0.48,v)-11.5)
}
function layTuft(i,j,R,h,pole){
  const rnd=tuftDice(i,j,2201),flat=1+0.24*h2(i,j,89),P=12.3+1.1*rnd(),turn=rnd()*PI,phase=rnd()*TAU,nl=5+floor(rnd()*2.6);
  const T={i,j,R,pole,of:activeDisease,flat,n:0,site:null,w:R+15,m:0,at:null,list:null,cells:null,near:null,wide:null,groups:0,
    // What disease can change: thickness of the basement membrane, of a layer outside it, effacement of the feet, and for each capillary the thickness
    // of a layer under its endothelium and what fills it (FILL). sick: how severely this tuft is affected, 0 to 1. adhere: a scarred
    // lobule. nod: nodules of the stalk. tight: width of the clefts
    // between loops as a share of the normal one. wave: how far (um) the walls are wrinkled. cres, gaps: a crescent and the breaks in the membrane (08gn_crescent.js).
    gbm:0.33,out:0,eff:0,sick:0,tight:1,wave:0,adhere:-2,inn:null,fill:null,nod:null,em:null,cres:null,gaps:null,
    p0:rnd()*TAU,p1:rnd()*TAU,p2:rnd()*TAU,p3:rnd()*TAU};
  // Lobules: one on the stalk in the middle, the others round it.
  const L=[[0.14*R,0]];
  for(let a=0;a<nl;a++){
    const t=phase+TAU*(a+0.46*(rnd()-0.5))/nl,q=R*(0.56+0.08*rnd());
    L.push([q*cos(t),q*sin(t)/flat])}
  const hub=pole?R-34:0.36*R,S=[],c=cos(turn),s=sin(turn),m=Math.ceil(R/P)+2;
  // Where the section passes through the hilum, the stalk and two capillaries meet the arterioles there.
  if(pole)for(const [x,y,r,mes] of [[R-31,-1,4.4,true],[R-23.5,11.6,8.6,false],[R-20.6,-11,7.2,false],[R-42,1,5,true]])
    S.push({x,y,r,a:0.1,b:0.02,t:1+y,l:0,mes,with:-1,held:true,out:0});
  for(let b=-m;b<=m;b++)for(let a=-m;a<=m;a++){
    const p=(a+(b&1)*0.5+0.5*(rnd()-0.5))*P,q=(b*0.866+0.5*(rnd()-0.5))*P,k=rnd(),r=rnd(),f=rnd(),g=rnd(),
      x=p*c-q*s,y=p*s+q*c;
    if(hyp(x,y*flat)>0.97*R-4||pole&&(poleRoom(x,y,R)<7||S.some(z=>z.held&&hyp(z.x-x,z.y-y)<9)))continue;
    let l=0,d=1e9;
    for(let e=0;e<L.length;e++){const o=hyp(x-L[e][0],y-L[e][1])*(e?1:1.1);if(o<d){d=o;l=e}}
    // The stalk of a lobule runs from the hilum to its middle and a little beyond.
    const ax=L[l][0]-hub,ay=L[l][1],al=hyp(ax,ay)||1,t=((x-hub)*ax+y*ay)/(al*al),z=t<0.3?0.3:t>1.2?1.2:t,
      off=hyp(x-hub-z*ax,y-z*ay),mes=off<0.46*P&&k<0.86;
    S.push({x,y,r:mes?3.4+1.6*r:5+3.7*r*r+(f<0.09?2.2:0),a:0.24*(g-0.25),b:0.11*(f-0.5),t:TAU*k*9.7,l,mes,with:-1,held:false,out:k*k})}
  // Some capillaries are cut along their course: two sites share one lumen.
  for(let a=0;a<S.length;a++){
    const A=S[a];
    if(A.mes||A.with>=0||h2(a,i*7+j,2202)>0.44)continue;
    let k=-1,d=1.5*P;
    for(let b=0;b<S.length;b++){const B=S[b],o=hyp(A.x-B.x,A.y-B.y);if(b!==a&&!B.mes&&B.with<0&&B.l===A.l&&o<d){d=o;k=b}}
    if(k>=0){A.with=k;S[k].with=a}}
  tuftSettle(S,R,flat,pole,30);
  const D=tfRule?tuftDice(i,j,2300):null;
  if(D)tfRule.lay(T,S,D);
  packTuft(T,S);
  tuftCells(T,rnd,D);
  return T
}
const FILL={open:0,hyaline:1,scar:2,cells:3,foam:4,amyloid:5,fibrin:6};
let tfRule=null;   // what the disease on view does to a tuft (08gn.js)
// Move the sites until neighbors press against each other. Lobules keep clear of one another, by a little more with a wider cleft. room(x,y): how far
// from the middle a tuft may reach in this direction, if something beside it takes its place.
function tuftSettle(S,R,flat,pole,rounds,cleft=0,room=null){
  // The pairs that can touch, listed once: no site moves far enough to meet another. For each: how far apart they want to be, and how they pull.
  const n=S.length,x=new Float64Array(n),y=new Float64Array(n),I=[],J=[],W=[],K=[];
  for(let a=0;a<n;a++){x[a]=S[a].x;y[a]=S[a].y}
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
    if(abs(x[b]-x[a])>38||abs(y[b]-y[a])>38)continue;
    const A=S[a],B=S[b],same=A.l===B.l,pair=A.with===b;
    I.push(a);J.push(b);K.push(pair?0.27:same?0.035:0);
    W.push((A.r+B.r)*(pair?0.72:same?(A.mes||B.mes?0.9:0.94)-0.012*cleft:1)+(same?0:0.9+cleft+3.6*h2(A.l+B.l,mn(A.l,B.l),2203)**1.5+2.2*h2(a,b,2204)**3))}
  const m=I.length,own=new Float64Array(S.map(q=>q.held?0:1)),lim=new Float64Array(S.map(q=>(0.972-0.085*q.out)*R-q.r));
  for(let q=0;q<rounds;q++){
    for(let k=0;k<m;k++){
      const a=I[k],b=J[k],dx=x[b]-x[a],dy=y[b]-y[a],d=hyp(dx,dy)||0.01,z=W[k]-d,f=z>0?z*0.27:z> -6||K[k]===0.27?z*K[k]:0;
      if(!f)continue;
      const u=dx/d*f,v=dy/d*f,w=own[a]?own[b]?1:2:0;
      x[a]-=u*w;y[a]-=v*w;x[b]+=u*(2-w)*own[b];y[b]+=v*(2-w)*own[b]}
    for(let a=0;a<n;a++)if(own[a]){
      const e=hyp(x[a],y[a]*flat),l=room?mn(lim[a],mx(2,room(x[a],y[a])-S[a].r)):lim[a];
      if(e>l){x[a]*=l/e;y[a]*=l/e}
      if(pole){const g=poleRoom(x[a],y[a],R)-S[a].r-1;if(g<0)x[a]+=mx(g,-5)*0.4}}}
  for(let a=0;a<n;a++){S[a].x=x[a];S[a].y=y[a]}
}
// Number the capillaries, store the sites in a row, lobule by lobule, and list for each square of the index the ones that can matter in it.
function packTuft(T,S){
  S.forEach((q,k)=>{q.k=q.with>=0?mn(k,q.with):k});
  S.sort((p,q)=>p.l-q.l||p.mes-q.mes||p.k-q.k);
  const n=T.n=mn(S.length,250),o=T.site=new Float64Array(n*TFS);let g=-1;
  for(let k=0;k<n;k++){
    const q=S[k],e=k*TFS;
    if(!k||q.k!==S[k-1].k)g++;
    o[e]=q.x;o[e+1]=q.y;o[e+2]=q.r;
    const c2=cos(2*q.t),s2=sin(2*q.t),c3=cos(3*q.t+q.r*7),s3=sin(3*q.t+q.r*7),a=q.mes?0.6*q.a:q.a;
    o[e+3]=a*c2;o[e+4]=a*s2;o[e+5]=q.b*c3;o[e+6]=q.b*s3;
    o[e+7]=g;o[e+8]=q.l;o[e+9]=q.mes?1:0}
  T.groups=g+1;T.inn=new Float32Array(g+1);T.fill=new Uint8Array(g+1);T.nod=[];
  for(let k=0;k<n;k++){const q=S[k],e=o[k*TFS+7];if(q.inn)T.inn[e]=q.inn;if(q.fill)T.fill[e]=q.fill;if(q.nod)T.nod.push(q.x,q.y,q.r)}
  const m=T.m=Math.ceil(2*T.w/TFB),near=new Float32Array(m*m).fill(1e9),each=f=>{
    for(let k=0;k<n;k++){
      const e=k*TFS,x=o[e],y=o[e+1],r=o[e+2]*1.2,z=r+16,
        a0=mx(0,floor((x-z+T.w)/TFB)),a1=mn(m-1,floor((x+z+T.w)/TFB)),b0=mx(0,floor((y-z+T.w)/TFB)),b1=mn(m-1,floor((y+z+T.w)/TFB));
      for(let b=b0;b<=b1;b++)for(let a=a0;a<=a1;a++)f(b*m+a,k,hyp((a+0.5)*TFB-T.w-x,(b+0.5)*TFB-T.w-y)-r)}};
  each((c,k,d)=>{if(d<near[c])near[c]=d});
  // A square lists every site that can matter at one of its points, over the diagonal of the square. Deposits under the endothelium need the distance
  // from the wall far into the lumen, where a neighbor up to 9 um farther away has a say in it.
  const cnt=T.at=new Int32Array(m*m+1),reach=TFB*1.4143+(S.some(q=>q.inn)?10.6:7.5);
  each((c,k,d)=>{if(d<near[c]+reach)cnt[c+1]++});
  for(let c=0;c<m*m;c++)cnt[c+1]+=cnt[c];
  const to=cnt.slice(0,m*m),list=T.list=new Uint8Array(cnt[m*m]);
  each((c,k,d)=>{if(d<near[c]+reach)list[to[c]++]=k})
}
const TFW=0.12;   // half the width of the matrix between a capillary and the stalk
// Half the width of the cleft between two capillaries of a lobule: often just enough for the feet on either side.
function tuftCleft(T,a,b){const h=h2(a+b,mn(a,b)*7+T.i,2207);return T.tight*(0.36+1.1*h*h*h)}
const tfV=new Float64Array(24),tfN=new Float64Array(24);   // the capillaries of a lobule near the point: distance and number
let tfL=-1;   // the lobule nearest the point
function tuftField(T,u,v){
  tfF=tfC=tfM=99;tfG=tfL=-1;
  const a=floor((u+T.w)/TFB),b=floor((v+T.w)/TFB),m=T.m;
  if(a<0||b<0||a>=m||b>=m)return;
  const k=b*m+a,L=T.list,o=T.site;
  let p=T.at[k];const e=T.at[k+1];
  if(p===e)return;
  // Bend everything a little, so that no loop is a perfect round.
  let U=u+0.95*sin(v*0.151+T.p0)+0.5*sin(u*0.27+v*0.19+T.p1),V=v+0.95*sin(u*0.143+T.p2)+0.5*sin(v*0.29-u*0.17+T.p3);
  if(T.wave){const a=T.wave*sin(v*1.31+1.7*sin(u*0.41+T.p2)),b=T.wave*sin(u*1.23+1.7*sin(v*0.37+T.p0));U+=a;V+=b}
  let F=99,cap=99,gr=-1,lo=-1,mes=0,n=0,m1=99;   // m1: the nearest stalk of the lobule at hand
  for(;p<=e;p++){
    let d=0,g=-2,l=-2,z=0;
    if(p<e){
      const q=L[p]*TFS,dx=U-o[q],dy=V-o[q+1],l0=sqrt(dx*dx+dy*dy)+1e-9,c=dx/l0,s=dy/l0,x2=c*c-s*s,y2=2*c*s;
      d=l0-o[q+2]*(1+o[q+3]*x2+o[q+4]*y2+o[q+5]*(x2*c-y2*s)+o[q+6]*(y2*c+x2*s));g=o[q+7];l=o[q+8];z=o[q+9]}
    if(g===gr){cap=sMin(cap,d,8);continue}
    if(gr>=0){
      if(mes)m1=sMin(m1,cap,TFK);else if(n<24){tfV[n]=cap;tfN[n++]=gr}}
    if(l!==lo){
      if(lo>=0){
        // A capillary ends where it meets its neighbor or the stalk. The stalk reaches a little way in between two loops.
        let i=0;for(let k=1;k<n;k++)if(tfV[k]<tfV[i])i=k;
        const c1=n?tfV[i]:99,g1=tfN[i];let own=-99;
        // (a neighbor counts up to 9 um farther away than the wall itself, and fades out before that)
        for(let k=0;k<n;k++)if(k!==i&&tfV[k]-c1<9)own=mx(own,(c1-tfV[k])*0.5+tuftCleft(T,g1,tfN[k])-6*sstep(6.5,9,tfV[k]-c1));
        own=sMax(c1,own,1.5);
        const t=sMax(own,(c1-m1)*0.5+TFW,2.6),z=sMin(own,m1-1.25,TFM);
        if(t<tfC){tfC=t;tfG=g1}
        if(m1<tfM)tfM=m1;
        if(z<F){F=z;tfL=lo}}
      n=0;m1=99;lo=l}
    gr=g;mes=z;cap=d}
  tfF=F
}
// The nuclei of a tuft and the red cells in its capillaries, each placed whole. For each: middle, half axes, direction, kind, stain and how open
// the nucleus is. Kinds: 0 endothelium, 1 mesangium, 2 podocyte, 3 red cell, and in disease
// 4 neutrophil, 5 mononuclear cell, 6 a nucleus breaking up, 7 a cell of a crescent.
const TFC=9;
function tuftCells(T,rnd,D){
  const o=T.site,C=[],R=T.R,add=(x,y,a,b,t,kind,dens,ves)=>C.push(x,y,a,b,cos(t),sin(t),kind,dens,ves);
  const free=(x,y,r)=>{for(let p=0;p<C.length;p+=TFC)if(hyp(C[p]-x,C[p+1]-y)<r+(C[p+6]===3?0.8:0.9)*C[p+2])return false;return true};
  const fits=(x,y,a,b,t,ok)=>{
    const c=cos(t),s=sin(t);
    for(let m=0;m<8;m++){const p=a*cos(m*PI/4),q=b*sin(m*PI/4);tuftField(T,x+p*c-q*s,y+p*s+q*c);if(!ok())return false}
    return true};
  for(let k=0;k<T.n;k++){
    const e=k*TFS,x=o[e],y=o[e+1],r=o[e+2],q=rnd(),f=rnd(),g=rnd(),z=rnd();
    if(o[e+9]){ // one or two nuclei in the matrix of a stalk
      if(D&&tfRule.stalk&&T.sick){tfRule.stalk(T,D,x,y,r,add,free);continue}
      const n=r>4.5&&q<0.42?2:q<0.9?1:0,t=f*TAU;
      for(let m=0;m<n;m++){
        const w=n>1?2.75*(m*2-1):0.5*(g-0.5),a=2.55+0.75*rnd();
        add(x+w*cos(t),y+w*sin(t),a,a*(0.66+0.2*z),t+PI/2+0.7*(rnd()-0.5),1,1.75+0.35*z,0.3)}
      continue}
    const what=T.fill[o[e+7]];
    if(what&&what!==FILL.cells)continue;
    // The endothelial nucleus lies against the wall, more often on the side of the stalk.
    let side=g*TAU,near=1e9;
    for(let m=0;m<T.n;m++){const w=m*TFS;if(o[w+9]&&o[w+8]===o[e+8]){const d=hyp(o[w]-x,o[w+1]-y);if(d<near){near=d;if(f<0.72)side=atan2(o[w+1]-y,o[w]-x)+1.5*(g-0.5)}}}
    if(q<0.62&&r>4.2){
      const c=cos(side),s=sin(side),a=2.5+0.9*z,b=1.2+0.45*f;
      let d=r;
      for(let m=0;m<5;m++){tuftField(T,x+d*c,y+d*s);d-=(tfC+b+0.22+T.gbm+T.inn[o[e+7]])*0.95}
      let ok=d>1.2;
      for(let p=0;p<C.length&&ok;p+=TFC)ok=hyp(C[p]-x-d*c,C[p+1]-y-d*s)>4.6;
      if(ok&&fits(x+d*c,y+d*s,a*0.92,b*0.9,side+PI/2,()=>tfC< -0.3))add(x+d*c,y+d*s,a,b,side+PI/2,0,1.95+0.25*g,0.22)}
    if(D&&tfRule.loop&&T.sick&&tfRule.loop(T,D,x,y,r,o[e+7],add,free))continue;
    if(z<0.44&&h2(o[e+7],T.i*7+T.j,2205)>=0.17){ // red cells
      const n=1+floor(rnd()*3.2*sstep(4.5,8,r));
      for(let m=0;m<n;m++){
        const t=rnd()*TAU,d=rnd()*mx(0,r-3.2),X=x+d*cos(t),Y=y+d*sin(t);
        tuftField(T,X,Y);
        const w=mn(3.35,-tfC-0.62-T.gbm-T.inn[o[e+7]]);let ok=w>2.7;
        if(ok)ok=free(X,Y,w);
        if(ok)add(X,Y,w,w,t*3,3,rnd(),0)}}}
  // Podocytes: from a scatter of places in the urinary space each moves to its distance from the membrane, and stays if there is room.
  const n=Math.ceil(R/9.5);
  for(let b=-n;b<=n;b++)for(let a=-n;a<=n;a++){
    let x=(a+rnd())*9.5,y=(b+rnd())*9.5;const f=rnd(),g=rnd(),r=3.05+0.75*f;
    if(hyp(x,y*T.flat)>R)continue;
    let c=1,s=0;
    for(let m=0;m<7;m++){
      tuftField(T,x,y);const F=tfF;if(F>30)break;
      tuftField(T,x+0.2,y);const p=(tfF-F)/0.2;tuftField(T,x,y+0.2);const q=(tfF-F)/0.2,l=hyp(p,q)||1;
      c=p/l;s=q/l;const d=mx(-4,mn(4,r+0.95+T.out-F));x+=d*c;y+=d*s}
    tuftField(T,x,y);
    if(tfF<r+0.35+T.out||tfF>r+2+T.out||hyp(x,y*T.flat)>R-r-2.5||T.pole&&poleRoom(x,y,R)<r+1.5||T.cres&&crescentIn(T,x,y)>-r-1.2)continue;
    let ok=true;
    for(let p=0;p<C.length&&ok;p+=TFC)if(C[p+6]===2)ok=hyp(C[p]-x,C[p+1]-y)>13;
    if(ok&&fits(x,y,r*1.05,r*0.8,atan2(s,c)+PI/2,()=>tfF>0.25))add(x,y,r*1.04,r*(0.72+0.16*g),atan2(s,c)+PI/2+0.5*(g-0.5),2,1.55+0.3*f,0.62)}
  if(D&&tfRule.after&&T.sick)tfRule.after(T,D,add,free);
  T.cells=new Float64Array(C);
  T.near=listCells(T,TFN)
}
// List for each square of the index the cells that can matter in it. more: how far (um) each kind is felt beyond its outline, a podocyte from its middle.
// Under the electron microscope the cytoplasm round a nucleus counts as well.
const TFN=[1,1,10,1,1.6,1.6,1.6,8],TFN_EM=[1.9,2.3,11.1,1,1.6,1.6,1.6,8];
function listCells(T,more){
  const C=T.cells,m=T.m,N=C.length/TFC,at=new Int32Array(m*m+1),each=f=>{
    for(let k=0;k<N;k++){
      const e=k*TFC,z=more[C[e+6]]+(C[e+6]===2?0:C[e+2]);
      for(let b=mx(0,floor((C[e+1]-z+T.w)/TFB));b<=mn(m-1,floor((C[e+1]+z+T.w)/TFB));b++)
        for(let a=mx(0,floor((C[e]-z+T.w)/TFB));a<=mn(m-1,floor((C[e]+z+T.w)/TFB));a++)f(b*m+a,k)}};
  each(c=>at[c+1]++);
  for(let c=0;c<m*m;c++)at[c+1]+=at[c];
  const to=at.slice(0,m*m),list=new Uint16Array(at[m*m]);
  each((c,k)=>{list[to[c]++]=k});
  return {at,list}
}
const TFE=0.188,TFH=0.088,TFR=0.02,TFM0=[0.092,0.056,0,0,0];   // the tuft from far off, the mean of the near view, and what it takes up of each renal stain
// The layer under the endothelium of capillary g. A split wall closes again in places.
function tuftInner(T,u,v,g){const t=T.inn[g];return t?t*(tfRule.split||tfRule.pale?0.16+1.34*sstep(0.22,0.66,vnoise(u*0.12+g*2.3,v*0.12,2434)):1+0.55*sin(0.23*u+0.31*v+g)):0}
// The two to four linked lobes of a neutrophil's nucleus, cut through. z: a number of its own.
function pmnNucleus(dx,dy,z,px){
  const n=2+((z>>>4)%3),t=(z&255)/255*TAU,step=n>3?1.35:n>2?1.62:1.9,bend=1.25+0.9*((z>>>9)&7)/7;let d=-9;
  for(let k=0;k<n;k++){
    const a=t+(k-(n-1)/2)*step/bend*1.02,q=((z>>>(12+3*k))&7)/7,r=1.02+0.34*q;
    d=-sMin(-d,hyp(dx-bend*(cos(a)-0.45*cos(t)),(dy-bend*(sin(a)-0.45*sin(t)))*(1+0.16*(q-0.5)))-r,0.55)}
  return d
}
// A share c of the point lies in the tuft (i,j), a share rest in tissue of the stain (e,h).
function tuftFar(x,y,px,i,j,name,c,rest,e=0.02,h=0){
  const f=tfRule?tfRule.far(i,j):null;
  oE+=rest*e+c*(f?f[0]:TFE);oH+=rest*h+c*(f?f[1]:TFH);oR+=c*(f?f[2]:TFR);
  if(name||c>0.5)gLab=f?f[3]:name||'Glomerular tuft';
  if(renalStain)oMarker=oMarker*(1-c)+c*(f?tfRule.mark:TFM0)[renalStain-1];
  if(f&&tfRule.amy)amyloidDeposit(x,y,px,c*tfRule.cover(i,j));
  if(stainMode==='em')oMarker=1.035+0.40*oE+0.50*oH+0.62*oR+0.09*c   // the near view of a tuft is a little denser than its eosin suggests
}
// A thin line that fills a share c of a pixel lets the light through beside it. As a stain of the whole pixel it counts for less than its share, the more
// so the darker it is (absorbance a). So the tuft keeps its tone while its lines blur.
function inkShare(c,a){return c<=0?0:-Math.log(1-mn(1,c)*(1-exp(-a)))/a}
function tuftLoops(x,y,px,r,pole,u,v){
  if(px>=9){ // no single loop can be seen
    const hull=aa(0.95*r-hyp(u,v*glFlat),px);
    gLab=hull>0.5?'Glomerular tuft':'Urinary space';tuftFar(x,y,px,glI,glJ,0,hull,1-hull);
    return}
  if(stainMode==='em')return emTuft(x,y,px,u,v);
  const w=det(px,1.25,9),T=tfT;
  tuftField(T,u,v);
  const F=tfF-T.out,C=tfC,g=tfG,sick=T.sick,what=g<0?0:T.fill[g],deep=tfM,
    cr=T.cres?mn(crescentIn(T,u,v),F-1.1):-99,gap=T.gaps?crescentGap(T,u,v,px):0;   // cr: um inside a crescent
  if(F>14&&cr<-px-1){gLab='Urinary space';oE+=0.02;return}
  // From far off the clefts between the loops belong to the tuft.
  const f=sick?tfRule.far(glI,glJ):null,hull=mx(aa(3.4-F,px),aa(cr+1,px)),farE=f?f[0]:TFE,farH=f?f[1]:TFH,farR=f?f[2]:TFR;
  const mes=speck(x*0.31,y*0.31),fine=secFibre*speck(x*1.7,y*1.7),
    // a layer under the endothelium is thicker on one side of the loop
    inn=g<0?0:tuftInner(T,u,v,g),
    inside=aa(-F-0.05,px+0.12),lumen=aa(-C-0.45-T.gbm-inn,px+0.16),foot=aa(0.42+0.16*mes-F,px+0.3)-inside,
    wide=T.out+T.gbm-0.33,wall=line(abs(F+0.2+0.5*wide),0.36+0.5*wide,px+0.2)*(1-gap),
    cut=h2(g,T.i*7+T.j,2205),haze=what===FILL.cells?0.20:cut<0.17?0.13+0.9*cut+0.05*mes+0.05*fine:0.035,
    // the mesangium proper, between the walls of the loops
    stalk=c01(inside-lumen)*aa(mn(C+0.3,-F-0.5-wide),px+0.5);
  let ground=0.55+0.1*mes+0.1*fine,solid=0,dep=0,ring=0,twin=0,fib=0;   // twin: a second membrane beneath the endothelium, fib: fibrin
  if(sick){
    for(let k=0;k<T.nod.length;k+=3){ // layers in a nodule
      const d=hyp(u-T.nod[k],v-T.nod[k+1]),t=T.nod[k+2];
      if(d<t+1)ring=mx(ring,sstep(t+1,t-3,d)*(0.5+0.5*sin(d*1.35+3.4*mes+5*vnoise(u*0.09,v*0.09,2215)+k)))}
    if(what&&what!==FILL.cells)solid=lumen;
    if(inn)dep=c01(aa(-C-0.2-T.gbm,px+0.2)-lumen);
    if(inn&&tfRule.split)twin=line(abs(C+0.28+T.gbm+inn),0.17,px+0.18)*sstep(0.24,0.36,vnoise(u*0.17+g*3.1,v*0.17,2431))*sstep(0.25,0.5,inn);
    if(T.gaps)fib=mx(gap*inside,(1-inside)*crescentFibrin(T,u,v));
    if(what===FILL.fibrin)fib=mx(fib,solid)}
  const open=lumen-solid,scar=sick&&tfL===T.adhere;
  let e=0.02*(1-inside)+0.3*foot+(inside-lumen)*ground+haze*open+(0.3+0.12*sstep(0.2,0.6,wide))*wall,
    h2o=(inside-lumen)*0.07+0.02*foot,n=0,red=0,
    part=open>0.5?'Glomerular capillary':inside>0.5?C< -0.02?'Glomerular capillary wall':'Mesangium':'Urinary space';
  if(sick){
    e+=stalk*(scar?0.17:tfRule.matrix)*(1-0.4*ring);if(scar&&stalk>0.5)part=tfRule.names.scar;
    if(dep){e+=dep*((tfRule.split?0.36:tfRule.pale||0.62)+0.1*mes)+0.26*twin;if(dep>0.5)part=tfRule.names.inn}
    if(solid){
      const c=what===FILL.foam?0.24+0.16*speck(x*0.9,y*0.9):what===FILL.hyaline?1.02+0.06*mes:0.72+0.12*mes+0.12*fine;
      e+=solid*c;h2o+=solid*(what===FILL.hyaline?0.03:0.07);
      if(solid>0.5)part=tfRule.names[what===FILL.foam?'foam':what===FILL.hyaline?'hyaline':'scar']}
    if(ring||T.nod.length&&deep<0)if(stalk>0.5)part=tfRule.names.nodule||part
  }
  const a=floor((u+T.w)/TFB),b=floor((v+T.w)/TFB),k=b*T.m+a,Q=T.cells,near=T.near;
  let cell=0;   // how much of the point a nucleus or a cell covers, for the stains of the membrane
  if(cr>-px-1){ // the cells of a crescent, pale and close together, with clefts between them
    crescentBend(u,v,px);
    for(let p=near.at[k];p<near.at[k+1];p++){const q=near.list[p]*TFC;if(Q[q+6]===7)crescentNear(u-Q[q],v-Q[q+1],Q,q)}
    // Their borders are faint. Only in places do they come apart.
    const c=aa(cr,px+0.5)*(1-inside),b=(crN2-crN1)*0.5+0.35*mes,body=aa(mn(b+0.5-2.1*sstep(0.50,0.80,vnoise(x*0.085,y*0.085,2425)),8.4-crN1),px+0.5);
    e=mix(e,mix(0.045,0.37+0.09*mes+0.07*fine-0.07*line(mx(0,b),0.35,px+0.3)+0.10*sstep(3.6,2.2,crN1),body),c);h2o=mix(h2o,0.06*body,c);
    if(c>0.5)part=tfRule.names.crescent}
  if(fib){const k=tfRule.pale?1.14:1;e=mix(e,k*0.93+0.16*mes+0.20*(vnoise(x*0.9+0.5*y,y*0.35,2435)-0.5)+0.12*fine,fib);h2o*=1-0.7*fib;red=(k>1?0.21:0.10)*fib;if(fib>0.5)part=tfRule.names.fibrin}
  if(a>=0&&b>=0&&a<T.m&&b<T.m)for(let p=near.at[k];p<near.at[k+1];p++){
    const c0=near.list[p],q=c0*TFC,dx=u-Q[q],dy=v-Q[q+1],kind=Q[q+6];
    if(kind===3){
      const z=hi(c0,T.i*3+T.j,2210),t=redCut(dx*Q[q+4]+dy*Q[q+5],dy*Q[q+4]-dx*Q[q+5],px,Q[q+2],z,0.93);
      if(redSection.mask>0){red=mx(red,1.4*t);e*=1-0.6*redSection.mask;cell=mx(cell,redSection.mask)}
      continue}
    if(kind===4){
      const z=hi(c0,T.i*3+T.j,2211),c=aa(3.75-hyp(dx,dy)+0.4*mes,px+0.3),d=pmnNucleus(dx,dy,z,px),t=aa(d,px+0.08);
      if(c>0){e=mix(e,0.26+0.08*fine,0.8*c);cell=mx(cell,c)}
      if(t>0){const m=t*(2.3+0.25*fine);if(m>n)n=m;e=mix(e,0.2,t)}
      if(c>0.5)part=tfRule.names.pmn||'Neutrophil';
      continue}
    if(kind===6){
      const d=0.9-hyp(dx,dy)*0.27+1.25*speck(x/1.14,y/1.13),t=aa(d,px+0.2)*aa(Q[q+2]-hyp(dx,dy),px);
      if(t>0){n=mx(n,2.6*t);if(t>0.4)part='Karyorrhexis'}
      continue}
    if(kind===2){
      // Pale cytoplasm round the nucleus. It reaches down to the loop and thins out along it.
      const c=Q[q+4],s=Q[q+5],l=hyp(dx,dy)/9.6,X=(dx*c+dy*s)/(Q[q+2]+1.25),Y=(dy*c-dx*s)/(Q[q+3]+1.1),
        d=sMin((hyp(X,Y)-1)*(Q[q+3]+1.1),l<1?F-2.6*(1-l*l):F+9*(l-1),3.4)+0.5*speck(x*0.3+7,y*0.3),body=aa(-d,px+0.4)*(1-inside)*(1-0.6*foot);
      e+=body*(0.2+0.06*mes);h2o+=0.05*body;
      if(body>0.5)part='Podocyte'}
    if(kind===5){
      const c=aa(Q[q+2]+1.15+0.3*mes-hyp(dx,dy),px+0.3);
      if(c>0){e=mix(e,0.36+0.06*mes,0.85*c);cell=mx(cell,c);if(c>0.5)part=tfRule.names.mono||part}}
    const t=nucl(dx,dy,Q[q+2],Q[q+3],Q[q+4],Q[q+5],px,Q[q+7],Q[q+8]);
    if(t>0){n=mx(n,t);e=mix(e,0.34,nM);cell=mx(cell,nM);if(nM>0.5)part=kind===2?'Podocyte':kind===5?part:kind===7?tfRule.names.crescent:kind?'Mesangium':'Glomerular capillary'}}
  if(sick&&tfRule.part)part=tfRule.part(part,n);
  gLab=px<3?part:hull<0.5?'Urinary space':f?f[3]:'Glomerular tuft';
  if(renalStain){
    let m=0;
    if(renalStain<3){
      // Membrane and matrix take the stain, cells and deposits do not.
      const skin=line(abs(tfF+0.5*T.gbm),0.17+0.5*T.gbm,px+0.18)*(1-gap),tube=line(abs(C+0.1),0.2,px+0.3)*0.45,black=renalStain===2;
      m=mx(inkShare(mx(skin,tube),black?2.75:1.45),stalk*(ring?black?0.44+0.26*ring+0.06*mes:0.60+0.24*ring+0.05*mes:(black?sick?0.46:0.38:sick?0.70:0.60)+0.13*mes+0.1*fine));
      if(solid)m=mx(m,solid*(what===FILL.foam?0.08:what===FILL.fibrin?black?0.03:0.30:what===FILL.hyaline?black?0.12:0.8:0.85+0.1*mes));
      if(dep)m=mx(m,dep*(tfRule.pale?0.05:black?tfRule.split?0.05:0.10:tfRule.split?0.20:0.62));
      if(twin)m=mx(m,inkShare(twin,black?2.75:1.45));
      if(fib)m=mx(m,fib*(black?0.02:0.28));
      if(sick&&tfRule.silver)m=tfRule.silver(x,y,px,u,v,m,T);
      m*=1-0.94*cell
    }else if(sick&&tfRule.glow)m=tfRule.glow(x,y,px,T,tfF,C,stalk,dep,solid,what)*(1-cell)*(1-gap);
    const mean=(f?tfRule.mark:TFM0)[renalStain-1];
    oMarker=mix(hull*mean,m,w)}
  oE+=mix(0.02+hull*(farE-0.02),e,w);oH+=mix(hull*farH,h2o+n,w);oR+=mix(hull*farR,red,w);
  if(sick&&tfRule.amy){
    const amy=c01(stalk+dep+solid)*(1-c01(cell*1.2));
    if(renalStain)oMarker*=1-0.82*amy;   // amyloid hardly takes PAS and does not take silver
    amyloidDeposit(x,y,px,mix(hull*tfRule.cover(glI,glJ),amy,w))}
}
