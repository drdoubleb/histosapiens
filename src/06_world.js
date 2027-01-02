// ===== anatomy: a coronal whole-mount, all coordinates in mm (x: midline 0, viewer's left negative; y: vertex 0, soles 1753) =====
const S={},PL=[];let ORG=[],seedOff=0;
function SP(pts,band,arc,h){return mkShape(crSpline(pts,true,1.2),band,h,arc)}
function EL(cx,cy,rx,ry,rot,band,arc){return mkShape(ellP(cx,cy,rx,ry,rot),band,0,arc)}
function ST(pts,R,band,arc,fine){return mkShape(strokeP(pts,R,0,fine),band,0,arc)}
// Redraw a stretch of a stroke's outline (ST, without `fine`), leaving the rest of it, and the grid it is measured on, exactly as they were: each
// point of either side moves sideways by f(y, side, x) mm (side -1: the side of lesser x; +1: the other), which must be 0 beyond the stretch and come
// to it smoothly. Distance along the outline is counted as it was outside each redrawn stretch, and in proportion within it (fm: from the new
// count to the old), so the wall's pattern elsewhere stays exactly where it was and runs on through the stretch without a step.
function reshape(o,f){const sh=o.sh,P=sh.poly.slice(),n=P.length/2,nc=(n-22)/2,mv=[[n,-1],[n,-1]];   // (a stroke's outline: one side, eleven points of the end cap, the other side, eleven of the start cap)
  let ya=1e9,yb=-1e9;
  for(let i=0;i<n;i++){const sd=i<nc?-1:i>=nc+11&&i<2*nc+11?1:0;if(!sd)continue;const dx=f(P[i*2+1],sd,P[i*2]);if(dx){P[i*2]+=dx;const m=mv[sd<0?0:1];if(i<m[0])m[0]=i;if(i>m[1])m[1]=i}}
  const N=mkShape(P,sh.band,sh.h,false,[sh.x0,sh.y0]),cn=new Float64Array(n+1),co=sh.cum,K=[0,0];
  for(let i=0;i<n;i++){const j=(i+1)%n;cn[i+1]=cn[i]+hyp(P[j*2]-P[i*2],P[j*2+1]-P[i*2+1])}
  for(const [a,b] of mv)if(b>=0){K.push(cn[a-1],co[a-1],cn[b+1],co[b+1]);for(let i=a-1;i<=b+1;i++){const y=P[i*2+1];if(y<ya)ya=y;if(y>yb)yb=y}}
  K.push(cn[n],co[n]);   // (the two counts agree, but for a constant, outside the stretches)
  const fm=a=>{let i=2;while(i<K.length-2&&a>K[i])i+=2;const a0=K[i-2],b0=K[i-1];return b0+(a-a0)*(K[i+1]-b0)/(K[i]-a0||1)};
  // Distance along the outline is kept from the old outline wherever it cannot have changed: further than the band from every redrawn segment.
  // Within that, it is found again exactly as mkShape finds it but kept in full, then counted as before and stored as mkShape stores it, so that
  // outside the stretches each point of the grid is exactly what it was. (Only those rows are measured again: this runs too seldom to be
  // compiled, and the whole grid took eight times as long as making the shape.)
  const {x0,y0,h,nx,ny,band}=N,same=x0===sh.x0&&y0===sh.y0&&nx===sh.nx&&ny===sh.ny,bc=Math.ceil(band/h)+1,
    r0=same?Math.max(0,floor((ya-band-y0)/h)-1):0,r1=same?Math.min(ny-1,Math.ceil((yb+band-y0)/h)+1):ny-1,o0=r0*nx,
    d2=new Float32Array((r1-r0+1)*nx).fill(band*band),ss=new Float64Array(d2.length);
  N.cs=same?sh.cs:new Float32Array(nx*ny).fill(1);N.sn=same?sh.sn:new Float32Array(nx*ny);
  for(let i=0;i<n;i++){const j=(i+1)%n,ax=P[i*2],ay=P[i*2+1],bx=P[j*2],by=P[j*2+1],ex=bx-ax,ey=by-ay,el2=ex*ex+ey*ey||1e-12;
    const gy0=Math.max(r0,floor((mn(ay,by)-y0)/h)-bc),gy1=Math.min(r1,Math.ceil((mx(ay,by)-y0)/h)+bc);if(gy0>gy1)continue;
    const gx0=Math.max(0,floor((mn(ax,bx)-x0)/h)-bc),gx1=Math.min(nx-1,Math.ceil((mx(ax,bx)-x0)/h)+bc);
    for(let gy=gy0;gy<=gy1;gy++)for(let gx=gx0;gx<=gx1;gx++){const px=x0+gx*h-ax,py=y0+gy*h-ay;let t=(px*ex+py*ey)/el2;t=t<0?0:t>1?1:t;
      const dx=px-t*ex,dy=py-t*ey,dd=dx*dx+dy*dy,k=gy*nx+gx-o0;if(dd<d2[k]){d2[k]=dd;ss[k]=cn[i]+t*sqrt(el2)}}}
  for(let k=0;k<ss.length;k++){const a=Math.fround(fm(ss[k]))/sh.L*TAU;N.cs[k+o0]=cos(a);N.sn[k+o0]=sin(a)}
  N.L=sh.L;N.poly=P;N.cum=cn;o.sh=N;return o}
// The same outline measured further from it (band, mm), on the same grid: within the old band, at grid points, the distances are exactly what they
// were. (A shape knows its distance only as far as its band, and keeps its own band so that what is drawn from it elsewhere does not change.)
// Given h, it is measured on a grid that fine instead (a small outline's own grid can be much finer than a copy needs, and the cost goes with
// the band over the grid, squared).
const widen=(sh,band,arc,h)=>mkShape(sh.poly,band,h||sh.h,arc,[sh.x0,sh.y0]);
// A vessel and its siblings meet their parent through a rounded mouth. In the shared wall (o.vj) the branch takes
// on the parent's wall at its mouth and eases back to its own over the first few millimetres (bx: where, mm; K: the rounding, um; ml: the easing;
// wb: range from the parent, mm, or its precomputed wider grid; gm, gp: deeper than the rounding in the parent's lumen,
// the point is the parent's, which then need not look at the branch at all).
// Each now reaches further from its outline than its wall (ext; o.reach, um): as far as the rounded corner carries the wall. The kidney gives way
// to the branch only as far as its own wall (uR). Keep the greatest reach at any mouth, including where the left renal vein itself
// receives a tributary. (The list keeps the box round all of a vessel's mouths, and the least gm: see vjF.)
function jn(P,Q,bx,K,ml,wb){
  (P.vj||(P.vj=[])).push({o:Q,bx,K,t:0,ml:0,gm:-K-10});Q.vj=[{o:P,bx,K,t:1,ml,gp:-K-10,wsh:typeof wb==='number'?widen(P.sh,wb,false):wb}];Q.uR=Q.w/1000;Q.reach=P.w+K/4;Q.ext=Q.reach/1000+0.02;
  P.reach=mx(P.reach||0,P.w+K/4);P.ext=P.reach/1000+0.02;for(const o of [P,Q]){const V=o.vj,f=(g,k)=>g(...V.map(k));V.m=f(Math.min,J=>J.gm===undefined?-1e9:J.gm);V.x0=f(Math.min,J=>J.bx[0]);V.y0=f(Math.min,J=>J.bx[1]);V.x1=f(Math.max,J=>J.bx[2]);V.y1=f(Math.max,J=>J.bx[3])}}
// Several outlines taken together as one (P, with a fillet of k mm in each angle where two of them meet): the one closed outline round them
// all, as a shape (band, hf: its band and its grid, mm). The field is the least of their distances, eased where two are nearly as near; its
// zero line is followed on a grid of h mm (contour), from where it crosses a row through the middle of the first of them. Distance along the
// outline is counted from its point nearest (ax, ay): the place where a pattern drawn along it starts again, best put where something hides it.
function unite(P,k,h,band,hf,ax,ay){let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
  for(const s of P){x0=mn(x0,s.bx0);y0=mn(y0,s.by0);x1=mx(x1,s.bx1);y1=mx(y1,s.by1)}
  x0-=3*h;y0-=3*h;const nx=Math.ceil((x1-x0)/h)+4,ny=Math.ceil((y1-y0)/h)+4,j=Math.round(((P[0].by0+P[0].by1)/2-y0)/h);let b=[];
  for(const p of contour(n=>{const X=x0+n%nx*h,Y=y0+floor(n/nx)*h;let v=sdf(P[0],X,Y);for(let i=1;i<P.length;i++)v=sMin(v,sdf(P[i],X,Y),k);return v},nx,ny,x0,y0,h,
    (val,st)=>{for(let i=0;i<nx-1;i++)if(val(j*nx+i)<0!==val(j*nx+i+1)<0)st.push(j*nx+i)}))if(p.length>b.length)b=p;   // (the longest: the outer one)
  b=thin(b,0.0007);let m=0,q=1e9;for(let i=0;i<b.length;i+=2){const d=hyp(b[i]-ax,b[i+1]-ay);if(d<q){q=d;m=i}}
  return mkShape(b.slice(m).concat(b.slice(0,m)),band,hf,true)}
const bump=(y,c,h)=>{const u=(y-c)/h;return u>-1&&u<1?(1-u*u)*(1-u*u):0};   // a smooth rise and fall, 1 at c, 0 beyond h either side
function add(name,sh,ext,fn,extra){const o=Object.assign({name,sh,ext,fn},extra||{});ORG.push(o);return o}
// Tube organs take the seed of their patterns from their place in the list, so an organ added later in the project is passed through NEW(),
// which keeps every older organ's seed, and with it its exact appearance, as it was.
function NEW(o){seedOff++;return o}
function tubeOrg(name,sh,kind,p){
  const L=sh.L*1000,o=Object.assign({name,sh,fn:tube,kind,seed:300+ORG.length-seedOff,vil:0,fA:0,fP:1,fN:2,axial:false,sero:true,tsm:400,tmp:700,tad:150,hold:null,fix:null,low:null,thin:null,tall:null,tilt:null,ends:null,folds:null,joins:null,bare:null,cs:1,wrap:0,seam:0,calm:0,bend:null,tight:0,flat:null},p);
  if(o.fA){o.fN=Math.max(2,2*Math.round(L/o.fP/2));o.fP=L/o.fN}
  o.cP=L/Math.max(1,Math.round(L/3800));
  if(o.ext===undefined)o.ext=(o.tm+o.tsm+o.tmp+o.tad)/1000;
  o.jm=(o.fA+o.vil)/1000+0.25;   // how far its mucosa reaches into its own lumen (see `join` in the sampler)
  if(o.muc===mucSmall){o.bend=smoothCount(sh);o.calm=foldCalm(o)}
  ORG.push(o);return o;
}
// The original forearm shafts run about 0.16 mm laterally per mm down the slide.
// Bringing the elbow 8 mm medially adds that much lean over the 98 mm from the necks to y 740.
// Continue on the same line through the wrist. Both the elbow and the hand use this slope.
const ACS=8,ALF=[642,12],forearmLean=ACS/(740-ALF[0]),forearmSlope=0.16+forearmLean;
// Shallow grooves between haustra draw the entire wall inward at selected
// semilunar folds. Stagger the grooves on opposite walls and leave the ends
// alone where the flexures, terminal ileum and sigmoid meet the colon.
// Count arc length on the original sides so crypts and ganglia well away
// from a groove stay in place. flat: how deep the closed lower end is, of a half circle (1). Inside the next stretch of colon
// it has to stay clear of the folds of that one.
function haustra(path,radii,outer,inner,flat){
  const p=strokeP(path,radii,0,true),n=p.length/2,q=p.slice(),c=new Float64Array(n+1);
  for(let i=0;i<n;i++){
    const j=i*2,k=(j+2)%p.length,x=p[j],y=p[j+1],side=abs(x)>124;
    c[i+1]=c[i]+hyp(p[k]-x,p[k+1]-y);
    for(const [level,w,h] of side?outer:inner){
      const u=(y-level)/w;
      if(abs(u)<1)q[j]+=(side?-1:1)*Math.sign(x)*h*(1-u*u)**3
    }
    const end=path[path.length-1][1];
    if(flat&&y>end)q[j+1]=end+(y-end)*flat
  }
  // Anchor the grid to the original outermost point. The height and
  // hence the sampling interval do not change with these lateral grooves.
  let x0=1e9,y0=1e9,y1=-1e9;
  for(let i=0;i<p.length;i+=2){x0=mn(x0,p[i]);y0=mn(y0,p[i+1]);y1=mx(y1,p[i+1])}
  const h=(y1-y0)/220,pad=4.5+2*h;
  const sh=mkShape(q,4.5,h,true,[x0-pad,y0-pad],c,c[n]);sh.cum=c;return sh
}
// Where bowel lies against a bone its wall gives way, so that all its coats and some fat fit between them. Each point of the outline nearer to the bone than room (mm) moves
// straight away from it, to that distance. Those up to 2.5 mm farther off move a little, so that the wall turns gently: at a corner of the outline the crypts on a tall fold would be
// counted from two places at once. Places along the wall are counted as before, and so its crypts, folds and ganglia stay where they were.
function yieldTo(sh,bone,room){
  const P=sh.poly,C=sh.cum,n=P.length/2,k=2.5,q=[],c=[],near=i=>sdf(bone,P[2*i],P[2*i+1])<room+k+0.5;
  for(let i=0;i<n;i++){
    const j=(i+1)%n,ex=P[2*j]-P[2*i],ey=P[2*j+1]-P[2*i+1],m=near(i)||near(j)?Math.ceil(hyp(ex,ey)/0.3):1;
    for(let h=0;h<m;h++){q.push(P[2*i]+ex*h/m,P[2*i+1]+ey*h/m);c.push(C[i]+(C[i+1]-C[i])*h/m)}}
  c.push(C[n]);
  for(let i=0;i<q.length;i+=2){
    const f=sdf(bone,q[i],q[i+1]),e=room-f;
    if(e<=-k)continue;
    sdfD(bone,q[i],q[i+1],f);
    const d=(e<k?(e+k)*(e+k)/(4*k):e)/(hyp(sgX,sgY)||1);
    q[i]+=sgX*d;q[i+1]+=sgY*d}
  const r=mkShape(q,sh.band,sh.h,true,[sh.x0,sh.y0],c,sh.L);r.cum=c;return r
}
// The outline p of a tube whose far end has moved (L: how long the outline was, mm). Both walls are counted as before as far as they stayed where they were, and so is
// everything laid out along them. What they have gained or lost is taken up at one point of the closed end, the one nearest (X, Y), inside the lumen of the next tube.
function endMoved(p,band,L,X,Y){
  const c=polyCount(p),n=p.length/2,d=L-c[n];let k=0,b=1e9;
  for(let i=0;i<n;i++){const e=hyp(p[2*i]-X,p[2*i+1]-Y);if(e<b){b=e;k=i}}
  for(let i=k+1;i<=n;i++)c[i]+=d;
  const r=mkShape(p,band,0,true,null,c,L);r.cum=c;r.hid=[X,Y];return r   // (hid: see foldCalm)
}
function buildCoronal(){
  ORG=[];seedOff=0;
  const half=[[0,0],[38,5],[65,32],[77,78],[76,122],[70,158],[62,190],[54,212],[51,238],[53,266],
    [80,286],[135,296],[190,308],[226,336],[241,392],[249,470],[251,560],[262,640],[274,720],[280,790],
    [292,832],[300,884],[298,936],[284,968],[262,972],[244,940],[236,880],[232,802],
    [218,722],[204,642],[196,572],[186,502],[178,442],[171,402],[165,388],
    [159,412],[157,470],[156,540],[154,610],[156,680],[164,750],[175,820],[181,880],
    [179,960],[171,1060],[159,1160],[149,1240],[146,1300],[150,1370],[142,1460],[124,1560],[116,1630],
    [122,1690],[140,1725],[136,1749],[100,1753],[70,1741],[62,1700],
    [64,1640],[66,1560],[64,1460],[62,1360],[56,1280],[52,1220],[46,1130],[38,1030],[27,953],[0,926]];
  S.body=widenArms(crSpline(mirrorHalf(half),true,2),22,2);   // the arms and the heels are fitted to their bones below (06c, 06e)
  // Where which hair grows (see the kinds of hair, HKP): the scalp; on the side of the face, the jaw and the upper neck the beard in the male and, over the
  // same ground, sebaceous follicles in the female; coarse hair in the vault of the armpit and round the perineum; body hair on the forearm and the leg, finer and sparser in the female, and
  // in the male on the upper arm and thigh too; vellus everywhere else.
  S.body.hz=hairZones(S.body,(sx,X,Y)=>{const ax=abs(X)-(abs(X)>165?armLeanO(Y):0);   // (the arm is asked about where it lay before it leaned: the zones are given by place)
    if(Y<98&&ax<90)return 3;
    if(Y<228)return Y<118?1:sx?8:5;
    if(Y<300)return 1;
    if(ax>150&&ax<186&&Y>378&&Y<428)return 4;
    if(ax<48&&Y>895&&Y<962)return 4;
    if(ax>186&&Y<1000)return sx?2:Y>560?9:1;
    if(Y<880)return 1;
    if(Y<1240)return sx?2:1;
    if(Y<1640)return sx?2:9;
    return 1},null,(X,Y)=>{
    // Body hairs are far fewer than those of the face, and fewer again down the limbs: most on the upper arm, then the trunk, the forearm and the thigh,
    // fewest on the leg.
    const ax=abs(X)-(abs(X)>165?armLeanO(Y):0);
    if(Y<300)return Y<228?1:0.85;
    if(ax>186&&Y<1000)return mix(0.72,0.4,sstep(520,640,Y));
    return mix(mix(0.66,0.47,sstep(860,980,Y)),0.28,sstep(1200,1330,Y))});
  // Where long hairs reach into the fat, and how deep the fat goes there (as bodyWall has it).
  S.body.hz.deep={at:(X,Y)=>Y<104||gSex&&Y>112&&Y<232||Y>893&&Y<966&&abs(X)<48,low:(X,Y)=>{const ft=regionFat(X,Y)*(0.8+0.4*vnoise(X/30,Y/30,201));return scalpZone(X,Y)?scalpLow(X,Y,ft):2300+ft}};
  const both=f=>{f(1);f(-1)};
  const V=(n,pts,R,w,art,ex,fine)=>NEW(add(n,ST(pts,R,4,true,fine),w/1000,vessel,Object.assign({w,art},ex||{})));   // a vessel added in a later pass (fine: round ends of as many pieces as the width needs; see strokeP)
  const sgn=(pts,s)=>s<0?flipX(pts):pts;
  const cs=(name,pts,R,w,art)=>({name,sh:mkShape(strokeP(pts,R),2.6,0.25),w,art});   // an individual course for a branching vessel
  // A vessel that divides, drawn as one: V, the outlines of its trunk (which gives the name and the wall) and of its branches; k, the fillet in
  // each angle of the fork, mm; hf, the grid of the one outline they make; at, a place on it that something in front hides, where its pattern
  // may start again unseen; tr, how the wall eases from the trunk's to the branches' (o.tr in the vessel); nameAt, the name of each part.
  const tree=(V,k,hf,at,tr,nameAt)=>{const v=V[0];return NEW(add(v.name,unite(V.map(o=>o.sh),k,0.25,v.w/1000+0.6,hf,at[0],at[1]),v.w/1000,vessel,{w:v.w,art:v.art,tr,nameAt}))};
  const mb=(o,bx,own,r)=>Object.assign(Object.create(o),{bx,own,r});   // a tube whose wall is shared with another only inside the box bx (mm); own, r: see `mrg` in the tube
  const me=(o,bx,ee)=>Object.assign(mb(o,bx,false,0),{ee});   // the same, for two tubes that meet end to end (ee: where, and the direction of the bowel there; see J.ee in the tube)
  // A tube that leaves the plane of section at its far end: its folds die away over the last few mm, where the narrowing lumen would crowd them (pts: its course, as stroked; p: its measures)
  const tipF=(name,pts,p)=>{const c=crSpline(pts,false,0.5),cv=mkCurve(c,5,0.25),n=c.length/2;let L=0;for(let i=1;i<n;i++)L+=hyp(c[i*2]-c[i*2-2],c[i*2+1]-c[i*2-1]);
    const r=Object.assign({name},p);return {arcs:[{l0:0,r},{l0:L-5,r:Object.assign({},r,{fA:0.15*(p.fA||0)})}],cv,blend:4}};

  // ---- airway, thyroid, neck vessels ----
  // The trachea begins at the lower border of the cricoid cartilage. Its upper end stands a little way inside the lumen of the larynx, and the end
  // of the larynx inside the trachea's: where the two outlines cross, the wall passes from one to the other (see `mrg` in the tube).
  S.trachea=SP([[0,254.6],[6.3,254.8],[8,256],[8.44,258],[8.5,260.5],[8.5,270],[8.5,300],[9,338],[17,352],[38,377],[47,391],[42,397],[31,389],[12,368],[0,361],[-11,367],[-27,384],[-35,392],[-40,387],[-32,372],[-16,352],[-9,338],[-8.5,300],[-8.5,270],[-8.5,260.5],[-8.44,258],[-8,256],[-6.3,254.8]],4,true,0.3);
  // Larynx, cut coronally, with the pharynx it opens into. Above, the laryngopharynx; its lining runs down on each side into the piriform recess, between
  // the thyroid cartilage and the aryepiglottic fold, and over the top of the fold into the vestibule. The vestibule narrows to the vestibular (false)
  // folds, the ventricle runs out sideways beneath them, and below it the vocal folds almost meet. The free edge of each vocal fold, and a few
  // millimetres of the surface above and below it, is covered by thin squamous epithelium over Reinke's space and the vocal ligament; the pharynx and
  // the aryepiglottic folds are squamous too; everywhere else the lining is respiratory, with glands. Regions are measured along the wall, so each
  // ends square to the surface. The muscle of the fold is a shape of its own, drawn under the wall (below).
  const reinke=(x,y,px)=>{gLab="Reinke's space";oE+=mix(0.4,0.2,sstep(0,1.6,arcD))+0.06*vnoise(x/60,y/60,602);cellsN(x,y,px,30,0.25,2.3,1.8,0.2,603)};   // (loose and pale; denser towards each end of the fold)
  const rPhx={name:'Laryngopharynx',muc:mucSqA,eK:1,eEnd:0.24,eTap:2.5,tm:600,tsm:500,tmp:0,tad:0,cut:30,mH:0.21,mE:0.38};
  const rAe={name:'Aryepiglottic fold',muc:mucSqA,eK:0.6,eEnd:0.4,eTap:1,tm:300,tsm:1700,tmp:0,tad:300,cut:30,mH:0.21,mE:0.38,sub:airSub,gl:true};
  const rVe={name:'Larynx · vestibule',muc:mucResp,tm:250,tsm:2400,tmp:0,tad:400,cut:14,mH:0.09,mE:0.46,sub:airSub,gl:true};
  const rVf=Object.assign({},rVe,{name:'Vestibular fold'});
  const rVn={name:'Larynx · ventricle',muc:mucResp,tm:250,tsm:900,tmp:0,tad:150,cut:14,mH:0.09,mE:0.46,sub:airSub,gl:true};
  const rIn={name:'Larynx · infraglottic',muc:mucResp,tm:250,tsm:1800,tmp:0,tad:400,cut:14,mH:0.09,mE:0.46,sub:airSub,gl:true};
  const rVo={name:'Vocal fold',muc:(t,gm,px,x,y)=>{if(gm<0){gLab='Lumen';return}if(!squamous(t,gm,px))reinke(x,y,px)},eK:0.42,eEnd:0.42,eTap:0.9,tm:150,tsm:1410,tmp:0,tad:0,cut:14,mH:0.25,mE:0.4,
    sub:(x,y,px,zs,t)=>{if(zs<t*mix(1,0.55,sstep(0,2.2,arcD)))reinke(x,y,px);else{gLab='Vocal ligament';fibro(x,y,px,0.78,604)}return true}};   // (the ligament thins to nothing at each end of the fold)
  const lxH=[[0,206.5],[5,206.6],[10,206.9],[14.2,208],[16.6,210.6],[17,214],[16.2,218],[15.2,222],[14.7,226],[14.3,228.4],[13.5,229.9],[12.8,228.6],[12.7,225],[12.75,221],[12.5,217.5],[11.8,215],[10.5,213.9],[9.3,214.6],
    [8.75,216.8],[8.7,220],[8.8,224],[7.6,228.5],[4.6,231.9],[3.3,233.1],[3.3,234.1],[4.2,234.7],[7.6,234.7],[8.1,235.6],[7.6,236.4],[3.6,236.6],[1.6,237.2],[1.3,238.3],[1.9,240],[4.2,245],[7.2,251.5],
    [8.2,254.9],[8.5,256.9],[8.46,259.2],[8,261.6],[6.5,262.8],[4,263.2],[0,263.3]];
  const lxS=mkShape(crSpline(mirrorHalf(lxH),true,0.35),7.5,0.2,true),lxAt=(x,y)=>{const a=sarc(lxS,x,y);return mn(a,lxS.L-a)};   // (lxAt: how far round the wall from the top a point lies)
  both(s=>NEW(add('Thyroid cartilage',ST(sgn([[18,220.5],[17.1,228],[16.9,236],[16.6,246.5]],s),1.3,2),0,(x,y,px,d)=>{cartilage(x,y,px,-d*1000)})));
  both(s=>NEW(add('Cricoid cartilage',EL(s*11.5,251.5,1.3,3.2,0,2),0,(x,y,px,d)=>{cartilage(x,y,px,-d*1000)})));
  const lx=NEW(tubeOrg('Larynx',lxS,'gi',{arcs:[{l0:0,r:rPhx},{l0:lxAt(13.5,229.9),r:rAe},{l0:lxAt(8.72,218.5),r:rVe},{l0:lxAt(7.6,228.5),r:rVf},{l0:lxAt(7.85,235.15),r:rVn},{l0:lxAt(5.1,236.5),r:rVo},{l0:lxAt(2.9,242.2),r:rIn}],
    blend:1.2,wob:0.5,subW:true,ext:3.2,tm:250,tsm:1800,tmp:0,tad:400,sero:false,seed:946,advF:true,mrgR:0,lumN:(X,Y)=>Y<214?'Laryngopharynx':'Larynx'}));
  // Near a fold the lumen used to inherit the name of its nearest wall,
  // so the readout still called the open glottis a vocal fold.
  lx.fn=(x,y,px,d,o)=>{
    if(tube(x,y,px,d,o)===false)return false;
    if(gLab!=='Lumen')return;
    const a=abs(x);
    gOrg=y<214000?'Laryngopharynx':a>10700&&y<230000?'Laryngopharynx · piriform recess':
      y>234300&&y<236700&&a>3200?'Larynx · ventricle':y>236700&&y<240000?'Larynx · rima glottidis':'Larynx'
  };
  // The thyroarytenoid muscle fills the fold from the floor of the ventricle down to the cricoid and out to the thyroid cartilage; the part of it beside
  // the ligament is the vocalis. Its fibres run from front to back, so here they are cut across. The wall of the larynx and the cartilages lie over its edges.
  both(s=>NEW(add('Larynx',SP(sgn([[16.2,231.9],[16.4,236],[16.2,240],[15.7,244],[14.6,246.9],[11.8,248.6],[9,248.2],[6.6,245.5],[4.4,241.8],[2.6,239.2],[2.2,237.8],[4.5,237.3],[7.5,237],
    [9.2,236.2],[8.9,234.4],[8.4,232.9],[10,231.7],[13,231.3]],s),1.5),0,(x,y,px,d)=>{
    if(d>-0.2){gLab='Perimysium';fibro(x,y,px,0.5,605);return}
    muscleX(x,y,px);if(abs(x)<5200){gOrg='Vocal fold';gLab='Vocalis muscle'}else gLab='Thyroarytenoid muscle';
    if(px<70){voroB(x,y,1700,0.75,606);const w=line(vB,15,px)*det(px,24,70);if(w>0){if(w>0.5)gLab='Perimysium';oE=mix(oE,0.5,w);oH=mix(oH,0.05,w)}}})));   // fascicles
  both(s=>NEW(add('Larynx',SP(sgn([[8.2,228.8],[11,229.6],[14,230.7],[16.9,229.8],[17.1,232.6],[12.5,232.7],[8.6,233.6]],s),1),0,(x,y,px)=>{gLab='Loose connective tissue';fibro(x,y,px,0.42,613)})));   // (the paraglottic space, under the floor of the piriform recess)
  addMucosalSCC(lx,false);
  addAdvancedGlotticSCC(lx);
  const tr=tubeOrg('Trachea and bronchi',S.trachea,'resp',{muc:mucTracheal,tm:250,tsm:1500,tmp:0,tad:500,ext:2.5,cut:14,mH:0.072,mE:0.421,axial:true,sero:false,mrgR:0});
  lx.join=[S.trachea];tr.join=[lxS];lx.mrg=[tr];tr.mrg=[lx];
  tr.fn=proximalAirway;
  const airR=bronchialTree(true,tr),airL=bronchialTree(false,tr);
  // Four parathyroid glands, two to each lobe of the thyroid: the upper beside the cricoid and the first rings of the trachea, the lower at the lower
  // pole. Each lies half sunk in the surface of the lobe, inside the sheath of the gland but outside its capsule.
  const ptS=s=>EL(s*13,262.6,1.45,2.7,0,2),ptI=s=>EL(s*22.5,298.4,1.5,2.7,s*0.7,2),ptSh=[[ptS(1),ptI(1)],[ptS(-1),ptI(-1)]];
  addGravesNeck(ptS,ptI);
  both(s=>add('Thyroid',SP(sgn([[12.2,252],[19,245],[28,251],[32.5,270],[29,290],[20,299],[13,292],[12,272]],s),2),0,thyroid,{pt:ptSh[s>0?0:1]}));
  addMelPrimary();
  addCutaneousNeurofibroma();
  addCafeAuLait();
  addHistioSkin();
  pcaDeposits();
  addMenParathyroids();
  addFtc(ORG.find(o=>o.fn===thyroid&&o.sh.bx0>0));
  const iliacSite=EL(124,858,1.88,1.56,0.48,0.5);
  NEW(add('Ilium',iliacSite,0.26,flMarrow,{path:'fl',red:0.85}));
  NEW(add('Ilium',iliacSite,0.26,lplMarrow,{path:'lpl',red:0.85}));
  NEW(add('Ilium',iliacSite,0.26,cllMarrow,{path:'sll',red:0.85}));
  both(s=>add('Superior parathyroid gland',ptSh[s>0?0:1][0],0,parathyroid));
  both(s=>NEW(add('Inferior parathyroid gland',ptSh[s>0?0:1][1],0,parathyroid)));
  seedOff-=4;   // register the two carotids and two jugulars behind the salivary glands and lymph nodes below
  for(const o of ORG)if(o.fn===vessel)o.ext=o.w/1000;

  // ---- heart and great vessels ----
  // Drawn as the heart is seen from the front. The pulmonary trunk leaves the right ventricle in front of the root of the aorta and divides beneath
  // the arch: the left pulmonary artery arches over the left main bronchus, the right passes behind the ascending aorta and the superior vena cava.
  // The aorta leaves the left ventricle behind the trunk, and its arch ends behind the left main bronchus. Bronchi are drawn in front of vessels.
  // Valves, as in diastole: the cusps of the aortic and pulmonary valves meet across the root of each artery, and the leaflets of the mitral and
  // tricuspid valves hang open into the ventricles.
  const ac1=cardiacLeaf('Aortic valve',[[31.6,435.3],[27.7,437.8],[21.1,437.8]],[0.4,0.32,0.3],1),
    ac2=cardiacLeaf('Aortic valve',[[18.97,449.15],[21.6,444.4],[21.1,437.8]],[0.4,0.32,0.3],-1);
  const pc1=cardiacLeaf('Pulmonary valve',[[4.9,458],[0.8,455.1],[-2,448.8]],[0.4,0.32,0.3],1),
    pc2=cardiacLeaf('Pulmonary valve',[[-11.4,450.8],[-8.3,451.5],[-2,448.8]],[0.4,0.32,0.3],-1);
  cardiacLeaf('Tricuspid valve',[[-12.9,445.35],[-13.5,455],[-15.5,462]],[0.45,0.35,0.25],-1,true);cardiacLeaf('Tricuspid valve',[[-24.88,446],[-21.5,454.5],[-19,462]],[0.45,0.35,0.25],1,true);
  // Both masses attach to the same patch of atrialis. Index only the
  // selected lesion and measure its base against the native leaflet.
  const mitralField=EL(43.4,453.75,6.45,8.35,0,1);
  const vegetation=NEW(add('Mitral valve',mitralField,0,mitralVegetation,{path:'endocarditis'}));
  const papillae=NEW(add('Mitral valve',mitralField,0,papillaryFibroelastoma,{path:'pfe'}));
  vegetation.leaf=papillae.leaf=cardiacLeaf('Mitral valve',[[37.96,441],[40,451],[43,459]],[0.45,0.35,0.25],1,true);
  cardiacLeaf('Mitral valve',[[49.4,441],[49.5,449],[48,455]],[0.45,0.35,0.25],-1,true);
  const pt=V('Pulmonary trunk',[[-8,464],[-1,446],[7,426],[14,408],[18,396],[27,386],[39,382],[51,380],[62,383]],[9,10.5,10.5,10,8.5,6.5,5.5,5,4.5],1000,true,
    {nameAt:(X,Y)=>X>23&&Y<395?'Left pulmonary artery':'Pulmonary trunk'});
  const aoT=add('Aorta',ST([[32,448],[19,436],[8,414],[3,382],[9,356],[22,349],[32,360],[33,378]],[8.5,9.5,11,11.5,11.5,11.5,11.5,11],4,true),1.8,vessel,{w:1800,art:true});
  cardiacOutlet(aoT,ac2,ac1,'Left ventricle');
  cardiacOutlet(pt,pc2,pc1,'Right ventricle');
  // The brachiocephalic veins converge above the cava. Follow the longer
  // left vein across the arch branches. The trachea projects in front of
  // both in this section. Trace the whole confluence as one wall.
  const superior=cs('Superior vena cava',[[-19.5,317],[-19.5,360],[-20,395],[-21,416]],6.2,600,false);
  const br=cs('Right brachiocephalic vein',[[-49.5,298],[-39,302],[-27,308],[-19.5,317]],5,600,false);
  const bl=cs('Left brachiocephalic vein',[[49.5,298],[36,302.7],[16,307.5],[-5,313.4],[-19.5,317]],5,600,false);
  const svc=tree([superior,br,bl],2,0.3,[-49.5,296],null,
    (X,Y)=>Y>=317&&X<=-13+0.8*(Y-317)?superior.name:X< -19.5-0.43*(317-Y)?br.name:bl.name);
  const rpa=V('Right pulmonary artery',[[18,397],[2,398],[-14,399],[-28,400],[-37,402],[-47,406]],[6.5,6,5.5,5.5,5,4.5],800,true);
  const vein=(n,pts,R,w,h=0.35)=>NEW(add(n,mkShape(strokeP(pts,R,0,true),2.6,h,true),w/1000,vessel,{w,art:false}));
  const cLV=add('Left ventricle',EL(46,478,20,37,-0.4,2,true),0.31,chamber,{pk:true,lvh:true}),cRV=add('Right ventricle',EL(-14,484,16,31,0.15,2,true),0.31,chamber,{pk:true});   // (pk: Purkinje fibres under the endocardium)
  ventricularProfiles(cRV,cLV,pt);
  const laWall=EL(39.5,423,11.5,10,0,2,true);
  addMyxoma(laWall);
  const cRA=add('Right atrium',EL(-22,426,12,15,0,2,true),0.22,atrium),cLA=add('Left atrium',laWall,0.22,atrium,{left:true});
  const avR=NEW(add('Right ventricle',ST([[-21,437],[-16.5,456]],6,2,true),0.22,inlet)),avL=NEW(add('Left ventricle',ST([[43,431],[44,452]],5.5,2,true),0.22,inlet));   // the atrioventricular orifices
  avR.join=[cRV.sh];avL.join=[cLV.sh];cRV.join=[avR.sh];cLV.join=[avL.sh];
  pt.join=[cRV.sh,rpa.sh,avR.sh];rpa.join=[pt.sh];aoT.join=[cLV.sh,avL.sh];
  // The coronary vessels, cut across where they run round the heart in the grooves between atria and ventricles, in fat: on the right the right
  // coronary artery with the small cardiac vein, on the left the circumflex artery with the great cardiac vein.
  NEW(add('Right coronary artery',EL(-34.66,446.56,1.55,1.4,0.3,2,true),0.38,vessel,{w:380,art:true,xs:true}));NEW(add('Small cardiac vein',EL(-35.93,449.96,0.85,1,0.2,2,true),0.15,vessel,{w:150,art:false,xs:true}));
  NEW(add('Circumflex artery',EL(69.3,441,1.45,1.6,-0.3,2,true),0.38,vessel,{w:380,art:true,xs:true}));NEW(add('Great cardiac vein',EL(71.05,444.85,1.5,1.75,0.4,2,true),0.18,vessel,{w:180,art:false,xs:true}));
  // The cava passes through the diaphragm and opens low in the right atrium. Between them the right
  // ventricle and its muscle cover it in this projection. Its abdominal continuation runs behind the liver.
  const ivt=cs('Inferior vena cava',[[-29.4,432.8],[-30.35,440],[-29.8,446],[-26,458],[-22,475],[-19,499],[-16,525],[-15,548],[-15,562]],radS([2.55,2.6,3.3,4.8,6.6,7.7,8.9,9.4,9.8,9.8]),600,false);
  // The three hepatic veins meet the cava just below the diaphragm, above the portal vessels. The middle
  // approaches from in front. Trace all four as one outline, starting behind the ventricle. The oblique
  // line between right and middle gives each its name as the two run down into the right lobe.
  const rhv=cs('Right hepatic vein',[[-96,597],[-77,586],[-56,579],[-36,571],[-22,563],[-16,560]],radS([1.45,2.15,2.8,3.55,4.3,4.6]),400,false);
  const mhv=cs('Middle hepatic vein',[[-40,600],[-29,590],[-22,580],[-17,570],[-15,562]],radS([1.3,2,2.9,3.6,4.2]),400,false);
  const lhv=cs('Left hepatic vein',[[14,584],[9,575],[1,568],[-7,563],[-15,561]],radS([1.25,2,2.7,3.5,4]),400,false);
  const cava=tree([ivt,rhv,mhv,lhv],1.6,0.37,[-28,470],[-15,559,12.4,3000,400,0,1],
    (X,Y)=>Y<559?'Inferior vena cava':X<-25.2-mx(0,Y-571)*1.35?'Right hepatic vein':X>-4.8?'Left hepatic vein':Y>571.4?'Middle hepatic vein':'Inferior vena cava');
  cava.under=[{sh:SP([[-37,446],[-29,443.8],[-15,443.3],[2,467],[2,517],[-6,530],[-22,525],[-31,514],[-36,485]],1),ext:0}];
  cardiacConduction();
  NEW(add('Heart',SP([[31.19,435.31],[31.59,434.49],[34.32,436.28],[37.16,438.56],[38.25,440.53],[37.92,441.48],
    [35.64,440.12],[33.13,437.65]],1,true,0.1),0,mitralCurtain,{u:0.736,v:0.677}));
  // Upper and lower pulmonary veins from each hilum, opening separately on the back of the left atrium.
  // Both right veins pass behind the great arteries. The upper crosses behind the superior vena cava and
  // the lower behind the right atrium, with a rim of the atrial wall left in front of it.
  NEW(add('Heart',cRA.sh,1.8,myocardium));
  const rs=vein('Right superior pulmonary vein',[[-56,418],[-44,415],[-30,411.2],[-18,409.7],[-6,409.8],[15,412],[35,417]],radS([3,3.2,3,2.9,3,3.2,3.3]),400);
  const ri=vein('Right inferior pulmonary vein',[[-56,433],[-43,428.5],[-30,423.9],[-15,421.7],[3,421],[18,422.1],[35,425.7]],radS([2.9,3,3.1,3.2]),400);
  const ls=vein('Left superior pulmonary vein',[[72,411],[60,413.2],[46,415.7]],radS([3.3,3.4,3.45]),400);
  const li=vein('Left inferior pulmonary vein',[[78,431],[63,427.8],[46,424.6]],radS([2.9,3.1,3.1]),400);
  // Each atrium shares its lining with the mouths of its veins and its atrioventricular opening.
  cLA.ports=[avL,rs,ri,ls,li];cRA.ports=[avR,svc,cava];
  for(const a of [cLA,cRA]){
    a.mouths=[];a.tcl=atriumTile;
    for(const v of a.ports){v.atr=a;v.fn=inlet;if(v.w)v.tcl=inletTile}}
  add('Heart',SP([[-6,392],[18,388],[42,398],[62,420],[77,455],[84,492],[80,520],[63,533],[30,537],[-5,534],[-29,521],[-39,492],[-38,452],[-30,416]],4,true),0.48,heart,{grv:[[-37.6,447.75,4800,5],[72.5,441.9,4800,5.5]]});
  reactiveNodes(true);
  histioNodes(true);
  chlNodes();
  const nodes=thoracicNodes();

  // From proximal to distal on the arch. Follow the brachiocephalic
  // trunk towards the right sternoclavicular joint and the two left
  // branches behind the crossing vein. The clavicles hide their ends.
  const brachio=V('Brachiocephalic trunk',[[12.5,350],[11.4,338],[3,328],[-14,319],[-29,312],[-36,298]],[4.7,4.7,4.6,4.4,4.2,4.1],1100,true);
  const carotid=V('Left common carotid artery',[[22,347],[22,333],[24,319],[30,307],[38.7,297]],3.1,860,true);
  const subclavian=V('Left subclavian artery',[[31.8,355],[33,339],[36,323],[45,310],[61,298]],3.8,950,true);

  // ---- lungs, diaphragm ----
  // The cut follows the lobar bronchi through the roots. End the fissures
  // at those roots, leaving the bronchi on the medial side of the pleura.
  const FIS=pts=>mkCurve(crSpline(pts,false,0.5),1.5,0.25);
  const lungL=SP([[44,312],[72,314],[106,330],[131,364],[139,430],[138,500],[135,558],[112,551],[97,544],[93,515],[89,470],[76,428],[56,402],[49,380],[48,345]],2,true);
  NEW(add('Left lung',EL(HCX/1000,HCY/1000,4.3,4.3,0,1),0,hcLung,{path:'histoplasmosis'}));
  add('Left lung',lungL,0.066,lung,
    lungProfiles(airL,[FIS([[145,414],[136,434],[123,450],[111,456],[101,455]])],nodes.left,lungL,[pt,ls,li]));
  const lungR=SP([[-45,312],[-72,314],[-106,330],[-131,364],[-139,430],[-138,500],[-135,558],[-110,550],[-70,541],[-44,537],[-43,500],[-44,455],[-39,418],[-34,396],[-30,370],[-29,338]],2,true);
  NEW(add('Right lung',EL(-106.3,493.5,3.26,3.01,-0.45,0.6),0.32,melLung,{path:'mel'}));
  NEW(add('Right lung',EL(-95.1,331.95,3.75,3.75,0,0.75),0,tbLung,{path:'tb'}));
  NEW(add('Right lung',EL(-114,351.5,7.4,7.4,0,1),0,luMass,{path:'lung'}));
  addPPB();
  add('Right lung',lungR,0.066,lung,
    lungProfiles(airR,[FIS([[-71,411],[-80,410],[-112,408],[-145,407]]),FIS([[-145,411],[-129,431],[-103,444],[-82,445],[-70,441]])],nodes.right,lungR,[rpa,rs,ri]));
  addDiaphragm([[-137,566],[-100,556],[-55,547],[0,543.5],[40,545],[90,553],[137,566]],false,ivt);

  // ---- skeleton ----
  const B=(name,sh,ct,red)=>add(name,sh,0,(x,y,px,d)=>{bone(x,y,px,-d,ct,red,1,sh)});
  // A long bone, from y0 to y1: in the shaft a thick shell of compact bone round a marrow cavity; towards each end the shell thins and the cavity fills with spongy bone.
  const BL=(name,sh,ct,red,y0,y1)=>add(name,sh,0,(x,y,px,d)=>{const u=(y/1000-y0)/(y1-y0),m=sstep(0.1,0.3,u)*sstep(0.9,0.7,u);bone(x,y,px,-d,mix(mn(ct,1),ct,m),red,1-0.92*m,sh)});
  // Coronal profiles follow the chest wall around the lung apex, then stand
  // upright along the flank. Each row gives x, y (mm) and tilt from vertical (°).
  const ribs=[[116,330,45],[137,358,15],[143,384,8],[146,410],[147,436],
    [147,462],[146.5,488],[145.5,514],[144,540],[143,566]];
  both(s=>{for(const [x,y,tilt=0] of ribs)B('Rib',EL(s*x,y,4.3,7.5,-s*tilt*PI/180,2),0.9,0.85)});
  const clav={};both(s=>clav[s]=B('Clavicle',ST(sgn([[30,297],[88,301],[150,312]],s),5.2,3),1.3,0.8));
  svc.under=[clav[-1],clav[1]];
  brachio.under=[clav[-1]];carotid.under=subclavian.under=[clav[1]];
  // (the shaft keeps its width to its lower end, where the end of its own takes over: it widened into a round end once, before the elbow had one)
  // Shift the points of each shaft by its lean at that level, on the original grid. Where the shift dies away
  // the bone is unchanged. armLean sets the carrying angle (06c_elbow.js) and femurLean the hip offset (06d_ball.js).
  // (R0: the radii the grid was first laid out for, where those have changed since)
  const leanSt=(pts,R,band,s,fine,R0,lean=armLean)=>{const P=strokeP(sgn(pts,s),R,0,fine),B=R0?strokeP(sgn(pts,s),R0,0,fine):P;let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
    for(let i=0;i<B.length;i+=2){x0=mn(x0,B[i]);x1=mx(x1,B[i]);y0=mn(y0,B[i+1]);y1=mx(y1,B[i+1])}let h=mx(x1-x0,y1-y0)/220;h=h<0.1?0.1:h>2?2:h;const pad=band+2*h;
    for(let i=0;i<P.length;i+=2)P[i]+=s*lean(P[i+1]);
    return mkShape(P,band,h,false,[x0-pad,y0-pad])};
  const HUP=[[196,336],[200,356],[206,440],[213,540],[221,598]];
  const hum={};both(s=>{hum[s]=Object.assign(BL('Humerus',leanSt(HUP,[20,15,10.5,10.5,10.5],7,s,true,[20,15,10.5,10.5,19]),3.4,0.25,316,617),{ct:3.4,red:0.25,l0:316,l1:617,E:[]})});
  // Radius and ulna share the forearm's lean. The distal ends meet the carpus in addHand (06b_hand.js).
  const fa={};both(s=>{fa[s]={R:Object.assign(BL('Radius',leanSt([[240,622],[256,720],[268,790]],[7,6,8],4,s),2,0,615,798),{ct:2,red:0,l0:615,l1:798,E:[]})}});
  // The last segment of the original ulna angled out an extra 0.024 mm/mm. Ease that out below the elbow
  // so the shaft goes straight to the ulnar head, leaving the radial bow and the proximal joint intact.
  const ulnaLean=y=>armLean(y)-(13/72-16/102)*aRamp(y-718,38);
  both(s=>{fa[s].U=Object.assign(BL('Ulna',leanSt([[218,618],[234,720],[247,792]],[8,6,5.5],4,s,false,null,ulnaLean),2,0,610,798),{ct:2,red:0,l0:610,l1:798,E:[]})});
  seedOff-=10;
  const HND={};both(s=>{HND[s]=addHand(s,fa[s].R,fa[s].U)});
  both(s=>addElbow(s,hum[s],fa[s].R,fa[s].U));   // the elbow (06c_elbow.js)
  both(s=>{for(const o of [hum[s],fa[s].R,fa[s].U])o.fn=limbShaft(o)});   // (once every end of each shaft is known)
  addBallJoints(false,hum,clav);   // shoulder and hip: see 06d_ball.js
  addDeepThighTumors();
  both(s=>NEW(add('Muscle spindle',EL(s*141,1078,0.15,1.85,s*PI/18,0.35),0.12,muscleSpindle)));
  upperArmProfiles();
  const femora={},legs={};
  // The knee, cut through both condyles of the femur. The upper femur leans out towards the hip, leaving the knee in place. Its end at the knee is an outline of its
  // own (the two condyles with the notch between them; the plateau of the tibia with its eminence), and shaft and end are drawn as one bone: depth
  // is reckoned inside the two together, so no line shows where they overlap. Round and between them, the joint (see kneeJoint).
  const tf=upperFibula();
  both(s=>{
    const fm=leanSt([[96,896],[110,904],[128,920],[128,952],[120,1050],[108,1160],[101,1215],[100,1232]],[21,13,15,15,13.5,14.5,26,33],8,s,true,null,femurLean);
    const fc=SP(sgn([[79,1203],[73,1219],[68,1231],[65.8,1240],[66.2,1249],[66.9,1255.5],[69.5,1259.6],[74.5,1262.4],[81,1263.6],[87.5,1262.5],[91.8,1260],[94,1255.8],[95.3,1252],[97.2,1249.8],[99.5,1249],
      [101.8,1249.8],[103.7,1252],[105,1255.8],[107.2,1260],[111.5,1262.4],[118,1263.5],[124.5,1262.4],[129.5,1259.6],[132.1,1255.5],[132.9,1249],[133.4,1240],[132,1231],[128,1219],[122,1203],[110,1197],[99.5,1195],[89,1197]],s),8);
    const tb=mkShape(strokeP(sgn([[96,1298],[97.5,1378],[98,1458],[95,1540],[92,1622]],s),[29,17,13,13,17],0,true),7);   // (control points evenly spaced: a short last span made the outline fold on itself)
    const tp=SP(sgn([[65.6,1269.1],[72,1268.2],[80,1268.5],[88,1268.2],[92.6,1267.4],[94.8,1264.6],[96.4,1263.2],[98,1264.2],[99.4,1265.2],[100.8,1264.4],[102.3,1263.6],[104,1265],
      [106.2,1268.2],[111,1269],[118.5,1268.65],[126,1269],[132.2,1269.8],[133.6,1272.5],[133.2,1279],[132,1284.4],[130.5,1286.5],[127,1290],[123.5,1293.5],[122.2,1296.5],[121.8,1305],[121.6,1315],[112,1324],[97,1326],[82,1324],[70,1318],[67.6,1306],[66.4,1296],[65.2,1286],[64.6,1276],[64.8,1272]],s),8);
    const K={s,fm,fc,tb,tp,cap:s>0?tf.cap:mirS(tf.cap)};
    // inside the femur (mm): the shaft above the level where its end takes over, or the end; and the same for the tibia
    K.dF=(X,Y)=>mx(mn(-sdf(fm,X,Y),1238-Y),-sdf(fc,X,Y));
    // Give the fibular head room below the lateral condyle, keeping the shaft in place distally.
    K.dT=(X,Y)=>mx(mn(mn(-sdf(tb,X,Y),Y-1293),121.45-s*X),-sdf(tp,X,Y));
    const kb=(sh,ct,red,y0,y1,fem)=>(x,y,px,d)=>{const X=x/1000,Y=y/1000;let dep=-d,cw=0,np=0;
      if(fem?Y>1190:Y<1332){dep=fem?K.dF(X,Y):K.dT(X,Y);if(dep<=0)return false;   // (away from the knee the bone is its shaft alone)
        // Keep periosteum out from under the direct insertions and the joint surfaces.
        if(dep<1.2){
          if(!fem&&Y>1277){const c=sdf(K.cap,X,Y);cw=tfCover(c);
            np=mx(sstep(0,-0.5,c),sstep(1294,1298,Y)*sstep(1315,1312,Y)*sstep(71,69,s*X))}
          else{cw=kneeCart(K,X,Y,fem);np=fem?sstep(1225,1228,Y):sstep(1274,1270,Y)}}}
      const u=(Y-y0)/(y1-y0),m=sstep(0.1,0.3,u)*sstep(0.9,0.7,u);
      bone(x,y,px,dep+0.07*mx(cw,np),mix(mn(ct,1),ct,m),red,1-0.92*m,dep===-d?sh:null);if(cw>0.5&&gLab==='Cortical bone')gLab='Subchondral bone'};
    if(s<0){addGct(K);addAbc(K)}else addOsteo(K);
    addEcdBone(K);
    if(s>0)addOA(K);
    addRA(K);
    if(s>0)addCppd(K);
    if(s>0)addGout(K);
    femora[s]=add('Femur',fm,0,kb(fm,5,0.3,875,1265,true));NEW(add('Femur',fc,0,kb(fc,5,0.3,875,1265,true)));
    const tib=add('Tibia',tb,0,kb(tb,4.5,0.1,1269,1639,false));NEW(add('Tibia',tp,0,kb(tp,4.5,0.1,1269,1639,false)));
    const fib=BL('Fibula',ST(sgn([[131,1304],[124,1450],[113,1612]],s),[6,5.5,7],4),2,0,1298,1619);   // before the knee, whose lateral ligament ends on its head
    addUpperFibula(K,fib,tf);
    legs[s]={tib,fib,K};
    seedOff--;   // (the lens of cartilage that stood for the joint is gone)
    NEW(add('Knee joint',SP(sgn([[60,1234],[99.5,1232],[139,1234],[141.5,1263],[139,1302],[104,1305],[76,1318],[60,1316],[57.5,1272]],s),3),0,kneeJoint,{K}))});
  addBallJoints(true,femora);
  addFeet(legs);
  seedOff-=2;   // the two ovals called Tarsal bones are gone

  // ---- abdomen ----
  // The pancreas and duodenum lie in front of the kidneys and adrenals: the head of the pancreas in the curve of the duodenum, its tail towards the spleen.
  const pan=add('Pancreas',mkShape(strokeP([[-25.5,705],[-6,701],[22,699],[50,695],[76,690]],[13,11.5,10,9,8,5.5],0,true),2),0,pancreas);   // (the head is one rounded end: a short hooked first span made the outline fold into a slit)
  // The superior mesenteric vessels emerge from behind the pancreatic
  // neck. They turn anteriorly and out of this section before crossing
  // the duodenum. The sagittal section shows the arterial crossing.
  const smv=NEW(add('Superior mesenteric vein',mkShape(strokeP([[-4,705],[-4.25,711],[-5.4,716.4],[-8.15,721.4]],
    radS([4.05,4.05,3.74,3.04,1.93]),0.38,true),1.5,0.15,true),0.37,vessel,{w:370,art:false}));
  const sma=NEW(add('Superior mesenteric artery',mkShape(strokeP([[8,704],[6.14,709.8],[4.8,715],[2.52,719.9]],
    radS([3.1,3.05,2.93,2.32,1.45]),0.38,true),1.2,0.15,true),0.55,vessel,{w:550,art:true}));
  const dP=[[35,667],[12,672],[-16,676],[-38,681],[-45,696],[-44,716],[-36,729],[-10,732],[10,729],[16.3,727.8],[20.5,725.7],[23.6,722.4],[26,717.9]];
  // The fourth part rises to the duodenojejunal flexure, just below the body of the pancreas. From there the course (dT) turns to the right, 5 degrees every 0.54 mm
  // (a radius of 6.2 mm, so that the inner edge of the flexure is a round fold), and then runs almost straight down. Duodenum and jejunum meet on a straight line
  // across it (dE: where, and the direction of the bowel there). Each outline runs on a little way beyond that line along the same course, so that there
  // the walls of the two are one and the same.
  const dQ=[],dT=[],c=crSpline(dP,false,1.2);for(let i=0;i<c.length;i+=2)dQ.push([c[i],c[i+1]]);
  const [dX,dY]=dQ[dQ.length-1],dA=atan2(dY-dQ[dQ.length-2][1],dX-dQ[dQ.length-2][0]),dE=[dX,dY,cos(dA),sin(dA)],dB=[14,706.5,36,730.5];dE.line=[0,0,4.5,0,0,4.5];
  for(let k=0,x=dX,y=dY,a=dA;k<58;k++){const t=(k<28?2.5:0.22)*PI/180;a+=t;x+=0.541*cos(a);y+=0.541*sin(a);a+=t;dT.push([x,y])}
  const duo=NEW(tubeOrg('Duodenum',endMoved(strokeP(dQ.concat(dT.slice(0,4)),4.5,9),4,425.07927924869716,31,713),'gi',
    {seed:941,muc:mucSmall,height:800,gob:0.09,tm:300,tsm:900,vil:930,fA:1500,fP:6500,cut:30,mH:0.175,mE:0.41,sub:brunner,axial:true}));
  {const b=bulge(duo.sh,5.5,-40.8,710.3,2.8,[4,6.5]);duo.pap=duo.sh;duo.papB=[-49000,700000,-32000,721000];duo.sh=b.sh;duo.bend=smoothCount(duo.sh);duo.calm=foldCalm(duo);duo.ext+=2.8;
   // Resume the old count between crypts, on the flat approach to the
   // outlet. Resetting at the end of the bulge cut through a villus.
   // The added length is just short of 32 crypt pitches (62 µm each).
   duo.sK=[5130.5*62-(32*62-b.sK[1])/2,b.sK[1]];duo.flat=[312700,5000,7600,5600,9500]}   // the major duodenal papilla, on the medial wall of the second part (the ampulla opens at its tip: below)
  // Brunner glands fill the submucosa of the first and second parts, thin out along the third and are gone by the fourth.
  {const dC=mkCurve(crSpline(dP,false,0.5),10,0.25),at=(X,Y)=>{curveAt(dC,X,Y);return cvS},l0=at(-41,724),l1=at(8,730.5);
   // Let the first lobules begin at different distances from the
   // pylorus. Test each acinus at its centre, clear of the shared lip.
   const lobules=(u,v)=>{
     const X=u/1000,Y=v/1000;
     if(X>20&&Y<685)return sstep(0.18,1.3,sdf(S.stomach,X,Y)-sdf(duo.sh,X,Y));
     return curveAt(dC,X,Y)===false?1:1-sstep(l0,l1,cvS)};
   duo.sub=(x,y,px,g,t)=>brunner(x,y,px,g,t,lobules)}
  gastrinomas(duo);
  // Beyond the flexure the bowel turns sharply forward and down as the jejunum, which leaves the plane of section. Its wall has no Brunner glands; its circular folds
  // stand taller and closer.
  const jP=dQ.slice(-3).concat(dT),jM={muc:mucSmall,height:950,gob:0.13,tm:300,tsm:400,tmp:700,tad:150,vil:1090,fA:1700,cut:30,mH:0.175,mE:0.41};
  const jej=NEW(tubeOrg('Jejunum',mkShape(strokeP(jP,[4.5,4.5,4.5,4.4,4.15,3.6,2.8],1.25,true),6,0,true),'gi',Object.assign({seed:968,fP:5200,axial:true},jM,tipF('Jejunum',jP,jM))));
  obSet(jej,jP,4.5,0.6,17,24);
  // The right kidney sits lower than the left, under the liver. The upper poles lean towards the spine, with a
  // thin layer of perirenal fat between each pole and the adrenal above its medial side.
  // In this plane an adrenal is a thin plate bent on itself: the right an inverted V, the left a crescent over the pole of its kidney. Its limbs are 4 to 6 mm
  // thick, of which the cortex takes about 1.8 mm on each face, so that the medulla is a narrow core, widest in the body of the gland.
  S.adR=mkShape(crSpline([[-71.5,694.5],[-68,687.5],[-63,680.5],[-58.3,684.5],[-56.6,688.6],[-58.3,691.4],[-60.2,688.3],[-62.7,686.7],[-65.6,691],[-68.6,696.2]],true,0.3),3,0,true);
  S.adL=mkShape(crSpline([[59,687.8],[62.8,683.5],[70,679],[77.5,677.5],[83.5,680.5],[82,683.9],[77,682.2],[71,683.5],[66,686.5],[62.2,689]],true,0.3),3,0,true);
  addACC();
  addPheo();
  for(const sh of [S.adR,S.adL])NEW(add('Adrenal gland',sh,0,hcAdrenal,{path:'histoplasmosis'}));
  add('Adrenal gland',S.adR,0,adrenal);add('Adrenal gland',S.adL,0,adrenal);
  const K=[[0,-55],[15,-47],[25,-27],[23,-12],[18,0],[23,12],[25,27],[15,47],[0,55],[-16,48],[-27,27],[-30,0],[-27,-27],[-16,-48]];
  // The pelvis slopes medially down to the ureter, opposite to the long axis of the kidney.
  // Keep the sinus centred on the hilum where the renal vessels enter.
  const kid=(cx,cy,fl,right)=>{const rot=fl?0.12:-0.12,sh=mkShape(crSpline(xform(K,cx,cy,-rot,fl),true,1.2),13),c=xform([[11,0]],cx,cy,rot,fl)[0];
    // nine pyramids around the sinus, of somewhat unequal width, the first pointing straight away from the hilum
    const pn=9,p0=atan2(cy-c[1],cx-c[0]),pc=[],ps=[],pj=[];for(let k=0;k<pn;k++){pc.push(cos(p0+k*TAU/pn));ps.push(sin(p0+k*TAU/pn));pj.push((h2(k,fl?1:0,128)-0.5)*0.34)}
    // Trace the real lumen, including the minor calyx, once. Its arc
    // runs all the way round the fornix and on into the ureteric lips.
    const [sx,sy]=c,sinus=mkShape(ellP(sx,sy,9,19,rot),5);
    let pel;
    if(right){
      pel=mirS(right.pel);
      const dx=sx+right.sx,dy=sy-right.sy;
      pel.ox+=dx;pel.x0+=dx;pel.bx0+=dx;pel.bx1+=dx;
      pel.y0+=dy;pel.by0+=dy;pel.by1+=dy
    }else{
      const cup=(X,Y)=>{
        const x=X-sx,y=Y-sy,u=x*pc[0]+y*ps[0],v=y*pc[0]-x*ps[0];
        const wall=sMin(sdf(sinus,X,Y)+3.2,hyp(mx(-u,mx(u-7.8,0)),v)-2.95,1.72);
        return -sMin(-wall,papillaDepth(u,v),0.65)};
      const outline=thin(traceF(cup,sx-12,sy-17,sx+12,sy+17,0.035,true),0.00015);
      pel=mkShape(outline,3.9,0.095,true)
    }
    return add('Kidney',sh,0,kidney,{cx,cy,sx,sy,pn,p0,pc,ps,pj,sin:sinus,pel})};
  const kR=kid(-79,752,false),kL=kid(80,740,true,kR);
  addScdRmc(kR);
  addMpnSpleen((x,y)=>mpnSplenicSheath(x,y,splA,splV));
  const spl=add('Spleen',SP([[124,588],[134,594],[140,620],[137,650],[128,668],[120,661],[123,638],[122,608]],2,true),0,spleen);
  addScdSpleen(spl);
  S.stomach=SP([[54,573],[82,569],[105,582],[113,610],[105,642],[85,662],[56,672.7],[31,673],[27,662],[41,654],[57,647],[69,632],[73,612],[65,596],[51,589],[45.7,577.3],[36.7,565.05],[27.7,552.8],[28.4,550],[31.3,550.2],[40.3,562.45],[49.3,574.7]],6,true);
  duo.join=[S.stomach];   // the pylorus opens into the duodenum
  const stomach=tubeOrg('Stomach',S.stomach,'gi',{join:[duo.sh],axial:true,muc:mucStomach,tm:1000,tsm:900,tmp:2600,tad:300,fA:2200,fP:9000,cut:40,mH:0.21,mE:0.54,
    // The abdominal oesophagus has peritoneum on the patient's left. Its right side faces the lesser omentum.
    seroAt:(X,Y,muc)=>muc===mucStomach||(X-47.5)*0.806>(Y-576)*0.592,
    alt:(X,Y)=>sstep(1,3,(X-47.5)*-0.592+(Y-576)*-0.806),altMuc:mucEso,altName:'Esophagus'});
  const loops=[[-36,772,10,9,0],[-6,766,11,9,0.5],[24,774,10,10,0],                    // (placed to leave the ureters a clear run down to the bladder, and the lower pole of the right kidney its fat)
    [-66,864,9.5,9,0],[-71,815.5,13,6.5,-0.45],[-30,802,10.5,9.5,0],[30,804,11,9,0.3],[60,826,10,9.5,0],[92,836,10,9,0],
    [-80,838,10,9,0],[-57,836,11,9.5,0.4],[-16,830,10,9,0],[16,834,11,9,0],[-44,862,10,8.5,0]];
  // pelvic organs that depend on sex (0 female, 1 male); four bowel loops give way to the uterus and adnexa
  const fundus=mkShape(crSpline([[-8.5,829],[0,828],[8.5,829],[2,840],[0.9,848],[-0.9,848],[-2,840]],true,0.4),15.5,0.25,true);
  const rightOvary=EL(-40,846,9.5,6.5,0.2,2),leftOvary=EL(42,844,9.5,6.5,-0.2,2);
  const adnexa=tubalEnds(fundus,rightOvary,leftOvary);
  const uterus=tubeOrg('Uterus',fundus,'gi',{muc:mucEndo,tm:3600,tsm:0,tmp:10500,tad:300,cut:30,mH:0.2,mE:0.23,lace:'Myometrium',weave:adnexa.weave,sex:0});
  both(s=>tubeOrg('Fallopian tube',adnexa[s],'gi',{fn:tubalAmpulla,muc:mucTubal,wf:tubalMuscle,tm:260,tsm:0,tmp:650,tad:200,vil:1050,cov:mfCovT,cut:25,mH:0.14,mE:0.32,axial:true,sex:0}));
  hgOvaries();
  addSLCT(rightOvary);
  addOvarianTumors(rightOvary);
  add('Ovary',rightOvary,0,ovary,{cx:-40,cy:846,sg:-1,sex:0});add('Ovary',leftOvary,0,ovary,{cx:42,cy:844,sg:1,sex:0});
  const prostateShape=EL(0,906.5,17,10.5,0,2);
  const paired=spermaticTract(false,prostateShape);
  const pca=NEW(add('Prostate',EL(10.25,909.25,5.38,3.87,-0.35,1.26),0.8,pcaPrimary,{path:'pca',sex:1}));
  pca.pcaHost=add('Prostate',prostateShape,0,prostate,{cx:0,cy:906.5,sex:1,
    paired:(X,Y,r)=>Y<906.9+r&&abs(X)<15+r&&sdf(paired,abs(X),Y)<0.46+0.52*sstep(900.66,898.84,Y)+r});
  S.scrot=mkShape(crSpline(mirrorHalf([[0,920],[9,921.5],[19,935],[24,956],[21,976],[11,986.5],[0,988.5]]),true,1),6,0.5,true);
  const maleOnly=l=>(l[0]===-16&&l[1]===830)||(l[0]===16&&l[1]===834)||(l[0]===-57&&l[1]===836)||(l[0]===-44&&l[1]===862);
  // A representative gradient through the free loops, from taller jejunal villi
  // to shorter villi with more goblet cells in the distal ileum.
  const mobile=[];
  for(const l of loops){const k=sstep(764,860,l[1]),p={muc:mucSmall,height:950-510*k,gob:0.13+0.075*k,tm:300,vil:1090,fA:1700,fP:6500,cut:30,mH:0.175,mE:0.41};if(maleOnly(l))p.sex=1;mobile.push([l,tubeOrg('Small intestine',EL(l[0],l[1],l[2],l[3],l[4],3.5,true),'gi',p)])}
  const colon={muc:mucColon,tm:520,tsm:500,tmp:1300,tad:250,fA:2400,fP:14000,cut:26,mH:0.155,mE:0.33,axial:true};
  // The ascending colon ends below in the caecum, from whose inner side the appendix hangs: a narrow tube with a wall full of lymphoid follicles.
  const follSub=(x,y,px)=>{   // lymphoid follicles in a submucosa (see follField)
    voroB(x,y,820,0.7,611);const Lx=vDx,Ly=vDy,f=follField(x,y,vI,vJ,Lx,Ly),R=follR,Rn=R*0.8;if(f<-60)return false;
    lwTon=false;lwRp=45;lymphWall(x,y,px,f,R>170?Rn*0.45:1e9,Rn,Lx,Ly,f+40);
    if(px>=14&&f>0)gLab='Lymphoid follicle';
    return true};   // (drawn cell by cell, as in a lymph node: see lymphWall)
  const apx=NEW(tubeOrg('Appendix',ST([[-116,826],[-106,834],[-97,846],[-94.5,860]],0.9,7.5,true),'gi',
    {muc:mucColon,tm:420,tsm:950,tmp:550,tad:160,fA:0,cut:26,mH:0.16,mE:0.34,axial:true,seed:947,
     sub:follSub,galt:1,vil:150}));
  // The ileum opens into the medial wall where the caecum becomes the ascending colon; its wall carries Peyer's patches.
  const ile=NEW(tubeOrg('Ileum',ST([[-91,814],[-100,809],[-108,805],[-114.5,803.5]],3.2,7.5,true),'gi',
    {muc:mucSmall,height:410,gob:0.215,tm:300,vil:680,tsm:750,tmp:600,tad:160,fA:450,fP:3000,cut:30,mH:0.175,mE:0.41,axial:true,seed:950,sub:follSub,galt:2}));
  // The caecum and the first part of the sigmoid colon lie in the iliac fossae, each beside the bone. That leaves room for their coats (2.57 mm) and a layer of fat. (Of the
  // descending colon only the lower end moves, which is hidden in the sigmoid.)
  const wing=mkShape(strokeP(WNP,WNR),7);
  const asc=tubeOrg('Ascending colon',yieldTo(haustra([[-124,716],[-125,760],[-123,800],[-122,823]],[10,10,10.3,11.5],
    [[732,9,1.65],[759,10,2.15],[786,9,1.8]],[[727.5,8,1.3],[741.5,6.5,1.35],[771,8,1.55],[784,7.8,1.1]]),mirS(wing),3.2),'gi',Object.assign({join:[apx.sh,ile.sh]},colon));
  apx.join=[asc.sh];ile.join=[asc.sh];apx.mrg=[asc];ile.mrg=[asc];asc.mrg=[apx,ile];apx.ext=ile.ext=asc.ext=asc.ext+0.45;   // (their walls are drawn as one: see `mrg` in the tube)
  // Settle the broad folds before the bases of the lips. The ileal villi
  // continue onto the valve and shorten only at its free margins.
  ile.valve=asc.valve=ileocecalValve(ile,asc);
  ile.mrg[0]=Object.assign(Object.create(asc),{j0:2850,j1:4310});
  asc.mrg[1]=Object.assign(Object.create(ile),{j0:4050,j1:6700});
  {const f=asc.fn;asc.fn=(x,y,px,d,o)=>{const r=f(x,y,px,d,o);if(y>803000&&gOrg===o.name)gOrg='Caecum';return r}}   // below the ileocaecal level it is the caecum
  // Under the liver the ascending colon turns in, as the hepatic flexure, and under the spleen the descending colon does the same, as the splenic
  // flexure: from each the transverse colon runs forward, out of this plane, to hang in front of the stomach, duodenum and pancreas. Cut more and
  // more obliquely as it leaves, the lumen of each narrows to its end. Below, the descending colon runs on as the sigmoid colon, down and in across
  // the pelvic brim towards the midline, where, beside the bladder, it passes back out of the plane to become the rectum, which lies behind
  // this plane (as the vagina or the prostate lie between it and the bladder): it is cut in the sagittal section. Each of these four ends leaves the
  // plane as a real tube does, the wall cut more and more obliquely to the end of the lumen and beyond it (see obSet).
  // Stop comparing lumens before the distance grid of the vertical
  // limb saturates. Otherwise it can clip the obliquely cut flexure.
  const fB=[-141,686,-106,736],hP=[[-124,716],[-123.93,713.08],[-123.66,710.17],[-122.85,707.36],[-121.48,704.79],[-119.6,702.56],[-117.3,700.76],[-114.67,699.48],[-111.84,698.77],[-108.93,698.6],[-106,698.6]],
    hfl=NEW(tubeOrg('Hepatic flexure',mkShape(strokeP(hP,radS([10,10,9.88,9.49,9.01,8.32,7.62,6.68,5.76,4.85,4]),0.3,true),9,0,true),'gi',Object.assign({},colon,{seed:957},tipF('Hepatic flexure',hP,colon))));
  obSet(hfl,hP,10,0.45,8,16,1.5);
  asc.join.push({sh:hfl.sh,bx:fB});hfl.join=[asc.sh];{const e=[-124,716,0.0227,-0.9997];asc.mrg.push(me(hfl,fB,e));hfl.mrg=[me(asc,fB,e)]}hfl.mrgR=0;
  const dsc=tubeOrg('Descending colon',yieldTo(haustra([[126,690],[127,760],[125,815]],9.5,
    [[717,9,1.4],[741.5,10,2.0],[758,9.5,1.2],[788,9.5,1.75]],[[718,8,1.35],[732,8.5,1.6],[760,10,2.1],[775,9,1.45]],0.7),wing,3.2),'gi',colon);
  const sB=[108,654,143,710],sP=[[126,690],[125.89,686.87],[125.31,683.79],[124.05,680.93],[122.16,678.43],[119.75,676.44],[116.95,675.05],[113.9,674.34],[110.77,674.2],[107.64,674.2],[104.5,674.2]],
    sfl=NEW(tubeOrg('Splenic flexure',mkShape(strokeP(sP,radS([9.5,9.41,8.86,8.17,7.37,6.55,5.73,5.11,4.53,3.96,3.4]),0.3,true),9,0,true),'gi',Object.assign({},colon,{seed:958},tipF('Splenic flexure',sP,colon))));
  const gB=[106,796,143,844],gP=[[125,815],[124.75,822],[121.5,832],[114,846],[100,857],[84,863],[68,866.5],[54,869.5],[42,874]],sig=tubeOrg('Sigmoid colon',yieldTo(ST(gP,[9.5,9.5,9.2,8.7,8.3,8,7.6,6.3,4.4],9,true,true),wing,3.2),'gi',Object.assign({},colon,tipF('Sigmoid colon',gP,colon)));
  obSet(sfl,sP,9.5,0.45,8,16,1.5);
  obSet(sig,gP,8,0.5,70,90);   // (beside the bladder the sigmoid colon turns back, out of the plane, to the rectum behind it)
  dsc.join=[{sh:sfl.sh,bx:sB},{sh:sig.sh,bx:gB}];sfl.join=[dsc.sh];sig.join=[dsc.sh];{const e=[126,690,-0.0143,-0.9999],f=[125,815,-0.0363,0.9993];dsc.mrg=[me(sfl,sB,e),me(sig,gB,f)];sfl.mrg=[me(dsc,sB,e)];sig.mrg=[me(dsc,gB,f)]}sfl.mrgR=sig.mrgR=dsc.mrgR=0;
  const bladder=tubeOrg('Urinary bladder',EL(0,880,16,11,0,7,true),'uro',{muc:mucUro,tm:600,tsm:0,tmp:4200,tad:400,fA:1400,fP:5000,cut:20,mH:0.05,mE:0.48,seroAt:(X,Y)=>sstep(875,871,Y),lace:'Detrusor muscle',
    subName:'Lamina propria',strands:[40.5,47,79,85.2]});   // (strands: most at the dome, none at the trigone)
  // The bundles of the detrusor follow its wall. No vessel lies where the ureters pass through it.
  bladder.weave=weave(430,20,0.52,0.28,0.178,0.9,bladder.sh,600,4800,(X,Y)=>Y<874||abs(X)<11||abs(X)>24);
  // ---- the liver and the biliary tree ----
  // The gallbladder lies in its bed on the under surface of the right lobe: its fundus shows below the lower border of the liver, its body runs up
  // and in, and its neck turns towards the porta hepatis. Only its free surface has a serosa; where it lies in the liver its outer coat is adventitia.
  S.liver=SP([[-134,574],[-100,561],[-52,552],[-6,553],[14,560],[24,571],[18,587],[5,606],[-30,629],[-70,661],[-105,691],[-128,701],[-137,672],[-139,622]],2,true);
  const gb=tubeOrg('Gallbladder',mkShape(strokeP([[-81,674],[-74.5,660],[-67,648],[-60,640],[-53.5,634.5]],[10.5,10,8,5,2.6],0,true),3,0,true),'gi',
    {muc:(t,g,px,x,y,tm)=>mucGB(t,g,px,x,y,tm,gb.sh),lum:bileLum,tm:230,tsm:0,tmp:450,tad:350,vil:820,cov:mfCovG,cut:25,mH:0.135,mE:0.322,mB:[0.109,0.305],wf:gallMuscle});   // (mB: the band under the folds is mostly lamina propria, paler than the folds; measured)
  gb.weave=weave(170,12,0.46,0.32,0.398,3.3,gb.sh);
  gb.weave.rim=(x,y,px)=>{gLab='Lamina propria';lamina(x,y,px)};
  addScdStones(gb);
  // The right and left hepatic ducts leave the liver at the porta hepatis and join as the common hepatic duct. The cystic duct, from the neck of
  // the gallbladder, joins it to make the common bile duct, which runs down behind the first part of the duodenum and through the head of the
  // pancreas. There the pancreatic duct, which runs the length of the gland, comes to it, and the two pass together obliquely through the wall of
  // the second part of the duodenum, narrowing, as the hepatopancreatic ampulla, to open at the tip of the major duodenal papilla.
  const bw=(k,g)=>(x,y,px,gg,t,o,t0)=>ductWall(x,y,px,gg,t,o,t0,k,g);
  const prof=(C,f)=>{const c=crSpline(C,false,1.2),n=c.length/2,l=[0];for(let i=1;i<n;i++)l.push(l[i-1]+hyp(c[i*2]-c[i*2-2],c[i*2+1]-c[i*2-1]));return l.map(v=>f(v,l[n-1]))};   // (a radius for each point of the stroke, from distance along it and its length)
  const BD={lum:bileLum,muc:mucBile,tm:110,tsm:0,tmp:430,tad:260,cut:25,mH:0.145,mE:0.337,sero:false,axial:true};   // (mH, mE: the lining and its lamina propria from far off, measured)
  const rRH=Object.assign({name:'Right hepatic duct',wf:bw(0.06,0.74)},BD),rCH=Object.assign({},rRH,{name:'Common hepatic duct'}),
    rCB=Object.assign({},BD,{name:'Common bile duct',tmp:480,wf:bw(0.14,0.72)}),rCP=Object.assign({},rCB,{name:'Common bile duct · in the pancreas',wf:bw(0.2,0.75)}),
    rAm=Object.assign({},BD,{name:'Hepatopancreatic ampulla',tmp:650,wf:(x,y,px,g,t,o)=>oddi(x,y,px,g,t,o,duo.sh)});
  const bdC=[[-44,621],[-39,625.5],[-34,630.5],[-33,642],[-33.5,656],[-33,670],[-32,686],[-31,697],[-33.5,702],[-37,704],[-39.3,705.4],[-40.3,706.8],[-40.9,708.2],[-41.7,709.4],[-42.8,710.2],[-43.8,710.6]],
    bdV=mkCurve(crSpline(bdC,false,0.5),5,0.25),bdAt=(X,Y)=>{curveAt(bdV,X,Y);return cvS},lAm=bdAt(-38.8,705);
  const cbd=NEW(tubeOrg('Common bile duct',ST(bdC,prof(bdC,(l,L)=>l<12?1.45+0.04*l:l<lAm-4?mn(1.9,1.9+0.002*(l-12)):l<lAm?mix(1.9,1.1,sstep(lAm-4,lAm,l)):mix(1.1,0.35,sstep(lAm,L,l))),4.5,true),'gi',Object.assign({},BD,
    {arcs:[{l0:0,r:rRH},{l0:bdAt(-34,630.5),r:rCH},{l0:bdAt(-33.4,662.5),r:rCB},{l0:bdAt(-31.5,694),r:rCP},{l0:lAm,r:rAm}],cv:bdV,blend:2,ext:1.05,seed:951})));
  const lhd=NEW(tubeOrg('Left hepatic duct',ST([[-21,619],[-26,623.5],[-30.5,627.5],[-34.5,630.5]],1.45,3,true),'gi',Object.assign({},BD,{wf:bw(0.06,0.74),seed:952})));
  const bileR=hepaticTree(true,cbd),bileL=hepaticTree(false,lhd);
  const cyd=NEW(tubeOrg('Cystic duct',ST([[-54.5,635],[-50,635],[-46,638],[-43,644],[-41,651.5],[-38.5,658],[-35,662]],1.15,3,true),'gi',
    Object.assign({},BD,{tmp:320,fA:720,fP:2300,fK:7,wf:bw(0.12,1),subName:'Lamina propria',seed:953})));
  const pdC=[[74,694],[50,696.6],[22,699.5],[-4,701.5],[-18,703.5],[-27,707.5],[-32,708.2],[-35.5,707.2],[-38.4,705.6]];
  const pdu=pan.main=pancreaticDuct(ST(pdC,prof(pdC,(l,L)=>mn(0.5+0.004*l,0.85)-0.2*sstep(L-5,L,l)),3,true),
    (x,y,px,g)=>bileLum(x,y,px,mx(g,sdf(cbd.sh,x/1000,y/1000)*1000-600)));   // (pancreatic juice leaves nothing in the lumen: what bile there is comes from the bile duct, and fades out half a millimetre into this one)
  const amB=[-46,702,-37,716];   // (where the ampulla passes through the wall of the duodenum: there, and only there, the two lumens join)
  gb.join=[cyd.sh];cyd.join=[gb.sh,cbd.sh];lhd.join=[cbd.sh];pdu.join=[cbd.sh];cbd.join=[lhd.sh,cyd.sh,pdu.sh];duo.join=[S.stomach,{sh:cbd.sh,bx:amB},{sh:jej.sh,bx:dB,tie:0.025}];jej.join=[{sh:duo.sh,tie:0.025}];
  gb.mrg=[cyd];cyd.mrg=[gb,cbd];lhd.mrg=[cbd];pdu.mrg=[Object.assign(Object.create(cbd),{yl:1})];cbd.mrg=[lhd,cyd,pdu,Object.assign(mb(duo,amB,false,120),{lip:1,fill:1.05})];duo.mrg=[Object.assign(mb(cbd,amB,true,120),{lip:1,ext:1.05,j0:700,j1:2200,mt:1200}),Object.assign(me(jej,dB,dE),{ew:-1,j0:800,j1:5000})];jej.mrg=[Object.assign(me(duo,dB,dE),{ew:1,j0:800,j1:5000})];jej.mrgW=1;jej.ext=mx(jej.ext,2.45);   // (by the flexure the jejunum takes on the thicker wall of the duodenum: drawn as far as that goes)
  // Inside the turn the outer coats of the two lie back to back (see turnSide). Its middle is at x, y. The wall of the duodenum meets it 1.7 mm from there. That of the jejunum
  // is measured at two places, P and Q, between which it is straight, and meets it square to the middle.
  {const wall=k=>{const [X,Y]=dT[k],a=dA+(140+(k-27)*0.44)*PI/180;let r=4;while(sdf(jej.sh,X-r*sin(a),Y+r*cos(a))<0)r+=0.001;return [X-r*sin(a),Y+r*cos(a)]},
     x=dX-6.2*sin(dA),y=dY+6.2*cos(dA),P=wall(27),Q=wall(30),l=hyp(Q[0]-P[0],Q[1]-P[1]),
     limb=(X,Y,c,s,sh)=>({x:X,y:Y,c,s,n:1000*sarc(sh,X,Y),r:(y-Y)*c-(x-X)*s,t:atan2(-c,s)}),
     a=limb(dX-4.5*sin(dA),dY+4.5*cos(dA),cos(dA),sin(dA),duo.sh),c=(Q[0]-P[0])/l,s=(Q[1]-P[1])/l,f=(x-P[0])*c+(y-P[1])*s,b=limb(P[0]+f*c,P[1]+f*s,c,s,jej.sh),
     nx=b.s-a.s,ny=a.c-b.c,n=hyp(nx,ny),e=(b.r-a.r)/(n*n);
   duo.mrg[1].turn=jej.mrg[0].turn={x,y,a,b,mx:x+nx*e,my:y+ny*e,nx:nx/n,ny:ny/n,t:atan2(-nx,ny)}}
  
  // Share both lips and all four coats at the gastroduodenal junction.
  // The projected duodenal bulb extends into the antrum, out of sight.
  const pyl=other=>Object.assign(mb(other,[13,650,45,686],false),{pyl:true});
  duo.mrg.push(pyl(stomach));stomach.mrg=[pyl(duo)];
  // The cystic duct takes on the full thickness of the gallbladder
  // wall. Allow for the rounded corners on both sides of the neck.
  gallFolds(gb.sh);gb.mrgW=0;gb.ext=1.45;gb.cystic=cyd.sh;
  // At their union one side of the pancreatic duct meets the common
  // bile duct and the other the thicker ampullary wall. Continue both
  // thicknesses and the last sphincter bundles across the shared lip.
  const jAm=pdu.mrg[0],wall=pdu.wf;
  const ductCoat=(X,Y)=>{
    const d=X< -30?bdAt(X,Y)-lAm:-3;
    return mix(rCP.tmp,rAm.tmp,d<0?0.5*sstep(-2,0,d):1-0.5*sstep(2,0,d))
  };
  pdu.reg=(X,Y)=>{jAm.tmp=ductCoat(X,Y);return pdu};
  pdu.wf=(x,y,px,g,t,o,t0)=>{
    const X=x/1000,Y=y/1000,k=X< -35?sstep(0,0.6,bdAt(X,Y)-lAm)*sstep(1.7,0.18,sdf(cbd.sh,X,Y)-sdf(o.sh,X,Y)):0;
    if(k===1)return oddi(x,y,px,g,t,o,duo.sh);
    wall(x,y,px,g,t,o,t0);
    if(k>0){
      const e=oE,h=oH,l=gLab;oE=oH=0;
      oddi(x,y,px,g,t,o,duo.sh);
      oE=mix(e,oE,k);oH=mix(h,oH,k);if(k<0.5)gLab=l
    }
  };
  for(const o of [cyd,lhd,pdu])o.mrgW=1;cbd.mrgW=0;duo.mrgW=0;
  for(const o of [cbd,lhd,cyd,pdu])o.ext=1.45;   // (where two ducts meet, a thin one takes on the wall of the common bile duct, and the rounded corner carries the outer layers further out: each duct is drawn as far as they go)
  pan.bile=cbd;
  // Keep whole islets and acini off the shared adventitia. Use the
  // same rounded corner and coat thickness as the two tubes. Beyond
  // the lip the pancreatic duct resumes its own wall.
  pan.ductRoom=(X,Y,r)=>{
    const a=sdf(cbd.sh,X,Y);
    if(a>3.4)return true;   // 2.5 mm blend plus room for the thin wall and an islet
    const gap=a-sdf(pdu.sh,X,Y);
    if(gap>=2.5)return true;
    const t=mix(pdu.tm+pdu.tmp+pdu.tad,rCP.tm+ductCoat(X,Y)+rCP.tad,sstep(2.5,0,gap));
    return mrgG(cbd,pdu,375,X,Y)>t+r
  };
  ORG.splice(ORG.indexOf(pdu),1);ORG.splice(ORG.indexOf(pan),0,pdu);   // the pancreatic duct runs only in the pancreas: drawn just before it, so that nothing the pancreas covers shows round it
  pdacHead(pan,cbd);
  serousCysts(pan);
  panNetLesions(pan);
  // The portal vein forms behind the neck of the pancreas and runs up and to the right, behind the first part of the duodenum and then in the free
  // edge of the lesser omentum, behind the bile duct and the hepatic artery, to the porta hepatis. There it divides into right and left branches,
  // which run into the liver with the ducts. The common hepatic artery leaves the coeliac trunk in front of the aorta and runs to the right above the
  // pancreas; the hepatic artery proper goes up to the porta on the left of the bile duct, in front of the portal vein, and divides there too.
  // Ducts lie in front of arteries, arteries in front of the portal vein, and all of them in front of the inferior vena cava: each simply
  // passes behind what lies in front of it (their order in the list).
  const haN=(X,Y)=>X>3?'Coeliac trunk':Y>683?'Common hepatic artery':'Hepatic artery proper';
  const haP=cs('Hepatic artery',[[8,690],[1,688.5],[-6,687],[-11,684],[-14.6,676],[-16.7,665],[-18.6,653],[-20,642],[-20.9,633],[-21,627]],[3,2.1,2,1.9,1.85,1.8,1.75,1.7,1.65,1.6],550,true),
    haR=cs('Right hepatic artery',[[-21,627],[-25.5,622.6],[-31,619],[-37,615.6],[-44,612.2],[-52,609.8]],[1.5,1.45,1.4,1.35,1.25,1.1],450,true),
    haL=cs('Left hepatic artery',[[-21,627],[-17,622.2],[-12,617.3],[-6,612.7],[0.5,609]],[1.45,1.4,1.35,1.25,1],450,true);
  const pvT=cs('Portal vein',[[-4,705],[-9,696],[-14,686],[-18.5,675],[-22,663],[-24.5,651],[-26.2,640],[-27.3,631.5]],[5.6,5.8,6,6.1,6.1,6,5.9,5.6],600,false),
    pvR=cs('Right portal vein',[[-27.3,631.5],[-31,626],[-37,620.4],[-44.5,616],[-53,613.4],[-62,612.5]],[4.5,4.4,4.2,3.9,3.4,2.7],400,false),
    pvL=cs('Left portal vein',[[-27.3,631.5],[-23.5,624.5],[-17.5,617],[-10.5,610.3],[-2.5,604.5]],[3.9,3.8,3.6,3.2,2.5],400,false);
  // Trunk and branches are one lumen in one wall, which eases from the trunk's to the branches' beyond the fork (tree): the outlines above only
  // say where each runs.
  const hepatic=tree([haP,haR,haL],1.2,0.2,[-13,677],[-21,627,2.6,2500,450,0],(X,Y)=>Y<627?X<-21?'Right hepatic artery':'Left hepatic artery':haN(X,Y));
  const portal=tree([pvT,pvR,pvL],2.4,0.3,[-25.5,676],[-27.3,631.5,6.6,3000,400,0],(X,Y)=>Y<631.5?X<-27.3?'Right portal vein':'Left portal vein':'Portal vein');   // (both start again behind the first part of the duodenum)
  hilarCarcinoma(cbd,S.liver);
  // The splenic artery winds along the upper border of the pancreas. The wider vein
  // disappears behind its tail and joins the portal vein behind its neck. Two
  // arterial branches and two venous tributaries are caught in the hilar trabeculae.
  const splA=tree([
    cs('Splenic artery',[[6,689],[14,685],[22,682.3],[32,685.1],[42,682.4],[51,681.2],[61,680.1],[72,675.9],[80,674.4],[88,671.5],[94,664.8],[101,659.1],[108,652.5],[112,644.6],[115,640]],
      radS([2.25,2.1,1.8,1.55,1.6,1.55,1.45]),460,true),
    cs('',[[115,640],[117.5,632],[119.7,624.8],[121.5,619.2],[125,616.8],[127.8,613.6]],radS([1.18,1,0.68,0.32])),
    cs('',[[115,640],[118,637.6],[122.6,635.8],[125.6,632.7],[127.7,631]],radS([1.08,0.85,0.54,0.3]))],
    0.92,0.31,[6,690],[115,640,2.2,3900,250,0],(X,Y)=>Y<637||X>118?'Splenic artery · hilar branch':'Splenic artery');
  const splV=tree([
    cs('Splenic vein',[[-4,705],[14,703.8],[34,701.3],[54,696.6],[63,687.2],[68,682.50],[71,681.1],[75,679.97],[77.6,679.9],[82,680.85],[88,679.25],[93,675.2],[99,666.6],[104,663.7],[109,660.5],[115.5,651.8]],
      radS([4.6,4.1,3.6,2.7,1.65,1.75,1.91,2.14,2.14]),340,false),
    cs('',[[115.5,651.8],[118.2,646.6],[122.4,642.6],[126,641],[129.6,637]],radS([1.85,1.4,0.92,0.48])),
    cs('',[[115.5,651.8],[119.8,651.7],[123,652.9],[126,655.3],[128,658.4]],radS([1.52,1.3,0.8,0.46]))],
    1.35,0.32,[-4,705],[115.5,651.8,3.7,1900,210,0,3],(X,Y)=>Y<648||X>119?'Splenic vein · hilar tributary':'Splenic vein');
  // Left gastric vessels in the lesser omentum. The artery rises from the coeliac
  // trunk to the cardia, gives off an oesophageal branch and turns down the lesser
  // curvature. Its short branches pass behind the gastric wall. The broader vein
  // returns to the portal vein behind the first part of the duodenum.
  const gasA=tree([
    cs('Left gastric artery',[[3.45,688.7],[2.95,685.8],[3.3,682.7],[6,676],[11,665],[18,655],[24,644],[28,631],[29,617],[32,605],[37,595],[40,590]],
      radS([1.2,1.05,0.96,0.9,0.82]),300,true),
    cs('',[[40,590],[39.2,584],[37,579],[36.6,574],[38,569]],radS([0.74,0.62,0.48])),
    cs('',[[40,590],[44.8,594],[51,597.5],[57,599.8],[61,604],[63.6,612],[63,621],[60,631],[54,638],[46,643],[43,650]],radS([0.8,0.75,0.66,0.6,0.44])),
    cs('',[[44.8,594],[45.2,590.8],[46.8,587.3],[49,585]],radS([0.53,0.45,0.33])),
    cs('',[[61,604],[63.3,602.9],[66,602.7],[69,601]],radS([0.48,0.4,0.32])),
    cs('',[[63,621],[65.9,620],[68,620.5],[70,621]],radS([0.44,0.39,0.3])),
    cs('',[[54,638],[56.5,639],[58,640.8],[61,642]],radS([0.39,0.34,0.29]))],
    0.55,0.3,[3.3,689],[41,590,3.7,11000,170,0,3],(X,Y)=>Y<588&&X<42?'Left gastric artery · oesophageal branch':'Left gastric artery');
  const gasV=vein('Left gastric vein',[[-16,679],[-8,667],[2,656],[13,645],[20,632],[22.5,620],[26,605],[30,598],[36,594.8],[43,598],[51,602],[56,606],[59,613],[58,624],[54,633],[47,639],[39,643],[34,651],[32,656]],
    radS([1.7,1.6,1.52,1.42,1.2,1,0.78,0.5]),210,0.34);
  // Outside the tapered walls at the hilum (µm). The splenic capsule follows
  // the vessels inwards as connective tissue trabeculae.
  spl.sheath=(x,y)=>{const X=x/1000,Y=y/1000;
    if(X>132||Y<611||Y>661)return 1e9;
    return mn(sdf(splA.sh,X,Y)*1000-250,sdf(splV.sh,X,Y)*1000-210)};
  colicSpread();
  hepaticMasses(S.liver);
  // at the porta the hepatic ducts and vessels go into the liver wrapped in a sheath of connective tissue, which the hepatocytes end against
  const liverO=add('Liver',S.liver,0,liver,{sheath:(x,y)=>{const X=x/1000,Y=y/1000;const gap=hepaticGap(X< -36?bileR:bileL,X,Y);
    if(Y>637||Y<598||X<-68||X>4)return gap;
    const q=mn(mn(sdf(cbd.sh,X,Y),sdf(lhd.sh,X,Y))*1000-1500,mn(mn(sdf(pvR.sh,X,Y),sdf(pvL.sh,X,Y)),sdf(pvT.sh,X,Y))*1000-1100,mn(sdf(haR.sh,X,Y),sdf(haL.sh,X,Y))*1000-1000);
    return mn(gap,q-400*(vnoise(x/600,y/600,955)-0.5))}});
  hgHepatic(S.liver);
  hmLiver=liverO;
  // The ureters pass over the iliac vessels, descend on either side of the bladder and
  // turn medially through the detrusor. Each opens separately at one corner of the trigone.
  bladder.mrg=[];bladder.mrgW=0;
  const ureter=(side,kidneyO,upper,seed)=>{
    const path=sgn(upper.concat([[25,858],[22.8,868],[21.9,875],[20.6,880],[18.6,883.4],[15.4,885.6],[11.8,886.8],[7.5,887.4]]),side);
    const p=strokeP(path,prof(path,(s,L)=>mix(1.3,0.83,sstep(L-20,L-5,s))));
    // Keep the grid and the spacing of the folds above the pelvis. Count round the new
    // portion of the outline in proportion between the two unchanged points (see mkShape).
    const old=ST(sgn(upper.concat([[25,858],[15,871]]),side),1.3,4,true),n=p.length/2,extra=n-old.poly.length/2;
    const cnt=new Float64Array(n+1),moved=new Uint8Array(n);
    let i=0,j=n;
    while(p[2*i+1]<830){cnt[i]=old.cum[i];i++}
    while(p[2*(j-1)+1]<830){cnt[j]=old.cum[j-extra];j--}
    cnt[i]=old.cum[i];
    for(let h=i;h<j;h++){moved[h]=1;cnt[h+1]=cnt[h]+hyp(p[2*h+2]-p[2*h],p[2*h+3]-p[2*h+1])}
    const scale=(old.cum[j-extra]-cnt[i])/(cnt[j]-cnt[i]);
    for(let h=i+1;h<=j;h++)cnt[h]=cnt[i]+(cnt[h]-cnt[i])*scale;
    const sh=mkShape(p,4,old.h,true,[old.x0,old.y0],cnt,old.L,moved);sh.cum=cnt;
    const u=NEW(tubeOrg('Ureter',sh,'uro',{join:[kidneyO.pel],seed,muc:mucUro,tm:380,tsm:0,tmp:900,tad:300,
      fA:330,fP:1500,cut:20,mH:0.05,mE:0.48,sero:false,wf:ureterMuscle,subName:'Lamina propria'}));
    // The thin ureter carries its own muscle through the bladder wall. The mucosa
    // broadens to the bladder's at the lip, without dragging the whole detrusor with it.
    const box=side<0?[-30,870,-3,895]:[3,870,30,895];
    bladder.mrg.push(Object.assign(mb(u,box,true,375),{j0:1300,j1:3100}));
    u.mrg=[Object.assign(mb(bladder,box,false,375),{tmp:u.tm+u.tmp+u.tad-bladder.tm,tad:0})];u.mrgW=1;
    uroLips(bladder,u,[[15*side,884.3],[11.5*side,888]]);
    // Proximally, let folds rise only beyond the ureteropelvic junction.
    // The two walls share one lining round both lips. The renal pelvis
    // also draws this wall where it has not yielded to the ureter.
    const pel=kidneyO.pel,limit=kidneyO.sy+22;
    kidneyO.ureter=u;
    const pelvis={sh:pel,tm:u.tm,tsm:0,tmp:u.tmp,tad:u.tad,bx:[-80,720,80,limit],j0:2000,j1:3100};
    u.mrg.push(pelvis);
    uroLips(pelvis,u,side<0?[[-65.78,766.63],[-63.48,763.98]]:[[64.75,752.5],[67.29,754.75]]);
    kidneyO.lips=pelvis.lips;
    u.fn=(x,y,px,d,o)=>{
      if(y<limit*1000){
        const X=x/1000,Y=y/1000,dp=sdf(pel,X,Y);
        if(dp<1.5||dp-d<1.5){
          if(pelvicWall(x,y,px,kidneyO,dp,d,false)!==false)return;
          // The wall is thinner here than the ureter's. Its fat belongs to the kidney.
          const k=sdf(kidneyO.sh,X,Y);
          if(k>=0)return false;
          gOrg='Kidney';return kidney(x,y,px,k,kidneyO)}}
      return tube(x,y,px,d,o)};
    return u};
  const urR=ureter(-1,kR,[[66,763],[60,774],[54,792],[46,815],[35,838]],942);
  const urL=ureter(1,kL,[[67,752],[61,763],[55,782],[47,808],[36,834]],943);
  ovarianLigaments();
  // The folds stop at the orifices. Between them the mucosa of the trigone is smooth.
  const trigone=Object.assign({},bladder,{fA:0,mucName:'Trigone'});
  const plain=Object.assign({},bladder,{mrg:null}),base=Object.assign({},trigone,{mrg:null});
  // The bladder is drawn first. Choose the nearer wall here, so the tunnel need
  // not be sampled twice. Away from the openings the detrusor keeps its full
  // thickness and the two walls need never be compared inside the tube.
  bladder.fn=(x,y,px,d,o)=>{
    const low=y>=886000;
    if(d<(low?0:-o.jm)){gLab='Lumen';return}
    const u=x<0?urR:urL,e=sdf(u.sh,x/1000,y/1000);
    if(e<0&&d<0){gLab='Lumen';return}
    const thin=e<d&&e<u.ext,wall=low?trigone:o;
    // The detrusor lies 600 to 4800 µm deep. Even allowing 375 µm of rounding, this band is muscle.
    if(!thin&&d>=0.975&&d<4.8){detrusor(x,y,px,o.lace,o.weave,d*1000-600,4800-d*1000);return}
    // Within 0.9 mm of both outlines neither wall has folds and even the deepest
    // point (525 µm) is mucosa. The smooth trigone also needs no fold calculation.
    if(d>=0&&e>=0&&d<=0.9&&e<=0.9){
      const a=d*1000,b=e*1000,md=abs(a-b),h=1-md/1500;
      return flatUro(x,y,px,mn(a,b)-h*h*375,thin?u:wall,md)}
    if(thin)return tube(x,y,px,e,u);
    if(low&&d<0.6&&e>=d+1.5)return flatUro(x,y,px,d*1000,trigone,1500);
    return tube(x,y,px,d,e>=u.sh.band-0.1?(low?base:plain):wall)};
  addBladderUC(bladder);addBladderCIS(bladder);addUreterUC(urL,kL);addPelvisUC(kL);
  // The great vessels and their branches. Arteries lie in front of veins, except that the renal veins lie in front of their arteries and the left
  // renal vein crosses in front of the aorta; the left common iliac vein passes behind the right common iliac artery; in the thigh the vein is
  // medial to the artery. None of them looks at what lies in front of it: the liver, the pancreas, the duodenum, the loops of bowel and the
  // vessels and ducts of the porta come earlier in the list and are drawn over them, and each vessel runs on behind, its wall and its blood
  // going straight under the edge of what covers it. (The owner chose this over walls that close against whatever lies in front: it is far
  // easier to read.)
  const seg=(a,b,c)=>(X,Y)=>Y<850?a:Y<902?b:c;
  // The renal vessels. The left renal vein is long: from the hilum it crosses in front of the aorta below the third part of the duodenum,
  // narrowed where it passes between the aorta and the superior mesenteric artery, and widens as it opens into the left side of the
  // vena cava. The left renal artery leaves the side of the aorta just below it and runs up and out behind its vein to the hilum. The right
  // renal artery leaves the other side of the aorta, crosses the narrow space between the aorta and the vena cava, and passes behind the vena
  // cava to its kidney, rising a little on the way; the right renal vein is short, and opens, widening, into the right side of the vena cava
  // below the artery. (Radii are spread evenly along each course: see radS.)
  const lrv=V('Renal vein',[[58,744],[50,745.3],[40,746.4],[30,746.6],[20,745.8],[12,744.8],[4,743.9],[-2,744],[-8,744.6],[-12,745]],
    radS([3.6,3.75,3.85,3.95,4,4,3.9,3.75,3.6,3.45,3.35,3.35,3.75,4.25,4.35]),400,false,null,true);
  const lra=V('Renal artery',[[11,754.4],[17,754.2],[24,753],[32,750.4],[40,746.2],[47,741.7],[53,738.4],[59,736]],radS([2.6,2.6,2.6,2.55,2.5]),600,true,null,true);
  const iaN=seg('Common iliac artery','External iliac artery','Femoral artery'),ivN=seg('Common iliac vein','External iliac vein','Femoral vein');
  const iaE=(X,Y)=>sstep(862,822,Y);   // the common iliac artery is elastic like the aorta; by the external iliac the wall is muscular
  const iaL=V('Iliac artery',[[9,794],[27,821],[45,848],[55,876],[58,903],[57,960],[57,1040],[58,1108]],[5.8,5.2,4.6,4.2,4,3.8,3.4,2.6],800,true,{nameAt:iaN,elAt:iaE});
  const iaR=V('Iliac artery',[[6,794],[-13,820],[-36,845],[-52,874],[-58,903],[-57,960],[-57,1040],[-58,1108]],[5.8,5.2,4.6,4.2,4,3.8,3.4,2.6],800,true,{nameAt:iaN,elAt:iaE});
  // The internal iliacs run down and medially into the pelvis behind
  // the ureters. Their divisions leave this section. The external
  // iliacs continue over the pelvic brim towards the femoral vessels.
  const iiL=V('Internal iliac artery',[[44,846],[41.5,851],[37.4,857.5],[33.6,867],[32.5,877]],
    [3.25,3.05,2.8,2.6,2.25],570,true,null,true);
  const iiR=V('Internal iliac artery',[[-35,844],[-35.5,850],[-33.5,857],[-32.5,867],[-34,877]],
    [3.25,3.05,2.8,2.6,2.25],570,true,null,true);
  jn(iaL,iiL,[34,838,54,863],1050,2600,iaL.sh);
  jn(iaR,iiR,[-48,836,-26,864],1050,2600,iaR.sh);
  const ao=add('Abdominal aorta',ST([[8,552],[9,650],[8,792]],8.5,3,true),1.5,vessel,{w:1500,art:true});
  const ivS=ST([[-15,548],[-14,650],[-13,792]],9.5,2,true);
  // The upper and abdominal cava overlap behind the liver. The right adrenal vein enters the cava in the
  // gap between the duodenum and pancreas. Take this stretch straight from the caval outline and trace it
  // with its tributary. The ends of the stretch lie under the bowel and pancreas, so the rest of the
  // cava, including the renal and iliac junctions, keeps its own grid and wall pattern.
  const rim=[],ip=ivS.poly;
  for(let i=0;i<ip.length;i+=2)if(ip[i+1]>674&&ip[i+1]<703)rim.push(ip[i],ip[i+1]);
  const rav=cs('Right adrenal vein',[[-58.7,688],[-51,689],[-40,689.6],[-30,689.1],[-21,688]],radS([0.95,1.35,1.55,1.8]),240,false);
  tree([{name:'Inferior vena cava',sh:mkShape(rim,2,0.25),w:600,art:false},rav],0.9,0.2,[-14,701],[-13.7,688.2,10.7,1800,240,0,2],
    X=>X<-24?'Right adrenal vein':'Inferior vena cava');
  const ivc=add('Inferior vena cava',ivS,0.6,vessel,{w:600,art:false});
  // The left adrenal vein descends behind the pancreas and opens into the left renal vein.
  const lav=vein('Left adrenal vein',[[62.6,685],[56.5,684.6],[52.7,688],[50.5,699],[49.3,711],[49,724],[47.2,735],[41,745.5]],radS([1,1.3,1.55,1.65,1.75,2.1]),250,0.25);
  // At the renal vessels the aorta bends a little to the left and the vena cava to the right, which opens the space between them where the right
  // renal artery crosses it; the vena cava is fuller where the right renal vein opens into it.
  reshape(ao,(Y,s)=>s<0?0.6*bump(Y,752,16):0.6*bump(Y,758,18));
  reshape(ivc,(Y,s)=>s>0?-1.4*bump(Y,750,13):-1*bump(Y,757,15));
  const rrv=V('Renal vein',[[-14,758.4],[-20,758.2],[-26,757.7],[-33,756.8],[-40,756.2],[-47,755.9],[-53,755.9],[-57,756]],radS([4.6,4.45,4.15,3.95,4,3.85,3.6]),400,false,null,true);
  const rra=V('Renal artery',[[4,751.7],[-1,751.75],[-6,751.4],[-14,750.3],[-24,749.2],[-33,748.6],[-42,748.8],[-50,749.4],[-58,750]],radS([2.5,2.5,2.5,2.45,2.4]),600,true,null,true);
  const ivL=V('Iliac vein',[[-12,796],[6,813],[27,833],[41,857],[49,882],[50,904],[49,960],[49,1040],[53,1106]],[7,6.5,6,5.5,5,4.8,4.4,4,3],400,false,{nameAt:ivN});
  const ivR=V('Iliac vein',[[-15,796],[-30,829],[-44,856],[-51,882],[-50,904],[-49,960],[-49,1040],[-53,1106]],[7,6.5,6,5.5,5,4.8,4.4,3.8,3],400,false,{nameAt:ivN});
  // The iliac and femoral veins run beside their arteries and partly behind them: each keeps a wall of its own along its artery.
  ivL.over=iaL;ivR.over=iaR;
  // Valves of the femoral veins: a point of the lumen at each one's level (mm), and which way the heart lies. The lumen's axis and half-width there are measured.
  const vv=(o,L)=>{o.valves=L.map(([X,Y,dx,dy])=>{const l=hyp(dx,dy),ux=dx/l,uy=dy/l,A=o.over;let t0=1e9,t1=-1e9;
    for(let t=-9;t<=9;t+=0.01){const qx=X-uy*t,qy=Y+ux*t;if(sdf(o.sh,qx,qy)<0&&(!A||sdf(A.sh,qx,qy)*1000-A.w>o.w)){if(t<t0)t0=t;if(t>t1)t1=t}}
    const m=(t0+t1)/2;return [X-uy*m,Y+ux*m,ux,uy,(t1-t0)*500]})};
  vv(ivL,[[48.5,940,1,-56],[48.4,1010,0,-1],[50.6,1080,-4,-66]]);vv(ivR,[[-48.5,940,-1,-56],[-48.4,1010,0,-1],[-50.6,1080,4,-66]]);
  ao.join=[iaL.sh,iaR.sh];for(const a of [iaL,iaR])a.join=[ao.sh];
  ivc.join=[cava.sh,ivL.sh,ivR.sh];for(const v of [ivL,ivR])v.join=[ivc.sh];
  // (The left renal artery was made before the aorta; in the list, put it after, as the right one is: inside the aorta, where a point could be
  // either's, the aorta, being looked at first, settles it without asking the branch. The left adrenal vein also crosses in front of this artery.)
  ORG.splice(ORG.indexOf(lra),1);ORG.splice(ORG.indexOf(lav)+1,0,lra);
  jn(aoT,brachio,[1,330,19,355],1400,3100,6);
  jn(aoT,carotid,[17,329,27,352],1200,3000,6);
  jn(aoT,subclavian,[26,330,43,361],1300,3000,6);
  jn(ao,lra,[6,744,28,764],1600,3500,7.5);jn(ao,rra,[-12,742,9,762],1600,3500,7.5);jn(ivc,lrv,[-18,734,4,754],1600,3000,6);jn(ivc,rrv,[-34,748,-8,768],1600,3000,6);
  jn(lrv,lav,[32,735,48,749],900,1800,4);
  jn(hepatic,splA,[2,682,16,696],420,1800,3.2);
  jn(hepatic,gasA,[-1,682,7,692],340,1600,2.7);
  jn(portal,gasV,[-23,665,-6,687],260,1500,2.5);
  jn(portal,splV,[-12,694,7,714],440,2200,3.6);
  for(const v of [ao,ivc,lra,rra,lrv,rrv,lav,hepatic,portal,splA,splV,gasA,gasV]){const gv=o=>!o.art&&o.w>=600;v.vjR=gv(v)||v.vj.some(J=>gv(J.o))?700:60}   // (vjR: how far from a line where its wall's pattern changes a vessel must know of it: a great vein's bundles of muscle are long)
  // Behind the neck of the pancreas the SMV joins the splenic vein
  // to form the portal vein. The SMA opens into the aorta here only,
  // then retains its own wall as it passes in front of the aorta.
  smv.join=[portal.sh,splV.sh];portal.join=[smv.sh];splV.join=[smv.sh];
  const origin=[2,699,12,707];sma.join=[{sh:ao.sh,bx:origin}];ao.join.push({sh:sma.sh,bx:origin});
  kR.under=[urR,rra,rrv];kL.under=[urL,lra,lrv];
  renalCarcinoma(kL,lrv);
  vhlKidneys(kR,kL);
  amlKidneys(kR,kL);
  addCysticNephroma(kL);
  // (hil: where a node's hilum is, mm, and the direction inwards from it: here the lower end of the short axis)
  idcAxilla();
  reactiveNodes(false);
  histioNodes(false);
  flNodes();
  both(s=>{
    const ax=EL(s*152,399,6.5,4.2,s*-0.5,3);
    if(s<0)NEW(add('Axillary lymph node',ax,0,melNode,{path:'mel'}));
    add('Axillary lymph node',ax,0,lymphNode,{hil:[s*(152+4.2*sin(0.5)),399+4.2*cos(0.5),-s*sin(0.5),-cos(0.5)]})});
  both(s=>add('Inguinal lymph node',EL(s*38,918,6,4,0,3),0,lymphNode,{hil:[s*38,922,0,-1]}));   // medial to the femoral vein

  both(s=>{
    const sh=ST(sgn([[68,965],[66,1090],[68,1195]],s),3.2,2);
    if(s>0)addPlexiformNeurofibroma(sh);
    add('Sciatic nerve',sh,0,nerve)
  });
  mfsThigh();
  addThighs(legs);
  // Broad upper pole below the ear, tapering to a narrower parotid tail.
  both(s=>add('Parotid gland',SP(sgn([[44.6,165.3],[48,163.1],[51.3,163.5],[54.8,167],[55.5,171.7],[54.9,174.5],[55.2,178],[53.7,182],[53.2,185.4],[49.8,190.3],[46.4,192.8],[43.3,191.3],[42.6,187],[40.9,182.8],[41.4,177.8],[41,173.2],[43.1,170.6]],s),2),0,parotid,{sal:1}));
  both(s=>NEW(add('Submandibular gland',SP(sgn([[26,207.8],[28.1,206.7],[30.2,204.8],[34.7,205.1],[36.9,207.2],[37.4,210.7],[36,214.3],[35.6,217.6],[33.3,219.3],[30.2,221.3],[26.9,220.4],[24.6,217],[24.1,212.9]],s),2),0,parotid,{sal:2,muc:0.3,fat:0.05})));   // a mixed gland: mostly serous acini, some mucous
  both(s=>NEW(add('Sympathetic ganglion',EL(s*30,236,2.4,6.5,s*0.1,2),0,ganglion)));   // superior cervical ganglion, behind the carotid sheath
  // ---- head ----
  // The cerebrum is cut through the thalamus. In the midline, from above: the corpus callosum, the septum pellucidum between the lateral ventricles, the
  // fornix, and the third ventricle between the two thalami. Lateral to each thalamus the internal capsule runs down to the cerebral peduncle; then the
  // globus pallidus and putamen, the claustrum, and the insula in the depth of the lateral fissure. The caudate lies in the wall of the lateral ventricle.
  const wm=n=>(x,y,px)=>{whiteM(x,y,px);gLab=n};
  both(s=>{const o=NEW(add('Substantia nigra',EL(s*5.2,103.2,1.3,4.2,s*-0.3,2),0,nigraC));if(s>0)S.nigC=o.sh});
  both(s=>NEW(add('Cerebral peduncle',EL(s*9.8,105.5,4.6,7,s*-0.25,2),0,wm('Corticospinal and corticopontine fibres'))));
  // The floor of the third ventricle: hypothalamus, with the mammillary bodies in front of the midbrain.
  both(s=>NEW(add('Mammillary body',EL(s*2.3,100.3,1.9,1.9,0,2),0,deepGrey,{k:3})));
  NEW(add('Hypothalamus',SP(mirrorHalf([[0,89.4],[3.2,88.4],[6.6,90.6],[8,96],[5.6,101.6],[0,102.6]]),2),0,deepGrey,{k:3}));
  // Principal olive cut along its long axis, with unequal secondary folds.
  const oliveC=mkShape(crSpline([[3.85,153.7],[4.6,152.8],[3.9,152.1],[4.3,151.4],[5.15,151.8],[5.25,151.1],[4.9,150.5],
    [5.4,149.2],[6.18,149.7],[6.25,150.7],[7,150.26],[7.45,151.35],[6.49,152.13],[6.4,152.8],[7.46,152.37],
    [7.88,153.37],[6.86,154.1],[7.65,154.65],[7.73,155.55],[6.69,155.85],[6.9,156.55],[7.55,157],
    [7.02,157.64],[6.05,157.56],[6.45,158.49],[7.1,159.3],[6.1,159.58],[5.7,160.68],[4.97,160.1],[5.21,159.14],
    [4.35,158.65],[4.8,157.57],[3.85,157.42],[3.89,156.68],[4.52,156.2],[3.85,155.94]],true,0.16),0.65,0.06);
  const stemC=add('Brainstem',SP(mirrorHalf([[0,100],[9,104],[13,110],[15.5,118],[15.5,130],[13,138],[9.5,144],[8.8,152],[8.4,160],[8,168],[7.5,176],[6.9,183],[5.6,188.5],[3.2,192],[0,193.2]]),2),0,brainstem,{cor:true,olive:oliveC});
  // Below the foramen magnum the section follows the spinal cord down inside its dural sac, between the lateral masses of the atlas and the axis with
  // their joints, the vertebral artery climbing from one transverse process to the next. Then it comes forward: it leaves the cord and the canal, passes
  // through the body of the axis and the muscle and fascia in front of the spine, and so reaches the back wall of the pharynx, above the larynx.
  const cBone=(n,sh)=>NEW(add(n,sh,0,(x,y,px,d)=>{bone(x,y,px,-d,0.6,0.85,1,sh)}));
  const joint=(n,pts,s)=>NEW(add(n,ST(sgn(pts,s),0.8,1),0,(x,y,px,d)=>{if(-d>0.68){gLab='Joint cavity';return}cartilage(x,y,px,300);gLab='Articular cartilage'}));
  const band=(n,pts,R,a)=>NEW(add(n,ST(pts,R,1,true),0,(x,y,px,d,o)=>{gLab=a<0.5?'Loose connective tissue':'Dense connective tissue';fibroD(x,y,px,a,o,-d*1000)}));
  both(s=>{
    V('Vertebral artery',sgn([[26.8,190.2],[27.7,185.2],[31.3,180],[33.3,175.2]],s),1.6,420,true);                    // from the transverse process of the axis to that of the atlas
    NEW(add('Vertebral artery',EL(s*10.7,162.8,1.25,1.6,0,2,true),0.35,vessel,{w:350,art:true,xs:true}));                       // and again inside the dura, beside the medulla
    for(const r of [[[7,169.55],[7.9,170.4],[9.6,172],[11.4,174],[12.3,175]],[[6.35,180.15],[7.2,181.2],[9,183.4],[10.9,186],[11.7,187.1]]])   // rootlets of the first and second cervical nerves, crossing the fluid
      NEW(add('Spinal nerve rootlets',ST(sgn(r.slice(1,4),s),0.32,1),0,(x,y,px,d,o)=>{gLab='Nerve root';if(curveAt(o.cv,x/1000,y/1000))axons(cvS*1000,cvN*1000,px);else axons(y,x,px)},
        {cv:mkCurve(crSpline(sgn(r,s),false,0.4),1.2,0.12)}));   // (its fibres follow its course, which is run on a little past both ends)
    joint('Atlanto-occipital joint',[[15.3,169.3],[17.6,170.1],[20.4,170.4],[23.6,169.95],[25.9,169]],s);
    joint('Lateral atlanto-axial joint',[[15,178.4],[19.5,179.2],[24,180.15]],s)});
  S.cavPts=mirrorHalf([[0,12],[35,14],[55,33],[65,70],[64,104],[56,130],[38,142.5],[25,147.5],[17.5,153],[14,160],[9,164],[0,165]]);S.cav=SP(S.cavPts,9,true);S.tabC=scalpTable(S.cav,1);   // (the floor of the posterior fossa funnels down to the foramen magnum)
  {const can=SP(mirrorHalf([[0,157],[8,157.3],[11.8,159.5],[13.1,163.5],[13.4,168],[13.4,174],[13,178.5],[12.75,182],[12.7,186],[12.1,189.4],[10.4,192.6],[6.4,195.1],[0,196]]),2,true),
      lin=mkCurve(crSpline([[16.096,156],[15.332,158],[14.88,159],[14.27,160],[13.5,161],[12.92,162],[12.62,163],[12.51,164],[12.49,165.5],[12.5,167],[12.5,168.5]],false,0.1),2,0.1);
    curveAt(lin,15.332,158);const arc=sarc(S.cav,15.332,158)-cvS;curveAt(lin,12.5,168);const P=arc+cvS-sarc(can,12.5,168)+can.L/2;   // (distance along the arachnoid at the lowest point of the sac, counted from the vertex)
    both(s=>NEW(add('Dura mater',mkShape([s*14,158,s*16,158,s*16,168,s*11.8,168,s*11.8,162.2],1,0.25),0,foramenC,{lin,can,arc})));
    NEW(add('Spinal canal',can,0,sacC,{P,K:P-S.cav.L/2}))}
  both(s=>{
    NEW(add('Occipital bone',EL(s*20.3,166.2,6.8,3.5,0,2),0,(x,y,px,d)=>{const q=sdf(S.cav,x/1000,y/1000);gLab='';bone(x,y,px,mx(-d,q>1.2&&q<7.4?mn(q-1.2,7.4-q):-1),0.8,0.8);gLab='Occipital condyle · '+gLab.charAt(0).toLowerCase()+gLab.slice(1)}));   // (one bone with the skull above it: no shell between them)
    cBone('C1 (atlas)',SP(sgn([[14.2,169.7],[17,170.7],[20.4,171.1],[24,170.6],[27,169.5],[29.2,171.6],[32,172.4],[35.5,173],[37.6,174.6],[36.6,176.8],[33,177.4],[29.6,177.6],[26.6,179.6],[20.5,178.6],[14.9,177.6],[13.4,175.4],[13.2,172]],s),2))});
  cBone('C2 (axis)',SP(mirrorHalf([[0,201.2],[7,200.9],[12.5,199.2],[18,195.6],[22.6,192],[25.5,193.2],[29,192.6],[30.2,190],[28.8,187.6],[26,186.4],[25.2,182.8],[23.6,180.9],[18.5,179.9],[13.9,179],[12.7,180.6],[12.6,185],[12.1,189],[10.5,192.4],[6.5,195],[0,195.9]]),2));
  band('Prevertebral fascia',[[-24,204.2],[-12,203.3],[0,203.1],[12,203.3],[24,204.2]],0.25,0.78);
  band('Retropharyngeal space',[[-22,204.9],[-12,204.05],[0,203.85],[12,204.05],[22,204.9]],0.5,0.3);
  NEW(add('Pharynx',ST([[-17.8,218.6],[-18.65,214.2],[-18.2,210.1],[-15.2,206.6],[-10,205.2],[-5,204.9],[0,204.85],[5,204.9],[10,205.2],[15.2,206.6],[18.2,210.1],[18.65,214.2],[17.8,218.6]],0.55,1),0,
    (x,y,px)=>{if(abs(x)>14500)muscleX(x,y,px);else muscle(x,y,px,1,0);gLab='Pharyngeal constrictor'}));
  both(s=>{cBone('Hyoid bone',EL(s*21,212.3,1.5,2,0,1.5));band('Thyrohyoid membrane',sgn([[20.6,214.2],[19.4,216.8],[18.3,219.3]],s),0.35,0.78)});
  // Hemispheres alongside the pons. Leave a white peduncular core
  // continuous with the brainstem and a bed for the dentate ribbon.
  const cp=crSpline([[12,117],[18,114.8],[27,111.8],[37.2,112.5],[45,114.6],[50,119.5],[50.3,126],[47.4,132],
    [41,136.5],[33,139.2],[25,141],[19,140],[15.1,136.8],[11,132]],true,0.45);
  const cb=cerebellarFolds(cp,[
    [[17,112],[18,116],[17.8,119.6]],
    [[24,110],[23,115.4],[21.1,118.2],[21,120.6]],
    [[34,110],[33,114.4],[29.4,118.1],[27.1,120.5]],
    [[44,112],[41,116],[38.8,118.4],[34.4,120],[31,122.2]],
    [[52,118],[47,120.4],[41.6,121.7],[38.1,123.6]],
    [[53,125],[46,125.9],[42.4,126.7],[36,126.4],[32.7,125.2]],
    [[50,132],[44.8,131.6],[40.3,130.1],[37.5,130.2]],
    [[40.5,139],[39,134.7],[35.5,132.3],[32.9,129],[31,129]],
    [[32.4,142],[31.8,137],[29.7,135.2],[27.4,131.5]],
    [[24.3,143],[24.3,137.3],[21.3,134],[20.5,131.1]],
    [[15,140],[17.4,136.8],[16.8,133.3]]
  ],false);
  // Folded ribbon of the dentate nucleus, open medially towards its hilum.
  const dent=mkShape(strokeP([[19.6,124.35],[20.4,123.3],[21.4,123.95],[22.3,123.2],[23.6,123.8],[24.7,123.1],
    [25.8,123.6],[27.2,123.3],[27.9,124.2],[29.1,124.4],[28.95,125.3],[30,126.3],[29.15,127.1],[29,128.35],
    [27.9,128.2],[26.6,129.1],[25.5,128.15],[24.3,129.3],[23.1,128.5],[21.8,129.2],[20.7,128.3],[19.4,128.65]],
    0.34,0.13),0.55,0.045);
  both(s=>NEW(add('Dentate nucleus',s<0?mirS(dent):dent,0,deepGrey,{k:3})));
  stemC.cb=cb;
  addHaemangioblastoma(cb);
  addNodularMedulloblastoma(cb);
  addPilocytic(cb);
  const cbSh=mkShape(cp,1,0.15);
  both(s=>add('Cerebellum',s<0?mirS(cbSh):cbSh,0,cerebellum,cb));
  addSega();
  S.callosum=ST([[-26,61.5],[-14,58.8],[0,58.2],[14,58.8],[26,61.5]],2.1,3);
  NEW(add('Corpus callosum',S.callosum,0,gbmMass,{path:'gbm'}));
  NEW(add('Corpus callosum',S.callosum,0,wm('Commissural fibres')));
  addDeepBrain();
  NEW(add('Septum pellucidum',ST([[0,60],[0,66.2]],0.4,2),0,(x,y,px)=>{cortexG(x,y,px,100);gLab='Glial sheet'}));
  both(s=>NEW(add('Fornix',EL(s*1.8,67.9,1.5,1.6,0,2),0,wm('White matter'))));
  // Choroid plexus of the lateral ventricle: a tuft that hangs into the ventricle from the choroid fissure, the cleft between the fornix and the thalamus,
  // on a stalk of tela choroidea.
  both(s=>{const tela=ST(sgn([[3.5,67.3],[4.7,66.3],[6.3,65.5]],s),0.09,1.5);
    NEW(add('Choroid plexus',EL(s*6.3,65.4,2.9,0.95,s*-0.3,2),0,choroid,{at:tela}));
    NEW(add('Tela choroidea',tela,0,(x,y,px)=>{gLab='Loose connective tissue';fibro(x,y,px,0.6,583)}))});
  // The caudate bulges into the lateral angle. Draw the ependyma over its
  // convexity, then the nucleus just beneath the lining.
  both(s=>add('Lateral ventricle',mkShape(crSpline(sgn([[0.55,60.6],[6,60.7],[12,60.9],[17.6,61.3],
    [18,61.7],[15.6,62.1],[14,63.2],[13,64.8],[10.2,65.6],[7.8,66.3],[2.2,67],[0.6,66]],s),true,0.3),2,0.1,true),0.022,ventricle));
  both(s=>NEW(add('Caudate nucleus',SP(sgn([[13,63.7],[14.8,62],[18.2,61.6],[20.8,63.3],
    [20,66.4],[17.5,68.2],[14.9,66.2],[12.6,65.2]],s),2),0,deepGrey,{k:1})));
  // Coronal section through the body of the hippocampus. The temporal horn
  // cups the superior and lateral surfaces. Share the geometry on the two
  // sides, but keep the individual cells in slide coordinates.
  const hpShape=(p,arc)=>mkShape(crSpline(p,true,0.16),1,0.07,arc),hpCurve=p=>{
    // Keep unsigned distances, including at the ends of the two blades.
    // Interpolating signed offsets past an end would add a false band.
    const c=mkCurve(crSpline(p,false,0.1),1.6,0.045);
    // Keep the side of the layer separately for the names of its banks.
    c.inner=new Uint8Array(c.n.length);
    for(let i=0;i<c.n.length;i++){c.inner[i]=c.n[i]>0?1:0;c.n[i]=abs(c.n[i])}
    return c};
  const horn=hpShape([[24.3,96.5],[26.7,95.64],[29.75,95.72],[32.59,96.85],[34.61,98.55],[34.57,101.02],[33.97,101.89],
    [33.79,100.47],[33.22,99.48],[31.56,98.35],[29.47,97.35],[27.67,96.94],[24.65,97.24]],true);
  const fim=hpShape([[21.84,97.86],[22.75,97.16],[24.28,96.7],[24.72,97.1],[26.54,97.2],[25.53,97.58],
    [23.81,98.32],[22.49,98.51]]);
  const bodyHP=hpShape([[21.39,100.29],[22.21,98.47],[24.73,97.07],[27.62,96.65],[30.4,97.14],[33.6,99.02],
    [34.03,100.55],[33.42,101.97],[31.87,103.04],[29.53,104.15],[26.9,104.87],[24.83,105.05],[23.21,105.64],
    [20.63,106.08],[19.94,105.09],[20.85,103.19],[21.75,101.66]]);
  // The subiculum continues into CA1 along the floor. CA2 turns the lateral
  // corner. CA3 doubles back into the hilus between unequal dentate blades.
  const ca=hpCurve([[20.65,104.98],[22.6,104.1],[24.41,103.7],[26.51,103.5],[28.19,103.03],[29.64,102.37],
    [31.39,101.68],[32.14,100.88],[31.75,100.02],[29.99,98.98],[28.47,98.38],[27.13,98.26],[25.31,98.83],
    [23.84,99.14],[23.38,99.75],[23.88,100.19],[25.15,99.94],[26.64,100.26],[27.5,100.2]]);
  const dg=hpCurve([[22.16,99.59],[22.53,100.33],[23.14,100.98],[24.17,100.87],[24.98,100.76],[26.27,101.27],
    [27.06,100.96],[27.92,101.09],[28.52,100.57],[28.63,99.72],[27.86,99.26],[26.99,99.41],[26.37,99.29]]);
  const cleft=mkShape(strokeP([[21.28,101.68],[22.28,101.6],[23.34,101.75],[24.7,101.5],[25.92,101.88]],
    [0.44,0.28,0.16,0.07,0.025],0.13),0.6,0.035);
  both(s=>{const tela=ST(sgn([[24.5,96.55],[25.7,96.4],[26.9,96.35]],s),0.07,1.5);   // in the temporal horn the fissure is at its medial end, above the fimbria
    NEW(add('Choroid plexus',EL(s*26.9,96.38,1.7,0.4,s*-0.03,2),0,choroid,{at:tela}));
    NEW(add('Tela choroidea',tela,0,(x,y,px)=>{gLab='Loose connective tissue';fibro(x,y,px,0.6,583)}))});
  const wide=adTemporalHorns(hpShape);
  both(s=>NEW(add('Lateral ventricle',s<0?mirS(horn):horn,0.022,ventricle,{lum:'Temporal horn'})));
  both(s=>NEW(add('Fimbria',s<0?mirS(fim):fim,0,wm('White matter'))));
  both(s=>NEW(add('Hippocampus',s<0?mirS(bodyHP):bodyHP,0,adHippocampus,
    {ca,dg,horn:wide,cleft,path:'alzheimers',ad:true})));
  both(s=>NEW(add('Hippocampus',s<0?mirS(bodyHP):bodyHP,0,hippocampusCase,{ca,dg,horn,cleft})));
  NEW(add('Third ventricle',ST([[0,69.6],[0,74],[0,81],[0,88]],radS([0.92,0.62,0.87,0.55]),2,true),0.022,ventricle,{lum:'Third ventricle'}));
  // The thalamus in parts (u to the side and v downward along the axes of its oval): the internal medullary lamina wraps the mediodorsal nucleus and
  // forks round the anterior nucleus; the reticular nucleus is a shell on the lateral side, outside the external medullary lamina.
  const thalPt=(X,Y,dep)=>{const dx=abs(X)-10.5,dy=Y-76.5,u=dx*0.9928-dy*0.1197,v=dx*0.1197+dy*0.9928,qm=hyp((u+4.6)/3.6,(v-0.6)/4.7),qa=hyp((u+3)/2.2,(v+6.4)/1.7),lat=sstep(-2,0.5,u);
    const tm=(qm-1)*4.1,ta=(qa-1)*1.95,we=lat*sstep(0.5,0.62,dep)*sstep(1,0.88,dep),wt=sstep(0.7,0.5,hyp(u+3.5,v-6.9));
    dgN=qa<1?'Anterior nucleus':qm<1?'Mediodorsal nucleus':dep<0.6&&lat>0.5?'Reticular nucleus':'Ventral lateral nucleus';
    dgL='Internal medullary lamina';dgW=mx(sstep(-0.08,0.06,tm)*sstep(0.5,0.34,tm)*sstep(-7.2,-5.6,u)*sstep(4.9,2.9,v),sstep(-0.08,0.06,ta)*sstep(0.38,0.24,ta));   // the lamina fades out below the mediodorsal nucleus
    if(we>dgW){dgW=we;dgL='External medullary lamina'}
    if(wt>dgW){dgW=wt;dgL='Mammillothalamic tract'}};
  both(s=>NEW(add('Thalamus',SP(sgn([[0.45,71.4],[1.7,68.2],[6.5,66.1],[12.3,65.2],[16.6,68.4],
    [19.6,74.2],[17.7,80.3],[14.2,85],[8.9,87.1],[4,85.9],[0.45,81.1]],s),2),0,deepGrey,{k:0,pt:thalPt})));
  both(s=>NEW(add('Internal capsule',ST(sgn([[23.5,63],[22,75],[17.5,89],[11,100.5]],s),[2.1,2,1.9,2.2],2),0,wm('Projection fibres'))));
  // The globus pallidus in its two segments: the medial medullary lamina runs down its length, the lateral one divides it from the putamen.
  const gpPt=(X,Y,dep)=>{const dx=abs(X)-26.8,dy=Y-79.5,u=dx*0.9759+dy*0.2182,v=dy*0.9759-dx*0.2182,m=u+0.55-0.35*v*v/43.6,wl=sstep(0.2,0.6,u)*sstep(0.42,0.3,dep);   // m: mm lateral to the medial lamina
    dgN=m>0?'External segment':'Internal segment';dgL='Medial medullary lamina';dgW=sstep(0.26,0.1,abs(m))*sstep(5.9,5.2,abs(v));
    if(wl>dgW){dgW=wl;dgL='Lateral medullary lamina'}};
  // Together the pallidum and putamen form a wedge with its apex at
  // the internal capsule. The putamen cups the outer pallidal segment.
  both(s=>NEW(add('Globus pallidus',SP(sgn([[23.3,78.6],[26,74.9],[29.1,71.7],[30.1,74.8],
    [29.6,80.1],[28.4,83.9],[25.9,86.8],[22.1,84.1],[21.7,81.5]],s),2),0,deepGrey,{k:2,pt:gpPt})));
  both(s=>NEW(add('Putamen',SP(sgn([[26,74.9],[29.2,69.2],[32.4,65.7],[34.6,65.8],[36.2,70.1],
    [36,76.8],[34.3,82.3],[30.2,86.3],[26,87.4],[24.7,85.2]],s),2),0,deepGrey,{k:1})));
  both(s=>{const o=NEW(add('Claustrum',ST(sgn([[37.6,67],[38.6,77],[37.4,87]],s),0.45,2),0,deepGrey,{k:3}));if(s>0)S.claustrum=o.sh});
  S.deep=ORG.filter(o=>o.fn===deepGrey&&o.k!==3).map(o=>o.sh);   // (where perforating arterioles run)
  const cerebralOutline=crSpline(mirrorHalf([[0,13.3],[34.5,15.2],[54,33.8],[63.8,70],[62.6,100],[49,112.5],[28,109],[13,111.5],[0,113]]),true,1.2);
  // Coronal section at the thalamus. The longitudinal fissure reaches the
  // callosal body. The main sulci have counterparts across the midline,
  // but the turns, secondary branches and depths differ on the two sides.
  const cl=[sulcus([[0,10],[-0.4,18],[0.4,26],[0,33],[-0.5,40],[0.4,50],[0,55.5]],radS([1.8,0.65,1.15,0.72,0.48]))];
  S.grooves=[];S.groovesR=[];
  function bank(s){
    const groove=(P,R=[1.4,0.5,0.32])=>{cl.push(sulcus(sgn(P,s),radS(R)));if(s>0)S.grooves.push([P,radS(R)]);else S.groovesR.push([sgn(P,s),radS(R)])};   // (kept where a case moves the pia: see swollenPia)
    // Cingulate gyrus between the cingulate and callosal sulci.
    groove([[0,55.5],[4.4,55.6],[8.2,55.75],[11.6,56.45]],[0.76,0.65,0.44]);
    groove(s>0?[[0,38],[5,39.1],[10,37.5],[15.7,40.5],[16.5,45.2],[18.4,48.2]]:
      [[0,39.4],[4,38.4],[8.1,40.7],[12.4,39.3],[15.6,35.4],[18.6,35.7]],[0.87,0.55,0.34]);
    if(s>0)groove([[0,46],[3.7,47.5],[7.6,46.1]],[0.47,0.28]);
    else groove([[8.1,40.7],[13,44.3],[14.1,49.6]],[0.61,0.31]);
    // Opercula over the insula. The fissure turns up and down along
    // the circular sulcus. A shallow groove cuts the insular convexity.
    groove([[67,73-2*s],[60,73.6-1.2*s],[52.4,76.6],[48.9,78.9],[45.8,78.9]],[1.2,0.39,0.62,1.03]);
    groove([[39.3,59.2],[44.6,62.6],[45.6,67],[45.6,72],[46.7,75.7],[45.8,78.9],[43.9,81.2],[44.6+s,85.4],[41.3,89.2]],
      [0.32,0.71,0.67,0.78,0.4]);
    groove([[46.2,77.8],[43.2,77.5],[42.25,78.6]],[0.45,0.22]);
    // Ambient cistern, medial to the hippocampus, and collateral sulcus.
    groove([[14,115],[16,109],[17.8,104.7],[19.2,102.9],[21.8,101.7]],[1.55,1.65,0.5]);
    groove([[19.2,102.9],[19.3,100.4],[20.8,98.3],[22.4,96.55]],[1,1.25,0.84]);
    groove(s>0?[[36,113],[35,109.4],[37.5,105],[38.8,101.2],[42,99.7]]:
      [[35,113],[37.1,108],[37.5,103.6],[40.1,101.7]]);
    if(s>0){
      // Convexity, from the paracentral lobule to the frontal operculum.
      groove([[6.3,11],[7.7,18],[6,22.8],[10.5,26.3],[15.3,27]]);
      groove([[19,10],[20.3,16.6],[18.4,22],[21.5,28.4],[22.2,35.9]]);
      groove([[29,10],[27,17],[29.2,23.3],[28.6,26.4]]);
      groove([[37.7,12],[38.9,18.2],[41.8,23.8],[41.3,27.5],[37.4,29.2]]);
      groove([[52.7,24],[48.4,31.6],[40.1,36.5],[35.7,41.3],[29,39.4]]);
      groove([[48.4,31.6],[49.5,34.4],[49,36.6]],[0.57,0.24]);
      groove([[60,37.5],[53,40.8],[51.3,45.8],[44,49.5],[37.5,48.4]]);
      groove([[65,53.3],[59,53.9],[55.8,58.1],[49.3,55.4]]);
      groove([[67,64.3],[60,64.5],[55.5,69.6],[52.1,70]]);
      // Superior and inferior temporal sulci, then occipitotemporal.
      groove([[68,83.5],[60,84.1],[55.4,86],[53,91.4],[46.7,94.1]]);
      groove([[66,98.3],[60,96],[57,99.5],[51.5,100.6]]);
      groove([[48.7,115],[49.9,110.4],[46.3,106.4],[46,103.6]]);
      groove([[58,114],[55.6,108.6],[55.1,106]]);
    }else{
      groove([[1,26.4],[5,27.3],[9.6,31],[13,29.4]],[0.62,0.38,0.29]);
      groove([[10,11],[10,17],[14.1,21.7],[19,21.9]]);
      groove([[23.5,10],[24.2,17.4],[28.6,23.9],[27.2,28.1],[22.1,32.6]]);
      groove([[33,12],[32.7,19.6],[37.4,23.4],[38.9,33.1],[36.2,37.1],[30.1,37.7]]);
      groove([[48,20.2],[48.8,28.1],[45,32.1]]);
      groove([[59.1,37.1],[54,38],[47,40.1],[43,46],[35.6,48.5]]);
      groove([[62.7,50.4],[55.8,50.4],[52.3,54.6],[45.4,54.1]]);
      groove([[66,62],[58.4,62.3],[54.9,67],[51.2,67.9]]);
      groove([[67,83],[61,81.9],[55.7,84.8],[51.8,91.1],[47.1,94]]);
      groove([[67,94],[61,95.6],[56,94.9],[53.2,99.8],[47.8,99.4]]);
      groove([[55,116],[55.8,109],[52.4,107.5],[50.2,107.7]]);
      groove([[44.2,115],[45.6,109.5],[43.3,107],[43.8,104]]);
    }
  }
  bank(1);bank(-1);
  // A branch of the middle cerebral artery (M2) over each insula, cut across where the lateral fissure widens in its depth.
  const mca=[1,-1].map(s=>{
    const p=[];for(let k=0;k<110;k++){const a=k/110*TAU,r=1+0.012*sin(3*a+s)+0.008*sin(5*a),x=0.84*r*cos(a),y=0.79*r*sin(a);p.push(s*45.95+0.92*x-0.39*s*y,78.72+0.12*s+0.39*s*x+0.92*y)}
    return NEW(add('Middle cerebral artery',mkShape(p,1.2,0.05,true),0.185,vessel,{art:true,w:185,intracranial:true,xs:true}))});
  S.lmC=[[stemC.sh,0],[cbSh,0],[mirS(cbSh),0],[S.callosum,0],[bodyHP,0],[mirS(bodyHP),0],[mca[0].sh,0.21],[mca[1].sh,0.21]];
  addRddDura();
  addMeningioma();
  addTscBrain();
  // Only a culling envelope. Diffuse infiltration fades out well inside it.
  NEW(add('Cerebrum',mkShape(ellP(-2,51,48,24,0),2,0.85),0,gbmMass,{path:'gbm'}));
  NEW(add('Cerebrum',EL(-48.7,44.5,2.39,2.17,0.58,0.6),0.32,melBrain,{path:'mel'}));
  const cerebral=mkShape(cerebralOutline,6,0.7),pia=foldedPia(cerebralOutline,cl);
  addCaa();addInfarcts(mca[0]);addGliomas();addPxa();
  NEW(add('Cerebrum',cerebral,0,hypoxicCerebrum,{pia,motor:true,path:'global-ischemia'}));
  NEW(add('Cerebrum',cerebral,0,adCerebrum,{pia,motor:true,path:'alzheimers',ad:true}));
  NEW(add('Cerebrum',cerebral,0,hvCerebrum,{pia,motor:true,path:'hsv'}));
  S.cortex=add('Cerebrum',cerebral,0,cerebrum,{pia,motor:true});
  cl.length=0;   // Release the individual grids captured by bank once the merged surface is built.
  // ---- ear ----
  // The section passes through the external acoustic meatus on each side. From without inwards: the auricle (a plate of elastic cartilage under thin
  // skin, and below the canal the fatty lobule); the canal, its outer part walled by cartilage and its inner part by bone; the tympanic membrane with the
  // handle of the malleus in it; the tympanic cavity with the ossicles, the stapes in the oval window; in the petrous bone the vestibule, a semicircular
  // canal, the facial nerve in its canal, and the cochlea cut along its modiolus; and the internal acoustic meatus, through which the facial and
  // vestibulocochlear nerves run to the brainstem. Behind and below, the mastoid air cells.
  const earApps=[];
  both(s=>{
    const E={s,ax:55.3,ay:143.5,bx:53.15,by:151,L:hyp(53.15-55.3,151-143.5)},app0=2+earApps.length;   // (E: the line of the tympanic membrane; appendages are numbered from 1, after the scrotum)
    earApps.push({sh:ST(sgn([[74,137],[79.5,135.5],[84,130.5],[87,124],[88,117],[86,111.5],[83,110]],s),[3.4,2.6,2.3,2.2,2.2,2.4,2.2],3,true),wall:auricleWall},   // (the hair of the auricle is vellus: hz, set below)
      {sh:ST(sgn([[72.4,154.4],[76.3,157.3],[79.2,162.8],[78.3,167]],s),[2.7,2.9,3,2.4],3,true),wall:auricleWall,lob:true});
    NEW(add('Auricle',ST(sgn([[76,137.3],[80,135],[84,130.3],[86.8,124],[87.7,117.5],[86.2,113]],s),0.5,1),0,elasticCartilage,{app:app0}));
    const oss=(n,sh,ext=0)=>NEW(add(n,sh,ext,ossicle));
    const mal=oss('Malleus',EL(s*52.6,139.7,1.15,1.45,0,1));
    mal.continuation=oss('Malleus',ST(sgn([[52.9,141],[54.9,144.3],[54.7,145.4],[53.98,148.1]],s),0.33,1));
    const inc=oss('Incus',EL(s*50.9,139.9,1,1.25,0,1));
    inc.continuation=oss('Incus',ST(sgn([[50.8,141],[50.5,142.6],[50.42,143.24],[50.34,143.46],[50.23,143.53]],s),[0.28,0.27,0.25,0.21,0.19],1));
    const st=oss('Stapes',ST(sgn([[50.03,143.55],[49.78,143.55],[49.4,143.55],[48.80,143.55]],s),[0.21,0.16,0.13,0.17],1));
    st.continuation=oss('Stapes',ST(sgn([[48.74,142.9],[48.74,144.15]],s),0.12,1),0.08);
    mal.partner=inc;mal.joint='Incudomalleolar joint';
    inc.continuation.partner=st;inc.continuation.joint='Incudostapedial joint';
    NEW(add('Tympanic membrane',ST(sgn([[55.3,143.5],[53.15,151]],s),0.3,1),0,drum,E));
    NEW(add('Facial nerve (CN VII)',EL(s*48.75,141.25,0.55,0.5,0,1),0,(x,y,px,d)=>{if(-d<0.07){gLab='Epineurium';fibro(x,y,px,0.6,412);return}
      gLab='Nerve fibres, cut across';voroB(x,y,9.5,0.8,678);oE+=0.5-0.28*aa(3.4-vF,px)*det(px,1.5,6)+0.3*aa(1.2-vF,px)*det(px,1,4);oH+=0.05}));   // (in its canal above the oval window)
    NEW(add('Lateral semicircular canal',EL(s*47.75,139.75,0.55,0.55,0,1),0,innerSpace,{s,cx:47.97,cy:139.75,rx:0.2,ry:0.17,wall:'Semicircular duct',inner:'Semicircular duct'}));
    // The vestibule holds two sacs: above, the utricle, its macula on its floor; below and medial, the saccule, its macula upright on its medial wall
    // and bound to the bone. Over the vestibule lies the ampulla of a semicircular canal, with its crista. Branches of the vestibular nerve reach the
    // three patches of sensory epithelium from the fundus of the internal meatus, in fine canals through the bone.
    const twig=(n,pts,R)=>NEW(add(n,mkShape(strokeP(sgn(pts,s),R,0.15),0.5,0.025),0,nerveTwig,{cv:mkCurve(crSpline(sgn(pts,s),false,0.15),0.4,0.04)}));
    {const g=sgn([[39.4,148.25],[40.1,147.95],[40.8,147.65],[41.3,147.45]],s);   // (the vestibular ganglion, on the nerve where it leaves the trunk)
      NEW(add('Vestibular ganglion',mkShape(strokeP(g,[0.22,0.42,0.44,0.3],0.15),0.5,0.03),0,vestGanglion,{cv:mkCurve(crSpline(g,false,0.15),0.6,0.05)}))}
    twig('Utricular nerve',[[41.1,147.55],[41.9,146.9],[42.9,145.6],[43.35,144.4],[43.65,143.78],[44.1,143.62],[44.6,143.62],[45.3,143.72]],[0.17,0.16,0.14,0.11,0.08,0.07,0.065]);
    twig('Saccular nerve',[[41.15,147.65],[42.2,147.35],[43,146.3],[43.45,145.2],[43.7,144.75]],[0.15,0.14,0.12,0.11]);
    twig('Ampullary nerve',[[43.2,144.6],[43.3,143.3],[43.6,142.3],[44.3,141.72],[45.1,141.5],[45.55,141.44]],[0.1,0.1,0.09,0.08]);
    {const A=NEW(add('Ampulla of a semicircular canal',mkShape(ellP(s*45.75,140.72,0.88,0.72,0),1,0.04),0,ampulla,{s,cx:45.75,cy:140.75,rx:0.73,ry:0.58})),a0=1.82,
        nx=-cos(a0)/A.rx,ny=-sin(a0)/A.ry,l=hyp(nx,ny);
      A.wx=A.cx+A.rx*cos(a0);A.wy=A.cy+A.ry*sin(a0);A.nx=nx/l;A.ny=ny/l;A.tx=-ny/l;A.ty=nx/l}   // (where the crista stands on its floor, and the directions up from the wall and along it)
    NEW(add('Vestibule',mkShape(crSpline(sgn([[44.7,142.05],[46.5,141.92],[47.9,142.1],[48.71,142.95],[48.71,144.15],[48.15,145.05],[46.9,145.5],[45.3,145.55],[44.15,145.2],[43.6,144.4],[43.95,143.6],[43.8,142.8]],s),true,0.2),1,0.04),0,vestibule,
      {s,sacs:[{nm:'utricle',cx:46,cy:143,rx:1.55,ry:0.7,a0:1.35,da:0.85,ct:110,R:1125},{nm:'saccule',cx:44.72,cy:144.62,rx:0.78,ry:0.74,a0:PI,da:0.95,ct:450,R:760}]}));
    NEW(add('Cochlea',EL(s*44.9,150.5,5.4,4.9,0,1),0,cochlea,{s,bx:41.8,by:149.6,ax:0.94,ay:0.342}));
    const cavSh=SP(sgn([[51.4,137.4],[53.2,138],[54.6,140.2],[55.3,143.5],[53.15,151],[52.2,153.6],[50.6,154],[49.6,152],[49.5,148.5],[49.9,145.5],[48.795,144.18],[48.795,142.87],[49.8,141.6],[49.6,139],[50.2,137.6]],s),2),
      iamSh=ST(sgn([[27.5,146.6],[33.5,147.5],[41,148.3]],s),[2.1,1.9,1.7],2,true),canalSh=ST(sgn([[76.5,146.5],[70,146.1],[64,147.2],[58.5,147.6],[54.8,147.3]],s),[3.9,3.8,3.6,3.5,3.4],2.5,true);
    NEW(add('Tympanic cavity',cavSh,0.07,tympCavity,E));
    addVestibularSchwannoma(s);
    // Begin both roots inside the brainstem. Its outline clips them at
    // the surface, leaving no free end in the subarachnoid space.
    for(const [n,r,R] of [['Vestibulocochlear nerve (CN VIII)',[[10,138.2],[13.2,139.6],[20,142.6],[27,145.6],[33,147.3],[39.2,148.5],[42.1,149.7],[44,150.4]],0.85],['Facial nerve (CN VII)',[[10,136.5],[13.4,137.9],[20,140.7],[27,143.9],[33,145.6],[40.6,146.6],[42.5,146.8]],0.5]])
      NEW(add(n,ST(sgn(r.slice(0,-1),s),R,1),0,(x,y,px,d,o)=>{gLab='Nerve fibres';if(curveAt(o.cv,x/1000,y/1000))axons(cvS*1000,cvN*1000,px);else axons(x,y,px)},{cv:mkCurve(crSpline(sgn(r,s),false,0.5),2,0.15)}));
    NEW(add('Internal acoustic meatus',iamSh,0,iam));
    for(const c of [[[74.5,141.6],[70,141.3],[66.5,142.3]],[[74.5,151.5],[70,151.1],[66.5,152]]])NEW(add('Cartilage of the acoustic meatus',ST(sgn(c,s),0.5,1),0,elasticCartilage));
    NEW(add('External acoustic meatus',canalSh,1.75,earCanal,Object.assign({open:true,any:true},E)));
    NEW(add('External acoustic meatus',ST(sgn([[75,146.5],[70,146.1],[66.2,146.8]],s),[7,6.8,6.2],1),0,(x,y,px)=>{gLab='Fibrous tissue';fibro(x,y,px,0.6,679)}));
    NEW(add('Temporal bone',SP(sgn([[24,146],[30,141],[40,137],[50,131],[58,125],[64,118],[69.5,119],[71,128],[70.5,137],[67,141.5],[66,147],[66.5,152.5],[69,156],[68,162],[63.5,166.5],[59,166],[56.5,161],[52,158.5],[46,158.5],[40,157.5],[33,154.5],[27,151.5],[22.5,149.5]],s),2),0,temporalBone,{holes:[canalSh,cavSh,iamSh]}))});
  addHistioSkull();
  add('Skull',S.cav,7.4,skullFn);
  neckNodes(false);
  carotidSheaths();
  // ---- body cavities (loose fat between organs) ----
  const cavFat=(x,y,px)=>{fatLob(x,y,px)};
  addIntercostals(ribs);
  add('Mediastinal and extrapleural fat',SP(mirrorHalf([[0,300],[46,307],[108,325],[134,362],[141.5,384],[145,430],[144,500],[142,537],[138,566],[60,551],[0,546]]),2),0,cavFat);
  // Reuse the four outlines to name the fat immediately around the kidneys and adrenals, behind the vessels and ureters.
  addEcdRind(kR,kL);
  addEcdCoat();
  const renalFat=[kR.sh,kL.sh].map(sh=>add('Perirenal fat',sh,6,cavFat,{parietal:true}));
  for(const sh of [S.adR,S.adL])add('Perirenal fat',sh,2.5,cavFat);
  // The fold carrying the gastric vessels lies between the porta,
  // abdominal oesophagus, lesser curvature and proximal duodenum.
  const lesser=NEW(add('Lesser omentum',SP([[-33,622],[8,590],[34,568],[46,580],[72,600],[75,639],[45,663],[-6,670],[-32,669]],1),0,cavFat));
  const pelvic=coronalFloor();
  const mesentery=add('Mesentery',SP(mirrorHalf([[0,545],[60,550],[137,568],[142,620],[143,690],[147,760],[151,820],[140,872],[100,902],[50,914],[0,916]]),2,true),0,cavFat);
  // A shared description locates both sides of the peritoneal space.
  // The outer surface, not the mucosa, determines the position of a slit.
  const faces=[];
  function face(o,T,m,gap){
    if(o===spl)m=scdSplenicFace(spl,m);
    o.seroAt=m;
    const sh=o.sh,b=o.ext+1;
    faces.push({sh,T,m,gap,sex:o.sex,bx:[sh.bx0-b,sh.by0-b,sh.bx1+b,sh.by1+b]})
  }
  coronalBowelSurfaces(face,mobile,duo,asc,dsc,hfl,sfl,sig,ile,apx,jej);
  coronalUpperSurfaces(face,liverO,spl,gb,stomach,duo);
  face(bladder,5.2,bladder.seroAt);
  // The fundus is free. The lateral reflections lead into the broad
  // ligaments and the lower part of the uterus lies beneath the peritoneum.
  face(uterus,14.4,(X,Y)=>sstep(830,822,Y));
  // Follow the parietal lining down the flanks. Keep the lower pelvis
  // and the posterior tissues around the kidneys outside this space.
  mesentery.pe=(X,Y)=>sstep(117,135,abs(X))*sstep(570,596,Y)*sstep(860,821,Y);
  for(const o of [lesser,pelvic,mesentery,...renalFat]){
    // The perirenal fat faces the cavity only where a free visceral
    // surface abuts it. There is no peritoneal ring around the kidney.
    const sh=o.sh,r=o.ext;
    o.fn=periF;o.tcl=periCull;o.pc={cav:sh};o.pcS=[];
    o.pcO=faces.filter(c=>c.bx[0]<sh.bx1+r&&c.bx[2]>sh.bx0-r&&c.bx[1]<sh.by1+r&&c.bx[3]>sh.by0-r)
  }
  for(const e of earApps)e.sh.hz=hairZones(e.sh,()=>1);
  S.scrot.hz=hairZones(S.scrot,()=>2);   // (scattered body hairs)
  both(s=>addArmWall(s));   // the wall of each arm where it leans (06c_elbow.js): last, so that it draws what nothing else has
  atheromaSites();
  // The largest ovarian tumor fills the space below the right kidney. The loop of bowel there has given way to it and passes out of the section. (In the male it stays.)
  const low=mobile[4][1],moved={'ov-mucinous':()=>[[low,[Object.assign({},low,{sex:1})]]]};
  return finishPlane({name:'Coronal',body:S.body,ORG,moved,wall:bodyWall,apps:[{sh:S.scrot,sex:1,wall:scrotalWall}].concat(earApps),sub:[handOutline(HND[1]),handOutline(HND[-1])]});
}

function skullFn(x,y,px,d,o){
  if(d>0.125&&d<0.39&&cranialArachnoid(x,y,px,o.sh,250-1000*d))return;
  if(d<0.25){gOrg='Meninges';csf(x,y,px);return}
  if(d<1.2){gOrg='Dura mater';gLab='Dense connective tissue';fibro(x,y,px,0.8,301);return}
  gOrg='Skull';
  if(d>7.33&&scalpZone(x/1000,y/1000)&&scalpPeri(x,y,px))return;
  bone(x,y,px,mn(d-1.2,7.4-d),1.6,0.8);
}
function finishPlane(P){
  // An organ draws as far as `ext` from its outline, and a shape knows its distance only as far as its band: beyond that, sdf() answers "band".
  // So an organ whose reach is not less than its band would claim every point further away than the band, in whichever tiles it is looked at.
  for(const o of P.ORG)if(o.ext>=o.sh.band)throw new Error(o.name+': reaches '+o.ext.toFixed(2)+' mm from its outline, but its shape measures distance only to '+o.sh.band+' mm. Give mkShape a wider band.');
  for(const o of P.ORG){const s=o.sh,e=mx(o.ext,0)+0.01;o.x0=s.bx0-e;o.y0=s.by0-e;o.x1=s.bx1+e;o.y1=s.by1+e}
  for(const a of P.apps.concat(P.more||[])){a.x0=a.sh.bx0;a.y0=a.sh.by0;a.x1=a.sh.bx1;a.y1=a.sh.by1}
  for(const o of P.ORG)if(o.mrg&&!o.mrgB&&o.mrg.every(J=>J.bx)){const B=[1e9,1e9,-1e9,-1e9];   // a tube whose shared walls are all boxed: one box round them all (um), so the rest of it does not look
    for(const J of o.mrg){B[0]=mn(B[0],J.bx[0]);B[1]=mn(B[1],J.bx[1]);B[2]=mx(B[2],J.bx[2]);B[3]=mx(B[3],J.bx[3])}
    o.mrgB=[B[0]*1000-1,B[1]*1000-1,B[2]*1000+1,B[3]*1000+1]}
  return P;
}
