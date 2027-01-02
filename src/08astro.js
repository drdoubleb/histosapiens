// ===== astrocytoma, IDH-mutant, CNS WHO grades 2 and 3 =====
// Irregular, often elongated dark nuclei without visible cytoplasm lie in a fibrillary ground. Both grades stand on one lattice: grade 3 keeps every cell of
// grade 2 and has more between them, with larger and more uneven nuclei and with mitoses. Grade 2 has wide fields of microcysts (astCyst). In one part
// of both many cells are gemistocytes (astGem), and lymphocytes cuff the small vessels there.
const ASL='Astrocytoma · ';
function astDense(x,y){
  const u=0.74*x-0.67*y,v=0.74*y+0.67*x;
  return sstep(0.22,0.80,0.56*vnoiseK(48,u/1400,v/1150,17400)+0.44*vnoiseK(49,v/410,u/360,17401)+0.28*(vnoise(u/112,v/103,17402)-0.5))
}
function astShare(x,y,dc,load){
  const d=load*(glio===3?0.40+0.50*astDense(x,y):0.13+0.29*astDense(x,y))*mix(0.58,1,sstep(2.2,3.0,dc));
  return dc<0.3?d+0.14*load*sstep(0.16,0.03,dc):d
}
// The gemistocytic part, 0 to 1
function astGem(x,y){return sstep(0.50,0.66,vnoiseK(50,(0.6*x+0.8*y)/2300,(0.6*y-0.8*x)/1900,17403)*0.8+0.2*vnoise(x/330,y/300,17404))}
// Microcysts: how many a field has, 0 to 1, the radius of one (settled at its middle, no wider than its neighbors leave it), and um inside the nearest,
// negative outside. Wide and narrow ones lie together and run into one another.
function astLoose(x,y){
  const dc=cerDepth(x/1000,y/1000,S.cortex);
  return sstep(0.47,0.72,vnoiseK(51,(0.8*x+0.6*y)/1250,(0.8*y-0.6*x)/1000,17405))*sstep(0.35,0.80,glioLoad(x,y))*(glio===3?0.45:1)*(dc<2.8?0.4:1)
}
function astWide(x,y,i,j){const a=h2(i,j,17407)/0.74;if(a>=astLoose(x,y))return 0;cnet(x,y);return mx(0,mn(mn(3+12*a*a,1.3*cellInr(i,j,33,0.88,17406)),cnD-2))}   // (and clear of the capillaries)
function astNarrow(x,y,i,j){const a=h2(i,j,17409)/0.5;return a<astLoose(x,y)?mn(1.6+2.3*a,1.2*cellInr(i,j,15.5,0.86,17408)):0}
function astCyst(x,y){
  const X=x+5.5*speck(y/19,x/19),Y=y+5.5*speck(x/19+20,y/19);
  voro2(X,Y,33,0.88,17406);
  const ax=vDx,ay=vDy,bi=wI,bj=wJ,bx=wDx,by=wDy,f=vF,g=vF2;
  if(f>16)return -99;
  const a=unitOnce(vI,vJ,17407,X-ax,Y-ay,astWide),b=g<18?unitOnce(bi,bj,17407,X-bx,Y-by,astWide):0;
  let d=sMax(a?a-f:-99,b?b-g:-99,2.5);
  voro(X,Y,15.5,0.86,17408);
  if(vF<7){const c=unitOnce(vI,vJ,17409,X-vDx,Y-vDy,astNarrow);if(c)d=sMax(d,c-vF,1.2)}
  return d
}
function astSeed(i,j,k,x,y){
  const dc=cerDepth(x/1000,y/1000,S.cortex);
  if(dc<0.027)return;
  const load=glioLoad(x,y),own=h2(i,j,17410);
  if(load<0.004||own>=astShare(x,y,dc,load))return;
  const T=gcT,z=h2(i,j,17411),q=h2(i,j,17412),w=h2(i,j,17413),high=glio===3,t=PI*h2(i,j,17414);
  let a=3.7+2.5*z+(high?0.5+0.9*z*z:0),b=mx(2.35,a*(0.50+0.30*q)),R=b,kind=0;
  // Grade 3: a few dividing cells
  if(high&&w<0.0016&&dc>0.5){kind=4;a=b=R=5.4}
  else if(w>0.3&&h2(i,j,17415)<0.72*astGem(x,y)*(dc<2.7?0.5:1)){kind=3;R=7.2+3.2*q;a=3.3+1.2*z;b=2.6+0.7*q}
  const r=kind===3?R*0.92:hyp(a,b)*0.72;
  if(!glioRoom(x,y,r+0.5,dc,glioHost(load,dc))||astCyst(x,y)>-r+(kind===3?1:0.3))return;
  cnet(x,y);if(cnD<r+(kind===3?0.8:0.5))return;
  T[k+5]=cos(t);T[k+6]=sin(t);T[k+7]=a;T[k+8]=b;T[k+9]=R;T[k+10]=1.95+0.55*w;T[k+11]=w<0.24?0.50:0.16+0.16*q;T[k+12]=kind;T[k+2]=1
}
// ----- lymphocytes round a small vessel -----
// One at a place of a fine lattice. They lie close to the wall, in the gemistocytic part, and beside the tumor cells.
function astCuff(x,y,px){
  voro(x,y,7.6,0.66,17420);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(vF>3.7+px||!cellOnce(i,j,17420,x-dx,y-dy,(X,Y)=>{
    const g=astGem(X,Y);if(g<0.3)return false;
    cnet(X,Y);const f=cnD;if(f<3.2||f>17||cnZ<0.42)return false;
    const dc=cerDepth(X/1000,Y/1000,S.cortex),load=glioLoad(X,Y);
    return h2(i,j,17421)<1.8*g*sstep(18,5,f)*sstep(0.25,0.6,vnoise(cnL/40,floor(cnZ*999),17422))&&glioRoom(X,Y,3.2,dc,glioHost(load,dc))&&astCyst(X,Y)<-3&&gcClear(X,Y,3)}))return 0;
  const r=mn(3.05,cellInr(i,j,7.6,0.66,17420)-0.1)*(0.92+0.08*h2(i,j,17423)),n=nucl(dx,dy,r,r*0.94,1,0,px,2.35,0.12);
  asM=nM;return n
}
let asM=0;
// ----- the tissue -----
function astroTissue(x,y,px,d,o){
  const dc=cerDepth(x/1000,y/1000,o),load=dc<0.018?0:glioLoad(x,y);
  if(load<0.004){cerebrumT(x,y,px,d,o);return}
  glioOpen();
  // (no normal cell stays in a microcyst)
  const cyst=px<8?astCyst(x,y):-99,few=cyst>-1?0:glioHost(load,dc),white=sstep(2.3,3.1,dc);
  const own=load*mix(0.45,1,white);
  gliOff=gliStain===1&&own>0.985;natGround(px,few);cerebrumT(x,y,px,d,o);gliOff=false;
  const left=natShare(px,few),cell=px<6?c01(mx(cxCov,wmIn)):0,D=astShare(x,y,dc,load),near=det(px,4.5,8),lab=gLab,felt=glioFelt(x,y,px);
  oE=mix(mix(0.345,0.415,white)+1.55*felt,oE,left);oH=mix(0.024,oH,left);
  if(load>0.07)gLab=cell>0.5?lab:ASL+(dc<2.75?'infiltrated cortex':load<0.5?'infiltrated white matter':'tumor');
  if(gliStain===3){gliKeep(px);gliSet=1}
  else if(gliStain===2)oMarker=load*(0.10+0.34*D)*(1+2.2*felt);
  else if(gliStain===1)oMarker=mix(px<6?oMarker:oMarker*few,glioFibers(x,y,px),own*(1-cell));
  if(near<1)astFar(x,y,px,D,load,dc,1-near);
  if(!near)return;
  const e0=oE,h0=oH,r0=oR,m0=oMarker;
  astNear(x,y,px,dc,load,cell,cyst);
  if(near<1){oE=mix(e0,oE,near);oH=mix(h0,oH,near);oR=mix(r0,oR,near);oMarker=mix(m0,oMarker,near)}
}
function astFar(x,y,px,D,load,dc,w){
  // (the share of places that hold a cell, for a share D of them taken, the area of their nuclei and what gemistocytes and microcysts leave room for: measured)
  const gem=astGem(x,y),loose=astLoose(x,y),high=glio===3,s=(0.63*D-0.24*D*D)*(high?1.23*(1-0.36*gem):1.33*(1-0.25*gem)),n=6.1e-3*s,v=det(px,16,40),cyst=v&&loose>0?astCyst(x,y):-99;
  glioFar(x,y,px,n,s,high?62-10.5*gem:47.5-6*gem,150,stainMode==='p53'?0.69:stainMode==='ki67'?(high?0.079:0.018):0,1-(high?0.22:0.33)*loose,cyst>-4-px?1-aa(cyst+4,px):1);
  gdN+=0.021*gem;   // (the lymphocytes round the vessels)
  const c=w*((cyst>-px?aa(cyst,px)*v:0)+(v<1?0.15*loose*(1-v):0));
  if(c>0){oE=mix(oE,0.045,c);oH=mix(oH,0.006,c);oMarker*=1-c}
  lightMix(oE,oH,0.64,0.05,c01(0.5*gem*(0.5*n*200+1.6*gdN)));lightMix(hepE,hepH,0.30,1.62*gdH,gdN);
  oE=mix(oE,hepE-0.012*load,w);oH=mix(oH,hepH+0.010*load,w);
  // (the bodies round the nuclei, and the plumper ones of gemistocytes, against the ground that they cover)
  if(gliStain===3)oMarker+=w*0.018*gem;
  else if(gliStain===1)oMarker+=w*gdN*(0.8*(0.52-oMarker)+0.95*gem-0.9*oMarker);
  else if(gliStain===2)oMarker+=w*gdN*(2.5*(0.55-oMarker)+0.4*gem-0.5*oMarker);
  else if(gdM)oMarker+=w*gdM
}
function astNear(x,y,px,dc,load,cell,cyst){
  const T=gcT,P=GCP[glio],I=floor(x/P),J=floor(y/P),free=1-cell;
  let hole=0;
  if(cyst>-px-1){ // the edge of a microcyst is a little denser
    hole=aa(cyst,px)*free;oE=mix(oE+0.07*line(abs(cyst+0.7),0.7,px)*free,0.040+0.02*speck(x/9,y/9),hole);oH=mix(oH,0.006,hole);oMarker*=1-hole;if(hole>0.5)gLab=ASL+'microcyst'}
  let h=0,m=0,best=-1,bm=0,bu=0,bv=0;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const q=gcCell(i,j);if(T[q+2]!==2)continue;
    const dx=x-T[q+3],dy=y-T[q+4],f=dx*dx+dy*dy;
    if(f>190)continue;
    const c=T[q+5],s=T[q+6],u=dx*c+dy*s,v=dy*c-dx*s,a=T[q+7],b=T[q+8],kind=T[q+12],z=T[q+13];
    astBody(u,v,sqrt(f),T,q,kind,px,free*(1-hole));
    let n;
    if(kind===4){
      n=mitosis(u,v,4.9,h2(i,j,17430),px,2,99);
      if(mitNear)gLab=ASL+'mitotic figure'
    }else{
      // Uneven outlines: a bend, a few blunt corners and now and then a notch
      const U=kind===3?u-0.42*T[q+9]:u,rough=glio===3?0.20:0.13,t=v+(z-0.5)*0.44*U*U/a+rough*b*sin(0.62*U+11*z);
      n=nucl(U+0.10*rough*a*v,t,a,b*(1+rough*sin(0.55*U+17*z)),1,0,px,T[q+10],T[q+11])}
    if(n>h)h=n;
    if(nM>m){m=nM;best=q;bm=nM;bu=u;bv=v}
  }
  if(m>0){oE=mix(oE,0.32,m);oH=oH*(1-m)+h;oR*=1-m;if(m>0.5&&T[best+12]!==4)gLab=ASL+(T[best+12]===3?'gemistocyte':'tumor cell')}
  if(best>=0)astMark(px,T,best,bu,bv,bm);
  cnet(x,y);
  if(cnD<px)cnDraw(px,ASL+'capillary');
  else if(astGem(x,y)>0.25){
    const n=astCuff(x,y,px),c=asM;
    if(n>0){oE=mix(oE,0.30,c);oH=oH*(1-c)+n;oMarker=mix(oMarker,gliStain===3?0.84:0,c);if(c>0.5)gLab=ASL+'lymphocyte'}}
}
// The cytoplasm of a cell, which H&E shows only as a pink wisp beside the nucleus, or the plump body of a gemistocyte.
function astBody(u,v,r,T,q,kind,px,free){
  const z=T[q+13],mark=gliStain===1||gliStain===2;
  if(kind===3){
    const R=T[q+9],th=atan2(v,u),arms=0.10*cos(3*th+5*z)+0.07*cos(5*th+9*z)+0.34*mx(0,cos(2*th+7*z)-0.72)+0.3*mx(0,cos(3*th+4*z)-0.8),
      c=aa(R*(1+arms)-r+0.3*secDetail*speck(gX/3,gY/3),px+0.2)*free;
    if(c<=0)return;
    oE=mix(oE,0.71+0.06*secDetail*speck(gX/2.7,gY/2.7)+0.07*line(abs(R*(1+arms)-r-0.6),0.6,px),c);oH=mix(oH,0.045,c);oR*=1-c;
    if(mark)oMarker=mix(oMarker,gliStain===1?0.80:0.72+0.2*z,c);else oMarker*=1-c;
    if(c>0.5)gLab=ASL+'gemistocyte';return}
  // um from the nucleus, and two or three processes that leave at its ends
  const a=T[q+7],b=T[q+8],grow=gliStain===2?1.5:0,e=hyp(u/(a+2.6+grow),v/(b+2.2+grow)),soma=sstep(1,mark?0.72:0.55,e),
    w=mark?0.9:0.55,far=12.5,out=abs(u)>0.6*a&&r<far?line(abs(v-(z-0.5)*0.7*abs(u)-0.9*sin(u/2.6+9*z)),w*(1.5-r/far),px)*sstep(far,far-4,r)*(u>0||z>0.4?1:0):0;
  if(soma<=0&&out<=0)return;
  const s=mx(0.85*soma,det(px,0.9,3.5)*out)*free;
  if(mark)oMarker=mx(oMarker,(gliStain===1?0.46+0.3*z:0.40+0.44*z)*s);
  else oE+=(0.10+0.10*z)*s
}
function astMark(px,T,k,u,v,m){
  if(!gliStain&&stainMode!=='p53'&&stainMode!=='ki67')return;
  const mit=T[k+12]===4,t=gliStain===1||gliStain>5?0:glioTint(T[k+3],T[k+4],T[k+13]);
  if(gliStain===1)oMarker*=1-0.95*m;
  else if(gliStain===2)oMarker=mix(oMarker,0.38*t,m);
  else if(gliStain>5){if(!mit)gliProbe(floor(T[k+3]*4),floor(T[k+4]*4),u,v,T[k+7],T[k+8],m,px,false)}
  else{const k=mit&&stainMode==='ki67'?0.95:t;oMarker=mix(oMarker,k,m);if(m>0)gliHide(k)}   // (ATRX is lost: t is 0)
}
