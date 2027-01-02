// ===== pilocytic astrocytoma of the cerebellum =====
// A cyst with a nodule in its wall, in the place of the hemangioblastoma, so that the two can be compared. The nodule has two parts that alternate
// (pzLoose): compact, where thin bipolar cells and their hair-like processes stream past one another with Rosenthal fibers among them, and loose,
// where cells with short processes lie in a web with microcysts and granular bodies. Tufts of proliferating vessels line the side of the cyst, and
// some vessels have thick glassy walls. Around the cyst the cerebellum is scarred by reactive astrocytes, with a few Rosenthal fibers of its own.
const PZL='Pilocytic astrocytoma · ';
function addPilocytic(cb){
  const sh=mkShape(crSpline([[-44.29,125.11],[-43.5,122.9],[-41.2,121.1],[-38.2,120.3],[-34.8,120.5],[-32.5,121.9],[-31.2,124.1],[-31,126.7],[-31.8,129.3],
    [-34,131.3],[-37.3,132],[-40.3,131.2],[-42.7,129.6],[-44.05,127.6]],true,0.36),2,0.18,false);
  NEW(add('Cerebellum',sh,1.7,pzField,{path:'pilocytic',cb,tcl:pzPrepare,box:[28.4,117.7,46.7,134.5],flow:{seed:17510,wide:470,turn:5.4},lab:PZL,
    // (what the shared parts ask of this tumor, see 08stream.js)
    edge:(x,y)=>pzEdge(x,y,pzO),tuft:(x,y)=>gbmVessels(x,y,0,true,PZ_TUFTS),clear:(x,y,r)=>pzRodGap(x,y,pzO)>r+1,
    gran:(x,y)=>0.10+0.52*pzLoose(x,y)*sstep(0.35,0.6,vnoise(x/600,y/520,17553)),glass:0.44}))
}
function pzPrepare(o){
  if(o.pia)return;
  o.nodule=mkShape(crSpline([[-45,125.3],[-44.3,123.1],[-43,121.2],[-40.7,120.5],[-38.9,121.4],[-38.3,122.6],[-37.1,123.3],[-36.8,125],[-37.9,126.2],[-38.6,127.5],[-40.4,127.6],
    [-41.6,128.2],[-43,128],[-44.6,127.5]],true,0.16),0.9,0.07,false);
  displaceFolia(o)
}
// The cells and the Rosenthal fibers, each settled once at its middle
const PZN=12,PZP=13.4,PZF=39;
let pzT=null,pzR=null,pzAge=-1,pzO=null;
function pzOpen(o){
  if(!pzT){pzT=new Float64Array(2048*PZN);pzR=new Float64Array(1024*12);
    for(const id of ['pilocytic','hemangioblastoma'])retainGeometry(id,()=>{pzT=pzR=GS_WEB.T=null;pzAge=-1;gliFree()})}
  if(pzAge!==cellAge||pzO!==o){pzAge=cellAge;pzO=o;pzT.fill(NaN);pzR.fill(NaN)}
  if(o.flow)streamOpen(o)
}
function pzEdge(x,y,o){ // um inside the nodule
  const d=sdf(o.sh,x/1000,y/1000);
  return mn(-1000*sdf(o.nodule,x/1000,y/1000)+90*(vnoise(x/270,y/250,17520)-0.5)+26*(vnoise(x/63,y/57,17521)-0.5),-1000*d)
}
// um from the surface that faces the cyst, for the vessels that line it
function pzShore(x,y,o){return -1000*sdf(o.nodule,x/1000,y/1000)+1e4*sstep(-0.25,-0.02,sdf(o.sh,x/1000,y/1000))}
function pzLoose(x,y){return sstep(0.38,0.64,0.60*vnoise((0.9*x-0.44*y)/430,(0.9*y+0.44*x)/350,17522)+0.40*vnoise(x/142,y/155,17523))}
const PZ_TUFTS={name:PZL,few:0.06,lone:0.34,stands:(x,y,tuft)=>{
  const e=pzEdge(x,y,pzO);if(e<(tuft?96:30))return false;
  const z=h2(floor(x),floor(y),17524),s=pzShore(x,y,pzO);
  return tuft?z<0.055+0.9*sstep(330,210,s)*sstep(0.30,0.52,vnoise(x/900,y/800,17525)):z<0.72}};
// ----- Rosenthal fibers -----
// Bright, glassy rods with uneven, tapering outlines that lie along the processes. i, j, middle, direction, half length, half width, bend, number, density.
function pzRod(i,j,o){
  const k=((i&63)+64*(j&15))*12,T=pzR;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17540),x=(i+0.5+((h&65535)/65536-0.5)*0.9)*PZF,y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*PZF,z=h2(i,j,17541),e=pzEdge(x,y,o),d=sdf(o.sh,x/1000,y/1000),
    rim=e<0&&d>=-0.004?0.26*sstep(0.30,0.03,d)*(d>0.03?1:0):0,many=sstep(0.30,0.62,vnoise(x/380,y/330,17542)),p=e>0?(0.07+0.74*many)*(1-0.95*pzLoose(x,y)):rim;
  T[k]=i;T[k+1]=j;T[k+2]=x;T[k+3]=y;T[k+6]=0;
  if(z>=p||e>0&&!o.flow)return k;   // (round a hemangioblastoma they lie in the scar only)
  const a=(e>0?streamWay(x,y):atan2(pzGrad(o,x,y,0),pzGrad(o,x,y,1)))+0.34*(h2(i,j,17543)-0.5),c=cos(a),s=sin(a),q=h2(i,j,17544),L=7+25*q*q+5*h2(j,i,17544),W=1.3+3.1*h2(i,j,17545)**1.5;
  // It lies whole in the tissue and clear of the vessels.
  for(const t of [-1,-0.5,0,0.5,1]){
    const X=x+t*L*c,Y=y+t*L*s;
    if(e>0?pzEdge(X,Y,o)<W+4||gbmVessels(X,Y,0,true,PZ_TUFTS)<W+3||glassVessel(X,Y)<W+3:sdf(o.sh,X/1000,Y/1000)<0.008)return k}
  T[k+4]=c;T[k+5]=s;T[k+7]=W;T[k+8]=(h2(i,j,17546)-0.5)*0.16/L;T[k+9]=h2(i,j,17547);T[k+6]=L;return k
}
function pzGrad(o,x,y,k){const e=0.05,X=x/1000,Y=y/1000;return k?-(sdf(o.sh,X,Y+e)-sdf(o.sh,X,Y-e)):sdf(o.sh,X+e,Y)-sdf(o.sh,X-e,Y)}   // (the way along the wall of the cyst)
let pzRc=0,pzRe=0;   // the share of the pixel that a rod covers, and how far inside it the point lies
function pzRods(x,y,px,o){
  const I=floor(x/PZF),J=floor(y/PZF),T=pzR;let d=-99,w=1;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const k=pzRod(I+a,J+b,o),L=T[k+6];
    if(!L)continue;
    const dx=x-T[k+2],dy=y-T[k+3],u=dx*T[k+4]+dy*T[k+5];
    if(abs(u)>=L)continue;
    const t=u/L,v=dy*T[k+4]-dx*T[k+5]-T[k+8]*u*u-1.5*sin(u/6.5+9*T[k+9]),e=T[k+7]*(1-t*t*t*t)*(0.62+0.76*vnoise(u/7.5+40*T[k+9],k,17548))-abs(v);
    if(e>d){d=e;w=T[k+7]}}
  pzRe=d/w;return pzRc=aa(d,px)
}
// um outside the nearest rod, seen from the middle of a cell
function pzRodGap(x,y,o){pzRods(x,y,0.5,o);return pzRc>0?-1:pzNear(x,y,o)}
function pzNear(x,y,o){
  const I=floor(x/PZF),J=floor(y/PZF),T=pzR;let d=99;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const k=pzRod(I+a,J+b,o),L=T[k+6];if(!L)continue;
    const dx=x-T[k+2],dy=y-T[k+3],u=dx*T[k+4]+dy*T[k+5],q=abs(u)>L?abs(u)-L:0;
    d=mn(d,hyp(q,mx(0,abs(dy*T[k+4]-dx*T[k+5]-T[k+8]*u*u)-T[k+7]-1.5)))}
  return d
}
// ----- microcysts of the loose part -----
function pzWide(x,y,i,j){const a=h2(i,j,17561);return a<0.66*pzLoose(x,y)&&pzEdge(x,y,pzO)>24&&gbmVessels(x,y,0,true,PZ_TUFTS)>10?mn(5+19*a*1.5,1.3*cellInr(i,j,46,0.86,17560)):0}
function pzCyst(x,y){
  const X=x+7*speck(y/24,x/24),Y=y+7*speck(x/24+20,y/24);
  voro2(X,Y,46,0.86,17560);
  const ax=vDx,ay=vDy,bi=wI,bj=wJ,bx=wDx,by=wDy,f=vF,g=vF2;
  if(f>29)return -99;
  const a=unitOnce(vI,vJ,17561,X-ax,Y-ay,pzWide),b=g<31?unitOnce(bi,bj,17561,X-bx,Y-by,pzWide):0;
  return sMax(a?a-f:-99,b?b-g:-99,4)
}
// ----- cells -----
// i, j, state, middle, direction, half axes, kind (0 bipolar, 1 round, 2 with a ring of nuclei), two numbers, paleness
function pzRaw(i,j,o){
  const k=((i&127)+128*(j&15))*PZN,T=pzT;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17570),x=(i+0.5+((h&65535)/65536-0.5)*0.86)*PZP,y=(j+0.5+((h>>>16)/65536-0.5)*0.86)*PZP,z=h2(i,j,17571),q=h2(i,j,17572),own=h2(i,j,17573);
  T[k]=i;T[k+1]=j;T[k+2]=0;T[k+3]=x;T[k+4]=y;
  const e=pzEdge(x,y,o);
  if(e<5)return k;
  const loose=pzLoose(x,y);
  if(own>=mix(0.50,0.40,loose)*(0.55+0.9*vnoise(x/230,y/210,17574)))return k;
  const round=h2(i,j,17575)<0.10+0.62*loose,many=h2(i,j,17576)<0.006,odd=z>0.975,a=many?11:round?3.35+0.75*z:(4.5+2.3*z)*(odd?1.35:1),b=many?9.5:round?a*(0.84+0.14*q):(2.25+0.8*q)*(odd?1.45:1),
    t=many||round?PI*q:streamWay(x,y)+0.5*(q-0.5),r=many?11:mn(a,b+1);
  if(e<r+3||pzCyst(x,y)>-r*0.9||pzRodGap(x,y,o)<b+0.5||granIn(x,y)>-r-1||gbmVessels(x,y,0,true,PZ_TUFTS)<r+1.5||glassVessel(x,y)<r+1.5)return k;
  T[k+5]=cos(t);T[k+6]=sin(t);T[k+7]=a;T[k+8]=b;T[k+9]=many?2:round?1:0;T[k+10]=z;T[k+11]=q;T[k+2]=1;return k
}
function pzCell(i,j,o){
  const k=pzRaw(i,j,o),T=pzT;
  if(T[k+2]!==1)return k;
  const rank=h2(i,j,17573)-(T[k+9]===2?1:0),n=T[k+9]===2?2:1;let ok=2;
  for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++){
    if(!a&&!b)continue;
    if(abs(a)>n||abs(b)>n){if(h2(i+a,j+b,17576)>=0.006)continue}   // (only the large cells reach so far)
    const q=pzRaw(i+a,j+b,o);if(!T[q+2]||h2(i+a,j+b,17573)-(T[q+9]===2?1:0)>rank)continue;
    const dx=T[q+3]-T[k+3],dy=T[q+4]-T[k+4],l=hyp(dx,dy)||1,c=(dx*T[k+5]+dy*T[k+6])/l,s=(dx*T[q+5]+dy*T[q+6])/l;
    if(l<hyp(T[k+7]*c,T[k+8]*sqrt(mx(0,1-c*c)))+hyp(T[q+7]*s,T[q+8]*sqrt(mx(0,1-s*s)))+0.8)ok=-1}
  T[k+2]=ok;return k
}
// ----- drawing -----
const GS_WEB=gliFine(11,18,0.5,17584);
function pzField(x,y,px,d,o){
  if(d>0.34){cerebellum(x,y,px,-1,o);return}
  pzOpen(o);
  if(d>=0){pzRim(x,y,px,d,o);return}
  const e=pzEdge(x,y,o);
  if(e<=0){gLab=PZL+'cyst';oE=0.075+0.02*vnoise(x/835,y/1063,17580)+0.012*(px<4?speck(x/5,y/5):0);oH=0.006;return}
  pzTissue(x,y,px,e,o,d)
}
// um along the wall of a cyst here, for the fibers of the scar
function cystAlong(x,y){return 6400*atan2(y-126000,x+37600)}
// The felt of the scar at d mm outside the cavity: its eosin, and in pzG what GFAP shows of it
let pzG=0;
function pzFelt(x,y,px,d){
  const f=det(px,1.1,6),b=d*1000+7*speck(x/77,y/77)+3*speck(x/23,y/23),t=speck(b/1.5,cystAlong(x,y)/21);
  pzG=0.50+0.34*f*t;return 0.50+0.17*f*t+0.06*f*speck(x/2.4,y/2.4)
}
// The wall of the cyst away from the nodule: compressed white matter and a felt of reactive astrocytes, thickest along the cavity, without an epithelium.
function pzRim(x,y,px,d,o){
  const left0=sstep(0.02,0.16,d);
  natGround(px,left0);whiteM(x,y,px);
  const left=natShare(px,left0),q=sstep(0.34,0.03,d),E=pzFelt(x,y,px,d);
  oE=mix(mix(oE,E,0.55*q),oE,left);oE=mix(oE,E,q*(1-left));oH=mix(0.030,oH,left);
  if(gliStain===1)oMarker=mx(oMarker*left,q*pzG);
  if(q>0.23)gLab=PZL+'reactive gliosis';
  const w=det(px,1.4,7);
  if(w){
    voro(x,y,18,0.82,17581);
    const i=vI,j=vJ,dx=vDx,dy=vDy;
    if(vF<4.6+px&&cellOnce(i,j,17581,x-dx,y-dy,(X,Y)=>{const g=sdf(o.sh,X/1000,Y/1000);return g>0.006&&h2(i,j,17582)<0.80*sstep(0.34,0.03,g)&&pzNear(X,Y,o)>3.2})){
      const a=h2(i,j,17583),t=atan2(pzGrad(o,x-dx,y-dy,0),pzGrad(o,x-dx,y-dy,1))+1.1*(a-0.5),n=nucl(dx,dy,3.5+0.9*a,2.7+0.5*h2(j,i,17583),cos(t),sin(t),px,1.75,0.55),m=nM*w;
      if(m>0){oH=oH*(1-m)+n*w;oE=mix(oE,0.33,m);oMarker*=1-m;if(m>0.5)gLab=PZL+'reactive astrocyte'}}
  }else oH+=0.055*q;
  pzRodsDraw(x,y,px,o)
}
// name: what the tumor is called
function pzRodsDraw(x,y,px,o,name=PZL){
  if(px>=14){if(o.flow&&pzEdge(x,y,o)>0){const c=0.11*(1-pzLoose(x,y))*sstep(0.30,0.62,vnoise(x/380,y/330,17542));oE=mix(oE,1.0,c);oMarker*=1-0.6*c}return}
  const c=pzRods(x,y,px,o);
  if(c<=0)return;
  // glassy, a little darker along the edge
  oE=mix(oE,1.14+0.10*sstep(0.35,0,pzRe)+0.05*secDetail*speck(x/3,y/3),c);oH=mix(oH,0.055,c);
  if(gliStain===1)oMarker=mix(oMarker,0.92*sstep(0.55,0.05,pzRe)+0.07,c);else oMarker*=1-c;
  if(c>0.5)gLab=name+'Rosenthal fiber'
}
function pzTissue(x,y,px,e,o,d){
  const loose=pzLoose(x,y),near=det(px,4.5,8),h=px<24?glassVessel(x,y):1e3;
  if(px<24&&gbmVessels(x,y,px,false,PZ_TUFTS)<0)return;
  // the ground: streaming hairs in the compact part, a web in the loose one
  let E=mix(0.545,0.265,loose),H=mix(0.032,0.058,loose),hair=0.5;
  const f=det(px,1.3,6),web=loose>0&&f?gliStrands(x,y,px,GS_WEB):0;
  if(f){
    streamAt(x,y);hair=0.62*streamHair(1.5,52)+0.38*streamHair(4.2,110);
    E+=f*(0.62*(hair-0.5)*(1-0.75*loose)+loose*(0.46*(web-0.16)+0.05*speck(x/3.3,y/3.3)))}
  gLab=PZL+(loose>0.5?'loose, microcystic tissue':'compact, piloid tissue');
  const pit=loose>0.02&&px<40?pzCyst(x,y):-99;
  if(gliStain===1)oMarker=mix(0.52,0.20,loose)+f*(0.75*(hair-0.5)*(1-loose)+0.6*loose*(web-0.16));
  // Where the nodule rises from the wall, its ground passes into that of the scar.
  const base=d>-0.05?sstep(-0.036,-0.002,d+0.009*speck(x/12,y/12)+0.004*speck(x/4.4,y/4.4)):0;
  if(base>0){E=mix(E,pzFelt(x,y,px,d),base);H=mix(H,0.03,base);if(gliStain===1)oMarker=mix(oMarker,pzG,base)}
  if(near<1){ // dots, then their mean
    const s=mix(0.50,0.40,loose)*(0.55+0.9*vnoise(x/230,y/210,17574))*0.62,w=det(px,16,28),I=floor(x/PZP),J=floor(y/PZP);let n=s/PZP/PZP*40;
    if(w){let c=0;for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){if(h2(i,j,17573)>=s)continue;const k=hi(i,j,17570);c+=discShare(hyp(x-(i+0.5+((k&65535)/65536-0.5)*0.86)*PZP,y-(j+0.5+((k>>>16)/65536-0.5)*0.86)*PZP),3.55,px)}n=mix(n,mn(0.94,c),w)}
    lightMix(E,H,0.36,1.22,n);E=mix(E,hepE,1-near);H=mix(H,hepH,1-near);if(stainMode==='ki67')oMarker+=(1-near)*n*0.017}
  oE+=E;oH+=H;
  if(pit>-px){const c=aa(pit,px);oE=mix(oE,0.055+0.02*speck(x/9,y/9),c);oH=mix(oH,0.030,c);oMarker*=1-c;if(c>0.5)gLab=PZL+'microcyst'}
  else if(px>=40&&loose>0){const c=0.13*loose;oE=mix(oE,0.055,c);oMarker*=1-c}
  pzRodsDraw(x,y,px,o);
  if(near)pzCells(x,y,px,o,near);
  granDraw(x,y,px);
  if(h<px)glassDraw(px,h)
}
function pzCells(x,y,px,o,near){
  const T=pzT,I=floor(x/PZP),J=floor(y/PZP);let h=0,m=0,best=-1,bu=0,bv=0;
  const ray=det(px,0.9,3.4);
  for(let j=J-2;j<=J+2;j++)for(let i=I-2;i<=I+2;i++){
    const far=i<I-1||i>I+1||j<J-1||j>J+1;
    if(far&&px>2)continue;
    const k=pzCell(i,j,o);
    if(T[k+2]!==2||far&&T[k+9]!==2&&!ray)continue;
    const dx=x-T[k+3],dy=y-T[k+4],u=dx*T[k+5]+dy*T[k+6],v=dy*T[k+5]-dx*T[k+6],a=T[k+7],b=T[k+8],kind=T[k+9],z=T[k+10],q=T[k+11];
    if(kind===2){ // a flat cell with its nuclei in a ring, like pennies on a plate
      const r=hyp(u/a,v/b);
      if(r<1+px/b){
        const c=aa((1-r)*b,px)*near;oE=mix(oE,0.56,c);oH=mix(oH,0.05,c);if(c>0.5)gLab=PZL+'multinucleated cell';
        for(let p=q>0.5?1:0;p<6;p++){
          const t=(p+0.3*(h2(6*i+p,j,17587)-0.5))*TAU/6,X=cos(t),Y=sin(t),n=nucl(u-0.66*a*X,v-0.66*b*Y,2.45,2.8,X,Y,px,1.9,0.25);
          if(n>h){h=n;m=nM;best=k}}}
      continue}
    const r=abs(u)>a?hyp(abs(u)-a,v):abs(v);
    if(ray&&kind===0&&abs(u)<a+26){ // the hair-like processes, which leave the two ends
      const t=(abs(u)-a*0.6)/(a*0.4+26);
      if(t>0){const c=near*ray*line(abs(v-0.9*sin(u/8+7*z)*t*2),0.85*(1-0.6*t),px)*(1-t);oE+=0.22*c;if(gliStain===1)oMarker=mx(oMarker,0.9*c)}
    }else if(ray&&kind===1&&r<11){const t=atan2(v,u)*(4+(k%3))/TAU+q,c=near*ray*line(abs(sin((t-floor(t)-0.5)*TAU/5)*hyp(u,v)),0.6,px)*sstep(13,6,hyp(u,v));oE+=0.20*c;if(gliStain===1)oMarker=mx(oMarker,0.75*c)}
    if(abs(u)>a+px||abs(v)>b+2+px)continue;
    const w=v+(z-0.5)*0.07*u*u,n=nucl(u,w,a,b*(1+0.10*sin(0.6*u+9*q)),1,0,px,(z>0.975?2.5:1.45+0.35*q)*(0.88+0.12*det(px,0.45,1.5)),z>0.975?0.1:kind?0.58:0.50);
    if(n>h){h=n;m=nM;best=k;bu=u;bv=v}
  }
  if(m<=0)return;
  m*=near;oE=mix(oE,0.33,m);oH=oH*(1-m)+h*near;
  oMarker=stainMode==='ki67'?mix(oMarker,h2(floor(T[best+3]*4),floor(T[best+4]*4),17588)<0.018?0.7+0.28*T[best+11]:0,m):oMarker*(1-0.95*m);
  if(m>0.5)gLab=PZL+(T[best+9]===2?'multinucleated cell':T[best+9]===1?'round tumor cell':'piloid tumor cell')
}
