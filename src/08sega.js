// ===== subependymal giant cell astrocytoma =====
// A tumor of tuberous sclerosis that grows from the wall of the left lateral ventricle near the foramen of Monro. It fills the ventricle and widens it: the
// callosum above is raised, the septum bends to the other side and the thalamus gives way a little. Large glassy cells with round, often nucleolated
// nuclei lie in groups among bundles of spindle cells. Cells keep a fibrillary zone free round the vessels, and calcium lies in clumps.
const SEL='Subependymal giant cell astrocytoma · ';
let sjO=null,sjT=null,sjB=null,sjAge=-1;
function addSega(){
  sjO=NEW(add('Lateral ventricle',mkShape([-9.5,31,25.5,31,25.5,80,-9.5,80],1,0.8),0,segaField,{path:'sega',tcl:segaPrepare,flow:{seed:17710,wide:330,turn:6.4},lab:SEL,glass:0.5,
    edge:segaEdge,tuft:(x,y)=>gbmVessels(x,y,0,true,SE_CAPS),clear:(x,y,r)=>true,gran:(x,y)=>0}))
}
const SE_CAPS={name:SEL,few:0.35,lone:2,stands:(x,y)=>segaEdge(x,y)>40};
// The roof and the floor of the normal ventricle, mm, every tenth of a millimeter from its medial end
function segaPrepare(o){
  if(o.roof)return;
  retainFields(o,'back','roof','floor');
  const v=plane().ORG.find(q=>q.name==='Lateral ventricle'&&!q.path&&!q.lum&&q.sh.bx1>5),r=[],f=[];
  for(let i=0;i<=260;i++){
    const X=-1+0.1*i;let a=0,b=0;
    for(let Y=59.5;Y<68;Y+=0.04)if(sdf(v.sh,X,Y)<0){if(!a)a=Y;b=Y}
    r.push(a);f.push(b)}
  // Beyond its two ends the two lines meet.
  let first=r.findIndex(a=>a),last=r.length-1;while(!r[last])last--;
  for(let i=0;i<r.length;i++){if(i<first){r[i]=r[first];f[i]=f[first]}else if(i>last)r[i]=f[i]=(r[last]+f[last])/2;else if(!r[i]){r[i]=r[i-1];f[i]=f[i-1]}}
  o.roof=new Float32Array(r);o.floor=new Float32Array(f)
}
function segaLine(L,X){const t=mx(0,mn(259.999,(X+1)*10)),i=floor(t);return L[i]+(L[i+1]-L[i])*(t-i)}
const sjBump=t=>abs(t)>=1?0:cos(t*PI/2)**2;
// How far the roof has moved up, the floor down and the septum aside, mm
function segaUp(X){return 6.1*sjBump((X-9)/(X<9?12.5:10.6))}
function segaDown(X){return 1.7*sjBump((X-9)/11)}
function segaAside(Y){return 2.3*sjBump((Y-61.6)/7.4)}
// Where a point of the section lay before the tumor grew. sjX, sjY: that place, sjV: 1 within the widened ventricle, sjR and sjF: mm from its roof and floor.
let sjX=0,sjY=0,sjV=0,sjR=0,sjF=0;
function segaFrom(X,Y){
  const o=sjO,a=segaAside(Y);
  // (the septum and what lies beside it)
  let x=X;if(a>0){const w=sstep(4,-a,X)*sstep(-9,-a,X);x=X+a*w}
  const r0=segaLine(o.roof,x),f0=segaLine(o.floor,x),r=r0-segaUp(X),f=f0+segaDown(X);
  sjX=x;sjV=0;sjR=Y-r;sjF=f-Y;
  if(Y<r){const d=r-Y;sjY=r0-d-segaUp(X)*sstep(0,21,d)}
  else if(Y>f){const d=Y-f;sjY=f0+d+segaDown(X)*sstep(0,12,d)}
  else if(X>18.2)sjY=(r0+f0)/2;   // (beyond the lateral angle)
  else{
    sjV=1;
    // The septum is stretched between roof and floor. The plexus keeps to the floor.
    sjY=abs(x)<1.3?r0+(Y-r)*(f0-r0)/mx(0.1,f-r):Y-segaDown(X)}
}
// um inside the tumor, negative outside. Above and on the medial side a cleft of fluid is left. To the side it grows out of the wall.
function segaEdge(x,y){
  const X=x/1000,Y=y/1000;segaFrom(X,Y);
  const e=6900*(1-hyp((X-10.9)/8.9,(Y-61.1)/6.4))+1250*(vnoise(x/2500,y/2200,17700)-0.5)+300*(vnoise(x/640,y/560,17701)-0.5)+40*(vnoise(x/120,y/110,17702)-0.5),
    gap=0.42+0.9*sstep(7.5,2.5,X)-0.9*sstep(11.5,15,X),low=sstep(13.4,11.2,X);
  // (fluid and the plexus on the floor, medial to the base)
  return sMin(sMin(e,1000*(sjR-gap),900),1000*(sjF-mix(-0.75,0.5,low))-(X<9.6?1000*sstep(9.6,7.2,X)*1.5:0),700)
}
function segaField(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  if(X<-9||X>21.6&&Y>30||Y<33||Y>79.5)return false;
  const e=segaEdge(x,y),u=sjX,v=sjY,hollow=sjV,rf=sjR,fl=sjF;
  if(e>0){gOrg='Lateral ventricle';segaOpen();segaTissue(x,y,px,e,hollow?mn(rf,fl):-1);return}
  if(hollow&&abs(u)>=1.3&&v<segaLine(o.roof,u)+0.16){gOrg='Lateral ventricle';gLab='Lateral ventricle';return}
  if(e<-380&&abs(u-X)<1e-4&&abs(v-Y)<1e-4)return false;   // (nothing has moved here)
  dhBehind(1000*u,1000*v,px,o);
  // Against the base of the tumor the wall is scarred.
  const q=e>-380&&!hollow?sstep(-380,-20,e):0;
  if(q>0&&!/Ependyma|entricle/.test(gLab)){
    const f=det(px,1.1,6),b=e+7*speck(x/77,y/77)+3*speck(x/23,y/23),E=0.47+0.15*f*speck(b/1.6,(x+y)/24),c=q*(1-0.8*c01(cxCov));
    oE=mix(oE,E,0.7*c);oH+=0.02*c;if(gliStain===1)oMarker=mx(oMarker,c*(0.45+0.3*f*speck(b/1.6,(x+y)/24)));if(c>0.5)gLab=SEL+'reactive gliosis'}
}
// ----- cells -----
const SEP=27,SEQ=14.6;
function segaOpen(){
  if(!sjT){sjT=new Float64Array(2048*12);sjB=new Float64Array(1024*9);retainGeometry('sega',()=>{sjT=sjB=null;sjAge=-1;gliFree()})}
  if(sjAge!==cellAge){sjAge=cellAge;sjT.fill(NaN);sjB.fill(NaN)}
  streamOpen(sjO)
}
function segaNest(x,y){return sstep(0.34,0.60,0.60*vnoise((0.8*x-0.6*y)/360,(0.8*y+0.6*x)/290,17720)+0.40*vnoise(x/118,y/131,17721))}   // groups of large cells
function segaCa(x,y){ // above 0 in a clump of calcium
  const z=sstep(0.50,0.74,vnoise((0.6*x+0.8*y)/1500,(0.6*y-0.8*x)/1300,17722));
  return z<=0?-9:0.52*vnoise(x/88,y/76,17723)+0.30*vnoise(x/27,y/24,17724)+0.14*vnoise(x/8,y/7,17725)-0.96+0.34*z
}
// A large cell fills its place of the lattice, with rounded corners. i, j, kind (0 none, 1 glassy, 2 like a ganglion cell), middle of the nucleus, its
// half axes, a number and the middle of the cell.
function segaBig(i,j){
  const k=((i&127)+128*(j&7))*9,T=sjB;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17730),x=(i+0.5+((h&65535)/65536-0.5)*0.78)*SEP,y=(j+0.5+((h>>>16)/65536-0.5)*0.78)*SEP,z=h2(i,j,17731),q=h2(i,j,17732);
  T[k]=i;T[k+1]=j;T[k+2]=0;T[k+7]=x;T[k+8]=y;
  const r=cellInr(i,j,SEP,0.78,17730);
  if(z>=0.10+0.80*segaNest(x,y)||r<6.8||segaEdge(x,y)<r+13||segaCa(x,y)>-0.05||glassVessel(x,y)<r+13||gbmVessels(x,y,0,true,SE_CAPS)<r+5)return k;
  const g=q>0.80&&r>9,a=TAU*h2(j,i,17732),l=(r-5.2)*(0.25+0.6*z),n=mn(r-1.6,g?5.4+1.6*q:3.9+1.9*h2(j,i,17731));
  T[k+2]=g?2:1;T[k+3]=x+l*cos(a);T[k+4]=y+l*sin(a);T[k+5]=n;T[k+6]=n*(0.78+0.18*q);return k
}
let sbD=0,sbK=-1;
function segaBigAt(x,y){ // um inside the large cell at a point, negative outside it or where there is none
  const X=x+2.2*speck(y/13,x/13),Y=y+2.2*speck(x/13+20,y/13);
  voroB(X,Y,SEP,0.78,17730,3.4);const d=vBS;
  sbK=segaBig(vI,vJ);return sbD=sjB[sbK+2]?d-0.9:-99
}
function segaRaw(i,j){ // spindle cells: i, j, state, middle, direction, half axes, stain, paleness
  const k=((i&127)+128*(j&15))*12,T=sjT;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17740),x=(i+0.5+((h&65535)/65536-0.5)*0.84)*SEQ,y=(j+0.5+((h>>>16)/65536-0.5)*0.84)*SEQ,z=h2(i,j,17741),q=h2(i,j,17742);
  T[k]=i;T[k+1]=j;T[k+2]=0;T[k+3]=x;T[k+4]=y;
  if(h2(i,j,17743)>=0.66)return k;
  const a=4.1+3.1*z,b=2.1+1.0*q,t=streamWay(x,y)+0.6*(h2(j,i,17741)-0.5),c=cos(t),s=sin(t);
  if(segaEdge(x,y)<b+16||segaCa(x,y)>-0.04||glassVessel(x,y)<b+7||gbmVessels(x,y,0,true,SE_CAPS)<b+1.5)return k;
  for(const e of [-0.8,0,0.8])if(segaBigAt(x+e*a*c,y+e*a*s)>-b-0.2)return k;
  T[k+5]=c;T[k+6]=s;T[k+7]=a;T[k+8]=b;T[k+9]=1.5+0.6*q;T[k+10]=0.3+0.4*z;T[k+2]=1;return k
}
function segaCell(i,j){
  const k=segaRaw(i,j),T=sjT;
  if(T[k+2]!==1)return k;
  const rank=h2(i,j,17743);let ok=2;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    if(!a&&!b||h2(i+a,j+b,17743)>rank)continue;
    const q=segaRaw(i+a,j+b);if(!T[q+2])continue;
    const dx=T[q+3]-T[k+3],dy=T[q+4]-T[k+4],l=hyp(dx,dy)||1,c=(dx*T[k+5]+dy*T[k+6])/l,s=(dx*T[q+5]+dy*T[q+6])/l;
    if(l<hyp(T[k+7]*c,T[k+8]*sqrt(mx(0,1-c*c)))+hyp(T[q+7]*s,T[q+8]*sqrt(mx(0,1-s*s)))+0.7)ok=-1}
  T[k+2]=ok;return k
}
// ----- the tissue -----
// free: mm from the fluid, negative in the wall. The ependyma goes on over the free surface.
function segaTissue(x,y,px,e,free){
  const nest=segaNest(x,y),near=det(px,5,9),glass=px<24?glassVessel(x,y):1e3;
  if(free>=0&&e<12&&sjHollow(x,y)){ependyma(px,e,6800*atan2(y-61100,x-10100));gLab=SEL+'ependyma';return}
  if(px<20&&gbmVessels(x,y,px,false,SE_CAPS)<0)return;
  // the fibrillary ground with its bundles
  const f=det(px,1.2,5.5);let E=0.47,H=0.045,hair=0.5;
  if(f){streamAt(x,y);hair=0.55*streamHair(1.7,40)+0.45*streamHair(4.8,80);E+=f*(0.56*(hair-0.5)+0.06*speck(x/2.4,y/2.4));
    if(glass<24)E+=f*0.20*sstep(24,4,glass)*(vnoise(7*gzT*(1+gzR/9),glass/30,17745)-0.5)*2}
  gLab=SEL+'spindle cells and fibers';
  oE+=E;oH+=H;
  if(gliStain===1)oMarker=0.44+f*0.85*(hair-0.5);
  const ca=segaCa(x,y);
  if(near<1)segaFar(x,y,px,nest,1-near);
  if(near){
    const d=segaBigAt(x,y),K=sbK;
    if(d>-px)segaGiant(x,y,px,d,K,near);
    if(d<1.5)segaSpindles(x,y,px,near)
  }
  if(ca>-0.06){
    const c=aa(ca*70,px),g=det(px,0.6,3.8)*speck(x/1.5,y/1.5);oE=mix(oE,0.28+0.12*g,c);oH=mix(oH,1.15+2.4*mx(0,ca)+0.45*g,c);oMarker*=1-c;if(c>0.5)gLab=SEL+'calcification'}
  if(glass<px)glassDraw(px,glass)
}
function sjHollow(x,y){segaFrom(x/1000,y/1000);return sjV===1}
function segaFar(x,y,px,nest,w){
  const big=(0.10+0.80*nest)*0.62,d=det(px,16,28);let n=0.088*(1-big);
  if(d){let c=0;const I=floor(x/SEQ),J=floor(y/SEQ);for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){if(h2(i,j,17743)>=0.50)continue;const k=hi(i,j,17740);c+=discShare(hyp(x-(i+0.5+((k&65535)/65536-0.5)*0.84)*SEQ,y-(j+0.5+((k>>>16)/65536-0.5)*0.84)*SEQ),3.9,px)}n=mix(n,mn(0.8,c*(1-big)),d)}
  const at=px<22,b=at?mix(big,aa(segaBigAt(x,y),px),det(px,12,22)):big,t=n+0.125*b;
  lightMix(oE,oH,0.72,0.05,b);lightMix(hepE,hepH,0.36,stainMode==='ttf1'?0.62:1.18,t);
  oE=mix(oE,hepE,w);oH=mix(oH,hepH,w);
  if(stainMode==='ttf1')oMarker+=w*0.60*t;else if(stainMode==='ki67')oMarker+=w*0.018*t;else if(gliStain===1)oMarker=mix(oMarker,at&&b>0.02?mix(0.31,segaTint(sjB[sbK],sjB[sbK+1]),det(px,12,22)):0.31,w*b)*(1-0.9*w*t)
}
function segaMark(i,j,z,m,c){ // m: how far the point lies in the nucleus
  if(stainMode==='ttf1'){const t=h2(i,j,17750)<0.84?0.48+0.44*z:0.05;oMarker=mix(oMarker,t,m*c);if(m>0)gliHide(t)}
  else if(stainMode==='ki67')oMarker=mix(oMarker,h2(i,j,17751)<0.02?0.8:0,m*c);
  else if(gliStain===1)oMarker*=1-0.95*m*c
}
const segaTint=(i,j)=>h2(i,j,17754)<0.55?0.30+0.45*h2(i,j,17752):0.07;   // GFAP in a large cell
function segaGiant(x,y,px,d,k,near){
  const T=sjB,c=aa(d,px)*near,kind=T[k+2],q=h2(T[k],T[k+1],17752),fine=det(px,0.9,4),dx=x-T[k+3],dy=y-T[k+4],t=PI*q,r=T[k+5],
    n=nucl(dx*cos(t)+dy*sin(t),dy*cos(t)-dx*sin(t),r,T[k+6],1,0,px,1.35+0.35*q,kind===2?0.86:0.70),m=nM;
  let E=0.69+0.10*q+0.05*fine*speck(x/3,y/3)+0.20*fine*line(mx(0,d),0.5,px),H=0.03+0.03*q;
  if(kind===2)H+=0.16+0.14*fine*mx(0,speck(x/2.1,y/2.1));   // (some Nissl substance)
  let h=n;
  if(m>0&&fine){const a=TAU*h2(T[k],T[k+1],17753),l=0.3*r,o=aa((kind===2?0.27:0.19)*r-hyp(dx-l*cos(a),dy-l*sin(a)),px)*fine;h=mx(h,2.1*o)}
  oE=mix(oE,mix(E,0.33,m),c);oH=mix(oH,mix(H,0,m)+h,c);oR*=1-c;
  if(gliStain===1)oMarker=mix(oMarker,segaTint(T[k],T[k+1]),c);else oMarker*=1-c;
  segaMark(T[k],T[k+1],q,m,c);
  if(c>0.5)gLab=SEL+(kind===2?'ganglion-like cell':'giant cell')
}
function segaSpindles(x,y,px,near){
  const T=sjT,I=floor(x/SEQ),J=floor(y/SEQ);let h=0,m=0,b0=-1;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const k=segaCell(i,j);if(T[k+2]!==2)continue;
    const dx=x-T[k+3],dy=y-T[k+4],u=dx*T[k+5]+dy*T[k+6],v=dy*T[k+5]-dx*T[k+6],a=T[k+7],b=T[k+8],z=T[k+10];
    if(abs(u)>a+px||abs(v)>b+px+2)continue;
    const n=nucl(u,v+0.05*(z-0.5)*u*u,a,b*(1+0.08*sin(0.6*u+9*z)),1,0,px,T[k+9]*(0.88+0.12*det(px,0.45,1.5)),z);if(n>h){h=n;m=nM;b0=k}}
  if(m<=0)return;
  const c=m*near;oE=mix(oE,0.36,c);oH=oH*(1-c)+h*near;segaMark(floor(T[b0+3]*4),floor(T[b0+4]*4),T[b0+10],m,near);if(c>0.5)gLab=SEL+'spindled tumor cell'
}
