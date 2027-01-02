// ===== pleomorphic xanthoastrocytoma of the right temporal lobe =====
// A solid nodule takes the crown of the middle temporal gyrus, spreads in the leptomeninges over it and ends sharply against the brain. Deep to it lies a
// cyst. The sulci on either side bend round the mass. Spindle cells stream between large cells of very different shape: glassy giant cells, some with
// many nuclei or a pale inclusion in the nucleus, and cells full of fat. Granular bodies and lymphocytes lie among them.
const XAL='Pleomorphic xanthoastrocytoma · ';
let xaOn=false,xaO=null,xaT=null,xaB=null,xaAge=-1;
function xaSelect(){xaOn=pathOn('pxa')}
const XAC=[-55.5,90.8];   // the middle of the mass, mm
function xaPush(p){const u=p[0]-XAC[0],v=p[1]-XAC[1],r=hyp(u,v)||1,k=mix(1,sqrt(r*r+17)/r,sstep(14.3,8.5,r));return [XAC[0]+u*k,XAC[1]+v*k]}
const SW_PXA={id:'pxa',x:[-66.6,-40.6],y:[75.6,106],by:0.25,side:-1,grid:null,to:xaPush,how:(X,Y)=>sstep(14.4,9.5,hyp(X-XAC[0],Y-XAC[1]))};
function addPxa(){
  xaO=NEW(add('Cerebrum',mkShape([-67,76,-44,76,-44,103,-67,103],1,0.5),0,xaMass,{path:'pxa',flow:{seed:17610,wide:300,turn:7.2},lab:XAL,glass:0.40,
    edge:xaEdge,tuft:(x,y)=>gbmVessels(x,y,0,true,XA_CAPS),clear:(x,y,r)=>!xaBigNear(x,y,r+1),gran:(x,y)=>0.16+0.50*sstep(0.35,0.65,vnoise(x/520,y/470,17611))}))
}
const XA_CAPS={name:XAL,few:0.25,lone:2,stands:(x,y)=>xaEdge(x,y)>34};
// um inside the solid tumor: the nodule, and the layer that it forms between the pia and the arachnoid
let xaG=0;   // um outside the pia
function xaEdge(x,y){
  const X=x/1000,Y=y/1000;xaG=1000*piaAway(X,Y);
  const e=5300*(1-hyp((X+60)/5.05,(Y-88.9)/5.55))+520*(vnoise(x/1700,y/1500,17600)-0.5)+170*(vnoise(x/430,y/390,17601)-0.5)+34*(vnoise(x/83,y/77,17602)-0.5),
    t=980*sstep(9.8,4.2,abs(Y-88.9))*(0.62+0.72*vnoise(y/1100,x/2600,17603))*sstep(-54.6,-59,X+0.8*vnoise(y/700,3,17612)),cap=t>0?mn(xaG+40,t-xaG):-999;
  return mn(cap>-900?sMax(e,cap,260):e,-1000*sdf(S.cav,X,Y)-90)
}
// um inside the cyst
function xaCyst(x,y){
  const u=x+53700,v=y-92100,a=0.825*u+0.565*v,b=0.825*v-0.565*u;
  return 3050*(1-hyp(a/4450,b/3050))+230*(vnoise(x/1300,y/1200,17604)-0.5)+60*(vnoise(x/310,y/290,17605)-0.5)
}
function xaFar(x,y,r){return !xaOn||gPl!==0||x>-4.3e4||x<-6.7e4||y<7.6e4||y>1.03e5||xaEdge(x,y)<-r&&xaCyst(x,y)<-r}   // does a vessel of radius r clear the mass?
function xaMass(x,y,px){
  const e=xaEdge(x,y),out=xaG;
  if(e>0){gOrg=out>0?'Meninges':'Cerebrum';xaOpen();xaTissue(x,y,px,e);return}
  const c=xaCyst(x,y);
  if(c>0){gOrg='Cerebrum';gLab=XAL+'cyst';oE=0.080+0.02*vnoise(x/835,y/1063,17606);oH=0.006;return}
  if(out>0||c<-700&&e<-700)return false;
  // The brain beside it: scarred along the cyst, and against the tumor crowded with reactive astrocytes for a short way.
  gOrg='Cerebrum';
  const q=mx(sstep(-430,-15,c),0.75*sstep(-330,-10,e));
  if(px<CELL_PX&&(e>-70||c>-70))cellEdge=true;
  if(q<=0){cerebrum(x,y,px,0,S.cortex);return}
  cerebrumV(x,y,px,0,S.cortex,xaScar)
}
function xaScar(x,y,px,d,o){
  const c=xaCyst(x,y),e=xaEdge(x,y),q=mx(sstep(-430,-15,c),0.75*sstep(-330,-10,e)),dc=cerDepth(x/1000,y/1000,o);
  if(dc<0.02){cerebrumT(x,y,px,d,o);return}
  const few=1-0.85*q;natGround(px,few);cerebrumT(x,y,px,d,o);
  const left=natShare(px,few),f=det(px,1.1,6),b=mx(c,e)+7*speck(x/77,y/77)+3*speck(x/23,y/23),E=0.43+0.15*f*speck(b/1.6,(x-y)/24)+0.06*f*speck(x/2.6,y/2.6);
  oE=mix(E,oE,left);oH=mix(0.028,oH,left);
  if(gliStain===1)oMarker=mx(oMarker*left,q*(0.46+0.3*f*speck(b/1.6,(x-y)/24)));
  if(q>0.35&&cxCov<0.5)gLab=XAL+'reactive gliosis';
  const w=det(px,1.5,7);
  if(!w){oH+=0.05*q;return}
  voro(x,y,20,0.82,17607);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(vF<5+px&&cellOnce(i,j,17607,x-dx,y-dy,(X,Y)=>{const A=xaCyst(X,Y),B=xaEdge(X,Y),D=cerDepth(X/1000,Y/1000,S.cortex);return A<-6&&B<-6&&D>0.03&&h2(i,j,17608)<0.72*mx(sstep(-430,-15,A),0.75*sstep(-330,-10,B))&&glioRoom(X,Y,4.6,D,1)})){
    const a=h2(i,j,17609),t=PI*h2(j,i,17609),n=nucl(dx,dy,3.6+0.9*a,2.8+0.6*a,cos(t),sin(t),px,1.6,0.6),m=nM*w;
    if(m>0){oH=oH*(1-m)+n*w;oE=mix(oE,0.33,m);oMarker*=1-m;if(m>0.5)gLab=XAL+'reactive astrocyte'}}
}
// ----- large cells -----
// One to a place of a wide lattice. i, j, what it is (0 nothing, 1 glassy, 2 full of fat, 3 with many nuclei), middle, direction, half axes, two numbers.
const XAP=55,XAN=10,XAS=15.2;
function xaOpen(){
  if(!xaT){xaT=new Float64Array(2048*12);xaB=new Float64Array(512*XAN);retainGeometry('pxa',()=>{xaT=xaB=null;xaAge=-1;gliFree()})}
  if(xaAge!==cellAge){xaAge=cellAge;xaT.fill(NaN);xaB.fill(NaN)}
  streamOpen(xaO)
}
function xaWild(x,y){return sstep(0.30,0.66,0.62*vnoise(x/640,y/560,17620)+0.38*vnoise(x/190,y/210,17621))}   // how many giant cells a field holds
function xaFat(x,y){return sstep(0.42,0.66,0.62*vnoise((0.8*x+0.6*y)/570,(0.8*y-0.6*x)/480,17622)+0.38*vnoise(x/170,y/160,17623))}   // and how many cells full of fat
function xaBig(i,j){
  const k=((i&63)+64*(j&7))*XAN,T=xaB;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17630),x=(i+0.5+((h&65535)/65536-0.5)*0.74)*XAP,y=(j+0.5+((h>>>16)/65536-0.5)*0.74)*XAP,z=h2(i,j,17631),q=h2(i,j,17632),w=h2(i,j,17633);
  T[k]=i;T[k+1]=j;T[k+2]=0;T[k+3]=x;T[k+4]=y;
  const wild=xaWild(x,y),fat=xaFat(x,y);
  if(z>=0.28+0.54*wild+0.26*fat)return k;
  const most=cellInr(i,j,XAP,0.74,17630)-0.8,kind=w<0.16+0.62*fat?2:w>0.74?3:1,R=mn(most,kind===2?11+10*q:12+17*q*q),t=streamWay(x,y)+0.9*(w-0.5);
  if(R<9.5||xaEdge(x,y)<R+7||gbmVessels(x,y,0,true,XA_CAPS)<R+1.5||glassVessel(x,y)<R+1.5)return k;
  const p=kind===2?0.93:0.72+0.24*h2(j,i,17632);
  T[k+2]=kind;T[k+5]=cos(t);T[k+6]=sin(t);T[k+7]=R;T[k+8]=R*p;T[k+9]=q;return k
}
// um inside the nearest large cell. xbK: its slot, xbU, xbV: the place in it.
let xbK=-1,xbU=0,xbV=0;
function xaBigAt(x,y){
  const I=floor(x/XAP),J=floor(y/XAP),T=xaB;let d=-99;xbK=-1;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const k=xaBig(I+a,J+b);if(!T[k+2])continue;
    const dx=x-T[k+3],dy=y-T[k+4],R=T[k+7];
    if(dx*dx+dy*dy>1.25*R*R+90)continue;
    const u=dx*T[k+5]+dy*T[k+6],v=dy*T[k+5]-dx*T[k+6],t=atan2(v,u),o=1+(T[k+2]===2?0.025:0.055)*cos(3*t+k)+0.03*cos(5*t-k),e=(o-hyp(u/R,v/T[k+8]))*T[k+8];
    if(e>d){d=e;xbK=k;xbU=u;xbV=v}}
  return d
}
function xaBigNear(x,y,r){const a=xbK,b=xbU,c=xbV,q=xaBigAt(x,y)>-r;xbK=a;xbU=b;xbV=c;return q}
// ----- spindle cells -----
// i, j, state, middle, direction, half axes, stain, paleness, number, 1 for a dividing cell
function xaRaw(i,j){
  const k=((i&127)+128*(j&15))*12,T=xaT;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17640),x=(i+0.5+((h&65535)/65536-0.5)*0.84)*XAS,y=(j+0.5+((h>>>16)/65536-0.5)*0.84)*XAS,z=h2(i,j,17641),q=h2(i,j,17642),own=h2(i,j,17643);
  T[k]=i;T[k+1]=j;T[k+2]=0;T[k+3]=x;T[k+4]=y;
  if(own>=0.86)return k;
  const mit=h2(i,j,17644)<0.0006,a=mit?5:(4.5+4.6*z*z+1.4*q)*(q>0.86?1.3:1),b=mit?5:(2.6+1.2*q)*(q>0.86?1.6:1),t=streamWay(x,y)+0.8*(h2(j,i,17641)-0.5),r=mn(a,b+2.5);
  if(xaEdge(x,y)<r+2||xaBigNear(x,y,b+0.6)||granIn(x,y)>-r||gbmVessels(x,y,0,true,XA_CAPS)<b+1.2||glassVessel(x,y)<b+1.2)return k;
  T[k+5]=cos(t);T[k+6]=sin(t);T[k+7]=a;T[k+8]=b;T[k+9]=1.55+0.75*h2(j,i,17642);T[k+10]=0.25+0.45*z;T[k+11]=mit?1:0;T[k+2]=1;return k
}
function xaCell(i,j){
  const k=xaRaw(i,j),T=xaT;
  if(T[k+2]!==1)return k;
  const rank=h2(i,j,17643);let ok=2;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    if(!a&&!b||h2(i+a,j+b,17643)>rank)continue;
    const q=xaRaw(i+a,j+b);if(!T[q+2])continue;
    const dx=T[q+3]-T[k+3],dy=T[q+4]-T[k+4],l=hyp(dx,dy)||1,c=(dx*T[k+5]+dy*T[k+6])/l,s=(dx*T[q+5]+dy*T[q+6])/l;
    if(l<hyp(T[k+7]*c,T[k+8]*sqrt(mx(0,1-c*c)))+hyp(T[q+7]*s,T[q+8]*sqrt(mx(0,1-s*s)))+0.7)ok=-1}
  T[k+2]=ok;return k
}
// ----- the tissue -----
const xaMark=()=>gliStain===1?1:gliStain===4?2:stainMode==='cd34'?3:0;   // 1 GFAP, 2 BRAF V600E, 3 CD34: stains of the cytoplasm
// How strongly the cell number n takes the stain up. GFAP is patchy, CD34 common, and the mutant protein is in every cell.
function xaTint(mk,n){const z=h2(n,mk,17650),y1=h2(n,7,17651);return mk===1?z<0.58?0.24+0.56*y1:0.07:mk===2?0.50+0.32*y1:z<0.72?0.26+0.44*y1:0.06}
function xaTissue(x,y,px,e){
  const wild=xaWild(x,y),fat=xaFat(x,y),near=det(px,5,9),mk=immuneStain?xaMark():0,glass=px<24?glassVessel(x,y):1e3;
  if(px<20&&gbmVessels(x,y,px,false,XA_CAPS)<0){if(stainMode==='cd34')oMarker=oE>0.3?0.8:0;return}
  // Spindle cells and their processes fill the space between the large cells.
  const f=det(px,1.2,5.5);let E=0.515,H=0.062,hair=0.5;
  if(f){streamAt(x,y);hair=0.5*streamHair(2.1,40)+0.5*streamHair(6.3,72);E+=f*(0.44*(hair-0.5)+0.05*speck(x/2.4,y/2.4));H+=0.03*f*(hair-0.5)}
  gLab=XAL+'spindle cells';
  const loose=0.05*fat;
  E-=loose;
  if(mk){
    // The bodies of these cells are drawn out along the stream. Some take up a lot of the stain, others little or none.
    const mean=mk===1?0.30:mk===2?0.63:0.35,w=det(px,14,40);
    oMarker=mean;
    if(w){
      const c=streamStreak(x,y,8.5,17502+mk),t=mk===1?0.05+0.66*sstep(0.45,0.66,c):mk===2?0.50+0.28*sstep(0.35,0.70,c):0.08+0.50*sstep(0.34,0.56,c);
      oMarker=mix(mean,t*(0.90+(f?f*(0.62*(hair-0.5)+0.12*speck(x/1.8,y/1.8)):0)),w)}
  }
  oE+=E;oH+=H;
  if(stainMode==='reticulin')oMarker=xaNet(x,y,px);
  if(near<1)xaDots(x,y,px,wild,fat,1-near,mk);
  if(near)xaNear(x,y,px,near,mk,f);
  granDraw(x,y,px);
  xaLymph(x,y,px,glass);
  if(glass<px){glassDraw(px,glass);if(stainMode==='reticulin'&&glass<0)oMarker=mx(oMarker,0.35*aa(-glass,px)*aa(gzR+glass-gzL,px));else if(stainMode==='cd34'&&glass<0)oMarker=mx(oMarker,0.85*line(abs(gzR+glass-gzL-0.8),0.9,px))}
}
// Silver runs round single cells and small groups of them, everywhere in the tumor.
function xaNet(x,y,px){
  const w=det(px,1,7);
  if(!w)return 0.137;
  // (the meshes are longer along the stream, and the fibers wave and thin out)
  const a=streamWay(x,y),c=cos(a),s=sin(a),k=vnoise(x/37,y/34,17653),u=x+4.6*speck(y/10,x/10)+1.5*speck(y/3.7,x/3.7),v=y+4.6*speck(x/10+30,y/10)+1.5*speck(x/3.7+9,y/3.7);
  voroB(u,v,18.5,0.92,17652);const g=1+0.55*abs(vNx*c+vNy*s),p=line(vB*g,0.46*(0.55+0.9*vnoise(x/8,y/8,17657)),px+0.1)*(0.45+0.75*k);
  voroB(0.8*u-0.6*v,0.6*u+0.8*v,34,0.9,17654);
  return mix(0.137,mn(1,mx(p,0.95*line(vB,0.62*(0.5+vnoise(x/11,y/12,17658)),px+0.1))),w)
}
function xaDots(x,y,px,wild,fat,w,mk){
  // (shares of the area: nuclei of the spindle cells, and the large cells with theirs)
  const big=0.28+0.54*wild+0.26*fat,part=mn(0.5,0.23*big),f=fat*0.62/(0.16+0.62*fat+0.4),d=det(px,16,28);
  let n=0.138*(1-part);
  if(d){let c=0;const I=floor(x/XAS),J=floor(y/XAS);for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){if(h2(i,j,17643)>=0.60)continue;const k=hi(i,j,17640);c+=discShare(hyp(x-(i+0.5+((k&65535)/65536-0.5)*0.84)*XAS,y-(j+0.5+((k>>>16)/65536-0.5)*0.84)*XAS),4.1,px)}n=mix(n,mn(0.8,c*(1-part)),d)}
  const b=px<30?mix(part,c01(aa(xaBigAt(x,y),px))*1.0,det(px,14,30)):part;
  lightMix(oE,oH,mix(0.60,0.20,f),0.045,b);lightMix(hepE,hepH,0.40,1.36,n+0.16*b);
  oE=mix(oE,hepE,w);oH=mix(oH,hepH,w);
  if(stainMode==='ki67')oMarker+=w*0.022*(n+0.16*b);
  else if(mk)oMarker*=1-w*(0.94*(n+0.16*b)+0.35*f*b);
  if(stainMode==='reticulin')oMarker*=1-0.55*b*w
}
function xaNear(x,y,px,near,mk,f){
  const T=xaT,I=floor(x/XAS),J=floor(y/XAS),d=xaBigAt(x,y),K=xbK,U=xbU,V=xbV;
  let h=0,m=0,best=-1,mit=false;
  if(d<4)for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const k=xaCell(i,j);if(T[k+2]!==2)continue;
    const dx=x-T[k+3],dy=y-T[k+4],u=dx*T[k+5]+dy*T[k+6],v=dy*T[k+5]-dx*T[k+6],a=T[k+7],b=T[k+8];
    if(abs(u)>a+px+1||abs(v)>b+px+2)continue;
    let n;
    if(T[k+11]){n=mitosis(u,v,4.6,h2(i,j,17655),px,2,99);if(mitNear){gLab=XAL+'mitotic figure';mit=true}}
    else{const z=T[k+10];n=nucl(u,v+0.035*(z-0.5)*u*u+0.16*b*sin(0.55*u+19*z),a,b*(1+0.13*sin(0.6*u+13*z)),1,0,px,T[k+9]*(0.88+0.12*det(px,0.45,1.5)),z)}
    if(n>h){h=n;m=nM;best=k}}
  if(m>0){const c=m*near;oE=mix(oE,0.38,c);oH=oH*(1-c)+h*near;oMarker=stainMode==='ki67'?mix(oMarker,mit||h2(floor(T[best+3]*4),floor(T[best+4]*4),17656)<0.024?0.8:0,c):oMarker*(1-0.94*c);if(c>0.5&&!mit)gLab=XAL+'spindled tumor cell'}
  if(d>-px)xaGiant(px,d,K,U,V,near,mk)
}
// One large cell. d: um inside its outline, (u,v): the place along its axes.
function xaGiant(px,d,k,u,v,near,mk){
  const T=xaB,c=aa(d,px)*near,kind=T[k+2],R=T[k+7],q=T[k+9],fine=det(px,0.9,4),id=hi(T[k],T[k+1],17660)>>>8,rim=line(mx(0,d),0.5,px)*fine;
  let E=kind===2?0.27:0.66+0.10*h2(id,1,17661)+0.05*fine*speck(gX/3.1,gY/3.1),H=kind===2?0.035:0.075+0.05*h2(id,2,17661),hole=0;
  if(kind===2){ // fat that has been dissolved leaves round holes of two sizes
    voro(gX,gY,5.4,0.72,17662);const s=mn(cellInr(vI,vJ,5.4,0.72,17662),1.3+1.5*h2(vI,vJ,17663));
    hole=aa(s-vF,px)*sstep(0.4,1.6,d);E=mix(0.235,mix(0.42,0.05,hole),det(px,0.8,2.6));H*=1-hole}
  E+=0.22*rim;
  // nuclei
  let h=0,m=0,pale=0;
  const put=(x,y,a,b,t,dens,ves,lobe)=>{
    const s=sin(t),o=cos(t),p=(u-x)*o+(v-y)*s,w=(v-y)*o-(u-x)*s,n=nucl(p+0.10*a*sin(0.5*w+lobe),w+0.20*b*lobe/7*sin(0.52*p+lobe),a,b*(1+0.11*sin(0.45*p+lobe)),1,0,px,dens,ves);
    if(n>h){h=n;m=nM}};
  const a=TAU*h2(id,3,17661),z=h2(id,4,17661);
  if(kind===3){ // in a cluster or along the edge
    const n=3+(id%4),ring=z<0.5,l=ring?0.52*R:0.26*R;
    for(let i=0;i<n;i++){const t=a+(i+0.3*h2(id,20+i,17661))*(ring?0.85:TAU/n),r=mn(5.6,0.27*R)*(0.82+0.4*h2(id,30+i,17661));put(l*cos(t),0.82*l*sin(t),r,r*0.78,t+1.2,1.75+0.5*z,0.35,3+i)}
  }else if(kind===2)put(0.58*R*cos(a),0.52*R*sin(a),mn(5.2,0.34*R),mn(3.8,0.26*R),a+PI/2,1.95,0.3,3*z);
  else{
    const r=mn(13,R*(0.42+0.16*z));
    put(0.24*R*cos(a),0.2*R*sin(a),r,r*(0.60+0.2*q),a+1,1.7+0.9*h2(id,5,17661),z<0.5?0.45:0.12,7*q);
    if(z>0.62)put(0.24*R*cos(a)+0.62*r*cos(a+2.1),0.2*R*sin(a)+0.5*r*sin(a+2.1),0.62*r,0.5*r,a,2.1,0.2,5*z);
    if(z<0.5&&h2(id,6,17661)<0.55){ // a round inclusion of cytoplasm in the nucleus
      pale=aa(0.44*r-hyp(u-0.24*R*cos(a),v-0.2*R*sin(a)),px)*det(px,0.8,3);h*=1-0.93*pale;m*=1-pale}
  }
  const n=c01(h)*c;
  oE=mix(oE,mix(E,0.38,m),c);oH=mix(oH,mx(H*(1-m),h),c);oR*=1-c;
  if(mk)oMarker=mix(oMarker,xaTint(mk,id)*(1-0.95*m)*(1-0.9*hole)+(mk===3?0.3*rim:0),c);
  else if(stainMode==='reticulin')oMarker=mix(oMarker,0.9*line(mx(0,d),0.6,px),c);
  else if(stainMode==='ki67')oMarker=mix(oMarker,h2(id,8,17661)<0.02?0.8*m:0,c);
  if(c>0.5)gLab=XAL+(pale>0.5?'nuclear inclusion':kind===2?'lipidized (xanthomatous) cell':kind===3?'multinucleated giant cell':'giant cell')
}
// Lymphocytes round the glassy vessels and here and there between the cells
function xaLymph(x,y,px,glass){
  const w=det(px,1.6,6);
  if(!w||glass>46&&vnoise(x/260,y/240,17670)<0.52)return;
  voro(x,y,8.3,0.7,17671);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(vF>3.6+px||!cellOnce(i,j,17671,x-dx,y-dy,(X,Y)=>{
    const g=glassVessel(X,Y),c=g<1e3?0.95*sstep(40,7,g)*(h2(gzK,1,17672)<0.7?1:0.12):0;
    return h2(i,j,17673)<c+0.16*sstep(0.58,0.74,vnoise(X/260,Y/240,17670))&&g>3.6&&xaEdge(X,Y)>5&&!xaBigNear(X,Y,3.6)&&granIn(X,Y)<-3.6&&gbmVessels(X,Y,0,true,XA_CAPS)>3.6&&xaGap(X,Y)>3.9
  }))return;
  const r=mn(3.1,cellInr(i,j,8.3,0.7,17671)-0.1),n=nucl(dx,dy,r,0.95*r,1,0,px,2.35,0.12),m=nM*w;
  if(m>0){oE=mix(oE,0.30,m);oH=oH*(1-m)+n*w;oMarker*=1-m;if(m>0.5)gLab=XAL+'lymphocyte'}
}
function xaGap(x,y){ // um to the nearest nucleus of a spindle cell, at least
  const T=xaT,I=floor(x/XAS),J=floor(y/XAS);let g=99;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const k=xaCell(i,j);if(T[k+2]!==2)continue;
    const dx=x-T[k+3],dy=y-T[k+4],u=dx*T[k+5]+dy*T[k+6],v=dy*T[k+5]-dx*T[k+6];g=mn(g,(hyp(u/T[k+7],v/T[k+8])-1)*T[k+8])}
  return g
}
