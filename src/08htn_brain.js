// ===== hypertension in the deep brain =====
// The small arteries that enter the deep nuclei straight from the large ones bear most of the pressure. Their walls turn to glass and their lumens narrow.
// One in the right putamen has burst: the blood splits the nucleus and pushes the brain round it aside. In the left putamen a blocked one has left a
// lacune, a small old infarct. The arterioles are those of Normal (pvSite, the fourth in each cell of the lattice).
let dhOn=false;
const DHL='Deep hemorrhage \u00b7 ',LCL='Lacune \u00b7 ';
function dhSelect(){dhOn=pathOn('hypertensive-brain')}
function addDeepBrain(){
  // Frames for culling. The oval of the hemorrhage and all that it moves lie well inside the first.
  const A=NEW(add('Putamen',mkShape(ellP(DHX/1000,DHY/1000,DHO*DHA/1000+0.4,DHO*DHB/1000+0.4,atan2(DHV,DHU)),2,0.5),0,dhBleed,{path:'hypertensive-brain'})),
    B=NEW(add('Putamen',mkShape(ellP(DLX/1000,DLY/1000,DLA/1000+1.3,DLB/1000+1.3,DLT),1,0.1),0,dhLacune,{path:'hypertensive-brain'}));
  retainFields(A,'back');retainFields(B,'back')
}
// What Normal shows at a point: the organs that lie behind the frame o, in their order.
function dhBehind(x,y,px,o){
  if(!o.back){const L=plane().ORG;o.back=L.slice(L.indexOf(o)+1).filter(q=>!q.path&&q.x1>=o.x0&&q.x0<=o.x1&&q.y1>=o.y0&&q.y0<=o.y1)}
  const L=o.back,X=x/1000,Y=y/1000;cxCov=0;   // (not every organ says how much of the point a cell covers)
  for(let k=0;k<L.length;k++){
    const q=L[k],d=sdf(q.sh,X,Y);
    if(d>=q.ext||q.join&&d>-(q.jm||0)&&inAny(q.join,X,Y,d))continue;
    gOrg=q.name;gLab='';if(q.fn(x,y,px,d,q)!==false)return}
}
// ----- the arterioles -----
// How severe the change is, 0 to 1. Few are spared.
function dhGrade(n){const z=h2(PV[n],PV[n+1],2720);return z<0.12?0:0.35+0.65*z}
// As pvDraw. The wall thickens inwards and loses its muscle.
function dhArteriole(x,y,px,g,n,t,u){
  const A=PV,q=dhGrade(n),r=A[n+9],sd=(A[n]*41+A[n+1]*7+A[n+2])|0,sp=mn(PVR-0.7,pvSpace(n,t,u)+(2+9*h2(sd,2,2721))*q),c=aa(sp-g,px),f=det(px,1.2,5);
  if(c<=0)return 0;
  const lab=gLab,am=oAmy,mk=oMarker,th=atan2(u,t),rad=(r+g)*(0.5+0.5*A[n+10]),deep=-g,
    // One side is thicker than the other. A thin outer coat of collagen and some muscle are left.
    lum=r*(0.66-0.40*q)*(1+0.22*cos(th-sd)),coat=1.4+0.05*r,rr=r+g,mus=r-coat-(1-q)*0.30*r-0.05*r*sin(2*th+sd);
  let E=0.03,H=0,R=0;
  gLab='Perivascular space';
  if(deep>0){
    const v=aa(deep,px),open=aa(lum-rr,px),glass=aa(mus-rr,px+0.2)*(1-open);
    E=mix(0.50,0.72,aa(deep-coat,px+0.3));H=0.04;
    let h=0;
    if(f){
      h=mx(ringLoose(th,rad,mx(4,Math.round(TAU*r/30)),deep-0.55*coat,5.4,mn(1.05,0.42*coat),px,1.75,0.22,sd+3,0.6),   // in the outer coat
        q<0.95?ringLoose(th,rad,mx(4,Math.round(TAU*r/24)),deep-coat-1.5,5.2,1.1,px,1.8,0.28,sd+9,0.34*(1-q)):0);
      E+=0.12*(vnoise(rr/1.4+3*vnoise(th*3,sd,2722),th*r/19,2723)-0.5)*f}
    E=mix(E,1.0+0.05*speck(x*0.21,y*0.21)+0.05*(vnoise(rr/2.7,sd+cos(th)*2,2724)-0.5),glass);H*=1-0.7*glass;h*=1-glass;
    const en=f?ringLoose(th,rad,mx(3,Math.round(TAU*lum/21)),rr-lum-0.9,4.8,0.9,px,1.95,0.18,sd,0.66):0;h=mx(h,en*(1-open));
    if(h>0)E=mix(E,0.35,c01(h));
    gLab=open>0.5?'Perforating arteriole \u00b7 lumen':glass>0.5?'Hyaline arteriolosclerosis':'Perforating arteriole';
    if(h2(sd,1,8727)<0.5&&lum>3.6)R=(px>=3?0.55:1.2*pvRed(x,y,px,n,r-lum*0.80,mn(3.1,0.7*lum),0.86))*open;
    E=mix(E,R>0?0.12:0.04,open);H=mix(mix(0.12,0.03+h,f),0,open);
    E=mix(0.03,E,v);H*=v;R*=v}
  const k=c*det(px,9,PVX);
  oE=mix(oE,E,k);oH=mix(oH,H,k);oR=mix(oR,R,k);oY*=1-k;cxCov=mx(cxCov,k);oAmy=am;oMarker=mk*(1-k);
  if(k<0.5)gLab=lab;
  return k
}
// ----- the hemorrhage -----
// Distances are counted in radii of an uneven oval, as in 08caa.js. (DHU, DHV): its long axis, which follows the putamen. Tissue that lay within DHI of
// the middle is gone, and the rest is pressed together out to DHO, where nothing moves.
const DHX=-31300,DHY=76300,DHA=11300,DHB=6900,DHU=0.394,DHV=0.919,DHI=0.70,DHO=2.0;
function dhOval(x,y){
  const u=x-DHX,v=y-DHY,a=(u*DHU+v*DHV)/DHA,b=(u*DHV-v*DHU)/DHB,t=atan2(b,a),q=hyp(a,b);
  return q*(1+(0.10*sin(2*t+2.1)+0.09*sin(3*t+0.6)+0.05*sin(5*t-0.7)+0.03*sin(8*t+2.2))*sstep(1.85,1.1,q))
}
function dhEdge(x,y){return (1-dhOval(x,y))*DHB+210*(vnoise(x/900,y/800,2725)-0.5)+90*(vnoise(x/210,y/190,2726)-0.5)+22*(vnoise(x/46,y/43,2727)-0.5)}   // um inside the clot
function dhLay(X,Y){ // the layers follow the outline near the edge and lose their order farther in
  const e=dhEdge(X,Y);
  clS=0.7*X-0.7*Y;clT=e+520*sstep(300,2600,e)*(vnoise(X/1300,Y/1200,2728)-0.5);clP=0.29+0.18*sstep(800,60,e)-0.06*sstep(1500,4200,e);clE=e
}
function dhBleed(x,y,px,d,o){
  const r=dhOval(x,y);
  if(r>=DHO)return false;
  const edge=dhEdge(x,y);
  if(edge>0){gOrg='Putamen';clotTissue(x,y,px,dhLay,'Deep hemorrhage');oR*=1-0.12*vnoise(x/1500,y/1400,2729);return}
  const q=(DHO-mx(1,r))/(DHO-1),k=1-(1-DHI)*q*q/mx(1,r);
  dhBehind(DHX+(x-DHX)*k,DHY+(y-DHY)*k,px,o);
  // Beside the clot the tissue is swollen and pale, and red cells track into it.
  const near=sstep(-1700,-40,edge);
  if(!near||gLab.includes('space')||gLab.includes('trabecula')||gLab.includes('rachnoid')||gLab.includes('Ependyma')||gLab.includes('fluid'))return;
  const v=vacuoles(x,y,px,0.72*near)*(1-c01(cxCov));
  oE=mix(oE*(1-0.10*near),0.055,v);oH*=1-v;
  if(px<5){
    const s=strayRed(x,y,px,2730,(a,b)=>{const e=dhEdge(a,b);return 0.88*sstep(-520,-20,e)**2*sstep(0.25,0.7,vnoise(a/120,b/110,2731))});
    if(s>0){oR=mx(oR,1.05*s);oH*=1-0.8*s;if(s>0.5)gLab='Red cell in the tissue'}
  }else oR+=0.20*sstep(-520,-20,edge)**2;
  if(near>0.35&&(gLab.startsWith('White')||gLab.startsWith('Neuropil')||gLab.startsWith('Grey')||gLab.startsWith('Fibre')||gLab.startsWith('Myelin')))gLab=DHL+'compressed, swollen tissue'
}
// ----- the lacune -----
const DLX=31100,DLY=79800,DLA=2050,DLB=1240,DLT=-1.05;
function dlEdge(x,y){ // um inside the cavity
  const u=x-DLX,v=y-DLY,c=cos(DLT),s=sin(DLT),a=(u*c+v*s)/DLA,b=(v*c-u*s)/DLB,t=atan2(b,a);
  return (1-hyp(a,b)*(1+0.09*sin(2*t+0.4)+0.08*sin(3*t+1.9)+0.04*sin(5*t)))*DLB+70*(vnoise(x/190,y/170,2732)-0.5)+16*speck(x/33,y/31)
}
function dlFoam(X,Y){
  const e=dlEdge(X,Y);
  return e<11?0:e<900?0.70*sstep(420,30,e)*sstep(0.36,0.66,vnoise(X/240,Y/220,2733))+0.035:0.03
}
function dhLacune(x,y,px,d,o){
  const e=dlEdge(x,y);
  if(e<-900)return false;
  const w=det(px,1.8,9),keep=1-sstep(-170,-45,e+50*speck(x/90,y/90)),scar=sstep(-820,-120,e);
  if(e<0){
    if(keep<=0){cxCov=0;gOrg='Putamen'}else{natGround(px,keep);dhBehind(x,y,px,o)}
    const left=keep<=0?0:keep>=1?1:natShare(px,keep),f=det(px,1.1,6),b=e+9*speck(x/77,y/77),
      E=0.46+0.15*f*speck(b/1.9,(x+y)/24)+0.06*f*speck(x/2.8,y/2.8),lab=gLab;
    natFew=1;
    // Glial fibers run along the wall and thin out into the nucleus.
    oE=mix(E,oE,left);oH=mix(0.030,oH,left);oR*=left;
    if(scar&&left)oE=mix(oE,E-0.03,0.45*scar*left*(1-c01(cxCov)));
    gLab=left>0.5?lab:LCL+'glial scar'
  }
  // The cavity, with a few strands and the vessel that has survived in it.
  const open=aa(e,px);
  if(open>0){
    gOrg='Putamen';
    const s=oldStrand(x,y,px)*sstep(DLB*1.1,DLB*0.2,e),k=open*(1-s);
    if(e>=0){oE=0.42;oH=0.05;oR=0}
    oE=mix(oE,0.012,k);oH*=1-k;oR*=1-k;gLab=k>0.5?LCL+'cavity':LCL+'strand'}
  if(!w)return;
  if(e<-14){ // reactive astrocytes, and the flat nuclei of the scar
    voro(x,y,23,0.8,2734);
    const i=vI,j=vJ,dx=vDx,dy=vDy;
    if(vF<6&&cellOnce(i,j,2734,x-dx,y-dy,(X,Y)=>{const q=dlEdge(X,Y);return q<-6&&h2(i,j,2735)<0.62*sstep(-420,-60,q)&&(q>-60||gmClear(X,Y,5,600,1,null))})){
      const t=PI*h2(i,j,2736),a=3.0+1.6*h2(i,j,2737);oH=mix(oH,mx(oH,nucl(dx,dy,a,2.3+0.4*h2(j,i,2737),cos(t),sin(t),px,1.5,0.5)),w);if(nM>0.5&&px<2)gLab='Fibrous astrocyte'}
    voro(x,y,36,0.78,2738);
    const a=vI,b=vJ,u=vDx,v=vDy;
    if(vF<20&&cellOnce(a,b,2738,x-u,y-v,(X,Y)=>{const q=dlEdge(X,Y);return q<-24&&h2(a,b,2739)<0.55*sstep(-700,-150,q)&&gmClear(X,Y,10,600,1,null)})){
      const c=gemistocyte(u,v,a,b,mn(9.6,cellInr(a,b,36,0.78,2738)/1.45)*(0.78+0.22*h2(a,b,2740)),px,w,2741);if(c>0.5)gLab=LCL+'reactive astrocyte'}}
  if(e>0){
    voro(x,y,20,0.72,2742);
    const i=vI,j=vJ,dx=vDx,dy=vDy;
    if(vF<11&&cellOnce(i,j,2742,x-dx,y-dy,(X,Y)=>h2(i,j,2743)<dlFoam(X,Y))){
      const c=foamCell(dx,dy,i,j,mn(9.2,cellInr(i,j,20,0.72,2742)-0.1)*(0.8+0.2*h2(i,j,2744)),px,w,h2(i,j,2745)<0.45?0.35+0.6*h2(j,i,2745):0,2746);
      if(c>0.5)gLab=LCL+(oY>0.4?'hemosiderin in a macrophage':'foamy macrophage')}}
}
