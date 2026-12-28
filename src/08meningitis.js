// Purulent meningitis in the sagittal section. The exudate is the same whether bacteria or amebae cause it, and it is drawn once here, so that the two can be
// compared cell by cell. It lies among the vessels and strands that the normal slide shows. Pneumococcal meningitis covers the whole brain, thickest
// over the convexity. For Naegleria under the frontal lobe see 08naegleria.js.
let bmOn=false;
const BML='Bacterial meningitis · ';
function meningitisSelect(){bmOn=pathOn('bacterial-meningitis');pvGrow=bmOn?9:0}
// ---- the exudate ----
// How crowded the cells are at a place, 0 to 1. load: how much pus there is. g: um from the nearest vessel.
function pusDensity(X,Y,load,g){return load*(0.44+0.44*vnoise(X/57,Y/49,9201)+0.22*vnoise(X/17,Y/19,9202)+0.18*sstep(60,8,g))}
let puRoom=0;
function pusClear(X,Y,r){ // clear of the pia, the arachnoid, the vessels and whatever else borders on the space by r um?
  const x=X/1000,y=Y/1000;
  puRoom=1000*sdf(ngPia,x,y);
  if(puRoom<r+0.8||250-1000*sdf(S.cavS,x,y)<r+0.8||lmFind(X,Y)<r+0.3)return false;
  for(let i=0;i<S.lmS.length;i++)if(1000*(sdf(S.lmS[i][0],x,y)-S.lmS[i][1])<r+0.8)return false;
  return true
}
// at(X,Y): the load at a place. body(X,Y,r): may a cell of radius r lie there, among the organisms? name: the label of the case.
function pus(x,y,px,at,body,name){
  const load=at(x,y);
  if(load<=0)return false;
  csfVessels(x,y,px);
  const g=px<40?lmFind(x,y):lmFar(x,y),n=lmN,c=(lmHere(x,y)?detL(px,90,360):0)*aa(-g,px),k=load*(1-c),lab=gLab;
  if(k>0){
    // Fibrin: a fine felt with threads in it, denser in some places.
    const f=det(px,1.2,7),z=vnoise(x/61,y/53,9203),m=pusDensity(x,y,1,g);
    let E=0.19+0.16*z,H=0.020;
    if(f){
      const q=7*speck(x/29,y/29),a=0.92*x+0.39*y,b=0.92*y-0.39*x+q,c=0.45*x-0.89*y,e=0.45*y+0.89*x-q;
      E+=f*(0.11*speck(x/1.9,y/1.9)+0.27*(0.30+1.0*z)*mx(line(abs(vnoise(a/34,b/3.9,9205)-0.5)*7.6,0.30,px),line(abs(vnoise(c/29,e/4.6,9206)-0.5)*8.6,0.27,px)))
    }
    const w=det(px,1.5,6.5);
    if(w<1){H+=(1-w)*0.127*m;E-=(1-w)*0.025*m}   // (the mean of the cells, measured)
    oE=mix(oE,E,k);oH=mix(oH,H,k);oR=mix(oR,0.043*(1-w),k);
    if(k>0.4)gLab=name+'purulent exudate';else gLab=lab
  }
  if(px<6.5)pusCells(x,y,px,det(px,1.5,6.5),at,body);
  if(px<9&&n>=0&&g<4&&load>0.2)lmInflamed(x,y,px,n,det(px,2,9),at,name);
  return true
}
function pusCells(x,y,px,w,at,body){
  voro(0.8*x-0.6*y,0.6*x+0.8*y,8.6,0.66,9210);
  const p=vI,q=vJ,dx=0.8*vDx+0.6*vDy,dy=0.8*vDy-0.6*vDx,f=vF;
  if(f>5.2)return;
  const X=x-dx,Y=y-dy,t=h2(p,q,9211),r0=mn(4.7,cellInr(p,q,8.6,0.66,9210));
  if(r0<2.9)return;
  // 0 none, 1 neutrophil, 2 macrophage, 3 lymphocyte, 4 red cell, 5 fragments of a nucleus. Near the pia there are more mononuclear cells.
  const kind=unitOnce(p,q,9210,X,Y,(u,v)=>{
    const l=at(u,v),D=l>0?pusDensity(u,v,l,lmFind(u,v)):0;
    if(t>=D||!pusClear(u,v,r0)||body&&!body(u,v,r0))return 0;
    const s=h2(p,q,9212),mono=mix(0.07,0.32,sstep(210,35,puRoom));
    return s<mono*0.62?2:s<mono?3:s<mono+0.035?4:s<mono+0.085?5:1
  });
  if(!kind)return;
  const h=oH,e=oE,k=(kind===2?7.8:kind===3?4.4:6.3)/(kind===3?mn(3.6,r0):r0);let m=0;
  if(kind===4){
    const c=redFree(dx,dy,px,mn(3.35,r0/1.12),hi(p,q,9213));oR+=0.98*c*w;oE*=1-0.6*c*w;if(c>0.4)gLab='Red cell';return
  }
  if(kind===5){ // a dying neutrophil: smooth dark globules in pink cytoplasm
    const a=TAU*h2(p,q,9214),c=aa(r0*0.86-f,px)*w,u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a),n=mx(mx(aa(1.35-hyp(u-1.3,v),px),aa(1.05-hyp(u+1.2,v-0.9),px)),aa(0.8-hyp(u+0.5,v+1.7),px));
    oE=mix(oE,0.62,c);oH=mix(oH,mix(0.06,2.2,n),c);if(c>0.5)gLab='Apoptotic neutrophil';return
  }
  m=leuko(k*dx,k*dy,k*f,k*px,kind===1?0.59*h2(p,q,9215):kind===2?0.9:0.7);
  oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);oR*=1-m*w;
  if(m>0.5)gLab=kind===1?'Neutrophil':kind===2?'Macrophage':'Lymphocyte'
}
// ---- the vessels ----
// Neutrophils pass through the walls, of veins above all.
function lmInflamed(x,y,px,n,w,at,name){
  const A=LM,art=A[n+10]===1,wall=A[n+11];
  if(lmG<-wall-9)return;
  strayNeutrophils(x,y,px,w,10.5,9220,(X,Y)=>{
    const g=lmFind(X,Y);
    return lmN<0||g>-3.2||g<-LM[lmN+11]-(LM[lmN+10]===1?-3:2)?0:LM[lmN+10]===1?0.20*at(X,Y):bmOn&&bmClotted(lmN)?0.9:0.55*at(X,Y)*(0.25+1.5*vnoise(X/70,Y/70,9222))
  })
}
// ---- bacterial meningitis ----
function bmLoad(x,y){
  const X=x/1000,Y=y/1000;
  if(Y>150||sdf(S.cavS,X,Y)>0.6)return 0;
  return mn(1,mix(0.20,1,sstep(126,104,Y))*sstep(150,136,Y)*mix(1,0.72,sstep(28,70,X))*(0.80+0.62*vnoise(X/6.1,Y/5.3,9225)))
}
function bmPus(x,y,px){
  if(!pus(x,y,px,bmLoad,null,BML))return false;
  if(px<1.1&&gLab!=='Red cell')diplococci(x,y,px,bmLoad);
  return true
}
// Pneumococci: pairs of lancet-shaped cocci end to end, between the cells and inside neutrophils. H&E hardly shows them.
function diplococci(x,y,px,at){
  voro(x,y,7.2,0.8,9230);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(vF>1.9||cellInr(i,j,7.2,0.8,9230)<1.7||!cellOnce(i,j,9230,x-dx,y-dy,(X,Y)=>h2(i,j,9231)<0.52*at(X,Y)*sstep(0.40,0.74,0.6*vnoise(X/41,Y/37,9232)+0.4*vnoise(X/13,Y/14,9233))&&pusClear(X,Y,1.4)))return;
  const a=TAU*h2(i,j,9234),u=abs(dx*cos(a)+dy*sin(a)),v=dy*cos(a)-dx*sin(a),w=det(px,0.4,1.1),
    m=aa(0.43*(1-0.42*sstep(0.55,1.35,u))-hyp(mx(0,abs(u-0.66)-0.22),v),px)*w;   // (each tapers away from the other)
  if(m<=0)return;
  if(stainMode==='gram')oMarker=mx(oMarker,0.96*m);else{oH=mix(oH,mx(oH,0.62),m);oE*=1-0.4*m}
  if(m>0.5)gLab='Diplococci'
}
// Veins of the meninges that have clotted, about one in five of the larger ones. lay: as for clotTissue.
function bmClotted(n){const A=LM;return A[n+10]===2&&A[n]===0&&A[n+6]>95&&h2(A[n+1],A[n+2],9240)<0.24}
let bmV=-1;
function bmLay(X,Y){
  const A=LM,n=bmV,u=((X-A[n+4])*A[n+8]+(Y-A[n+5])*A[n+9])/A[n+7],v=(Y-A[n+5])*A[n+8]-(X-A[n+4])*A[n+9],r=hyp(u,v),t=atan2(v,u);
  clS=0.5*(u+v)+t*r*sstep(20,90,r);clT=r*(1+0.22*sin(t+A[n+1]))+20*sin(2*t)*sstep(5,75,r);clP=0.56;clE=A[n+6]-A[n+11]-r
}
function bmLumen(x,y,px,n){
  bmV=n;clotTissue(x,y,px,bmLay,BML+'thrombus in a vein')
}
// ---- the brain beneath ----
// The pia holds. The outer cortex swells, and neutrophils follow the vessels down into it in the spaces around them.
function bmCerebrum(x,y,px,d,o){
  cerebrum(x,y,px,d,o);
  const X=x/1000,Y=y/1000,dc=cerDepth(X,Y,o);
  if(dc<0.018||dc>1.6)return;
  const near=sstep(1.5,0.12,dc)*bmLoad(x,y),v=vacuoles(x,y,px,0.40*near)*(1-c01(cxCov));
  oE=mix(oE*(1-0.09*near),0.05,v);oH*=1-v
}
// um of space round a vessel of the cortex (see pvSpace): distended by pus as far as it reaches down.
function bmReach(n,t){return PV[n+4]===1?sstep(0.92,0.45,t/PV[n+10]):sstep(1700,250,-1000*sdf(ngPia,PV[n+5]/1000,PV[n+6]/1000))}
function bmSpace(n,t,s){return mx(s,mn(9.2,(4.6+6.8*vnoise(t/41,(PV[n]*7+PV[n+1])&255,9245))*bmReach(n,t)))}
function bmCuff(px,g,n,t,u){ // cells beside the wall, in loose files. g: um outside it
  const w=det(px,1.4,5.5),A=PV;
  if(!w||g<0)return;
  const cut=A[n+4]===2,R=A[n+9]+4.4,N=cut?floor(TAU*R/8.8):0,side=u<0?1:0,s=cut?(atan2(u,t)/TAU+0.5)*N:t/8.8,sd=A[n]*31+A[n+1]*7+A[n+2]*3+(cut?0:side),
    k=floor(s),z=hi(k,sd,9246),at=cut?0:(k+0.5)*8.8,sp=bmSpace(n,at,0),r=mn(4.05,sp*0.5-0.3)*(0.90+0.10*((z>>>3)&31)/31),
    many=cut?0.9*bmReach(n,0):bmReach(n,at)*(0.12+1.35*sstep(0.28,0.66,vnoise(at/43+7,sd&63,9247)));
  if(r<2.8||(z&255)/256>many)return;
  const room=mx(0,sp-2*r-0.4),dx=(s-k-0.5)*8.8-2.9*(((z>>>8)&255)/255-0.5),dy=g-r-0.2-room*((z>>>16)&15)/15,q=6.3/r,h=oH,e=oE,m=leuko(q*dx,q*dy,q*hyp(dx,dy),q*px,0.59*(z>>>24)/256);
  oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);if(m>0.5)gLab='Neutrophil'
}
