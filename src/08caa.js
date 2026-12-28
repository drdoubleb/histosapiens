// Cerebral amyloid angiopathy in the coronal section. Aβ replaces the muscle of the arteries in the meninges and the arterioles of the cortex, the same
// vessels that Normal shows healthy. A few capillaries and a few diffuse plaques take part. A lobar hemorrhage splits the white matter of the right
// hemisphere and pushes the gyri around it aside. The deep nuclei are spared.
let caaOn=false;
const CAL='Amyloid angiopathy · ',CAH='Lobar hemorrhage · ';
function caaSelect(){caaOn=pathOn('caa')}
// How severe the change is in one vessel: 0 none, 1 a rim of amyloid outside surviving muscle, 2 the whole wall, 3 a thick wall that has split.
function caaGrade(a,b,k,art){
  const z=h2(a,b,8850+k);
  return art?z<0.12?0:z<0.34?1:z<0.70?2:3:z<0.86?0:1
}
// Amyloid takes m of the pixel: even, glassy and pink on H&E.
// (dx,dy): the direction from the lumen, for the fibrils that run round it.
function caaDeposit(x,y,m,dx=0,dy=0){
  if(m<=0)return;
  if(stainMode==='polarized'&&(dx||dy))oFib=atan2(dx,-dy);
  oE=mix(oE,0.60+(secDetail?secDetail*(0.05*speck(x/4.6,y/4.6)+0.05*(vnoise(x/9,y/8,8853)-0.5)):0),m);oH=mix(oH,0.03,m);
  oAmy+=m*(1-oAmy);if(stainMode==='abeta')oMarker=mx(oMarker,m)
}
// ---- meninges ----
// As lmWall, with the wall thickened inwards.
function caaArtery(x,y,px,n,grade){
  const A=LM,art=A[n+10]===1,R=A[n+6],q=A[n+7],w0=A[n+11],sd=(A[n+1]*131+A[n+2]*17+(A[n]?7:0))|0,
    w=mn(0.60*R,w0*(grade===3?1.75:grade===2?1.36:1.1)+1.4*grade),dep=-lmG,rr=R+lmG,rad=rr*(0.5+0.5*q),lum=R-w,s=lmTh*R*q;
  if(rr<lum-1.6){
    gLab='Leptomeningeal '+(art?'artery':'vein')+' · lumen';
    if(art&&h2(sd,3,8665)>=0.5)oE+=0.035;else if(px<3&&lum<64)oR+=1.22*lmRed(x,y,px,n,w+0.6),oE+=0.14;else{const l=gLab;blood(x,y,px);if(gLab==='Blood')gLab=l.replace('lumen','blood')}
    return
  }
  const f=det(px,1.4,5.5),coat=mn(0.16*w+1.1,7),en=mn(2.3,1.2+0.11*w),mid=lum+en,mw=w-coat-en,z=(rr-mid)/mw;   // (z: 0 at the lumen, 1 at the adventitia)
  let E=art?0.77:0.52,H=0.045,m=0;
  if(rr<mid){ // the endothelium stays, even over severe amyloid
    E=0.46;H=mix(0.24,f?ringLoose(lmTh,rad,mx(4,Math.round(TAU*lum/25)),rr-lum-0.5*en+0.8,5.2,0.29*en+0.28,px,1.9,0.2,sd,0.62):0,f);gLab=CAL+'endothelium'
  }else if(dep<coat){
    E=0.44+0.2*det(px,2,8)*(vnoise(dep/2.1+2*vnoise(s/33,sd,8667),s/61,8668)-0.5);
    if(f&&coat>3)H+=f*ringLoose(lmTh,rad,mx(4,Math.round(TAU*R/50)),dep-coat*0.5,6.1,mn(1.2,coat*0.3),px,1.8,0.2,sd+5,0.42);
    gLab=CAL+'adventitia'
  }else{
    // Mild disease leaves the inner muscle. It is patchy round the wall.
    const patch=0.5+0.5*vnoise(cos(lmTh)*1.7+sd%53,sin(lmTh)*1.7+7,8854);
    m=grade===1?sstep(0.66-0.34*patch,0.80-0.34*patch,z)*sstep(0.40,0.62,patch+0.12):1;
    if(m<1&&art){
      const rows=mx(1,Math.round(mw/5.6)),lw=mw/rows,li=mn(rows-1,mx(0,floor((rr-mid)/lw))),at=mid+(li+0.5)*lw;
      E=0.77+0.19*det(px,1.4,6)*(vnoise((rr+1.4*sin(s/17))/2.7,s/37,8670)-0.5);
      H=0.045+mix(0.055,(f?ringLoose(lmTh,at*(0.5+0.5*q),mx(3,Math.round(TAU*at*(0.5+0.5*q)/27)),rr-at,7.0,mn(1.5,0.4*lw),px,1.75,0.3,sd+11*li+17,0.66):0)*(1-m),f)
    }
    gLab=CAL+(m>0.5?grade===3?'thickened, split wall':'amyloid in the wall':'surviving muscle');
    if(grade===3){ // the inner part comes away from the outer: a vessel within a vessel
      const on=sstep(0.30,0.52,vnoise(cos(lmTh)*1.2+sd%37,sin(lmTh)*1.2+3,8855)),gap=mn(0.30*mw,5.6)*on*(0.55+0.9*vnoise(cos(lmTh)*R/46+sd%31,sin(lmTh)*R/46,8856)),c=gap>0.4?line(abs(rr-mid-0.55*mw-2*sin(3*lmTh+sd)),gap*0.5,px):0;   // (the same after a full turn)
      if(c>0){E=mix(0.60,0.045,c);m=1-c;H*=1-c;if(c>0.5)gLab=CAL+'split in the wall';oE+=E*c;oH+=H*c;const e=oE,h=oH;oE=oH=0;caaDeposit(x,y,m,x-A[n+4],y-A[n+5]);oE+=e;oH+=h;return}
    }
  }
  oE+=E;oH+=H;
  if(m>0)caaDeposit(x,y,m,x-A[n+4],y-A[n+5])
}
// ---- cortex ----
// um from the normal wall of arteriole n to the end of its space, s um wide in Normal (see caaArteriole).
function caaSpace(n,s){
  const a=caaGrade(PV[n],PV[n+1],3+PV[n+2],true),grow=1.1+1.25*a;
  return a?grow+mx(0,s-grow*0.6)*(a===3?0.5:1)+(a===3?3.2:0):s
}
// As pvDraw. Amyloid thickens the wall outwards into the perivascular space, and in severe disease frays into the neuropil.
function caaArteriole(x,y,px,g,n,t,u,grade){
  const A=PV,r=A[n+9],grow=1.1+1.25*grade,sd=(A[n]*41+A[n+1]*7+A[n+2])|0,cut=A[n+4]===2,f=det(px,1.2,5),
    s=cut?atan2(u,t)*r:t+(u<0?0:5000),fray=grade===3?(3.2*sstep(0.42,0.9,vnoise(s/7.5,sd,8860))*vnoise(s/1.9,sd,8859)+1.1*(vnoise(s/23,sd,8858)-0.4))*secDetail:0,
    sp=mx(0,pvSpace(n,t,u)-grow*0.6)*(grade===3?0.5:1),deep=-g+grow,out=deep<4?deep+fray*(1-c01(deep/4)):deep,c=aa(out+sp,px);   // (only the outer edge frays)
  if(c<=0)return 0;
  const wall=mn(0.52*r,2.6+0.16*r+0.10*r*grade)+grow,lum=r+grow-wall,lab=gLab,am=oAmy,mk=oMarker;
  let E=0.03,H=0,R=0,m=0;
  gLab='Perivascular space';
  if(out>0){
    const v=aa(out,px);
    if(out>wall+0.5){
      gLab='Cortical arteriole · lumen';E=0.05;
      if(h2(sd,1,8727)<0.5){R=px>=3?0.62:1.2*pvRed(x,y,px,n,r-lum,mn(3.1,0.8*lum),0.86);E=0.12}
    }else{
      const z=out/wall;   // 0 outside, 1 at the lumen
      m=grade===1?sstep(0.62,0.42,z):sstep(1.0,0.90,z);
      E=mix(0.72,0.60,m);H=0.04;gLab=CAL+(m>0.5?'cortical arteriole':'arteriolar muscle');
      let h=0;
      if(f){
        if(cut)h=mx(ringLoose(atan2(u,t),lum*(0.5+0.5*A[n+10]),mx(3,Math.round(TAU*lum/19)),wall-out-0.7,4.6,1.05,px,1.95,0.18,sd,0.62),
          grade===1?ringLoose(atan2(u,t),r,mx(3,Math.round(TAU*r/24)),0.66*wall-out,5.2,1.1,px,1.8,0.28,sd+9,0.5):0);
        else{
          const k=floor(s/29),q=hi(k,sd,8729),mid=(k+0.5+0.4*(((q>>>8)&255)/256-0.5))*29,at=mid-(u<0?0:5000);
          if((q&255)<130&&mn(pvHalf(n,at-7.5),pvHalf(n,at+7.5))+grow>wall+0.6)h=nucl(s-mid,out-wall+0.6,5+2.4*(q>>>24)/256,1.05,1,0,px,1.95,0.18)}
      }
      H=mix(0.12*(1-m)+0.03,0.03+h,f);if(h>0.8)m=0
    }
    E=mix(0.03,E,v);H*=v;R*=v;m*=v
  }
  const k=c*det(px,9,PVX);
  oE=mix(oE,E,k);oH=mix(oH,H,k);oR=mix(oR,R,k);oY*=1-k;cxCov=mx(cxCov,k);
  oAmy=am;oMarker=mk*(1-k);
  if(m>0)caaDeposit(x,y,m*k,cut?x-A[n+5]:-A[n+8],cut?y-A[n+6]:A[n+7]);
  if(k<0.5)gLab=lab;
  return k
}
// Capillaries with a cuff of amyloid, in patches of the cortex. They are the capillaries that cortexG has just drawn.
function caaCapillary(x,y,px){
  const w=det(px,2,7);if(!w)return;
  voro(x,y,130,0.9,121);
  const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF;
  if(f>9||h2(i,j,122)>=0.4||h2(i,j,8861)>1.5*sstep(0.46,0.72,vnoise((x-dx)/900,(y-dy)/760,8862))||!cxClear(x-dx,y-dy,8))return;
  const a=atan2(dy,dx),spike=1.9*secDetail*sstep(0.35,0.8,vnoise(3.2*cos(a)+i,3.2*sin(a)+j,8863)),m=aa(6.4+spike-f,px)*aa(f-3.5,px)*w;
  if(m>0){caaDeposit(x,y,m,dx,dy);oR*=1-m;if(m>0.5)gLab=CAL+'capillary'}
}
// Old leaks: macrophages full of hemosiderin beside a severely affected arteriole.
function caaIron(x,y,px){
  const w=det(px,2,9);if(!w)return;
  const I=floor((x-95)/PVZ),J=floor((y-95)/PVZ),I1=floor((x+95)/PVZ),J1=floor((y+95)/PVZ);
  for(let j=J;j<=J1;j++)for(let i=I;i<=I1;i++){
    if(h2(i,j,8864)>0.42)continue;
    const n=pvStands(i,j,1),A=PV;
    if(n<0||A[n+4]!==2||A[n+13]!==1)continue;
    const X=A[n+5],Y=A[n+6],r=A[n+9];
    if(hyp(x-X,y-Y)>95)continue;
    voro(x,y,17,0.62,8865);
    const a=vI,b=vJ,dx=vDx,dy=vDy,d=hyp(x-dx-X,y-dy-Y);
    if(vF>8||d>80||h2(a,b,8866)>0.95*sstep(80,24,d)||d<r*A[pvSite(i,j,1)+10]+13||!cxClear(x-dx,y-dy,6.5))return;
    const c=foamCell(dx,dy,a,b,5.2+1.7*h2(a,b,8867),px,w,0.55+0.45*h2(a,b,8868),8869);
    if(c>0.5)gLab=CAL+'hemosiderin in a macrophage';
    return
  }
}
function caaSpot(X,Y,z){
  const dc=cerDepth(X/1000,Y/1000,S.cortex)*1000;
  return dc>70&&dc<2200&&z<0.16*(0.2+1.6*vnoise(X/1100,Y/900,8870))&&pvFind(X,Y)>50
}
function caaCortex(x,y,px,dc){
  if(gPl)return;
  if(px<20&&plaqueSpot(x,y,230,8871,caaSpot,95)){
    adRadius=dpR;adDense=false;
    const l=gLab;if(!stainMode||stainMode==='abeta')adPlaque(x,y,x-dpX,y-dpY,px,stainMode==='abeta',false);
    if(gLab!==l)gLab='Diffuse plaque'
  }
  caaCapillary(x,y,px);caaIron(x,y,px)
}
// ---- the hemorrhage ----
// Distances are counted in radii of an uneven oval. Tissue that lay within CAI of its middle is gone. The rest is pressed together out to CAO,
// where nothing moves.
const CAX=-34500,CAY=40500,CAA=11000,CAB=8700,CAI=0.60,CAO=2.05;
let caR=0,caT=0;
function caaOval(x,y){
  const u=x-CAX,v=y-CAY,a=u*0.94+v*0.34,b=v*0.94-u*0.34,t=atan2(b/CAB,a/CAA);
  caT=t;
  return caR=hyp(a/CAA,b/CAB)*(1+0.13*sin(2*t+0.8)+0.085*sin(3*t-1.1)+0.055*sin(5*t+2)+0.03*sin(8*t+0.4))
}
function caaBack(r){const q=(CAO-r)/(CAO-1);return r-(1-CAI)*q*q}   // where tissue now at r lay before
function addCaa(){
  // (only a frame for culling: the oval and all that it moves lie well inside the hemisphere)
  NEW(add('Cerebrum',mkShape(ellP(CAX/1000,CAY/1000,CAO*11.4,CAO*9.3,0.34),2,0.6),0,caaBleed,{path:'caa'}))
}
function caaEdge(x,y){return (1-caaOval(x,y))*CAB+190*(vnoise(x/900,y/800,8875)-0.5)+70*(vnoise(x/210,y/190,8876)-0.5)+18*(vnoise(x/46,y/43,8877)-0.5)}   // um inside the clot
function caaBleed(x,y,px,d,o){
  const r=caaOval(x,y),rim=-1000*sdf(S.cortex.sh,x/1000,y/1000);
  if(r>=CAO||rim<=0)return false;
  const edge=caaEdge(x,y);
  if(edge>0)return caaClot(x,y,px);
  // Nothing moves at the surface of the hemisphere.
  const k=1-(1-caaBack(mx(1,r))/mx(1,r))*sstep(0,5200,rim),X=CAX+(x-CAX)*k,Y=CAY+(y-CAY)*k;
  gOrg='Cerebrum';cerebrum(X,Y,px,0,S.cortex);
  // Beside the clot the tissue is swollen and pale, and red cells track into it.
  const near=sstep(-1500,-40,edge),dc=cerDepth(X/1000,Y/1000,S.cortex);
  if(dc<0){ // blood that has broken through into a sulcus
    const m=sstep(-2600,-300,edge)*(px<5?0:1);
    if(px<5){const s=strayRed(x,y,px,8878,(a,b)=>0.96*sstep(-2600,-300,(1-caaOval(a,b))*CAB))*(gLab==='Subarachnoid space'||gLab==='Arachnoid trabecula'?1:0);if(s>0){oR=mx(oR,1.1*s);if(s>0.4)gLab='Subarachnoid blood'}}
    else if(m&&oR<0.2){oR+=0.55*m;gLab='Subarachnoid blood'}
    return
  }
  if(!near)return;
  const v=vacuoles(x,y,px,0.75*near)*(1-c01(cxCov));
  oE=mix(oE*(1-0.10*near),0.055,v);oH*=1-v;
  if(px<5){
    const s=strayRed(x,y,px,8878,(a,b)=>{const e=(1-caaOval(a,b))*CAB;return 0.85*sstep(-420,-20,e)**2*sstep(0.25,0.7,vnoise(a/120,b/110,8879))});
    if(s>0){oR=mx(oR,1.05*s);oH*=1-0.8*s;if(s>0.5)gLab='Red cell in the tissue'}
  }else oR+=0.20*sstep(-420,-20,edge)**2;
  if(near>0.35&&(gLab.startsWith('Layer')||gLab.startsWith('White')))gLab=CAH+'compressed, swollen tissue'
}
function caaLay(X,Y){ // the layers follow the outline near the edge and lose their order farther in
  const e=caaEdge(X,Y);
  clS=0.8*X+0.6*Y;clT=e+520*sstep(300,2600,e)*(vnoise(X/1300,Y/1200,8881)-0.5);clP=0.30+0.20*sstep(900,60,e)-0.06*sstep(1500,4200,e);clE=e
}
function caaClot(x,y,px){
  gOrg='Cerebrum';
  clotTissue(x,y,px,caaLay,'Lobar hemorrhage');
  // The cells of a clot some days old lose their color unevenly.
  const pale=0.16*vnoise(x/1500,y/1400,8882);oR*=1-pale;oY+=0.05*(1-clW)
}
