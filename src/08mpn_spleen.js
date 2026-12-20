// In this section the upper pole can rise towards the diaphragm and
// the lower pole can follow the splenic flexure. Keep all four hilar
// branches and their sheaths. The two larger spleens share one shape
// and its capsule-dependent follicle cache, separate from those in Normal.
function addMpnSpleen(sheath){
  const sh=SP([[111.8,573],[117.8,566.7],[128,569.1],[137,577],[140.7,596],[141.3,622],
    [141.5,647],[141.1,663],[140.1,673],[138.3,675.7],[135.5,675.1],[132.6,672.4],[126,668.5],[117,663.2],
    [115.8,658],[118,649],[120.4,632],[119.6,614],[118.8,599],[114.7,586]],1.2,false,0.24),
    sizes=new Float64Array(3*128).fill(1e9);
  for(const path of ['pmf','cml'])NEW(add('Spleen',sh,0,spleen,{path,emh:true,sheath,sizes}))
}
// The enlarged capsule reaches the taper at the roots of the hilar
// branches. Let it meet the actual arterial and venous wall thickness.
function mpnSplenicSheath(x,y,art,vein){
  if(x>132000||y<611000||y>661000)return 1e9;
  const X=x/1000,Y=y/1000,
    a=sdf(art.sh,X,Y)*1000-(Y<640?mix(250,460,sstep(6.1,2.2,hyp(X-115,Y-640))):460),
    b=sdf(vein.sh,X,Y)*1000-mix(210,340,sstep(5.6,3.7,hyp(X-115.5,Y-651.8)));
  return mn(a,b)
}
// Preserve marginal-zone cells on the original lattice at the white
// pulp interface. Choose the side from the center of each profile.
function mpnSpMargin(dx,dy,x,y){
  return mx(LY.sleeve-hyp(LY.ax-dx,LY.ay-dy),LY.R*lyO(x,y)-hyp(LY.Lx-dx,LY.Ly-dy))> -73
}
function mpnSplenicPulp(x,y,px,o,channel,f,trv,dep,sh){
  const pmf=mpnMode==='pmf',w=det(px,1.35,5.4),
    den=px<460?(vnoise(x/242,y/242,8400)-0.5)*det(px,155,460):0,
    E=pmf?0.216:0.238,H=(pmf?0.199:0.221)+0.093*den-0.214*channel+
      (px>4&&px<390?0.16*sstep(4,8,px)*lowGrain(x,y):0),R=(pmf?0.228:0.225)-0.083*den+0.34*channel;
  gLab=mpnLabel+(px>=105?'enlarged spleen':pmf?'extramedullary hematopoiesis':'myeloid expansion');
  if(px>=20){oE+=E;oH+=H;oR+=R;return}
  const me=mpnSplenicMega(x,y,px,o,pmf)*det(px,5.4,20);
  if(me>0.5)gLab=mpnLabel+(pmf?'splenic megakaryocyte':'small splenic megakaryocyte');
  if(me>=1)return;
  const mE=oE,mH=oH,mCD=oMarker;
  if(!w){oE=mix(E,mE,me);oH=mix(H,mH,me);oR=R*(1-me);oMarker=mCD*me;return}
  oE=0.24-0.17*channel;oH=0;oMarker=0;
  const near=f> -120;
  if(near){
    LY.near=true;LY.tr=trv<0.02;LY.cap=dep<125;LY.sh=o.sh;LY.sheath=sh<180?o.sheath:null;
    LY.mOn=false;LY.gc=1e9;
    voro2(x,y,6.6,0.63,393);
    if(mpnSpMargin(vDx,vDy,x-vDx,y-vDy)){oH=spAt(x,y,vDx,vDy,vI,vJ,px);oR=lyR}
    if(vF2<4.4&&mpnSpMargin(wDx,wDy,x-wDx,y-wDy)){
      oH=mx(oH,spAt(x,y,wDx,wDy,wI,wJ,px));oR=mx(oR,lyR)
    }
  }
  voro2(x,y,9.05,0.65,8401);
  const bx=wDx,by=wDy,bi=wI,bj=wJ,bf=vF2;
  mpnSplenicCell(x,y,vDx,vDy,vI,vJ,vF,px,o,trv,dep,sh,near,pmf);
  if(bf<5.85)mpnSplenicCell(x,y,bx,by,bi,bj,bf,px,o,trv,dep,sh,near,pmf);
  const t=1-0.06*sstep(0.35,1.2,px)-0.085*sstep(1,2,px)-0.15*sstep(1.45,4.9,px);
  oE=mix(mix(E,oE,w),mE,me);
  oH=mix(mix(H,oH*t,w),mH,me);
  oR=mix(R,oR*t,w)*(1-me);
  oMarker=mCD*me
}
// A large intersinusoidal cell displaces nearby precursors. Test the
// radius at the center so the capsule and trabeculae do not bisect it.
let msDx=0,msDy=0,msR=0;
function mpnSplenicMega(x,y,px,o,pmf){
  const i=floor(x/233),j=floor(y/233),a=hi(i,j,8402);
  msR=0;
  if(h2(i,j,8403)>(pmf?0.84:0.46))return 0;
  const X=i*233+39+(a&65535)/65536*155,Y=j*233+39+(a>>>16)/65536*155,
    dx=x-X,dy=y-Y,r=(pmf?17:9)+h2(i,j,8404)*(pmf?9:4);
  if(abs(dx)>r+13||abs(dy)>r+13)return 0;
  if(sdf(o.sh,X/1000,Y/1000)*1000> -110-r*1.2||o.sheath(X,Y)<165+r*1.2||
     !spSpace(X/2600,Y/2600,r*1.2/2600))return 0;
  voro(X,Y,1350,0.85,164);
  if(h2(vI,vJ,165)<0.88){
    const size=spSize(vI,vJ,o);
    if(size&&vF<1.28*size+r*1.1+95)return 0
  }
  msDx=dx;msDy=dy;msR=r;
  if(hyp(dx,dy)>1.08*r+px)return 0;
  return mpnMega(x,y,px,dx,dy,r,hi(i,j,8405),mpnMode)
}
function mpnSplenicCell(x,y,dx,dy,i,j,d,px,o,trv,dep,sh,border,pmf){
  if(d>5.85||msR&&hyp(msDx-dx,msDy-dy)<msR+3.6)return;
  const X=x-dx,Y=y-dy;
  if(border&&mpnSpMargin(dx,dy,X,Y)||trv<0.023&&!spSpace(X/2600,Y/2600,5.9/2600)||
     dep<124&&sdf(o.sh,X/1000,Y/1000)>-0.116||sh<181&&o.sheath(X,Y)<171)return;
  const density=vnoise(X/242,Y/242,8400),t=h2(i,j,8406),near=abs(spFlow(X,Y)),step=h2(i,j,8407),ang=h2(i,j,8408)*TAU;
  if(near<7.4||t<(pmf?0.19:0.143)-0.14*density){
    const red=1.35*redFree(dx,dy,px,3.64,hi(i,j,8409));oR=mx(oR,red);
    if(red>0.63)gLab=mpnLabel+(near<7.4?'splenic sinus':'erythrocyte');
    return
  }
  const r=nucFit(i,j,9.05,0.65,8401,pmf?3.12:3.62),c=aa(r+1.46-d,px);
  if(near<9.6&&t>0.41){
    const gx=spFlow(X+2,Y)-spFlow(X-2,Y),gy=spFlow(X,Y+2)-spFlow(X,Y-2),l=hyp(gx,gy);
    if(l>0.5){
      oH=mx(oH,nucl(dx,dy,4.31,1.35,gy/l,-gx/l,px,1.98,0.47));
      if(nM>0.5)gLab=mpnLabel+'sinus lining';
      return
    }
  }
  if(t>(pmf?0.88:0.92)+0.08*density){
    oH=mx(oH,nucl(dx,dy,2.72,2.55,1,0,px,2.2,0.13));
    return
  }
  const nest=pmf&&vnoise(X/54,Y/54,8410)>0.56;
  if(t<(pmf?(nest?0.89:0.33):0.2)){
    const late=step<0.51,rn=late?mn(2.2,r):r;
    oE+=c*(late?0.41:0.13);
    oH=mx(oH,mx(c*(late?0.11:0.43),nucl(dx,dy,rn,rn,1,0,px,late?3.1:2.02,late?0.07:0.46)));
    if(c>0.5)gLab=mpnLabel+'splenic erythroblast'
  }else{
    oE+=c*(0.33+0.21*speck(x*1.6,y*1.6)*det(px,0.45,1.46));
    oH=mx(oH,mwGranulocyte(dx,dy,r,ang,step,px,c,1,c*0.11));
    if(c>0.5)gLab=mpnLabel+(step<0.31?'splenic myeloid precursor':step<0.61?'splenic metamyelocyte':step<0.82?'splenic band form':'splenic segmented granulocyte')
  }
}
