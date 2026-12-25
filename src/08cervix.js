// Anterior lip. The two intraepithelial lesions share the native basal
// contour. d runs from the squamocolumnar junction towards the fornix.
// The deeper nests use slide coordinates so the bend at the os cannot
// stretch a cell or turn the tip of an invading cord back on itself.
const cervicalSCC={path:'cervixscc'};
function cervicalNests(){
  if(!cervicalSCC.grid){
    cervicalSCC.grid=sccNestGrid([
      [-984,286,74,-952,456,42,-997,550,59],
      [-731,269,96,-691,487,87,-742,596,47,-664,686,35],
      [-660,475,42,-520,513,64,-488,618,32],
      [-344,211,87,-278,380,57,-332,595,115,-233,756,58],
      [-322,569,63,-144,496,46,-61,587,77,-110,731,78],
      [98,215,111,169,450,104,320,582,65,288,695,89,395,863,48],
      [186,416,53,50,441,56],[272,682,52,93,797,43],
      [453,165,65,491,360,44,440,456,57],[507,338,28,617,402,23],
      [772,162,124,687,350,63,765,502,97,653,612,52],
      [945,190,54,888,329,24],
      [-906,695,36,-850,785,60,-756,804,32],[-572,742,27,-530,810,34],
      [-450,723,28],[-402,821,52,-310,956,68,-205,941,41],
      [-711,976,37,-680,1059,24],[-551,1030,23],
      [-194,854,31],[-31,862,48,39,996,64,140,1046,37],
      [512,566,46,549,717,38],[673,762,25,735,694,33],
      [901,605,44,965,451,38],[190,897,36,262,939,19],
      [-421,1048,22],[-277,1148,38,-128,1058,24],[-67,1198,23],
      [232,1219,27,259,1119,41],[398,1065,19],[-172,1303,17]
    ],-1300,1300,1550,5);
    retainFields(cervicalSCC,'grid')
  }
}
function cervicalFront(u,v){
  const a=u+50*squamousNoise(u/115,v/93)+11*squamousNoise(u/34,v/32),
    b=v+41*squamousNoise(u/127,v/135)+10*squamousNoise(u/31,v/24);
  const d=-sdf(cervicalSCC.grid,a,b);
  if(abs(d)>10)return d;
  const r=voro(u,v,10.6,0.67,12111);
  return d+sstep(10,3,abs(d))*0.64*(4.5-mn(9,r))
}
// Preserve normal cells at both ends, including the last flattened
// cells near the surface. The lateral extent varies through the layers.
function cervicalSide(d,z){
  return mn(d-394-0.18*(260-z)+27*sin(z/52),5170-d-0.32*(330-z)+21*sin(z/39))+
    27*squamousNoise(d/53,z/43)
}
function cervicalShoulder(d,z,t,j){
  if(j-z<9)return cervicalSide(d+(floor(t/6.2)+0.5)*6.2-t,j-4.5);
  const q=1-z/j;
  voro(t,z+2.2*j*(1-q*q*q)/3,12.5,0.85,392);
  return cervicalSide(d-vDx,z-vDy/(1+2.2*q*q))
}
// Brown DAB on a blue counterstain. The productive low-grade example
// has focal p16 and clusters of RNA signal in maturing squamous cells.
// In HSIL and its invasive counterpart the RNA dots are more dispersed.
function cervicalStain(x,y,px,low,upper,invasive,w,nucleus,rim,space=0){
  if(stainMode!=='p16'&&stainMode!=='hpv-hr')return;
  // Whole cells take up p16. In a koilocyte the clear space separates
  // the stained nucleus from the cytoplasmic rim.
  const patch=vnoise(x/78,y/66,12121),p16=stainMode==='p16';
  if(p16){
    const block=invasive?0.87:0.76,load=low?sstep(0.48,0.83,patch):1;
    const mean=low?0.33*load*load:block*(invasive?0.84:0.87)+0.13*(patch-0.5);
    if(!w){oMarker=mean;return}
    const z=h2(vI,vJ,12122),uptake=low?sstep(-0.2,0.2,0.52*load-z)*(0.24+0.46*load)*load:
      block+0.17*(patch-0.5)+0.27*(z-0.5);
    oMarker=mix(mean,c01(uptake*(0.85+0.36*nucleus-0.34*rim-0.81*space*(1-nucleus))),w);
    return
  }
  const mixRNA=low?0.08+0.92*upper:1,load=mixRNA*(0.37+0.93*patch),
    mean=load*(low?0.12:invasive?0.125:0.105),dots=det(px,0.48,2.6);
  if(!w){oMarker=mean;return}
  const cell=h2(vI,vJ,12123),avid=sstep(0.18,0.9,cell+load-0.66),
    diffuse=low?0.96*avid*nucleus:0,
    density=(0.016+0.19*avid)*load*(1-rim)*(0.52+0.73*nucleus)*(1-space*(1-nucleus));
  let signal=density;
  if(dots){
    const r=voro(x,y,2.32,0.98,12124),z=h2(vI,vJ,12125);
    signal=mix(density,z<density*3.6?aa(0.52+0.33*h2(vI,vJ,12126)-r,px):0,dots)
  }
  oMarker=mix(mean,mx(signal,diffuse),w)
}
function cervicalThird(d,z,j){return 0.66*j+17*squamousNoise(d/76,z/48)-z}
// Test a nucleus at its centre against the surface, the curved base,
// the lateral margin and, in CIN1, the transition to maturing cells.
function cervicalClear(e,u,v,r,low,near){
  const X=(u-11000)/1000,Y=(883600-v)/1000,z=-1000*sdf(e.sh,X,Y);
  if(z<r)return false;
  if(near&&cervicalFront(u,v)>1.2*r)return true;
  if(z>=390)return false;
  const a=sarc(e.sh,X,Y),d=(e.aJ-a)*1000,j=cervicalBase(e.tK+e.tD*a*1000,sstep(0,480,d));
  return j-z>1.6*r&&cervicalSide(d,z)>r+7&&(!low||cervicalThird(d,z,j)< -1.4*r)
}
// In CIN1 the lower third is crowded. Above it the cells spread out
// parallel to the lumen and some retain a vacuole with a dense pink cuff.
function cervicalMaturation(e,d,z,px,side,third){
  const f=sstep(203,30,z),w=det(px,1.3,6),upper=sstep(215,72,z),
    patch=vnoise(d/86,z/69,12101),koil=upper*(0.11+0.64*patch)*sstep(0,145,side);
  gLab='CIN1 · maturing squamous cells';
  const transition=sstep(53,0,third),shoulder=sstep(178,0,side);
  oH=0.157+0.11*koil+0.13*transition+0.08*shoulder;
  oE=0.53-0.2*f-0.06*koil-0.085*transition;oY=0.018*(1-w);
  let nucleus=0,rim=0,space=0;
  if(w){
    const q=mx(0,1-z/240),flat=1+1.74*q*q;
    unitBorder(d,z-139.2*q*q*q,17.6,0.68,12102,2);
    const i=vI,j=vJ,dx=vDx,dy=vDy,fit=cellInr(i,j,17.6,0.68,12102),
      a=d-dx,b=z-dy/flat,dice=h2(i,j,12103),grain=speck(d/5,z/5),
      clear=b>4&&cervicalSide(a,b)>11&&
        cervicalThird(a,b,cervicalBase(e.tK+e.tD*(1000*e.aJ-a),sstep(0,480,a)))>6,
      halo=clear&&fit>5&&dice<sstep(215,72,b)*(0.11+0.64*vnoise(a/86,b/69,12101))*sstep(0,145,cervicalSide(a,b)),
      pair=halo&&fit>6.7&&h2(i,j,12104)<0.21,
      r=mn(fit-0.25,halo?(pair?3.03:4.25+0.89*h2(i,j,12105)):3.2+transition);
    space=halo?aa(mn(vBS-1.55,fit+0.54-vF)+0.36*grain,px):0;
    let h=0;
    if(clear&&r>1.2){
      h=nucl((pair?abs(dx)-3.32:dx)+0.51*grain,dy,r,(halo?0.83:0.75)*r*sqrt(flat),1,0,px,halo?2.65:1.86,halo?0.22:0.45);
      nucleus=nM
    }
    rim=line(vBS,0.46,px);
    oH=mix(oH,0.078+0.033*grain+h-0.052*space,w)-0.062*w*(1-w);
    oE=mix(oE,mix(0.59-0.21*f+0.21*(h2(i,j,12106)-0.5)+0.12*grain+0.24*halo,0.043,space)-0.17*rim,w);
    if(halo)gLab=pair?'CIN1 · binucleated koilocyte':'CIN1 · koilocyte'
  }
  // Pale superficial cells at the shoulders merge with the mature
  // glycogenated lining. Basal crowding persists further to either side.
  oE=mix(oE,0.3+0.27*sstep(105,238,z),0.7*shoulder);
  oH+=w*0.06*transition;
  if(immuneStain)cervicalStain(gX,gY,px,true,upper,false,w,nucleus,rim,space)
}
function cervicalAtypia(e,u,v,px,low,invasive,near,margin,side,z,third){
  const label=low?'CIN1':invasive?'Cervical SCC':pathOn('cin3')?'CIN3':'HSIL',
    w=det(px,1.05,5.5),tint=vnoise(u/52,v/61,12110)-0.5,
    mature=mx(sstep(150,0,side)*sstep(310,45,z),low?0.8*sstep(-52,0,third):0),pink=near?sstep(260,430,z)*sstep(8,74,margin):0;
  gLab=label+(low?' · lower third atypia':invasive?' · invasive nest':' · high-grade squamous dysplasia');
  oH=0.564+0.13*tint-0.22*mature-0.10*pink;oE=0.323-0.1*tint+0.168*pink;oY=0.044*(1-w);
  let nucleus=0,rim=0;
  if(w){
    unitBorder(u,v,10.6,0.67,12111,1.8);
    const i=vI,j=vJ,dx=vDx,dy=vDy,fit=cellInr(i,j,10.6,0.67,12111),
      a=h2(i,j,12112),b=h2(i,j,12113),angle=PI*h2(i,j,12114),
      r=mn(fit-0.16,3.68+1.66*a-0.66*mature),
      grain=speck(u/3.1,v/3.1);
    let h=0;
    const inside=z>14&&margin>36&&side>40&&!low;
    if(r>1.3&&vF<r+px&&(inside||cervicalClear(e,u-dx,v-dy,r,low,near))){
      const c=cos(angle),s=sin(angle);
      if(a>0.984&&r>3.2&&z>18){
        const p=(dx*c+dy*s)/r,q=(dy*c-dx*s)/r;
        nucleus=aa(r*(0.28-hyp(abs(p)-0.46+0.26*q*q,0.39*q)+0.14*grain),px);
        h=3.35*nucleus;
        if(px<2&&vF<r)gLab=label+' · mitotic figure'
      }else{
        h=nucl(dx+0.39*grain,dy,r,r*(0.67+0.32*b),c,s,px,2.13+0.68*a,0.19+0.37*b);
        nucleus=nM
      }
    }
    rim=line(vBS,0.39,px);
    oH=mix(oH,0.18+0.065*grain+0.11*tint+h-0.07*mature,w)-0.21*w*(1-w);
    oE=mix(oE,0.435+0.22*pink+0.19*(a-0.5)+0.084*grain-0.11*nucleus-0.17*rim,w)
  }
  if(immuneStain)cervicalStain(gX,gY,px,low,0,invasive,w,nucleus,rim)
}
function cervicalNeoplasia(e,z,x,y,px){
  const u=x+11000,v=883600-y,near=pathOn('cervixscc')&&abs(u)<1300&&v>0&&v<1550;
  if(z>430&&!near)return false;
  const d=z<430?(e.aJ-sarc(e.sh,x/1000,y/1000))*1000:0,
    t=e.tK+e.tD*(e.aJ*1000-d),j=d>300&&d<5300?cervicalBase(t,sstep(0,480,d)):0,
    base=j-z;
  let front=-169;
  if(near){
    cervicalNests();
    front=cervicalFront(u,v)
  }
  const margin=near?sMax(base,front,35):base;
  if(margin<=0){
    // The response to the infiltrating tongues dies away into the same
    // papillae and cervical collagen seen in the intraepithelial cases.
    if(front<=-148||z<220)return false;
    const k=sstep(-148,-52,front)*sstep(220,308,z);
    sccStroma(u,v,px,-margin,cervicalFront);
    if(k<1){
      const h=oH,b=oE,l=gLab;
      oH=oE=0;
      if(z>=430||!cervicalLip(e,e.aJ-d/1000,z,x,y,px))uterineStroma(x,y,px,false,true);
      oH=mix(oH,h,k);oE=mix(oE,b,k);if(k>0.5)gLab=l
    }
    return true
  }
  const invasive=base<=0,low=pathOn('cin1'),side=invasive?999:cervicalSide(d,z);
  if(side< -30||side<35&&cervicalShoulder(d,z,t,j)<0)return false;
  const third=low?cervicalThird(d,z,j):0;
  if(third>0)cervicalMaturation(e,d,z,px,side,third);
  else cervicalAtypia(e,u,v,px,low,invasive,near,margin,side,z,third);
  return true
}
