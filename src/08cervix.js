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
// The last normal cells retain the positions and flattening in
// squamous(). Keep their nuclei intact and let the two populations
// meet in the space between adjacent nuclei.
function cervicalShoulder(side,d,t,z,j){
  if(side>32)return 100;
  if(j-z<9)return cervicalSide(d+(floor(t/6.2)+0.5)*6.2-t,j-4.5)<0?-1:100;
  const q=1-z/j;
  voro(t,z+2.2*j*(1-q*q*q)/3,12.5,0.85,392);
  if(cervicalSide(d-vDx,z-vDy/(1+2.2*q*q))>=0)return 100;
  if(gP<2.5){sqJ=j;sqA=sstep(0,480,d);sqNucleus(t,j-z);sqJ=sqA=0}else sqU=sqV=0;
  return 1.4*(hyp(vDx-sqU,vDy-sqV)-4)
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
// Grade the cytology independently of the cell boundaries. A single
// population spans CIN1, with smaller cells close to the basal ridges.
// Space the seeds along each row according to depth, so changing cell
// width never shears the lining. Compress the superficial rows and
// increase their density laterally where normal maturation returns.
function cervicalCells(d,z,radius=false){
  const q=mx(0,1-z/240),deep=mx(0,z-135),scale=1+0.006*mn(113,deep),
    y=z-139.2*q*q*q+0.003*(deep*deep-mx(0,deep-113)**2),
    offset=0.00086*(mx(0,d-4860)**2-mx(0,670-d)**2),row=floor(y/17.6);
  let first=1e9,second=1e9,x1=0,y1=0,x2=0,y2=0,col1=0,row1=0;
  for(let j=row-1;j<=row+1;j++){
    const basal=sstep(130,280,(j+0.5)*17.6),step=17.6-7*basal,
      x=d+offset*(1-basal),col=floor(x/step);
    for(let i=col-1;i<=col+1;i++){
      const h=hi(i,j,12102),
        a=x-(i+0.16+0.68*(h&65535)/65536)*step,
        b=(y-(j+0.16+0.68*(h>>>16)/65536)*17.6)/scale,r=a*a+b*b;
      if(r<first){
        second=first;x2=x1;y2=y1;
        first=r;col1=i;row1=j;x1=a;y1=b
      }else if(r<second){second=r;x2=a;y2=b}
    }
  }
  // At a seed, the nearest border bisects the line to its nearest neighbour.
  if(radius)return 0.5*sqrt(second);
  vI=col1;vJ=row1;vDx=x1;vDy=y1;
  vF=sqrt(first);vBS=(second-first)/(2*hyp(x1-x2,y1-y2));
  return 1+1.74*q*q
}
// Undo the spacing at the seed once per cell. A halo, paired nuclei
// and their cuff belong to one whole cell, even in the curved shoulders.
const cervicalCell={i:-1,j:-1,d:0,z:0,fit:0};
function cervicalSeed(i,k){
  if(i===cervicalCell.i&&k===cervicalCell.j)return;
  cervicalCell.i=i;cervicalCell.j=k;
  const h=hi(i,k,12102),basal=sstep(130,280,(k+0.5)*17.6),
    x=(i+0.16+0.68*(h&65535)/65536)*(17.6-7*basal),
    y=(k+0.16+0.68*(h>>>16)/65536)*17.6,
    dx=x<670?x-670:x>4860?x-4860:0;
  cervicalCell.d=x-dx+2*dx/(1+sqrt(1+0.00344*(1-basal)*abs(dx)));
  // Invert the compressed depth with Newton steps.
  let z=mx(0,y);
  for(let n=0;n<4;n++){
    const q=mx(0,1-z/240),deep=mx(0,z-135);
    z+=(y-z+139.2*q*q*q-0.003*(deep*deep-mx(0,deep-113)**2))/(1+1.74*q*q+0.006*mn(113,deep))
  }
  cervicalCell.z=z;
  cervicalCell.fit=k<6?cellInr(i,k,17.6,0.68,12102):cervicalCells(cervicalCell.d,z,true)
}
function cervicalMaturation(e,d,z,j,px,side,edge){
  const w=det(px,1.3,6),flat=w||edge<100?cervicalCells(d,z):1;
  if(edge<100&&edge<1.1*(vF-1.8))return false;
  const third=z-0.66*j-17*squamousNoise(d/76,z/48),
    inside=sstep(0,218,side),crowd=sstep(-78,44,third),atypia=crowd*inside,
    upper=sstep(218,76,z)*inside,koil=upper*(0.11+0.64*vnoise(d/86,z/69,12101)),
    f=sstep(203,30,z),normalE=0.62-0.32*sstep(0.75,0.3,z/j);
  gLab=third>0?'CIN1 · lower third atypia':'CIN1 · maturing squamous cells';
  oH=mix(0.284,0.17+0.11*koil+0.326*crowd,inside);
  oE=mix(normalE-0.045,0.53-0.2*f-0.06*koil-0.18*crowd,inside);oY=0.035*atypia*(1-w);
  let nucleus=0,rim=0,space=0,clearing=1;
  if(w){
    cervicalSeed(vI,vJ);
    const i=vI,k=vJ,dx=vDx,dy=vDy,grain=speck(d/5,z/5),
      a=cervicalCell.d,b=cervicalCell.z,fit=cervicalCell.fit,
      clear=b>3&&(side>32||cervicalSide(a,b)>0)&&
        (j-z>40||cervicalBase(e.tK+e.tD*(1000*e.aJ-a),sstep(0,480,a))-b>5),
      halo=clear&&fit>5&&b<218&&h2(i,k,12103)<
        sstep(218,76,b)*(0.11+0.64*vnoise(a/86,b/69,12101))*sstep(35,218,cervicalSide(a,b)),
      pair=halo&&fit>6.7&&h2(i,k,12104)<0.21,
      r=mn(fit-0.25,halo?(pair?3.03:4.25+0.89*h2(i,k,12105)):3.4+0.54*(1-inside)*(1-crowd)+atypia*(0.23+0.96*h2(i,k,12105)));
    space=halo?aa(mn(vBS-1.55,fit+0.54-vF)+0.36*grain,px):0;
    let h=0;
    if(clear&&r>1.2){
      if(h2(i,k,12112)>0.983&&cervicalSide(a,b)>160&&
        b>0.7*cervicalBase(e.tK+e.tD*(1000*e.aJ-a),sstep(0,480,a))){
        const angle=PI*h2(i,k,12115),c=cos(angle),s=sin(angle);
        h=mitosis(dx*c+dy*s,dy*c-dx*s,mx(3.6,mn(fit-0.25,3.4+h2(i,k,12105))),h2(i,k,12116),px,2,vBS);
        nucleus=nM;clearing=mitClear;
        if(px<2&&vF<r)gLab='CIN1 · mitotic figure'
      }else{
        const angle=atypia*PI*h2(i,k,12114);
        h=nucl((pair?abs(dx)-3.32:dx)+0.51*grain,dy,r,(halo?0.83:0.78+0.08*atypia)*r*sqrt(flat),
          cos(angle),sin(angle),px,halo?2.65:1.74+0.17*inside+0.6*atypia,halo?0.22:0.47-0.2*atypia);
        nucleus=nM
      }
    }
    rim=line(vBS,0.46,px);
    oH=mix(oH,0.078+0.033*grain+h-0.052*space+0.083*atypia,w)-(0.062+0.11*atypia)*w*(1-w);
    oE=mix(oE,mix(mix(normalE,0.59-0.21*f-0.15*crowd,inside)+0.21*(h2(i,k,12106)-0.5)+0.12*grain+0.24*halo,0.043,space)-0.17*rim,w)*mix(1,clearing,w);
    if(halo)gLab=pair?'CIN1 · binucleated koilocyte':'CIN1 · koilocyte'
  }
  if(immuneStain){
    cervicalStain(gX,gY,px,true,upper,false,w,nucleus,rim,space);
    oMarker*=sstep(0,90,side)
  }
  return true
}
function cervicalClear(e,u,v,r,near){
  const X=(u-11000)/1000,Y=(883600-v)/1000,z=-1000*sdf(e.sh,X,Y);
  if(z<r)return false;
  if(near&&cervicalFront(u,v)>1.2*r)return true;
  if(z>=390)return false;
  const a=sarc(e.sh,X,Y),d=(e.aJ-a)*1000,j=cervicalBase(e.tK+e.tD*a*1000,sstep(0,480,d));
  return j-z>1.6*r&&cervicalSide(d,z)>0
}
// Cells divide below the flattened surface and away from the normal margin. Ask
// at the middle of the cell, so that no mitosis is cut.
function cervicalDividing(e,u,v){
  const X=(u-11000)/1000,Y=(883600-v)/1000,z=-1000*sdf(e.sh,X,Y);
  return z>18&&(z>=430||sstep(148+126*sstep(290,35,z),0,
    cervicalSide((e.aJ-sarc(e.sh,X,Y))*1000,z))<0.4)
}
function cervicalAtypia(e,u,v,px,invasive,near,margin,side,z,thickness,edge){
  const label=invasive?'Cervical SCC':pathOn('cin3')?'CIN3':'HSIL',
    w=det(px,1.05,5.5),tint=vnoise(u/52,v/61,12110)-0.5,
    mature=sstep(148+126*sstep(290,35,z),0,side),normalE=mature?0.62-0.32*sstep(0.75,0.3,z/thickness):0,
    pink=near?sstep(260,430,z)*sstep(8,74,margin):0;
  // Flatten the last superficial rows parallel to each local surface.
  if(w||edge<100){
    const q=mx(0,1-z/174),shift=67*q*q*q*mature;
    unitBorder(u+(u>0?shift:0),v-(u<0?shift:0),10.6,0.67,12111,1.8);
    if(edge<1.5*(vF-1.7))return false
  }
  gLab=label+(invasive?' · invasive nest':' · high-grade squamous dysplasia');
  oH=mix(0.564+0.13*tint-0.10*pink,0.284,mature);
  oE=mix(0.323-0.1*tint+0.168*pink,normalE-0.045,mature);oY=0.044*(1-w)*(1-mature);
  let nucleus=0,rim=0,clearing=1;
  if(w){
    const i=vI,j=vJ,dx=vDx,dy=vDy,fit=cellInr(i,j,10.6,0.67,12111),
      a=h2(i,j,12112),b=h2(i,j,12113),angle=mix(PI*h2(i,j,12114),u>0?PI/2:0,mature),
      r=mn(fit-0.16,mix(3.68+1.66*a,3,mature)),
      grain=speck(u/3.1,v/3.1);
    let h=0;
    const inside=z>14&&margin>36&&side>40,cycling=a>0.984&&fit>3.4;
    if(r>1.3&&vF<(cycling?1.14*fit:r)+px&&(inside||cervicalClear(e,u-dx,v-dy,r,near))){
      const divides=cycling&&cervicalDividing(e,u-dx,v-dy),
        turn=divides?PI*h2(i,j,12114):angle,c=cos(turn),s=sin(turn);
      if(divides){
        h=mitosis(dx*c+dy*s,dy*c-dx*s,mn(0.95*(fit-0.16),5),h2(i,j,12116),px,2,mn(vBS,margin));
        nucleus=nM;clearing=mitClear;
        if(px<2&&vF<r)gLab=label+' · mitotic figure'
      }else{
        h=nucl(dx+0.39*grain,dy,r,r*(0.67+0.32*b),c,s,px,mix(2.13+0.68*a,1.7,mature),0.19+0.37*b);
        nucleus=nM
      }
    }
    rim=line(vBS,0.39,px);
    oH=mix(oH,mix(0.18+0.065*grain+0.11*tint,0.08,mature)+h,w)-0.21*w*(1-w);
    oE=mix(oE,mix(0.435+0.22*pink,normalE,mature)+0.19*(a-0.5)+0.084*grain-0.11*nucleus-0.17*rim,w)*mix(1,clearing,w)
  }
  if(immuneStain){
    cervicalStain(gX,gY,px,false,0,invasive,w,nucleus,rim);
    oMarker*=sstep(12,65,side)
  }
  return true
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
    if(margin> -10&&px<CELL_PX)cellEdge=true;   // (no cell of the stroma is cut by the basal cells)
    // The response to the infiltrating tongues dies away into the same
    // papillae and cervical collagen seen in the intraepithelial cases.
    if(front<=-148||z<220)return false;
    const k=sstep(-148,-52,front)*sstep(220,308,z);
    sccStroma(u,v,px,-margin,cervicalFront);
    if(k<1){
      const h=oH,b=oE,l=gLab;
      oH=oE=0;
      if(z>=430||!cervicalLip(e,e.aJ-d/1000,z,x,y,px))uterineStroma(x,y,px,0,true);
      oH=mix(oH,h,k);oE=mix(oE,b,k);if(k>0.5)gLab=l
    }
    return true
  }
  const invasive=base<=0,low=pathOn('cin1'),side=invasive?999:cervicalSide(d,z);
  if(side< -32)return false;
  const edge=cervicalShoulder(side,d,t,z,j);
  if(edge<0)return false;
  return low?cervicalMaturation(e,d,z,j,px,side,edge):cervicalAtypia(e,u,v,px,invasive,near,margin,side,z,j,edge)
}
