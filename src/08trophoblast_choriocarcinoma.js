// Gestational choriocarcinoma. Viable cords extend from the irregular
// advancing edge around blood lakes and ragged areas of infarction.
// Syncytial cells face the blood. The centre of each cord is solid
// mononuclear trophoblast, without villous stroma or fetal capillaries.
function choriocarcinoma(x,y,px,u,z,tm,clearance){
  const d=5470-hyp(0.603*u,z-4710);
  if(d< -2180)return false;
  const a=x+21396,b=y-851106,
    drift=vnoise(x/1380,y/1490,10010)-0.5,
    fingers=vnoise((0.83*x+0.55*y)/631,(0.55*x-0.83*y)/209,10011)-0.5,
    fine=vnoise(x/85,y/74,10012)-0.5,
    rough=d+1830*drift+1050*fingers+210*fine,
    // A little stroma still clings to some trapped gland profiles.
    gap=clearance-mx(0,31+88*fine+53*drift)*sstep(0,165,z),
    front=mn(gap,mx(rough,3500-abs(u)-mx(0,z-2650)));
  if(px<CELL_PX&&front> -190)cellEdge=true;   // (a cell of the muscle or stroma here may reach the tumor)
  if(front<=0)return false;
  const artery=SITE_ARTERIES[0],dx=x-artery[0],dy=y-artery[1];
  let tongue=0;
  if(abs(dx)<850&&abs(dy)<640){
    const jag=48*(vnoise(x/62,y/75,10024)-0.5);
    tongue=mx(0,jag+mx(106-hyp((dx-40)*0.79,dy+13),
      mn(dx-32,89+0.22*mn(280,dx)-hyp(mx(0,dx-597),dy-21-36*sin(dx/51)))));
    if(chorioArtery(x,y,px,dx,dy,jag,tongue,artery))return true
  }

  // In the outer muscle small tongues surround residual fascicles.
  // A much broader viable rim borders the haemorrhagic centre.
  const t=x+172*vnoise(x/369,y/311,10013)+29*vnoise(x/61,y/66,10014),
    v=y+137*vnoise(x/301,y/378,10015)+26*vnoise(y/55,x/71,10016),
    patch=vnoise(t/375,v/307,10017)-0.5,
    coarse=vnoise(t/1650,v/1180,10018)-0.5,
    loss=mn(front-112,2710*coarse+808*patch+152*fine+370*sstep(510,3490,d)
      -263+183*sstep(tm+480,tm-1460,z)-1800*sstep(1010,305,hyp(a,b)));
  if(loss>0&&!tongue){
    const debris=1270*(vnoise(t/875,v/682,10019)-0.5)+515*patch+136*fine;
    if(debris>0){
      geographicNecrosis(x,y,px,-mn(debris,loss),'Choriocarcinoma · necrosis');
      oR+=0.24*sstep(264,0,debris);
    }else chorioBlood(x,y,px);
    return true
  }
  // Branching trabeculae and anastomosing nests. Narrow spaces between
  // them carry maternal erythrocytes all the way to the syncytial rim.
  unitBorder(0.84*t+0.46*v,0.77*v-0.52*t,176,0.89,10021,39,1);
  const facing=vBS+102*(vnoise(x/273,y/218,10022)-0.5)+22*fine-11,
    cord=mn(-loss,mn(facing,front));
  if(cord<0&&!tongue){
    if(front<150&&z>tm-640)return false;
    chorioBlood(x,y,px);return true
  }
  chorioCells(x,y,px,mx(cord,tongue));
  return true
}
function chorioBlood(x,y,px){
  blood(x,y,px);
  const f=vnoise(x/237,y/158,10023);
  oR*=0.66+0.44*f;oE+=0.13*(1-f);
  if(gLab==='Blood')gLab='Choriocarcinoma · hemorrhage'
}

// A tongue of tumour breaks through one side of the same maternal
// vessel shown in EPS and PSTT. Trace it past the torn media into the
// lumen. On the opposite side the endothelium is still in place.
function chorioArtery(x,y,px,dx,dy,jag,tip,artery){
  const r=artery[2],s=artery[4],c=sqrt(1-s*s),a=artery[3]*(c*dx+s*dy),b=c*dy-s*dx,
    th=atan2(b,a),h=hyp(a,b)-r*(0.93+0.099*sin(3*th)+0.055*sin(7*th+artery[0])),
    wall=115-h+21*sin(th*5)+jag;
  if(wall<=0)return false;
  if(tip>0){
    chorioCells(x,y,px,tip);
    if(h>0&&h<89)gLab='Choriocarcinoma · vascular invasion'
  }else if(h<0){
    blood(x,y,px);if(gLab==='Blood')gLab='Maternal blood'
  }else if(h<2.4){
    vsEndothelium(th*r,h,px);gLab='Maternal endothelium'
  }else{
    smusL(th*r,h,px);gLab='Maternal artery · residual media'
  }
  return true
}

// One continuous deeply eosinophilic syncytium wraps variable numbers
// of individual, paler cells. Its many dark nuclei share cytoplasm and
// lack proliferative staining. hPL is patchy. β-hCG outlines the cords.
function chorioBendX(x,y){return 12*vnoise(x/57,y/48,10028)+0.62*speck(x/9,y/9)}
function chorioBendY(x,y){return 13*vnoise(x/53,y/61,10029)+0.69*speck(y/8,x/8)}
// Nuclei lie wholly on one side of the border between the two layers. chorioSide
// is the clearance at the point last drawn, negative in the syncytium. A nucleus
// next to a border moves off it, or draws in: (chX,chY) is its way in the lattice
// of its cells, chR its share of the full size. (A,B): the seed of its cell.
let chorioSide=0,chorioOwn=1,chX=0,chY=0,chR=1,chorioFits=null;
function chorioInside(x,y){chorioSide=0;mitosisRoom(x,y);return chorioSide*chorioOwn>0.35}
function chorioFit(i,j,sync,A,B,r,q,co,si,reach){
  if(!chorioFits)chorioFits=new Float64Array(2048*5).fill(NaN);
  const F=chorioFits,k=((i&31)+32*(j&31)+(sync?1024:0))*5;
  if(F[k]!==i||F[k+1]!==j){
    let X=A,Y=B;
    for(let n=0;n<10;n++){const p=A-chorioBendX(X,Y);Y=B-chorioBendY(X,Y);X=p}
    chorioOwn=sync?-1:1;
    fitInside(X,Y,r,q,sync?co:0.81*co+0.587*si,sync?si:0.81*si-0.587*co,
      (a,b)=>hyp(a-X,b-Y)<=1.05*reach+0.2&&chorioInside(a,b),2.4,0.6*r);
    F[k]=i;F[k+1]=j;F[k+2]=sync?fitX:0.81*fitX-0.587*fitY;F[k+3]=sync?fitY:0.587*fitX+0.81*fitY;F[k+4]=fitR/r
  }
  chX=F[k+2];chY=F[k+3];return chR=F[k+4]
}
function chorioCells(x,y,px,room){
  const patch=vnoise(x/71,y/87,10025),fold=vnoise(x/32,y/37,10026),
    rim=16+31*(patch-0.5)+17*(fold-0.5)-room,
    sync=rim>0,hcg=stainMode==='hcg',hpl=stainMode==='hpl',
    p63=stainMode==='p63',ki=stainMode==='ki67',
    w=det(px,1.1,sync?5.3:6),detail=detL(px,2,11),
    bound=mn(room,abs(rim)),edge=sstep(0,3.7,bound),
    reactive=hpl&&sync&&vnoise(x/91,y/68,10027)>0.69;
  // Effective absorbance of unresolved cells. Positive nuclear DAB
  // masks part of the hematoxylin counterstain.
  const diffuse=px>3&&px<96?0.103*sstep(3,10,px)*detL(px,16,96)*lowGrain(x,y):0,
    H=(sync?(hcg?0.55:0.434):ki?0.235:0.38)+diffuse,
    E=sync?0.714:0.333,M=sync?(hcg?0.761:reactive?0.51:0):ki?0.195:p63?0.011:hpl?0.026:0;
  gLab=sync?'Choriocarcinoma · syncytiotrophoblast':'Choriocarcinoma · cytotrophoblast';
  oH=H;oE=E+0.102*(patch-0.5);oMarker=M;
  mitRoom=sync?-1:bound;chorioSide=sync?-bound:bound;
  if(!detail)return;
  const tx=x+chorioBendX(x,y),ty=y+chorioBendY(x,y),
    size=sync?10.2:17.9,seed=sync?10030:10031;
  if(sync)voro(tx,ty,size,0.63,seed);
  else unitBorder(0.81*tx-0.587*ty,0.587*tx+0.81*ty,size,0.63,seed,4.43,1);
  const i=vI,j=vJ,cx=vDx,cy=vDy,far=vF,side=vBS,
    q=h2(i,j,10032),t=h2(i,j,10033),cycle=h2(i,j,10034),
    intermediate=!sync&&t<0.21,reach=cellInr(i,j,size,0.63,seed),
    grain=speck(x/4.1,y/4.1);
  let divides=!sync&&cycle<0.041&&t<0.96&&reach>4.6;
  if(divides){
    // Find the middle of the cell on the slide.
    const A=tx-0.81*cx-0.587*cy,B=ty+0.587*cx-0.81*cy;
    let X=x+A-tx,Y=y+B-ty;
    for(let n=0;n<6;n++){const p=A-chorioBendX(X,Y);Y=B-chorioBendY(X,Y);X=p}
    divides=mitosisFits(X,Y,-1-i-65536-131072*(j+65536),6)
  }
  const border=sync?bound:mn(bound,divides?sMin(side,mx(0.56*size,1.38*reach)-far,4):side),
    inter=sstep(0.8,-0.55,border),
    cyt=sync?0.779+0.19*(fold-0.5):intermediate?0.568+0.12*q:0.207+0.219*q;
  if(intermediate)gLab='Choriocarcinoma · intermediate trophoblast';
  oE+=detail*(cyt-E+0.14*grain+0.13*line(abs(border-0.93),0.49,px)-0.189*inter);
  if(!w)return;
  const ang=PI*h2(i,j,10035),co=cos(ang),si=sin(ang);
  let n=0,m=0,dot=0;
  if(t<(sync?0.87:0.96)&&bound>0){
    let r=mn(reach,sync?3.58+2.03*q:5.3+3.7*t),b=r*(sync?0.66+0.22*q:0.77+0.19*q),u=cx*co+cy*si,v=cy*co-cx*si;
    if(!divides&&px<CELL_PX){
      // The turn of the second lattice also lengthens it by a trace.
      const g=1/1.000669;
      if(chorioFit(i,j,sync,sync?tx-cx:tx-g*(0.81*cx+0.587*cy),sync?ty-cy:ty+g*(0.587*cx-0.81*cy),r,b/r,co,si,reach)){
        u-=chX*co+chY*si;v-=chY*co-chX*si;r*=chR;b*=chR
      }else r=0
    }
    if(!r);
    else if(divides){
      n=mitosis(u,v,mn(reach-0.5,5+1.7*t),h2(i,j,10038),px,q<0.33?3:2,border);
      m=nM;if(mitNear&&w>0.44)gLab='Choriocarcinoma · mitotic figure'
    }else{
      n=nucl(u+0.32*v*(q-0.5),v+0.39*sin(u*0.87+6*q),r,b,1,0,px,
        sync?2.81+0.63*t:2.09+0.51*q,sync?0.18:0.62+0.17*q);
      m=nM;
      if(!sync&&m&&px<1.72&&r>3.9){
        dot=m*det(px,0.52,1.72)*aa(0.83+0.55*t-hyp(u-0.33*r*(q-0.5),v+0.27*b),px);
        n+=1.61*dot
      }
    }
  }
  if(divides)oE*=mix(1,mitClear,w);
  else if(px>=CELL_PX){m*=edge;n*=edge}
  oH=mix(H,0.072+0.054*q+n*(1-0.18*sstep(0.59,1.79,px)),w)-(ki?0.18:0.074)*w*(1-w);
  oE+=w*(0.78*dot*edge-0.23*m);
  if(!sync&&(p63||ki)){
    const positive=ki?cycle<0.78:!intermediate&&h2(i,j,10036)<0.067;
    oMarker=mix(M,positive?0.96*m:0,w)
  }else if(hpl||hcg){
    const signal=sync?(hcg?0.949:reactive?0.68:0):hpl&&intermediate&&h2(i,j,10037)<0.23?0.59:0;
    oMarker=mix(M,signal*(1-m)*(0.95+0.098*grain)*(1-0.5*inter),w)
  }
}
