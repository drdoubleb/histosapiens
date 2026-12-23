// Two separate keratoacanthomas on the shoulders, in µm along the skin
// and below the old surface. The lip curls *back* over the plug. The
// free surface and the pushing base each need their own folded outline.
const KA_SKIN=[
  {x0:123,x1:132,y0:292,y1:298,origin:399420,radius:3010,relief:kaRelief,wall:kaWall,
   cysts:[[-1340,381,68],[-693,779,48],[128,866,84],[1040,560,29],[1160,481,41],[1565,-142,58]]},
  {x0:-143,x1:-136,y0:295,y1:299,origin:7689700,radius:2260,relief:kaRelief,wall:kaWall,late:true,cysts:[]}
];
function kaContours(o){
  const r=o.radius;
  function contour(row,h){
    const pts=crSpline([[-r-400,h],[-r,h],...row,[r,h],[r+400,h]],false,19);
    pts.push(r+400,2180,-r-400,2180);
    return mkShape(pts,375,15)
  }
  o.cup=contour(o.late?[
    [-1910,-83],[-1550,-378],[-1305,-430],[-1170,-367],[-1238,-176],[-1127,68],
    [-891,162],[-740,328],[-570,354],[-410,342],[-140,490],[233,413],[493,457],
    [694,272],[955,209],[1100,86],[1180,-80],[1130,-313],[1207,-394],[1405,-410],[1780,-146],[2060,-56]
  ]:[
    [-2640,-74],[-2257,-391],[-1980,-895],[-1570,-1264],[-1244,-1380],[-924,-1370],
    [-794,-1250],[-960,-1164],[-1148,-951],[-1194,-606],[-1120,-379],[-1181,-158],
    [-1050,128],[-876,81],[-845,316],[-678,418],[-492,270],[-333,385],[-312,562],
    [-203,636],[28,444],[248,474],[335,618],[477,555],[514,353],[709,197],[876,302],
    [1021,91],[1000,-106],[1160,-179],[1115,-386],[1210,-628],[1050,-968],[830,-1208],
    [883,-1309],[1200,-1339],[1659,-1163],[1983,-789],[2242,-421],[2467,-188],[2760,-29]
  ],0);
  o.base=contour(o.late?[
    [-1925,83],[-1710,-49],[-1612,139],[-1488,118],[-1415,406],[-1326,519],[-1155,356],
    [-1001,512],[-921,385],[-797,567],[-569,615],[-492,529],[-327,728],[-96,660],
    [14,578],[286,627],[348,738],[508,691],[668,478],[813,578],[971,597],
    [1084,337],[1292,481],[1416,290],[1402,49],[1588,213],[1733,61],[1950,125]
  ]:[
    [-2697,110],[-2478,254],[-2290,81],[-2231,403],[-2100,570],[-1975,263],
    [-1794,772],[-1531,1049],[-1363,998],[-1215,695],[-1142,1046],[-924,1251],[-665,1195],
    [-530,831],[-407,1225],[-235,1380],[118,1311],[249,1191],[391,908],
    [515,1150],[807,1146],[946,765],[1098,944],[1362,804],[1530,597],[1551,326],
    [1626,600],[1873,641],[2034,434],[2028,147],[2216,300],[2408,104],[2609,175]
  ],87);
  o.edge=(u,d)=>mn(kaSurface(o,u,d)-kaCap(o,u),kaBase(o,u,d));
  o.flatEdge=(u,d)=>mn(kaSurface(o,u,d)-kaCap(o,u)+26,kaBase(o,u,d))
}
// The silhouette must be identical even in a cold overview tile, before
// the fine detail texture is available.
function kaNoise(u,d){return 2*vnoise(u,d,9486)-1}
function kaCap(o,u){
  const a=abs(u),h=35+11*kaNoise(u/99,0);
  if(a<o.radius-810)return h;
  skinProfile(o.origin+u,296,0,false,1);
  return mix(skSC,h,sstep(o.radius,o.radius-810,a))
}
function kaSurface(o,u,d){
  return -sdf(o.cup,u,d)+sstep(o.radius,o.radius-260,abs(u))*(17*kaNoise(u/105,d/78)+5*kaNoise(u/26,d/40))
}
function kaBase(o,u,d){
  const k=sstep(o.radius,o.radius-355,abs(u)),
    depth=sdf(o.base,u,d)+28*kaNoise(u/78,d/89)+9*kaNoise(u/29,d/20);
  // The outermost cells bulge a little between the collagen fibres.
  const b=abs(depth)<14?depth+k*sstep(14,3,abs(depth))*(6.6-mn(13,voro(u,d,17.8,0.81,9412)))*0.65:depth;
  if(k===1)return b;
  // Join the outermost lobules back into the native rete ridges.
  const j=skinProfile(o.origin+u,296,0,false,1);
  return mix((j-kaSurface(o,u,d))/hyp(1,skSlope),b,k)
}
function kaRelief(X,Y,dB){
  const d=-1000*dB;
  if(d>1700||d< -1720)return null;
  const u=1000*sarc(S.body,X,Y)-this.origin,a=abs(u);
  if(a>this.radius)return null;
  if(!this.cup)kaContours(this);
  // kaWall reads the same local coordinates and depth into the cup.
  this.u=u;this.d=d;this.h=kaSurface(this,u,d);
  let h=this.h;
  if(a<1450){
    // A full plug in the mature lesion, just a little adherent keratin
    // in the broad, partly empty crater of the involuting example.
    const top=this.late?202-0.000207*u*u+250*sstep(940,1290,a):
      -1546+532*sstep(798,1220,a)+59*sin(u/86)+42*sin(u/45);
    h=mx(h,d-top+47*kaNoise(u/65,d/81)+13*kaNoise(u/16,d/18))
  }
  return -h/1000
}
// Compact, anucleate sheets. Bundles buckle together, then peel apart
// along short, ragged clefts. Both axes break up the sheets so that the
// lamellae can curve from the floor straight up the sides of the cup.
function kaSheets(u,d,t,px,loose){
  if(px>=32){oE=0.81-0.1*loose;oH=0.046;return}
  const z=t+loose*(26*kaNoise(u/76,d/83)+9*kaNoise(d/29,u/34))+
      1.7*kaNoise(u/12,d/13)+0.48*speck(d/6,u/5),
    bank=kaNoise(u/182+z/41,d/196-z/29),
    open=kaNoise(d/91-z/16,u/98+z/19)+0.42*bank+0.26*speck(u/39,d/38+z/7);
  let eos=0.857+0.25*bank-0.16*open-0.05*loose,split=sstep(0.57,0.84,open)*loose;
  if(px<7){
    const w=det(px,0.8,7),
      bend=z+2.6*speck(u/24+z/16,d/36)+0.56*speck(d/9-z/8,u/11),
      flakes=speck(d/28+bend/5.8,u/47-bend/6.4),
      seam=speck(u/29+bend/4.3,d/21-bend/4.1)+0.38*flakes,
      sharp=speck(d/17-bend/2.1,u/14+bend/2.7);
    split=mx(split,w*sstep(0.49,0.79,seam+0.39*sharp)*loose);
    eos+=w*(0.093+0.05*loose+0.25*flakes-0.16*seam+0.254*sharp+
      0.18*det(px,0.4,2.9)*speck(u/8+bend/1.14,d/13-bend/1.6))
  }
  const balance=det(px,8,32);
  oE=mix(0.81-0.1*loose,mx(0.04,eos)*(1-0.94*split),balance);
  oH=mix(0.046,(0.046+0.027*bank)*(1-0.84*split),balance)
}
function kaPlug(u,d,m,px){
  // Fresh compact keratin drapes the living surface. Looser layers in
  // the centre span the cup and no longer follow every epithelial fold.
  const k=sstep(-181,-231,m+41*kaNoise(u/119,d/122)),loose=sstep(-7,-86,m);
  if(k<1)kaSheets(u,d,m,px,loose);
  if(k){
    const E=oE,H=oH;
    kaSheets(u,d,d+0.00042*u*u+84*kaNoise(u/213,d/247),px,1);
    oE=mix(E,oE,k);oH=mix(H,oH,k)
  }
  if(m> -26){
    const rim=sstep(-23,-1,m+3*kaNoise(d/16,u/15));
    oE=mix(oE,1.18,rim);oH=mix(oH,0.11,rim)
  }
}
// The last spinous cells sit in the same lattice as normal epidermis.
// Count them from their centres across the sloping lip of the tumour.
function kaShoulder(o,x,y,px,u,m,b,side){
  const s=o.origin+u,j=skinProfile(s,296,0,false,1),n=hyp(1,skSlope),
    spin=m*(j-skSC)/(m+b*n),dep=skSC+spin,r=(j-dep)/n,
    reach=135-0.47*m+17*kaNoise(u/50,m/34);
  if(r<8.5){
    if(side>reach+42*h2(floor(skRow),skSide,9519))return false
  }else{
    voro(s,spin+24*spin/(24+spin),11.5,0.78,214);
    if(side+(u<0?-vDx:vDx)>reach)return false
  }
  skJz=1;skin(x,y,px,dep,x/1000,y/1000,0,S.body,2300);skJz=0;
  const k=sstep(38,167,side);
  oE*=1-0.23*k;oH*=1-0.17*k;
  return true
}
// Flatten the last few layers against the curved sides and floor of the
// crater. Compress the whole cell lattice along the local normal.
function kaLining(o,u,d,px,m,b,side,w){
  const space=sstep(5,84,b)*sstep(146,370,side),taper=sstep(80,0,m)*space;
  let a=u,c=d;
  if(taper&&px<6){
    const dx=kaSurface(o,u+23,d)-kaSurface(o,u-23,d),
      dy=kaSurface(o,u,d+23)-kaSurface(o,u,d-23),
      shift=26*(1-m/80)*(1-m/80)*space/mx(21,hyp(dx,dy));
    a-=shift*dx;c-=shift*dy
  }
  sccCells(a,c,px,mn(m,b),taper?o.flatEdge:o.edge,o.cysts,
    b<62?'Keratoacanthoma · lobular edge':'Keratoacanthoma · glassy keratinocytes',2);
  if(gLab==='Squamous cell carcinoma · keratin pearl'){gLab='Keratoacanthoma · keratin cyst';return}
  const rim=sstep(304,83,side);
  oE+=0.14*rim+0.22*taper;
  oH+=0.036*rim;
  if(m<27){
    const q=m+2.7*kaNoise(u/17,d/18),k=sstep(15,1,q),
      gran=sstep(24,8,q)*sstep(1,6,q)*(0.63+0.37*kaNoise(u/55,d/51));
    oH+=gran*(px>=2.6?0.235:0.235+det(px,0.4,2.6)*(1.1*sstep(0.18,0.58,speck(u*1.2,d*1.2))-0.132));
    oH=mix(oH,0.11*w,k);oE=mix(oE,mix(0.32,1.18,w),k)
  }
}
function kaWall(x,y,px,dB,o){
  gOrg='Skin';
  const X=x/1000,Y=y/1000,u=o.u,d=o.d,h=o.h,m=h-kaCap(o,u),r=abs(u);
  // The surrounding epidermis rides up the shoulders. It retains its
  // granular layer until just beyond the first broad rete ridge.
  const w=sstep(o.radius-74,o.radius-212,r+0.49*(39-m)+10*kaNoise(d/42,u/19));
  const side=o.radius-r;
  if(side<35||m<=0&&!w){
    skJz=1;skin(x,y,px,d>280?d:mx(0,h),X,Y,0,S.body,2300);skJz=0;return
  }
  if(m<=0){
    kaPlug(u,d,m,px);
    if(w<1){
      const E=oE;
      oE=0;cornified(o.origin+u,h,0,px);oE=mix(oE,E,w);oH*=w
    }
    gLab=h<0?'Keratoacanthoma · keratin plug':'Keratoacanthoma · compact keratin';return
  }
  const b=kaBase(o,u,d);
  if(b>0){
    if(side<215&&kaShoulder(o,x,y,px,u,m,b,side))return;
    kaLining(o,u,d,px,m,b,side,w);
    return
  }
  // The active lesion displaces the follicles. The flatter second
  // lesion has superficial fibrosis beneath the remaining lobules.
  const blend=sstep(o.radius,o.radius-340,r)*sstep(-235,-117,b);
  if(blend){
    sccStroma(u,d,px,-b,o.edge,false);
    gLab=gLab==='Squamous cell carcinoma · stromal lymphocyte'?'Keratoacanthoma · lymphocyte':'Keratoacanthoma · inflamed stroma';
    if(blend===1)return
  }
  const H=oH,E=oE,name=gLab;
  oH=0;oE=0;
  const clear=mx(sstep(316,115,d),o.late?0:sstep(2750,2310,r)*sstep(1020,760,d))*sstep(35,280,side);
  if(clear){
    // Keep native appendages and capillary loops out of the collar.
    fibro(x,y,px,0.46+0.28*sstep(125,350,d),219);
    gLab=d<210?'Papillary dermis':'Reticular dermis'
  }
  if(clear<1){
    const h0=oH,e0=oE,lab=gLab,dep=d<145?mx(h,skinProfile(o.origin+u,Y,0,false,1)+1):d;
    oH=oE=0;skJz=1;skin(x,y,px,dep,X,Y,0,S.body,2300);skJz=0;
    oH=mix(oH,h0,clear);oE=mix(oE,e0,clear);oR*=1-clear;oY*=1-clear;
    if(clear>0.5)gLab=lab
  }
  if(o.late){
    const f=sstep(1,0.48,hyp(u/2070,(d-340)/975)+0.15*kaNoise(u/270,d/336));
    if(f){
      const h0=oH,e0=oE;
      oH=0;oE=0;
      fibroL(u,d+42*kaNoise(u/375,d/310),px,0.55);
      oH=mix(h0,oH,f);oE=mix(e0,oE,f);
      if(f>0.5)gLab='Keratoacanthoma · superficial fibrosis'
    }
  }
  if(blend>0.5)gLab=name;
  oH=mix(oH,H,blend);oE=mix(oE,E,blend)
}
