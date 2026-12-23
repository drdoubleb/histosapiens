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
  o.edge=(u,d)=>mn(kaSurface(o,u,d)-kaCap(o,u),kaBase(o,u,d))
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
  if(k===1)return depth;
  // Join the outermost lobules back into the native rete ridges.
  const j=skinProfile(o.origin+u,296,0,false,1);
  return mix((j-kaSurface(o,u,d))/hyp(1,skSlope),depth,k)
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
function kaWall(x,y,px,dB,o){
  gOrg='Skin';
  const X=x/1000,Y=y/1000,u=o.u,d=o.d,h=o.h,m=h-kaCap(o,u),r=abs(u);
  // The surrounding epidermis rides up the shoulders. It retains its
  // granular layer until just beyond the first broad rete ridge.
  const w=sstep(o.radius-74,o.radius-212,r+0.49*(39-m)+10*kaNoise(d/42,u/19));
  if(!w||w<1&&m>0&&r>o.radius-137+0.52*m+11*kaNoise(u/24,d/23)){
    skJz=1;skin(x,y,px,d>280?d:mx(0,h),X,Y,0,S.body,2300);skJz=0;return
  }
  if(m<=0){
    // Drape the compact lamellae over the floor and up the side walls.
    const k=sstep(-125,-330,m);
    if(k<1){
      sccKeratin(u,m,px);
      oE+=0.19*kaNoise(u/185,m/23)
    }
    if(k){
      const E=oE,H=oH,z=d+0.00042*u*u+40*sin(u/151)+17*kaNoise(u/133,d/134);
      sccKeratin(u,z,px);
      const split=sstep(0.41,0.89,kaNoise(u/108,z/22));
      oE=mix(E,oE-0.55*split+0.15*kaNoise(u/283,z/19),k);
      oH=mix(H,oH,k)
    }
    if(w<1){
      const E=oE;
      oE=0;cornified(o.origin+u,h,0,px);oE=mix(oE,E,w);oH*=w
    }
    gLab=h<0?'Keratoacanthoma · keratin plug':'Keratoacanthoma · compact keratin';return
  }
  const b=kaBase(o,u,d);
  if(b>0){
    sccCells(u,d,px,mn(m,b),o.edge,o.cysts,b<62?'Keratoacanthoma · lobular edge':'Keratoacanthoma · glassy keratinocytes',2);
    // A thin granular rim at the abrupt transition to the plug.
    if(m<9)oH+=sstep(9,3,m)*(px>=2.6?0.245:0.245+det(px,0.4,2.6)*(1.14*sstep(0.18,0.58,speck(u*1.2,d*1.2))-0.132));
    if(gLab==='Squamous cell carcinoma · keratin pearl')gLab='Keratoacanthoma · keratin cyst';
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
  if(d<235||!o.late&&r<2520&&d<890){
    // Keep native appendages and capillary loops out of the collar.
    fibro(x,y,px,0.46+0.28*sstep(125,350,d),219);
    gLab=d<210?'Papillary dermis':'Reticular dermis'
  }else{
    skJz=1;skin(x,y,px,d,X,Y,0,S.body,2300);skJz=0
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
