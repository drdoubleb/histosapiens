// Conventional high-grade osteoblastic osteosarcoma of the left distal
// femur. The lateral tongue grows through the cortex into vastus lateralis.
function addOsteo(K){
  const sh=SP([[98,1173],[103,1169],[113,1171],[116,1174],[121,1176],[122,1180],
    [126,1183],[127,1188],[128,1189.5],[128.9,1187.8],[130,1189.8],
    [132.4,1187],[133,1183],[136,1181],[139.2,1183.5],[139,1188],
    [141,1193],[139,1197],[140,1201],[137,1207],[134,1210],[131,1209],
    [129.8,1205.6],[129,1208],[127.3,1207],[126,1210],[126,1217],
    [124,1220],[122,1227],[115,1232],[110,1231],[104,1234],[98,1232],
    [94,1229],[87,1228],[84,1223],[85,1218],[82,1213],[83,1204],
    [87,1197],[88,1191],[92,1189],[96,1183]],1.4,false,0.25);
  NEW(add('Femur',sh,0.39,osMass,{path:'osteo',K}))
}

// Both the osteosarcoma and aneurysmal bone cyst reach the thin cortex.
// Reuse the marrow-cell front of the giant cell tumor in the metaphysis.
// The trabeculae get thinner toward the shaft, as in the normal knee.
// In the cortex and beyond it there are no intervening marrow spaces.
function metaphysisShaft(y){return sstep(1226000,1148000,y)}
function metaphysisRoom(x,y,o,d){
  if(d< -1.1)return 1e3;
  const z=femurDepth(x,y,d);
  if(z>640)return z;
  const m=metaphysisShaft(y),dep=o.K.dF(x/1000,y/1000);
  if(dep>1+4*m)return femurMargin(x,y,o,z,false,0.07*(1-0.92*m));
  if(dep>0.07&&abs(z)<81){
    // At the breach, boneM's cortical canals are transverse. Keep each
    // canal and each osteocyte lacuna on the side of its own centre.
    const axis=boneAxes.Femur,span=axis[2]-axis[1];
    voro(x-axis[0]*span,y-0.82*span,230,0.8,31);
    if(vF<30&&vF<mn(20+10*h2(vI,vJ,32),cellInr(vI,vJ,230,0.8,31)-3))
      return metaphysisHostSite(x-vDx,y-vDy,o,z);
    if(abs(z)<17){
      voro(x,y,24,0.76,1133);
      if(vF<5.6&&h2(vI,vJ,1134)<0.81)return metaphysisHostSite(x-vDx,y-vDy,o,z)
    }
  }
  return z<=0?-1:z
}
function metaphysisHostSite(x,y,o,z){
  return femurDepth(x,y,sdf(o.sh,x/1000,y/1000))<=0?-1:mx(0,z)
}

// In broad sheets of pleomorphic cells only wisps of osteoid are present.
// Elsewhere this fine lace coalesces into thick plates with irregular
// patches of basophilic mineral. The scales cross, independent of the
// smooth lamellae and osteons of the parent bone.
function osProduction(x,y){
  const u=0.8*x+0.6*y,v=0.8*y-0.6*x;
  return sstep(0.24,0.79,0.49*vnoise(u/3710,v/5210,4211)+0.32*vnoise(x/1160,y/780,4212)+
    0.19*vnoise(u/290,v/470,4213))
}
function osLace(x,y,h){
  const u=0.6*x-0.8*y,v=0.8*x+0.6*y,
    a=vnoise(u/43,v/28,4214)+0.38*vnoise(x/19,y/14,4215)-0.69,
    b=vnoise(x/107,y/72,4216)+0.43*vnoise(v/53,u/32,4217)-0.715;
  return 52*(0.024+0.16*h-mn(abs(a),abs(b)+0.115-0.18*h*h))
}
function osCalc(x,y,h){
  return sstep(0.48,0.81,0.47*vnoise(x/1230,y/2170,4218)+
    0.28*vnoise((x+y)/340,(y-x)/210,4219)+0.25*h)
}

// Two scales of cells. Sparse bizarre forms and mitoses displace the
// ordinary-sized cells, leaving room for all three poles of the spindle.
// Cache only quantities fixed at the site, independent of magnification.
let osSites=null,osLarge=null;
function osBigSite(i,j,k,o){
  const p=osLarge,h=hi(i,j,4220),
    x=(i+0.5+((h&65535)/65536-0.5)*0.71)*64,
    y=(j+0.5+((h>>>16)/65536-0.5)*0.71)*64,
    z=h2(i,j,4221),q=h2(i,j,4222),a=TAU*h2(i,j,4223);
  p[k]=i;p[k+1]=j;p[k+2]=0;
  if(z>0.65||osLace(x,y,osProduction(x,y))>3||
    metaphysisRoom(x,y,o,sdf(o.sh,x/1000,y/1000))<25)return;
  const kind=z<0.084?2:z>0.48?3:1,r=kind===2?7.7:kind===3?13.5:8.4+4.5*q;
  if(cellInr(i,j,64,0.71,4220)<r+7.6)return;
  p[k+2]=kind;p[k+3]=cos(a);p[k+4]=sin(a);p[k+5]=r;
  p[k+6]=h2(i,j,4224);p[k+7]=q
}
function osBig(x,y,o,probe,px){
  voro(x,y,64,0.71,4220);
  if(vF>24)return 100;
  if(!osLarge)osLarge=new Float64Array(64*8);
  const i=vI,j=vJ,k=((i+13*j)&63)*8,p=osLarge,dx=vDx,dy=vDy;
  if(p[k]!==i||p[k+1]!==j)osBigSite(i,j,k,o);
  const kind=p[k+2];
  if(!kind)return 100;
  const c=p[k+3],s=p[k+4],r=p[k+5],z=p[k+6],t=p[k+7],
    u=dx*c+dy*s,v=dy*c-dx*s,d=hyp(dx,dy)-r;
  if(d>9||kind!==3&&(probe||d>4))return d;
  if(kind===3){
    // Endothelium and one or two red cells in a narrow capillary.
    const R=3.87+1.12*t,stretch=z<0.54?1:1.55,f=hyp(u/stretch,v),e=f-R;
    if(probe)return e-3.7;
    if(e<3.7){
      const id=hi(i,j,4232),wall=aa(e,px);
      const n=ringN(atan2(v,u/stretch),f,e,1.5,3,1.14,3.4,px,2.09,0.35,id);
      oH=0.07+0.08*wall+n;oE=0.077+0.51*wall;
      if(e<0)oR=1.72*redFree(stretch===1?u:u+(u<0?3.22:-3.22),v,px,2.96,id+(stretch>1&&u<0?1:0));
      gLab='Osteosarcoma · capillary'
    }
    return e-3.7
  }
  const body=aa(2.8-d+0.7*speck(x/3,y/3),px+1.2);
  oE=mix(oE,0.37+0.25*z,body);oH=mix(oH,0.16+0.04*t,body);
  if(kind===2){
    // Irregular groups of condensed chromosomes with no nuclear rim.
    // Some figures have three poles, others divide along one axis.
    const tri=z<0.43,a=abs(v+0.13*u),b=tri?mx(u,0.866*a-0.5*u):abs(u),
      f=tri?(u>=b?a:abs(0.5*a+0.866*u)):a,
      n=speck(u*0.83,v*0.91),arm=hyp(b-(tri?4.63:3.74)-z+0.063*f*f,(tri?0.46:0.34)*f),
      m=aa(1.49-arm+1.23*n+0.4*sin(f*4.7+2.2*b),px);
    oH+=(2.99+0.75*n)*m;oE=mix(oE,0.13,m);
    if(d<0)gLab=tri?'Osteosarcoma · atypical mitosis':'Osteosarcoma · mitotic figure'
  }else{
    const w=u/r,b=v/(r*(0.52+0.29*z))+0.22*sin(4*w+8*t),
      q=mx(hyp(dx,dy)/r,hyp(w,b)+0.22*speck(x/6,y/6)),
      m=aa((1-q)*r*0.7,px),n=chromatin(w,b,q,2.9,0.56+0.38*t,2.0,px);
    oH=mix(oH,n,m);oE=mix(oE,0.14,m);
    if(m>0.34)gLab='Osteosarcoma · pleomorphic tumor cell'
  }
  return d
}
function osSite(i,j,k,o){
  const p=osSites,h=hi(i,j,4225),
    u=(i+0.5+((h&65535)/65536-0.5)*0.74)*13,
    v=(j+0.5+((h>>>16)/65536-0.5)*0.74)*13,
    x=0.8*u-0.6*v,y=0.8*v+0.6*u,q=h2(i,j,4226),t=h2(i,j,4227),z=h2(i,j,4228);
  p[k]=i;p[k+1]=j;p[k+2]=0;
  const amount=osProduction(x,y),lace=osLace(x,y,amount);
  if(q>sstep(12,-1,lace)*0.68+0.22)return;
  const r=mn(cellInr(i,j,13,0.74,4225)-0.1,osBig(x,y,o,true,1)-1.7);
  if(r<2.32||metaphysisRoom(x,y,o,sdf(o.sh,x/1000,y/1000))<7.1)return;
  const a=PI*(1.27*vnoise(x/103,y/163,4229)+h2(i,j,4230)*(0.52+0.4*amount));
  p[k+2]=mn(r,4.1+3.76*z);p[k+3]=mn(r,(2.39+2.33*z)*(0.86+0.28*t));
  p[k+4]=cos(a);p[k+5]=sin(a);p[k+6]=t;p[k+7]=q;p[k+8]=z
}
function osCells(x,y,px,o){
  if(osBig(x,y,o,false,px)<0)return;
  voro3(0.8*x+0.6*y,0.8*y-0.6*x,13,0.74,4225);
  if(vF<10.5){
    if(!osSites)osSites=new Float64Array(256*9);
    const i=vI,j=vJ,k=((i+23*j)&255)*9,p=osSites,edge=vF2-vF,dist=vF,dx=0.8*vDx-0.6*vDy,dy=0.8*vDy+0.6*vDx;
    if(p[k]!==i||p[k+1]!==j)osSite(i,j,k,o);
    const r=p[k+2];
    if(r){
      const b=p[k+3],c=p[k+4],s=p[k+5],t=p[k+6],q=p[k+7],z=p[k+8],
        u=dx*c+dy*s,v=dy*c-dx*s+0.18*(u*u/r-r)*(2*t-1),
        n=nucl(u,v,r,b,1,0,px,1.77+1.26*t,0.24+0.75*z),
        body=aa(2.56+0.71*speck(x/3,y/3)+(1-hyp(u/r,v/b))*b,px+1.4)*sstep(0,3.4,edge)*sstep(10.5,8.1,dist);
      oE=mix(mix(oE,0.23+0.29*q,body),0.16,nM);
      oH=mx(mix(oH,0.095+0.1*t,body),n);
      if(nM>0.4)gLab='Osteosarcoma · malignant osteoblast'
    }
  }
}

function metaphysisRemnant(x,y,px,d,room){
  if(room===-1)return false;
  const a=0.07*(1-0.92*metaphysisShaft(y))*sstep(640,85,femurDepth(x,y,d));
  ocNear=0;gLab='Trabecular bone';trabMatrix(x,y,px,trabN(x,y),a)
}
function osMass(x,y,px,d,o){
  const room=metaphysisRoom(x,y,o,d);
  if(room<0)return metaphysisRemnant(x,y,px,d,room);
  osTumor(x,y,px,o);
  if(room<57&&d> -0.31&&o.K.dF(x/1000,y/1000)<0){
    // Gradual loss of striated muscle fibres and capillaries at the
    // soft-tissue front. Leave intact nuclei on the emerging side.
    const w=sstep(0,57,room),H=oH,E=oE,R=oR,part=gLab;
    oH=0;oE=0;oR=0;muscle(x,y,px,sin(-10*BDG),cos(-10*BDG));
    if(w<0.5)gOrg='Vastus lateralis';else gLab=part;
    oH=mix(oH,H,w);oE=mix(oE,E,w);oR=mix(oR,R,w);oY*=w
  }
}
function osTumor(x,y,px,o){
  // Mean transmitted light at 0.35 um/px, first by depth in a strand
  // of osteoid, then across whole fields of differing matrix abundance.
  const h=osProduction(x,y),calc=osCalc(x,y,h),detail=detL(px,1.54,12),web=det(px,4,39),
    lace=web?osLace(x,y,h):0,
    bulk=0.29*h+0.37*h*h+0.09,
    m=mix(bulk,sstep(-1-0.32*px,1+0.32*px,lace),web),
    mineral=web?mix(calc,sstep(0.32,0.72,calc+0.59*(vnoise(x/22,y/25,4231)-0.5)),web):calc,
    depth=mix(h*h,sstep(1.3,11,lace),web),
    H=0.331+m*(-0.027-0.16*depth+(0.468+0.31*sstep(0.06,0.67,depth))*mineral),
    E=0.286+m*(0.354+0.328*depth-(0.217+0.23*depth)*mineral),
    Y=0.021+m*(0.025*mineral-0.002);
  gLab=m>0.52?mineral>0.54?'Osteosarcoma · mineralized matrix':'Osteosarcoma · malignant osteoid':
    'Osteosarcoma · malignant osteoblasts';
  const tint=px>2&&px<390?0.069*lowGrain(x,y):0;
  if(!detail){oH=H+tint;oE=E;oY=Y;return}
  const grain=speck(x*0.46,y*0.46)*det(px,0.66,2.7),
    bone=sstep(-1.24,1.24,lace+0.61*grain);
  oH=mix(0.081,0.065+0.96*mineral*(1+0.57*grain),bone);
  oE=mix(0.32,1.17-0.32*mineral,bone)+0.091*grain;
  osCells(x,y,px,o);
  oH*=1-0.058*sstep(0.35,1.08,px)*det(px,1.5,4.5);
  oH=mix(H+tint,oH,detail)-0.084*detail*(1-detail);
  oE=mix(E,oE,detail)-0.13*mineral*detail*(1-detail);
  oR*=detail;oY=Y*(1-detail)
}
