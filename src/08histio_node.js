// Cervical nodes in Langerhans cell histiocytosis and Rosai–Dorfman
// disease. Both fill the sinuses, so the two share one framework: a lattice
// of lymphoid islands, with sinuses between them and under the capsule. A
// matched field shows the same sinus with each population in it.
function histioNodes(lower){
  function node(name,path,x,y,a,b,angle,right,extra){
    const sh=mkShape(ellP(x,y,a,b,angle),3.2,0.18),
      make=(side,shape)=>hxSite(add('Level '+(lower?'IV · ':'II · ')+(side<0?'Right ':'Left ')+name+' node',shape,extra.rim,hxNode,
        Object.assign({path,hil:nodeHilum(x,y,b,angle,side),room:hxNodeRoom},extra)));
    make(1,sh);
    if(right)make(-1,mirS(sh))
  }
  const rdd={rim:0.42,cap:235,half:176,under:250,fol:0.62,plasma:0.78,pale:1.12,rdd:true,big:hxSinusRoom,lymph:0.86};
  if(lower){node('lower jugular','rdd',53.9,268.4,8.6,3.4,1.53,true,rdd);return}
  node('upper jugular','lch',52.1,204,7.6,3.6,1.61,false,{rim:0.24,cap:62,half:128,under:165,fol:0.74,giants:0.16});
  node('upper jugular','rdd',52.15,205.2,13,4.5,1.63,true,rdd)
}
// hnDep: µm below the capsule. hnSin: µm within a sinus, negative in an
// island. hnFol and hnGc: µm within a follicle and its germinal centre.
let hnDep=0,hnSin=0,hnFol=0,hnGc=0,hnQ=0,hnRad=0;
const HNP=1090,HNJ=0.78;
function hnField(x,y,o,follicle){
  const dep=-1000*sdf(o.sh,x/1000,y/1000),wide=vnoise(x/690,y/720,8300);
  hnDep=dep-o.cap*(0.55+0.95*vnoise(x/1130,y/1090,8301));
  hnQ=hyp(x-o.hil[0]*1000,y-o.hil[1]*1000)-790;
  const u=x+190*(vnoise(x/540,y/505,8302)-0.5)+46*(vnoise(x/150,y/164,8303)-0.5),
    v=y+190*(vnoise(x/521,y/533,8304)-0.5)+46*(vnoise(x/158,y/147,8305)-0.5);
  unitBorder(0.8*u+0.6*v,0.8*v-0.6*u,HNP,HNJ,8306,190,1);
  const i=vI,j=vJ,f=vF;
  // Towards the hilum the cords narrow and the sinuses open into it.
  const half=o.half*(0.42+1.16*wide)+70*sstep(1500,100,hnQ);
  hnSin=sMax(half-vBS,o.under*(0.35+1.3*wide)-hnDep,120);
  hnFol=hnGc=-1e3;hnRad=0;
  if(follicle&&h2(i,j,8307)<o.fol){
    const r=mn(330,cellInr(i,j,HNP,HNJ,8306)-o.half-62)*(0.86+0.2*h2(i,j,8308));
    if(r>95){
      hnRad=r;hnFol=mn(r*(0.86+0.28*vnoise(x/190,y/205,8309))-f,-hnSin-26);
      hnGc=h2(i,j,8310)<0.66&&r>150?hnFol-0.33*r:-1e3
    }
  }
}
function hxSinusRoom(x,y,o){hnField(x,y,o);return mn(hnSin,mn(hnDep,hnQ))}
// In Rosai–Dorfman disease plasma cells crowd the outer part of the cords
// as well. They come from the same lattice as those between histiocytes.
function hnCuff(x,y,o){return o.rdd?125*sstep(0.22,0.86,vnoise(x/830,y/790,8311)):0}
function hxNodeRoom(x,y,o){
  hnField(x,y,o);
  return mn(hnSin+hnCuff(x,y,o),mn(hnDep,hnQ))
}
// Small lymphocytes of an island. Each asks once whether it lies clear of
// the sinus, the capsule and any small vessel.
let hnSites=null;
function hnLymph(i,j,o){
  const k=((i+j*29)&255)*5;
  if(!hnSites)hnSites=new Float64Array(256*5);
  const p=hnSites;
  if(p[k]===i&&p[k+1]===j&&p[k+2]===o.hx)return k;
  const h=hi(i,j,169),x=(i+0.5+((h&65535)/65536-0.5)*0.9)*6.6,y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*6.6;
  hnField(x,y,o,true);
  const fol=hnFol,gc=hnGc,free=mn(-hnSin-hnCuff(x,y,o),mn(hnDep,hnQ));
  p[k]=i;p[k+1]=j;p[k+2]=o.hx;p[k+3]=free>3.2&&!(hnVessel(x,y,o)> -3.4)?fol:NaN;p[k+4]=fol-gc;
  return k
}
let hvX=0,hvY=0,hvR=0,hvK=0;
function hnVessel(x,y,o){ // µm inside a small vessel of the paracortex
  voro(x,y,245,0.8,8320);
  hvX=vDx;hvY=vDy;hvK=vI+17*vJ;hvR=10+7*h2(vI,vJ,8321);
  if(vF>21||h2(vI,vJ,8322)>0.55)return -99;
  const cx=x-hvX,cy=y-hvY,f=vF;
  hnField(cx,cy,o,true);
  return mn(-hnSin-hnCuff(cx,cy,o),mn(hnDep,hnQ))>hvR+4&&hnFol< -hvR-9?hvR-f:-99
}
function hnCell(dx,dy,i,j,px,o){
  const k=hnLymph(i,j,o),f=hnSites[k+3];
  return f!==f?0:lyCell(dx,dy,i,j,f,hnSites[k+4],px,0,-1)
}
function hxNode(x,y,px,d,o){
  if(d>=0){
    // The hilum opens straight into fat.
    if(!o.rdd||d>(0.42*vnoise(x/900,y/930,8312)+0.05)*sstep(780,1700,hyp(x-o.hil[0]*1000,y-o.hil[1]*1000))){gOrg='Perinodal fat';fatLob(x,y,px,d*1000);return}
    gLab=RDDN+'pericapsular fibrosis';fibroD(x,y,px,0.7,o,-d*1000);return
  }
  const q=hyp(x-o.hil[0]*1000,y-o.hil[1]*1000);
  if(q<760){lnHilum(x,y,px,q,o);return}
  hnField(x,y,o,true);
  const dep=hnDep,far=hnQ,sin=hnSin,fol=hnFol,gc=hnGc,name=o.rdd?RDDN:LCHN;
  if(dep<0){
    gLab=o.rdd?name+'thickened capsule':'Capsule';
    fibroD(x,y,px,o.rdd?0.72:0.75,o,-d*1000);return
  }
  if(far<0){gLab='Hilar connective tissue';fibro(x,y,px,0.52,367);return}
  // Lymphoid islands, then the sinuses between them.
  const cuff=hnCuff(x,y,o),e=mx(4,0.5*px),k=sstep(-e,e,sin),w=det(px,1.5,5),
    fl=sstep(-20,15,fol),g=sstep(-15,15,gc);
  let H=mix(mix(0.375,0.46,fl),0.29,g),E=mix(0.28-0.03*fl+0.05*g,0.23-0.03*fl+0.06*g,w),Y=0.045+0.019*fl-0.03*g;
  gLab=name+(k>0.5?'expanded sinus':gc>0?'germinal center':fol>0?'mantle zone':'residual cortex and paracortex');
  let h=0;
  if(w&&sin+cuff<5){
    voro2(x,y,6.6,0.9,169);
    const d2=vF2,bx=wDx,by=wDy,bi=wI,bj=wJ;
    h=hnCell(vDx,vDy,vI,vJ,px,o);
    if(d2<3.7)h=mx(h,hnCell(bx,by,bi,bj,px,o));
    if(fol<0&&hnVessel(x,y,o)>0){
      gLab='Small blood vessel';vesselRing(x,y,px,hvX,hvY,hyp(hvX,hvY),hvR,3.4,hvK);return
    }
  }
  const c=sstep(-e,e,sin+cuff);
  oH=mix(mix(H,h,w),0.03,c);
  oE=mix(E,mix(0.25,0.11,k),c);oY=Y*(1-w)*(1-c);
  if(px>4)oH+=0.3*H*(1-k)*sstep(4,8,px)*lowGrain(x,y);
  const room=mn(sin+cuff,mn(dep,far));
  if(room> -16-0.5*px){
    const lab=gLab;
    if(o.rdd)rddCells(x,y,px,room,o,mn(sin,mn(dep,far)));else lchCells(x,y,px,room,o);
    if(room<0&&px>1.5)gLab=lab
  }
}
