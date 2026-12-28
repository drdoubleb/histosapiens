// Serous microcystic adenoma of the pancreatic body. All three
// lesions lie in the parenchyma above the main duct.
function serousCysts(pan){
  function insert(sh,simple){
    NEW(add('Pancreas',sh,0.18,serousCyst,{path:'serous-cystadenoma',simple}));
    const o=ORG.pop();
    ORG.splice(ORG.indexOf(pan),0,o);
    return o
  }
  const mass=insert(SP([[10.53,694.57],[11.57,692.72],[13.54,692.02],[15.76,690.66],
    [18.36,690.77],[19.26,691.52],[21.67,691.22],[23.11,692.57],[24.37,693.5],
    [23.63,695.56],[21.98,696.31],[20.48,696.28],[18.95,697.36],[16.51,697.46],
    [14.96,696.66],[13.18,696.72],[11.38,695.95]],1.25),false);
  // Irregular stellate scar, with tapering fingers of fibrosis that
  // blend with the thinner septa between neighboring cysts.
  mass.scar=SP([[15.01,694.75],[16.06,694.17],[15.62,693.62],[16.37,693.65],
    [16.91,692.66],[17.33,693.82],[18.6,693.26],[17.97,694.11],[19.24,694.42],
    [17.93,694.68],[17.64,694.97],[17.69,695.7],[16.91,695.01],[16.45,694.99],
    [15.68,695.43],[15.93,694.75]],1.22);
  insert(EL(45,691.58,2.23,1.72,-0.27,0.47,true),true);
  insert(EL(50.66,690.48,1.48,1.2,0.35,0.47,true),true)
}
const SEROUS='Serous cystadenoma · ';
function serousScar(x,y,o){
  return 1000*sdf(o.scar,x/1000,y/1000)+43*(vnoise(x/210,y/217,4401)-0.5)
}
function serousRoom(x,y,o){
  return mn(-sdf(o.sh,x/1000,y/1000)*1000-146,serousScar(x,y,o))
}
// Preserve whole native islets and acini at the lesion margin.
function serousOutside(x,y,o){
  voro(x,y,1150,0.9,183);
  if(vF<195&&h2(vI,vJ,184)<0.6){
    const r=mn(55+80*h2(vI,vJ,185),cellInr(vI,vJ,1150,0.9,183)-20);
    if(r>40&&vF<r+60&&vF<isletEdge(vDx,vDy,r))
      return sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)>0
  }
  if(secDetail)profileUnit(x,y,189);else voro(x,y,36,0.85,189);
  const k=(189&15)*80,u=secDetail?sides[k+78]:x-vDx,v=secDetail?sides[k+79]:y-vDy;
  return sdf(o.sh,u/1000,v/1000)>0
}
// Each lining cell occupies a single slot along the basal contour.
// A thin apical rim and delicate lateral borders surround clear cytoplasm.
function serousLining(t,d,px,ep,sd,pitch){
  const w=det(px,1.1,5);
  oH=0.285;oE=0.143;
  if(!w)return;
  const k=floor(t),u=(t-k-0.5)*pitch,v=d-ep*(0.449+0.095*(h2(k,sd,4411)-0.5)),
    a=mn(2.69+0.41*h2(k,sd,4412),pitch*0.355),q=u-mn(1.28,pitch*0.16)*(h2(k,sd,4413)-0.5);
  oH=mix(oH,0.023+nucl(q,v,a,mn(2.61,ep*0.31),1,0,px,1.95,0.36),w);
  oE+=w*(-0.077+0.14*line(pitch*0.5-abs(u),0.39,px)+0.21*line(ep-d,0.86,px)+
    0.28*line(d,0.84,px)+0.049*speck(u*0.73,d*0.9))
}
function serousChannels(x,y,px,b){
  gLab=SEROUS+'septal capillary';
  const w=det(px,1.3,5),t=abs(x*vNy-y*vNx),k=floor(t/8.5),h=hi(k,0,4408);
  oE=0.084;oR=0.37*(1-w);oH=0.048*(1-w);
  if(!w)return;
  if(b>2.1){
    const n=floor(t/35),dh=t-35*(n+0.33+0.32*h2(n,0,4409));
    oE+=w*0.26*aa(b-3.6,px);
    oH+=w*nucl(dh,b-3.63,4.42,0.92,1,0,px,1.96,0.31)
  }
  if((h&255)<175)oR+=1.83*w*redCut(t-8.5*(k+0.44+0.12*h2(k,0,4410)),b,px,3.31,h,0.85)
}
function serousCyst(x,y,px,d,o){
  if(d> -0.18&&serousOutside(x,y,o))return false;
  const depth=-d*1000;
  if(o.simple){
    gLab='Simple pancreatic cyst';
    const a=depth-164;
    if(a<0){
      if(px<CELL_PX&&a> -10)cellEdge=true;
      gLab+=' · fibrous wall';fibroD(x,y,px,0.61,o,depth);
      if(px<5&&px>=CELL_PX&&a> -4)oH*=1-det(px,2,5)*sstep(-4,0,a)
    }
    else if(a<5.2){
      gLab+=' · flattened lining';
      const s=sarc(o.sh,x/1000,y/1000)/o.sh.L*Math.round(o.sh.L*1000/14);
      oE=0.27;oH=0.023+mix(0.19,nucl((s-floor(s)-0.5)*14,a-2.48,3.64,1.32,1,0,px,1.82,0.37),det(px,1.2,4))
    }else{oE=0.018;gLab+=' · lumen'}
    return
  }
  if(depth<97){gLab=SEROUS+'fibrous rim';fibroD(x,y,px,0.65,o,depth);return}
  const scar=serousScar(x,y,o),room=mn(depth-146,scar);
  if(room<=0){
    gLab=SEROUS+(scar<0?'central scar':'fibrous rim');
    if(scar< -123){
      voro(x,y,389,0.83,4402);
      const r=mn(28+43*h2(vI,vJ,4403),cellInr(vI,vJ,389,0.83,4402));
      if(vF<r&&serousScar(x-vDx,y-vDy,o)< -245){
        gLab=SEROUS+'stromal vessel';vesselRing(x,y,px,vDx,vDy,vF,r,r*0.29,vI+vJ);return
      }
    }
    fibro(x,y,px,scar<0?0.77:0.65,4404);return
  }
  const V=y+38*sin(x/190)+120*sin(x/741),U=x+69*sin(V/275)+151*sin(V/801);
  unitBorder(U,V,637,0.95,4405,154,1);
  const i=vI,j=vJ,r=vF,a=vDx,b=vDy,z=h2(i,j,4406);
  let inr=cellInr(i,j,637,0.95,4405),wall=vBS;
  // Two shared shears bend the septa and capillaries together. Restrict
  // peripheral chambers by the room around their *unwarped* centres.
  if(room<1.55*r+inr+160){
    const vy=V-b,cx=U-a-69*sin(vy/275)-151*sin(vy/801),cy=vy-38*sin(cx/190)-120*sin(cx/741);
    inr=mn(inr,serousRoom(cx,cy,o));
    wall=sMin(wall,room,132)
  }
  const extra=mx(0,r-inr),ep=10+2.6*z,
    dep=inr>51?(wall-0.22*extra*extra/inr-6-9*h2(i,j,4407))/(1+0.4*extra/inr):-99;
  if(dep<0){
    const cap=4.85*sstep(52,123,room);
    if(vB<cap){serousChannels(U,V,px,vB*4.85/cap);return}
    const space=mn(-dep,vB-cap);
    if(px<CELL_PX&&space<11)cellEdge=true;
    gLab=SEROUS+'fibrous septum';
    fibro(x,y,px,0.51+0.26*sstep(420,0,scar)+0.14*sstep(152,0,depth-146),4404);
    if(px<5&&px>=CELL_PX&&space<7)oH*=1-det(px,2,5)*sstep(7,0,space);
    return
  }
  if(dep<ep){
    gLab=SEROUS+'clear cuboidal lining';
    const n=Math.round(TAU*(inr*0.876+75)/10.3);
    serousLining((0.5+atan2(b,a)/TAU)*n,dep,px,ep,i+j*31,TAU*r/n);return
  }
  gLab=SEROUS+'microcyst lumen';oE=0.017+0.043*h2(i,j,4414)
}
