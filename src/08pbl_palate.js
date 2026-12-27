// Plasmablastic lymphoma of the hard palate. The mound thins and lifts
// the native masticatory mucosa. Deeply, sheets of cells extend among
// fat lobules and collagen bundles, remaining clear of the bone.
const PBL='Plasmablastic lymphoma · ';
function pblFront(x,y){
  const u=x+71200,v=y-158300+0.236*u,
    side=3170-hyp(u*0.493,v)+480*(vnoise(x/710,y/546,13900)-0.5);
  if(side< -430)return side;
  const deep=sMin(side,y-155350,375);
  return deep+288*(vnoise(x/217,y/164,13901)-0.5)+118*(vnoise(x/78,y/69,13902)-0.5)
}
function pblAfar(x,y,px,d,o){pblPalate(x,y,px,o)}
function pblPalate(x,y,px,o){
  mitSite=pblAfar;mitO=o;
  const u=x+71200,bulge=sstep(7100,350,abs(u));
  if(!bulge||y>161370-0.235*u)return false;
  // Translate the sampling point back to the oral roof. This preserves
  // the continuous contour, layers and cell borders of the normal lining.
  const lift=bulge*(2350+219*(vnoise(x/1270,0,13903)-0.5)+58*(vnoise(x/463,0,13904)-0.5)),
    Y=y-lift,g=sdf(o.gut.sh,x/1000,Y/1000)*1000;
  if(g<0)return false;
  let front=pblFront(x,y);
  if(g<940){
    const t=sAlong(o.gut,x,Y),k=1-0.56*bulge,b=k*(18+0.85*(330+60*sin(TAU*t/260+3*vnoise(t/700,1,391))));
    if(g<b+12){
      palateMucosa(x,y,px,t,g/k,x/1000);
      if(bulge>0.43&&g<b&&g>18*k)gLab=PBL+'attenuated mucosa';
      return true
    }
    front=mn(front,g-b-128-205*vnoise(x/168,y/205,13905));
    if(front< -138){
      if(g>lift+600)return false;
      if(g<600*k){palateMucosa(x,y,px,t,g/k,x/1000);return true}
      gLab='Lamina propria';fibro(x,y,px,0.66,1081);return true
    }
  }
  if(front< -330)return false;
  // Select surviving adipocytes at their native centres. Deep groups
  // persist as islands in the infiltrate, where single cells separate.
  const fatEdge=x< -70000&&front<690;
  if(fatEdge){
    const d=pblFat(x,y);
    if(d===Infinity)return false;
    if(d>0){gLab=PBL+'entrapped fat';fat(x,y,px,d);return true}
    if(d> -90&&front< -138){gLab='Mucoperiosteum';fibro(x,y,px,0.7,632);return true}
  }
  const load=sstep(-138,145,front);
  mitRoom=load;
  if(!load)return false;
  pblSheet(x,y,px,load,fatEdge);
  return true
}
function pblFat(x,y){
  fatSeed(x,y,11);
  if(vnoise(fcX/900,fcY/900,633)<=0.6)return -100;
  const q=pblFront(fcX,fcY),v=h2(fcI,fcJ,13906);
  if(q>25+331*v)return -60;
  if(q< -110)return Infinity;
  // The infiltrate widens the clefts and compresses each surviving
  // adipocyte unequally. Use this same margin for its membrane.
  const narrow=sstep(-110,242,q),edge=fcD-narrow*(9+6*(1-v)+6*vnoise(x/45,y/42,13930));
  return mix(fcD,sMin(edge,34+7*v-12*narrow-hyp(fcDx,fcDy*(1+0.27*narrow)),10*narrow+1),sstep(-110,30,q))
}

// The large pale profiles are tingible-body macrophages, interspersed
// among occasional small thin-walled vessels. Reserve space for both.
function pblSpaces(x,y,px,room=0){
  voro(x,y,105,0.73,13907);
  const z=h2(vI,vJ,13908);
  if(vF>55||z>0.66||x< -69960&&pblFront(x-vDx,y-vDy)<560)return false;
  const a=TAU*h2(vI,vJ,13909),ca=cos(a),sa=sin(a),
    u=vDx*ca+vDy*sa,v=vDy*ca-vDx*sa,q=h2(vI,vJ,13910);
  if(z<0.49){
    const r=mn(10.3+6.2*q,cellInr(vI,vJ,105,0.73,13907)-1),d=r-hyp(u,(1.04+0.36*z)*v);
    if(room)return d> -room-0.6;
    if(d< -2)return false;
    const grain=speck(x/2.71,y/2.47);
    if(d+1.6*grain<0)return false;
    gLab=PBL+'tingible body macrophage';
    oH=0.048+nucl(u+4+1.17*sstep(3,0,abs(v)),v,3.65,4.38,1,0,px,1.24,0.76);
    oE=0.138+0.116*grain;
    for(let i=0;i<3+floor(q*4);i++){
      const t=TAU*(0.166*i+0.2*q),b=3.7+3.2*h2(i,vJ,13911),s=0.83+1.18*h2(i,vI,13912);
      oH+=2.37*aa(s-hyp(u-3.41-b*cos(t),v-b*sin(t)),px)
    }
    return true
  }
  const r=mn(14+23*q,cellInr(vI,vJ,105,0.73,13907)-3),
    h=mn(4.5+4.5*h2(vI,vJ,13913)+1.43*sin(0.13*u+4*q),r*0.57),b=v+0.0031*u*u+0.79*sin(0.15*u),
    d=h-hyp(mx(0,abs(u)-r+h),b);
  if(room)return d> -room-2.48;
  if(d< -2.36)return false;
  gLab=PBL+'small vessel';oE=0.17;oH=0.026;
  if(d<0){
    const t=abs(u)<r-h?u:(r-h+h*atan2(abs(u)-r+h,abs(b)))*(u<0?-1:1);
    oE=0.48;oH+=nucl(d+1.18,t-15*floor(t/15)-7.5,1.1,4.18,1,0,px,1.86,0.27)
  }else oR=1.43*rbcM(x,y,px,13914,0.59);
  return true
}

// Choose an eccentric nuclear position and fit the ellipse against the
// bisectors of its neighbours. A small cache spans adjacent rows of a tile.
const pblSites=new Float64Array(128*9);
// The shared bend lets neighboring cells turn together in loose sheets.
function pblBendX(x,y){return 8*vnoise(x/59,y/47,13920)+2.6*vnoise(x/15,y/22,13921)}
function pblBendY(x,y){return 10*vnoise(x/71,y/61,13922)+3*vnoise(x/18,y/16,13923)}
// The density around a dividing cell, read in its middle. (a,b) lies there in
// the bent sheet, (x,y) elsewhere in the cell on the slide.
let pblKey=0,pblIn=null,pblNear=0;
function pblAround(x,y,a,b,key){
  if(pblKey!==key||pblIn!==mitO){
    for(let n=0;n<6;n++){const X=a-pblBendX(x,y);y=b-pblBendY(x,y);x=X}
    pblNear=mitosisRoom(x,y);pblKey=key;pblIn=mitO
  }
  return pblNear
}
function pblFit(i,j,k){
  const p=pblSites,h=hi(i,j,13915),a=TAU*h2(i,j,13916),c=cos(a),s=sin(a),z=h2(i,j,13917),
    scale=6.42+1.25*z,b=0.81+0.178*h2(i,j,13918),off=2.55*h2(i,j,13919);
  let u=off*c,v=off*s,fit=scale;
  for(let step=0;step<2;step++){
    for(let l=-1;l<=1;l++)for(let m=-1;m<=1;m++){
      if(!l&&!m)continue;
      const n=hi(i+m,j+l,13915),x=(m+0.72*((n&65535)-(h&65535))/65536)*16.1,
        y=(l+0.72*((n>>>16)-(h>>>16))/65536)*16.1,d=hyp(x,y);
      if(d>24)continue;
      const gap=0.5*d-(x*u+y*v)/d;
      if(step===0&&gap<5.83){u-=x*(5.83-gap)/d;v-=y*(5.83-gap)/d}
      else if(step)fit=mn(fit,(gap-0.47)*d/hyp(x*c+y*s,b*(y*c-x*s)))
    }
  }
  // Test clearance once at the nuclear centre in the same warped frame.
  const x=(i+0.5+((h&65535)/65536-0.5)*0.72)*16.1+u,
    y=(j+0.5+((h>>>16)/65536-0.5)*0.72)*16.1+v;
  if(pblSpaces(0.6*x+0.8*y,0.6*y-0.8*x,0,mn(fit,6.4)))fit=0;
  p[k]=i;p[k+1]=j;p[k+2]=u;p[k+3]=v;p[k+4]=c;p[k+5]=s;p[k+6]=fit;p[k+7]=fit*b;p[k+8]=z
}
function pblBlast(x,y,px,load,fatEdge){
  const ax=x+pblBendX(x,y),ay=y+pblBendY(x,y);
  if(load>0.84&&pblSpaces(ax,ay,px))return;
  unitBorder(0.6*ax-0.8*ay,0.8*ax+0.6*ay,16.1,0.72,13915,4.5,1);
  const i=vI,j=vJ,vx=vDx,vy=vDy,dist=vBS,t=h2(i,j,13924),p=pblSites,k=9*((i+19*j)&127);
  if(load<1&&h2(i,j,13925)>(t<0.109&&t>=0.076?
    pblAround(x,y,ax-0.6*vx-0.8*vy,ay+0.8*vx-0.6*vy,1+i+65536+131072*(j+65536)):load)){
    gLab='Mucoperiosteum';fibro(x,y,px,0.69,632);return
  }
  if(p[k]!==i||p[k+1]!==j)pblFit(i,j,k);
  if(!p[k+6]){oE=0.316;oH=0.131;return}
  const loose=sstep(0.56,0.93,vnoise(x/112,y/95,13931)),
    dx=vx-p[k+2],dy=vy-p[k+3],c=p[k+4],s=p[k+5],u=dx*c+dy*s,v=dy*c-dx*s,
    a=p[k+6],b=p[k+7],z=p[k+8],f=h2(i,j,13926),edge=dist-0.087-0.57*h2(i,j,13929)-0.82*loose,
    m=aa(edge,px+0.43),grain=speck(x/1.91,y/2.64);
  if(fatEdge&&pblFat(x-0.6*dx-0.8*dy,y+0.8*dx-0.6*dy)>-a){
    oE=0.365;oH=0.127;return
  }
  if(t<0.076||a<3.6){
    const r=mn(a,2.94+0.54*z),q=hyp(u,v);
    gLab=q<r+1?PBL+'small lymphocyte':PBL+'diffuse infiltrate';
    oE=0.297;oH=0.062+nucl(u,v,r,r*0.95,1,0,px,2.57,0.17);
    if(stainMode==='cd20'&&f<0.55)oMarker=(1-nM)*surfaceDAB(r+1.02-q,px,z);
    return
  }
  const hof=t<0.51?mmHof(u,v,a+1.4,1.11,px,i,j):0;
  oE=mix(0.232-0.091*loose,0.346+0.277*f+0.136*grain,m)*(1-0.71*hof);
  oH=0.058+m*(0.165+0.28*z+0.163*grain)*(1-0.84*hof);
  gLab=m>0.5?PBL+'plasmablast':PBL+'diffuse infiltrate';
  let nm=0;
  if(t<0.109&&a>5){
    oH+=mitosis(u,v,mn(b+0.3,5.9),h2(i,j,33929),px,2,edge);nm=nM;
    oE*=mitClear;
    if(mitNear)gLab=PBL+'mitotic figure'
  }else if(t>0.963){
    oH+=nucl(u-1.7,v+z,1.82+f,2.11-0.81*z,1,0,px,2.91,0.16)+nucl(u+1.8,v+1.9*f,1.11+z,1.64,1,0,px,3.27,0.1);
    oH+=2.51*aa(0.67+0.89*f-hyp(u+2.1*z,v-2.3*z),px);
    if(m>0.5)gLab=PBL+'apoptotic cell';
    return
  }else{
    const bi=t>0.935&&a>5.73,du=bi?abs(u)-0.49*a:u,r=bi?a*0.445:a,h=bi?b*0.71:b,
      n=nucl(du,v,r,h,1,0,px,1.25+0.72*f,0.69),
      core=hyp(du-(f-0.5)*0.52*r,v-(z-0.5)*0.66*h),
      dot=nM*aa((bi?0.94:1.18+0.66*z)-core,px)*det(px,0.84,2.7);
    nm=nM;
    oH=mix(oH,0.116,nM)+n+dot*0.82;oE+=0.35*dot;oR=dot*0.14;
    if(bi&&m>0.5)gLab=PBL+'binucleate plasmablast';
    else if(dot>0.57)gLab=PBL+'prominent nucleolus'
  }
  if(stainMode==='cd138')oMarker=m*(1-nm)*mix(0.076+0.26*f,0.98-0.21*f+0.15*grain,aa(1.29+0.46*grain-edge,px+0.56));
  else if(stainMode==='ki67'&&h2(i,j,13927)<0.936)oMarker=nm*0.982;
  else if(stainMode==='eber'&&t>=0.109&&h2(i,j,13928)<0.918)oMarker=nm*c01(0.71+0.36*f+0.46*grain)
}
function pblSheet(x,y,px,load,fatEdge){
  const w=detL(px,1.41,7.4);
  gLab=PBL+'diffuse infiltrate';
  if(w){
    pblBlast(x,y,px,load,fatEdge);
    // A little fibrillar stroma persists between the loose peripheral cells.
    if(load<1&&gLab!=='Mucoperiosteum'){
      const k=(1-load)*(0.175+0.19*speck(x/7,y/8));
      oE+=0.57*k;oH*=1-k*0.64
    }
  }
  const nuclear=stainMode==='ki67'||stainMode==='eber',membrane=stainMode==='cd138';
  if(w<1){
    const g=lowGrain(x,y),a=membrane?0.227:stainMode==='cd20'?0.004:nuclear?0.277:0;
    oE=mix(mix(0.68,0.348+0.08*g,load),oE,w);
    oH=mix(mix(0.013,(nuclear?0.27:membrane?0.412:0.442)+0.128*g,load),oH,w);
    if(immuneStain)oMarker=mix(a*load,oMarker,w);
    oR*=w
  }
  // Compensate for averaging a dark nucleus and pale cytoplasm in one pixel.
  const f=w*load*sstep(0.43,1.43,px);
  oH*=1-(nuclear?0.253:0.129)*f;
  oH*=1-(nuclear?0.62:0.2)*w*(1-w)*load
}
