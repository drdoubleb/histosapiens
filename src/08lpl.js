// Lymphoplasmacytic lymphoma. The iliac aggregates follow some plates
// of bone but also cross the spaces between them. Leave islands of
// haematopoiesis and intact fat cells within the affected area.
const LPL='LPL · ';
function lplFront(x,y,d,n=trabN(x,y)){
  const a=vnoise(x/356,y/394,14300),b=vnoise(x/143,y/157,14301);
  return mn(-1000*d+222*(b-0.5),310*(a-0.53)+177*(b-0.5)+66*sstep(0.19,0.07,n))+
    97*(vnoise(x/68,y/65,14302)-0.5)
}
// The medullary cords broaden into a monotonous infiltrate. Sinuses
// remain open between them and immediately beneath the capsule.
function lplCord(x,y,dep){
  const width=28+125*vnoise(x/1220,y/973,14320)+48*sstep(800,230,dep)+
    17*(vnoise(x/36,y/32,14322)-0.5);
  return sMin(dep-106,lnCord(x,y)+width,31)
}
function lplRoom(x,y,o){
  if(o.red)return flBoneRoom(x,y,o,undefined,lplFront);
  return mn(flHilum(x,y,o),lplCord(x,y,-1000*sdf(o.sh,x/1000,y/1000)))
}
function lplPlasma(x,y,room,nodal){
  const patch=sstep(0.29,0.79,vnoise(x/119,y/116,14303));
  return mn(1,0.16+0.71*patch+(nodal?0.32*sstep(100,0,room):0))
}

// Resolve the two populations at their own pitches. Larger cells
// reserve their entire profile first. Negative radii distinguish the
// intermediate plasmacytoid cells from the mature plasma cells.
let lplSites=null;
function lplRadius(i,j,o,big){
  if(!lplSites){
    lplSites=new Float64Array(512*3);
    retainGeometry('lpl',()=>{lplSites=null})
  }
  const p=lplSites,k=3*((big?256:0)+((i+29*j)&255));
  if(p[k]===i&&p[k+1]===j)return p[k+2];
  const size=big?16.8:6.76,jit=big?0.64:0.84,seed=big?14304:14305,h=hi(i,j,seed),
    x=(i+0.5+((h&65535)/65536-0.5)*jit)*size,y=(j+0.5+((h>>>16)/65536-0.5)*jit)*size,
    room=lplRoom(x,y,o),z=h2(i,j,14306);
  let r=0;
  if(big){
    const f=lplPlasma(x,y,room,!o.red);
    if(room>6&&z<0.37+0.56*f){
      const plasma=h2(i,j,14307)<0.19+0.54*f;
      r=mn(cellInr(i,j,size,jit,seed)-0.12,(plasma?5.88:4.83)+0.91*h2(i,j,14308));
      if(room<r+4||r<4.68)r=0;
      if(!plasma)r=-r
    }
  }else if(room>3&&z<0.96){
    voro2(x,y,16.8,0.64,14304);
    const d=vF,d2=vF2,bi=wI,bj=wJ,rad=d<10?abs(lplRadius(vI,vJ,o,true)):0;
    if((!rad||d>rad+2.69)&&(d2>=10||d2>abs(lplRadius(bi,bj,o,true))+2.69))
      r=nucFit(i,j,size,jit,seed,2.74+0.39*h2(i,j,14309))
  }
  // The edge field is not an exact distance through a bend in a sinus
  // or around a spared fat cell. Keep whole profiles at those joins.
  const a=abs(r);
  if(a&&room<3*a&&(lplRoom(x-a,y,o)<0||lplRoom(x+a,y,o)<0||
    lplRoom(x,y-a,o)<0||lplRoom(x,y+a,o)<0))r=0;
  p[k]=i;p[k+1]=j;p[k+2]=r;
  return r
}
function lplSmall(dx,dy,i,j,px,o,border){
  const r=lplRadius(i,j,o,false);
  if(!r)return 0;
  const z=h2(i,j,14310),t=h2(i,j,14311)<0.14,b=0.83+0.16*z,
    h=nucl(dx,dy,r,b*r,1,0,px,2.13+0.39*z,0.21);
  if(nM>0.5&&px<1.7)gLab=LPL+(t?'T lymphocyte':'small B lymphocyte');
  if(nodeStain){
    if(stainMode==='pax5'&&!t||stainMode==='ki67'&&h2(i,j,14312)<0.048)
      oMarker=mx(oMarker,nM*(0.88+0.12*z));
    else if(stainMode==='bcl2'||(t?stainMode==='cd3'||stainMode==='cd5':stainMode==='cd20')){
      const edge=sMin(r+1.37-hyp(dx,dy/b),border+0.23,1.46);
      oMarker=mx(oMarker,lnDabProjection()?lnDab(dx,dy,r,edge+0.26,i,j,px):surfaceDAB(edge,px,z)*(1-nM))
    }
  }
  return h
}
// Eccentric nuclei, increasingly clumped peripheral chromatin and
// a paranuclear pale zone. An occasional invagination of cytoplasm
// filled with immunoglobulin gives the appearance of a nuclear inclusion.
function lplLarge(dx,dy,r,i,j,px){
  const plasma=r>0,a=h2(i,j,14313)*TAU,c=cos(a),s=sin(a),u=dx*c+dy*s,v=dy*c-dx*s,
    edge=abs(r)-hyp(u,v*1.11)+0.48*speck(gX/2.6,gY/2.6),cell=aa(edge,px),off=plasma?1.94:1.12,
    nr=mn(abs(r)-off-0.22,3.15+0.47*h2(i,j,14314)),z=h2(i,j,14315),
    hof=mmHof(u,v,1.8,0.88,px,i,j)*(plasma?1:0.44),
    kappa=!plasma||h2(i,j,14316)>0.035,dutcher=kappa&&z<0.052,
    h=plasma?mmClock(u-off,v,nr,a,px):nucl(u-off,v,nr,0.91*nr,1,0,px,2.28,0.31),
    n=nM,body=dutcher?n*aa(1.86-hyp(u-off+0.4,v-0.2),px):0;
  if(cell>0.5&&px<2.4)gLab=LPL+(body>0.5?'Dutcher body':plasma?'plasma cell':'plasmacytoid lymphocyte');
  oE=mix(oE,0.24-0.18*hof,cell)+0.68*body;
  oH=cell*(plasma?0.53:0.32)*(1-0.94*hof)*(1-n)+mix(h,0.18,body);
  if(!immuneStain)return;
  if(plasma)mmMark(edge,cell,n,hof,px,kappa,1,i,j);
  else if(stainMode==='cd20')oMarker=surfaceDAB(edge,px,z)*(1-n)*(0.37+0.55*z);
  else if(stainMode==='pax5')oMarker=(n-body)*(0.42+0.46*z);
  else if(stainMode==='kappa')oMarker=cell*(1-n)*(0.21+0.51*z)*(1-0.46*hof);
  if(stainMode==='kappa')oMarker=mx(oMarker,body);
  if(stainMode==='bcl2')oMarker=cell*lnDab(u-off,v,nr,edge,i,j,px)*(0.65+0.28*z);
  if(stainMode==='ki67'&&h2(i,j,14317)<0.026)oMarker=n-body
}
// Approximate coverage of each marker below the resolution of a
// single cell. The CD20 and plasma cell stains vary in opposite ways.
function lplMean(f){
  switch(stainMode){
    case 'cd20':return 0.319-0.168*f;
    case 'cd3':case 'cd5':return 0.055-0.026*f;
    case 'pax5':return 0.238-0.128*f;
    case 'ki67':return 0.011;
    case 'bcl2':return 0.422;
    case 'cd138':return 0.004+0.115*f;
    case 'kappa':return 0.026+0.138*f;
    case 'lambda':return 0.001+0.005*f;
    default:return 0
  }
}
function lplCells(x,y,px,o,room){
  const w=det(px,1.3,5.8),f=lplPlasma(x,y,room,!o.red),
    H=0.418-0.092*f,E=0.232+0.012*f;
  gLab=LPL+(o.red?'marrow infiltrate':'nodal infiltrate');
  if(w){
    oE=0.29+0.062*speck(x/4,y/4);
    voro(x,y,16.8,0.64,14304);
    const dx=vDx,dy=vDy,i=vI,j=vJ,d=vF,r=d<8?lplRadius(i,j,o,true):0;
    if(r&&d<abs(r)+0.41)lplLarge(dx,dy,r,i,j,px);
    else{
      voro2(x,y,6.76,0.84,14305);
      const bx=wDx,by=wDy,bi=wI,bj=wJ,d2=vF2,b=0.5*(d2-vF);
      let h=lplSmall(vDx,vDy,vI,vJ,px,o,b);
      if(d2<4.65)h=mx(h,lplSmall(bx,by,bi,bj,px,o,-b));
      if(nodeStain&&!nuclearStain&&!lnDabProjection())oMarker*=1-sstep(0.34,1.28,h);
      oH=h
    }
    oH*=1-0.14*sstep(0.4,1.4,px)-0.075*sstep(1.3,4,px)
  }
  const fade=detL(px,0.66,5.75),mean=immuneStain?lplMean(f):0;
  oH=mix(H,oH,w)+0.189*(1-w)*lowGrain(x,y);
  oE=mix(E,oE,w);oY=0.041*(1-w);
  if(immuneStain){
    if(nuclearStain)oH*=1-(1-fade)*(2.13+2.72*fade)*mean;
    else if(nodeStain)oMarker*=1+0.29*sstep(0.45,1.73,px);
    oMarker=mix(mean,oMarker,fade)
  }
}
function lplMarrow(x,y,px,d,o){
  const room=flBoneRoom(x,y,o,d,lplFront,px<3?2:0),rim=flRim;
  if(room<0)return false;
  if(px<5){
    ocNear=0;
    if(trabN(x,y)<0.155&&osteoclast(x,y,px,0.07,null,1.5,4,o.red))return;
    if(ocNear&&ocClear(x,y)<3.6)return false
  }
  lplCells(x,y,px,o,room);
  flRim=rim;flMarrowRim(px,0.29)
}
function lplNode(x,y,px,d,o){
  if(d>=0)return expandedNodeMargin(x,y,px,d,o);
  const dep=-1000*d,q=flHilum(x,y,o);
  if(q<0){lnHilum(x,y,px,q+750,o);return}
  if(dep<58){gLab=LPL+'capsule';fibroD(x,y,px,0.75,o,dep);return}
  const cord=lplCord(x,y,dep),w=mx(2,0.5*px),t=sstep(-w,w,cord);
  if(t>0)lplCells(x,y,px,o,mn(cord,q));
  if(t<1){
    if(t<0.5)gLab=LPL+(dep<106?'subcapsular sinus':'patent sinus');
    let h=0.036,e=0.113;
    if(px<5){
      voro(x,y,29,0.87,14318);
      const dx=vDx,dy=vDy,i=vI,j=vJ,cx=x-dx,cy=y-dy,z=h2(i,j,14319);
      if(z<0.52&&vF<8&&-1000*sdf(o.sh,cx/1000,cy/1000)>62&&lplRoom(cx,cy,o)< -10){
        const hist=z<0.31,a=h2(i,j,14321)*TAU,u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a);
        if(hist)e+=0.23*aa(7.3-hyp(u,1.22*v),px);
        h+=nucl(u,v+(hist?0.083*u*u:0),hist?3.9:2.65,hist?2.4:2.43,1,0,px,hist?1.53:2.32,hist?0.6:0.22)
      }
    }
    oH=mix(h,oH,t);oE=mix(e,oE,t);oY*=t;oMarker*=t
  }
}
