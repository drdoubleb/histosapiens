// Typical nodular pattern of nodular lymphocyte-predominant Hodgkin
// lymphoma. The nodules extend deep into the node. The boundary is
// a change in lymphocyte populations, without the broad scars of cHL.
const NLP='NLPHL · ';
function lpField(x,y,room){
  const u=x+397*(vnoise(x/853,y/668,13711)-0.5)+114*(vnoise(x/180,y/223,13712)-0.5),
    v=y+374*(vnoise(x/721,y/679,13713)-0.5)+117*(vnoise(x/194,y/170,13714)-0.5);
  unitBorder(0.8*u-0.6*v,0.6*u+0.8*v,1302,0.86,13742,703,1);
  const r=476+366*h2(vI,vJ,13716),gap=217*vnoise(x/824,y/632,13717)-43;
  return sMin(room-73,sMin(vBS-gap,r-vF,198),144)
}
// Use the same large-cell sites as the cHL section for a matched view.
// Only some sites, well inside B-cell nodules, contain an LP cell.
function lpRadius(x,y,i,j,o){
  if(h2(i,j,13700)>0.46||lpField(x,y,flRoom(x,y,o))<39)return 0;
  return 9.47+1.81*h2(i,j,13701)
}
// Deep folds join several uneven lobes of a single vesicular nucleus.
// The smaller, basophilic nucleoli sit off-centre within those lobes.
function lpLarge(x,y,dx,dy,i,j,r,px){
  const a=TAU*h2(i,j,13702),c=cos(a),s=sin(a),u=11*(dx*c+dy*s)/r,v=11*(dy*c-dx*s)/r,
    edge=10.75-hyp(u+0.04*v,v*1.053)+1.56*(vnoise(x/4,y/5,13703)-0.5),m=aa(edge,px);
  if(!m)return;
  const z=h2(i,j,13704),k=3+floor(2*h2(i,j,13705));
  let d=2.75-hyp(u+0.39,v-0.55),n=0;
  for(let l=0;l<k;l++){
    const q=hi(i,j,13706+l),b=TAU*(l+(q&255)/574)/k,
      t=2.79+2.75*((q>>8)&255)/255,rr=2.86+1.88*(q>>>24)/255,
      du=u-t*cos(b),dv=v-t*sin(b);
    d=sMax(d,rr-hyp(du+0.12*dv,dv*(0.91+0.27*sin(b))),1.27);
    if(l===0||((q>>16)&255)<151)
      n=mx(n,aa(0.7+0.51*(q&255)/255-hyp(du-0.66*sin(b),dv+0.47*cos(b)),px))
  }
  d+=0.49*speck(x/3.6,y/3.2);
  const dist=mx(0.16,1-d/6.6),theta=atan2(v,u);
  const h=nucl(dist*cos(theta)*6.6,dist*sin(theta)*6.6,6.6,6.6,1,0,px,1.31+0.31*z,0.89),
    rim=det(px,0.53,2)*line(d,0.61,px);
  oE=mix(oE,0.222+0.07*speck(x/2,y/2)-0.094*nM,m);
  oH=0.105*m+h+nM*(0.65*rim+1.48*n);
  if(m>0.5)gLab=NLP+'LP cell';
  if(stainMode==='cd20')oMarker=m*(1-nM)*surfaceDAB(edge-0.26,px,0.6+0.4*z);
  if(stainMode==='pax5'||stainMode==='ki67'&&z>0.16)oMarker=nM*(0.998-0.44*n)
}

// Occasional histiocytes cluster among the lymphocytes. Outside the
// nodules allow small vessels and scattered CD30-positive immunoblasts.
function lpMedium(x,y,i,j,f){
  const z=h2(i,j,13721);
  if(z<0.032)return 7.5;
  if(z<0.33){
    const p=vnoise(x/96,y/83,13722);
    if(z<0.092+0.26*sstep(0.55,0.88,p))return 6.9
  }
  if(z>0.958&&f<0)return z>0.972?7.7:5.7;
  return 0
}
function lpOther(x,y,u,v,i,j,r,px){
  const a=h2(i,j,13723)*TAU,c=cos(a),s=sin(a),b=u*c+v*s,t=v*c-u*s;
  if(r===7.5){
    const v=t*(1.08+0.93*h2(i,j,13730)),rad=5.39+2.1*h2(i,j,13731),d=hyp(b,v);
    if(d<rad){
      oE=0;vesselRing(x,y,px,b,v,d,rad,1.54,i+7*j);gLab=NLP+'small vessel'
    }
  }else if(r===6.9){
    oH=0.057+nucl(b-0.64,t+1.06-0.127*b*b,4.01,2.68,1,0,px,1.52,0.78);
    oE=0.327+0.141*speck(x,y);gLab=NLP+'histiocyte'
  }else{
    const d=r-hyp(b,t*1.063)+0.45*speck(x/4,y/4);
    oH=lnActivatedCell(b,t,r,px,d,aa(d,px),1,r===5.7)
  }
}
function lpSmall(x,y,dx,dy,i,j,px,o,f,ring,ax,ay,ar,bx,by,br){
  if(br&&hyp(dx-bx,dy-by)<br+2.66)return 0;
  const gap=ar?hyp(dx-ax,dy-ay)-ar:80;
  if(gap<2.32)return 0;
  // Irregular, sometimes incomplete cuffs. Keep the T cells in their
  // original positions on the crowded small-cell lattice.
  const rosette=gap<7.7&&h2(i,j,13724)<ring*sstep(7.7,4.91,gap);
  const z=h2(i,j,13725),r=nucFit(i,j,5.71,0.79,13726,2.59+0.53*z),
    h=nucl(dx,dy,r,r*(0.82+0.17*z),1,0,px,2.01+0.51*z,0.19);
  if(nM>0.5&&px<1.7)gLab=NLP+(rosette?'rosetting T cell':'small lymphocyte');
  if(!nodeStain)return h;
  const field=abs(f)<125?lpField(x-dx,y-dy,flRoom(x-dx,y-dy,o)):f,
    isB=!rosette&&h2(i,j,13727)<0.132+0.711*sstep(-82,111,field);
  if(stainMode==='pax5'&&isB||stainMode==='ki67'&&h2(i,j,13728)<0.039){
    oMarker=mx(oMarker,nM*0.98)
  }else if(stainMode===(isB?'cd20':'cd3')||stainMode==='bcl2'||
      stainMode==='pd1'&&!isB&&(rosette||h2(i,j,13729)<(field>0?0.28:0.063))){
    const d=r+1.07-hyp(dx,dy*1.045);
    oMarker=mx(oMarker,stainMode==='bcl2'?0.8*aa(d,px+0.34):surfaceDAB(d,px,h2(i,j,13732)))
  }
  return h
}
function lpDetail(x,y,px,o,f){
  voro(x,y,89,0.56,3815);
  const ax=vDx,ay=vDy,i=vI,j=vJ,d=vF,ar=d<29?lpRadius(x-ax,y-ay,i,j,o):0;
  if(d<ar){lpLarge(x,y,ax,ay,i,j,ar,px);return}
  const ring=ar?0.38+0.65*h2(i,j,13708):0;
  voro(0.6*x+0.8*y,0.6*y-0.8*x,25,0.36,13720);
  const bx=0.6*vDx-0.8*vDy,by=0.8*vDx+0.6*vDy,bi=vI,bj=vJ,bd=vF;
  let br=0;
  if(bd<14){
    const u=x-bx,v=y-by;
    br=lpMedium(u,v,bi,bj,abs(f)<32?lpField(u,v,flRoom(u,v,o)):f);
    if(br){
      voro(u,v,89,0.56,3815);
      if(vF<24&&lpRadius(u-vDx,v-vDy,vI,vJ,o))br=0;
      if(bd<br){lpOther(x,y,bx,by,bi,bj,br,px);return}
    }
  }
  voro2(x,y,5.71,0.79,13726);
  const u=wDx,v=wDy,k=wI,l=wJ,q=vF2;
  let hn=lpSmall(x,y,vDx,vDy,vI,vJ,px,o,f,ring,ax,ay,ar,bx,by,br);
  if(q<4.95)hn=mx(hn,lpSmall(x,y,u,v,k,l,px,o,f,ring,ax,ay,ar,bx,by,br));
  if(nodeStain&&!nuclearStain)
    oMarker*=1-(stainMode==='bcl2'?sstep(0.14,1.18,hn):sstep(0.38,1.85,hn));
  oE+=0.105*secDetail*speck(x/3,y/3);
  oH=hn*(1-0.157*sstep(0.44,1.3,px)-0.071*sstep(1.3,3.7,px))
}
function lpMean(f){
  switch(stainMode){
    case 'cd20':return mix(0.068,0.442,f);
    case 'pax5':return mix(0.055,0.331,f);
    case 'cd3':return mix(0.462,0.096,f);
    case 'pd1':return 0.042;
    case 'bcl2':return 0.342;
    case 'ki67':return 0.017;
    case 'cd30':return 0.003*(1-f);
    case 'cd15':return 0.001*(1-f);
    default:return 0
  }
}
function expandedNodeMargin(x,y,px,d,o){
  // The expanding node flattens adipocytes and bends muscle bundles
  // against its capsule. End the displacement before the carotid sheath.
  sdfD(o.sh,x/1000,y/1000,d);
  const shift=258*(1-d/0.42)**2,u=x-shift*sgX,v=y-shift*sgY;
  bodyWall(u,v,px,sdf(S.body,u/1000,v/1000))
}
function lpNode(x,y,px,d,o){
  if(d>=0)return expandedNodeMargin(x,y,px,d,o);
  const depth=-1000*d,q=flHilum(x,y,o);
  if(q<0){lnHilum(x,y,px,q+750,o);return}
  if(depth<58){fibroD(x,y,px,0.71,o,depth);gLab=NLP+'capsule';return}
  const room=mn(depth-58,q),f=lpField(x,y,room),inside=sstep(-82,111,f),
    w=det(px,1.24,6.8),grain=lowGrain(x,y);
  gLab=NLP+(f>0?'B-cell nodule':'internodular zone');
  oE=0.248+0.056*grain;oH=0;
  if(w)lpDetail(x,y,px,o,f);
  const h0=0.545-0.041*inside;
  oH=mix(h0,oH,w)+0.094*grain+0.107-0.049*inside;
  oR*=w;oY+=0.043*(1-w);
  if(nodeStain){
    const mean=lpMean(inside);
    oMarker=mix(mean,oMarker,w);
    if(!nuclearStain){
      // Broader deposits need less compensation at intermediate power.
      const gain=stainMode==='cd3'?0.18:stainMode==='cd20'?0.24:0.43;
      oMarker*=1+gain*det(px,2.3,6.8)*sstep(0.36,1.9,px)
    }
    if(nuclearStain)oH*=1-mean*((1-w)*(1.56+2.52*w)+0.23*w*sstep(0.48,1.55,px))
  }
}
