// Systemic mastocytosis. Irregular groups of cells occupy selected marrow
// spaces in both iliac wings. The mineralized plates and their endosteum
// belong to bone(), as do osteoclasts and unoccupied marrow spaces.
const SM_LABEL='Systemic mastocytosis · ';
// Centre, major and minor radii in µm, then angle in radians.
const smFoci=[
  [123684,857730,380,215,0.30],[123886,857879,193,140,-0.83],
  [122568,857676,249,160,-0.51],[124835,857945,386,168,-1.28],
  [124047,858784,310,183,0.63],[123044,859051,197,157,-0.30],
  [125588,856838,312,138,0.76],[122867,856047,214,117,1.15],
  [-124340,857900,450,226,-0.69],[-124052,857977,202,161,0.27],
  [-124814,858790,243,147,1.12],[-123088,857886,267,220,0.70],
  [-122625,856798,289,145,0.38],[-125548,857044,199,152,-0.27]
];
function smDepth(x,y){
  let d=-1e5;
  for(let i=x>0?0:8;i<(x>0?8:smFoci.length);i++){
    const o=smFoci[i],a=x-o[0],b=y-o[1];
    if(abs(a)>o[2]+710||abs(b)>o[2]+710)continue;
    const c=cos(o[4]),s=sin(o[4]);
    d=mx(d,o[3]-hyp((a*c+b*s)*o[3]/o[2],b*c-a*s))
  }
  if(d< -210)return d;
  return d+95*(vnoise(x/154,y/135,13700)-0.5)+33*(vnoise(x/43,y/55,13701)-0.5)+15*(vnoise(x/19,y/16,13702)-0.5)
}
// Retain fat cells and megakaryocytes according to which side their
// centres lie on. Let the infiltrate extend between residual adipocytes.
const smHost={red:0.85,sh:null,flow:true};
function smEdge(x,y,d){
  if(d>95)return true;
  voro(x,y,78,0.9,36);
  if(h2(vI,vJ,37)<MWP&&vF<mwRad(vI,vJ)+1.4)return smDepth(x-vDx,y-vDy)>0;
  if(abs(d)<20){
    smHost.sh=mwSh;
    return marrowCordSide(x,y,smHost,d>0,smDepth,false)
  }
  return d>0
}
// Thin sinusoids still traverse some aggregates. Follow the same
// channels as in the surrounding cords and narrow them within the foci.
function smSinus(x,y,d){
  return mwChannel(x,y)+sstep(0,63,d)*(4.4+6.4*vnoise(x/145,y/99,13703))
}
// The red cells of the marrow around it, so that none is cut where a sinusoid runs on into the aggregate. Farther in, more of them fit its slender lumen.
function smBlood(x,y,px){
  const reach=3.45+0.55*px,a=floor((x+reach)/MWS),b=floor((y+reach)/MWS);
  let red=0;
  for(let j=floor((y-reach)/MWS);j<=b;j++)for(let i=floor((x-reach)/MWS);i<=a;i++){
    const h=hi(i,j,46),u=(i+(h&65535)/65536)*MWS,v=(j+(h>>>16)/65536)*MWS,dx=x-u,dy=y-v;
    if(dx*dx+dy*dy>reach*reach||h2(i,j,47)>=0.83)continue;
    const k=(i&127)|((j&7)<<7),r=mwSize(i,j,u,v,k,MWS);
    const d=smDepth(u,v),gap=smSinus(u,v,d);
    if(d>20?gap< -0.5:r&&mwSD[k]< -2.7&&gap< -1.2)red+=1.48*redFree(dx,dy,px,d>20?mn(3.2,0.95-gap):mn(mn(3.45,r),0.75-gap),hi(i,j,49))
  }
  return red
}
function smGranules(x,y,px,z){
  const w=det(px,0.35,1.52);
  if(!w)return z;
  voro(x,y,0.93,1,13717);
  const r=0.056+0.203*z+0.198*h2(vI,vJ,13718),grain=aa(r-vF,px+0.168);
  return mix(z,0.12*z+1.81*grain,w)
}
// A few small, well-granulated mast cells in the adjacent cords
// retain tryptase without the CD25 of the aggregates.
function smSolitary(x,y,px,dx,dy,r,c){
  const n=nucl(dx,dy,r,0.9*r,1,0,px,1.95,0.28),g=smGranules(x,y,px,0.88);
  if(stainMode==='tryptase')oMarker=c01(0.64+0.39*g)*c*(1-nM);
  return mx(n,(0.26+0.43*g)*c)
}
// Each centre owns a nucleus and a rim of cytoplasm. Cache its size,
// orientation, cell type and granularity, independent of zoom and stain.
const SMS=10.65,smSites=new Float64Array(128*10);
function smSite(i,j,x,y,k){
  const p=smSites;
  p[k]=i;p[k+1]=j;p[k+2]=0;
  const d=smDepth(x,y),n=trabN(x,y);
  if(d<3||n<0.07)return;
  const wall=n<0.116?trabD(x,y,0.07,n)-liningWidth(x,y):1e3,sinus=smSinus(x,y,d),
    room=mn(wall,mn(sinus,1.05*d));
  if(room<2.8)return;
  if(d<95){
    voro(x,y,78,0.9,36);
    if(h2(vI,vJ,37)<MWP&&vF<mwRad(vI,vJ)+4.2&&smDepth(x-vDx,y-vDy)<0)return;
    if(d<60){
      voro(x,y,200,0.9,38);
      if(vF<26&&h2(vI,vJ,39)<0.9&&cellInr(vI,vJ,200,0.9,38)>23&&
        smDepth(x-vDx,y-vDy)<0&&trabN(x-vDx,y-vDy)>0.15&&fatRoom(x-vDx,y-vDy)>3)return
    }
  }
  const f=vnoise(x/78,y/85,13704),z=h2(i,j,13705),q=h2(i,j,13706),
    eos=0.019+0.071*sstep(0.33,0.91,f),
    lymph=0.092+0.42*sstep(0.64,0.96,vnoise(x/90,y/104,13707)),
    kind=z<eos?3:z<eos+lymph?4:q<0.33?2:1,
    a=5.8*vnoise(x/143,y/103,13708)+(h2(i,j,13709)-0.5)*(kind===1?1.95:TAU),
    ca=cos(a),sa=sin(a),g=h2(i,j,13710),
    ra=kind===1?4.12+1.61*q:kind===2?3.1+0.94*g:kind===3?4.51:3.08,
    rb=kind===1?1.86+0.75*g:kind===2?2.89+0.6*q:kind===3?2.63:2.92;
  // Limit nuclear profiles along the direction of each close neighbour.
  let fit=mn(1,(room-0.24)/ra);
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    if(!a&&!b)continue;
    const h=hi(i+a,j+b,13711),dx=SMS*(i+a+0.5+0.88*((h&65535)/65536-0.5))-x,
      dy=SMS*(j+b+0.5+0.88*((h>>>16)/65536-0.5))-y,l=dx*dx+dy*dy;
    if(l<114)fit=mn(fit,0.505*l/hyp(ra*(dx*ca+dy*sa),rb*(dy*ca-dx*sa)))
  }
  if(fit<0.63)return;
  p[k+2]=kind;p[k+3]=ca;p[k+4]=sa;p[k+5]=ra*fit;p[k+6]=rb*fit;p[k+7]=g;
  p[k+8]=mn(room,(kind===1?9.51+1.32*q:kind===3?5.94:kind===4?3.87:6.32+1.35*g)*sqrt(fit));
  p[k+9]=mn(room,(kind===1?3.69+0.98*g:kind===2?5.31+0.88*g:p[k+8])*sqrt(fit));
  // Beside marrow that stays, the cell is smaller, or missing if it still does not fit.
  if(d<34)for(let n=0;n<10;n++){
    const u=0.95*p[k+8]*cos(n*PI/5),v=0.95*p[k+9]*sin(n*PI/5),X=x+u*ca-v*sa,Y=y+u*sa+v*ca;
    if(smEdge(X,Y,smDepth(X,Y)))continue;
    if((fit*=0.86)<0.63){p[k+2]=0;return}
    for(let m=5;m<10;m++)if(m!==7)p[k+m]*=0.86;
    n=-1
  }
}
// With eccentric ovoid nuclei, a pointed tail of cytoplasm and variable
// granulation, the mast cells sweep in short bundles between collagen fibres.
function smCells(x,y,px){
  const reach=12.5,ix=floor((x+reach)/SMS),iy=floor((y+reach)/SMS),p=smSites;
  let first=-1e3,second=-1e3,key=-1,u=0,v=0,rim=0;
  for(let j=floor((y-reach)/SMS);j<=iy;j++)for(let i=floor((x-reach)/SMS);i<=ix;i++){
    const h=hi(i,j,13711),cx=SMS*(i+0.5+0.88*((h&65535)/65536-0.5)),
      cy=SMS*(j+0.5+0.88*((h>>>16)/65536-0.5)),dx=x-cx,dy=y-cy;
    if(dx*dx+dy*dy>154)continue;
    const k=((i+21*j)&127)*10;
    if(p[k]!==i||p[k+1]!==j)smSite(i,j,cx,cy,k);
    const kind=p[k+2];
    if(!kind)continue;
    const a=dx*p[k+3]+dy*p[k+4],b=dy*p[k+3]-dx*p[k+4],ra=p[k+8],rb=p[k+9],
      w=kind===1?0.122:kind===2?0.11:0,t=a/ra-w,
      s=b/rb+0.72*(p[k+7]-0.5)*t*t,
      gap=(1-sqrt(t*t+s*s*(1+(kind===1?1.77:0)*t*t)))*rb,
      q=hyp(a/p[k+5],b/p[k+6]),
      e=gap+6.3*sstep(1.54,1,q);
    if(e>first){second=first;first=e;rim=gap;key=k;u=a;v=b}
    else second=mx(second,e)
  }
  if(key<0||rim< -0.6*px)return;
  const k=key,kind=p[k+2],q=p[k+7],d=mn(rim,(first-second)*0.46)+
      det(px,0.5,2)*(0.49*speck(x*0.49,y*0.47)+0.24*speck(x,y)),
    c=aa(d,px);
  if(!c)return;
  if(kind===3){
    const f=6.3/p[k+8];
    oE*=1-c;oH*=1-c;
    leuko(f*u,f*v,f*hyp(u,v),px*f,0.945+0.046*q);
    if(c>0.5)gLab=SM_LABEL+'eosinophil';
    return
  }
  const n=nucl(u,v+(kind===1?0.81*(q-0.5)*u*u/13:0),p[k+5],p[k+6],1,0,px,
    kind===4?2.68:1.58+0.67*q,kind===4?0.1:0.32+0.31*q);
  if(kind===4){
    oE=mix(oE,0.19,c);oH=mx(n,mix(oH,0.21,c));
    if(c>0.5)gLab=SM_LABEL+'lymphocyte';
    return
  }
  const grain=smGranules(x,y,px,0.24+0.72*q),edge=line(abs(d),0.5,px);
  oE=mix(oE,0.32+0.14*edge-0.09*nM+0.08*speck(x*1.3,y*1.3),c);
  oH=mx(n,mix(oH,immuneStain?0.039:0.135+0.062*q+0.21*grain,c));
  if(stainMode==='tryptase')oMarker=c*(1-nM)*c01(0.27+0.53*q+0.38*grain+0.23*speck(x*0.74,y*0.63));
  if(stainMode==='cd25')oMarker=c*(1-nM)*surfaceDAB(d-0.28,px,h2(p[k],p[k+1],13726));
  if(c>0.5)gLab=SM_LABEL+(kind===1?'spindled mast cell':'ovoid mast cell')
}
function smAggregate(x,y,px,d){
  if(px<30){
    if(d< -95||!smEdge(x,y,d))return false;
    if(d<58){
      voro(x,y,200,0.9,38);
      if(vF<21&&h2(vI,vJ,39)<0.9&&cellInr(vI,vJ,200,0.9,38)>23){
        const u=x-vDx,v=y-vDy;
        if(smDepth(u,v)<0&&trabN(u,v)>0.15&&fatRoom(u,v)>3)return false
      }
    }
    if(ocNear&&ocClear(x,y)<1)return false
  }else if(d<0)return false;
  const e=oE,h=oH,r=oR,w=det(px,1.45,6.1),
    tone=0.079*(vnoise(x/71,y/73,13712)-0.5)+0.091*lowGrain(x,y);
  gLab=SM_LABEL+'mast cell aggregate';
  oE=0;oH=0;oR=0;
  if(w){
    const u=0.68*x+0.74*y+15*vnoise(x/68,y/82,13713),
      fib=vnoise(x/135,y/112,13714);
    oE=0.274+fib*(0.171+0.54*(vnoise(u/3,(x-y)/54,13715)-0.5))+0.104*speck(x/4,y/4);
    oH=0.064;
    const gap=smSinus(x,y,d),m=aa(-gap,px);
    if(m){
      oE=mix(oE,0.093,m);oH*=1-m;oR=smBlood(x,y,px)*m;
      if(m>0.5)gLab=SM_LABEL+'narrowed sinusoid'
    }else smCells(x,y,px)
  }
  oE=e+mix(0.294,oE,w);oH=h+mix((immuneStain?0.235:0.341)+tone,oH,w)-0.061*w*(1-w);oR=r+mix(0.032,oR,w);
  if(stainMode==='tryptase')oMarker=mix(0.294+tone,oMarker,w);
  if(stainMode==='cd25'){
    // As pixels widen, each profile includes both membrane and pale nucleus.
    oMarker=mix(0.23+tone,oMarker*(1+0.16*sstep(0.5,2,px)),w)
  }
  return true
}

// A flat macule on the left flank. Retain native papillary capillaries,
// adnexa and the epidermal profile. Recruit cells around the small vessels
// and in looser groups between superficial collagen bundles.
function smMacule(y){return sstep(1810,1320,abs(y-693100))}
function smSkin(x,y,px,s,dep,dd,load){
  const w=det(px,1.6,7),depth=sstep(364,61,dd);
  if(!depth)return;
  let m=0,n=0,grain=0,around=0;
  if(w){
    voro(s,dep,11.9,0.66,13721);
    const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF,
      a=s-dx,b=dep-dy,h=h2(i,j,13722),
      gap=b-skinProfile(a,y/1000,0,false,px),slope=hyp(1,skSlope);
    // Use the same vessels as skin(), measured at the centre of each
    // candidate cell. Keep its whole nucleus out of the capillary wall.
    voro(a,b,75,0.9,221);
    const cd=b-vDy-skinProfile(a-vDx,y/1000,0,false,px),
      cap=h2(vI,vJ,222)<0.35&&cd<110&&cd>10*hyp(1,skSlope),room=cap?vF-6:1e3;
    around=cap?sstep(55,12,room):0;
    // Project the small offset in arc and depth onto the gently sloping
    // flank to compare each centre with the resident fibroblasts.
    const cx=x-0.094*dx+0.996*dy,cy=y-0.996*dx-0.094*dy,
      count=smMacule(cy)*sstep(352,65,gap)*mx(0.094+0.35*sstep(0.38,0.79,vnoise(a/92,b/68,13723)),1.05*around);
    if(h<count&&room>4.7&&gap>7*slope){
      const q=h2(i,j,13724),r=mn(6.2+0.92*q,mn(room,cellInr(i,j,11.9,0.66,13721)-0.13));
      voro(cx,cy,36,0.9,909);
      if(r>3.61&&f<r+px*0.5&&(vF>6.7+r||h2(vI,vJ,910)>=0.45)){
        const tilt=PI*h2(i,j,13725),c=cos(tilt),t=sin(tilt),u=dx*c+dy*t,v=dy*c-dx*t;
        m=aa(r-hyp(u,v*(1+0.61*q))+0.36*speck(x/1.84,y/1.39),px);
        n=nucl(u-0.81,v,0.58*r,0.47*r/(1+0.43*q),1,0,px,1.81+0.39*q,0.38);
        grain=smGranules(x,y,px,0.48+0.52*q);
        if(m>0.5)gLab=SM_LABEL+(around>0.26?'perivascular mast cell':'interstitial mast cell')
      }
    }
  }
  const wide=load*depth*(1-w);
  oE=mix(oE,0.336,w*m)*(1-0.078*wide);
  oH=mix(oH,mx(n,immuneStain?0.044:0.186+0.37*grain),w*m)+0.115*wide;
  if(stainMode==='tryptase')oMarker=w*m*(1-nM)*c01(0.46+0.43*grain+0.2*speck(x*0.67,y*0.78))+0.079*wide;
  if(wide>0.45)gLab=SM_LABEL+'dermal infiltrate'
}
