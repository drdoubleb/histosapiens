// Superficial spreading melanoma, lateral right upper arm. One population
// of large epithelioid melanocytes in the skin and the metastatic deposits.
// Decide the compartment at the cell's own centre. Keep that centre and
// the offsets even if the host border asks for another tessellation.
let melX=0,melY=0,melI=0,melJ=0,melGap=0,melRim=0;
const MEL_STEP=15.4,MEL_JIT=0.78;
function melSite(x,y){
  voro3((15*x+8*y)/17,(15*y-8*x)/17,MEL_STEP,MEL_JIT,3281);
  melX=x-(15*vDx-8*vDy)/17;melY=y-(15*vDy+8*vDx)/17;
  melI=vI;melJ=vJ;
  melGap=(vF2*vF2-vF*vF)/(2*hyp(vDx-wDx,vDy-wDy));
  const corner=mx(0,5.7-0.5*(vF3-vF2));
  melRim=sMin(9.22-vF,melGap-corner*corner/22.8,1.9)
}

// Pigment varies by region, then by cell. Fine melanin dust can
// coalesce into coarse brown clumps on one side of the nucleus.
function melCells(x,y,px,pigment,ready=false){
  // Approximate the transmitted light of entire fields sampled at
  // 0.25 um per pixel, from unpigmented to heavily pigmented.
  const detail=det(px,1.2,10),tint=sstep(-0.02,1.15,pigment),
    H=0.305+0.12*tint+(px>5&&px<200?0.095*lowGrain(x,y):0),
    E=0.279-0.028*tint,Y=0.021+0.15*tint;
  gLab='Melanoma · tumor nest';oR=0;oK=0;
  if(!detail){oH=H;oE=E;oY=Y;return}
  if(!ready)melSite(x,y);
  const i=melI,j=melJ,dx=x-melX,dy=y-melY,
    z=h2(i,j,3282),b=h2(i,j,3283),q=h2(i,j,3284),a=TAU*h2(i,j,3285),
    c=cos(a),s=sin(a),u=dx*c+dy*s,v=dy*c-dx*s,
    room=cellInr(i,j,MEL_STEP,MEL_JIT,3281),
    r=mn(room*0.98,4.18+2.38*z+2.21*z*z*z),h=r*(0.66+0.29*b),
    fine=det(px,0.45,2.65),grain=fine?speck(x*0.73,y*0.73):0,
    edge=sstep(-0.04,1.78,melRim+0.5*grain);
  oH=0.081+0.075*edge*b;oE=0.28+(0.031+0.19*q)*edge+0.085*grain;oY=0;
  let mask=0;
  if(room>5.48&&h2(i,j,3286)<0.0034){
    // Condensed chromatids parting in anaphase, without a nuclear rim.
    const t=v+0.17*u,p=abs(u)-2.6+0.058*t*t,
      n=speck(u*0.91,t*0.94),gap=1.78-hyp(p-0.58*n,0.44*t);
    mask=aa(gap+0.81*n+0.34*sin(4.3*t+2*u),px);
    oH+=(2.8+0.63*n)*mask;oE+=0.11;
    if(hyp(dx,dy)<5.2)gLab='Melanoma · mitotic figure'
  }else if(hyp(dx,dy)<r+0.51*px){
    // A shallow fold in the nuclear contour, and often one or two
    // prominent pink nucleoli against open chromatin.
    const k=v/h,l=u/r,d=hyp(l,k),bend=0.4*sstep(0.35,0.94,h2(i,j,3306))*sstep(0.49,0,abs(k+0.14))*sstep(0.12,0.74,l),
      rho=d+bend+0.038*grain;
    mask=aa((1-rho)*h,px);
    if(mask){
      const rim=sstep(0.68,0.99,rho+0.07*grain),ves=sstep(0.09,0.48,q),
        g=fine?speck(1.87*x-y,1.87*y+x):0;
      const dark=1.72-0.53*z,
        open=0.57+0.67*rim+0.26*b;
      oH+=mask*(mix(dark,open,ves)+fine*(0.39*grain+0.25*g+0.36*sstep(0.2,0.61,grain+0.28*g)));
      oE=mix(oE,0.16,mask);
      if(mask>0.44)gLab='Melanoma · atypical melanocyte';
      if(fine&&ves>0.3&&r>3.4){
        const off=0.65*(b-0.5),du=u+r*0.24,dv=v-h*off,
          dist=mn(hyp(du,dv),q>0.83?hyp(u-0.27*r,v+0.33*h)+0.34:100),
          dot=mask*fine*aa(mn(h*0.35,0.82+0.56*z)-dist+0.13*g,px);
        oH+=dot*(0.27+0.32*b);oE+=0.91*dot;oR=(0.41+0.56*z)*dot;
        if(dot>0.41)gLab='Melanoma · prominent nucleolus'
      }
    }
  }
  const amount=c01(pigment*1.49+1.15*(h2(i,j,3287)-0.61));
  if(amount&&mask<1&&gLab!=='Melanoma · mitotic figure'){
    const mottled=0.71*speck(x*0.35,y*0.35)+0.68*grain+0.74*speck(x*1.88,y*1.88),
      granules=sstep(0.71,1.75,mottled+0.91*amount+0.038*u),
      t=(1-mask)*amount*edge*mix(0.21*amount,granules,fine);
    oY=(1.40+0.65*sstep(0.95,0.3,px))*t;oK=0.90*t;
    if(t>0.27)gLab='Melanoma · melanin'
  }
  oH=mix(H,oH,detail)-(0.104+0.064*tint)*detail*(1-detail);oE=mix(E,oE,detail);
  oY=mix(Y,oY,detail);oK*=detail;oR*=detail
}

// The asymmetric vertical growth was placed between two sweat coils.
// The wider field includes the in situ shoulders and the reaction around
// the invasive front. Only the active case adds this outline to the skin.
function addMelPrimary(){
  const field=mkShape([-253,487.5,-250,487.5,-250,498.2,-253,498.2],1,0.25),
    edge=SP([[-252.8,491],[-252.08,490.65],[-251.86,491.14],[-251.09,491.53],
      [-250.94,491.94],[-250.63,492.23],[-250.62,492.87],[-250.88,493.33],
      [-250.84,494.05],[-251.48,494.21],[-251.69,494.94],[-251.93,495.43],
      [-252.71,495.9]],0.53,false,0.065);
  NEW(add('Skin',field,0,melSkin,{path:'mel',open:true,edge}))
}
function melLoad(y){return sstep(487940,488740,y)*sstep(497970,497230,y)}
function melThickness(y){return 1+melLoad(y)*(0.24+0.42*skinNoise(y/334,1,3288))}

// Kind at the cell centre. 1 dermal melanoma, 2 junctional nest,
// 3 pagetoid cell, 4 melanophage, 5 lymphocytes, 0 host. Cache the geometry, pigment
// and lymphocyte density by the two integer lattice coordinates only.
let melSites=null;
function melClass(o){
  const i=melI,j=melJ,k=((i+j*19)&255)*5;
  if(!melSites)melSites=new Float64Array(256*5);
  const p=melSites;
  if(p[k]===i&&p[k+1]===j)return k;
  const hash=hi(i,j,3281),
    u=(i+0.5+MEL_JIT*((hash&65535)/65536-0.5))*MEL_STEP,
    v=(j+0.5+MEL_JIT*((hash>>>16)/65536-0.5))*MEL_STEP,
    x=(15*u-8*v)/17,y=(15*v+8*u)/17,X=x/1000,Y=y/1000,
    depth=-1000*sdf(S.body,X,Y),load=melLoad(y),pick=h2(i,j,3289);
  p[k]=i;p[k+1]=j;p[k+2]=0;p[k+3]=0;p[k+4]=0;
  if(depth<28||depth>2110||!load)return k;
  let junc=depth-105;
  if(depth<430){
    const s=sarc(S.body,X,Y)*1000;
    skTk=melThickness(y);junc=depth-skinProfile(s,Y,0,false,1);skTk=1;
    if(depth<skSC+15)return k;
    const cluster=skinNoise(y/90,2,3290),
      breadth=load*(0.3+0.88*skinNoise(y/537,3,3291)),
      focus=sstep(0.35,0.86,cluster)*breadth;
    // Confluent runs of atypical single cells alternate with irregular
    // nests straddling the rete ridges. Isolated cells ascend well above
    // the basal layer, sometimes just below the granular layer.
    const base=sstep(-17-30*focus,-6,junc)*sstep(6+62*focus,0,junc);
    if(pick<base*(breadth+focus))p[k+2]=2;
    else if(junc< -13&&pick<load*(0.026+0.31*cluster*cluster))p[k+2]=3;
    if(junc<0&&!p[k+2])return k
  }
  const far=sdf(o.edge,X,Y),
    gap=-1000*far+174*(vnoise(x/231,y/273,3292)-0.5)+71*(vnoise(x/68,y/96,3293)-0.5),
    bulk=sstep(-108,195,gap),
    pig=c01(0.06+0.22*sstep(1090,128,depth)+1.39*(vnoise(x/493,y/594,3297)-0.31)
      +0.57*(vnoise(x/193,y/97,3298)-0.5));
  if(!p[k+2]&&gap> -108){
    // Sheets, smaller rounded nests, then single cells in the collagen.
    const group=0.52*vnoise(x/107,y/116,3294)+0.31*vnoise(x/59,y/48,3295)+
      0.17*vnoise(x/291,y/318,3296);
    const sheet=sstep(0.19,0.65,vnoise(x/332,y/372,3305));
    if(group+0.11*pick>0.81-(0.28+0.18*sheet)*bulk&&pick<0.32+1.27*bulk)p[k+2]=1
  }
  p[k+3]=p[k+2]===3?0.55*pig:pig;
  if(!p[k+2]){
    const cuff=sstep(249,61,abs(gap+34)),band=sstep(186,9,junc)*load,
      reactive=mx(mx(cuff,band),bulk*0.21)*(0.31+0.88*vnoise(x/100,y/178,3299));
    if(h2(i,j,3300)<reactive*(0.06+0.16*pig))p[k+2]=4;
    else if(h2(i,j,3304)<reactive*1.06)p[k+2]=5;
    p[k+4]=reactive
  }
  return k
}

// Suppress an underlying nucleus at its own centre if either of
// the two nearest melanocytes would overlap it.
function melCovered(x,y,o,r){
  melSite(x,y);
  const first=melClass(o);
  if(melSites[first+2])return true;
  if(melGap>=r)return false;
  const nx=x-(15*wDx-8*wDy)/17,ny=y-(15*wDy+8*wDx)/17;
  melSite(nx,ny);
  const second=melClass(o);
  return !!melSites[second+2]
}

function melStroma(x,y,px,o,load,kind){
  const d=-1000*gDb,detail=det(px,1,6.8);
  gLab=d<245?'Papillary dermis':'Reticular dermis';
  fibro(x,y,px,mix(0.46,0.74,sstep(158,360,d))-0.09*load,219);
  if(kind===4||kind===5){
    const u=x-melX,v=y-melY,angle=TAU*h2(melI,melJ,3301),
      a=u*cos(angle)+v*sin(angle),b=v*cos(angle)-u*sin(angle),
      room=cellInr(melI,melJ,MEL_STEP,MEL_JIT,3281),
      z=h2(melI,melJ,3302),grain=detail?speck(x*0.76,y*0.76):0;
    if(kind===4){
      // A small displaced nucleus beside a heap of coarser melanin.
      const body=sstep(-0.25,1.36,mn(melRim,8.95-hyp(a,b*1.15))+0.63*grain),
        r=mn(1,room/5.36),n=nucl(a+2.92*r,b,1.91*r,3.05*r,1,0,px,1.92,0.53),
        pigment=detail?body*(1-nM)*sstep(-0.26,0.77,grain+0.49*speck(x*0.34,y*0.34)+0.38*speck(x*1.78,y*1.64)+0.11+0.04*a):0;
      oH=mix(0.41,n+0.07*body,detail);oE=mix(0.47,mix(oE,0.29,body),detail);
      oY=mix(0.39,2.14*pigment,detail);oK=0.85*pigment*detail;
      if(body>0.5||!detail)gLab='Melanoma · melanophage'
    }else{
      // Variable singles and pairs of lymphocytes at the advancing edge.
      const r=mn(room,2.8+0.54*z),pair=room>5.99&&z<0.66,
        off=pair?abs(a)-room*0.5:a+0.64*(room-r)*(2*z-1),
        stain=nucl(off,b,0.93*r,r,1,0,px,2.18+0.32*z,0.11);
      oH=mix(pair?0.295:0.14,stain,detail);
      oE=mix(oE,0.22,detail*nM+(1-detail)*0.15);
      if(stain>0.5||!detail)gLab='Melanoma · lymphocytic infiltrate'
    }
  }else if(px<5&&oH>FIBH&&melCovered(x-vDx,y-vDy,o,6.6))oH=FIBH
}

function melSkin(x,y,px,d,o){
  const dep=-1000*gDb;
  if(dep>2150||y<487750||y>498020)return false;
  melSite(x,y);
  const k=melClass(o),p=melSites,kind=p[k+2];
  if(kind&&kind<=3){
    melCells(x,y,px,p[k+3],true);
    if(kind===3||kind===2){
      gLab=kind===3?'Melanoma · pagetoid spread':'Melanoma · junctional nest';
      const mask=det(px,1,6),cover=mask?sstep(-0.22,1.47,melRim+0.24*speck(x,y)):1;
      oE=mix(0.64,oE*(kind===3?1-0.55*mask:1),cover);
      oH=mix(0.131,oH,cover);oY*=cover;oR*=cover;oK*=cover
    }else{
      if(gLab==='Melanoma · tumor nest')gLab='Melanoma · dermal invasion';
      // Round exposed cytoplasm back from the collagen. Retain closely
      // apposed polygonal cells within the nest and the entire nucleus.
      if(px<5&&melRim<2.3&&oH<0.3){
        const rim=melRim;
        melSite(x-(15*wDx-8*wDy)/17,y-(15*wDy+8*wDx)/17);
        const next=melClass(o);
        if(!p[next+2]||p[next+2]>3){
          const w=det(px,1,5)*sstep(2.05,-0.12,rim+0.48*speck(0.54*x,0.54*y));
          oE=mix(oE,(0.44+0.23*sstep(165,360,dep))*(0.69+0.62*fibTex(x,y)),w);
          oH*=1-0.74*w;oY*=1-w;oK*=1-w
        }
      }
    }
    return
  }
  if(dep<246&&!kind){
    // Use the adjacent skin's own rete ridges and keratinocyte rows.
    // No surviving hair bulbs in the involved strip.
    skTk=melThickness(y);
    skin(x,y,px,dep,x/1000,y/1000,0,S.body,400);
    if(gLab==='Stratum spinosum'&&px<6&&oH>0.28){
      // Undo the superficial flattening used by skin() to locate the
      // actual centre of this keratinocyte in the same section.
      const z=dep-skSC,u=z+24*(1-1/(1+z/24))-vDy,
        dc=(u-48+hyp(u,48))*0.5;
      if(melCovered(x+dc-z,y+vDx,o,3.1))oH=0.12
    }else if((gLab==='Stratum basale'||gLab==='Melanocyte')&&px<5&&oH>0.35){
      const r=(skinProfile(sarc(S.body,x/1000,y/1000)*1000,y/1000,0,false,px)-dep)/hyp(1,skSlope),
        q=skRow-r*abs(skSlope)/6.5,v=r-3.85,t=(q-floor(q)-0.5)*6.5;
      if(melCovered(x+v,y+t,o,3.1))oH=0.18
    }
    skTk=1;
    if(gLab==='Capillary'&&melCovered(x+vDy,y+vDx,o,6.2)){
      oR=0;gLab='Papillary dermis'
    }
    if(gLab!=='Papillary dermis'&&gLab!=='Reticular dermis'&&gLab!=='Dermis')return;
    oH=0;oE=0;oY=0
  }
  melStroma(x,y,px,o,p[k+4],kind)
}
