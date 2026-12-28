// Pulmonary tuberculosis. The culling ellipse lies entirely inside the
// right upper lobe. Distances below are micrometers from the main focus.
// Each lobule has an outer limit and an independent necrotic center.
// Some satellite granulomas have no necrosis in this plane of section.
const tbFoci=[
  // x, y, radius, y scale, radius of caseation, eccentricity x and y
  [0,0,1320,1.18,860,45,-38],
  [-1110,502,886,0.88,567,-82,46],
  [-555,-906,730,1.17,381,11,45],
  [884,753,521,0.93,131,63,-29],
  [-1797,943,389,1.13,0,0,0],
  [-1372,-446,461,0.92,146,-21,-5],
  [2020,-387,709,1.19,354,39,4],
  [2265,85,385,1,0,0,0],
  [-1477,-1916,573,0.85,248,-24,12],
  [1219,-1762,321,1.33,0,0,0],
  [458,2136,543,0.82,147,-53,71],
  [860,2413,312,1,0,0,0],
  [2736,1682,278,0.95,0,0,0],
  [-2336,-874,371,1.28,0,0,0]
];
let tbDepth=0,tbLive=0;
function tbZones(u,v){
  let margin=-1e4,core=-1e4;
  for(const f of tbFoci){
    const a=u-f[0],b=v-f[1],r=f[2];
    if(abs(a)>r+275||abs(b)>r/f[3]+275)continue;
    margin=sMax(margin,r-hyp(a,b*f[3]),196);
    if(f[4])core=sMax(core,f[4]-hyp(a-f[5],(b-f[6])*f[3]),147)
  }
  if(margin< -145){tbDepth=margin;return}
  const rough=52*(vnoise(u/116,v/121,7001)-0.5)+19*(vnoise(u/33,v/29,7002)-0.5);
  tbDepth=margin+rough+154*(vnoise(u/290,v/238,7003)-0.5);
  tbLive= -core+rough+163*(vnoise(u/269,v/345,7004)-0.5)
}
// Select Langhans giant cells by the location of their centers within
// viable epithelioid tissue. Use the same border when placing neighbors.
let tbGX=0,tbGY=0,tbCa=0,tbSa=0,tbRad=0,tbRatio=0,tbKey=0;
function tbGiant(u,v){
  voro(u,v,142,0.43,7010);
  if(vF>51||h2(vI,vJ,7007)>0.19)return false;
  tbGX=u-vDx;tbGY=v-vDy;
  tbZones(tbGX,tbGY);
  if(tbDepth<156||tbLive<55)return false;
  const a=TAU*h2(vI,vJ,7012);
  tbCa=cos(a);tbSa=sin(a);tbRad=27+10*h2(vI,vJ,7013);
  tbRatio=1.08+0.28*h2(vI,vJ,7014);tbKey=hi(vI,vJ,7015);
  return true
}
function tbGiantEdge(u,v){
  const dx=u-tbGX,dy=v-tbGY,a=tbCa*dx+tbSa*dy,b=(tbCa*dy-tbSa*dx)*tbRatio;
  return tbRad-hyp(a,b)+7*(vnoise(u/11,v/12,7016)-0.5)+2.5*(vnoise(u/4,v/4,7017)-0.5)
}
const tbLabel='Tuberculosis · ';
function tbLanghans(u,v,px,edge){
  const dx=u-tbGX,dy=v-tbGY,x=tbCa*dx+tbSa*dy,y=tbCa*dy-tbSa*dx,
    w=det(px,1.4,5.8),b=tbRad*0.695,span=3.48+1.36*h2(tbKey,1,7018),
    theta=atan2(y*tbRatio,x),n=floor(span*b/8.45),step=span/(n-1);
  let h=0;
  if(w){
    // A peripheral arch of similar oval nuclei, its open side determined
    // independently for each cell. Test both neighbors at a sector edge.
    const k=floor((theta+span*0.5)/step);
    for(let j=mx(0,k-1);j<=mn(n-1,k+2);j++){
      const t=h2(tbKey,j,7019),a=step*(j+0.47*(t-0.5))-span*0.5,
        r=b+6.4*(h2(tbKey,j,7020)-0.5),
        p=x-r*cos(a),q=y-r*sin(a)/tbRatio,f=a+1.25*(h2(tbKey,j,7021)-0.5);
      h=mx(h,nucl(p,q,3.49+0.61*t,2.57+0.56*t,-sin(f),cos(f),px,1.78+0.52*t,0.49))
      // A smaller nucleus may be crowded inside the principal arc.
      if(t>0.74&&j%2===0){
        const l=a+0.37*step,z=r-8.64;
        h=mx(h,nucl(x-z*cos(l),y-z*sin(l)/tbRatio,3.4,2.48,
          -sin(a),cos(a),px,1.93,0.4))
      }
    }
  }
  const grain=secDetail?speck(u/2,v/2):0,
    vac=secDetail?sstep(0.77,0.91,vnoise(u/4,v/4,7022))*secDetail:0,
    e=0.647+0.14*grain+0.22*(vnoise(u/10,v/10,7023)-0.5)-0.36*vac+0.089*sstep(5,0,edge);
  const c=aa(edge,px+1.04)*detL(px,5,31);
  oE=mix(oE,e,c);oH=mix(oH,0.036+mix(0.176,h,w),c);
  if(c>0.5)gLab=tbLabel+'Langhans giant cell'
}
// Epithelioid histiocytes. Groups of vesicular, folded nuclei stream
// together through pale cytoplasm. Nuclear details fade into their mean.
function tbHistiocytes(u,v,px,giant,share){   // share: how much of this is mixed in, where the lymphocytes begin
  const w=det(px,1.16,5.86);
  let h=0,e=0.411;
  if(w){
    voro(u,v,12.28,0.75,7030);
    const i=vI,j=vJ,x=u-vDx,y=v-vDy,t=h2(i,j,7031),
      r=mn(4.0+1.84*t,cellInr(i,j,12.28,0.75,7030)),
      a=5.83*vnoise(x/68,y/55,7032)+1.42*(h2(i,j,7033)-0.5),
      p=vDx*cos(a)+vDy*sin(a),q=vDy*cos(a)-vDx*sin(a),
      bend=(h2(i,j,7034)-0.5)*0.135;
    if(t<0.91&&(!share||cellOnce(i,j,7030,x,y,tbEpithelioid))&&(!giant||tbGiantEdge(x,y)< -r)){
      if(t<0.12)h=nucl(p,q,mn(r,2.94),mn(r,2.58),1,0,px,2.44,0.18);
      else{
        const b=mn(2.47+1.05*h2(i,j,7035),0.94*r);
        h=nucl(p,q+bend*(p*p-5),r,b,1,0,px,1.73+0.19*t,0.47+0.39*t);
        if(t>0.47&&r>3.9&&px<1.1)
          h+=1.04*aa(0.71-hyp(p-0.93,q-0.08),px)*det(px,0.5,1.1)
      }
      if(share)h/=share
    }
    e+=w*(0.091*(t-0.5)*sstep(6,1,vF)+0.24*(vnoise(u/6,v/5,7036)-0.5)+0.076*speck(u/2,v/2))
  }
  oE=e;oH=0.044+mix(0.198,h,w)-0.062*w*(1-w);
  // Stromal and cellular variation remains visible after the outlines
  // start to merge, and resolves gradually into the nucleated field.
  const tint=vnoise(u/51,v/49,7037)-0.5;
  oH*=1+0.47*tint;
  oH+=0.19*lowGrain(u,v);
  oE+=0.134*tint
}
function tbCaseum(u,v,px,live,m){
  // Fine eosinophilic granules and scattered fragments of nuclei
  // increase in density along the edge of the necrotic zone.
  const rim=sstep(-172,-13,live),w=det(px,0.66,3.18);
  let h=0,e=0.499+0.157*(vnoise(u/102,v/93,7041)-0.5);
  if(secDetail){
    e+=secDetail*(0.213*speck(u/3.4,v/3.4)+0.157*speck(u/1.1,v/1.1)+
      0.088*speck(u*2.3,v*2.3)+0.16*(vnoise(u/19,v/14,7042)-0.5));
    if(w){
      voro(u,v,5.57,0.92,7043);
      if(h2(vI,vJ,7044)<0.08+0.30*rim){
        const a=PI*h2(vI,vJ,7045),t=h2(vI,vJ,7046),
          p=cos(a)*vDx+sin(a)*vDy,q=cos(a)*vDy-sin(a)*vDx;
        h=aa(0.37+t*0.52-hyp(p*0.61,q)+0.41*speck(u*1.4,v*1.4),px)*(0.56+1.24*t)
      }
    }
  }
  const grain=lowGrain(u,v);
  oE=mix(oE,e+0.173*grain,m);oH=mix(oH,0.031+mix(0.006+0.023*rim,h,w),m)
}
// How far the lymphocytes of the cuff (tbLy) and the fibrous rim (tbFi) have taken over at a place, and a slow variation (tbVa).
let tbLy=0,tbFi=0,tbVa=0;
function tbLayers(u,v){
  tbVa=vnoise(u/87,v/80,7051);
  tbLy=sstep(195,79,tbDepth+91*(tbVa-0.5));
  tbFi=sstep(80,16,tbDepth+64*(vnoise(u/112,v/147,7052)-0.5))
}
// Which cells stand is settled at the middle of each. Where the cuff meets the epithelioid cells the two mingle in small groups.
function tbGroup(u,v){return 0.05+0.9*sstep(0.2,0.8,vnoise(u/15,v/15,7055))}
function tbLymphs(){return (0.60+0.39*tbVa)*(1-0.81*tbFi)*sstep(3,18,tbDepth)}
function tbLymphocyte(u,v,i,j){tbZones(u,v);tbLayers(u,v);return tbDepth>4.5&&tbLy>tbGroup(u,v)&&h2(i,j,7056)<1.17*tbLymphs()}   // (this makes up for those that no longer fit)
function tbEpithelioid(u,v){tbZones(u,v);tbLayers(u,v);return tbLy<=tbGroup(u,v)}
function tbLung(x,y,px){
  const u=x+95100,v=y-331950;
  tbZones(u,v);
  const depth=tbDepth,live=tbLive;
  if(depth<=0)return false;
  tbLayers(u,v);
  const vari=tbVa,lymph=tbLy,fiber=tbFi,density=tbLymphs(),
    nec=sstep(43,-23,live+0.23*px*(vari-0.5));
  gLab=tbLabel+(nec>0.5?'caseous necrosis':fiber>0.5?'fibrous rim':
    lymph>0.5?'lymphocytic cuff':'epithelioid histiocytes');
  const giant=px<31&&depth>99&&live>0&&tbGiant(u,v);
  if(nec<1){
    if(lymph<1)tbHistiocytes(u,v,px,giant,1-lymph);
    if(lymph>0){
      const e=oE,h=oH;oE=0;oH=0;
      if(fiber>0){
        if(px<CELL_PX)cellEdge=true;   // (the fibroblasts at both borders of the rim are whole)
        nM=0;fibro(x,y,px,0.68,7053);
        oE*=fiber;oH*=mx(fiber,px<5?nM:0)
      }
      cellsBy(u,v,px,7.36,density,3.12,2.48,0.14,7054,tbLymphocyte,1/lymph);
      oE=mix(e,oE+0.298*(1-fiber),lymph);
      // Preserve the light that passes between nuclei at low power.
      if(stainMode==='afb')oH*=1-0.23*sstep(0.48,4,px);
      oH=mix(h,oH+0.048*(1-fiber),lymph)
    }
  }
  if(nec>0)tbCaseum(u,v,px,live,nec);
  if(giant){
    const edge=tbGiantEdge(u,v);
    if(edge> -16)tbLanghans(u,v,px,edge)
  }
  if(stainMode==='afb'&&px<2&&live<21&&live> -126){
    tbRods(u,v,px);
    if(oMarker>0.43)gLab='Acid-fast bacillus'
  }
}
// Ziehl–Neelsen teaching view. Only points occupied by acid-fast rods
// take up carbol fuchsin. Methylene blue counterstains the entire slide.
// Slightly curved, intermittently beaded rods are much smaller than a
// lymphocyte nucleus. Their locations are fixed as the user pans or zooms.
function tbRod(dx,dy,angle,half,px){
  const c=cos(angle),s=sin(angle),d=dx*c+dy*s,
    a=dy*c-dx*s-0.052*d*d,dist=hyp(mx(0,abs(d)-half),a),
    bead=det(px,0.18,0.58)*sin(8.2*d+angle);
  oMarker=mx(oMarker,line(dist,0.237+0.041*bead,px+0.058)*
    det(px,0.62,2)*(0.917+0.083*bead))
}
function tbRods(u,v,px){
  // One teachable field amid a sparse distribution in necrotic debris.
  if(abs(u-848)<21&&abs(v-93)<22){
    tbRod(u-848,v-93,-0.97,1.536,px);
    tbRod(u-850.57,v-94.23,-1.31,1.16,px);
    tbRod(u-836.4,v-82.51,0.47,1.42,px);
    tbRod(u-840.5,v-109.74,1.97,1.11,px)
  }
  voro(u,v,212,0.82,7055);
  if(vF<4&&h2(vI,vJ,7056)<0.23)
    tbRod(vDx,vDy,TAU*h2(vI,vJ,7057),0.935+0.76*h2(vI,vJ,7058),px)
}
function tbColor(){
  const h=oH+0.31*oE+0.16*oR,m=oMarker;
  cR=mix(241*exp(-0.93*h-oK-0.19*oY),196,m);
  cG=mix(247*exp(-0.55*h-oK-0.33*oY),11,m);
  cB=mix(252*exp(-0.29*h-oK-0.76*oY),71,m)
}
