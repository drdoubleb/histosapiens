// A medullary nodule expands the apex of the right adrenal. The two
// limbs remain below it, with the adrenal vein still leaving the hilum.
function addPheo(){
  NEW(add('Adrenal gland',EL(-62,684,12,16,0.36,0.4),0,pheoField,
    {path:'pheochromocytoma',tcl:pheoPrepare,cortex:{path:'pheochromocytoma'}}))
}
const PHEO='Pheochromocytoma · ';
function pheoPrepare(o){
  if(o.tumour)return;
  retainFields(o,'tumour');
  retainFields(o.cortex,'sh');
  const t=o.tumour=mkShape(crSpline([[-67.05,679.9],[-66.44,677.19],[-64.83,674.43],[-62.03,673.16],
    [-58.64,673.04],[-56.12,674.07],[-54.48,676.34],[-54.37,679.55],[-55.78,682.31],
    [-58.34,683.84],[-61.83,685.13],[-64.56,684.25],[-66.52,682.45]],true,0.19),2.6,0.104,true);
  // Trace the displaced capsule. Measure the depth of the cortical
  // zones in the space left between this surface and the tumor. Use
  // that same depth at the centers of the cells and their sinusoids.
  const rim=traceF((x,y)=>sMin(sdf(S.adR,x,y),sdf(t,x,y)-0.57-0.51*vnoise(x/3.1,y/3.4,13370),1.48),
    -73,671,-52,697,0.08,true);
  const sh=o.cortex.sh=mkShape(thin(rim,0.001),3,0.086,true);
  for(let j=0;j<sh.ny;j++)for(let i=0;i<sh.nx;i++){
    const k=i+j*sh.nx,d=sh.d[k];
    if(d>=-0.21||d<=-1.61)continue;
    const width=sdf(t,sh.x0+i*sh.h,sh.y0+j*sh.h)-d;
    if(width<1.61)sh.d[k]=-0.21+(d+0.21)*1.40/mx(0.42,width-0.21)
  }
}
function pheoField(x,y,px,d,o){
  const X=x/1000,Y=y/1000,edge=sdf(o.tumour,X,Y);
  if(edge>=0){
    const depth=sdf(o.cortex.sh,X,Y);
    if(depth>0){
      if(depth>0.117||edge>2.3)return false;
      fatLob(x,y,px,1000*depth);gOrg='Perirenal fat';return
    }
    // The normal medullary vein cache keys on position alone.
    if(depth< -1.7)adVI=1e9;
    adrenal(x,y,px,depth,o.cortex);
    if(depth< -1.7)adVI=1e9;
    if(edge<1.13&&depth< -0.085&&depth> -1.72&&px>1.4)gLab=PHEO+'compressed cortex';
    return
  }
  const inward=-1000*edge,band=pheoBand(x,y);
  if(inward<band){
    // Choose whole vascular profiles within the fibrous capsule.
    voro(x,y,103,0.87,13373);
    const r=9+32*h2(vI,vJ,13374);
    if(vF<r&&h2(vI,vJ,13375)<0.67){
      const u=x-vDx,v=y-vDy,z=-1000*sdf(o.tumour,u/1000,v/1000);
      if(z>r+2&&z+1.36*r<pheoBand(u,v)){
        const a=mn(r,cellInr(vI,vJ,103,0.87,13373)-0.35);
        if(vF<a){
          vesselRing(x,y,px,vDx,vDy,vF,a,2.1+0.16*a,13376);
          gLab=PHEO+'capsular vessel';return
        }
      }
    }
    fibroD(x,y,px,0.67,o.tumour,inward);
    gLab=PHEO+'fibrous capsule';return
  }
  pheoTumour(x,y,px,inward-band,o)
}
function pheoBand(x,y){
  return 218+147*vnoise(x/1860,y/1520,13371)+68*vnoise(x/362,y/547,13372)
}

// Rounded nests of small to medium cells. Intervening capillaries
// branch and narrow among bands of hyalinized and looser stroma.
function pheoNest(x,y){
  const u=0.8*x+0.6*y+25*sin(y/66)+14*(vnoise(x/51,y/44,13377)-0.5),
    v=0.8*y-0.6*x+31*sin(x/73)+14*(vnoise(x/48,y/51,13378)-0.5);
  unitBorder(u,v,91,0.97,13379,28,1);
  return vBS+3.57-14.1*vnoise(x/147,y/163,13380)
}
function pheoSept(x,y){return 2.28+3.81*vnoise(x/135,y/127,13382)}
// Keep nuclei and red cells intact where the capsule meets a nest.
function pheoFits(x,y,o,depth,r){
  return depth>13||-1000*sdf(o.tumour,x/1000,y/1000)-pheoBand(x,y)>r
}
function pheoTumour(x,y,px,depth,o){
  const fine=det(px,1.32,5.7),a=detL(px,6,47),
    tone=vnoise(x/123,y/143,13391)-0.5,
    // The MEN2 examples share the right adrenal architecture. Reserve
    // the conspicuous patches of clear cells for the VHL example.
    clear=pathOn('men2a')||pathOn('men2b')?0:sstep(0.43,0.82,0.71*vnoise(x/722,y/670,13381)+0.29*vnoise(x/285,y/327,13390));
  gLab=PHEO+'zellballen';
  if(a){
    const channel=pheoNest(x,y),sept=pheoSept(x,y);
    if(channel<0){
      gLab=PHEO+'capillary';
      let red=0;
      if(fine){
        voro(x,y,6.92,0.55,13383);
        const u=vDx,v=vDy,z=hi(vI,vJ,13384),gap=-pheoNest(x-u,y-v);
        if(gap>1.44&&(z&255)>28&&pheoFits(x-u,y-v,o,depth,5)){
          const a=0.8*u+0.6*v,b=0.8*v-0.6*u;
          red=redCut(b*vNx-a*vNy,a*vNx+b*vNy,px,3.21,z,mn(0.92,gap/4.6))
        }
      }
      oR=mix(0.32,1.94*red,fine)-0.15*fine*(1-fine);oE=0.078;oH=0.014
    }else if(channel<sept){
      gLab=PHEO+'fibrovascular septum';
      oE=0.65-0.27*vnoise(x/90,y/136,13385);
      let h=0;
      if(fine){
        voro(x,y,13.5,0.73,13386);
        const r=mn(5.3,cellInr(vI,vJ,13.5,0.73,13386)-0.2);
        h=nucl(vF,channel-1.36,r,1.14,1,0,px,2.1,0.19);
        if(nM>0.54)gLab=PHEO+'endothelium'
      }
      oH=mix(0.087,0.04+h,fine)
    }else pheoCells(x,y,px,fine,clear,tone,depth,o,channel-sept)
  }
  if(a<1){
    oH=mix(0.378-0.246*clear+0.16*tone*(1-clear),oH,a);
    oE=mix(0.411-0.213*clear+0.102*lowGrain(x,y),oE,a);
    oR=mix(0.049,oR,a);oY=0.018*(1-a);
    if(stainMode==='chga')oMarker=mix(0.456-0.112*clear+0.032*tone,oMarker,a);
    if(stainMode==='s100')oMarker=mix(0.023,oMarker,a)
  }
}
// Each nest has a variable number of sustentacular cells. Space their
// nuclei along the rim in the original coordinates of the rounded nest.
// Use the same arc to reserve their space at chromaffin cell centres.
function pheoArc(){
  const seed=hi(vI,vJ,13392),slots=6+(seed&3),
    t=(atan2(vDy,vDx)/TAU+0.5)*slots,k=floor(t);
  if(h2(k,seed,13393)>0.38)return PI;
  return (t-k-0.5+0.14*(h2(k,seed,13394)-0.5))*TAU/slots
}
// VHL-associated tumors can show amphophilic granular cells alongside
// clear ones. Vary stain uptake between nests and again from cell to cell.
function pheoCells(x,y,px,w,clear,tone,depth,o,edge){
  let e=0,h=0,s=0,sh=0,sn=0,m=0;
  if(w){
    // Slender supporting cells send tapering processes around the nests,
    // on the chromaffin side of the septum. The capillary lining stays separate.
    if(edge<7&&vF>6){
      const a=pheoArc(),t=vF*a;
      if(abs(a)<0.31&&abs(t)<18){
        const z=h2(vI,vJ,13395),tail=sstep(0.30,0.13,abs(a))*sstep(18,5,abs(t)),
          mid=1.95+0.46*sin(t*0.37+5*z),u=edge-mid,
          b=mn(4.12+1.23*z,0.211*vF),thick=1.36*sstep(1.35,0.12,abs(t)/b)+0.88*tail;
        if(thick>0){
          const f=sstep(0,8,depth)*sstep(6,14,vF);
          sh=f*nucl(u,t,1.48,b,1,0,px,2.08,0.21);sn=f*nM;
          s=mx(sn,f*line(abs(u),thick,px));
          if(s>0.5)gLab=PHEO+'sustentacular cell'
        }
      }
    }
    unitBorder(x,y,13.61,0.72,13387);
    const dx=vDx,dy=vDy,i=vI,j=vJ,q=h2(i,j,13388),z=h2(i,j,13389),
      r=mn(3.2+1.29*z,cellInr(i,j,13.61,0.72,13387)-0.24),
      pale=sstep(0.37,1.01,clear+0.49*(q-0.5));
    const grain=speck(x/1.17,y/1.23);
    e=(0.45+0.17*q+0.12*line(vB,0.44,px)+0.235*grain)*(1-0.71*pale);
    h=(0.341+0.202*z+0.248*tone+0.15*grain)*(1-0.89*pale);
    if(stainMode==='chga')m=chromogranin(x,y,px,s,0.735+0.185*z-0.135*pale+0.075*tone);
    if(pale>0.64&&s<=0.5)gLab=PHEO+'clear cytoplasm';
    if(r>2.41&&vF<r+px){
      const x0=x-dx,y0=y-dy,room=pheoNest(x0,y0)-pheoSept(x0,y0);
      if(room>1.36*r&&(room>1.36*r+3.65||abs(pheoArc())>0.39)&&pheoFits(x0,y0,o,depth,1.43*r)){
        const b=PI*q;
        const n=nucl(dx,dy,r,r*(0.78+0.21*q),cos(b),sin(b),px,1.88+0.45*z,0.49);
        h=h*(1-0.62*nM)+n;
        if(nM>0)h+=nM*det(px,0.37,1.95)*0.71*speck(x*1.09,y*1.15);
        e*=1-0.65*nM;
        m*=1-nM;
        if(nM>0.5)gLab=PHEO+'chromaffin tumor cell'
      }
    }
    if(s){e=mix(e,0.41-0.2*sn,s);h=mix(h,0.1,s)+sh}
  }
  if(stainMode==='chga')oMarker=mix(0.772-0.154*clear+0.065*tone,m,w);
  if(stainMode==='s100')oMarker=mix(0.034,0.82*s+0.13*sn,w);
  oH=mix(0.593-0.39*clear+0.22*tone*(1-clear),h,w)-0.129*w*(1-w)-0.029*w*sstep(0.45,1.42,px);
  oE=mix(0.515-0.367*clear,e,w)-0.034*w*sstep(0.46,1.69,px)
}
