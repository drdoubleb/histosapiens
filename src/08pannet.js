// Three separate well-differentiated pancreatic neuroendocrine tumors.
// The two larger profiles sit on opposite sides of the patent main duct.
function panNetLesions(pan){
  function nodule(sh,ext,band){
    const o=NEW({name:'Pancreas',sh,ext,fn:panNet,path:'pannet',pan,band});
    ORG.splice(ORG.indexOf(pan),0,o)
  }
  nodule(mkShape(crSpline([[19.15,693.53],[19.65,692.14],[21.36,691.28],[23.8,690.82],
    [25.4,690.87],[27.44,690.48],[29.15,691.21],[30.24,692.71],
    [30.04,694.33],[28.83,695.67],[26.81,696.37],[24.76,696.74],
    [22.99,696.53],[21.37,696.37],[19.8,695.23]],true,0.12),1.24,0.105),0.86,154);
  nodule(mkShape(crSpline([[30.41,703.17],[30.74,702.26],[31.81,701.31],
    [33.29,701.02],[34.24,701.04],[35.42,702.15],[35.48,703.51],
    [34.62,704.73],[33.25,705.02],[32.31,705.15],[31.03,704.56]],true,0.1),0.92,0.1),0.64,96);
  nodule(EL(15.61,695.32,0.92,0.73,0.39,0.68),0.42,63)
}
const PANNET='Pancreatic neuroendocrine tumor · ';

// Decide which acini and islets abut the pseudocapsule in the original
// pancreas, before bending and compressing the entire lobule.
function panNetKeep(x,y,o,shift){
  voro(x,y,1150,0.9,183);
  if(vF<136&&h2(vI,vJ,184)<0.6){
    const r=mn(55+80*h2(vI,vJ,185),cellInr(vI,vJ,1150,0.9,183)-20);
    if(r>40&&vF<isletEdge(vDx,vDy,r))
      return 1000*sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)+shift>r
  }
  if(secDetail)profileUnit(x,y,189);else voro(x,y,36,0.85,189);
  const k=(189&15)*80,cx=secDetail?sides[k+78]:x-vDx,cy=secDetail?sides[k+79]:y-vDy;
  return 1000*sdf(o.sh,cx/1000,cy/1000)+shift>0
}
function panNetBand(x,y,o){
  return o.band*(0.54+0.77*vnoise(x/518,y/492,17500)+0.33*vnoise(x/128,y/145,17501))
}
function panNet(x,y,px,d,o){
  const dep=-1000*d;
  if(dep<48&&px<=180){
    // Warp only the near side of each lobule. Its septa, acini,
    // intralobular ducts, islets and stain all move together.
    const X=x/1000,Y=y/1000,
      nx=sdf(o.sh,X+0.22,Y)-sdf(o.sh,X-0.22,Y),ny=sdf(o.sh,X,Y+0.22)-sdf(o.sh,X,Y-0.22),
      shift=346*o.ext,a=shift*sstep(o.ext,0,d)/hyp(nx,ny),
      u=x-a*nx,v=y-a*ny;
    if(dep< -285||panNetKeep(u,v,o,shift)){
      pancreas(u,v,px,sdf(o.pan.sh,u/1000,v/1000),o.pan);
      return
    }
  }
  if(px>180&&d>=0)return false;
  const depth=dep-panNetBand(x,y,o);
  if(depth<=0){
    if(px<CELL_PX&&depth> -10)cellEdge=true;
    gLab=PANNET+'fibrous pseudocapsule';
    fibroD(x,y,px,0.58,o,dep);
    if(depth> -4&&px<5&&px>=CELL_PX)oH*=1-det(px,2,5)*sstep(-4,0,depth);
    return
  }
  panNetTumor(x,y,px,depth,o)
}

// Winding capillaries subdivide some nests into narrow trabeculae.
// Wider bands of collagen separate groups of nests.
let pnLumen=0;
function panNetNests(x,y,cord,o){
  if(o.duo)return gastrinomaNests(x,y,cord);
  const u=0.8*x+0.6*y+34*sin(y/75)+16*(vnoise(x/31,y/37,17503)-0.5),
    v=0.8*y-0.6*x+31*sin(u/65)+16*(vnoise(x/39,y/43,17504)-0.5);
  unitBorder(u,v,117,0.97,17505,37,1);
  const wall=vnoise(x/94,y/109,17506),width= -4.52+13.87*wall;
  pnLumen=mix(vB,vBS,0.43)-width;
  let nest=vBS-width-2.15-2.68*wall;
  if(cord>0){
    const z=isletVessel(x/1.35,y/1.35)*1.35+9-13*cord;
    pnLumen=mn(pnLumen,z);
    nest=sMin(nest,z-2.1,6)
  }
  return nest
}
function panNetFibers(x,y){
  const u=x+81*sin(y/169),v=y+123*sin(u/282);
  return 21*isletVessel(u/21,v/21)+72-145*vnoise(x/620,y/581,17508)
}
// Both sites share the well-differentiated neuroendocrine cytology.
// The duodenal tumors have broader ribbons, cellular lobules and gastrin.
function panNetCord(x,y,o){
  if(o.duo)return 0.38+0.62*sstep(0.21,0.67,vnoise(x/240,y/280,17509));
  return sstep(0.14,0.69,vnoise(x/500,y/550,17509)+(o.band<80?0.29:0))
}
function panNetTumor(x,y,px,depth,o){
  const label=o.duo?GASTRINOMA:PANNET;
  const w=det(px,1.12,5.4),a=detL(px,6,49),cord=panNetCord(x,y,o),
    tone=vnoise(x/157,y/168,17510)-0.5,
    sept=o.band>100||o.duo&&!o.small?panNetFibers(x,y):1e3,room=mn(sept,depth);
  if(room<0){
    if(px<55){
      voro(x,y,114,0.78,17507);
      const r=mn(7+18*h2(vI,vJ,17518),cellInr(vI,vJ,114,0.78,17507));
      const u=x-vDx,v=y-vDy;
      if(vF<r&&-1000*sdf(o.sh,u/1000,v/1000)-panNetBand(u,v,o)>1.5*r&&panNetFibers(u,v)< -1.65*r){
        vesselRing(x,y,px,vDx,vDy,vF,r,2+0.13*r,17519);
        gLab=label+'septal vessel';return
      }
    }
    if(px<CELL_PX&&sept> -10)cellEdge=true;
    gLab=label+'fibrous septum';
    fibro(x,y,px,0.5,17511);
    if(sept> -5&&w&&px>=CELL_PX)oH*=1-w*sstep(-5,0,sept);
    return
  }
  gLab=label+(cord>0.61?'trabeculae':'organoid nests');
  if(a){
    const edge=sMin(panNetNests(x,y,cord,o),room,18),lumen=pnLumen;
    if(edge<0){
      if(lumen<0){
        gLab=label+'capillary';
        let red=0;
        if(w){redO=o;red=redRow(x,y,px,7.7,0.63,17512,3.01,panNetRed)}
        oR=mix(0.135,1.67*red,w);oE=0.121;oH=0.027
      }else{
        gLab=label+'fibrovascular stroma';
        let h=0;
        if(w){
          voro(x,y,13.5,0.98,17514);
          h=nucl(vF,lumen-1.16,4.87,1.07,1,0,px,2.18,0.16);
          if(nM>0.5)gLab=label+'capillary endothelium'
        }
        oH=mix(0.15,0.052+h,w);oE=0.48+0.09*tone
      }
    }else panNetCells(x,y,px,w,edge,depth,sept,tone,o)
  }
  if(a<1){
    oH=mix(0.347+0.108*tone-0.047*cord,oH,a);
    oE=mix(0.35+0.124*tone-0.042*cord,oE,a);
    oR=mix(0.029,oR,a);oY=0.021*(1-a);
    if(px<390)oH+=0.105*(1-a)*lowGrain(x,y);
    if(o.duo&&stainMode==='gastrin')oMarker=mix(0.49+0.16*tone-0.085*cord,oMarker,a);
    if(stainMode==='chga')oMarker=mix(0.44+0.11*tone-0.085*cord,oMarker,a)
  }
}
// A red cell stands where a whole one has room.
function panNetRed(x,y,i,j){
  const o=redO;
  if((hi(i,j,17513)&255)>=151||!panNetFits(x,y,0,o.band>100||o.duo&&!o.small?0:1e3,o,3.8))return 0;
  panNetNests(x,y,panNetCord(x,y,o),o);
  const a=PI*h2(i,j,17520);redC=cos(a);redS=sin(a);
  return pnLumen< -2.63?2.53:0
}
function panNetFits(x,y,depth,sept,o,r){
  return (depth>18||-1000*sdf(o.sh,x/1000,y/1000)-panNetBand(x,y,o)>1.25*r)&&
    (sept>18||panNetFibers(x,y)>1.44*r)
}
function panNetCells(x,y,px,w,edge,depth,sept,tone,o){
  const label=o.duo?GASTRINOMA:PANNET,gastrin=o.duo&&stainMode==='gastrin';
  let h=0,e=0,m=0;
  if(w){
    unitBorder(x,y,10.21,0.71,17515);
    const dx=vDx,dy=vDy,i=vI,j=vJ,q=h2(i,j,17516),z=h2(i,j,17517),
      r=mn(3.12+1.23*z,cellInr(i,j,10.21,0.71,17515)+0.41),
      border=line(vB,0.44,px),grain=speck(0.77*x,0.81*y);
    e=0.405+0.114*q+0.12*tone+0.16*grain-0.089*border;
    h=0.139+0.21*q+0.137*tone+0.152*grain;
    if(gastrin)
      m=chromogranin(x,y,px,0,0.59+0.42*z+0.45*tone-0.12*border+0.14*grain);
    if(stainMode==='chga')
      m=chromogranin(x,y,px,0,0.52+0.39*q+0.2*tone-0.18*border);
    if(vF<r+px&&r>2.42){
      // Check the whole profile at the cell centre, including where
      // a narrow cord turns back or approaches the fibrous capsule.
      const u=x-dx,v=y-dy;
      if((edge>17||panNetNests(u,v,panNetCord(u,v,o),o)>1.17*r)&&
          panNetFits(u,v,depth,sept,o,r)){
        const b=q*PI,n=nucl(dx,dy,r,r*(0.77+0.22*q),cos(b),sin(b),px,1.68+0.5*z,0.49);
        h=h*(1-0.71*nM)+n;
        if(nM)h+=1.17*det(px,0.45,1.87)*nM*speck(1.41*x,1.38*y);
        e*=1-0.57*nM;
        // A plane through a gastrinoma cell often catches granules
        // over part of its nucleus. Keep the counterstain visible.
        if(gastrin){
          m*=1-(0.62+0.31*q+0.09*grain)*nM;
          h*=1-0.43*m
        }else m*=1-nM;
        if(nM>0.5)gLab=label+'tumor cell'
      }
    }
  }
  oE=mix(0.40+0.123*tone,e,w);
  oH=mix(0.442+0.155*tone,h,w)-0.108*w*(1-w);
  if(gastrin)oMarker=mix(0.65+0.22*tone,m,w);
  if(stainMode==='chga')oMarker=mix(0.594+0.17*tone,m,w)
}
