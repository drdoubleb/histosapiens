// Upper pole of the left kidney. Keep the much finer outlines off the
// normal slide. Only a tile which can see this case asks for them.
function renalCarcinoma(kid,vein){
  const field=mkShape([51,697,89,697,89,729,64,750,24,752,24,741,49,739],2,1);
  NEW(add('Kidney',field,0,rccField,{path:'rcc',tcl:rccPrepare,vein,kid}));
  ORG.splice(ORG.indexOf(kid),0,ORG.pop());
  const upper=mkShape([52,698,88,698,88,726,52,726],2,1);
  for(const path of renalMassIds){
    const prefix=path==='chromophobe'?'Chromophobe RCC':path==='oncocytoma'?'Oncocytoma':
      path==='prcc'?'Papillary RCC':path==='tfe3rcc'?'TFE3 RCC':'Clear cell papillary tumor';
    NEW(add('Kidney',upper,0,renalMassField,{path,tcl:renalMassPrepare,kid,prefix}));
    ORG.splice(ORG.indexOf(kid),0,ORG.pop())
  }
}

function rccPrepare(o){
  if(o.tumour)return;
  retainFields(o,'tumour','main','branch');
  const primary=SP([[64.4,703.1],[70.2,700.6],[75.6,701.3],[80.3,703],[84.6,708.2],
      [85.7,713.8],[82.9,719.4],[77.5,722.0],[70.8,721.4],[68.1,724],[63.7,726.2],
      [58.0,725.1],[56.8,720],[55.1,716],[57,709],[60.2,706.3]],3),
    upper=[[65,721.5],[63.5,727],[62,732],[61.1,736.5],[60,740.8],[57.4,744.1]],
    cast=ST(upper.concat([[53,744.9],[46.7,745.6],[40,746.3],[34.2,746.7],[30.8,746.6]]),
      radS([2.25,1.69,1.92,1.72,2.24,2.72,2.29,2.65,2.03,2.36]),3,false,true);
  o.tumour=unite([primary,cast],1.55,0.16,1.6,0.18,67,701);
  // Join the tributary to the original lumen in front of the artery.
  // Only the local copy has a new mouth. Leave the adrenal and caval
  // junctions on the main vein untouched.
  const main={name:'Renal vein',sh:o.vein.sh,w:o.vein.w,art:false},
    branch={name:'Renal vein',sh:ST(upper,radS([2.5,2.38,2.7,2.96]),3,true,true),w:280,art:false};
  jn(main,branch,[51,735,66,750],760,1500,main.sh);
  o.branch=branch;o.main=main
}

function rccRim(x,y,cover){
  return mix(166+109*vnoise(x/1620,y/1450,2631),12+36*vnoise(x/440,y/340,2632),cover)
}
function rccFits(o,x,y,r){
  return -1000*sdf(o.tumour,x/1000,y/1000)>r+rccRim(x,y,o.vein?sstep(723800,727400,y):0)
}
// Carry a cortical margin around whole glomeruli in both the sporadic
// and familial cases. The fibrous wall follows the displaced edge.
function renalContour(x,y,D,o,X=x,Y=y){
  voro(x,y,650,0.85,80);
  if(vF<156&&h2(vI,vJ,81)<0.72){
    const r=mn(86+24*h2(vI,vJ,82),cellInr(vI,vJ,650,0.85,80)-14)+16,
      outside=sdf(o.tumour||renalMassShape,(X-vDx)/1000,(Y-vDy)/1000)>0;
    D=outside?sMin(D,vF-r,23):sMax(D,r-vF,23)
  }
  return D
}
function rccField(x,y,px,d,o){
  const X=x/1000,Y=y/1000,depth=-1000*sdf(o.tumour,X,Y);
  let D=depth;
  if(y<724000&&abs(D)<175&&sdf(o.kid.sin,X,Y)>1&&kjQ(o.kid,x,y)>180){
    D=renalContour(x,y,D,o);
    if(D<=0)return renalCortex(x,y,px,o.kid,60-D,false)
  }
  if(D<=0){
    const b=sdf(o.branch.sh,X,Y);
    if(b>1.3)return false;
    if(vessel(x,y,px,sdf(o.main.sh,X,Y),o.main)===false)return vessel(x,y,px,b,o.branch);
    return
  }
  rccTumour(x,y,px,o,depth,D)
}

// Every renal nodule has the same nested architecture and capillary bed.
// Only the mass entering the vein narrows to a thin intravascular cuff.
function rccTumour(x,y,px,o,depth,D){
  const vein=o.vein&&y>726000,cover=o.vein?sstep(723800,727400,y):0,
    rim=rccRim(x,y,cover);
  if(vein)gOrg='Renal vein';
  if(depth<rim){
    fibroD(x,y,px,0.64+0.14*cover,o.tumour,depth);
    gLab=vein?'Clear cell RCC · surface of tumor thrombus':'Clear cell RCC · fibrous pseudocapsule';
    return
  }
  const label=vein?'Clear cell RCC · tumor thrombus':'Clear cell renal cell carcinoma';
  gLab=label;
  const broad=vnoise(x/1730,y/1270,2633),lobule=vnoise(x/432,y/380,2634),
    pink=sstep(0.52,0.92,0.54*broad+0.46*lobule);
  // Pools of extravasated blood interrupt some lobules.
  const pool=0.62*vnoise(x/1080,y/1460,2635)+0.28*vnoise(x/338,y/315,2636)+0.1*vnoise(x/132,y/174,2637);
  if(!vein&&pool>0.79+0.35*sstep(1200,450,D)){
    blood(x,y,px);gLab='Clear cell RCC · hemorrhage';return
  }
  const band=rccSeptum(x,y,lobule);
  if(band<0){
    fibro(x,y,px,0.56,2639);cellsN(x,y,px,17,0.38,2.66,1.85,0.29,2640);
    gLab=vein?'Clear cell RCC · tumor thrombus':'Clear cell RCC · fibrous septum';
    return
  }
  rccNests(x,y,px,pink,band,label,depth-rim<24?o:null)
}

function rccSeptum(x,y,lobule){
  const u=x+132*sin(y/583)+60*sin((x+y)/183),v=y+104*sin(x/347);
  unitBorder(u,v,868,0.88,2638,113,1);
  return vBS-4-30*lobule*lobule
}

// Distance from the thin-walled capillary bed. Use the same coordinate
// system at the sample and at each cell centre. In particular, a red
// cell passing a fork belongs to one channel, whichever wall is nearer.
function rccBed(x,y){
  const u=0.85*x+10*sin(y/46)+5*sin((x+y)/26)+11*sin((x-y)/95),
    v=y+14*sin(x/54)+6*sin((y-x)/41)+1.41*speck(x/32,y/27);
  unitBorder(u,v,91,0.91,2641,14,1);
  return vBS-0.68-6.9*vnoise(x/130,y/116,2642)-0.83*sin(x/52+y/46)
}
function rccRed(x,y,px,shell){
  voro(x,y,6.81,0.53,2644);
  const dx=vDx,dy=vDy,i=vI,j=vJ,key=hi(i,j,2645);
  if(vF>3.8+px||(key>>>24)<22)return 0;
  const r=mn(3.42,cellInr(i,j,6.81,0.53,2644)+0.23),space=-rccBed(x-dx,y-dy);
  if(space<1.1||shell&&!rccFits(shell,x-dx,y-dy,r+0.3))return 0;
  return redCut(dy*vNx-dx*vNy,dy*vNy+dx*vNx,px,r,key,mn(0.93,space*0.86/r))
}

function rccNests(x,y,px,pink,margin,label,shell){
  const nests=detL(px,5,52),cells=detL(px,1.36,9);
  if(nests){
    const b=rccBed(x,y);
    if(b<0){
      const red=cells?rccRed(x,y,px,shell):0;
      oR+=mix(0.30,2.23*red*(1-0.19*sstep(0.28,2.6,px)),cells)*nests;oE+=0.105;oH+=0.013;
      gLab=label+' · capillary'
    }else if(b<1.86){
      let n=0;
      if(cells){
        // Flattened endothelial nuclei follow each curved outline.
        const t=(0.5+atan2(vDy,vDx)/TAU)*12,k=floor(t),arc=(t-k-0.5)*vF*(TAU/12);
        if(h2(vI+k,vJ,2653)<0.64)n=nucl(arc,b-0.93,4.53,0.92,1,0,px,2.05,0.29)
      }
      oE+=0.54;oH+=mix(0.21,0.041+n,cells)
    }else rccClearCell(x,y,px,margin,cells,pink,shell,b-1.86)
  }
  if(nests<1){
    if(stainMode==='caix')oMarker=mix(0.261+0.033*pink,oMarker,nests);
    if(stainMode==='ck7')oMarker=mix(0.009,oMarker,nests);
    oH=mix(0.107,oH,nests);oE=mix(0.181+0.164*pink,oE,nests);oY=mix(0.038,oY,nests)
  }
}

// The clear cytoplasm retains a distinct membrane. More eosinophilic
// granular cells occur both singly and in groups among the clear cells.
function rccClearCell(x,y,px,margin,fine,pink,shell,bed){
  let e=0.105+0.234*pink,h=0.12;
  const ca=stainMode==='caix',ck=stainMode==='ck7';
  if(ca)oMarker=0.351+0.036*pink;
  if(ck)oMarker=0.012;
  if(fine){
    unitBorder(0.8*x+0.6*y,0.8*y-0.6*x,20.1,0.77,2646);
    const i=vI,j=vJ,dx=vDx,dy=vDy,z=h2(i,j,2647),u=h2(i,j,2648),a=h2(i,j,2649),
      rad=mn(cellInr(i,j,20.1,0.77,2646)-0.35,4.73+1.46*a),
      granular=c01(pink+0.75*sstep(0.87,1,z)),
      membrane=line(vB,0.55,px),halo=sstep(9.8,4.8,vF);
    const wall=ca?mn(vB,mn(bed,margin)):0;
    let n=0;
    const cx=x-0.8*dx+0.6*dy,cy=y-0.8*dy-0.6*dx;
    if(vF<rad+px&&z>0.05&&rccBed(cx,cy)>1.86+1.24*rad&&
      (!shell||rccFits(shell,cx,cy,rad+1))&&
      (margin>20||rccSeptum(cx,cy,vnoise(cx/432,cy/380,2634))>1.36*rad)){
      n=nucl(dx,dy,rad,rad*(0.82+0.16*z),cos(PI*u),sin(PI*u),px,1.85+0.44*z,0.56+0.44*a)
    }
    if(ca)oMarker=mix(oMarker,renalCAIX(x,y,px,wall,0.93+0.25*(z-0.5),n?nM:0),fine);
    if(ck)oMarker=mix(oMarker,h2(i,j,15702)<0.019?(0.51+0.29*a)*(n?1-0.94*nM:1):0,fine);
    e=mix(e,0.023+0.046*u+0.29*granular+(0.066+0.18*granular)*speck(x/2.1,y/2.7)+
      0.29*membrane+0.138*halo-0.06*mn(1,n),fine);
    h=mix(h,0.016+0.044*membrane+n,fine)
  }
  oH+=h-0.092*fine*(1-fine);oE+=e;oY+=0.017*(1-fine)
}
