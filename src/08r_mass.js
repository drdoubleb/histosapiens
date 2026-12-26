// The five localized tumors share an upper pole footprint and compressed
// rim. Only the original clear cell carcinoma extends into the renal vein.
const renalMassIds=['chromophobe','oncocytoma','prcc','tfe3rcc','ccprct'];
let renalMassShape=null;
function renalMassPrepare(o){
  if(renalMassShape)return;
  retainGeometry(o.path,()=>{renalMassShape=null});
  renalMassShape=SP([[64.4,703.1],[70.2,700.6],[75.6,701.3],[80.3,703],[84.6,708.2],
    [85.7,713.8],[82.9,718.6],[78.2,719.8],[71.1,718.3],[65.8,720.5],[61.2,723.4],
    [57.6,721.6],[55.1,716],[57,709],[60.2,706.3]],2,true,0.14)
}
function renalMassRim(x,y){
  return 93+122*vnoise(x/1720,y/1290,15700)+42*vnoise(x/243,y/319,15701)
}
function renalMassFits(x,y,r){
  return -1000*sdf(renalMassShape,x/1000,y/1000)>renalMassRim(x,y)+r
}
function renalMassField(x,y,px,d,o){
  const X=x/1000,Y=y/1000,sh=renalMassShape,depth=-1000*sdf(sh,X,Y);
  if(depth<=-1250)return false;
  if(depth<165){
    // Compress whole profiles toward the pushing border, losing the
    // displacement gradually over the outer 1.25 mm. The fibrous rim
    // bows round glomeruli which would otherwise straddle the margin.
    sdfD(sh,X,Y,-depth/1000);
    const shift=355*sstep(-1250,0,depth),u=x-shift*sgX,v=y-shift*sgY,k=o.kid;
    if(depth> -165&&kjQ(k,u,v)>180){
      const D=renalContour(u,v,depth,o,x,y);
      if(D<=0)return renalCortex(u,v,px,k,60-D,false)
    }else if(depth<=0)return kidney(u,v,px,sdf(k.sh,u/1000,v/1000),k)
  }
  const gap=depth-renalMassRim(x,y);
  if(gap<0){
    fibroD(x,y,px,0.59,sh,depth);
    gLab=o.prefix+' · fibrous rim';
    return
  }
  if(o.path==='chromophobe'||o.path==='oncocytoma')renalOncocytic(x,y,px,gap,o.path==='oncocytoma');
  else if(o.path==='ccprct')renalClearPapillary(x,y,px,gap);
  else renalPapillary(x,y,px,gap,o.path==='tfe3rcc')
}

// Membrane thickness and intensity vary along the border. The nearest
// labeled surface can be basal or lateral, or any side of a clear cell.
function renalCAIX(x,y,px,wall,strength,n){
  const patch=secFibre*speck(x*0.21+y*0.17,y*0.21-x*0.17),
    grain=det(px,0.45,1.65)*speck(x*1.39,y*1.19),
    m=aa(1.22+0.85*patch+0.49*grain-wall,px+1.37),
    halo=sstep(4.8,0,wall);
  return (1-0.87*n)*c01(strength*(0.101+0.23*halo+0.68*m+0.2*patch+0.17*grain))
}

// Tubular controls for the renal panel. CK7 highlights the distal
// nephron and AMACR the proximal tubule. KIT staining of normal tubular
// cytoplasm can be weak and variable with the assay.
function renalTubuleDAB(x,y,px,prox,duct,cell,hn,uptake){
  const kit=stainMode==='cd117',ck=stainMode==='ck7';
  if(stainMode==='gata3')return duct?mix(0.085*cell,(0.42+0.26*uptake)*sstep(0.08,0.98,hn),det(px,1.72,5.5)):0;
  if(kit?duct:ck?prox:!prox)return 0;
  const f=det(px,1.72,5.5),n=f*sstep(0.08,0.98,hn),
    grain=secFibre*speck(x*0.75+y*0.31,y*0.75-x*0.31),
    amount=kit?0.11+0.26*uptake:ck?0.61+0.37*uptake:0.49+0.29*uptake;
  return cell*(1-0.88*n)*c01(amount*(0.9+0.1*f+0.28*grain+0.26*(vnoise(x/17,y/14,15704)-0.5)))
}
function renalCortexMean(){
  return stainMode==='amacr'?0.306:stainMode==='ck7'?0.161:stainMode==='gata3'?0.004:0.153
}
