// Multigland parathyroid disease. Expand into the thyroid from the four
// original glands. The inferior glands abut the clavicles and a vein, so
// most of their extra volume lies above and medial to the original poles.
const MPH='Parathyroid hyperplasia · ';
function addMenParathyroids(){
  for(const lobe of ORG.filter(o=>o.fn===thyroid)){
    const left=lobe.sh.bx0>0,s=left?1:-1;
    for(const [k,base] of lobe.pt.entries()){
      const mass=k?(left?EL(20.68,295.36,3.35,4.53,0.53,1.5):
        EL(-21.53,296.32,2.54,3.76,-0.58,1.5)):
        (left?EL(13.82,262.72,2.18,4.24,-0.09,1.5):EL(-13.51,262.46,1.77,3.67,0.08,1.5)),
        sh=unite([base,mass],0.64,0.067,1.5,0.1,s*13,262),
        gland={sh:lobe.sh,pt:[sh]};
      NEW(add((k?'Inferior':'Superior')+' parathyroid gland',sh,0.84,menParathyroid,
        {path:'parathyroid-hyperplasia',base,gland,fat:(left?0.013:0.03)+(k?0:0.018)}));
      ORG.splice(ORG.indexOf(lobe),0,ORG.pop())
    }
  }
}
// Keep both capsules. Re-sample the entire follicle, its colloid and
// vessels along the surface normal. The shift and its slope vanish at
// the outer limit. Taper it too where the thyroid's free edge turns away.
function menParaMargin(x,y,px,d,o){
  const X=x/1000,Y=y/1000,sh=o.gland.sh,gap=sdf(sh,X,Y),growth=sdf(o.base,X,Y)-d;
  if(gap>=0){
    // At the free surface bend adjacent strap muscle. Keep clear of
    // the clavicles and of the vein below the left inferior gland.
    if(d>=0.24||growth<=0.025)return false;
    sdfD(o.sh,X,Y,d);
    const pull=123*sstep(0.025,0.36,growth)*(1-d/0.24)**2,
      u=x-pull*sgX,v=y-pull*sgY;
    return bodyWall(u,v,px,sdf(S.body,u/1000,v/1000))
  }
  const t=mx(0,d-0.07),push=1.57*t*(1-t/0.77)**3*
    sstep(0.06,0.58,growth)*sstep(0.1,0.72,-gap);
  sdfD(o.sh,X,Y,d);
  const u=X+sgX*push,v=Y+sgY*push;
  gOrg='Thyroid';
  if(thyroid(1000*u,1000*v,px,sdf(sh,u,v),o.gland)===false)return false;
  if(push>0.025)gLab=MPH+'compressed thyroid · '+gLab
}
// Cytoplasmic secretory granules in normal and hyperplastic chief cells.
function menParaGranules(x,y,px,i,j,n,sm){
  const z=h2(i,j,14701),patch=vnoise(x/114,y/118,14702);
  return (1-sm)*chromogranin(x,y,px,n,0.34+0.42*z+0.31*patch)*(1+0.13*sstep(0.7,3.1,px))
}
function menParaCord(i,j,cx,cy){
  voro(cx,cy,42,0.85,14703);
  return 4194304+(((vI&2047)<<11)|(vJ&2047))
}
function menParaEdge(x,y){
  const u=x+106*sin(y/367)+42*sin(y/118),v=y+125*sin(x/557)+43*sin(x/157);
  unitBorder(u,v,1280,0.9,14705,119,1);
  return vBS+24-42*vnoise(x/276,y/258,14707)+5*(vnoise(x/51,y/68,14708)-0.5)
}
function menParaFat(x,y,o){
  voroB(x,y,72,0.9,315);
  return h2(vI,vJ,316)<o.fat&&sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)<-0.101
}
function menParathyroid(x,y,px,d,o){
  if(d>=0)return menParaMargin(x,y,px,d,o);
  const dep=-1000*d;
  if(dep<47){
    gLab=MPH+'capsule';fibroD(x,y,px,0.69,o.sh,dep);return
  }
  // Broad, partly confluent nodules of chief cells with occasional
  // paler groups, fine vascular partitions and scant residual fat.
  const edge=menParaEdge(x,y),z=h2(vI,vJ,14706),a=vnoise(x/416,y/352,14712),
    nodule=sstep(-28,155,edge)*(0.19+0.81*z),tone=0.58*nodule+0.42*a,w=det(px,1.75,6.4);
  gLab=MPH+'chief cells';
  let nearFat=false;
  if(px<74){
    if(menParaFat(x,y,o)){
      const r=ptFatIn();
      nearFat=true;
      if(r>0){
        gLab=MPH+'stromal fat';oE=0.034+0.47*line(r-0.7,0.6,px);
        if(px<4){
          const angle=abs(wrapA(atan2(vDy,vDx)-TAU*h2(vI,vJ,324)));
          oH=nucl(r-2.5,angle*vF,1.25,5.6,1,0,px,1.8,0.21)
        }
        return
      }
    }else nearFat=vB<7
  }
  if(edge<0){
    gLab=MPH+'fibrous septum';
    fibro(x,y,px,0.48,14708);return
  }
  let E=0,H=0;
  if(w){
    const X=x+2.1*speck(x/16,y/19),Y=y+2.4*speck(y/17+11,x/16);
    cellsCl(X,Y,7.8,0.63,14709,1.12+0.5*px,menParaCord);
    const i=vI,j=vJ,dx=vDx,dy=vDy,b=vB,q=h2(i,j,14710),
      sm=clSinus(X,Y,px,1.09,0.51),
      rn=mn(2.83,cellInr(i,j,7.8,0.63,14709)-0.61);
    let n=0;
    // Decide at the cell center so the capsule, septa and adipocytes
    // cannot slice across the middle of a chief-cell nucleus.
    const cx=x-dx,cy=y-dy;
    if(rn>1.51&&(dep>56||sdf(o.sh,cx/1000,cy/1000)<-0.0504)&&
       (edge>12||menParaEdge(cx,cy)>4.2)&&(!nearFat||!menParaFat(cx,cy,o)||ptFatIn()<-rn-0.6)){
      H=nucl(dx,dy,rn,rn*(0.88+0.11*q),1,0,px,1.94+0.27*q,0.28)*(1-0.21*sstep(0.3,3.1,px));
      n=nM
    }
    H=mix(0.067+0.124*tone+H,0.012,sm);
    E=mix(0.201+0.257*tone+0.11*q+0.12*line(b,0.27,px)*det(px,0.6,2.4),0.18,sm);
    if(sm>0.5)gLab=MPH+'capillary';
    if(stainMode==='chga')oMarker=menParaGranules(x,y,px,i,j,n,sm)
  }
  oH+=mix(0.277+0.162*tone,H,w);
  oE+=mix(0.183+0.241*tone,E,w);
  oR=mix(0.081,oR,w);
  if(px>2&&px<390)oH+=0.13*lowGrain(x,y);
  if(stainMode==='chga')oMarker=mix(0.51,oMarker,w)
}
