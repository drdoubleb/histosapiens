// Active celiac enteropathy. Follow the native folds of D1–D3 with the
// guided fields in the descending duodenum. End each field inside
// an open crypt and keep the ampullary lining clear.
const CEL='Celiac disease · ';
function celiacField(k){
  const depth=k<1000?mn(k-174,804-k):k<1700?mn(k-1440,1641-k):mn(k-1761,2040-k);
  return depth<0?0:sstep(-16,66,depth)
}
// Keep the same membranous and cytoplasmic reaction in the case and control.
function gutCD3(d,r,px,w){
  oMarker=mx(oMarker,w*(1-0.85*nM)*surfaceDAB(r-d,px,0.65))
}
// One interval between open crypts includes two blind gland profiles.
// The rounded shoulder joins the vertical wall of the open crypt. Its
// height above the crypt neck varies independently of crypt elongation.
// Keep the native 186 µm pitch and 300 µm basal band. As in mucSmall,
// crypts turn at 300−74.2 and muscularis mucosae starts at 300−38.
let celArc=0,celTop=0,celGap=0,celOpen=false,celSeed=0,celMid=0;
function celiacWall(u,g,k,h,rad,shift,probe){
  const side=u<0?-1:1,x=abs(u),dx=x-93,cy=rad-h,end=225.8,
    neck=23*sstep(115,243,h-shift),flat=88.8-rad-neck,
    a=mx(0,x-flat-(neck?neck*sstep(mx(cy,-shift-110),-shift,g):0)),b=mx(0,cy-g),
    outer=g>end?hyp(dx,g-end)-4.2:rad-hyp(a,b),
    j=3*k+(side>0?2:1),
    z=h2(j,0,8534),lo=68+48*z-shift,
    t=x-31+4*(z-0.5),v=g<lo?lo-g:mx(0,g-end),
    blind=hyp(t,v)-4.2;
  if(probe)return mn(outer,blind);
  celOpen=outer<blind;celTop=-shift;
  celGap=celOpen?outer:blind;
  if(celGap<0||celGap>=23)return;
  celSeed=2*j+(celOpen?0:1);
  if(celOpen){
    // Count complete cells along the nuclear row, from the midpoint
    // of the cap to the midpoint of the round crypt base on each side.
    const L=flat+PI*(rad-15)/2,
      length=L+end-cy+10*PI,pitch=length/Math.round(length/6.2),
      q=a===0?x:b>0?flat+atan2(a,b)*(rad-15):
        g<=end?L+g-cy:length-20*atan2(-dx,g-end),
      mid=(floor(q/pitch)+0.5)*pitch;
    celArc=6.2*q/pitch;
    celMid=mid>=L?cy+mid-L:cy-(rad-15)*cos(mx(0,mid-flat)/(rad-15))
  }else{
    const length=2*(end-lo+PI*20),dir=t>0?1:-1,
      q=g>=end?atan2(t,g-end)*20:g>=lo?dir*(end-g+10*PI):dir*length/2-atan2(t,lo-g)*20,
      count=Math.round(length/5.4),cell=count*(q/length+0.5);
    celArc=5.4*cell;
    celMid=g+dir*(cell-floor(cell)-0.5)*length/count
  }
}
function celiacEpi(g,px,gob,reach){
  const d=celGap,open=celOpen,q=celArc,cw=open?6.2:5.4,
    surface=open?sstep(67,-19,g-celTop):0,seed=celSeed,
    height=23-3.5*surface;
  if(d>=height)return false;
  brick(q,0,cw);
  // Pick lineage at the midpoint of each cell. A boundary through the
  // middle of a cell would otherwise clip the nucleus.
  const cell=bkC,z=celMid,paneth=z>183+13*h2(cell,seed,8540),
    iel=mix(0.036,0.19+0.34*reach,open?sstep(67,-19,z-celTop):0);
  if(paneth){
    gLab=CEL+'Paneth cell';
    colEpi(q,d,height,px,cw,0,seed,0.87,0,0);
    if(d<13&&px<3)oR+=0.6*sstep(0.43,0.74,vnoise(gX/1.2,gY/1.2,136))*det(px,1,3)
  }else if(z>8&&z<164&&h2(cell,seed,8541)<0.023){
    // A dividing cell of the regenerating crypt rounds up near the lumen. Its
    // plate stands across the row, so that both daughters stay in the lining.
    const w=det(px,1,4.8),h=mitosis(bkU*8/cw,d-14.6,3.6,h2(cell,seed,8544),px,2,4-abs(bkU)*8/cw);
    oH+=0.07+mix(0.24,h,w);oE+=0.49*mix(1,mitClear,w);
    gLab=mitNear&&w>0.5?CEL+'crypt mitosis':CEL+'hyperplastic crypt'
  }else{
    gLab=surface>0.5?CEL+'surface enterocyte':CEL+'hyperplastic crypt';
    colEpi(q,d,height,px,cw,gob*(1-0.42*reach),seed,0.53,0,iel);
    oE+=surface*0.13*line(d,1.3,px);
    oH+=0.25*iel*(1-det(px,1.5,5));
    if(stainMode==='cd3')oMarker+=0.105*iel*(1-det(px,1.5,5))
  }
  return true
}
function celiacMucosa(t,g,px,gob){
  const extent=celiacField(t/186);
  if(!extent||g>=262)return false;
  if(g< -590){gLab='Lumen';return true}
  // A small common deflection bends adjacent glands together. Return
  // to the unmodified contour at muscularis mucosae and the shoulders.
  const turn=sstep(223,116,g)*sstep(0.12,0.68,extent);
  t+=turn*(8.4*sin(g/72+t/168)+5.7*sin(t/65-g/39));
  g+=turn*(7.4*sin(g/88+t/59)+4.6*sin(t/28)+4*sin(g/71-t/109));
  const k=floor(t/186),u=t-(k+0.5)*186,
    reach=celiacField(k+0.5)*(0.71+0.29*vnoise(k/8,0,8529)),
    grade=sstep(0.58,0.95,reach),
    shift=33+155*reach+19*h2(k,0,8530),
    z=h2(k,0,8531),
    rem=mix(284+119*z,4+24*z,grade),
    h=shift+rem,rad=53+11*h2(k,0,8532)-16*grade;
  if(g< -h){gLab='Lumen';return true}
  const detail=detL(px,12,64);
  if(detail){
    celiacWall(u,g,k,h,rad,shift,false);
    if(celGap<0)gLab=g<celTop?'Lumen':CEL+'crypt lumen';
    else if(!celiacEpi(g,px,gob,reach)){
      gLab=g<celTop?CEL+'blunted villus':CEL+'lamina propria';
      oE+=0.28+0.11*lowGrain(gX,gY);
      const w=det(px,1.38,5.5);let n=0;
      if(w){
        voro(t,g,9.6,0.41,8537);
        if(vF<5+px*0.5&&h2(vI,vJ,8538)<0.95){
          const l=u-vDx,m=g-vDy,
            fit=mn(mn(93-abs(l),262-m),celiacWall(l,m,k,h,rad,shift,true)-23);
          if(fit>1.4)n=mucosalCell(px,w,fit,cellInr(vI,vJ,9.6,0.41,8537),false)
        }
      }
      oH+=0.033+mix(0.163,n,w);
      if(stainMode==='cd3')oMarker+=0.039*(1-w)
    }
    if(gLab==='Goblet cell')gLab=CEL+'goblet cell';
    else if(gLab==='Intraepithelial lymphocyte')gLab=CEL+'intraepithelial lymphocyte';
    else if(gLab==='Plasma cell')gLab=CEL+'plasma cell';
    else if(gLab==='Lymphocyte')gLab=CEL+'lymphocyte';
    else if(gLab==='Eosinophil')gLab=CEL+'eosinophil';
  }else gLab=CEL+'blunted mucosa';
  if(detail<1){
    const m=sstep(0,65,g+h);
    oH=mix(0.218*m,oH,detail);oE=mix(0.44*m,oE,detail);oR*=detail;
    if(stainMode==='cd3')oMarker=mix(0.017*m,oMarker,detail)
  }
  return true
}
