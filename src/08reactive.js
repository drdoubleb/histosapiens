// Moderately enlarged profiles at the stations used for comparison with
// lymphoma. A deeper distance grid is needed to keep the medulla intact.
function reactiveNodes(thorax){
  function node(name,x,y,a,b,angle,rim=0){
    const sh=mkShape(ellP(x,y,a,b,angle),2.8,0.18);
    NEW(add(name,sh,rim,reactiveNode,{path:'reactive',reactive:true,hil:nodeHilum(x,y,b,angle)}))
  }
  if(thorax){
    node('Level IV · Left lower jugular node',54.7,269,6.6,2.6,1.56);
    node('Level VB · Left supraclavicular node',64.48,287.36,6.38,3.3,0.21);
    node('Station 2L · Upper paratracheal node',15.2,319.9,6.15,3.23,1.58);
    node('Station 6 · Para-aortic node',40,338.85,5.51,2.86,0.98)
  }else{
    node('Level II · Left upper jugular node',52.1,204,7.1,3.14,1.61,0.24);
    node('Level VB · Right supraclavicular node',-65,287.7,6.45,3.61,-0.22);
    node('Axillary lymph node',152.11,398.7,7.8,5.15,-0.5);
    node('Inguinal lymph node',36.84,917.9,7.52,5.03,0.032)
  }
}
function reactiveNode(x,y,px,d,o){
  if(d>=0){gOrg='Perinodal fat';fatLob(x,y,px,d*1000);return}
  lymphNode(x,y,px,d,o);
  gLab='Reactive node · '+gLab
}

// A lymphocyte is only a little wider than the thickness of a section.
// Membrane and cytoplasm on either face can project over the nucleus.
// Vary the amount of overlap with the plane of cut and across a profile.
function lnDabProjection(){
  return stainMode==='cd5'||stainMode==='cd23'||stainMode==='bcl2'
}
function lnDab(u,v,r,edge,i,j,px){
  if(edge< -1.9-0.5*px)return 0;
  const x=gX,y=gY,bcl=stainMode==='bcl2',cd23=stainMode==='cd23',
    seed=bcl?14564:cd23?14565:14566,
    depth=h2(i,j,14563),uptake=h2(i,j,seed),tilt=depth-0.5,
    fleck=secFibre*speck(0.46*x+0.17*y,0.39*y-0.21*x+seed),
    mottling=speck(x*0.113+y*0.049,y*0.105-x*0.051),
    coverage=aa(edge+0.2+1.03*fleck+0.47*mottling,1.62+px),
    // Off-center clear areas with a soft edge. A tangential profile
    // may retain a brown veil over nearly the entire counterstain.
    radial=hyp(u+2.46*tilt,v*1.1+1.96*(uptake-0.5))+0.88*fleck,
    cross=sstep(0.12*r-0.28*px,1.17*r+0.35*px,radial),
    cap=(bcl?0.29:cd23?0.17:0.19)+0.43*depth*depth,
    weight=mix(cap,1,cross),
    amount=(bcl?0.56:0.59)+0.49*uptake+0.52*fleck+0.31*mottling;
  return coverage*c01(amount*weight)
}
// Nodal controls use the very same occupied profiles and nuclear masks
// as H&E. Zone 0 paracortex, 1 follicle or mantle, 2 germinal centre,
// 3 medullary cord. Some T cells accompany the B cells within centres.
function lnMark(dx,dy,i,j,px,zone,dark,r){
  const b=h2(i,j,5001)<(zone===0?0.12:zone===1?0.94:zone===2?0.84+0.12*dark:0.35);
  if(stainMode==='pax5'){
    if(b)oMarker=mx(oMarker,nM*0.985);
    return
  }
  if(stainMode==='ki67'){
    const cycling=zone===2&&b?0.43+0.54*dark:zone===1?0.012:0.035;
    if(h2(i,j,5002)<cycling)oMarker=mx(oMarker,nM);
    return
  }
  if(stainMode==='cd20'?b:(stainMode==='cd3'||stainMode==='cd5')?!b:stainMode==='cd10'?zone===2&&b:
      stainMode==='bcl2'?zone!==2||!b:stainMode==='pd1'&&!b&&h2(i,j,13719)<(zone===2?0.82:0.035)){
    const d=r+0.86-hyp(dx,dy*1.04);
    if(lnDabProjection()){
      oMarker=mx(oMarker,lnDab(dx,dy,r,d+0.32,i,j,px));return
    }
    const dab=stainMode==='cd10'?aa(d,px+0.33)*(0.46+0.54*aa(0.84-d,px+0.38)):
          surfaceDAB(d+0.19,px,h2(i,j,5003));
    oMarker=mx(oMarker,dab*(1-nM)*(1+(stainMode==='cd20'?0.27:0.18)*sstep(0.5,2,px)))
  }
}
// At low power preserve the distribution of positive cells. In particular
// Ki-67 follows the two poles, and BCL2-positive T cells interrupt a pale GC.
function lnMeanDAB(f,g,dark,sinus,med){
  let t=0;
  if(stainMode==='cd20')t=mix(mix(mix(0.056,0.398,f),0.266+0.119*dark,g),0.155,med);
  if(stainMode==='cd23')t=g*(0.132-0.058*dark);
  if(stainMode==='cd3'||stainMode==='cd5')t=mix(mix(mix(0.364,0.028,f),0.049-0.033*dark,g),0.268,med);
  if(stainMode==='pd1')t=mix(0.01*(1-f),0.04-0.026*dark,g);
  if(stainMode==='pax5')t=mix(mix(mix(0.043,0.286,f),0.156+0.208*dark,g),0.11,med);
  if(stainMode==='cd10')t=g*(0.214+0.097*dark);
  if(stainMode==='bcl2')t=mix(mix(mix(0.428,0.496,f),0.05-0.035*dark,g),0.342,med);
  if(stainMode==='ki67')t=mix(0.012,0.068+0.289*dark,g);
  if(stainMode==='cd30'&&LY.rx)t=0.006*(1-f)*(1-med);
  return t*(1-sinus)
}
// In a reactive paracortex make room for occasional activated B cells
// and a few granulocytes. A CD30-positive immunoblast has a single
// vesicular nucleus, a nucleolus and perinuclear Golgi staining.
function lnActivated(x,y,px,o,w){
  voro(x,y,72,0.52,5003);
  if(vF>16)return 0;
  const dx=vDx,dy=vDy,i=vI,j=vJ,q=h2(i,j,5004);
  lnZone(x-dx,y-dy);
  if(q>0.57||LY.hOn&&hyp(LY.hX-dx,LY.hY-dy)<LY.hR+12||!lnPara(lnX,lnY,15,o))return 0;
  const pmn=q<0.096,r=pmn?5.7:7.2+1.68*h2(i,j,5005),a=TAU*h2(i,j,5006),c=cos(a),s=sin(a),
    u=dx*c+dy*s,v=dy*c-dx*s,d=r-hyp(u,v*1.063)+0.54*speck(x/4,y/4),m=aa(d,px);
  LY.mOn=true;LY.mX=dx;LY.mY=dy;LY.mR=r+2.45;
  if(!m)return 0;
  return lnActivatedCell(u,v,r,px,d,m,w,pmn)
}
function lnActivatedCell(u,v,r,px,d,m,w,pmn){
  if(m>0.5&&px<=2)gLab=pmn?'Neutrophil':'Immunoblast';
  if(pmn){
    let h=0,n=0;
    for(let k=0;k<3;k++){
      const th=2.11*k;
      h=mx(h,nucl(u-2.31*cos(th),v-2.31*sin(th),1.79,1.56,1,0,px,2.1,0.21));n=mx(n,nM)
    }
    oE+=0.086*w*m;
    if(stainMode==='cd15')oMarker=m*(1-n)*0.94;
    return h
  }
  const h=nucl(u+1.1,v,0.64*r,0.598*r,1,0,px,1.49,0.88),n=nM;
  if(stainMode==='cd30')oMarker=m*(1-n)*mx(0.13+0.82*aa(0.93-d,px+0.34),aa(1.52-hyp(u-r*0.678,v),px));
  if(stainMode==='cd20')oMarker=m*(1-n)*surfaceDAB(d-0.15,px,0.67);
  if(stainMode==='ki67'||stainMode==='pax5')oMarker=n;
  return h+0.23*m*(1-n)+n*1.62*aa(1.04-hyp(u+1.73,v+1.1),px)
}

// CD23 outlines the processes of follicular dendritic cells in residual
// germinal centers. Fine, interrupted branches run between B-cell nuclei.
function lnMesh(x,y,px){
  const a=x+2.5*speck(x/6,y/5)+0.81*secFibre*speck(y*0.63,x*0.45),
    b=y+2.3*speck(y/7,x/5)+0.87*secFibre*speck(x*0.52,y*0.41),
    patch=speck(x/6.1,y/5.4),fibre=secFibre*speck(x/2,y/2);
  voroB(a,b,9.1,0.93,14520);
  const branch=aa(0.53-vB+0.26*fibre,px+0.86);
  voroB(b,a,5.36,0.9,14521);
  return mx(branch,0.5*aa(0.41-vB,px+0.79))*c01(0.58+0.6*patch+0.32*fibre)
}
