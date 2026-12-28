// Both knees have active synovitis, with deeper marginal erosions
// on the left. The bearing surfaces still retain their cartilage.
const raLabel='RA · ';
function addRA(K){
  NEW(add('Knee joint',EL(K.s*99.5,1259,45,22,0,1),0,raJoint,{K,path:'ra'}))
}
// A vascular sublining. The cut through a venule can be much longer
// than a capillary profile. Fit the whole vessel in its own patch.
function synovialVessel(x,y,px,depth,probe,psa){
  voro(x,y,67,0.91,15501);
  if(vF>37||h2(vI,vJ,15502)>(psa?0.89:0.52))return -40;
  const i=vI,j=vJ,dx=vDx,dy=vDy,a=PI*h2(i,j,15503),
    u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a),
    z=h2(i,j,15504),room=cellInr(i,j,67,0.91,15501),
    limit=psa?room*0.91:room,r=mn(psa?7.5+7*z*z:5.4+8*z*z,limit),
    l=mn(psa?32:27,mn(limit,r*(1+(psa?2.4:1.7)*h2(i,j,15505)))),
    bend=psa?0.29*u*u/l-0.12*u:0.112*u*u/l,
    d=r*(1-hyp(u/l,(v+bend)/r));
  if(r<4.8)return -40;
  if(probe||d< -px)return d;
  const f=aa(d,px)*det(px,3,15)*sstep(22,49,depth),
    b=aa(d-1.82,px),
    // Flattened nuclei follow short arcs of the wall.
    n=2+floor(h2(i,j,15508)*3),angle=n*(atan2(v/r,u/l)+a)/TAU,
    t=(angle-Math.round(angle))*TAU*(r+l)/(2*n),
    end=aa((1-hyp(t/4.1,(d-1.63)/1.43))*1.43,px);
  oH=mix(oH,0.16*(1-b)+1.54*end,f);oE=mix(oE,0.48-0.39*b,f);
  oR=f*b*rbcM(x,y,px,15506,0.49+0.46*h2(i,j,15507))*1.57;
  if(f>0.51)gLab=psa?psaLabel+'congested vessel':raLabel+'small vessel';
  return f
}
// Loose cuffs merge focally into larger, darker lymphoid aggregates.
// Their borders blend into a more diffuse plasma cell rich infiltrate.
function raAggregate(u,y){
  let d=241-hyp((u-66261)*0.88,y-1257091);
  d=mx(d,171-hyp(u-65723,(y-1255650)*0.79));
  d=mx(d,152-hyp(u-66890,(y-1258164)*0.86));
  d=mx(d,215-hyp(u-67490,(y-1259130)*1.04));
  return d+57*speck(u/167,y/159)+21*speck(y/57,u/65)
}
// In PsA use a thinner lining, more congested vessels and scattered
// perivascular inflammation. Both patterns can occur in either disease.
// share: how many of its cells there are, where it gives way to another
// tissue. A cell stands or not as a whole, so it must show, as the same
// kind of cell, all round its outline. synNuc: the stain of its nucleus.
let synNuc=0;
function synovialStroma(x,y,px,depth,front,med,roomAtEdge,psa,share=1){
  const u=med?abs(x):199000-abs(x),w=det(px,1.05,5.8),
    patch=speck(x/175,y/153)+0.55*speck(y/75,x/81),
    lining=sstep(0.9,0.2,front)*(psa?sstep(34,14,depth-12*patch):sstep(82,37,depth-31*patch)),
    agg=psa?-100:raAggregate(u,y+(med?0:381)+(x<0?295:0))-(x<0?83:0),
    dense=sstep(-79,79,agg)*sstep(18,108,depth),
    infiltrate=mix(c01(0.42+0.44*patch-0.24*front),1,dense)*(1-lining),
    grain=0.083*speck(x/13,y/15)+0.055*speck(x/4.2,y/5.1);
  gLab=psa?psaLabel+(lining>0.43?'synovial lining':'synovitis'):raLabel+(front>0.55?'pannus':lining>0.43?'hyperplastic lining':dense>0.58?'lymphoid aggregate':'chronic synovitis');
  oE=0.346+0.174*lining-0.084*infiltrate+0.085*patch+grain;
  let n=0;
  if(w){
    voro(x,y,8.45,0.72,15510);
    const i=vI,j=vJ,dx=vDx,dy=vDy,d=vF,z=h2(i,j,15511),cx=x-dx,cy=y-dy,
      room=cellInr(i,j,8.45,0.72,15510),
      limit=0.378+0.71*infiltrate+0.58*lining;
    if(z<limit&&d<5.1+px&&room>1.61&&(share>=1||h2(i,j,15516)<share)&&
      (roomAtEdge<31||synovialVessel(cx,cy,px,0,true,psa)< -mn(room,3.1))){
      const r=mn(room,2.59+0.95*h2(i,j,15512)),h=h2(i,j,15513),
        a=PI*(vnoise(cx/73,cy/71,15514)+0.51*h),
        kind=z<infiltrate&&lining<0.55?room>3.72&&h<0.92-0.79*dense?1:0:2,
        l=kind===2?mn(room,4.62):kind?mn(room,5):r,
        b=kind===2?mn(r,1.18+0.86*z+1.01*lining):kind?l*0.84:r;
      if(px<CELL_PX||cellTry?cellAsk(i,j,15510+kind,dx,dy,l,b,cos(a),sin(a)):true){
        if(kind===1){
          n=plasmaCell(dx,dy,px,w,room,a);
          if(gLab==='Plasma cell')gLab=(psa?psaLabel:raLabel)+'plasma cell'
        }else if(kind===0){
          n=nucl(dx,dy,r,r*(0.78+0.22*h),cos(a),sin(a),px,2.12+0.61*h,0.118);
          oE-=0.091*aa(r+0.42-hyp(dx,dy),px)*w
        }else n=nucl(dx,dy,l,b,cos(a),sin(a),px,1.73+0.46*h,0.41);
        if(px>=CELL_PX)n*=sstep(0,4,roomAtEdge)
      }
    }
  }
  synNuc=n*w;
  oH=0.042+mix(0.075+0.149*lining+0.263*infiltrate,n,w)-0.094*w*(1-w);
  if(px<15&&roomAtEdge>22)synNuc*=1-mx(0,synovialVessel(x,y,px,roomAtEdge,false,psa))
}
// Ragged islands of pink fibrin at the tips of some villi. Vary
// thickness along the exposed contour and let strands trail into fluid.
function raFibrinShare(x,y,s,extent){
  return extent*sstep(63,9,s)*sstep(0,17,87*speck(x/286,y/251)+23*speck(y/67,x/63)+6*speck(x/14,y/11)-18+s)
}
// It covers the ground by its share f. The cells caught in it are whole.
function raFibrin(x,y,px,s,f){
  if(!f)return;
  const t=s+8*speck(x/31,y/38);
  oH=mix(oH-synNuc,0.062,f)+synNuc;
  oE=mix(oE,0.68+0.21*speck(y/27,t/6)+0.18*speck(x/8,y/7)+0.112*det(px,1,5)*speck(y/8,t/1.6),f);
  oR*=1-f;
  if(f>0.5)gLab=raLabel+'surface fibrin'
}
// A proteinaceous exudate with scattered neutrophils in the cleft.
function raFluid(x,y,px,o){
  const w=det(px,1.4,5.5),load=c01(0.45+0.44*speck(x/240,y/182));
  gLab=raLabel+'joint fluid';
  oE=0.063+0.057*load+0.044*speck(x/56,y/45);
  oH=0.016+(1-w)*0.044*load;
  if(!w)return;
  voro(x,y,26,0.8,15520);
  if(vF>8)return;
  // Only admit whole cells, even where the film of fluid narrows
  // between a fold and a meniscus. The probe may change vDx and vDy.
  const i=vI,j=vJ,dx=vDx,dy=vDy,r=vF,cx=x-dx,cy=y-dy;
  if(h2(i,j,15521)>=0.45+0.44*speck(cx/240,cy/182)||cellInr(i,j,26,0.8,15520)<6.4||
     !(raJoint(cx,cy,px,0,o,true)>0.008))return;
  const e=oE,q=leuko(dx,dy,r,px,h2(i,j,15522)*0.59);
  oH*=w;oE=mix(e,oE-e*q,w);
  gLab=raLabel+(q*w>0.5?'neutrophil':'joint fluid')
}
// Distances in mm. The bare edge of the medial condyle admits a
// branching tongue of granulation tissue through cortex into marrow.
// A smaller erosion sits higher up on the opposite condyle.
function raErosion(u,Y,med,right){
  // Only a shallow bite into the medial cortex on the right.
  if(right)return med?0.39-hyp(u-67.81,(Y-1257.74)*0.8):-1;
  if(med){
    let d=0.69-hyp((u-68.46)*0.74,Y-1258.23);
    d=sMax(d,0.46-hyp(u-69.19,(Y-1257.49)*0.63),0.23);
    d=sMax(d,0.36-hyp((u-69.56)*0.52,Y-1258.4),0.17);
    return sMax(d,0.5-hyp(u-68.77,(Y-1258.99)*0.88),0.26)
  }
  return 0.67-hyp((u-67.45)*0.77,Y-1256.07)
}
function raRagged(x,y){
  return 0.125*speck(x/314,y/236)+0.049*speck(x/98,y/123)+0.016*speck(y/39,x/42)+0.005*speck(x/11,y/8)
}
function raJoint(x,y,px,dist,o,fluidProbe){
  if(px>=390||y<1248000||y>1269400)return false;
  const X=x/1000,Y=y/1000,xl=o.K.s*X,med=xl<99.5,u=med?xl:199-xl;
  if(u<71&&Y<1260.75){
    const dF=-o.K.dF(X,Y),back=plDist(med?KMCL:KCAP,xl,Y)-(med?1.05:0.7);
    if(back<=0||(med?xl<plX:xl>plX))return false;
    const right=X<0,extent=sstep(1248,1251.6,Y)*sstep(1260.75,1259.53,Y),
      noise=raRagged(x,y),gap=dF-KFT*kneeCart(o.K,X,Y,true);
    let erosion=raErosion(u,Y,med,right)+noise;
    // Finger between the trabeculae. Replace fat just ahead of the
    // front one cell at a time, using the native marrow lattice.
    if(dF< -0.93&&erosion> -0.39){
      if(px<CELL_PX)cellEdge=true;
      const spar=trabN(x,y)<0.07;
      if(spar)erosion-=0.27;
      else if(erosion<0.04){
        voro(x,y,78,0.9,36);
        const cx=x-vDx,cy=y-vDy;
        if(raErosion(med?abs(cx)/1000:199-abs(cx)/1000,cy/1000,med,right)+raRagged(cx,cy)> -0.13)
          erosion=mx(erosion,0.022)
      }
    }
    // Follow the curved surface from bare bone onto the cartilage.
    // Scallop the deep face while keeping the free face in the cleft.
    const cover=sstep(1252,1256,Y)*sstep(1260.84,1259.51,Y)*(right?0.48:1),
      wall=sMin(dF,69.13-u,0.16),
      face=0.03*sstep(1259.84,1259,Y)+((med?0.148:0.091)+0.31*noise)*cover-wall,
      bite=wall+cover*((med?0.36:0.16)+noise*1.73),
      edge=sMax(erosion,bite,0.17),
      pannus=sMin(sMin(face,edge,0.043),1260.51-Y+noise*0.47,0.079);
    if(pannus<=0&&gap<=0)return false;
    // Distend existing villi without crossing the ligament or drawing
    // through the opposing inflamed synovium on the femur.
    const fold=kneeFold(xl,Y,dF,back,med,false)+extent*(right?0.53:1)*(0.095+0.59*noise),
      s=sMin(fold,-face-0.067,0.09),
      onBone=pannus>s,depth=1000*mx(s,pannus);
    if(fluidProbe)return mn(-depth/1000,gap);
    // Use one contour even while the inflammation is dying away.
    // Only the composition of the fold changes through the transition.
    const weight=onBone?sstep(1248,1251.6,Y):sstep(0,0.104,back)*sstep(1.91,1.07,dF)*extent;
    if(depth<0){
      raFluid(x,y,px,o);
      const f=sstep(1248,1251,Y);
      oH*=f;oE=mix(0.015,oE,f);
      if(f<0.5)gLab='Joint cavity';
      synNuc=0;
      if(!onBone&&depth> -94)raFibrin(x,y,px,depth,raFibrinShare(x,y,depth,extent));
      return
    }
    if(weight<=0)return false;
    const front=onBone?sstep(0.19,-0.03,wall):0,
      veil=!onBone&&depth<63?raFibrinShare(x,y,depth,1):0;
    synovialStroma(x,y,px,onBone?face*1000:depth,front,med,depth,false,Math.pow(weight*(1-veil),0.6));   // (a cell needs its whole outline inside: this makes up for those it costs)
    if(veil)raFibrin(x,y,px,depth,veil);
    if(weight<1){
      // The ground of the two tissues blends. Native cells give way to
      // inflammatory ones cell by cell, each at its full strength.
      const lab=gLab,h=oH,e=oE,r=oR,n=synNuc,seen=cellSeen,near=px<5;
      oH=oE=oR=0;cellSeen=false;
      if(px<CELL_PX)cellEdge=true;
      if(near)synFew=fibFew=1-weight;
      const native=depth<106?synovium(x,y,px,depth/1000):kneeJoint(x,y,px,dist,o);
      synFew=fibFew=1;
      if(native===false)return false;
      if(gLab==='Subsynovial fat'){
        // Leave whole adipocytes in the deeper, less involved stroma.
        if(-o.K.dF(fcX/1000,fcY/1000)>1.52||fcY>1260090)return;
        oH=h;oE=e;oR=r;gLab=lab;cellSeen=seen;return
      }
      cellSeen=cellSeen||seen;
      const m=near?mx(0,oH-0.06):0;
      oH=mix(oH-m,h-n,weight)+mix(m+n,mx(m,n),det(px,1.05,5.8));
      oE=mix(oE,e,weight);oR=mix(oR,r,weight);
      if(weight>0.5||n>0.6)gLab=lab
    }
    return
  }
  if(fluidProbe)return kneeJoint(x,y,px,dist,o,true);
  if(kneeJoint(x,y,px,dist,o)===false)return false;
  if(gLab==='Joint cavity')raFluid(x,y,px,o)
}
