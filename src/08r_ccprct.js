// Clear cell papillary renal cell tumor. Follow the lining around the ends
// of each profile. The row of low-grade nuclei lies near the lumen and the
// CAIX cups open toward it, including along folds in larger cystic spaces.
const CCPRCT='Clear cell papillary tumor · ';
function renalClearPapillary(x,y,px,depth){
  const tone=vnoise(x/686,y/892,15710)-0.5,tubes=detL(px,8,56),
    signal=stainMode==='ck7'?0.268:stainMode==='caix'?0.135:0;
  gLab=CCPRCT+'tubules';
  if(tubes)ccpProfiles(x,y,px,depth,tone);
  if(tubes<1){
    oE=mix(0.187+0.04*tone,oE,tubes);oH=mix(0.128+0.04*tone,oH,tubes);
    if(signal)oMarker=mix(signal*(1+0.24*tone),oMarker,tubes)
  }
}
function ccpStroma(x,y,px,gap){
  fibro(x,y,px,0.48,15719);
  cellsN(x,y,px,14.7,0.51,2.84,1.96,0.39,15720);
  oH*=sstep(0.5,4.5,gap);
  gLab=CCPRCT+'fibrous stroma'
}
function ccpProfiles(x,y,px,depth,tone){
  // Larger, focally folded profiles break up the closely set tubules.
  voro(x,y,426,0.77,15724);
  const size=h2(vI,vJ,15725);
  let space=depth;
  if(size>0.28&&vF<241){
    const R=mn(54+151*size,cellInr(vI,vJ,426,0.77,15724)-9);
    if(R>53&&R+36>vF&&(depth>424||renalMassFits(x-vDx,y-vDy,R+12))){
      space=mn(space,vF-R-7);
      const a=atan2(vDy,vDx),id=hi(vI,vJ,15726),
        f=0.5+0.5*sin(a*7+2*sin(a*3)+id),
        fold=f*f*sstep(-0.39,0.9,sin(4*a+id))*mn(22,R*0.16),
        r=R*(0.87+0.074*sin(3*a+id)+0.045*cos(5*a))-fold,
        t=13.7+3.7*size;
      if(space<=0)return ccpLining(x,y,px,r-vF,t,(a/TAU+0.5),TAU*(R*0.88-9),id,tone,fold,true)
    }
  }
  // Vary the length of the cut from nearly transverse to longitudinal.
  // Adjacent tubules turn together. Stagger their ends independently.
  const along=0.8*x+0.6*y,across=0.8*y-0.6*x,
    u=along+51*sin(across/138+along/319)+38*vnoise(x/117,y/164,15727),
    v=across+69*sin(along/253)+36*vnoise(x/96,y/104,15728)+
      13*vnoise(x/31,y/37,15729)+1.6*secFibre*speck(x/16,y/19),
    row=floor(v/74),pitch=99+146*h2(row,0,15711),
    t=u/pitch+h2(row,0,15712);
  let i=floor(t),left=i+0.37*(h2(i,row,15713)-0.5),right=i+1+0.37*(h2(i+1,row,15713)-0.5);
  if(t<left){right=left;i--;left=i+0.37*(h2(i,row,15713)-0.5)}
  else if(t>=right){left=right;i++;right=i+1+0.37*(h2(i+1,row,15713)-0.5)}
  const a=(t-(left+right)*0.5)*pitch,b=v-74*(row+0.5),
    rad=26+10.8*h2(i,row,15714),len=mx(0,0.5*(right-left)*pitch-rad-2.1),
    end=mx(0,abs(a)-len),r=hyp(end,b),
    f=mx(0,1-abs(a-0.6*len*(2*h2(i,row,15715)-1))/27),
    fold=f*f*(3-2*f)*(h2(i,row,15716)>0.63&&b>0&&len>27?9:0),
    radius=mn(rad,0.5*(right-left)*pitch-2)-fold-3.5*vnoise(x/22,y/28,15717),
    thick=15+4.1*h2(i,row,15718)+2.7*tone,
    basal=sMin(space-3,radius-r,12);
  if(basal<=0)return ccpStroma(x,y,px,mn(depth,-basal));
  const nr=rad-thick+3.6,total=4*len+TAU*nr,
    s=nr*PI/2+len+a-(a>0?end:-end)+(a>0?1:-1)*nr*atan2(end,abs(b));
  ccpLining(x,y,px,basal,thick,b<0?1-s/total:s/total,total,hi(i,row,15721),tone,fold,false,sstep(35,17,space))
}
function ccpLining(x,y,px,basal,thick,phase,total,id,tone,fold,cyst,cut=0){
  if(basal<0)return ccpStroma(x,y,px,-basal);
  const apical=thick-basal;
  if(apical<0){
    oE=0.027+0.071*h2(id,0,15730);oH=0.006;
    gLab=CCPRCT+(cyst?'cystic space':'tubular lumen');
    return
  }
  const fine=detL(px,1.65,7.6),ck=stainMode==='ck7',ca=stainMode==='caix';
  let e=0.116,h=0.249,m=ck?0.71:ca?0.31:0;
  gLab=CCPRCT+(fold>4?'papillary fold':'clear cell lining');
  if(fine){
    const count=Math.round(total/10.9),pos=phase*count+0.55*h2(id,0,15731)+0.19*secFibre*speck(x/12,y/14),
      k=(floor(pos)+count)%count,z=h2(k,id,15722),q=h2(k,id,15723),
      arc=(pos-floor(pos)-0.5)*total/count,
      lateral=total/(2*count)-abs(arc)+0.64*secFibre*speck(x/4,y/4);
    let w=mn(basal,lateral),
      n=cut<1&&z>0.118&&apical>0.15&&basal>1.1?
        nucl(arc+1.32*(z-0.5),apical-6.21-3.47*(q-0.5),3.27+1.08*q,3.39+0.96*z,1,0,px,2.1+0.51*q,0.47):0,
      mask=n?nM:0;
    if(cut){
      // A cyst or the fibrous rim can flatten a tubular end. Keep the
      // cells spaced along that wall as the original arc disappears.
      unitBorder(x,y,11.5,0.57,15732);
      const r=mn(4.17,cellInr(vI,vJ,11.5,0.57,15732)-0.15),
        on=sstep(0,2.7,apical)*sstep(1,5,basal)*sstep(15,9,apical),
        d=nucl(vDx,vDy,r,r*0.94,1,0,px,2.37,0.42);
      w=mix(w,mn(basal,vB+3.2*sstep(4,0,apical)),cut);
      n=mix(n,d*on,cut);mask=mix(mask,nM*on,cut)
    }
    if(mask>0.5)gLab=CCPRCT+'luminally aligned nucleus';
    e=mix(e,0.04+0.082*q+0.21*line(abs(w),0.42,px)+0.22*line(apical,0.74,px)+0.059*speck(x/2,y/2),fine);
    h=mix(h,0.033+n,fine)-0.064*fine*(1-fine);
    if(ca)m=mix(m,renalCAIX(x,y,px,w,0.92+0.32*(z-0.5),mask),fine);
    if(ck)m=mix(m,c01(0.68+0.32*q+0.26*secFibre*speck(x*0.59,y*0.67)+0.1*tone)*(1-0.88*mask),fine)
  }
  oE=e;oH=h;oMarker=m
}
