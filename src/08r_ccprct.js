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
  if(px<CELL_PX)cellEdge=true;
  fibro(x,y,px,0.48,15719);
  cellsN(x,y,px,14.7,0.51,2.84,1.96,0.39,15720);
  if(px>=CELL_PX)oH*=sstep(0.5,4.5,gap);
  gLab=CCPRCT+'fibrous stroma'
}
// The small tubule at a place, with room um to the next cyst or to the edge of the mass: how deep the place lies in its lining (ccBasal) and how thick
// that is, where along its circumference (ccPhase, 0 to 1) and how long that is, and which way is out, in the tubule's own axes.
let ccBasal=0,ccThick=0,ccPhase=0,ccTotal=0,ccId=0,ccFold=0,ccOutX=0,ccOutY=0;
function ccpTubule(x,y,room,tone,rough){
  // Vary the length of the cut from nearly transverse to longitudinal.
  // Adjacent tubules turn together. Stagger their ends independently.
  const along=0.8*x+0.6*y,across=0.8*y-0.6*x,
    u=along+51*sin(across/138+along/319)+38*vnoise(x/117,y/164,15727),
    v=across+69*sin(along/253)+36*vnoise(x/96,y/104,15728)+
      13*vnoise(x/31,y/37,15729)+1.6*rough*speck(x/16,y/19),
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
    thick=15+4.1*h2(i,row,15718)+2.7*tone,nr=rad-thick+3.6,total=4*len+TAU*nr,
    s=nr*PI/2+len+a-(a>0?end:-end)+(a>0?1:-1)*nr*atan2(end,abs(b));
  ccBasal=sMin(room-3,radius-r,12);ccThick=thick;ccPhase=b<0?1-s/total:s/total;ccTotal=total;ccId=hi(i,row,15721);ccFold=fold;
  ccOutX=(0.8*(a>0?end:-end)-0.6*b)/r;ccOutY=(0.6*(a>0?end:-end)+0.8*b)/r
}
let ccX=0,ccY=0,ccR=0,ccNear=0;   // the next cyst, and the room to the edge of the mass
// Larger, focally folded profiles break up the closely set tubules. Finds the one near (x,y) and returns the room to it or to the edge of the mass,
// which lies `depth` um away.
function ccpSpace(x,y,depth){
  voro(x,y,426,0.77,15724);
  const size=h2(vI,vJ,15725);
  ccR=0;ccNear=depth;
  if(size>0.28&&vF<241){
    const R=mn(54+151*size,cellInr(vI,vJ,426,0.77,15724)-9);
    if(R>53&&R+60>vF&&(depth>424||renalMassFits(x-vDx,y-vDy,R+12))){ccR=R+7;ccX=x-vDx;ccY=y-vDy;return mn(depth,vF-ccR)}
  }
  return depth
}
function ccpRoom(x,y){return ccpSpace(x,y,ccNear>60?ccNear:-1000*sdf(renalMassShape,x/1000,y/1000)-renalMassRim(x,y))}
// Room at the middle of nucleus k of tubule id, near (x,y): step to it by where the last place lay in the lining.
function ccpNucleus(x,y,k,id){
  const z=h2(k,id,15722),q=h2(k,id,15723);
  for(let n=0;n<9;n++){
    ccpTubule(x,y,ccpRoom(x,y),0,0);
    if(ccId!==id)return 0;
    const count=Math.round(ccTotal/10.9),pos=ccPhase*count+0.55*h2(id,0,15731),
      off=pos-k-0.5,arc=(off-count*Math.round(off/count))*ccTotal/count+1.32*(z-0.5),out=ccThick-ccBasal-6.21-3.47*(q-0.5);
    x-=out*ccOutX+arc*ccOutY;y-=out*ccOutY-arc*ccOutX
  }
  return ccpRoom(x,y)
}
function ccpProfiles(x,y,px,depth,tone){
  const space=ccpSpace(x,y,depth);
  if(ccR&&space<=0){
    const a=atan2(vDy,vDx),id=hi(vI,vJ,15726),R=ccR-7,
      f=0.5+0.5*sin(a*7+2*sin(a*3)+id),
      fold=f*f*sstep(-0.39,0.9,sin(4*a+id))*mn(22,R*0.16),
      r=R*(0.87+0.074*sin(3*a+id)+0.045*cos(5*a))-fold,
      t=13.7+3.7*h2(vI,vJ,15725);
    return ccpLining(x,y,px,r-vF,t,(a/TAU+0.5),TAU*(R*0.88-9),id,tone,fold,true)
  }
  ccpTubule(x,y,space,tone,secFibre);
  if(ccBasal<=0)return ccpStroma(x,y,px,mn(depth,-ccBasal));
  ccpLining(x,y,px,ccBasal,ccThick,ccPhase,ccTotal,ccId,tone,ccFold,false,space)
}
function ccpLining(x,y,px,basal,thick,phase,total,id,tone,fold,cyst,room=1e4){
  if(basal<0)return ccpStroma(x,y,px,-basal);
  const apical=thick-basal;
  if(apical<0){
    oE=0.027+0.071*h2(id,0,15730);oH=0.006;
    gLab=CCPRCT+(cyst?'cystic space':'tubular lumen');
    return
  }
  const fine=detL(px,1.65,7.6),ck=stainMode==='ck7',ca=stainMode==='caix',cut=sstep(35,17,room);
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
    // A cyst or the fibrous rim can flatten a tubular end. Keep the
    // cells spaced along that wall as the original arc disappears.
    // Each nucleus belongs to one of the two rows by its own middle.
    if(n&&room<46&&unitOnce(k,id,15733,x,y,ccpNucleus)<26)n=mask=0;
    if(cut){
      unitBorder(x,y,11.5,0.57,15732);
      w=mix(w,mn(basal,vB+3.2*sstep(4,0,apical)),cut);
      const i=vI,j=vJ,dx=vDx,dy=vDy;
      if(apical>0.5&&apical<14&&basal>1&&unitOnce(i,j,15734,x-dx,y-dy,ccpRoom)<26){
        const r=mn(3.9,cellInr(i,j,11.5,0.57,15732)-0.15),
          d=nucl(dx,dy,r,r*0.94,1,0,px,2.37,0.42),m=nM;
        if((d>0||cellTry)&&(px>=CELL_PX||cellAsk(i,j,15732,dx,dy,r,r*0.94,1,0))){n=mx(n,d);mask=mx(mask,m)}
      }
    }
    if(mask>0.5)gLab=CCPRCT+'luminally aligned nucleus';
    e=mix(e,0.04+0.082*q+0.21*line(abs(w),0.42,px)+0.22*line(apical,0.74,px)+0.059*speck(x/2,y/2),fine);
    h=mix(h,0.033+n,fine)-0.064*fine*(1-fine);
    if(ca)m=mix(m,renalCAIX(x,y,px,w,0.92+0.32*(z-0.5),mask),fine);
    if(ck)m=mix(m,c01(0.68+0.32*q+0.26*secFibre*speck(x*0.59,y*0.67)+0.1*tone)*(1-0.88*mask),fine)
  }
  oE=e;oH=h;oMarker=m
}
