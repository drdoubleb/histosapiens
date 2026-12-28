// Plasma cells in marrow. Track the membrane and cytoplasm of each
// profile separately. Occasional normal plasma cells remain polytypic.
function mmMark(edge,c,n,hof,px,kappa,w,i,j){
  const cyt=w*c*(1-n);
  if(stainMode==='cd138'){
    const affinity=h2(i,j,4916),rim=aa(0.54+0.51*affinity-edge,px+0.72),
      base=(0.54+0.26*affinity)*(1-0.19*hof);
    oMarker=mx(oMarker,cyt*mix(base,0.89+0.11*affinity,rim))
  }else if(stainMode===(kappa?'kappa':'lambda'))oMarker=mx(oMarker,cyt*(1-0.71*hof))
}
// The plane of section can miss the Golgi region. When visible it
// curves around one side of the nucleus, fading into the cytoplasm.
function mmHof(u,v,off,scale,px,i,j){
  const depth=h2(i,j,4914);
  if(depth<0.19)return 0;
  const size=h2(i,j,4913),tilt=h2(i,j,4915)-0.5,
    y=v/scale-2.31*tilt,
    x=u/scale+off+0.46*(size-0.5)-y*(0.11*y+0.64*tilt),
    d=hyp(x,y*(0.68+0.42*size)),
    r=2.45+1.14*size+0.12*px;
  return (0.46+0.39*depth)*sstep(0.19,0.98,depth)*sstep(r,0.36,d)
}
// A small clone intermingled with precursors in otherwise cellular cords.
// Decide at the candidate's centre to maintain each cell as one profile.
function alClone(i,j,cx,cy){
  return h2(i,j,4902)<0.042+0.29*sstep(0.57,0.95,vnoise(cx/48,cy/48,4903))
}
function mmClock(u,v,r,a,px){
  let n=nucl(u,v,r,r*0.95,1,0,px,1.84,0.52);
  if(nM&&px<1.25){
    const theta=atan2(v,u),z=hyp(u,v)/r,
      q=cos((a<2?5:a<4?6:7)*theta+a+0.35*sin(3*theta+a));
    n+=nM*det(px,0.48,1.25)*sstep(0.33,0.71,z)*(0.085+0.73*q)
  }
  return n
}
let mmE=0,mmH=0;
function alProfile(dx,dy,px,a,span,fade,i,j){
  const u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a),r=span+2.17,
    d=r-hyp(u,v*1.13),c=aa(d,px)*fade;
  if(c>0){
    const hof=mmHof(u,v,2.27,0.79,px,i,j),
      n=mmClock(u-1.92,v,r*0.533,a,px);
    mmE=c*(0.24-0.14*hof);
    mmH=mwNuc(c*(0.45-0.368*hof),fade*n,fade,px,1.438,r*r*0.27);
    if(immuneStain)mmMark(d,c,nM,hof,px,false,det(px,2.5,7.5),i,j)
  }
  return c
}
// Average coverage when the cells are too small to resolve.
function mmMeanDAB(cord){
  if(stainMode==='cd138')return cord?0.249:0.338;
  if(stainMode==='lambda')return cord?0.35:0.449;
  return stainMode==='kappa'?0.0045:0
}
// The diffuse infiltrate leaves some of the intertrabecular fat intact.
// Reserve a distinct key for this set of adipocyte radii and clearances.
function mmSet(red){
  const t=0.37-0.27*red;
  MWP=t<0.208?0.5*t/0.208:lut(MWTP,t);MWC=1.3;MWQ=0.6;mwL=46;mwG=1;
  mwCE=0.256;mwCH=0.358;mwCR=0.009;mwPF=t;
  const D=0.85*(mwCE-MWXE)+0.7*mwCH+0.82*mwCR,
    w=-Math.log(1-(1-t)*(1-exp(-D)))/D;
  mwFE=mix(MWXE,mwCE,w);mwFH=w*mwCH;mwFR=w*mwCR
}
// Shared by intertrabecular sheets and lytic lesions. At each profile
// fit the eccentric nucleus (or occasionally two smaller nuclei) entirely
// within the borders. The clear zone lies beside it, toward the centre.
function mmPlasmaField(x,y,px,room=1e9,cord=false,lesion,mmMeg=false,mmMDx=0,mmMDy=0){
  const w=det(px,1.7,7.4);
  gLab='Myeloma · sheets of plasma cells';
  let E=0.256,H=cord?0.358:0.417,R=0.009;
  if(w){
    unitBorder(x,y,14.3,0.7,4904,3);
    const i=vI,j=vJ,dx=vDx,dy=vDy,cx=x-dx,cy=y-dy,seed=h2(i,j,4905),
      a=TAU*h2(i,j,4906),ca=cos(a),sa=sin(a),u=dx*ca+dy*sa,v=dy*ca-dx*sa;
    if(lesion&&room<30)room=mmCutRoom(cx,cy,lesion);
    if(cord){
      if(room<18)room=fatRoom(cx,cy);
      if(mwN<mwTh+0.056)room=mn(room,trabD(cx,cy,mwTh,trabN(cx,cy))-liningWidth(cx,cy));
      if(mwDc<22)room=mn(room,mwSh?(-sdf(mwSh,cx/1000,cy/1000)-mwCt)*1000:px<CELL_PX&&x===gX?mwRoom(i,j,dx,dy):mwDc);
      if(ocNear)room=mn(room,ocClear(cx,cy))
    }
    // Tangential profiles and small islands of residual hematopoietic
    // cells among more compact sheets of plasma cells.
    if(cord&&room>0&&mmMeg)room=mn(room,hyp(mmMDx-dx,mmMDy-dy)-20);
    const vascular=cord||!!lesion,q=vnoise(cx/112,cy/112,4907),blood=vascular?mwChannel(cx,cy):1e9;
    let e=0.339,h=0.115,r=0;
    if(vascular){
      const d=mwChannel(x,y),lumen=aa(-d,px);
      e=mix(e,0.093,lumen)+0.17*line(abs(d),0.65,px);h*=1-0.93*lumen;
      if(px<4&&d<0)gLab='Marrow sinusoid';
      if(blood>=2.8)room=mn(room,blood+0.74)
    }
    if(blood<2.8){
      if(room>3.8&&blood<-2.7&&vF<4.1)r=1.31*redFree(dx,dy,px,3.3,hi(i,j,4908));
      if(room>3.8&&abs(blood)<2.7&&vF<3.7&&cellInr(i,j,14.3,0.7,4904)>3.6){
        mwChannel(cx,cy);
        h+=nucl(dx,dy,3.25,1.12,mwTx,mwTy,px,1.89,0.27);
        if(nM>0.5&&px<2.5)gLab='Sinusoidal endothelium'
      }
    }else if(seed<0.046+(cord?0.41:0.13)*sstep(0.57,0.88,q)){
      if(room>4){
        const rn=mn(2.92,cellInr(i,j,14.3,0.7,4904)-0.4),m=aa(rn+1.25-vF,px);
        h+=nucl(dx,dy,rn,rn*0.93,1,0,px,2.32,0.23);
        e+=0.23*m;if(px<3&&m>0.5)gLab='Haematopoietic cell'
      }
    }else if(room>3.8){
      const t=h2(i,j,4909),large=t>0.935,k=(4904&15)*80,
        b=large?1.12:2.38,d=large?2.69:0;
      let fit=mn(room,8.11+1.07*t)-hyp(b,d);
      for(let p=k+6;p<k+30;p+=3){
        const z=sides[p]*ca+sides[p+1]*sa;
        fit=mn(fit,sides[p+2]-b*z-(large?d*abs(sides[p+1]*ca-sides[p]*sa):0))
      }
      // A tight neighbour on the nuclear side shifts the nucleus
      // toward the centre before reducing its size.
      const pair=large&&fit>2.87;
      let off=b;
      if(!pair&&fit<3.28){
        off=1.04;fit=mn(room,8.11+1.07*t)-off;
        for(let p=k+6;p<k+30;p+=3)
          fit=mn(fit,sides[p+2]-off*(sides[p]*ca+sides[p+1]*sa))
      }
      const rr=mn(pair?2.49:3.11+0.72*h2(i,j,4910),fit-0.37),
        edge=sMin(vBS-0.18,mn(room,8.11+1.07*t)-hyp(u,v*1.08),1.72)+0.21*speck(x*0.7,y*0.7),
        c=aa(edge,px+0.27);
      if(c>0){
        const hof=mmHof(u,v,off<2?2.78:2.25,1,px,i,j),
          n=rr>1.63?mmClock(u-off,pair?abs(v)-d:v,rr,a,px):0,
          cover=rr>1.63?nM:0;
        e=mix(e,0.2+0.109*t-0.155*hof,c);
        h=mix(h,0.405+0.177*t-0.399*hof,c);
        if(n)h=mwNuc(h,n,1,px,1.438,rr*rr*0.95);
        const bg=h2(i,j,4911)<0.019;
        if(immuneStain)mmMark(edge,c,cover,hof,px,bg&&h2(i,j,4912)<0.61,w,i,j);
        if(c>0.5&&px<3)gLab=bg?'Plasma cell':pair?'Myeloma · binucleate plasma cell':
          hof>0.54&&cover<0.5?'Myeloma · perinuclear hof':cover>0.65?'Myeloma · eccentric nucleus':'Myeloma · plasma cell'
      }
    }
    E=mix(E,e,w);H=mix(H,h,w);R=mix(R,r,w)
  }
  if(immuneStain&&w<1){
    oMarker+=mmMeanDAB(cord)*(1-w)
  }
  oE+=E;oH+=H;oR+=R
}
