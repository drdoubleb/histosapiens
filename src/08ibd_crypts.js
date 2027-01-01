// Chronic active colitis. Each pair of normal 78 µm crypt slots can
// accommodate two separate glands or one common mouth and two limbs.
// Follow the epithelial row round each blind end, the crotch of a fork
// and the lip opening onto the surface. Fit whole cells on every arc.
let ibdQ=0,ibdSpan=0,ibdEnd=0,ibdPusRadius=0,ibdFork=false;
function ibdWall(u,g,pair,k,a,uc,probe){
  // Where the disease is mild the glands still stand as in the normal lining (colCrypt).
  const h=h2(k,0,133),ci=colCrypt(k),mild=sstep(0.45,0,a),
    fork=a>0.32&&h2(pair,0,8621)<(uc?0.34:0.22),
    pus=!fork&&a>0.48&&h2(k,0,8622)<(uc?0.155:0.079),
    split=171+57*h2(pair,0,8623),sh=h2(k,0,8624),
    end=mix(404.5-40*h-a*(14+(fork?79:152)*sh*sh),520-coR[ci+2],mild),
    neck=mix(5.5+a*(fork?4.1:pus?1.4:1.4*(0.5+h)),coR[ci+1],mild),
    r=neck+(pus?8.2*sstep(40,148,g):fork?-2:0),
    x=fork?abs(u):(k&1?u:-u)-(k&1?1:-1)*coR[ci]*mild,dx=x-39,cr=39-r,
    arc=fork?(cr-15)*PI/2+end-split:0,cap=PI*((pus?neck+8.2:r)+15),
    half=fork?78:39,lip=26,flat=half-neck-lip,
    span=arc+cap+end-lip+(lip-15)*PI/2+flat;
  let d,q;
  if(g>end){
    d=hyp(dx,g-end)-r;
    q=arc+(atan2(dx,g-end)+PI/2)*(r+15)
  }else if(fork&&g<split){
    const inner=cr-hyp(x,split-g),
      outer=x-neck-(39+r-neck)*sstep(split-108,split,g);
    if(inner>outer){d=inner;q=(cr-15)*atan2(x,split-g)}
    else{d=outer;q=arc+cap+end-g}
  }else if(dx<0){d=-dx-r;q=fork?arc+g-split:g-end}
  else{d=dx-r;q=arc+cap+end-g}
  if(g<lip){
    const a=fork?x:abs(dx),b=mx(0,neck+lip-a);
    d=lip-hyp(b,lip-g);
    q=span-half+a+b-(lip-15)*atan2(b,lip-g)
  }
  if(probe)return d;
  ibdFork=fork;ibdEnd=end;ibdPusRadius=pus?r:0;
  if(d>=0&&d<21){
    // An ordinary crypt starts at the midpoint of its basal arc.
    const len=fork?span:span-cap/2;
    if(!fork)q=(dx<0?-1:1)*abs(q-cap/2);
    ibdSpan=Math.round(len/6.4)*6.4;ibdQ=(fork&&u<0?-1:1)*q*ibdSpan/len
  }
  return d
}
function ibdPus(t,g,px,d,end,r,k){
  const top=109+55*h2(k,0,8625),w=det(px,1.5,6),
    fill=sstep(-10,10,g-top-9*speck(t/14,g/19));
  gLab=fill>0.5?'Crypt abscess':'Crypt lumen';
  if(!fill){oH+=0.045;return}
  oH+=0.056+0.085*vnoise(t/8,g/15,8627);
  oE+=0.18+0.14*speck(t*0.5,g*0.5)*secDetail;
  if(w){
    voro(t+k*92,g,8.38,0.56,8628);
    const a=abs(abs(t-vDx)-39),b=mx(0,g-vDy-end),
      fit=mn(r-hyp(a,b),cellInr(vI,vJ,8.38,0.56,8628));
    if(g-vDy>top&&fit>2.73&&h2(vI,vJ,8629)>0.07){
      const f=6.3/mn(5,fit),h=oH,e=oE;
      leuko(vDx*f,vDy*f,vF*f,px*f,h2(vI,vJ,8630)*0.59);
      oH=mix(h,oH,w);oE=mix(e,oE,w);gLab=fill>0.5?'Crypt abscess':'Crypt lumen'
    }else if(vF<2.1&&d< -1)oH+=w*1.34*sstep(0.2,0.7,speck(t*0.62,g*0.62))
  }
  oH=mix(0.045,oH+0.21*(1-w),fill);oE=fill*(oE+0.14*(1-w))
}
// Bend together the two limbs of a fork. At each end of a pair
// the displacement and its derivative vanish. The next pair can
// then have a different degree of activity without slicing a gland.
function ibdBend(u,t,g,a){
  return u+a*sstep(78,20,abs(u))*(11*sin(g/58+t/126)+5*sin(g/33-t/54)+1.62*speck(t/22,g/19))
}
// A cell that straddles two slots belongs to the same gland on
// both sides. At a narrow gap the other gland can limit its size.
function ibdRoom(t,g,uc,pair,a){
  const u=ibdBend(t-156*pair-78,t,g,a),k=pair*2+(u>0?1:0);
  let d=ibdWall(u,g,pair,k,a,uc,true);
  if(abs(u)<7)d=mn(d,ibdWall(u,g,pair,k^1,a,uc,true));
  else if(abs(u)>71){
    const side=u>0?1:-1,b=ibdActivity(gOrg,t+side*156,uc);
    d=mn(d,ibdWall(u-side*156,g,pair+side,k+side,b,uc,true))
  }
  return mn(478-g,0.81*(d-21))
}
function ibdCrypts(t,g,px,activity,uc,edge){
  if(g<0||g>478||activity<0.06)return false;
  const detail=detL(px,9,42),a=activity;
  if(detail){
    const pair=floor(t/156),u0=t-156*pair-78,
      u=ibdBend(u0,t,g,a),
      k=pair*2+(u>0?1:0),
      d=ibdWall(u,g,pair,k,a,uc,false),end=ibdEnd,fork=ibdFork,pus=ibdPusRadius;
    if(d<0){
      if(pus&&g>89)ibdPus(u,g,px,d,end,pus,k);
      else{gLab='Crypt lumen';oH+=0.045}
    }else if(d<21){
      const seed=fork?pair:k,cell=floor(ibdQ/12.8),
        active=abs((cell+0.5)*12.8)<ibdSpan-42&&h2(cell,seed,8631)<a*(pus?0.28:0.044),
        gob=(abs((floor(ibdQ/6.4)+0.5)*6.4)>ibdSpan-27?0.22:0.55)*(1-0.84*a);
      gLab=g<24?'Regenerating surface epithelium':fork?'Branched crypt':end<319?'Shortened crypt':'Distorted crypt';
      colEpi(ibdQ,d,21,px,6.4,active?0:gob,seed,0.52,0,0.015);
      if(active&&px<5){
        const w=det(px,1.5,5),x=ibdQ-(cell+0.5)*12.8,y=d-6.2-1.34*h2(cell,seed,8632),
          h0=oH,e0=oE,m=leuko(x*1.48,y*1.48,hyp(x,y)*1.48,px*1.48,h2(cell,seed,8633)*0.59);
        oH=mix(h0,oH-h0*m,w);oE=mix(e0,oE-e0*m,w);
        if(m>0.5)gLab='Cryptitis'
      }
    }else{
      const w=det(px,1.3,5.5),basal=sstep(318,431,g);
      gLab='Inflamed lamina propria';
      oE+=0.29+secDetail*0.14*speck(gX/9,gY/3);
      let n=0;
      if(w){
        // Cells in the lamina propria keep their shape when the
        // adjacent gland bends. Test clearance at the cell's centre.
        voro(0.8*t-0.6*g,0.6*t+0.8*g,8.46,0.61,8634);
        const x=t-0.8*vDx-0.6*vDy,j=floor(x/156),z=j===pair?a:ibdActivity(gOrg,x,uc);
        if(vF<5+px*0.5&&h2(vI,vJ,8635)<0.69+0.31*z){
          const b=g+0.6*vDx-0.8*vDy;
          let room=ibdRoom(x,b,uc,j,z);
          if(edge)room=mn(room,t<edge?edge-x:x-edge);   // keep whole cells on each side of the rectal join
          const fit=mn(cellInr(vI,vJ,8.46,0.61,8634),room),pick=h2(vI,vJ,8636);
          if(fit>2.94&&pick<z*(0.19+0.67*sstep(312,431,b))){
            n=plasmaCell(vDx,vDy,px,w,fit,h2(vI,vJ,8637)*TAU);
            if(gLab==='Plasma cell'&&b>398)gLab='Basal plasma cell'
          }else if(fit>3.38&&pick>1-0.134*z){
            const h0=oH,e0=oE,f=6.3/mn(5,fit);
            const c=leuko(f*vDx,f*vDy,f*vF,f*px,0.59*h2(vI,vJ,8638));
            n=oH-h0;oH=h0;oE=e0-0.028*w*c
          }else if(fit>2.27&&pick<0.69+0.16*z){
            const rn=mn(fit-0.1,2.31+0.4*h2(vI,vJ,8637));
            n=nucl(vDx,vDy,rn,rn,1,0,px,2.54,0.1);
            if(nM>0.5)gLab='Lymphocyte'
          }else if(fit>1.4)n=mucosalCell(px,w,room,fit,false)
        }
      }
      oH+=0.035+0.035*a+mix(0.108+(0.17+0.04*basal)*a,n,w)
    }
  }else gLab='Inflamed colonic mucosa';
  if(detail<1){oH=mix(0.155+0.095*a,oH,detail);oE=mix(0.33+0.005*a,oE,detail);oR*=detail}
  return true
}
