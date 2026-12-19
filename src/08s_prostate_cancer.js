// Acinar adenocarcinoma of the prostate. The primary and both bone
// deposits share the same epithelial profiles. A site is the centre
// of a whole gland, in micrometres. Its available radius is measured
// against the organ, host glands or bone at that point.
const PCA='Prostatic adenocarcinoma · ';
function pcaRadius(t,r,sd){
  // Round the highest peaks smoothly inside the allotted radius.
  return r*sMin(1,0.87+0.082*sin(2*t+sd)+0.042*cos(3*t-sd)+0.023*sin(5*t+sd),0.019)
}
// Open nuclei with a dark margin and an eosinophilic nucleolus.
function pcaNucleus(dx,dy,i,j,r,c,s,px){
  const z=h2(i,j,3511),a=mn(4.15+0.45*z,r),b=a*(0.71+0.22*h2(i,j,3512));
  const n=nucl(dx,dy,a,b,c,s,px,2.55-0.46*z,0.49+0.2*z);
  if(n&&px<1.7&&a>3.35&&h2(i,j,3513)<0.72){
    const t=TAU*h2(i,j,3514),l=aa(0.73+0.49*z-hyp(dx-1.21*cos(t),dy-1.21*sin(t)),px)*det(px,0.5,1.7);
    if(l>0.5)gLab=PCA+'prominent nucleolus';
    oE+=l*1.86;
    return n+0.51*l
  }
  return n
}
// The individual glands have a single crowded row of malignant cells.
// Each nucleus sits against its own stretch of the curved outer wall.
function pcaAcinus(dx,dy,r,t,d,sd,px){
  const wall=14+2.8*h2(sd,1,3515);
  if(d>wall){
    const z=h2(sd,1,3516);
    if(z<0.18){
      oH+=0.33+0.09*vnoise(dx/4,dy/5,3517);oE+=0.12;
      gLab=PCA+'blue mucin'
    }else{
      oE+=z>0.79?0.43:0.036;
      gLab=PCA+(z>0.79?'pink secretion':'acinar lumen')
    }
    return
  }
  gLab=PCA+'small acinus';
  const w=det(px,1.35,5);
  let n=0,border=0;
  if(w){
    const m=Math.round(TAU*(r*0.87-6.8)/8.84),a0=(0.5+t/TAU)*m,k=floor(a0);
    border=line((0.5-abs(a0-k-0.5))*TAU*mx(5,r*0.87-d)/m,0.28,px);
    for(let p=k-1;p<=k+1;p++){
      const i=p<0?p+m:p>=m?p-m:p,
        q=TAU*((i+0.5+0.12*(h2(i,sd,3518)-0.5))/m-0.5),
        z=pcaRadius(q,r,sd)-6.6-1.72*(h2(i,sd,3519)-0.5),a=cos(q),b=sin(q),
        u=dx-a*z,v=dy-b*z;
      if(abs(u)<6.5&&abs(v)<6.5)n=mx(n,pcaNucleus(u,v,i,sd,mn(4.59,z*PI/m+0.34),a,b,px))
    }
  }
  oH+=mix(0.481,0.199-0.058*border+n*(1-0.175*sstep(0.6,1.75,px)),w);
  oE+=mix(0.162,0.244+0.091*(vnoise(dx/6,dy/6,3520)-0.5)-0.081*mn(n,1)-0.081*border,w);
  oY+=0.024*(1-w)
}
// Multiple punched-out spaces within one epithelial sheet. Keep each
// lumen well inside the sheet. Its margin limits the surrounding nuclei.
function pcaHole(x,y,dx,dy,r,sd){
  voro(x,y,39,0.57,3521);
  const u=dx-vDx,v=dy-vDy,b=pcaRadius(atan2(v,u),r,sd)-hyp(u,v);
  return b<18?1e3:vF-mn(mn(7+7*h2(vI,vJ,3522),cellInr(vI,vJ,39,0.57,3521)-4),b-11)
}
function pcaCribriform(x,y,dx,dy,r,d,sd,px){
  const gap=pcaHole(x,y,dx,dy,r,sd);
  if(gap<0){oE+=0.047;gLab=PCA+'cribriform lumen';return}
  gLab=PCA+'cribriform growth';
  const w=det(px,1.2,5);
  let n=0,border=0;
  if(w){
    voro2(x,y,9.6,0.57,3523);
    border=line(0.5*(vF2-vF),0.23,px);
    if(vF<5.8){
      const i=vI,j=vJ,u=vDx,v=vDy,a=dx-u,b=dy-v,
        edge=d>13?d:pcaRadius(atan2(b,a),r,sd)-hyp(a,b),
        space=mn(edge,pcaHole(x-u,y-v,a,b,r,sd)),q=PI*h2(i,j,3524);
      if(space>3.7)n=pcaNucleus(u,v,i,j,mn(0.83*space,cellInr(i,j,9.6,0.57,3523)-0.1),cos(q),sin(q),px)
    }
  }
  oH+=mix(0.482,0.214-0.064*border+n*(1-0.22*sstep(0.6,1.75,px)),w);
  oE+=mix(0.156,0.235+0.09*(vnoise(dx/6,dy/6,3525)-0.5)-0.082*mn(n,1)-0.071*border,w);
  oY+=0.024*(1-w)
}
function pcaGland(x,y,px,room,grade,o){
  if(room<=0)return false;
  const pitch=grade?215:91,seed=grade?3501:3500;
  voro(x,y,pitch,0.61,seed);
  const dx=vDx,dy=vDy,f=vF,i=vI,j=vJ;
  const cache=o.pcaFit||(o.pcaFit=new Float64Array(128*3).fill(NaN)),
    k=((i+11*j)&63)*3+grade*192;
  if(cache[k]!==i||cache[k+1]!==j){
    const h=hi(i,j,seed),a=pitch*(i+0.5+0.61*((h&65535)/65536-0.5)),
      b=pitch*(j+0.5+0.61*((h>>>16)/65536-0.5));
    const r=cellInr(i,j,pitch,0.61,seed)-1.5;
    cache[k]=i;cache[k+1]=j;
    cache[k+2]=mn(r,(o.pcaHost?pcaSpace(a,b,grade,o):pcaBoneLimit(a,b,o))-2)
  }
  const r=cache[k+2];
  if(r<18||f>=r+(px<0?-px:0))return false;
  const sd=hi(i,j,3502)%65536,t=atan2(dy,dx),d=pcaRadius(t,r,sd)-f;
  if(px<0)return d>px;
  if(d<=0)return false;
  if(grade&&r>=44)pcaCribriform(x,y,dx,dy,r,d,sd,px);
  else pcaAcinus(dx,dy,r,t,d,sd,px);
  return true
}

// The architectural patterns are assigned once for each whole gland.
function pcaPattern(x,y){
  return mx(1530-hyp(x-10800,y-909390),mx(922-hyp(x-9300,y-907710),715-hyp(x-8590,y-910460)))
}
function pcaEdge(x,y,o,d=sdf(o.sh,x/1000,y/1000)){
  return -1000*d+915*(vnoise(x/1160,y/880,3530)-0.5)+370*(vnoise(x/346,y/294,3531)-0.5)
}
function pcaKeep(x,y,i,j,o){
  // Reuse the decision for the whole benign acinus. Use its own
  // lattice index so pan order and the size of a tile do not matter.
  const a=o.pcaRetain||(o.pcaRetain=new Int32Array(64*3)),k=((i+11*j)&63)*3;
  if(a[k]!==i||a[k+1]!==j){
    a[k]=i;a[k+1]=j;
    a[k+2]=pcaEdge(x,y,o)<mx(285,8+704*h2(i,j,3532))||h2(i,j,3533)<0.07?1:0
  }
  return a[k+2]
}
function pcaDuctGap(x,y,o){
  const X=x/1000,Y=y/1000,g=o.pcaHost.ducts||(o.pcaHost.ducts=prostaticTrees(false)),
    nearby=g.grid[floor(X*4)+floor((Y-880)*4)*300];
  let gap=1e3;
  if(nearby)for(const b of nearby){
    const d=ductDistance(b,X,Y);
    if(d>=-0.27)gap=mn(gap,d*1000)
  }
  return gap
}
// Retain the ducts, larger folded benign glands at the margin and
// occasional benign glands deep within the tumour. Measure the available
// space by the same lattice and inradii as the normal prostate.
function pcaSpace(x,y,grade,o){
  let r=mn(pcaEdge(x,y,o),-1000*sdf(o.pcaHost.sh,x/1000,y/1000)-188);
  if(r<20)return 0;
  r=mn(r,hyp(x-12900,y-908700)-172);
  r=mn(r,(grade?1:-1)*pcaPattern(x,y));
  if(r<20)return 0;
  r=mn(r,pcaDuctGap(x,y,o)-40);
  if(r<20)return 0;
  const u=floor(x/430),v=floor(y/430);
  for(let j=v-1;j<=v+1;j++)for(let i=u-1;i<=u+1;i++){
    const h=hi(i,j,351),a=430*(i+0.5+0.85*((h&65535)/65536-0.5)),
      b=430*(j+0.5+0.85*((h>>>16)/65536-0.5)),d=hyp(x-a,y-b);
    if(d>401||!pcaKeep(a,b,i,j,o))continue;
    r=mn(r,d-cellInr(i,j,430,0.85,351)-9)
  }
  return r
}
// A crescent of compressed malignant glands inside the sheath. The
// intervening septa taper out where adjacent acini run into each other.
// t is the angle about the fascicle and b the distance from its rim.
function pcaSleeve(t){
  return sstep(-2.45,-1.94,t)*sstep(1.91,1.5,t)*(42+6*sin(3*t+0.7)+5*sin(6*t-0.3)+3*sin(11*t))
}
function pcaAlong(t,y){
  return 96*t+5*sin(3*t)-3*sin(6*t+0.7)+0.18*y
}
function pcaArc(t,b,h){
  const y=b-0.5*h,u=pcaAlong(t,y),
    i=floor(u/57),s=u-57*(i+0.5),j=s<0?i:i+1,
    cleft=j%3?8*sstep(-4,4,j&1?y:-y):0;
  const bound=sMin(b-1.5-sin(10*t),h-b-2.5+sin(14*t),10);
  return sMin(bound,26.5-abs(s)+cleft,15)
}
function pcaLumen(t,b,h){
  const y=b-0.5*h,u=pcaAlong(t,y),
    i=floor(u/57),s=u-57*(i+0.5),r=3.4+3.6*h2(i,0,3540),a=9+10*h2(i,0,3541);
  return hyp(s*r/a,y-1.7*sin(8*t)-1.2*cos(11*t))-mn(r,h*0.5-12)
}
// Distances in the section of the nerve, relative to the fascicle centre.
function pcaU(x,y){return x*1.07+0.19*y+3.4*sin(y/24)}
function pcaV(x,y){return y*0.92-0.11*x+4.2*sin(x/37)}
function pcaBin(x,y){return floor(x/13)+32*floor(y/13)+528}
function pcaInside(x,y,outer){
  const u=pcaU(x,y),v=pcaV(x,y),
    t=atan2(v,u),b=hyp(u,v)-77,h=pcaSleeve(t);
  if(outer)return b-h-11;
  if(b<1||b>h-1)return -1;
  return mn(pcaArc(t,b,h),pcaLumen(t,b,h))
}
// Pack whole nuclei once in slide coordinates. Try the larger ones
// first, then fit a few smaller ones into the narrowest stretches.
// Check both the gland edge and the lumen around the entire nucleus.
function pcaRows(){
  const bins=[];
  for(let i=0;i<4096;i++){
    const a=4.2*h2(i,0,3542)-2.37,d=79+h2(i,1,3542)*pcaSleeve(a),
      u=d*cos(a),v=d*sin(a),x=0.92*u-0.19*v,y=1.07*v+0.11*u,
      r=i<1900?4.4:i<3000?3.9:3.35,k=pcaBin(x,y);
    let ok=true;
    for(let j=k-32;j<=k+32&&ok;j+=32)for(let l=j-1;l<=j+1;l++)for(let p=bins[l];p;p=p.next)
      if(hyp(p.x-x,p.y-y)<p.r+r+0.47)ok=false;
    if(!ok||pcaInside(x,y)<2.5)continue;
    for(let j=0;j<16;j++){
      const t=TAU*((j*5)&15)/16;
      if(pcaInside(x+(r+0.42)*cos(t),y+(r+0.42)*sin(t))<=0){ok=false;break}
    }
    if(ok){
      const t=PI*h2(i,1,3543);
      bins[k]={i,x,y,r,c:cos(t),s:sin(t),next:bins[k]}
    }
  }
  return bins
}
function pcaCrescent(x,y,px,t,b,h,o){
  if(pcaArc(t,b,h)<0){
    oE+=0.61+0.16*(vnoise(x/24,y/16,3534)-0.5);oH+=0.035;gLab='Perineural connective tissue';return
  }
  if(pcaLumen(t,b,h)<0){oE+=0.063;gLab=PCA+'acinar lumen';return}
  const w=det(px,1.2,5);
  let n=0,border=0;
  if(w){
    const bins=o.pcaRows||(o.pcaRows=pcaRows()),a=x-12900,d=y-908700,k=pcaBin(a,d);
    let first=1e3,second=1e3;
    for(let j=k-32;j<=k+32;j+=32)for(let l=j-1;l<=j+1;l++)for(let p=bins[l];p;p=p.next){
      const u=a-p.x,v=d-p.y,q=hyp(u,v);
      if(q<first){second=first;first=q}else if(q<second)second=q;
      if(q<6.5)n=mx(n,pcaNucleus(u,v,p.i,0,p.r,p.c,p.s,px))
    }
    border=line((second-first)*0.5,0.23,px)
  }
  oH+=mix(0.515,0.207-0.058*border+n*(1-0.19*sstep(0.6,1.75,px)),w);
  oE+=mix(0.161,0.245+0.09*(vnoise(x/6,y/6,3544)-0.5)-0.081*mn(n,1)-0.081*border,w);
  oY+=0.024*(1-w);
  gLab=PCA+'perineural invasion'
}
function pcaNerve(x,y,px,o){
  const a0=x-12900,b0=y-908700,u=pcaU(a0,b0),v=pcaV(a0,b0),r=hyp(u,v),t=atan2(v,u),
    h=pcaSleeve(t),b=r-77;
  if(b>h+11)return false;
  if(b>h)perineurium(px,b-h,11,t,109,0);
  else if(b<0){
    peripheralSeed(u,v,px);
    peripheralX(px,px<7?77-hyp(u-vDx,v-vDy):0);
    gLab=PCA+'nerve fascicle'
  }else pcaCrescent(x,y,px,t,b,h,o);
  return true
}
// Do not leave parts of a spindle behind where an acinus replaces it.
// Check the same centre that the surrounding fibromuscular stroma uses.
function pcaSpindle(x,y,dx,dy,px,o,mus){
  const u=x-dx,v=y-dy;
  fibDir(u,v);
  const n=nucl(dx,dy,mus?7.5:6.5,mus?1.4:1.25,fbC,fbS,px,mus?1.75:1.9,mus?0.3:0.15);
  if(!n||abs(u-12900)<172&&abs(v-908700)<172&&pcaInside(u-12900,v-908700,true)<10)return 0;
  return pcaGland(u,v,-9,1,pcaPattern(u,v)>0?1:0,o)?0:n
}
function pcaStroma(x,y,px,o){
  const t=prostateStroma(x,y,px),z=sstep(0.44,0.56,t),w=det(px,2,5);
  if(!w||oH<=(1-w)*mix(FIBH,0.05,z)+1e-8)return;
  let a=0,b=0;
  if(z<1){
    voro(x,y,36,0.9,909);
    if(vF<8.5&&h2(vI,vJ,910)<0.45)a=pcaSpindle(x,y,vDx,vDy,px,o,false)
  }
  if(z>0){
    voro2(x,y,19,0.9,52);
    if(vF<9&&h2(vI,vJ,53)<0.5)b=pcaSpindle(x,y,vDx,vDy,px,o,true);
    if(vF2<9&&h2(wI,wJ,53)<0.5)b=mx(b,pcaSpindle(x,y,wDx,wDy,px,o,true))
  }
  oH=mix(mix(FIBH,a,w),mix(0.05,b,w),z)
}
function pcaPrimary(x,y,px,d,o){
  // The edge noise displaces the contour by at most 642.5 µm.
  const depth=d< -0.643&&px<=16?0:pcaEdge(x,y,o,d);
  if(depth< -150||sdf(o.pcaHost.sh,x/1000,y/1000)>-0.15)return false;
  const grade=pcaPattern(x,y)>0?1:0,w=detL(px,16,86);
  if(!w||!(abs(x-12900)<172&&abs(y-908700)<172&&pcaNerve(x,y,px,o))&&!pcaGland(x,y,px,1000,grade,o)){
    if(w&&depth>=0)voro(x,y,430,0.85,351);
    const keep=depth<0||w&&pcaKeep(x-vDx,y-vDy,vI,vJ,o);
    // An intact native gland will check the ducts in prostate().
    if(w===1&&keep||pcaDuctGap(x,y,o)<47)return false;
    if(w){
      if(keep)prostate(x,y,px,sdf(o.pcaHost.sh,x/1000,y/1000),o.pcaHost);
      else{
        pcaStroma(x,y,px,o);
        gLab=PCA+'fibromuscular stroma'
      }
    }
  }
  if(w===1)return;
  const level=sstep(-150,650,depth);
  oH=mix(PRH+level*(grade?0.106:0.087),oH,w);
  oE=mix(PRE-level*(grade?0.059:0.063),oE,w);
  oY=mix(level*0.015,oY,w);
  if(w<0.5)gLab='Prostatic adenocarcinoma'
}
