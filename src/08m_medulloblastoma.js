// Classic medulloblastoma. The anterior lobule projects through the roof
// of the fourth ventricle, leaving a channel along the dorsal brainstem.
function addMedulloblastoma(){
  const outline=[[27.35,121.2],[29.5,118.9],[34.1,118.7],[38.9,116.9],[42,117.25],
    [45.6,116.9],[49.1,118.6],[50.3,121.3],[52.7,123.6],[53.4,126.9],[52.6,129.6],
    [50.6,131.2],[49.1,134.6],[45.6,136.2],[41.8,135.8],[38.3,136.3],[34.5,135],
    [32.65,132.8],[28.45,131.6],[26.1,128.6],[26.7,124.8]];
  return NEW(add('Cerebellum',mkShape(crSpline(outline,true,0.45),0.95,0.16),0.44,medMass,{path:'med'}))
}
function medDepth(x,y,d){
  if(d< -0.67)return 1000;
  const rough=0.31+0.69*sstep(30700,38300,x);
  return -1000*d+rough*(562*(vnoise(x/1050,y/870,3160)-0.5)+184*(vnoise(x/341,y/170,3161)-0.5)
    +48*(vnoise(x/75,y/43,3162)-0.5))
}
// Across the parenchymal edge there is a short zone with both native
// tissue and tumor cells. Against free fluid the edge stays sharp.
function medLoad(x,y,depth,o){
  if(depth>154)return 1;
  if(depth<=0)return 0;
  const d=sdf(o.vermis.sh,x/1000,y/1000);
  return d>=0?1:1-sstep(0,70,cblUm(x,y,o.vermis))*sstep(154,0,depth)
}
function medDensity(x,y){
  const u=0.8*x-0.6*y,v=0.6*x+0.8*y;
  return mn(1,0.61+0.34*vnoise(u/1160,v/690,3163)+0.17*vnoise(x/278,y/450,3164)+0.15*vnoise(v/94,u/52,3165))
}

// Rosettes and vessels share a sparse lattice. The sites are at least
// 68 um apart, so their peripheral cells never reach the next site.
function medMass(x,y,px,d,o){
  const depth=medDepth(x,y,d);
  if(depth<=0)return false;
  const load=medLoad(x,y,depth,o),label=load<0.92?'Medulloblastoma · cerebellar margin':'Medulloblastoma · small blue cells';
  let hostH=0,hostE=0,hostY=0;
  if(load<1){
    cerebellum(x,y,px,sdf(o.vermis.sh,x/1000,y/1000),o.vermis);
    hostH=oH*(1-load);hostE=oE*(1-load);hostY=oY*(1-load);
    oH=oE=oY=0
  }
  gLab=label;
  const crowd=medDensity(x,y),w=det(px,1.4,6.2),unit=det(px,3,12);
  let fx=0,fy=0,clear=0,centre=0,neuropil=0,ring=0,stretch=0,cs=1,sn=0;
  if(unit){
    // Jitter and reach are both <=34 um per axis. Only this square
    // can contribute, even where the nearest surrounding nucleus lies.
    const u=0.96*x-0.28*y,v=0.28*x+0.96*y,i=floor(u/136),j=floor(v/136),h=hi(i,j,3166),
      a=u-(i+0.25)*136-(h&65535)*68/65536,b=v-(j+0.25)*136-(h>>>16)*68/65536,
      f=hyp(a,b),key=hi(i,j,3167);
    if(f<34&&key%10<8){
      fx=a*0.96+b*0.28;fy=b*0.96-a*0.28;
      const cx=x-fx,cy=y-fy;
      if(d< -0.72||medDepth(cx,cy,sdf(o.sh,cx/1000,cy/1000))>243){
        const z=h2(i,j,3168);
        if(key%10<2){
          // An eosinophilic feltwork of neurites occupies the centre.
          const radius=10.4+5.1*z;
          clear=radius+6.75;
          centre=neuropil=sstep(radius-0.45,radius-4.3,f)*unit;
          if(f<radius+3.6)gLab='Medulloblastoma · Homer Wright rosette';
          if(w&&abs(f-radius)<8)ring=medRosette(fx,fy,f,radius,key,px)
        }else{
          const r=3.41+3.99*z,theta=PI*h2(i,j,3179);
          stretch=1+0.41*h2(i,j,3180);cs=cos(theta);sn=sin(theta);
          const dx=fx*cs+fy*sn,dy=fy*cs-fx*sn,dist=hyp(dx/stretch,dy);
          clear=r+6.8;
          if(dist<r+3.5){
            medVessel(dx,dy,dist,r,key,px,stretch);
            if(unit===1)return;
            oH*=unit;oE*=unit;oR*=unit;oY*=unit;centre=unit
          }
        }
      }
    }
  }
  const detail=det(px,0.48,2.9),q=1-centre;
  // Equivalent stains of the complete 0.25 um fields, with a correction
  // for partially resolved dark nuclei at intermediate powers.
  const E=0.33+0.13*(1-crowd)-0.022*sstep(0.48,1.72,px)-0.113*w*(1-w);
  oE+=hostE+load*(E*q+0.41*neuropil);
  oH+=hostH+load*q*(0.068+(0.89*crowd-0.094)*(1-w)*(1-0.08*w));
  oY+=hostY+load*(0.073*crowd*q*(1-w)+0.016*sstep(0.7,1.4,px)*w);
  if(px>4&&px<390)oH+=0.18*load*q*sstep(4,8,px)*lowGrain(x,y);
  if(px>4&&px<16){
    const mid=sstep(4,8,px)*sstep(16,8,px);
    oH+=0.24*mid*load*q*(medClusters(x,y,crowd)-crowd+0.02)
  }
  if(detail){
    const u=x*0.6+y*0.8,v=y*0.6-x*0.8;
    oE+=detail*load*(1+centre)*(0.135*speck(u/10,v*1.21+0.8*sin(u/5))+
      0.111*speck(x*1.18,y/9+0.66*sin(x/8))+0.09*speck(x/2,y/2))
  }
  if(!w)return;
  const nuclear=medCells(x,y,px,o,fx,fy,clear,cs,sn,stretch,w,d);
  oH+=mx(ring,nuclear)*w*(1-0.169*sstep(0.2,1.47,px)*w)
}

// The small, tapering nuclei point towards the neuropil. Sample adjacent
// sectors too, so the plane between two sectors cannot slice a nucleus.
function medRosette(x,y,f,r,key,px){
  const n=Math.round(TAU*r/5.69),t=(atan2(y,x)/TAU+0.5)*n+0.5;
  let h=0;
  for(let a=floor(t)-1;a<=floor(t)+1;a++){
    const j=(a+n)%n,z=h2(j,key,3169),b=h2(j,key,3170),
      angle=(t-a-0.33*(z-0.5))*TAU/n,dx=f*cos(angle)-r-1.86*(b-0.5),dy=f*sin(angle)+0.3*dx*(z-0.5);
    h=mx(h,medNuc(dx,dy,px,3.73+z,2.42+0.58*b,z,b))
  }
  return h
}
function medVessel(x,y,f,r,key,px,stretch){
  gLab='Medulloblastoma · capillary';
  const w=det(px,1.25,5.6);
  if(f<r){
    let red=0;
    if(w){
      if(r*stretch<6.8)red=redFree(x,y,px,mn(3.1,r-0.29),key);
      else{
        red=redFree(x<0?x+3.3:x-3.3,y,px,3.09,key+(x<0?1:0))
      }
    }
    oE+=0.079;oR+=mix(0.41,1.66*red,w)
  }else{
    oE+=0.61;oH+=0.11+mix(0.31,ringN(atan2(y,x/stretch),f,f-r,1.77,Math.round(TAU*(r+1.77)/14),1.32,3.92,px,2,0.42,key),w)
  }
}

// At one sample per cell, average the occupied sites in the same
// staggered lattice as medCells. The radial weight integrates to one
// cell area. Fine outlines resolve over this pattern at the next level.
function medClusters(x,y,crowd){
  const u=(x+8.6*vnoise(y/41,1,3172))/7.4,v=(y+7.6*vnoise(u*7.4/37,2,3171))/7.4,row=floor(v);
  let sum=0;
  for(let j=row-1;j<=row+1;j++){
    const shift=0.5*(j&1),col=floor(u-shift);
    for(let i=col-1;i<=col+1;i++){
      const key=hi(i,j,3173),a=i+0.5+shift+0.71*((key&65535)/65536-0.5)-u,
        b=j+0.5+0.71*((key>>>16)/65536-0.5)-v,t=1-a*a-b*b;
      if(t>0&&h2(i,j,3174)<crowd)sum+=t*t
    }
  }
  return sum*3/PI
}

// Cache only scale-independent site attributes. Stagger the rows, then
// bend them with two reversible shears, so the same small round cells
// remain visible in every field without lining up in straight ranks.
let medSites=null;
function medSeed(i,j,k,shift,o,d){
  const key=hi(i,j,3173),u=(i+0.5+shift+0.71*((key&65535)/65536-0.5))*7.4,
    v=(j+0.5+0.71*((key>>>16)/65536-0.5))*7.4;
  const p=medSites,y=v-7.6*vnoise(u/37,2,3171),x=u-8.6*vnoise(y/41,1,3172);
  p[k]=i;p[k+1]=j;p[k+2]=0;p[k+3]=x;p[k+4]=y;
  // A site is within 30 um of the sample. Beyond the noise
  // amplitude plus the full transition, every possible centre is inside.
  const depth=d< -0.61?1000:medDepth(x,y,sdf(o.sh,x/1000,y/1000)),occ=h2(i,j,3174);
  if(depth<11||(occ>0.61||depth<154)&&occ>medDensity(x,y)*medLoad(x,y,depth,o))return;
  const kind=h2(i,j,3175),a=PI*h2(i,j,3176);
  // A dividing cell keeps its neighbors at a distance.
  if(kind>=0.004)for(let c=-1;c<2;c++)for(let b=-1;b<2;b++)if(h2(i+b,j+c,3175)<0.004){
    const e=hi(i+b,j+c,3173);
    if(hyp((i+b+0.5+0.5*((j+c)&1)+0.71*((e&65535)/65536-0.5))*7.4-u,
      (j+c+0.5+0.71*((e>>>16)/65536-0.5))*7.4-v)<7.9)return
  }
  p[k+2]=kind<0.004?3:kind<0.021?2:1;
  p[k+5]=cos(a);p[k+6]=sin(a);p[k+7]=h2(i,j,3177);p[k+8]=h2(i,j,3178)
}
function medCells(x,y,px,o,fx,fy,clear,cs,sn,stretch,w,d){
  if(!medSites)medSites=new Float64Array(256*9);
  const p=medSites,u=x+8.6*vnoise(y/41,1,3172),v=y+7.6*vnoise(u/37,2,3171),row=floor(v/7.4);
  const bend=0.22*speck(x*0.55,y*0.55);
  let h=0,e=0;
  for(let j=row-1;j<=row+1;j++){
    const shift=0.5*(j&1),col=floor(u/7.4-shift);
    for(let i=col-1;i<=col+1;i++){
      const k=((i+37*j)&255)*9;
      if(p[k]!==i||p[k+1]!==j)medSeed(i,j,k,shift,o,d);
      const kind=p[k+2];
      if(!kind)continue;
      const a=x-p[k+3],b=y-p[k+4];
      if(a*a+b*b>54)continue;
      if(clear){
        const tx=fx-a,ty=fy-b;
        if((stretch?hyp((tx*cs+ty*sn)/stretch,ty*cs-tx*sn):hyp(tx,ty))<clear)continue
      }
      const dx=a*p[k+5]+b*p[k+6],dy=b*p[k+5]-a*p[k+6],z=p[k+7],q=p[k+8];
      if(kind===1){
        const r=3.52+1.49*z,s=2.49+0.97*q;
        h=mx(h,medNuc(dx,dy+bend,px,r,s,z,q));
        e=mx(e,(0.079+0.078*z)*sstep(1.53,0.84,hyp((dx+0.63)/r,dy/s)))
      }else if(kind===2){
        const f=hyp(dx,dy);
        if(f<3.13)gLab='Medulloblastoma · apoptosis';
        e=mx(e,0.56*sstep(3.62,2.79,f));
        const d=mn(hyp(dx+1.18-0.9*z,dy-0.16)-0.97-0.74*z,
          mn(hyp(dx-0.82,dy+1.22)-0.57-0.52*q,hyp(dx-0.96,dy-1.42)-0.89+1.16*z));
        h=mx(h,aa(-d,px)*3.16)
      }else{
        const f=hyp(dx,dy);
        if(f<4.46)gLab='Medulloblastoma · mitotic figure';
        e=mx(e,0.217*sstep(5.4,4.4,f));
        h=mx(h,mitosis(dx,dy,4.1,h2(i,j,33923),px))
      }
    }
  }
  oE+=e*w;return h
}
function medNuc(x,y,px,a,b,z,q){
  const v=y+(z-0.5)*0.56*x*x/a;
  return nucl(x,v,a,b*(1+0.16*x/a),1,0,px,1.97+0.76*q,0.18+0.36*z)
}
