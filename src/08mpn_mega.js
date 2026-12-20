// The lobes belong to one folded nucleus. Entries give the centre
// and radius of each lobe as percentages of cell radius, and which
// earlier lobe it branches from. ET has elongated antler-like branches
// with narrow necks. PMF has broad, tightly folded, bulbous nuclei.
const mpnFolds=[
  [-34,23,21,0, -35,-19,19,0, -6,-36,20,1, 21,-14,16,2, 36,14,19,3, 10,35,14,4],
  [-47,-3,17,0, -21,10,23,0, 7,35,19,1, 25,-4,24,1, 40,-31,12,3, -7,-36,18,3],
  [-25,-31,22,0, 6,-21,24,0, 34,3,19,1, 26,32,20,2, -9,11,17,1],
  [-52,-18,11,0, -28,-20,14,0, -18,-49,12,1, 8,-40,13,2, 32,-49,10,3, 25,-12,14,3, 53,-8,11,5,
    -10,6,14,1, -36,24,15,7, -27,47,11,8, 6,29,16,7, 3,52,11,10, 33,37,13,10],
  [-48,6,15,0, -44,-28,14,0, -13,-24,16,1, 3,-49,13,2, 22,-35,11,3, 0,3,15,2, -24,24,12,5,
    -16,43,14,6, 25,11,11,5, 39,-8,13,8, 55,-24,9,9, 37,39,12,8, 12,52,9,11],
  [-41,-1,12,0, -44,31,12,0, -18,34,15,1, -7,54,9,2, -8,11,16,2, 17,-3,15,4, 22,26,11,5, 52,21,12,6,
    40,-21,12,5, 21,-44,11,8, -9,-38,15,9, -37,-33,11,10],
  [-29,20,33,0, -35,-20,26,0, 3,-39,26,1, 34,-14,27,2, 8,3,29,1, 24,36,22,4],
  [-39,-13,27,0, -16,-33,32,0, 29,-31,23,1, 34,14,32,2, 5,42,23,3, -31,26,28,4, -2,14,25,5],
  [-43,4,23,0, -23,-32,29,0, 17,-15,34,1, 43,4,23,2, 23,36,25,3, -22,28,31,2]
];
function mpnFold(u,v,seed,mode){
  const z=h2(seed,1,8470);
  if(mode==='cml')return z<0.45?0.57-hyp(u+0.1,v*1.18):
    mx(0.37-hyp(u+0.24,v+0.07),0.31-hyp(u-0.23,v-0.04));
  const et=mode==='et',pm=mode==='pmf',p=mpnFolds[(et?3:pm?6:0)+floor(3*z)],
    neck=et?0.068:pm?0.16:0.107;
  let d=-1;
  for(let j=0;j<p.length;j+=4){
    const i=p[j]*0.01,k=p[j+1]*0.01,dx=u-i,dy=v-k,r=p[j+2]*(0.0087+0.0026*h2(seed,j,8471));
    let q=r-hyp(dx,dy);
    if(j){
      const a=4*p[j+3],x=p[a]*0.01-i,y=p[a+1]*0.01-k,t=c01((dx*x+dy*y)/(x*x+y*y));
      q=mx(q,neck-hyp(dx-x*t,dy-y*t))
    }
    const h=mx(0,0.09-abs(q-d));
    d=mx(d,q)+2.78*h*h
  }
  return d
}

// Return coverage independently of intracellular stain. CD61 outlines
// platelet-forming cytoplasm and leaves the folded nucleus blue.
function mpnMega(x,y,px,dx,dy,r,seed,mode){
  oH=0;oE=0;oMarker=0;
  const bound=r*1.08+px*0.5;
  if(dx*dx+dy*dy>bound*bound)return 0;
  const a=TAU*h2(seed,1,8472),cs=cos(a),sn=sin(a),u=(cs*dx+sn*dy)/r,v=(cs*dy-sn*dx)/r,
    k=h2(seed,1,8473),detail=det(px,0.4,2.1),rough=vnoise(x*0.28,y*0.28,8474)-0.5,
    edge=r*(0.95-hyp(u,v*(1+0.13*k))+0.154*(vnoise(u*2.6,v*2.6,seed)-0.5))+0.078*r*rough*detail,
    c=aa(edge,px+0.16);
  if(!c)return 0;
  const pm=mode==='pmf',et=mode==='et',m=h2(seed,1,8475),n=h2(seed,2,8475),
    h=(vnoise(u*1.65,v*1.65,seed+13)-0.5)*(pm?0.37:0.29),
    j=(vnoise(u*1.65,v*1.65,seed+29)-0.5)*(pm?0.37:0.29),
    q=mpnFold((u+h+0.18*(m-0.5))*(k<0.5?-1:1),v+j+0.12*(n-0.5),seed,mode),
    // Retain a thin rim of cytoplasm even under a bulging lobe.
    d=mn(r*q+detail*0.55*rough,edge-0.065*r),mask=aa(d,px+0.17),rim=line(edge,0.73,px+0.2),
    gran=detail?speck(x*1.84,y*1.84)*detail:0,grain=rough*det(px,0.8,5),
    dens=(pm?2.67:2.06)+0.51*(m-0.5),ves=pm?0.12:0.36,base=dens*(0.95-0.42*ves);
  let hn=base;
  if(mask&&px<1.3)hn=chromatin(u,v,1-d/3.6,dens,ves,base,px);
  // A partly sampled nucleus dims its pixel by the light it blocks.
  // The broad stain of the intervening cytoplasm falls away underneath.
  const dark=0.66*base,coverage=mask>0&&mask<1?-Math.log(1-mask*(1-exp(-dark)))/dark:mask;
  oE=(0.48+0.17*n+0.23*rim+0.19*grain+0.18*gran)*(1-(1-det(px,0.75,4))*(0.05+0.21*mask));
  oH=mix(mx(0,(et?0.066:0.12)+0.058*grain+0.064*gran),hn,coverage);
  if(stainMode==='cd61')oMarker=(1-mask)*c01(0.64+0.12*k+0.31*rim+0.21*grain+0.24*gran);
  return c
}
