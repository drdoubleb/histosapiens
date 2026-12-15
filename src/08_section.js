// Realistic H&E. The two styles share the same organs, tour and overview. Decide once per tile (also for identify).
// Anchor everything to section coordinates in um, including the grain. No tile-local filters or neighbouring pixels.
let sectionOn=false,secTable=null,secTint=null,sides=null;
let secDetail=0,secFibre=0,secGrain=0,secFade=0;
function setRealistic(v){sectionOn=!!v}
function sectionLevel(px){
  secDetail=sectionOn?det(px,2,16):0;
  if(!secDetail)return;
  secFibre=det(px,1,4);secGrain=det(px,0.25,0.75);secFade=detL(px,0.75,16);
  if(!secTable){
    secTable=new Int8Array(128*128);secTint=new Int8Array(256*256);sides=new Float64Array(16*80);
    for(let i=0;i<16384;i++)secTable[i]=(hi(i,7,617)>>>24)-128;
    for(let j=0;j<256;j++)for(let i=0;i<256;i++){
      secTint[(j<<8)+i]=62*speck(i*0.5,j*0.5)+44*speck(i*0.125+43,j*0.125+36,31)+21*speck(i*0.03125+17,j*0.03125+79,7);
    }
  }
}
// One periodic field sampled at incommensurate scales and angles. Signed, range [-1,1].
function speck(x,y,mask=127){
  const i=floor(x),j=floor(y),a=x-i,b=y-j,l=i&mask,r=(i+1)&mask,t=(j&mask)<<7,d=((j+1)&mask)<<7;
  const u=secTable[l+t],w=secTable[l+d];
  return ((u+(secTable[r+t]-u)*a)*(1-b)+(w+(secTable[r+d]-w)*a)*b)/128;
}
// Stain fluctuations in register at every scale. The two lattices are rotated relative to each other.
// Empty lumens and glass keep their original colour.
function sectionStain(x,y){
  const a=secTint[(floor(x*0.86+y*0.37)&255)+((floor(y*0.86-x*0.37)&255)<<8)];
  const b=secFibre?secTint[(floor(x*1.17+y*1.69)&255)+((floor(y*1.17-x*1.69)&255)<<8)]:0;
  const c=secGrain?secTable[(floor(x*4.1)&127)+((floor(y*4.1)&127)<<7)]:0;
  const t=secFade*(0.0021*a+0.0028*secFibre*b+0.00091*secGrain*c)*(gLab==='Colloid'?0.43:1);
  oH*=1+1.23*t;
  oE*=1-0.049*secFade+t-0.25*secFibre*c01(oH-0.24);
  oR*=1-0.025*secDetail+0.45*t;
}
// The rim and clumps of condensed chromatin darken different parts of each nucleus. Coalesce the very
// darkest foci in open nuclei. Using slide coordinates also works for tangential cuts and curved epithelia.
function chromatin(u,v,q,dens,ves,base,px){
  const coarse=speck(gX*0.87,gY*0.87),fine=speck(gX*2.2+gY*0.73,gY*2.2-gX*0.73);
  const rim=sstep(0.71,0.98,q+0.13*coarse);
  let f=0.9-0.59*ves+0.41*ves*rim+0.17*coarse+0.14*fine+0.42*sstep(0.18,0.74,coarse+0.24*fine);
  if(ves>0.7){
    const du=u-0.36*speck(gX*0.046,gY*0.046),dv=v-0.39*speck(gY*0.051,gX*0.051);
    f+=0.68*sstep(0.22,0.09,hyp(du,dv)+0.06*coarse);
  }
  return mix(base,dens*mx(0.13,f),det(px,0.45,1.3));
}

// For closely packed follicles, tubules and acini: round a corner over a distance proportional to the unit.
// At high power many successive pixels use the same seed. Cache the equations of its perpendicular bisectors
// so that the second closest margin, as well as the first, costs only dot products. The cache key includes
// everything that fixes the cell. Only the eight neighbours and the next ring are candidates, as in voroB.
let plateGap=0;
function unitSides(k,i,j,size,jit,seed){
  const h=hi(i,j,seed),sx=(h&65535)/65536,sy=(h>>>16)/65536;
  sides[k]=size;sides[k+1]=jit;sides[k+2]=seed;sides[k+3]=i;sides[k+4]=j;
  let p=k+6,far=1e9;
  for(let r=1;r<=2;r++)for(let b=-r;b<=r;b++)for(let a=-r;a<=r;a++){
    if(abs(a)<r&&abs(b)<r)continue;
    const t=hi(i+a,j+b,seed),dx=a+((t&65535)/65536-sx)*jit,dy=b+((t>>>16)/65536-sy)*jit,l=hyp(dx,dy);
    sides[p++]=dx/l;sides[p++]=dy/l;sides[p++]=0.5*l*size;
    if(r===2)far=mn(far,0.5*l*size);
  }
  sides[k+5]=far;
}
// Leaves vB and its normal for the capillaries, and the rounded depth vBS for the lining.
// Gentle deviations around the edge are in um. Their scale does not grow with the size of a follicle.
function roundUnit(x,y,size,jit,seed,soft,rx,ry){
  const d=mn(2.5,size*0.078)*secDetail;
  voro(x+d*speck(x*0.082,y*0.082),y+d*speck(x*0.082+57,y*0.082+11),size,jit,seed);
  const k=(seed&15)*80;
  if(sides[k]!==size||sides[k+1]!==jit||sides[k+2]!==seed||sides[k+3]!==vI||sides[k+4]!==vJ)unitSides(k,vI,vJ,size,jit,seed);
  let best=1e9,next=1e9,nn=k+6,channel=1e9,face=nn;
  for(let p=k+6;p<k+78;p+=3){
    if(p===k+30&&sides[k+5]-vF>best+soft)break;
    const q=sides[p+2]-sides[p]*vDx-sides[p+1]*vDy;
    // Along liver plates prefer the radial faces. Take the nearest channel after allowing for its
    // width. Choosing a face first would cut the channel off at every turn.
    if(rx!==undefined){
      const dot=rx*sides[p]+ry*sides[p+1],t=1-dot*dot,dd=q-2.9*t*t;
      if(dd<channel){channel=dd;face=p}
    }
    if(q<best){next=best;best=q;nn=p}else if(q<next)next=q;
  }
  if(rx!==undefined){nn=face;plateGap=channel}
  vNx=sides[nn];vNy=sides[nn+1];vB=best;
  const t=mx(0,soft-(next-best));
  vBS=best-0.25*t*t/soft*secDetail;
}
