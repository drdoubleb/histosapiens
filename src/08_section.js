// Select H&E detail once per tile and at the same scale for tissue identification.
// Anchor everything to section coordinates in um, including the grain. No tile-local filters or neighbouring pixels.
let secTable=null,secTint=null,sides=null;
let secDetail=0,secFibre=0,secGrain=0,secFade=0;
let lowFine=0,lowMid=0,lowBroad=0;
function sectionLevel(px){
  // Each band stays put as the slide moves. Drop the finer scales as a
  // pixel takes in more tissue. Only the weights depend on magnification.
  lowFine=0.012*det(px,8,32)*sstep(2,6,px);
  lowMid=0.0086*det(px,32,112)*sstep(8,22,px);
  lowBroad=0.0047*det(px,96,390)*sstep(32,72,px);
  secDetail=det(px,2,16);
  if(secDetail){secFibre=det(px,1,4);secGrain=det(px,0.25,0.75);secFade=detL(px,0.75,16)}
  else secFibre=secGrain=secFade=0;   // Never inherit a finer tile's brush border at the urinary pole.
  if(!secTint){   // at any magnification, as a new worker may draw the overview first
    secTable=new Int8Array(128*128);
    secTint=new Int8Array(256*256);if(!sides)sides=new Float64Array(16*80);
    for(let i=0;i<16384;i++)secTable[i]=(hi(i,7,617)>>>24)-128;
    for(let j=0;j<256;j++)for(let i=0;i<256;i++){
      secTint[(j<<8)+i]=62*speck(i*0.5,j*0.5)+44*speck(i*0.125+43,j*0.125+36,31)+21*speck(i*0.03125+17,j*0.03125+79,7);
    }
  }
}
// Variation within unresolved tissue. Use the section coordinates or the
// local axes of a bundle, never screen or tile coordinates.
function lowGrain(u,v){
  let t=0;
  if(lowFine)t=lowFine*secTint[(floor(u*0.182+v*0.071)&255)+((floor(v*0.182-u*0.071)&255)<<8)];
  if(lowMid)t+=lowMid*secTint[(floor(u*0.037-v*0.026)&255)+((floor(v*0.037+u*0.026)&255)<<8)];
  if(lowBroad)t+=lowBroad*secTint[(floor(u*0.013+v*0.0037)&255)+((floor(v*0.013-u*0.0037)&255)<<8)];
  return t}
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
  sides[k+78]=(i+0.5+(sx-0.5)*jit)*size;
  sides[k+79]=(j+0.5+(sy-0.5)*jit)*size;
}
// A bundle or lobule spans many samples even at low power. Reuse
// its sides as for a follicle, with no rounding or displacement.
function unitBorder(x,y,size,jit,seed,soft=0,rounding=secDetail){
  voro(x,y,size,jit,seed);
  if(!sides)sides=new Float64Array(16*80);
  const k=(seed&15)*80;
  if(sides[k]!==size||sides[k+1]!==jit||sides[k+2]!==seed||sides[k+3]!==vI||sides[k+4]!==vJ)unitSides(k,vI,vJ,size,jit,seed);
  let best=1e9,next=1e9,nn=k+6;
  for(let p=k+6;p<k+78;p+=3){
    if(p===k+30&&sides[k+5]-vF>best+soft)break;
    const q=sides[p+2]-sides[p]*vDx-sides[p+1]*vDy;
    if(q<best){next=best;best=q;nn=p}else if(q<next)next=q;
  }
  vNx=sides[nn];vNy=sides[nn+1];vB=best;
  if(!soft)return;
  const t=mx(0,soft-(next-best));
  vBS=best-0.25*t*t/soft*rounding;
}

// Gentle deviations around the edge are in um. Their scale does not grow with the size of a follicle.
function roundUnit(x,y,size,jit,seed,soft){
  const d=mn(2.5,size*0.078)*secDetail;
  unitBorder(x+d*speck(x*0.082,y*0.082),y+d*speck(x*0.082+57,y*0.082+11),size,jit,seed,soft)}

// A second, broader bend shared by neighbours of a tubule or an acinus.
function profileUnit(x,y,seed){
  if(seed===90){bendUnit(x,y);unitBorder(bdX,bdY,56,0.8,90,17);return}
  const d=4.12*secDetail;
  x+=d*speck(x*0.029+18,y*0.029);
  y+=d*speck(y*0.029+42,x*0.029);
  roundUnit(x,y,36,0.85,seed,10);
}
// Both bends for the cortex of the kidney, in bdX and bdY.
let bdX=0,bdY=0;
function bendUnit(x,y){
  const d=4.12*secDetail,e=2.5*secDetail;
  x+=d*speck(x*0.029+18,y*0.029);
  y+=d*speck(y*0.029+42,x*0.029);
  bdX=x+e*speck(x*0.082,y*0.082);bdY=y+e*speck(x*0.082+57,y*0.082+11)
}

// A profile in a crowded field. The seed determines ownership only. It can be close to one
// wall and a very long way from another. Fit the lumen and the nuclear row to the whole outline.
// A small direct-mapped cache holds recent fits, in local microns, independent of zoom and tile.
// Key: the lattice (seed fixes size and jitter), both indices and the kind of epithelium.
// Kind 0 proximal, 1 distal/collecting, 2 serous, 3 mucous, 4 small duct, 5 mucous with a serous cap,
// 10 to 13 the first two in a diseased tubule (08tub.js).
let profiles=null,profDir=null,profTmp=null;
let profR=0,profWall=0,profMean=0,profX=0,profY=0;
function contourRay(k,u,v,x,y){
  let r=1e9;
  for(let p=k+6;p<k+78;p+=3){
    const a=sides[p],b=sides[p+1],q=u*a+v*b;
    if(q>0){
      const h=sides[p+2]-x*a-y*b;
      if(h<r*q)r=h/q;
    }
  }
  return r;
}
// The last four entries of each fitted profile are an optional centroacinar
// or myoepithelial nucleus. Fit it once to a gap in the secretory cell row.
// Leave it out of narrow or tangential sections and all striated ducts.
const PRLEN=154;
function acinarCell(m,seed,id){
  const p=profiles,k=(seed&15)*80,pan=seed===189,x=p[m+4],y=p[m+5];
  p[m+150]=1e6;
  if(p[m+6]<14||h2(id,0,1141)>(pan?0.33:0.84))return;
  const j=hi(id,0,1142)&7;
  for(let t=0;t<(pan?3:8);t++){
    const face=k+6+3*((j+3*t)&7),a=sides[face],b=sides[face+1];
    // A pale centroacinar cell beside the opening in the pancreas. A flat
    // tangential nucleus immediately inside the basal lamina in other glands.
    const r=pan?1.7+mn(3.1,0.13*p[m+6])*(0.04+1.34*h2(vI,vJ,712)):sides[face+2]-x*a-y*b-2.24;
    const u=x+r*a,v=y+r*b;
    let ok=true;
    for(let z=m+24;z<p[m+7];z+=7){
      const dx=u-p[z],dy=v-p[z+1];
      // A flattened nucleus fits closer in the radial direction.
      const normal=dx*a+dy*b,tangent=dy*a-dx*b;
      if(pan?dx*dx+dy*dy<47:normal*normal+0.35*tangent*tangent<20){ok=false;break}}
    if(!ok)continue;
    for(let z=k+6;z<k+78;z+=3){
      const clearance=pan?8.1:3.4+2.68*abs(sides[z]*b-sides[z+1]*a);
      if((pan||z!==face)&&sides[z+2]-u*sides[z]-v*sides[z+1]<clearance){ok=false;break}}
    if(!ok)continue;
    p[m+150]=u;p[m+151]=v;p[m+152]=a;p[m+153]=b;return}
}

function fitProfile(m,seed,kind){
  // Per slot: seed, i, j, kind, offset x/y, mean radius, end of nuclei, 16 radii,
  // then up to 18 nuclei with x, y, axes, rotation and density.
  const k=(seed&15)*80,p=profiles,c=profDir,t=profTmp;
  p[m]=seed;p[m+1]=vI;p[m+2]=vJ;p[m+3]=kind;
  let sx=0,sy=0,area=0;
  // Centroid of radial sectors about the seed, then resample from that interior point.
  for(let j=0;j<16;j+=2){
    const u=c[j],v=c[(j+12)&15],r=contourRay(k,u,v,0,0);
    sx+=u*r*r*r;sy+=v*r*r*r;area+=r*r;
  }
  const x=p[m+4]=sx*0.62/area,y=p[m+5]=sy*0.62/area;
  for(let j=0;j<16;j++)t[j]=contourRay(k,c[j],c[(j+12)&15],x,y);
  const depth=kind===0?9.43:kind===1?7.48:kind===3||kind===5?3.5:5.6;
  let avg=0,len=0;
  for(let j=0;j<16;j++){
    const r=0.5*t[j]+0.25*(t[(j+15)&15]+t[(j+1)&15]);
    p[m+8+j]=r;avg+=r;
    const d=mx(1.5,r-depth);
    t[16+j]=c[j]*d;t[32+j]=c[(j+12)&15]*d;
  }
  p[m+6]=avg/16;
  // Walk the inner contour by arc length. Spacing depends on the epithelium. Keep the
  // nuclear centres in Cartesian coordinates so curvature never stretches a nucleus.
  for(let j=0;j<16;j++){
    const next=(j+1)&15;
    len+=hyp(t[16+j]-t[16+next],t[32+j]-t[32+next]);t[48+j]=len;
  }
  const id=hi(vI,vJ,seed+790),step=kind===0?16.9:kind===1?12.4:kind===4?9.8:13.3;
  const cap=kind===5?hi(vI,vJ,1144)&15:0;
  const n=mn(18,mx(2,Math.round(len/step*(0.78+0.44*h2(id,0,703))))),phase=h2(id,0,704);
  let end=m+24,j=0;
  for(let i=0;i<n;i++){
    const s=(i+0.18+0.64*phase+0.34*(h2(id,i,705)-0.5))*len/n;
    while(j<15&&t[48+j]<s)j++;
    const prev=j?t[47+j]:0,f=(s-prev)/(t[48+j]-prev),next=(j+1)&15;
    const dx=t[16+next]-t[16+j],dy=t[32+next]-t[32+j];
    // In a conventional fixed section some mucous end pieces show a
    // peripheral crescent of serous cells with rounder nuclei.
    const flat=kind===3||kind===5&&cos(TAU*(j+f-cap)/16)<0.74;
    const turn=atan2(-dx,dy),off=(h2(id,i,706)-0.5)*(kind===0?5.5:flat?1.35:3.2);
    let nx=x+t[16+j]+f*dx+off*cos(turn),ny=y+t[32+j]+f*dy+off*sin(turn);
    const ang=turn+(flat?0.3:1.5)*(h2(id,i,707)-0.5),sz=0.79+0.37*h2(id,i,708);
    const a=(flat?1.26:kind===0?2.98:2.59)*sz,b=(flat?3.34:kind===0?3.21:2.94)*(0.89+0.21*h2(id,i,709));
    // Round corners can cut across a chord. Move the centre in by the clearance it lacks.
    let near=1e9,second=1e9,face=k+6;
    for(let z=k+6;z<k+78;z+=3){
      const d=sides[z+2]-nx*sides[z]-ny*sides[z+1];
      if(d<near){second=near;near=d;face=z}else if(d<second)second=d;
    }
    const soft=seed===90?17:10,bend=mx(0,soft+near-second);
    const inset=(flat?2.28:0.97+mx(a,b))-near+0.25*bend*bend/soft;
    if(inset>0){nx-=inset*sides[face];ny-=inset*sides[face+1]}
    // On a very tight curve leave out a tangential section or a crowded pair.
    let keep=true;
    for(let u=m+24;u<end;u+=7)if((nx-p[u])*(nx-p[u])+(ny-p[u+1])*(ny-p[u+1])<37)keep=false;
    if(!keep||inset>4)continue;
    p[end++]=nx;p[end++]=ny;p[end++]=a;p[end++]=b;
    p[end++]=cos(ang);p[end++]=sin(ang);p[end++]=(1.25+0.62*h2(id,i,710))/sz;
  }
  p[m+7]=end;
  if(kind===2||kind===3||kind===5)acinarCell(m,seed,id);
}
// For a cortical tubule, retain the offset from the nucleus providing the stain.
let profDx=0,profDy=0;
// The point of the section that bendUnit takes to (u,v), in profU and profV.
let profU=0,profV=0;
function unbend(u,v){
  let a=u,b=v;
  for(let k=0;k<6;k++){bendUnit(a,b);a+=u-bdX;b+=v-bdY}
  profU=a;profV=b
}
// The middle of the nucleus that profileN has found. Its offset is measured along the bend, which stretches it by up to a third. All points of
// a nucleus lead to the same middle.
function profileSpot(x,y){bendUnit(x,y);unbend(bdX-profDx,bdY-profDy)}
function profileN(seed,kind,px){
  if(!profiles){
    profiles=new Float32Array(128*PRLEN);profDir=new Float64Array(16);profTmp=new Float64Array(64);
    for(let i=0;i<16;i++)profDir[i]=cos(TAU*i/16);
  }
  const m=((vI+vJ*17)&127)*PRLEN,p=profiles;
  if(p[m]!==seed||p[m+1]!==vI||p[m+2]!==vJ||p[m+3]!==kind){if(kind>9)tubFit(m,seed,kind);else fitProfile(m,seed,kind)}
  const x=vDx-p[m+4],y=vDy-p[m+5];
  profX=x;profY=y;profR=hyp(x,y);profMean=p[m+6];
  if(kind<2||kind===4||kind>9){
    const a=atan2(y,x)*16/TAU,j=floor(a);
    profWall=mix(p[m+8+(j&15)],p[m+8+((j+1)&15)],a-j);
  }
  if(px>=5)return 0;
  const end=p[m+7];
  let stain=0;
  for(let u=m+24;u<end;u+=7){
    const dx=vDx-p[u],dy=vDy-p[u+1];
    if(dx*dx+dy*dy<40){
      const n=nucl(dx,dy,p[u+2],p[u+3],p[u+4],p[u+5],px,p[u+6],kind<2?0.56:0.39);
      if(n>stain){stain=n;if(seed===90){profDx=dx;profDy=dy}}}
  }
  return stain;
}

// Other lobular structures can cross the fitted unit. Test the added
// cell at its centre, allowing for the local displacement of the section.
function acinarRoom(seed,u,v,o){
  const k=(seed&15)*80,x=sides[k+78]+u,y=sides[k+79]+v;
  if(seed===189){
    voroB(x,y,2600,0.85,180);if(vB<36)return false;
    voro(x,y,1150,0.9,183);if(h2(vI,vJ,184)<0.6&&vF<55+80*h2(vI,vJ,185)+24)return false;
    return sdf(o.sh,x/1000,y/1000)<-0.04;
  }
  voroB(x,y,2400,0.85,402);if(vB<34)return false;
  if(o.fat!==0){
    voroB(x,y,78,0.9,404);
    if(vB<10||h2(vI,vJ,405)<(o.fat===undefined?0.2:o.fat)*1.2)return false}
  return sdf(o.sh,x/1000,y/1000)<-0.07;
}

// The basal pole, secretory apex and lumen follow the same section as the nuclei. In a
// tangential cut there need not be a visible opening. Preserve the paler mucous end pieces.
function acinarSection(x,y,px,b,seed,duct,muc,o){
  const pan=seed===189;
  if(b<=0.65){oE+=0.42;oH+=0.078;return}
  // The opening of a secretory acinus is smaller than a sample here. Use its mean
  // contribution and leave the contour cache for ducts and finer scales.
  const hn=px<4||duct?profileN(seed,duct?4:muc===2?5:muc?3:2,px)*sstep(0.66,1.73,b):0;
  const f=h2(vI,vJ,712),w=det(px,1.5,4),grain=speck(x*0.57,y*0.57)*secFibre;
  const margin=line(abs(b-0.94),0.45,px+0.66);
  let e,h;
  if(duct){
    gLab=pan?'Intralobular duct':'Striated duct';
    const d=mx(profR-0.41*profMean-0.64*(profWall-profMean)+1.07*speck(x*0.23,y*0.23),5.6-b);
    const wall=aa(d,px+0.7);
    e=0.033+wall*((pan?0.47:0.81)+0.12*grain);
    h=wall*0.065+mix(0.135*wall,hn,w)*sstep(-1.2,0.5,d);
    if(o.sal&&b<5&&px<1.25){
      const n=Math.round(4.4*profMean);
      e+=0.12*cos(n*atan2(profY,profX)+0.8*grain)*sstep(5,2,b)*det(px,0.35,1.25)
    }
  }else{
    const wall=px>=4?0.987:aa(mx(profR-mn(3.1,0.13*profMean)*(0.04+1.34*f)+0.82*grain,5-b),px+1.23);
    const tint=speck(x*0.148+83,y*0.148);
    const basal=sstep(10.7,3.15,b+1.65*tint+1.1*grain);
    if(muc){
      gLab='Mucous acinus';
      // Keep the mean as pale as the low-power mucous lobule, including its darker margins.
      e=0.045+wall*(0.082+0.042*basal+0.059*tint+0.039*grain);
      h=0.018+0.033*basal+mix(0.072,hn,w);
      if(muc===2){
        let m=0;
        if(w){
          const a=hi(vI,vJ,1144)&15,c=(profX*profDir[a]+profY*profDir[(a+12)&15])/mx(1,profR);
          m=sstep(0.49,0.7,c)*aa(mn(10,0.55*profMean)*(2*c-1)-b+0.8*grain,px+0.7);
          if(m*w>0.5)gLab='Serous demilune'
        }
        e+=mix(0.066,m*(0.47+0.13*tint+0.1*grain),w);
        h+=mix(0.044,m*(0.15+0.2*basal),w)
      }
    }else{
      gLab=pan?'Pancreatic acinus':'Serous acinus';
      const apical=1-basal;
      e=0.062+wall*((pan?0.512:0.47)+apical*(pan?0.51:0.26)+0.174*tint+0.196*grain+0.207*(f-0.5));
      h=wall*((pan?0.052:0.133)+basal*(pan?0.341:0.28))+mix(0.131,hn,w);
    }
    if(w){
      const p=profiles,k=((vI+vJ*17)&127)*PRLEN+150,dx=vDx-p[k],dy=vDy-p[k+1];
      if(dx*dx+dy*dy<45&&acinarRoom(seed,p[k],p[k+1],o)){
        const a=p[k+2],c=p[k+3],r=dx*a+dy*c,s=dy*a-dx*c;
        if(pan){
          // Pale cytoplasm and an oval, paler nucleus facing a remaining slit of lumen.
          const cell=aa((1-hyp(r/3.45,s/4.81))*3.45,px);
          if(cell>0){
            const z=nucl(r,s,1.98,2.94,1,0,px,1.08,0.61);
            e=mix(e,0.215+0.072*grain,cell*w);
            h=mix(h,0.048+z,cell*w);
            if(cell*w>0.5)gLab='Centroacinar cell'}
        }else{
          const z=nucl(r,s,1.04,4.08,1,0,px,2.18,0.17);
          e+=0.18*w*aa((1-hyp(r/1.47,s/5.9))*1.47,px);
          h+=z*w;
          if(nM*w>0.5)gLab='Myoepithelial cell'}
      }
    }
  }
  oE+=e+0.136*margin;oH+=h+0.071*margin;
}
