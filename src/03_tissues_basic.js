// ===== basic tissues: stroma, fat, muscle, blood, bone, cartilage, vessels, skin =====
// Collagen from far off is the flat stain that lets through the light its texture does at high power: a little less eosin than the fibres carry
// (the clefts between bundles are pale, and an uneven stain passes more light than an even one of the same mean), and the haematoxylin its
// sparse nuclei come to (FIBH). fibFar gives the eosin while the texture fades, between 4 and 20 um per pixel: L and Q are what the mean stain
// loses to the clefts, J what the unevenness is worth, as shares of amt (measured from the texture).
const FIBH=0.011;
function fibFar(px,amt,L,Q,J){const d=det(px,4,20),j=Q-J*amt;return amt*(1-L+j)/(1-d*(L-d*j))}
let fibFew=1;   // the share of its fibroblasts that are drawn (see laminaTo)
let fibKeep=null;   // a rule on the middle of a fibroblast, for stroma that is drawn away from its place because a mass has moved it
function fibro(x,y,px,amt,seed){ // irregular collagenous stroma, one continuous texture for the whole body
  let E=px>4?fibFar(px,amt,0.0288,0.0073,0.0174):amt,H=FIBH;
  if(px>8&&px<390)E*=1+0.135*sstep(8,20,px)*lowGrain(x,y);
  if(px<20){const d=det(px,4,20),n=fibTex(x,y);
    E*=1+d*((n-0.5)*0.62+(vnoise(x/11,y/11,908)-0.5)*0.25);if(ftGap)E*=1-d*0.55*ftGap;
    if(px<5){voro(x,y,36,0.9,909);const w=det(px,2,5);
      if(h2(vI,vJ,910)<0.45*fibFew){let h=0;if(vF<8.5){const dx=vDx,dy=vDy,i=vI,j=vJ;fibDir(x-dx,y-dy);h=nucl(dx,dy,6.5,1.25,fbC,fbS,px,1.9,0.15);
        if(px<CELL_PX&&(h>0||cellTry)&&x===gX&&!cellAsk(i,j,909,dx,dy,6.5,1.25,fbC,fbS))h=0;
        if(fibKeep&&h>0&&!fibKeep(x-dx,y-dy))h=0}H=mix(H,h,w)}else H*=1-w}
  }
  oE+=E;oH+=H;
}
// The nuclei in the stain that fibro or fibroP has just drawn on a clear ground. Tissue that turns into collagen blends its fibres with the rest and
// draws these at full strength, with fibFew as the share of them.
function fibNuclei(px){return px<5?mx(0,oH-FIBH*(1-det(px,2,5))):0}
// Fat: cells of a tessellation, their corners rounded (fatSeed), each empty but for its membrane and a nucleus flattened against it. Where three
// cells meet, the corners leave a little loose connective tissue between them.
// A pixel's share of membrane (cm), of that tissue (cs) and of the empty inside is combined by the light each lets through, not by their stain
// (k: as in the marrow). An edge is softened over a pixel's width, but over no more than 12 um; from 10 um per pixel what is left of the difference
// between this point and fat as a whole is taken through light (FATA: how much is left at each pixel size, measured). From 30 um per pixel a
// pixel is a third of a cell wide or more and shows no outline, only a little more membrane or a little less: fat is then one tone, the stain that lets
// through the mean light of the detail (FATE, FATH; measured at 0.5 and 1 um per pixel), with a grain as strong as the high-power picture has
// when it is reduced (measured), which is all but gone by 250 um per pixel.
const FATE=0.0597,FATH=0.0072,FATSE=0.32,FATSH=0.04,FATNH=0.006;
function FATA(px){const t=(px-8)/13.5;return 1/sqrt(1+t*t)}
// May the flat nucleus of the fat cell just found stand, where the fat ends nearby? ang: its direction from the middle of the cell.
function fatStands(ang){
  const c=cos(ang),s=sin(ang),X=fcX,Y=fcY,i=fcI,j=fcJ;let r=36;
  for(let n=0;n<10;n++){voroB(X+r*c,Y+r*s,84,0.9,11,fcS);r+=vI===i&&vJ===j?vBS-1.9:-3}
  return cellAsk(i,j,12,gX-X-r*c,gY-Y-r*s,5.2,0.9,-vNy,vNx)   // (it lies along the membrane there, which is drawn over its outer side)
}
function fat(x,y,px,lim,bare){ // lim: distance to something the fat cells must mould to (a septum), if any. bare: see fatIn (the cell keeps its shape at any pixel size)
  if(px>=30&&!bare){let E=FATE;
    if(px<250){const r=64/px;E-=Math.log(1+(h2(floor(x/px),floor(y/px),14)-0.5)*0.0456*r*sqrt(sqrt(r)))/0.85}   // (0.0456: a spread of 3.1 in 234.5 of green, at 64 um per pixel)
    oE+=E;oH+=FATH;return}
  {const sf=bare?10:5;if(x!==fcPX||y!==fcPY||fcS!==sf)fatSeed(x,y,sf)}   // (what was found for this point is kept, if it was found with the same rounding)
  const pw=px<12?px:12,cut=lim<fcD,d=cut?lim:fcD,cm=line(d-0.425,0.425,pw),cs=cut?0:aa(-d,pw),ci=1-cm-cs;   // (the membrane is the outermost 0.85 um of the cell)
  let H=FATNH*(1-det(px,2,4)),k=1;
  if(px<4&&ci>0){const ang=h2(fcI,fcJ,12)*TAU,da=abs(wrapA(atan2(fcDy,fcDx)-ang));
    let n=aa((1-hyp((d-1.9)/1.5,da*fcF/6.5))*1.5,px);
    if(n>0&&cellEdge&&x===gX&&!fatStands(ang))n=0;
    H+=ci*1.9*n*det(px,2,4)}
  if(bare){oE+=0.03*(1-cs)+0.8*cm;oH+=H-FATNH*(1-det(px,2,4))*cs;return cs}
  if(ci<1){const ds=0.85*(FATSE-0.03)+0.7*FATSH,den=cm*0.68+cs*ds;if(den>1e-5)k=-Math.log(ci+cm*0.5066+cs*exp(-ds))/den}
  let E=0.03+k*(cm*0.8+cs*(FATSE-0.03));H+=k*cs*FATSH;
  if(px>10){const a=FATA(px),D=0.85*(E-FATE)+0.7*(H-FATH),s=abs(D)<1e-4?a:-Math.log(1-a*(1-exp(-D)))/D;E=FATE+s*(E-FATE);H=FATH+s*(H-FATH)}
  oE+=E;oH+=H;
}
// A fat cell lying singly, or a few together, in another tissue (a rounder one: see fatSeed). Only the cell is drawn here; the tissue it lies
// in (drawn by rest) shows in the space its rounded corners leave, so no outline of its patch is left.
function fatIn(x,y,px,lab,rest){const e0=oE,h0=oH,r0=oR,k0=oK,y0=oY,cs=fat(x,y,px,undefined,true);
  if(cs<=0){gLab=lab;return}
  const fe=oE-e0,fh=oH-h0;oE=e0;oH=h0;rest(x,y,px);oE=e0+fe+cs*(oE-e0);oH=h0+fh+cs*(oH-h0);oR=r0+cs*(oR-r0);oK=k0+cs*(oK-k0);oY=y0+cs*(oY-y0);if(cs<0.5)gLab=lab}
// Adipose tissue: fat in lobules between thin fibrous septa. Each fat cell beside a septum ends at it with its own membrane instead of being
// crossed by it. From 16 um per pixel a septum is no wider than a pixel or two and is drawn by the share of the pixel it covers (as light, as
// above); from 250 um per pixel the lobules themselves are only a few pixels wide, and the septa's share of the tissue (2.44%, measured) is in the tone.
function lobMix(c,sE,sH,e0,h0){ // lay a septum of tone (sE,sH) over the share c of a pixel whose fat was added after (e0,h0)
  const fE=oE-e0,fH=oH-h0,D=0.85*(sE-fE)+0.7*(sH-fH),s=abs(D)<1e-4?c:-Math.log(1-c*(1-exp(-D)))/D;oE=e0+fE+s*(sE-fE);oH=h0+fH+s*(sH-fH)}
const FLD=0.85*(0.7-FATE)+0.7*(FIBH-FATH),FLS=-Math.log(1-0.0244*(1-exp(-FLD)))/FLD,FLE=FATE+FLS*(0.7-FATE),FLH=FATH+FLS*(FIBH-FATH);   // fat with its septa, from far off
// Bend the whole lobule gently over several cells. The same course is used at every zoom and to
// decide which fat cells belong to it. A slight rounding where two sides meet gives a wider junction.
function fatLobule(x,y){
  unitBorder(x+105*(vnoise(x/340,y/340,914)-0.5),y+105*(vnoise(x/340,y/340,915)-0.5),2300,0.85,13,72,1);
  return vI*8191+vJ;
}
// The same, kept for the next question about this point: which fat cell it belongs to, then how to draw it.
let flPX=NaN,flPY=NaN,flPO=0,flPB=0,flPU=0,flPV=0;
function fatLobuleAt(x,y){
  if(x!==flPX||y!==flPY){flPO=fatLobule(x,y);flPX=x;flPY=y;flPB=vBS;flPU=vNx;flPV=vNy}
  else{vBS=flPB;vNx=flPU;vNy=flPV}
  return flPO
}
// Near a septum let only seeds on this side compete for each patch of fat. A centre in the
// collagen drops out altogether, so there are no slivers of the same cell on opposite banks.
// Cache the centres and their lobules across a tile, and the shortlist across a run of pixels.
const flSites=new Float64Array(64*8*5).fill(NaN),flList=new Uint16Array(25);
let flI=NaN,flJ=NaN,flOwn=NaN,flN=0;
function fatBank(x,y,own,depth,heel){
  const ix=floor(x/84),iy=floor(y/84),a=heel?heelSites:flSites;
  if(flI!==ix||flJ!==iy||flOwn!==own){
    flI=ix;flJ=iy;flOwn=own;flN=0;
    for(let j=iy-2;j<=iy+2;j++)for(let i=ix-2;i<=ix+2;i++){
      const k=((j&7)*64+(i&63))*5;
      if(a[k]!==i||a[k+1]!==j){
        const h=hi(i,j,11);a[k]=i;a[k+1]=j;
        const u=a[k+2]=(i+0.5+((h&65535)/65536-0.5)*0.9)*84,v=a[k+3]=(j+0.5+((h>>>16)/65536-0.5)*0.9)*84;
        if(heel)a[k+4]=heelChamber(u,v,-sdf(S.body,u/1000,v/1000)*1000)>7?heelOwn:NaN;
        else{const b=fatLobule(u,v);a[k+4]=vBS>20?b:NaN}
      }
      if(a[k+4]===own)flList[flN++]=k;
    }
  }
  if(!flN)return;
  let best=1e9,m=0;
  for(let n=0;n<flN;n++){const k=flList[n],u=x-a[k+2],v=y-a[k+3],d=u*u+v*v;if(d<best){best=d;m=k}}
  fcPX=x;fcPY=y;fcS=5;fcI=a[m];fcJ=a[m+1];fcX=a[m+2];fcY=a[m+3];fcDx=x-fcX;fcDy=y-fcY;fcF=sqrt(best);
  // Same soft minimum as fatSeed, now including the face against the septum.
  // The depth is exact to 15 um, or to 32 where a tumor parts the fat cells (ilcFatDepth).
  const far=fcF+(ilcOn?64:30),reach=far*far;
  let d=depth,sum=d<15?exp(-d/5)-0.049787:0;
  for(let n=0;n<flN;n++){const k=flList[n];if(k===m)continue;
    const u=x-a[k+2],v=y-a[k+3],r=u*u+v*v;if(r>=reach)continue;
    const b=(r-best)/(2*hyp(u-fcDx,v-fcDy));
    if(b<d)d=b;if(b<15)sum+=exp(-b/5)-0.049787;
  }
  fcB=d;fcD=sum>0?mn(d,-5*Math.log(sum*1.052396)):d;
}
// The fat cell of fatLob at a point, for a tissue that decides by the middle of each cell whether fat or something else lies there.
function fatPatch(x,y){
  const own=fatLobuleAt(x,y),b=vBS,bank=b>13.5&&b<155;
  if(bank)fatBank(x,y,own,b-13.5);
  if(!bank||!flN)fatSeed(x,y);
  else fcS=0;   // (that set of centres is local to the lobule)
}
function fatLob(x,y,px,lim){ // lim: um to a surface that the fat cells beside it end at (a serous membrane), if there is one
  gLab='Adipose tissue';
  if(px>=250){oE+=FLE;oH+=FLH;return}
  const own=fatLobuleAt(x,y),sb=vBS,hw=13.5,c=px<16?+(sb<hw):line(sb,hw,px);
  if(c>=1){gLab='Fibrous septum';septum(x,y,px,sb,vNx,vNy,0.7,hw,true);return}
  // Outside this strip the ordinary cells already agree, including the 15 um of corner rounding.
  const bank=px<30&&sb<155;
  if(bank)fatBank(x,y,own,mx(0,sb-hw));
  const e0=oE,h0=oH;fat(x,y,px,lim);
  if(bank)fcS=0;   // the restricted set of centres is local to lobular fat
  if(c>0){lobMix(c,0.7,FIBH,e0,h0);if(c>0.5)gLab='Fibrous septum'}
}
function smusWave(u,v){return 5*sin(u/41+2.2*vnoise(u/190,v/70,50))}
function smusMay(u,v){let d=v;for(let k=0;k<3;k++)d=v-smusWave(u,d);return smusOk(u,d)}
// Is there room in its coat for the nucleus whose middle is at (u,v) of the undulating texture? g: the depth of the point that asks.
function smusIn(u,v,g,lam){
  let d=v;if(!lam)for(let k=0;k<3;k++)d=v-smusWave(u,d);
  d=g-d;return d<cgUp-2.7&&-d<cgLow-2.7
}
// Muscle that something else has broken up into bundles tells by the middle of a nucleus, in the same measure, whether it may stand.
let smusOk=null;
function smusL(u,v,px,lam){ // smooth muscle, cells running along u. lam: spacing of elastic lamellae in v, which the nuclei keep clear of; without it the cells undulate gently
  const g=v;
  if(px<12&&!lam)v+=smusWave(u,v);
  let E=0.78,H=0.055;
  if(px>4&&px<390)E+=0.083*sstep(4,8,px)*lowGrain(u*0.18,v);
  if(px<12){const d=det(px,3,12);E+=0.26*(vnoise(u/60,v/4.5,51)-0.5)*d;
    if(px<5){voro(u/7,v,7.5,0.9,52);const w=det(px,2,5);let h=0;
      if(h2(vI,vJ,53)<0.55&&(!cgOn||cgR>=cgA*vDx*7+cgB*vDy)&&(cgUp+cgLow>1e8||smusIn(u-vDx*7,v-vDy,g,lam))&&(!smusOk||smusMay(u-vDx*7,v-vDy))){const vs=v-vDy;if(!lam||abs(vs/lam-floor(vs/lam)-0.5)*lam>3)h=nucl(vDx*7,vDy,8.5,1.45,1,0,px,1.75,0.3)}
      H=mix(H,h,w)}}
  oE+=E;oH+=H;
}
// A coat of such muscle whose borders lie `up` um above and `low` um below the point: none of its nuclei is cut there.
function smusCoat(u,v,px,up,low){cgUp=up;cgLow=low;smusL(u,v,px);cgUp=cgLow=1e9}
function smusX(x,y,px){ // smooth muscle cut across
  let E=0.74,H=0.11;
  if(px>4&&px<390)E+=0.083*sstep(4,8,px)*lowGrain(x,y);
  if(px<5){voroB(x,y,7.2,0.8,54);const w=det(px,1.5,5);E-=0.22*line(vB,0.4,px)*w;
    let n=0;
    if(vF<1.9+px&&h2(vI,vJ,55)<0.33){ // (a nucleus stays within its own cell: near a border it is smaller, as if cut close to its tip)
      const r=mn(1.9,cellInr(vI,vJ,7.2,0.8,54)-0.1);
      if(r>0.9){n=nucl(vDx,vDy,r,r,1,0,px,1.8,0.3);if(cellEdge&&(n>0||cellTry)&&x===gX&&!cellAsk(vI,vJ,54,vDx,vDy,r,r,1,0))n=0}}
    H=mix(H,n,w)}
  oE+=E;oH+=H;
}
// A longitudinal section of a muscle spindle in vastus lateralis. The
// capsule narrows towards both poles. The contractile parts of the slender
// intrafusal fibres continue past the expanded, nucleated equator.
function muscleSpindle(x,y,px){
  const X=abs(x)-141000,Y=y-1078000,s=Y*0.984808-X*0.173648,n=X*0.984808+Y*0.173648,
    a=abs(s),t=a/1720;
  if(t>=1)return false;
  const r=(59+49*exp(-s*s/184000))*sqrt(1-t*t),b=r-abs(n);
  if(b<=0)return false;
  const w=det(px,2,9);
  if(b<6){
    gLab='Spindle capsule';
    const q=s/72+(n<0?0.1:0.6),k=floor(q);
    oE+=0.66+0.1*w*sin(2.8*b);oH+=0.08+nucl((q-k-0.5)*72,b-3,7,1.3,1,0,px,1.8,0.28)*w;
    return}
  const i=n< -0.23*r?-1:n>0.23*r?1:0,bag=i===0,
    v=n-i*0.51*r-1.3*sin(s/50+i*2),eq=exp(-s*s/14200),
    h=(bag?10+8*eq:6+1.5*eq)*sstep(13,41,r),g=h-abs(v);
  if(g<0){gLab='Periaxial space';oE+=0.075;oH+=0.012;return}
  gLab='Intrafusal muscle fibre';
  oE+=0.8-0.38*eq+0.088*(1-eq)*det(px,0.35,0.9)*sin(s*TAU/2.28+i);
  oH+=0.032;
  if(a<98){
    const row=bag?Math.round(v/8):0,q=s/(bag?10:15)+row*0.46+i*0.32,j=Math.round(q);
    if(abs(row)<=1&&abs(j)<(bag?6:5)){
      gLab=bag?'Nuclear bag fibre':'Nuclear chain fibre';
      oH+=nucl((q-j)*(bag?10:15)+2.5*(h2(j,row+i,1426)-0.5),v-row*8-1.65*(h2(j,row+i,1422)-0.5),3.65,3.1,1,0,px,1.9,0.32)*w}}
  else if(a<1440){
    const q=s/139+i*0.39,k=floor(q);
    oH+=nucl((q-k-0.5)*139,v-(h2(k,i,1423)<0.5?1:-1)*(h-2.1),6,1.35,1,0,px,1.8,0.28)*w}
}
// Perimysium in muscle cut lengthwise. Fascicles are long cords, so a section along them shows their borders as long septa between fibres. Each
// septum lies on the border between two fibres. It swells and narrows along its course and tapers into the endomysium at both ends. It pushes the
// fibres on either side apart, less and less with distance, so that they bend round it and none is cut. Two sets: broad septa far apart, with
// slender ones between them.
const MSW=54,MSD=430;            // um: the width of a fibre, and how far the push of a septum reaches
let musN=0,musH=0,musK=0;           // the nearest septum: um from its middle, half its width here, and the border it lies on
let musPlain=0;                  // 1 for the small interwoven bundles of the tongue, which have their perimysium round them and no septa within
let musLo=-1e9,musHi=1e9;        // where the fibre at hand ends, along it, for a caller that ends it: no nucleus is drawn across an end
let musAsk=0;                    // set beside the end of an upright muscle, to um of the slide per um across its fibres: no nucleus is sliced there
const musV=new Float64Array(6),musA=new Float64Array(6),musR=new Float64Array(6),musS=new Float64Array(6),musB=new Int32Array(6);
// The place across the fibres, in units of um in which they are all evenly wide: border k lies at muscleEdge(k). fine: whether that place is
// wanted, or only the septum. far: leave out the narrow septa, which are too thin to see.
function muscleEdge(k){return (k+(h2(k,0,24)-0.5)*0.36)*MSW}
// Two slow bends, asked for point after point in the same cell of their lattices: its corners are kept.
const musI=new Int32Array(4).fill(1<<30),musC=new Float64Array(8);
function muscleBend(k,x,y,s){
  const i=floor(x),j=floor(y),p=4*k,C=musC;let a=x-i,b=y-j;
  if(musI[2*k]!==i||musI[2*k+1]!==j){musI[2*k]=i;musI[2*k+1]=j;C[p]=h2(i,j,s);C[p+1]=h2(i+1,j,s);C[p+2]=h2(i,j+1,s);C[p+3]=h2(i+1,j+1,s)}
  a=a*a*(3-2*a);b=b*b*(3-2*b);
  return C[p]+(C[p+1]-C[p])*a+(C[p+2]-C[p])*b+(C[p]-C[p+1]-C[p+2]+C[p+3])*a*b
}
function muscleWave(t,k,s){const i=floor(t),a=t-i,p=h2(i,k,s);return p+(h2(i+1,k,s)-p)*a*a*(3-2*a)}
function muscleRow(u,v,fine,far){
  v+=44*(muscleBend(0,u/700,v/260,23)-0.5)+260*(muscleBend(1,u/4400,v/3300,1435)-0.5);
  if(musPlain){musH=0;musN=1e6;return v}
  let n=0;
  for(let z=0;z<(far?1:2);z++){
    const N=z?19:43,L=z?8700:16000,R=z?MSD*0.5:MSD,w=N*MSW,m=floor(v/w),r=v-m*w;
    for(let a=r<R-100?m-1:m,e=w-r<R-160?m+1:m;a<=e;a++){   // (a septum keeps at least two fibres and a half from the ends of its lane)
      const q=u/L+h2(a,z,1431),s=floor(q),h=hi(a,s,1432+z),K=a*N+3+(h&1023)%(N-6),V=muscleEdge(K),d=v-V;
      if(d>R+20||d< -R-20)continue;
      const t=2*(q-s)-1,o=(z?3.5+10*((h>>>10)&255)/255:13+25*((h>>>10)&255)/255)*sstep(0,z?0.62:0.8,1-t*t);
      if(o<0.25)continue;
      const b=o*(0.55+0.70*muscleWave(u/760,K,1434)+0.24*muscleWave(u/170,K,1436));
      let i=0;while(i<n&&musB[i]!==K)i++;
      if(i<n){if(b>musA[i]){musA[i]=b;musR[i]=R}}
      else{musV[n]=V;musA[n]=b;musR[n]=R;musB[n++]=K}
    }
  }
  musH=0;musN=1e6;if(!n)return v;
  let f=v,near=1e9;
  for(let i=0;i<n;i++){
    let c=musV[i];   // the middle of the septum, moved by the others
    for(let j=0;j<n;j++)if(j!==i){const g=musV[i]-musV[j],w=1-abs(g)/musR[j];if(w>0)c+=(g>0?1:-1)*musA[j]*w*w}
    const r=v-c;musS[i]=r>0?1:-1;
    if(abs(r)-musA[i]<near){near=abs(r)-musA[i];musN=r;musH=musA[i];musK=musB[i]}
  }
  if(!fine||near<0)return fine?muscleEdge(musK):v;
  for(let k=0;k<2;k++){   // where the point lay before the fibres were pushed apart
    let g=f-v,e=1;
    for(let i=0;i<n;i++){const w=1-(f-musV[i])*musS[i]/musR[i];if(w>0&&w<=1.2){g+=musS[i]*musA[i]*w*w;e-=2*musA[i]*w/musR[i]}}
    f-=g/e}
  return f
}
function muscleSeptum(u,px){ // collagen along the septum that muscleRow has just found, its fibroblasts whole
  cgUp=musH+musN;cgLow=musH-musN;fibroL(u+musK*977,musN+musK*131,px,0.52,1.35);cgUp=cgLow=1e9
}
function muscle(x,y,px,cx,sx){ // skeletal muscle, fibres along (cx,sx)
  gLab='Skeletal muscle';
  // The few peripheral nuclei occupy much less of a fibre than the nuclear
  // row of smooth muscle. Match the light through the resolved fibres as
  // the striations, stain variation and pale endomysial lines disappear.
  const u=x*cx+y*sx;let v=-x*sx+y*cx,E=0.89+0.09*det(px,2,13),H=0.007,p=0,pe=0.44,ph=0.011;
  if(px<400){
    v=muscleRow(u,v,px<25,px>=48);p=line(musN,musH,px)*det(px,80,400);
    if(p>0&&px<30){
      const e0=oE,h0=oH;muscleSeptum(u,px);
      if(p>=1){gLab='Perimysium';return}
      pe=oE-e0;ph=oH-h0;oE=e0;oH=h0}
  }
  if(px>8&&px<390)E+=0.095*sstep(8,24,px)*lowGrain(u*0.16,v);
  if(px<25){const d=det(px,5,25);
    const W=MSW,k=floor(v/W),t=v-k*W,e0=(h2(k,0,24)-0.5)*W*0.36,e1=(h2(k+1,0,24)-0.5)*W*0.36;
    // The shared edge can lie on either side of the nominal grid line. Count
    // fibres from that edge, including the strip that crosses the grid line.
    const left=t-e0<W+e1-t,edge=left?k:k+1,n=left?t-e0:t-W-e1,i=n<0?edge-1:edge;
    let de=abs(n);
    const limb=gPl===0&&(gY>990000||abs(gX)>170000&&gY>320000);
    if(limb&&px<8&&de<14&&h2(edge,4,1416)<0.35&&(edge!==musK||musH<0.4)){
      // An occasional endomysial capillary follows a fibre for part of its
      // length. Widen the interval gradually, displacing both myonuclei.
      const q=u/630+h2(edge,2,1417),j=floor(q),w=det(px,3,8),
        r=(3.7+0.45*sin(u/29))*sstep(0.43,0.25,abs(q-j-0.5))*w;
      if(de<r){
        const z=u/12+h2(edge,1,1418),k=floor(z),c=u/100+h2(edge,3,1419);
        gLab='Endomysial capillary';oE+=0.08+0.36*line(de-r+0.35,0.45,px);
        const u0=(z-k-0.5)*12+2.7*(h2(k,edge,1424)-0.5);
        if(abs(q-j-0.5-u0/630)<0.275&&h2(k,edge,1420)<0.6)
          oR+=(1.22+0.32*h2(k,edge,1425))*aa((1-hyp(u0/4,n/2.5))*2.5,px)*w;
        oH+=nucl((c-floor(c)-0.5)*100,n-(h2(floor(c),edge,1421)<0.5?1:-1)*(r-1.1),6,1,1,0,px,1.8,0.3)*sstep(1.9,3.5,r);
        return}
      de-=r}
    E=mix(E,0.18,line(de,0.9,px)*d);
    const tint=h2(i,1,25)-0.5;
    E*=1+0.07*tint*d;
    if(px<6){const w=det(px,2.5,6),Ls=95,q=u/Ls+h2(edge,n<0?3:2,26),j=floor(q);
      let hn=0;if(h2(j,edge*2+(n<0?1:0),27)<0.62){const u0=(q-j-0.5-(h2(j,edge,28)-0.5)*0.5)*Ls;if(u-u0-8>musLo&&u-u0+8<musHi){hn=nucl(u0,de-2.6,7.5,1.5,1,0,px,1.8,0.25);
        if(musAsk&&px<CELL_PX&&(hn>0||cellTry)&&!cellAsk(edge,2*j+(n<0?1:0),29,(n<0?n+2.6:n-2.6)*musAsk,u0,7.5,1.5,0,1,true))hn=0}}
      if(limb&&px<1.5){if(hn>0.8)gLab='Peripheral myonucleus';else if(de<0.9)gLab='Endomysium'}
      H=mix(H,hn,w)}
    if(px<0.9)E*=1+0.102*sin(u*TAU/2.3*(1+0.045*tint))*det(px,0.35,0.9)*aa(de-2,px);
  }
  if(p>0){E=mix(E,pe,p);H=mix(H,ph,p);if(p>0.5&&px<30)gLab='Perimysium'}
  oE+=E;oH+=H;
}
function leuko(dx,dy,r,px,t){ // white cell; returns coverage
  const kind=t<0.6?0:t<0.875?1:t<0.945?3:t<0.992?2:4,R=kind===1?4.4:kind===3?7.8:6.3,c=aa(R-r,px);if(c<=0)return 0;
  const a=t*40,ca=cos(a),sa=sin(a),u=dx*ca+dy*sa,v=dy*ca-dx*sa;let h=0,e=0.28,rr=0;
  if(kind===0){
    // Three uneven lobes joined by thin strands on the outside of the fold.
    // At low power the strands and fine neutrophilic granules fade together.
    const f=det(px,0.42,1.65),z=v-0.16*sa*u,
      d=mn(hyp((u-0.55*ca)*0.86,z+2.36),hyp((abs(u)-2.65)*1.04,(z-1+0.13*ca*u)*0.9)),
      bridge=abs(hyp(u,z-0.26)-2.62);
    h=nucl(d,0,1.96,1.96,1,0,px,2.36,0.12);
    if(z<0.74)h=mx(h,1.8*aa(0.29-bridge,px)*f);
    e=0.32+0.15*f*speck(gX*1.5,gY*1.5)}
  else if(kind===1){h=nucl(u-0.32,v,3.48,3.34,1,0,px,2.56,0.08);e=0.19}
  else if(kind===3){ // monocyte: folded, indented nucleus and a wide rim of grey-blue cytoplasm
    const bend=sstep(0,4.5,abs(u)),z=v+1.25-2.6*bend;
    h=mx(0.23+0.09*speck(gX,gY),nucl(u,z,5.25,2.28+1.04*bend,1,0,px,1.72,0.59));
    e=0.17+0.08*speck(gX*0.74,gY*0.74)}
  else if(kind===4){ // basophil: coarse purple granules obscure parts of the folded nucleus
    voro(gX,gY,1.17,0.9,1109);
    const grain=det(px,0.35,1.8)*aa(0.24+0.38*h2(vI,vJ,1110)-vF,px);
    h=1.55*aa(2.3-hyp(abs(u)-2.05,v+0.4*u),px)+1.69*grain;e=0.27}
  else{ // A bilobed nucleus with coarse, intensely eosinophilic granules.
    h=nucl(abs(u)-2.54,v-0.17*sa*u,1.87,2.42,1,0,px,2.21,0.14);
    if(abs(u)<2)h=mx(h,1.68*aa(0.29-abs(v-0.43+0.14*u*u),px));
    voro(gX,gY,1.4,0.82,1141);
    const grain=aa(0.37+0.28*h2(vI,vJ,1142)-vF,px);
    rr=mix(0.65,0.18+1.12*grain,det(px,0.38,1.6));e=0.48}
  if(c>=0.5)gLab=kind===3?'Monocyte':kind===4?'Basophil':px>=1.5?'Leukocyte':
    kind===0?'Neutrophil':kind===1?'Circulating lymphocyte':'Eosinophil';
  oH+=h*c;oE+=e*c;oR+=rr*c*(1-c01(h));return c;
}
// Closely packed cells flatten where they touch. Use the two deepest profiles at
// a contact, and leave a thin pale seam that fades as the cells become unresolved.
function packedRed(x,y,px,occ,aml,mm,fits){
  const u=(0.8*x+0.6*y)/6.46,v=(0.8*y-0.6*x)/6.46,lim=4.48+0.88*px;
  const range=mn(1,lim/6.46-0.175),i1=floor(u+range),j1=floor(v+range);
  let m=0,first=-1e9,second=-1e9;
  for(let j=floor(v-range);j<=j1;j++)for(let i=floor(u-range);i<=i1;i++){
    const h=hi(i,j,41);
    if((h>>>24)>=occ)continue;
    const dx=(i+0.5+((h&4095)/4096-0.5)*0.65-u)*6.46,dy=(j+0.5+(((h>>>12)&4095)/4096-0.5)*0.65-v)*6.46;
    if(dx*dx+dy*dy>lim*lim)continue;
    if(aml&&amlCrowded(x,y,dx,dy))continue;
    if(mm&&mmCoins(x+0.8*dx-0.6*dy,y+0.6*dx+0.8*dy,0,mm)||fits&&!fits(x+0.8*dx-0.6*dy,y+0.6*dx+0.8*dy,4.1))continue;
    const z=redFree(dx,dy,px,3.65,hi(i,j,43)),d=redSection.edge;
    if(d>first){second=first;first=d;m=z}
    else if(d>second)second=d;
  }
  return second>-0.45?m*(1-0.37*sstep(0.66,0,first-second)*det(px,0.4,1.6)):m;
}
const BLR=1,BLE=0.06;   // blood at low power: the amounts that give the mean colour of the packed red cells drawn at high power
function blood(x,y,px,mm,fits){   // (fits: if given, tells of a cell by its middle and its radius whether it lies whole in the lumen; others are left out)
  if(mpnMode)return packedBlood(x,y,px,mpnBloodMix[mpnMode],mpnLabel,mpnCirculating);
  if(pathOn('aplastic'))return packedBlood(x,y,px,aplBlood,'Aplastic anemia · ',aplCirculating);
  if(pathOn('sll'))return cllBlood(x,y,px);
  if(pathOn('scd'))return scdBlood(x,y,px);
  const aml=pathOn('aml'),occ=aml?168:233;
  gLab='Blood';
  if(px>2&&px<48){
    // A trace of the same lattice as packedRed. Its empty sites are
    // paler, then only the broad variation in cell density remains.
    const w=sstep(2,4,px);
    if(px<10){
      const u=(0.8*x+0.6*y)/6.46,v=(0.8*y-0.6*x)/6.46,i=floor(u),j=floor(v);
      const h=hi(i,j,41),dx=u-i-0.5,dy=v-j-0.5;
      oR+=w*det(px,4,10)*(((h>>>24)<occ?0.035+0.45*(1/6-dx*dx-dy*dy):-0.32)+(aml?0.109:0))}
    if(px>4)oR+=0.13*lowGrain(x,y)*sstep(4,8,px)*det(px,8,48)}
  const farR=aml?0.699:BLR,farE=aml?0.08:BLE,d=det(px,1.35,4);
  if(aml){
    oH+=0.051*(1-det(px,1.5,2.6));
    // Large white cells yield to the mean stain earlier than the red
    // cells. Count the red light they displace until both have faded.
    oR-=0.049*sstep(0.5,2.5,px)*det(px,2.5,4)}
  if(px>=4){oR+=farR;oE+=farE;return}
  let r=packedRed(x,y,px,occ,aml,mm,fits),c=0;
  if(mm)r=mx(r,mmCoins(x,y,px,mm));
  if(px<2.6){
    // A wider minimum separation keeps even the largest blasts whole.
    const step=aml?AML_STEP:58,jit=aml?AML_JITTER:0.9;
    voro(x,y,step,jit,43);
    const h=h2(vI,vJ,44);
    if(aml&&h>=0.12&&h<0.76){
      c=amlBlast(vDx,vDy,amlBloodRadius(vI,vJ),px,vI,vJ,det(px,1.5,2.6));
      if(c){oH+=amlH;oE+=amlE-0.16*c;
        if(c>0.5)gLab=amlRod>0.45?'Auer rod':'Circulating myeloblast'}}
    else if(h<(aml?0.12:0.2)&&(!fits||fits(x-vDx,y-vDy,7.9))){
      c=leuko(vDx,vDy,vF,px,h/(aml?0.12:0.2));
      c*=det(px,1.5,2.6)}
    // Occasional platelets in vacant red-cell sites. A pale rim surrounds
    // granular purple cytoplasm, without a nucleus. Clear the leukocytes.
    if(px<1&&c===0){
      const u=(0.8*x+0.6*y)/6.46,v=(0.8*y-0.6*x)/6.46,i=floor(u),j=floor(v),z=hi(i,j,41);
      if((z>>>24)>=(aml?255:246)){
        const dx=(u-i-0.5)*6.46-((z&255)/255-0.5),dy=(v-j-0.5)*6.46-(((z>>>8)&255)/255-0.5);
        const a=(z>>>16)&63,C=redAngles[a+32],S=redAngles[a],q=hyp((dx*C+dy*S)/1.46,(dx*S-dy*C)/1.03),p=aa(1-q,px);
        if(p>0){voro(x-0.8*dx+0.6*dy,y-0.6*dx-0.8*dy,step,jit,43);
          if((vF>(aml?11:10)||h2(vI,vJ,44)>=(aml?0.76:0.2))&&(!mm||!mmCoins(x-0.8*dx+0.6*dy,y-0.6*dx-0.8*dy,0,mm))&&(!fits||fits(x-0.8*dx+0.6*dy,y-0.6*dx-0.8*dy,1.8))){
            c=p*det(px,0.45,1);oH+=c*(0.18+(0.96+0.47*speck(x*2,y*2))*sstep(1,0.32,q));oE+=0.2*c;
            if(stainMode==='cd61')oMarker=c;
            if(c>0.5)gLab='Platelet'}}}}}
  // (a pixel that a red cell covers in part passes the light of both parts: its stain is the one that lets that much through, which is less than
  // the share of the cell's own; without this, blood darkens at the magnifications where most pixels lie across a cell's edge)
  r=r<0?0:r>1?1:r;oR+=mix(farR,0.28-Math.log(1-0.71*r)/0.82,d)*(1-c);oE+=mix(farE,0.16,d);oY+=0.044*r*d*(1-c);
}
// bone: dep = mm below the bone surface; ct = cortical thickness mm; red = fraction of haematopoietic marrow
// Lamellar bone matrix with osteocytes, in osteons round Haversian canals. Two flat tones, each the stain that lets through the mean light of the
// detail it stands for (measured): BMM, the matrix with its lacunae and osteocytes, once those can no longer be seen; BMF, the whole, canals
// included, from far off.
const BMM=[1.08,0.112],BMF=[1.0087,0.1099,0.0298];
// A long oblique cut through osteons in the coronal shafts. Each row gives
// the lean in mm/mm and the levels where the shaft begins and ends (µm).
// Integrate the lean and shortening over two rounded ramps. This carries
// one field through both metaphyses without a seam or a change of scale
// within a single canal. Cells keep their dimensions in slide coordinates.
const boneAxes={Humerus:[0.042,397000,548000],Radius:[0.25,660000,756000],Ulna:[0.25,660000,756000],
  Femur:[-0.13,1000000,1165000],Tibia:[-0.022,1350000,1550000],Fibula:[-0.058,1350000,1550000]};
// A thin-walled vessel in loose tissue. Only admit red cells that fit inside
// the lumen. In a long section distribute the flattened nuclei along its walls.
function canalM(x,y,px,dx,dy,r,R,shear,rate,d){
  const L=R*0.57,w=det(px,1.5,5);
  let H=0.073,E=0.175,red=0.057;   // mean of the vessel and its surrounds once the cells are lost
  if(w){
    // Convert radial differences to distance across the wall. Near the
    // ends of a long oval the apparent width would otherwise grow fivefold.
    const slope=r>0?hyp(dx,dy*rate-shear*dx)/r:1,wall=(r-L)/slope,lining=(R-r)/slope;
    E=mix(E,0.035+0.20*sstep(-0.6,1,wall)+0.25*sstep(2,0,abs(wall-1))+0.23*sstep(3,0,lining),w);
    let h=0.055*sstep(-1,2,wall),z=0;
    if(wall<0){
      voro(x,y,8,0.58,1130);
      if(hyp(dx-vDx+shear*vDy,dy-rate*vDy)<L-3.6&&h2(vI,vJ,1131)<0.84){
        const a=mn(3.42,0.9*cellInr(vI,vJ,8,0.58,1130));
        z=redFree(vDx,vDy,px,a,hi(vI,vJ,1132))}}
    if(abs(wall-1.15)<3||lining<4){
      // Count nuclei by approximate perimeter. The second harmonic
      // puts more along the long sides and fewer at the ends.
      const outer=lining<4,len=TAU*(outer?R:L)*sqrt(0.5+0.5*rate*rate)/rate,
        n=mx(3,floor(len/(outer?54:39))),a=atan2(dy,dx),
        t=((a+0.5*(1-rate)/(1+rate)*sin(2*a))/TAU+0.5)*n+(outer?0.47:0.13);
      h+=nucl((t-floor(t)-0.5)*len/n,outer?lining-2.05:wall-1.15,4.7,1.08,1,0,px,1.8,0.18)}
    H=mix(H,h,w);red=mix(red,z,w)}
  gLab='Haversian canal';
  oE+=mix(BMF[0],E,d);oH+=mix(BMF[1],H,d);oR+=mix(BMF[2],red,d);
}
function boneM(x,y,px,dep=1e3,ct=2e3,shp){
  if(px>=40){oE+=BMF[0];oH+=BMF[1];oR+=BMF[2];return}
  let X=x,Y=y,rate=1,shear=0;
  const axis=gPl===0&&boneAxes[gOrg];
  if(axis){
    const a=y-axis[1],b=y-axis[2],q=axis[0]*(x<0?-1:1),
      k=mn(1,mx(0,0.5+mn(a,-b)/40000)),u=aRamp(a,20000)-aRamp(b,20000);
    X-=q*u;Y-=0.82*u;rate=1-0.82*k;shear=q*k}
  voro(X,Y,230,0.8,31);
  const r=vF,d=det(px,8,40),R=r<30?mn(20+10*h2(vI,vJ,32),cellInr(vI,vJ,230,0.8,31)-3):0;
  const edge=1000*mn(dep-0.07,ct-dep);
  if(r<R){
    // In an intact shell keep whole canals clear of the circumferential
    // lamellae. Sample the axis, not the pixel, to accept a canal.
    let keep=true;
    if(shp&&edge<80+40/rate){
      const t=vDy/rate,b=-sdf(shp,(x-vDx-shear*t)/1000,(y-t)/1000);
      keep=mn(b-0.07,ct-b)>0.075}
    if(keep){canalM(x,y,px,vDx,vDy,r,R,shear,rate,d);return}}
  const w=det(px,1.5,5);let E=BMM[0],H=BMM[1];
  if(w){
    const rings=sin(r*TAU/7.5),layers=edge<83?mix(rings,sin(edge*TAU/7.5),sstep(83,33,edge)):rings;
    E=mix(E,1.135+0.085*layers,w);
    H=mix(H,0.095,w);
    // Each lacuna belongs to its own site, keeping it whole across
    // osteon boundaries. Turn the whole cell tangent to
    // the lamella at its centre, including those between complete osteons.
    voro(x,y,24,0.76,1133);
    if(vF<7.5&&h2(vI,vJ,1134)<0.81){
      const dx=vDx,dy=vDy,i=vI,j=vJ,lim=mn(5.4,cellInr(i,j,24,0.76,1133)-0.15);
      voro(X-dx+shear*dy,Y-rate*dy,230,0.8,31);
      let nx=vDx,ny=rate*vDy-shear*nx,room=vF>24+10*h2(vI,vJ,32);
      if(shp&&edge<72){
        const cx=(x-dx)/1000,cy=(y-dy)/1000,b=-sdf(shp,cx,cy);
        if(mn(b-0.07,ct-b)<0.061){
          sdfD(shp,cx,cy,-b);nx=sgX;ny=sgY;
          room=b>0.073&&ct-b>0.006}}
      if(lim>3.1&&room){
        const len=hyp(nx,ny)||1,u=(dx*ny-dy*nx)/len,v=(dx*nx+dy*ny)/len,
          c=aa((1-hyp(u/lim,v/1.95))*1.95,px)*w;
        // (Without the outline of the bone, a lacuna beside its surface is asked whether all of it can be seen.)
        if((c>0||cellTry)&&(shp||edge>12&&!cellTry||px>=CELL_PX||x!==gX||cellAsk(i,j,1133,dx,dy,lim,1.95,ny/len,-nx/len))&&c>0){
          E=mix(E,0.1,c);H=mix(H,nucl(u,v,lim*0.68,1.13,1,0,px,2,0.1),c);
          if(px<1.5&&c>0.5&&nM>0.5)gLab='Osteocyte'}}}}
  oE+=mix(BMF[0],E,d);oH+=mix(BMF[1],H,d);oR+=BMF[2]*(1-d);
}
// What bone() tells marrow() about the bone round it: the bone's outline if it has one, the cortex's thickness (mm), the distance from the cortex at this pixel (um),
// and the trabecular field here with the level below which it is bone.
let mwSh=null;
let mwCt=0;
let mwDc=1e9;
let mwN=1;
let mwTh=-1;

// Marrow: fat cells in a tissue of blood-forming cells. Each patch of a tessellation (78 um) may hold one fat cell: the patch, less a thin margin,
// where it lies within a radius of the patch's centre. Where it meets another fat cell the two are flat against each other; everywhere else it is
// round, and it does not reach into a patch that holds none.
// Where red marrow is plentiful the fat cells are round, of several sizes, and stand apart or touch over a small face, the cells filling the ground
// between them: the radius is no more than a little over the patch's inner radius (MWC times it), and some patches hold no fat cell (MWP: the share
// that do). Where there is little red marrow the fat cells fill their patches, flat against one another, and only the corners between them are left
// to the cells: every patch holds one, MWC is large, and the radius (MWQ, as a share of the patch size) is large.
// The fat cells' insides fill as much of the marrow as they did when every fat cell was a whole patch (95% without red marrow, 36% in the reddest). MWTP: the
// share of patches that gives each share of fat, with the cells at their roundest; MWTU: how far along the way from the roundest cells in every patch
// (0) through MWC rising (to 1) and then MWQ rising (to 2) gives each share of fat beyond that. Both measured.
let MWP=1,MWQ=0.6,MWC=1.3,mwRed=-1;
const MWTU=[0.537,0,0.634,0.1,0.691,0.2,0.724,0.3,0.744,0.4,0.756,0.5,0.769,0.7,0.776,1,0.821,1.1,0.856,1.2,0.884,1.3,0.905,1.4,0.921,1.5,0.932,1.6,0.94,1.7,0.946,1.8,0.951,2],MWTP=[0.208,0.5,0.262,0.6,0.321,0.7,0.387,0.8,0.458,0.9,0.537,1];
function lut(T,v){if(v<=T[0])return T[1];for(let i=0;i<T.length-2;i+=2)if(v<=T[i+2])return mix(T[i+1],T[i+3],(v-T[i])/(T[i+2]-T[i]));return T[T.length-1]}
// Two flat tones, each the stain that lets through the mean light of the detail it stands for (measured at 0.5 and 1 um per pixel): mwF, the whole
// marrow, fat cells and cells together, from far off (MWF: for each tenth of red marrow; E, H, R); mwC, its cellular part alone, once its cells can
// no longer be told apart.
const MWF=[0.047,0.0074,0.0074,0.0548,0.02,0.0154,0.0615,0.0352,0.0254,0.0686,0.0512,0.0357,0.0754,0.0693,0.047,0.0841,0.0871,0.0575,0.0936,0.1055,0.0676,0.1057,0.1274,0.0789,0.1182,0.15,0.0901,0.1329,0.1734,0.1004,0.1493,0.1973,0.1098];
let mwFE=0,mwFH=0,mwFR=0,mwCE=0,mwCH=0,mwCR=0,mwPF=0,mwL=40,mwG=1;
const MWXE=0.048;   // a fat cell and its membrane, as one tone
// Reactive erythroid expansion and the MPNs both displace marrow fat.
// Preserve the same fat-cell sites, and average transmitted light from
// the remaining fat and cellular cords at low power.
function mwExpanded(t,e,h,r){
  const u=lut(MWTU,t);
  MWP=t<0.208?0.5*t/0.208:lut(MWTP,t);
  MWC=1.3+2.7*u;MWQ=u<1?0.6:0.6+0.4*(u-1);
  mwL=46;mwG=1;mwPF=t;
  mwCE=e;mwCH=h;mwCR=r;
  const D=0.85*(mwCE-MWXE)+0.7*mwCH+0.82*mwCR,
    w=-Math.log(1-(1-t)*(1-exp(-D)))/D;
  mwFE=mix(MWXE,mwCE,w);mwFH=w*mwCH;mwFR=w*mwCR
}
function mwSet(red){
  // Changing the cell spacing invalidates the site and trabecular caches.
  if((red>1&&red<4)!==(mwRed>1&&mwRed<4)){mwSI.fill(-1e9);mwBK.fill(-1)}
  mwRed=red;
  if(red>32){aplSet(red-32);return}
  if(red>16){mwExpanded(0.62-0.49*sqrt(red-16),0.254,0.334,0.114);return}
  if(red>6){mpnSet(red-mpnKey);return}
  if(red>4){mmSet(red-4);return}
  if(red>1){amlSet(red-2);return}
  const t=0.95*(1-0.62*red);MWP=lut(MWTP,t);{const u=lut(MWTU,t);MWC=1.3+2.7*u;MWQ=u<1?0.6:0.6+0.4*(u-1)}mwL=31+24*mx(0,red-0.3);mwG=mn(1,0.3+6*red);
  const u=mn(9.999,mx(0,red*10)),k=floor(u)*3,f=u-floor(u);mwFE=mix(MWF[k],MWF[k+3],f);mwFH=mix(MWF[k+1],MWF[k+4],f);mwFR=mix(MWF[k+2],MWF[k+5],f);
  mwCE=0.319;mwCH=0.245+0.088*red;mwCR=0.078+0.043*red;
  // In red marrow the added light of sinus lumens displaces some of the
  // mean stain of the cords. Measured over the same field at 0.5–1 µm.
  if(red>0.3){mwCE-=0.051;mwCH-=0.018;mwFE-=0.024*red;mwFH-=0.009*red}
  // (the share of whole fat cells that, with the cellular part for the rest, lets through the light of the whole marrow; in green)
  const lc=exp(-(0.7*mwCH+0.85*mwCE+0.82*mwCR));mwPF=(exp(-(0.7*mwFH+0.85*mwFE+0.82*mwFR))-lc)/(exp(-0.85*MWXE)-lc)}
// (what has been worked out for a patch, or for a cell, is kept: each is asked for by every pixel of it, and by its neighbours)
const mwRI=new Int32Array(512),mwRJ=new Int32Array(512),mwRK=new Float64Array(512).fill(-1),mwRV=new Float64Array(512);
const mwQI=new Int32Array(1024),mwQJ=new Int32Array(1024),mwQK=new Float64Array(1024).fill(-1),mwQV=new Float64Array(1024);
const mwBI=new Int32Array(1024),mwBJ=new Int32Array(1024),mwBK=new Float64Array(1024).fill(-1),mwBV=new Float64Array(1024);
function mwRad(i,j){ // the radius of the fat cell of patch (i,j), um (far below zero: the patch holds none)
  const k=(i&63)|((j&7)<<6);if(mwRK[k]===mwRed&&mwRI[k]===i&&mwRJ[k]===j)return mwRV[k];
  let R=78*MWQ*(0.78+0.44*h2(i,j,1100)),m=1e9;
  const h0=hi(i,j,36),sx=((h0&65535)/65536-0.5)*0.9,sy=((h0>>>16)/65536-0.5)*0.9;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){if(a===0&&b===0)continue;
    const h=hi(i+a,j+b,36),dx=a+((h&65535)/65536-0.5)*0.9-sx,dy=b+((h>>>16)/65536-0.5)*0.9-sy,d2=dx*dx+dy*dy;if(d2<m)m=d2;
    if(MWP<1&&h2(i+a,j+b,37)>=MWP){const d=sqrt(d2)*39-1.2;if(d<R)R=d}}   // (half way to the centre of a patch without a fat cell)
  {const q=MWC*sqrt(m)*39;if(q<R)R=q}                                    // (the patch's inner radius: half way to the nearest centre)
  if(mwRed>32)R*=aplFat((i+0.5+sx)*78,(j+0.5+sy)*78);
  if(R<12)R=-1e6;                                                        // (too small a space for a fat cell)
  mwRI[k]=i;mwRJ[k]=j;mwRK[k]=mwRed;mwRV[k]=R;return R;
}
// The distance (um) from a point to the nearest fat cell (to the outer face of its membrane). Negative inside one.
function fatRoom(x,y){
  const S=78,J=0.9,qx=x/S,qy=y/S,ix=floor(qx),iy=floor(qy);let best=1e9,bi=0,bj=0,bx=0,by=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){const h=hi(ix+i,iy+j,36),cx=ix+i+0.5+((h&65535)/65536-0.5)*J-qx,cy=iy+j+0.5+((h>>>16)/65536-0.5)*J-qy,d=cx*cx+cy*cy;
    if(d<best){best=d;bi=ix+i;bj=iy+j;bx=cx;by=cy}}
  let m=1e9,vb=1e9;
  for(let j=-2;j<=2;j++)for(let i=-2;i<=2;i++){if(i===0&&j===0)continue;
    const h=hi(bi+i,bj+j,36),cx=bi+i+0.5+((h&65535)/65536-0.5)*J-qx,cy=bj+j+0.5+((h>>>16)/65536-0.5)*J-qy,ex=cx-bx,ey=cy-by,r2=cx*cx+cy*cy,
      d=(r2-best)/(2*sqrt(ex*ex+ey*ey))*S;   // to the edge of the patch on that side
    if(d<vb)vb=d;
    if(d<m&&h2(bi+i,bj+j,37)<MWP){const q0=sqrt(r2)*S-0.9;if(q0-78*MWQ*1.22<m){const q=q0-mwRad(bi+i,bj+j),dn=d>q?d:q;if(dn<m)m=dn}}}
  if(h2(bi,bj,37)<MWP){const q=mwRad(bi,bj)+0.9-sqrt(best)*S,sIn=vb<q?vb:q;if(sIn>0)return -sIn;if(-sIn<m)m=-sIn}
  return m;
}
const MGE=0.34,MGH=0.13;   // the loose ground of cellular marrow, between its cells
// A nucleus (stain n, from nucl; nM: how much of the pixel it covers) over cytoplasm of haematoxylin h. A nucleus that fills its pixels simply hides the
// cytoplasm. One that covers part of a pixel dims it by the light it blocks: nucl gives the stain for that over clear glass, which over stained
// cytoplasm is too little, so there the two are added as light (base: the nucleus's own stain where it covers the pixel; ar: the product of its
// half-axes, since a round edge softened over a pixel gains area, px*px/12 on that product, which is taken off again).
function mwNuc(h,n,fade,px,base,ar){if(px<=1.3||nM>=1||nM<=0)return h>n?h:n;const m=nM*fade*ar/(ar+px*px/12);return -Math.log((1-m)*exp(-0.7*h)+m*exp(-0.7*(h>base?h:base)))/0.7}
// Granulocytic maturation. In a section a shallow indentation, a band and
// linked lobes are useful landmarks. The nuclear outline stays within the
// nuclear envelope, even as the fold turns relative to its neighbours.
function mwGranulocyte(dx,dy,r,a,stage,px,c,fade,h){
  const ca=cos(a),sa=sin(a);
  if(c>0.5&&px<2.5)gLab=stage>=0.61?'Granulocyte':'Myeloid precursor';
  if(stage<0.31||px>=3.5){
    const n=nucl(dx,dy,r,0.875*r,ca,sa,px,1.5,0.55);
    return mwNuc(h,fade*n,fade,px,1.1535,0.875*r*r)}
  const u=(dx*ca+dy*sa)/r,v=(dy*ca-dx*sa)/r,y=v-0.12+0.21*sa*u,
    fine=det(px,0.9,3.5),visible=c>0.5&&px<1.5;
  let d,b,stain;
  if(stage<0.82){
    // Distance to a half circle with rounded ends. As the chromatin
    // condenses the centre of the fold opens into a horseshoe.
    const k=(stage-0.31)/0.51,m=0.39+0.245*k;
    d=y<0?abs(hyp(u,y)-m):hyp(abs(u)-m,y);
    b=0.98-m;stain=1.75+0.46*k;
    if(visible)gLab=k<0.59?'Granulocyte · indented nucleus':'Granulocyte · band form';
  }else{
    // A section may meet two or three lobes linked by finer strands.
    if(stage<0.884){
      const z=v-0.3*ca*u;
      d=mn(hyp(abs(u)-0.50,z*0.81),hyp(mx(0,abs(u)-0.47),z-0.14)+0.34);
    }else{
      const t=(stage-0.942)*4.2;
      d=mn(hyp((u-t)*0.91,v+0.49),hyp(abs(u)-0.51,(v-0.22-t*u)*(1.08+0.16*ca*u)));
      if(v<0.19)d=mn(d,abs(hyp(u,v)-0.53)+0.34)}
    b=0.425;stain=2.34;
    if(visible)gLab='Segmented granulocyte'}
  // Once the lobes are finer than a pixel, resolve the whole nucleus
  // to one oval as in the rest of the cord, without switching positions.
  const rad=mix(1,b,fine)*r,z=mix(hyp(u,v/0.875),d,fine)*r,
    dens=mix(1.5,stain,fine),ves=mix(0.55,0.11,fine),
    n=nucl(z,0,rad,rad,1,0,px,dens,ves);
  return mwNuc(h,fade*n,fade,px,dens*(1-0.42*ves),(0.875-0.32*fine)*r*r);
}
const MWMH=0.25;   // what a fat cell's nucleus adds to its membrane, when it is too small to draw
// Marrow sinusoids wind between cords of developing cells. Measure distance
// from a gently curved zero contour by its local slope. The tangent also
// orients the long endothelial nuclei. The width is in micrometres.
let mwTx=0,mwTy=0;
// Lymphoma may replace a megakaryocyte but spare the fat cell that made room for it. The point where that fat cell is to be drawn whole.
let mkGoneX=NaN,mkGoneY=NaN;
function mwChannel(x,y){
  const u=(0.8*x+0.6*y)/122,v=(0.8*y-0.6*x)/122,i=floor(u),j=floor(v),a=u-i,b=v-j,
    s=a*a*(3-2*a),t=b*b*(3-2*b),l=h2(i,j,1111),r=h2(i+1,j,1111),d=h2(i,j+1,1111),q=h2(i+1,j+1,1111),
    gx=6*a*(1-a)*mix(r-l,q-d,t),gy=6*b*(1-b)*mix(d-l,q-r,s),g=hyp(gx,gy);
  mwTx=(0.8*gy+0.6*gx)/mx(1e-6,g);mwTy=(0.6*gy-0.8*gx)/mx(1e-6,g);
  return 122*abs(mix(mix(l,r,s),mix(d,q,s),t)-0.51)/mx(0.24,g)-8.5;
}
// Tissue that replaces marrow narrows and closes a sinusoid before it reaches it, so that no lumen lies open against it.
// mwFront tells how deep (um) a point lies in that tissue, in the bone mwHost. lead: how far ahead of that the tissue may reach.
let mwFront=null,mwHost=null,mwLead=0;
function mwClose(front,o,lead){mwFront=front;mwHost=o;mwLead=lead}
function mwLumen(x,y){
  const d=mwChannel(x,y);
  return mwFront?d+10*sstep(-80,-14,mwLead+mwFront(x,y,sdf(mwHost.sh,x/1000,y/1000))):d
}
// Where a lesion replaces marrow, a precursor goes or stays whole, by its own centre or by that of the fat cell's patch it lies in (byPatch).
// mwEdge tells how deep a point lies in the lesion, as mwFront does.
let mwEdge=null,mwEdgeHost=null,mwByPatch=false;
const mwGone=new Int8Array(1024);   // for the cells of mwSize. 1: it stays, 2: it is gone, 0: not known yet
function mwLost(k,x,y){
  if(!mwGone[k]){
    if(mwByPatch){voro(x,y,78,0.9,36);x-=vDx;y-=vDy}
    mwGone[k]=mwEdge(x,y,sdf(mwEdgeHost.sh,x/1000,y/1000))>0?2:1
  }
  return mwGone[k]===2
}
// Place a candidate anywhere in each small square. Of two candidates whose
// nuclei would crowd one another, keep the earlier one in a random order. Only the
// neighbours matter, since the exclusion distance is below the grid step. This
// leaves irregular spacing and occasional small gaps, with room for both
// rims of cytoplasm to extend beyond the midpoint and overlap in section.
const MWS=6.8,mwSI=new Int32Array(1024).fill(-1e9),mwSJ=new Int32Array(1024),mwSR=new Float64Array(1024);
// A tile can reach the same candidate from many pixels. Retain its size,
// local sinus and lineage mix, each a function of its centre alone.
const mwSD=new Float64Array(1024),mwSX=new Float64Array(1024),mwSY=new Float64Array(1024),mwMix=new Float64Array(1024);
// Does the whole precursor k of size r lie in marrow, clear of the shell of the bone? sd: how far its centre lies from a sinusoid. In one it is a red
// cell, and on its wall a slender nucleus. R: the radius of the others, with their cytoplasm.
const MWASK=90000;
function mwWhole(k,i,j,dx,dy,r,sd,R){
  return sd<-2.4?cellAsk(i,j,MWASK,dx,dy,mn(3.45,r)+0.4,mn(3.45,r)+0.4,1,0):
    sd<2.4?cellAsk(i,j,MWASK,dx,dy,r+0.4,1.6,mwSX[k],mwSY[k]):cellAsk(i,j,MWASK,dx,dy,R,R,1,0)
}
// How large a round cell can be there, up to 9 um.
function mwRoom(i,j,dx,dy){
  for(let n=1;n<4;n++){const r=10.8-1.8*n;if(cellAsk(i,j,MWASK+n,dx,dy,r,r,1,0))return 0.95*r}
  return 0
}
// Beside a lesion that takes marrow by the patches of its fat cells, a megakaryocyte goes or stays whole with the patch that holds its centre.
// 1: this point is on one that stays, -1: on one that is gone, 0: on none.
function mkSide(x,y,o,front){
  if(mwRed!==o.red)mwSet(o.red);
  voro(x,y,200,0.9,38);
  if(vF>=20||h2(vI,vJ,39)>=0.9||cellInr(vI,vJ,200,0.9,38)<=23)return 0;
  let u=x-vDx,v=y-vDy;const r=vF;
  if(trabN(u,v)<=0.15||fatRoom(u,v)<=3)return 0;
  voro(u,v,78,0.9,36);u-=vDx;v-=vDy;
  return front(u,v,sdf(o.sh,u/1000,v/1000))>0?-1:r<19.1?1:0
}
function mwOffset(f,step){return step===MWS?f:0.22+0.56*f}
function mwSize(i,j,cx,cy,k,step){
  if(mwSI[k]===i&&mwSJ[k]===j)return mwSR[k];
  mwSI[k]=i;mwSJ[k]=j;mwGone[k]=0;
  const rank=hi(i,j,1119),r=2.66+0.88*h2(i,j,1120);
  for(let b=j-1;b<=j+1;b++)for(let a=i-1;a<=i+1;a++){
    if(hi(a,b,1119)>=rank)continue;
    const h=hi(a,b,46),dx=(a+mwOffset((h&65535)/65536,step))*step-cx,dy=(b+mwOffset((h>>>16)/65536,step))*step-cy;
    const limit=(r+2.34+0.88*h2(a,b,1120))*(step===MWS?1:1.24);
    if(dx*dx+dy*dy<limit*limit)return mwSR[k]=0}
  mwSD[k]=mwLumen(cx,cy);mwSX[k]=mwTx;mwSY[k]=mwTy;
  mwMix[k]=0.17+0.62*sstep(0.50,0.85,vnoise(cx/45,cy/45,1112));
  return mwSR[k]=r
}
function marrow(x,y,px,red){
  if(cellTry&&(cellQ.s&-4)===MWASK&&x===gX){cellSeen=true;return}   // (asked only whether there is marrow here: see mwWhole and mwRoom)
  const apl=red>32,scd=red>16&&!apl,mpn=red>6&&red<16,aml=red>1&&red<4,
    mm=red>0.3&&pathOn('myeloma'),al=red>0.3&&pathOn('amyloid'),
    key=mm?4+red:red;
  gLab=apl?APL+'fat in place of blood-forming cells':scd?scdLabel+'erythroid hyperplasia':mpn?mpnTissue:mm?'Myeloma · infiltrated marrow':aml?'Leukemic marrow':red>0.5?'Haematopoietic marrow':'Fatty marrow';
  if(key!==mwRed)mwSet(key);
  const sm=red===0.85&&gPl===0&&pathOn('sm')&&abs(y-858000)<3200?smDepth(x,y):-1e5;
  if(sm> -96&&smAggregate(x,y,px,sm))return;
  if(px>48&&stainMode==='reticulin')oMarker=mpnSilverMean(mpn)*(1-mwPF);
  if(mm&&immuneStain&&px>48)oMarker=mmMeanDAB(true)*(1-mwPF);
  const fE=mwFE,fH=mwFH,fR=mwFR;let MWE=mwCE,MWH=mwCH,MWR=mwCR;
  if(apl&&px>2.5&&px<230){const w=aplCore(x,y);if(w){MWE=mix(MWE,aplRed?0.216:0.187,w);MWH=mix(MWH,aplRed?0.211:0.29,w);MWR=mix(MWR,aplRed?0.106:0.083,w)}}
  if(px>900){oE+=fE;oH+=fH;oR+=fR;return}
  if(px>48){
    // A pixel as wide as a fat cell, or wider, shows no shape: only more fat or less. Each pixel is given one tone or the other, as often as the marrow
    // has it, and the difference from the whole marrow is shrunk by as much as it is in the high-power picture reduced (measured), through the light
    // it lets pass (in green), since light adds and stain does not. So the marrow keeps its mottle until it is far too fine to see, and its colour.
    const f=h2(floor(x/px),floor(y/px),37)<(apl?aplShare(x,y,px):mwPF),a=MWB(px),E=f?MWXE:MWE,H=f?0:MWH,R=f?0:MWR,
      D=0.85*(E-fE)+0.7*(H-fH)+0.82*(R-fR),s=abs(D)<1e-4?a:-Math.log(1-a*(1-exp(-D)))/D;
    oE+=fE+s*(E-fE);oH+=fH+s*(H-fH);oR+=fR+s*(R-fR);return}
  voroB(x,y,78,0.9,36);const isFat=h2(vI,vJ,37)<MWP,b=vB,fI=vI,fJ=vJ,fDx=vDx,fDy=vDy,fF=vF;
  // sF: um inside the membrane of the fat cell here (negative outside it). co: how much of the pixel is fat cell, membrane included; ci: how much is
  // inside a membrane. Both count the fat cell of this patch and the one across the nearest border, which is flat against it there.
  // (An edge is softened over a pixel's width, but over no more than 16 um: softened further, a cell as small as the pixel would spread. A round
  // edge softened so gains a little area, which is taken off its radius first.)
  let sF=-1e9,ci=0,co=0,slant=1;const pw=px<16?px:16,pa=pw*pw/24;
  if(isFat){const r=mwRad(fI,fJ),q=r-fF-pa/(r>12?r:12);sF=b-0.9<q?b-0.9:q;ci=aa(sF,pw);co=aa(b<q+0.9?b:q+0.9,pw);
    if(apl&&b-0.9<q)slant=mx(0.3,abs(fDx*vNx+fDy*vNy)/fF)}   // (the nucleus of a fat cell keeps its length where it lies against a slanting side)
  if(b<pw*0.5+1&&h2(vNI,vNJ,37)<MWP){const D=b+fDx*vNx+fDy*vNy,r=mwRad(vNI,vNJ),q=r-pa/(r>12?r:12)-hyp(fDx-2*D*vNx,fDy-2*D*vNy);   // (the centre across the border is this patch's own, mirrored in it)
    ci+=aa(-b-0.9<q?-b-0.9:q,pw);co+=aa(-b<q+0.9?-b:q+0.9,pw);if(co>1)co=1;if(ci>co)ci=co}
  // A megakaryocyte is whole wherever its own centre lies in cellular marrow, clear of bone and its shell: the fat cells around it give way, and no
  // other cell overlaps it.
  let mk=false,mDx=0,mDy=0,group=null;
  if(mpn&&px<32){
    group=mpnCluster(x,y);
    if(group&&mpnProfile(group,x,y,px))return
  }else if(px<8&&!apl&&(x!==mkGoneX||y!==mkGoneY)){voro(x,y,200,0.9,38);const hm=h2(vI,vJ,39);
    if(hm<(aml||mm?0.12:0.9)&&vF<34&&cellInr(vI,vJ,200,0.9,38)>23){mDx=vDx;mDy=vDy;const r=vF,cx=x-mDx,cy=y-mDy;
      if(fatRoom(cx,cy)>3&&trabN(cx,cy)>(boneMode>0?mx(0.15,mwTh+0.065):0.15)&&(mwDc>45&&!cellTry||x!==gX||cellAsk(vI,vJ,38,mDx,mDy,19,19,1,0))){mk=true;
        if(r<21){gLab='Megakaryocyte';const c=aa(19-r,px);
          const a=hm*90,d1=hyp(mDx-5*cos(a),mDy-5*sin(a)),d2=hyp(mDx+4*cos(a+1),mDy+4*sin(a+1)),d3=hyp(mDx-3*cos(a+2.4),mDy+5*sin(a+2.4)),d4=hyp(mDx+1,mDy-1);
          const dm=mn(mn(d1,d2),mn(d3,d4));
          if(stainMode==='cd61')oMarker=c*0.86*aa(dm-5.2,px);
          oE+=mix(mix(MGE,0.03,ci),0.62*(0.94+0.12*vnoise(x/2.2,y/2.2,41))+0.3*line(19-r,0.5,px),c);oH+=c*2.1*aa(5.2-dm,px)*(0.75+0.5*vnoise(x*0.9,y*0.9,40))+MGH*(1-ci)*(1-c);return}}}}
  let E=0.03,H=0,R=0,cE=0,cH=0,cR=0,sinus=0;
  if(ci>0&&px<4){const ang=h2(fI,fJ,12)*TAU,da=abs(wrapA(atan2(fDy,fDx)-ang));H=1.9*aa((1-hyp((sF-1)/1.5,da*fF/(6.5*slant)))*1.5,px)*det(px,2,4)}   // the fat cell's own nucleus, flattened against its rim
  if(mm&&co<1){
    const e=oE,h=oH,r=oR,room=(isFat||b<19)?0:1e9;
    mmPlasmaField(x,y,px,room,true,null,mk,mDx,mDy);
    cE=oE-e;cH=oH-h;cR=oR-r;oE=e;oH=h;oR=r;
    if(immuneStain)oMarker*=1-co;
  }else if(co<1){
    // cellular marrow
    cE=apl?APLG:MGE;cH=apl?0.055:MGH;   // the loose ground between the cells
    if(px<7.5){
      // Choose the lineage at the centre, so the sinus never cuts a
      // nucleus in two. A minority of the cords are rich in erythroblasts;
      // granulocytic profiles predominate elsewhere. Free red cells are in
      // the thin-walled channels. These are profiles, not a differential.
      const active=red>0.3;
      if(active){const d=mwLumen(x,y),w=aa(-d,px);sinus=w;
        cE=mix(cE,0.09,w)+0.17*line(abs(d),0.65,px);
        cH*=1-0.94*w;if(d<0&&px<4)gLab='Marrow sinusoid'}
      // Draw full profiles, including rims from adjoining squares. The
      // whole-cell clearance tests below use the very same centre at every
      // pixel, including when it has come from a different tile.
      let best=0,isle=0;
      const rough=px>=2?0:0.28*speck(x*0.4,y*0.4)*det(px,0.5,2);
      const step=aml?9.9:MWS,reach=(aml?8.1:6.33)+px*0.55,x1=floor((x+reach)/step),y1=floor((y+reach)/step);
      for(let sJ=floor((y-reach)/step);sJ<=y1;sJ++)for(let sI=floor((x-reach)/step);sI<=x1;sI++){
        const h=hi(sI,sJ,46),cx=(sI+mwOffset((h&65535)/65536,step))*step,cy=(sJ+mwOffset((h>>>16)/65536,step))*step,
          sDx=x-cx,sDy=y-cy,d2=sDx*sDx+sDy*sDy;
        if(d2>reach*reach)continue;
        const k=(sI&127)|((sJ&7)<<7),span=mwSize(sI,sJ,cx,cy,k,step);
        // (Where the blood of a sinusoid flows on into the lesion, that draws the same red cells.)
        if(!span||mwEdge&&step===MWS&&mwLost(k,cx,cy)&&!(mwEdgeHost.flow&&mwSD[k]< -2.7))continue;
        const t=h2(sI,sJ,47),t2=h2(sI,sJ,48);
        let room=1e9,fade=1;
        if(isFat||b<16){if(mwQK[k]===mwRed&&mwQI[k]===sI&&mwQJ[k]===sJ)room=mwQV[k];else{room=fatRoom(cx,cy);mwQI[k]=sI;mwQJ[k]=sJ;mwQK[k]=mwRed;mwQV[k]=room}}
        if(group)room=mn(room,mpnClear(group,cx,cy));
        if(mk)room=mn(room,hyp(mDx-sDx,mDy-sDy)-20);
        if(mwN<mwTh+0.05){let d;                           // trabeculae and the osteoblasts along them (kept for the cell, like its room among the fat cells)
          if(mwBK[k]===mwTh&&mwBI[k]===sI&&mwBJ[k]===sJ)d=mwBV[k];else{d=trabD(cx,cy,mwTh,trabN(cx,cy));mwBI[k]=sI;mwBJ[k]=sJ;mwBK[k]=mwTh;mwBV[k]=d}
          room=mn(room,d-(d<17?liningWidth(cx,cy):0))}
        if(ocNear)room=mn(room,ocClear(cx,cy));
        if(cellEdge&&!cellAsk(sI,sJ,46,sDx,sDy,span+1.8,span+1.8,1,0))continue;   // (beside tissue that has replaced some of it)
        if(mwDc<16){if(mwSh)room=mn(room,(-sdf(mwSh,cx/1000,cy/1000)-mwCt)*1000);     // the inner face of the cortex
          else if(px>=CELL_PX||x!==gX)fade=sstep(1.5,8,mwDc);                          // (where the bone's outline is not to hand, the cells fade out towards it)
          else if(!mwWhole(k,sI,sJ,sDx,sDy,span,active?mwSD[k]:1e9,aml&&t<0.69?2.26*span:span+2.2))continue}   // (and from near each is whole or absent)
        const sd=active?mwSD[k]:1e9;
        if(sd<2.4){
          if(sd>=-2.4&&t<0.71&&room>4.2&&span>2.8){
            const rn=span,hn=nucl(sDx,sDy,rn,1.23,mwSX[k],mwSY[k],px,1.88,0.24);
            cH+=hn*fade;if(nM>0.5&&px<2.5&&nM+1>best){best=nM+1;gLab='Sinusoidal endothelium'}}
          else if(sd<-2.7&&t<0.83){
            const r=mn(3.45,span);
            if(room>r+0.4){cR+=1.48*fade*redFree(sDx,sDy,px,r,hi(sI,sJ,49));cH*=1-redSection.mask*fade;
              if(redSection.mask>0.5&&px<4&&redSection.mask>best){best=redSection.mask;gLab='Marrow sinusoid'}}}}
        else if(apl&&!((isle=aplIsle(cx,cy))>0&&aplRed&&t<0.93)){
          const old=gLab,c=aplCell(x,y,px,sDx,sDy,span,t,t2,mn(room,sd),isle,sI,sJ,fade);
          cE+=aplE;cH+=aplH;
          if(c>0.5&&px<2.5&&c+nM>best)best=c+nM;else gLab=old
        }
        else if(t<0.13&&!active){const r=mn(3.3,span);if(room>r+0.4){cR+=1.4*fade*redFree(sDx,sDy,px,r,hi(sI,sJ,49));cH*=1-redSection.mask*fade}}
        else if(aml&&t<0.69){
          const r=1.35*span;
          if(room>1.67*r+0.3&&sd>r){
            const c=amlBlast(sDx,sDy,r,px,sI,sJ,fade);
            if(c){
              cH+=amlH-MGH*c;cE+=amlE-MGE*c;
              if(c>0.5&&px<2.5&&c+nM>best){best=c+nM;gLab=amlRod>0.45?'Auer rod':'Myeloblast'}}}}
        else if(al&&sd>4.8&&room>5.82&&t<0.94&&alClone(sI,sJ,cx,cy)){
          const c=alProfile(sDx,sDy,px,t2*TAU,span,fade,sI,sJ);
          if(c){
            cE+=mmE-MGE*c;cH+=mmH-MGH*c;
            if(c>0.5&&px<2.5&&c+nM>best){best=c+nM;gLab='AL · plasma cell'}
          }
        }
        else if(mpn&&mpnMode==='pmf'&&mpnReplaced(sI,sJ,cx,cy))continue;
        else if(t<0.94){
          // A little ellipticity, a softly uneven edge and independently
          // stained rims. Where two profiles meet, prefer the label of the
          // nucleus under the pointer over the other cell's cytoplasm.
          const tilt=hi(sI,sJ,1121),p=(tilt&65535)/327680-0.1,q=(tilt>>>16)/327680-0.1,
            dist=sqrt(d2+(sDx*sDx-sDy*sDy)*p+2*sDx*sDy*q)+rough;
          if(t<(apl?1:aml?0.706+0.074*mwMix[k]:scd?0.44+0.55*mwMix[k]:mpn?mpnErythroid(mwMix[k]):active?mwMix[k]:0.5)){
            // Among the erythroblasts, larger open nuclei and basophilic rims
            // give way to small pyknotic nuclei in haemoglobinised cytoplasm.
            const early=active&&t2>0.74&&span>2.85,late=active&&t2<0.32,
              rn=early?span+0.05:late?1.93+0.15*(span-3):span-0.31,
              rc=rn+(early?1.47:late?1.62:1.1);
            if(room>rc+0.76&&dist<rc+0.5*px+0.12){
              const c=aa(rc-dist,px+0.24)*fade,dens=early?1.91:late?3.22:2.5,ves=early?0.49:0,
                a=late?h2(sI,sJ,1118)*TAU:0,dx=late?0.46*cos(a):0,dy=late?0.46*sin(a):0,
                n=nucl(sDx-dx,sDy-dy,rn,rn,1,0,px,dens,ves);
              cE+=((early?0.31:late?0.61:0.46)-MGE)*c;
              if(late)cR+=0.1*c;
              cH+=mwNuc(mix(MGH,early?0.59:late?0.09:0.36,c),fade*n,fade,px,dens*(1-0.42*ves),rn*rn)-MGH;
              if(c>0.5&&px<2.5&&c+nM>best){
                best=c+nM;gLab=early&&px<1.5?'Early erythroid precursor':late&&px<1.5?'Late erythroid precursor':'Erythroid precursor';
                if(scd)gLab=scdLabel+gLab.toLowerCase();
                else if(apl)gLab=APL+'residual island of erythroid precursors'}}}
          else{const r=span,rc=r+(active?1.86-0.66*t2:1.7);
            if(room>rc+0.76&&dist<rc+0.5*px+0.12){
              const c=aa(rc-dist,px+0.24)*fade,a=(active?h2(sI,sJ,1118):t2)*TAU;
              cE+=((active?0.60+0.18*speck(x*1.8,y*1.8)*det(px,0.35,1.5):0.62*(0.92+0.16*vnoise(x/1.4,y/1.4,49)*det(px,0.5,2)))-MGE)*c;
              const old=gLab;
              cH+=mwGranulocyte(sDx,sDy,r,a,active?t2:0,px,c,fade,mix(MGH,0.1,c))-MGH;
              if(mpn&&mpnMode==='cml'&&t>0.888&&t2>0.28){
                const gran=det(px,0.4,2.3)*speck(x*2.3,y*2.3);
                cR+=c*(1-nM)*(0.45+0.34*gran);
                cE+=c*(1-nM)*(0.35+0.31*gran);
                gLab='Eosinophilic granulocyte'
              }
              if(c>0.5&&px<2.5&&c+nM>best)best=c+nM;else gLab=old}}
        }
        // A few mature lymphocytes and occasional plasma cells between
        // precursors. Leave the sinus and the adipocyte rims clear, just as
        // for erythroblasts. The plasma cell's hof displaces stromal eosin.
        else if(active&&sd>4&&room>4.6&&d2<49){
          const old=gLab;
          if(sm> -205&&t<0.966&&sd>5.3&&room>5.78&&span>3.12&&smDepth(cx,cy)> -153){
            const c=aa(5.1-sqrt(d2),px)*fade;
            cH+=smSolitary(x,y,px,sDx,sDy,span,c)-MGH*c;
            cE+=0.04*c;
            if(c>0.5&&px<2.5&&c+nM>best){best=c+nM;gLab=SM_LABEL+'scattered mast cell'}
          }else if(t>0.987&&sd>5&&room>5.6&&span>3.12){
            const e=oE;gLab='';
            cH+=fade*plasmaCell(sDx,sDy,px,1,4.82,t2*TAU,fade,sI,sJ);
            cE+=(oE-e)*fade;oE=e;
            if(gLab==='Plasma cell'&&px<2.5&&1+nM>best)best=1+nM;else gLab=old
          }else{
            const rn=span*0.89,c=aa(rn+0.6-sqrt(d2),px)*fade;
            cE-=0.13*c;
            cH+=nucl(sDx,sDy,rn,rn,1,0,px,2.47,0.09)*fade+0.11*c;
            if(c>0.5&&px<2.5&&c+nM>best){best=c+nM;gLab='Small lymphocyte'}}}
      }
      // Account for the light transmitted by fine chromatin once the
      // nucleus is represented by its mean stain.
      if(aml)cH*=1-0.061*sstep(1,1.5,px);
      if(mpn||scd)cH*=1-0.074*sstep(0.35,2.5,px);
      const w=aml?det(px,1,6):det(px,2.5,7.5);cH=mix(MWH,cH,w);cR=mix(MWR,cR,w);cE=mix(MWE,cE,w);
      if(apl&&nodeStain)oMarker*=w;
    }else{cH=MWH;cR=MWR;cE=MWE}
    if(apl&&immuneStain&&px>2.5)oMarker+=aplDAB(x,y)*(1-co)*(1-det(px,2.5,7.5));
    if(mpn&&mpnMode==='pmf'){
      const f=mpnCollagen(x,y,px)*(1-sinus*det(px,3,7.5));
      cE+=f;cH+=0.11*f+mpnSpindles(x,y,px,group)
    }
  }
  // The pixel's share of fat cell (ci), of its membrane (which carries the nucleus once that cannot be seen) and of cellular marrow. Light adds, stain
  // does not: a pixel that is part fat cell lets through more light than its share of the others' stain would, so their stain counts for less (k: by
  // as much as gives the pixel its light, in green).
  {const cm=co-ci,cc=1-co,mH=MWMH*(1-det(px,2,4));let k=1;
    if(co>0&&ci<1){const dm=0.5695+0.7*mH,dc=0.85*cE+0.7*cH+0.82*cR-0.0255,den=cm*dm+cc*dc;if(den>1e-5)k=-Math.log(ci+cm*exp(-dm)+cc*exp(-dc))/den}
    E=0.03+k*(cm*0.67+cc*(cE-0.03));H=H*ci+k*(cm*mH+cc*cH);R=k*cc*cR}
  // From 14 um per pixel the edges of the fat cells are softened, and what is left of the difference between this point and the whole marrow is
  // taken through the light it lets pass, as above.
  if(px>14){const a=MWA(px),D=0.85*(E-fE)+0.7*(H-fH)+0.82*(R-fR),s=abs(D)<1e-4?a:-Math.log(1-a*(1-exp(-D)))/D;
    E=fE+s*(E-fE);H=fH+s*(H-fH);R=fR+s*(R-fR)}
  if(stainMode==='reticulin')oMarker=(1-co)*mpnFibers(x,y,px,mpn,H);
  oE+=E;oH+=H;oR+=R;
  if(mpn){
    if(group&&group.cover)mpnBlend(group);
    if(gLab!==mpnTissue&&gLab!==mpnCell)gLab=mpnLabel+gLab
  }
}
function MWA(px){const t=(px-12)/44;return 1/sqrt(1+t*t)}   // how much of the difference is left at this pixel size, while the fat cells still have a shape
function MWB(px){const t=(px-8)/mwL;return mwG*sstep(900,500,px)/sqrt(1+t*t)}   // ...and once they have none (it goes faster in fatty marrow, whose fat cells are packed evenly, than in red,
// and marrow that is all fat has little of it; mwL, mwG: measured)
const OBE=0.46,OBH=0.155;   // mean stain of flattened lining cells and patches of cuboidal osteoblasts
function trabA(x,y){return vnoise(x/820,y/820,30)-0.5+0.3*(vnoise(x/330,y/330,30)-0.5)}
function trabN(x,y){return abs(trabA(x,y))}
// Convert the trabecular field to depth by its local slope. Keep the
// outward normal for matrix lacunae and the lining on the surface.
let tbX=0,tbY=0;
function trabD(x,y,a0,n){
  const a=trabA(x+3,y)-trabA(x-3,y),b=trabA(x,y+3)-trabA(x,y-3),l=mx(6e-7,hyp(a,b));
  tbX=a/l;tbY=b/l;
  return (n-a0)*6/l;
}
// Lamellae in a trabecula follow its surfaces. Reserve osteons and
// Haversian canals for compact bone. A lacuna fits inside its own site,
// aligned with the lamellae at its centre, clear of both free surfaces.
function trabMatrix(x,y,px,n,a0){
  const w=det(px,1.5,5),ask=(obEdge||cellTry)&&px<CELL_PX&&x===gX;let E=1.08,H=0.112;
  obEdge=false;
  if(w){
    E=mix(E,1.12+0.06*sin(n*TAU/0.0069),w);H=mix(H,0.1,w);
    voro(x,y,24,0.76,1113);
    if(vF<7.5&&h2(vI,vJ,1114)<0.85){
      const cx=x-vDx,cy=y-vDy,lim=mn(5.4,cellInr(vI,vJ,24,0.76,1113)-0.15);
      if(lim>3.1&&trabD(cx,cy,a0,trabN(cx,cy))< -3&&(!ocNear||ocClear(cx,cy)>lim)){
        const u=vDx*tbY-vDy*tbX,v=vDx*tbX+vDy*tbY;let c=aa((1-hyp(u/lim,v/1.93))*1.93,px)*w;
        if(ask&&(c>0||cellTry)&&!cellAsk(vI,vJ,1113,vDx,vDy,lim,1.93,tbY,-tbX))c=0;
        E=mix(E,0.1,c);H=mix(H,nucl(u,v,lim*0.68,1.13,1,0,px,2,0.1),c);
        if(c>0.5&&nM>0.5)gLab='Osteocyte'}}}
  oE+=E;oH+=H;
}
// Most of the endosteum is inconspicuous. Small groups of plump cells
// occur along active surfaces. Measure their depth normal to the edge.
const OBW=4.05;
// A lesion that leaves a point near its front to the bone says so (obLeave): there each cell of the bone and of its lining is whole or absent. So
// are the osteocytes at the root of a trabecula, beside the shell.
let obEdge=false;
function obLeave(n,px){if(n>0.06&&n<0.13&&px<CELL_PX)obEdge=true;return false}
function liningWidth(x,y){return 2.55+7.95*sstep(0.65,0.75,vnoise(x/156,y/156,1115))}
function trabLine(x,y,px,d,w){
  const f=(w-2.55)/7.95,a=abs(tbX),b=abs(tbY),side=a>b,u=side?y:x,
    pitch=8.6,k=floor(u/pitch),z=h2(k,side?1:0,1116),
    arc=(u-(k+0.5+(z-0.5)*0.13)*pitch)/mx(a,b),base=d-w*(0.5+0.1*(z-0.5)),
    density=sstep(z-0.065,z+0.065,0.22+0.82*f)*(ocNear?sstep(0,3.5,ocClear(x,y)):1),ask=(obEdge||cellTry)&&px<CELL_PX&&x===gX;
  let hn=density*nucl(arc,base,3.6-0.75*f,0.83+2.12*f,1,0,px,1.95,0.29);
  obEdge=false;
  if(ask&&(hn>0||cellTry)){
    const t=(side?tbX:tbY)<0?-1:1,p=side?-t*tbY:t*tbY,q=side?t*tbX:-t*tbX,l=trabA(x,y)<0?-base:base;   // (p,q: along the surface)
    if(!cellAsk(k,side?1:0,1116,arc*p+l*tbX,arc*q+l*tbY,3.6-0.75*f,0.83+2.12*f,p,q,true))hn=0
  }
  gLab=f>0.48?'Osteoblasts':'Bone lining cells';
  oE+=0.42+0.1*f;
  oH+=mix(0.06+0.32*f,hn,det(px,1.25,4));
}
// A rare large cell sits astride the surface, its ruffled basal edge
// hollowing a shallow bay in the underlying lamellae. Anchor it to an
// 80 µm square that includes the entire cell and its clearance halo.
let ocNear=0,ocX=0,ocY=0,ocNX=0,ocNY=0;
function ocClear(x,y){
  const dx=x-ocX,dy=y-ocY;
  if(ocNear===2)return (hyp((dx*ocNY-dy*ocNX)/22,(dx*ocNX+dy*ocNY)/14)-1)*14;
  return (hyp((dx*ocNY-dy*ocNX)/17,(dx*ocNX+dy*ocNY)/11)-1)*11
}
function osteoclast(x,y,px,a0,shp,ct,dep,red){
  const i=floor(x/80),j=floor(y/80),h=hi(i,j,1117),cx=(i+0.5+((h&65535)/65536-0.5)*0.29)*80,cy=(j+0.5+((h>>>16)/65536-0.5)*0.29)*80;
  const dx=x-cx,dy=y-cy;
  if(dx*dx+dy*dy>27*27)return false;
  const v=trabA(cx,cy);
  // In the metabolic cases the thickness also varies along a single
  // trabecula. Choose the entire cell using its centre's threshold.
  if(boneMode){
    a0=0.07*densityScale(cx,cy,1);
    if(a0<0.02)return false;
    if(boneMode>0)return marbleClast(x,y,px,shp,ct,dep,red,cx,cy,v,a0)
  }
  if(abs(v)<a0||abs(v)>a0+0.025)return false;
  const d=trabD(cx,cy,a0,abs(v));
  if(d<3.5||d>8.5)return false;
  const nx=v>0?tbX:-tbX,ny=v>0?tbY:-tbY;
  if(trabN(cx-10*nx,cy-10*ny)>=a0)return false;
  if(shp?-sdf(shp,cx/1000,cy/1000)-ct<0.025:dep-ct<0.025)return false;
  if(red!==mwRed)mwSet(red);
  if(fatRoom(cx,cy)<15)return false;
  ocNear=1;ocX=cx;ocY=cy;ocNX=nx;ocNY=ny;
  const u=dx*ny-dy*nx,b=dx*nx+dy*ny,q=hyp(u/17,b/11);
  if(q>1.055)return false;
  gLab='Osteoclast';
  const m=aa((1-q)*11,px),w=det(px,1.5,5);
  let hn=0;
  for(let k=0;k<5;k++)hn=mx(hn,nucl(u-(k-2)*5.25,b-1.25-(k%2?2.35:-2.35),2.55,2.8,1,0,px,1.85,0.45));
  const bas=sstep(-5,-8,b);
  oE+=mix(0.21,0.78+w*(0.16*speck(x*0.52,y*0.52)+bas*0.19*cos(u*5.3)),m);
  oH+=0.09+m*mix(0.23,hn,w);return true;
}
function bone(x,y,px,dep,ct,red,tr,shp){ // tr: how much spongy bone the marrow space holds (1, or less in the shaft of a long bone); shp: the bone's outline, where it has one
  if(boneMode&&dep>=0.07&&ct<=5)return densityBone(x,y,px,dep,ct,red,tr===undefined?1:tr,shp);
  boneSection(x,y,px,dep,ct,red,tr,shp)
}
function boneSection(x,y,px,dep,ct,red,tr,shp,spongiosa){
  if(dep<0.07){
    gLab='Periosteum';
    // A thin, more cellular inner layer on the deep side of the fibres.
    const f=shp?sstep(0.048,0.061,dep):0,h0=oH;
    fibro(x,y,px,0.75-0.17*f,29);
    if(f){
      let h=0;
      if(px<5){
        voro(x,y,14,0.65,1135);
        if(vF<6&&h2(vI,vJ,1136)<0.75){
          const cx=(x-vDx)/1000,cy=(y-vDy)/1000,b=-sdf(shp,cx,cy);
          if(b>0.054&&b<0.067){
            sdfD(shp,cx,cy,-b);const len=hyp(sgX,sgY)||1;
            h=nucl(vDx,vDy,4.3,1.45,sgY/len,-sgX/len,px,1.88,0.2)}}}
      oH=mix(oH,h0,f)+mix(0.063*f,h,det(px,1.5,5))}
    return}
  if(pathOn('myeloma')&&gPl===0&&mmLysis(x,y,px,dep,ct,shp))return;
  if(dep<ct){
    // The endosteum lines the marrow cavity as well as the trabeculae.
    // Give its flat cells the last 2.55 µm of the shell. Leave the roots
    // of trabeculae continuous with the cortex.
    if(shp&&px<4&&ct-dep<0.00255&&trabN(x,y)>0.07*(tr===undefined?1:tr)){
      sdfD(shp,x/1000,y/1000,-dep);tbX=sgX;tbY=sgY;ocNear=0;
      trabLine(x,y,px,1000*(ct-dep),2.55);return}
    gLab='Cortical bone';boneM(x,y,px,dep,ct,shp);return}
  // Trabecular bone in marrow: the trabeculae are where the field n is under a threshold. sh is how much of this pixel's stain is bone's.
  // At high power a trabecula has a sharp edge. From lower power a pixel is wider than that edge, and then wider than the trabecula: it holds bone
  // and marrow in some proportion c. That is found by taking the field to change steadily across the pixel, by as much as it does from one side of
  // the pixel to the other (dl is the half of that). A trabecula thinner than a pixel so fades into a paler, broader band instead of breaking into
  // dots or vanishing, where trabeculae crowd the bone is darker, and a patch of bone keeps its own share of bone, and so its colour, at every level.
  // Only when a pixel is as wide as the pattern itself does the share become the same everywhere (0.2 for each unit of k).
  // The lining cells are drawn individually below 4 µm per pixel. Above that the band
  // takes the share ob of the pixel that it covers and the tone its cells average to (OBE, OBH; measured), so the bone does not lose it.
  // Overt PMF thickens the existing cancellous network. Use the new
  // surface for lining cells and for whole-cell clearance in the marrow.
  if(mpnMode&&red>0.3)red+=mpnKey;
  // Give reactive marrow its own fat-cell cache key. Leave yellow
  // marrow and the shape and thickness of trabeculae unchanged.
  if(red>0.3&&pathOn('scd'))red+=16;
  else if(red>0.3&&pathOn('aplastic'))red+=32;
  const k=(tr===undefined?1:tr)*(red>6&&mpnMode==='pmf'?1.48:1),n=trabN(x,y),a0=0.07*k;let sh,c=0,ob=0,dB=1e9;   // (dB: um outside the nearest trabecula, where that is near enough to matter)
  ocNear=0;
  // Use a distinct key for the AML variant of each marrow mix so
  // the same choice applies to the lining cells and marrow spaces.
  if(pathOn('aml'))red+=2;
  if(px<5&&(spongiosa||!boneMode&&k===1)&&abs(n-a0)<0.085&&osteoclast(x,y,px,a0,shp,ct,dep,red))return;
  if(px<=7.5){sh=c=sstep(a0,boneMode?a0-mn(a0,mx(0.0012,0.0016*px)):(0.07-mx(0.0012,0.0016*px))*k,n);   // (the edge of a trabecula is sharp at high power)
    if(n>a0-0.012&&n<a0+0.03){dB=trabD(x,y,a0,n);if(px>=4)ob=bandC(dB,0,liningWidth(x,y),px)}}   // (0.03: the field never changes fast enough for the row to reach further)
  else{const w=0.064*k;
    if(n<w+0.014+0.0014*px){const h=px*0.5,g=0.48*hyp(trabA(x+h,y)-trabA(x-h,y),trabA(x,y+h)-trabA(x,y-h)),dl=mx(0.006*k,g),d2=dl*dl,   // (further than that from a trabecula, a pixel holds none of it)
        f=1+1.75*d2+2.6*d2*d2,far=sstep(0.5,0.3,dl)*sstep(1100,600,px),do_=mx(0.0027,g);   // (f: the field has fewer values far from zero than near it)
      c=(mn(n+dl,w)-mx(n-dl,-w))*f/(2*dl);c=c<0?0:c>1?1:c;c=mix(0.2*k,c,far);
      const wb=mix(OBW*g/(0.48*px),0.0031,sstep(24,64,px));   // (the row's width in the field, here; from far off, where the field no longer changes evenly across a pixel, what it comes to on average)
      ob=(mx(0,mn(n+do_,a0+wb)-mx(n-do_,a0))+mx(0,mn(n+do_,-a0)-mx(n-do_,-a0-wb)))*f/(2*do_);ob=mix(0.0098,ob>1-c?1-c:ob,far)}
    // Light adds, stain does not: a pixel half bone and half marrow lets through the mean of their light, which is more than a pixel of half their
    // stain would. The share of stain that gives that light, in green, where the two differ most (D: how much more of it bone absorbs than marrow):
    const D=red>32?0.88:red>6?0.41:red>1?0.78-0.31*sqrt(red-2):0.911-0.255*red-0.05*red*red;sh=c<=0?0:c>=1?1:-Math.log(1-c*(1-exp(-D)))/D}
  if(sh>=0.999){gLab='Trabecular bone';if(dep-ct<0.012)obEdge=true;trabMatrix(x,y,px,n,a0);return}
  mwSh=shp||null;mwCt=ct;mwDc=(dep-ct)*1000;mwN=n;mwTh=a0;
  if(sh>0.001||ob>0.001){const e0=oE,h0=oH,r0=oR;marrow(x,y,px,red);if(stainMode==='reticulin'||stainMode==='cd61'||stainMode==='tryptase'||stainMode==='cd25')oMarker*=1-sh;let me=oE-e0,mh=oH-h0,mr=oR-r0,lab=gLab;
    if(ob>0.001){const q=mn(1,ob/(1-c));me=mix(me,OBE,q);mh=mix(mh,OBH,q);mr*=1-q;if(q>0.5)lab='Endosteum'}
    if(sh>0.001){oE=e0;oH=h0;oR=r0;trabMatrix(x,y,px,n,a0);oE=e0+mix(me,oE-e0,sh);oH=h0+mix(mh,oH-h0,sh);oR=r0+mix(mr,oR-r0,sh);gLab=sh>0.5?'Trabecular bone':lab}
    else{oE=e0+me;oH=h0+mh;oR=r0+mr;gLab=lab}
    return}
  if(dB<10.5&&px<4){const z=liningWidth(x,y);if(dB<z){trabLine(x,y,px,dB,z);return}}
  marrow(x,y,px,red);
}
const CLE0=0.216,CLE1=0.208,CLH0=0.301,CLH1=0.123;   // what a chondrocyte and its nucleus come to, spread over their lacuna (E, H; under the perichondrium, and deep; measured)
// The pinna and epiglottis have closely spaced lacunae. On H&E the
// branching fibres are faint against the interterritorial matrix.
function elasticCartilage(x,y,px,d){cartilage(x,y,px,-d*1000,true)}
function cartilage(x,y,px,dep,elastic){ // dep = um below the perichondrium
  gLab=elastic?'Elastic cartilage':'Hyaline cartilage';
  let pw=0,pe=0,ph=0; // perichondrium: the surrounding collagen condenses and then merges into the matrix instead of stopping at a line
  if(dep<72){pw=1-sstep(30,72,dep);const e0=oE,h0=oH;fibro(x,y,px,mix(0.5,0.76,sstep(-5,26,dep)),57);pe=oE-e0;ph=oH-h0;oE=e0;oH=h0;
    if(pw>0.5)gLab='Perichondrium';if(pw>=1){oE+=pe;oH+=ph;return}}
  const zone=sstep(60,300,dep);let E=0.2+0.1*(1-zone),H=0.34+0.12*zone;
  if(elastic){
    E+=0.13*zone;H-=0.09*zone;
    if(px<5){
      const a=abs(vnoise(x/17,y/17,93)-0.5),b=abs(vnoise(x/11,y/11,94)-0.5);
      E+=0.17*(sstep(0.075,0.015,mn(a,b))-0.30)*zone*det(px,0.7,5)}}
  if(px<30){const d=det(px,6,30);voro(x,y,elastic?30:36,elastic?0.67:0.85,58);
    // In the denser elastic cartilage keep whole lacunae in the available
    // space, and reserve isogenous pairs for sites that can hold both.
    const room=elastic?cellInr(vI,vJ,30,0.67,58):20,
      h=h2(vI,vJ,59),pair=zone>0.4&&(elastic?h<0.52&&room>11.5:h<0.42),
      size=mn(1,room/(pair?15.3:8.8)),a=h*17,ca=cos(a),sa=sin(a);
    let dx=vDx*ca+vDy*sa,dy=vDy*ca-vDx*sa;if(pair)dx=abs(dx)-size*mix(4,6.5,zone);
    const ra=size*mix(5,8.5,zone),rb=size*mix(2.6,7,zone),q=hyp(dx/ra,dy/rb);
    H+=0.3*sstep(2.1,1,q)*d;                                   // territorial matrix
    const lac=aa((1-q)*rb,px)*d;
    if(lac>0){const wc=det(px,2.5,5);   // the cell in its lacuna: drawn to 5 um per pixel; as it fades the lacuna takes the tone its cell and nucleus come to (CLE, CLH)
      E=mix(E,mix(mix(CLE0,CLE1,zone),0.05,wc),lac);H=mix(H,mix(mix(CLH0,CLH1,zone),0.02,wc),lac);
      if(wc>0){const cq=hyp((dx+0.6)/(ra*0.62),dy/(rb*0.62));const cc=aa((1-cq)*rb*0.6,px);E+=0.45*cc*lac*wc;
        if(elastic&&cc*lac*wc>0.5&&pw<0.5)gLab='Chondrocyte';
        H+=nucl(dx+0.6,dy,mn(2.4,ra*0.4),mn(2.2,rb*0.42),1,0,px,2,0.3)*lac*wc}}
  }
  // Match the measured mean light through the closely spaced lacunae
  // and cells as they fade.
  if(elastic){
    const w=1-det(px,0.5,4);
    E-=zone*(0.037*w+0.036*(1-det(px,5,30)));
    H-=zone*(0.009*w-0.021*(1-det(px,12,30)))}
  oE+=mix(E,pe,pw);oH+=mix(H,ph,pw);
}
function regionFat(X,Y){
  const ax=abs(X);let t=10500;
  t=mix(t,6500,sstep(880,960,Y));                 // legs
  t=mix(t,4800,sstep(165,205,ax)*sstep(960,880,Y));  // arms
  t=mix(1700,t,sstep(215,300,Y));                 // head and neck
  t=mix(t,2400,sstep(1600,1680,Y));               // feet
  if(ax>225&&Y>790&&Y<990)t=mix(t,1900,sstep(790,840,Y));
  return t;
}
// Hair. Follicles stand at uneven intervals along the skin, all leaning the same way; each is drawn in the plane of the section, from its opening down
// to its bulb: the shaft in its inner and outer root sheaths, the bulb with its matrix round a dermal papilla, a sebaceous gland opening into the
// upper part, and the arrector pili muscle running from below the gland up to the papillary dermis, on the side to which the hair leans.
// s: um along the skin; lim: how much depth there is to hold a follicle; scalp: long, close-set terminal hairs rather than sparse fine ones.
const HT=0.32,HC=0.9524,HS=0.3048;   // tangent, cosine and sine of the lean
// Mean light of the scalp follicles at 0.5 um per pixel, over the first 12 mm left of the vertex.
const HFE=0.412,HFH=0.209,HFY=0.121,HFS=0.27,HFB=0.03,HGS=0.043,HGB=0.004;   // (HFS, HFB: the follicles' share of the dermis they reach into, on the scalp and elsewhere; HGS, HGB: the glands')
const HKHL=[0,620,1225,1925,1875,820,1750,1300],HKHF=[0,0.04,HFB,HFS,0.17,0.1,0.2,0.16],HKHG=[0,0.001,HGB,HGS,0.04,0.14,0.05,0.035],HKFY=[0,HFY*0.1,HFY*0.4,HFY,HFY*1.1,HFY*0.1,HFY,HFY*1.1];
const SGE=0.248,SGH=0.18,DRE=0.74*(0.9785-0.0174*0.74);   // Low-power sebaceous lobules and reticular dermis.
const hairDermisE=DRE-0.74*0.047;   // The thin-skin dermis at the end of the follicle fade in skin().
function ellIn(u,v,ru,rv){ // roughly how far inside an ellipse a point is, in um (negative outside)
  const e=hyp(u/ru,v/rv);return e<1e-6?mn(ru,rv):(1-e)*e/hyp(u/(ru*ru),v/(rv*rv));
}
// One hair follicle with its sebaceous gland, in its own coordinates: a, um down the follicle from its opening; rho, um to one side of its axis (the gland
// lies on the negative side). dep: um below the skin surface; j: where the epidermis ends; L: the follicle's length; rs0: the radius of the shaft.
// Returns 1 if it drew the point, 2 if the point is the follicle's but is drawn by what lies round it, 0 if the point is not the follicle's.
// Hair differs from place to place. Its kinds: 0 none; 1 vellus, the short, fine, pale hair of most of the skin; 2 body hair; 3 scalp; 4 coarse hair
// (beard, armpit, pubis); 5 the sebaceous follicles of the face, a tiny hair with a large gland; 6 the eyebrow, short stout hairs set close and
// very obliquely; 7 the vibrissae of the nostril, short and very stout, with no muscle (HKC, HKN: the cosine and sine of each kind's lean; HKTN its tangent). For each kind: P, um from one slot along the skin to
// the next; O, the share of slots that hold a follicle; L0 to L1, its length, and LM the least that will do where the skin is thin; R0 to R1, the
// radius of its shaft; T and I, the thickness of its outer and inner root sheaths; S, the scale of its bulb and funnel; G, of its gland; Y and M,
// the pigment of its shaft and matrix; A, whether it has a muscle. From far off: HL its mean length, HF and HG the shares of the dermis its
// follicles and glands take up (measured), FY their pigment.
const HKP=[0,760,1500,640,950,720,700,900],HKO=[0,0.55,0.62,0.95,0.8,0.8,0.92,0.85],HKL0=[0,520,900,1750,1650,580,1600,1150],HKL1=[0,720,1550,2100,2100,800,1950,1500],HKLM=[0,500,650,650,1300,560,1200,1000],
  HKR0=[0,4.5,13,30,36,4.5,27,38],HKR1=[0,7,22,38,48,6.5,35,52],HKT=[0,12,26,40,44,14,34,42],HKI=[15,7,15,15,15,7,14,15],HKS=[1,0.45,1,1,1.1,0.5,0.9,1.05],HKG=[0,0.36,0.72,1,1.05,1.5,0.85,0.8],
  HKY=[0,0.05,0.22,0.5,0.55,0.05,0.55,0.55],HKM=[0,0.15,0.4,1,1,0.15,1,1],HKA=[0,0,1,1,1,0,1,0],HKSD=[0,245,231,231,252,259,263,271],
  HKC=[HC,HC,HC,HC,HC,HC,0.7431,HC],HKN=[HS,HS,HS,HS,HS,HS,0.6691,HS],HKTN=[HT,HT,HT,HT,HT,HT,0.9004,HT];
// No two follicles are cut alike. Each has its own measures, set by the caller before the call (and put back after it): how far down the follicle
// its gland opens (fuP, as a share of its length), the gland's size (fuG) and the place and size of its lobes (fuA, fuB, each 0 to 1; fuB<0.2: one
// lobe fewer; fuG=0: the gland lies out of the plane), and how far the plane of the section passes from the follicle's axis (fuZ, um): a cut
// off the axis shows the follicle narrower, then without its shaft, then only where the bulb swells.
let fuP=0.3,fuG=1,fuA=0.5,fuB=0.5,fuZ=0,fuK=-1;   // (fuK: its kind, if the caller deals in kinds; else it is a scalp hair or a body hair by the flag)
// At the edge of a hairy region the hairs thin out and grow finer over a few millimetres (see hairZones): fuW is how far a follicle is from being
// of its own kind's full measures (1) towards those of the kind that grows beyond the edge (fuN), and hkv a measure eased between the two.
let fuW=1,fuN=1;
function hkv(A){return fuW>=1?A[fuK]:mix(A[fuN],A[fuK],fuW)}
// h runs upwards from the foot of the bulb, in units scaled to the kind of hair.
// The vascular papilla has a narrow stalk and a rounded tip. A grazing section
// can go through the matrix but miss the papilla altogether.
function bulbRadius(h,r){
  const q=mx(0,(97-h)/117);
  return r*(1+0.5*sstep(240,97,h))*sqrt(mx(0,1-q*q))
}
function hairPapilla(h,r){
  if(h>=140)return 0;
  const q=mx(0,(h-82)/58);
  return r*(0.17+0.29*sstep(1,82,h))*sqrt(1-q*q)
}
function matrixTop(r){return 165+62*sstep(1.3,0,r)}
function hairBulb(a,rho,px,h,r,S,R,scalp){
  const pap=r<hairPapilla(h,R),w=det(px,1,5);
  gLab=pap?'Dermal papilla':'Hair matrix';
  // A loop with a few erythrocytes. Carry their positions by arc length
  // around the turn. Its two sides run a little apart towards the top.
  const loop=pap&&R>45&&fuZ<4;
  if(loop){
    const t=rho-1.2*sin(a/9),u=abs(t)-R*(0.074+0.075*sstep(12,86,h)),v=mx(0,h-93)*S;
    const z=v?hyp(t,v)-R*0.149:u,q=abs(z);
    if(q<4.5){
      const a0=v?R*0.149*atan2(t,v):(t<0?-1:1)*(R*0.149*PI/2+(93-h)*S);
      const k=Math.round(a0/9),b=h2(k,Math.round(a+h*S),232);
      if(q>3.6){oE+=0.59;oH+=0.27}
      else{
        const m=aa(3.26-hyp(z,a0-9*k+2.35*(b-0.32)),px);
        oE+=0.12;oR+=mix(0.29,b<0.61?m*(0.79+0.35*sstep(0,2.6,q)):0,w)}
      return
    }
  }
  // Assess the clearance of each nucleus at its own centre, including in
  // oblique sections through the shoulders of the papilla and base of the bulb.
  let nuc=0;
  if(w){
    const pitch=pap?11.2:6.55,seed=pap?232:233;
    voro(a,rho,pitch,0.52,seed);
    const ch=h+vDx/S,cr=hyp(rho-vDy,fuZ),p=hairPapilla(ch,R),z=h2(vI,vJ,seed+1);
    if(pap){
      if(z<0.7&&cr<p-3&&ch> -15&&ch<135&&(!loop||ch>110||abs(abs(rho-vDy)-R*(0.074+0.075*sstep(12,86,ch)))>7.8&&ch<85))
        nuc=nucl(vDx,vDy,3.2,1.7,1,0,px,1.85,0.35)
    }else if((!p||cr>p+2.5)&&cr<bulbRadius(ch,R)-2.7&&ch<matrixTop(cr/R)-3.7&&ch> -15){
      const b=mn(2.3+0.4*z,cellInr(vI,vJ,pitch,0.52,seed)-0.09);
      nuc=nucl(vDx,vDy,b,b*0.92,1,0,px,2.1,0.21)
    }
  }
  if(pap){oE+=0.31+w*0.13*speck(a/14,rho/4);oH+=0.04+mix(0.065,nuc,w);return}
  // Pigment and cells of the upper matrix pass into the root.
  const tip=sstep(120,224,h)*sstep(1,0.26,r/R),pig=(fuK<0?(scalp?1:0.4):hkv(HKM))*sstep(8,99,h)*sstep(1.1,0.36,r/R);
  const grain=px<2.1?det(px,0.44,2.1)*sstep(0.61,0.91,vnoise(a/1.35,rho/1.1,240)):0;
  oE+=0.43+0.07*tip-0.039*(1-w);oH+=0.13+mix(0.445,nuc,w)*(1-tip*0.63)+pig*grain;
  oY+=pig*(0.19+0.23*tip+1.35*grain+0.13*(1-w))
}
// A grazing cut sees the basal sheet face on. Space cells in the section
// plane across its full width. Radial depth alone stretches a single
// nucleus across the axis when the shaft lies outside the section.
function grazingBasal(a,rho,px,R,ro,w){
  let n=0,edge=0;
  if(w){
    voro3(a,rho,7.65,0.62,9240);
    const u=abs(rho-vDy),inner=R-8,
      gap=fuZ>inner?ro-u:mn(ro-u,u-sqrt(inner*inner-fuZ*fuZ));
    if(gap>1.9){
      const f=h2(vI,vJ,9241),b=mn(2.62+0.48*f,mn(gap,cellInr(vI,vJ,7.65,0.62,9240))-0.13),
        t=0.86*(h2(vI,vJ,9242)-0.5);
      n=nucl(vDx,vDy,b*(0.8+0.15*f),b,cos(t),sin(t),px,1.95,0.26)
    }
    edge=0.12*line((vF2-vF)*0.5,0.38,px)+0.067*speck(a/6,rho/4)-0.018
  }
  // Keep the mean transmitted light as neighbouring nuclei blur together.
  oE+=0.42+w*edge;oH+=0.13+mix(0.32,n*(1-0.18*sstep(0.3,2.1,px)),w)
}
// A basal row faces the glassy membrane. The polyhedral cells on its inner
// side have pale cytoplasm. In the infundibulum, keratin and a granular
// layer continue down from the epidermis to the sebaceous opening.
function hairWall(a,rho,px,d,z,upper,k,R,ro){
  const w=det(px,1.3,5);
  gLab=upper?'Infundibulum':'Outer root sheath';
  if(upper&&z<k){
    oE+=0.27+(w?0.27*speck(a/19,z/1.7)*w:0);return
  }
  if(upper&&z<k+4&&d>8){
    oE+=0.5;oH+=0.51+w*0.59*speck(a/1.9,z/1.3);return
  }
  if(d<8){
    if(fuZ>0.74*R)return grazingBasal(a,rho,px,R,ro,w);
    let n=0;
    if(w){
      const q=a/7.6+(rho<0?0.3:0),j=floor(q),b=h2(j,rho<0?1:0,245)-0.5;
      n=nucl(7.6*(q-j-0.5)+1.4*b,d-4.1-b,2.35,3.07,1,0,px,1.88,0.35)
    }
    oE+=0.42;oH+=0.13+mix(0.41,n,w);return
  }
  let n=0,e=upper?0.49:0.29;
  if(w){
    voro3(a,rho,11,0.68,246);
    const side=rho<0?-1:1;
    if(d+side*vDy>10.9&&z-side*vDy>(upper?k+6.85:2.85)){
      const b=mn(2.85,cellInr(vI,vJ,11,0.68,246)-0.2);
      n=nucl(vDx,vDy,b,b*0.92,1,0,px,1.58,0.46)
    }
    e+=w*(0.16*line((vF2-vF)*0.5,0.43,px)+0.08*speck(a/5,rho/4)-0.02)
  }
  oE+=e-(upper?0.045:0.02)*(1-w);oH+=(upper?0.11:0.049)+mix(upper?0.1:0.115,n,w)
}
function hairShaft(px,a,rho,r,rs0,scalp,dep){
  gLab='Hair shaft';
  const w=det(px,0.6,4),pig=fuK<0?(scalp?0.5:0.22):hkv(HKY);
  // The medulla of a coarse hair is discontinuous. Longitudinal streaks
  // of melanin lie within the cortex, beneath its cuticle.
  const med=rs0>24?line(r,rs0*(0.1+0.05*vnoise(a/37,0,237)),px)*sstep(0.17,0.48,vnoise(a/89,rs0,243)):0;
  const edge=line(rs0-r,1.8,px),streak=w?0.29*w*speck(a/42,rho/1.7):0;
  // Match the free lash through the rounded lid margin.
  const t=fuK<0?sstep(111,210,dep):1;
  oE+=0.5+t*(-0.019*(1-w)+0.17*edge-0.14*med+0.32*streak);
  oH+=t<1?mix(0.05+0.15*line(r,rs0*0.14,px),0.054+0.23*med+0.052*edge,t):0.054+0.23*med+0.052*edge;
  oY+=pig*(1+t*(streak*2.6-0.26*med))
}
function follicleU(x,y,px,a,rho,dep,j,L,rs0,scalp,fd){
  const S=fuK<0?1:hkv(HKS),IR=fuK<0?15:hkv(HKI),ar=abs(rho),T0=(fuK<0?(scalp?40:26):hkv(HKT))+mx(0,110*S-a)*0.45,ro0=rs0+IR+T0;
  if(!(a>-85&&a<L+25&&ar<ro0+215))return 0;
  // Measure the cross section of each concentric cylinder independently.
  // As the outer sheath thins into the bulb the hair keeps its own calibre.
  const h=(L-a)/S,ro3=h<240?bulbRadius(h,ro0):ro0,ri3=mx(0,ro3-mix(T0,9,sstep(360,185,h))),z2=fuZ*fuZ;
  const ro=fuZ?sqrt(mx(0,ro3*ro3-z2)):ro3,ri=fuZ?sqrt(mx(0,ri3*ri3-z2)):ri3,rs=fuZ?sqrt(mx(0,rs0*rs0-z2)):rs0;
  const gP=fuP*L;
  if(rho<0&&ar>=ri&&fuG&&a>gP-65&&a<gP+645&&dep>j&&
    sebFollicle(x,y,px,a-gP,ar,ro0,ri,L-gP,(fuK<0?(scalp?1:0.72):hkv(HKG))*fuG,fd,scalp))return 1;
  if(px>=12){ // from far off: a dark column with a pale gland beside it
    const hf=fuK<0?(scalp?HFS:HFB):hkv(HKHF),hg=fuK<0?(scalp?HGS:HGB):hkv(HKHG),fy=fuK<0?(scalp?HFY:HFY*0.4):hkv(HKFY),bE=hairDermisE+fd*(hf*(HFE-hairDermisE)+hg*(SGE-hairDermisE)),bH=FIBH+fd*(hf*(HFH-FIBH)+hg*(SGH-FIBH)),bY=fd*hf*fy;   // the dermis round it at this distance
    if(dep>j&&a<L&&ar<ro+9&&ro>0){gLab='Hair follicle';
      // In a fine facial or vellus hair the cellular sheaths dominate the shaft.
      const fine=sstep(16,6,rs0);
      oE+=mix(HFE+0.054*fine,bE,fd);oH+=mix(HFH+0.023*fine,bH,fd);oY+=mix(fy,bY,fd);return 1}
    return 2}
  if(h<=-20)return 2;
  if(ar<ro+9&&ro>0){
    const r=fuZ?hyp(rho,fuZ):ar;
    if(h<230&&(r<hairPapilla(h,ro0)||ar<ro&&h<matrixTop(r/ro0))){
      hairBulb(a,rho,px,h,r,S,ro0,scalp);return 1
    }
    if(ar<rs){hairShaft(px,a+L,rho,r,rs0,scalp,dep);return 1}
    // The inner sheath breaks up just below the level of the duct.
    const upper=a<gP||ar<ri&&a<gP+32*S&&a<gP+S*(19*sstep(ri3,rs0,r)+9*vnoise(rho/5,L,238));
    let z=r-ri3,d=ro3-r,k=0,along=a+L;
    if(upper){
      // Round the free rim into the follicular canal, and the basal surface
      // into the dermis. The lid has already turned the epidermis round its lashes.
      k=mn(6,(ro3-ri3)*0.15);
      if(fuK>=0&&dep<j+32){
        if(dep<j&&z>dep+24)return 2;
        const v=mx(0,1-abs(dep-z)/24),b=mx(0,1-abs(j-dep-d)/28);
        // Include the outward run in the basal row as it turns onto the surface.
        along-=0.53*mx(0,28+j-dep-d);
        k=mix(k,skSC,sstep(24,-10,dep-z));
        z=mn(dep,z)-6*v*v;d=mx(j-dep,d)+7*b*b
      }
      if(z<0){gLab='Follicular canal';oE+=0.08*sstep(0.6,0.9,vnoise(x/5,y/9,234));return 1}
    }
    if(dep<j&&d<=j-dep)return 2;
    if(ar<ri){
      // Below the duct the inner root sheath has a narrow outer eosinophilic
      // layer. Trichohyalin granules lie in the deeper part of the sheath.
      gLab='Inner root sheath';
      const q=(r-rs0)/(ri3-rs0),w=det(px,0.6,3),f=sstep(620,235,h);
      const grain=w?0.79*w*sstep(0.51,0.86,vnoise(a/2.4,rho/1.8,235)):0;
      oE+=0.69-0.04*(1-w)+0.18*sstep(0.58,0.77,q)+0.12*line(q*IR,1.8,px);
      oH+=0.053+(0.19+0.81*f)*(grain+0.16*(1-w));return 1
    }
    if(d>=0){hairWall(d<8?along:a+L,rho,px,d,z,upper,k,ro3,ro);return 1}
    if(dep<j)return 2;
    gLab='Connective tissue sheath';
    const w=det(px,1,5),q=(a+L)/31,b=floor(q);
    oE+=0.67+0.35*line(-d-1,1.2,px)+w*0.14*speck(a/35,d/2);
    oH+=0.03+mix(0.065,nucl((q-b-0.5)*31+8*(h2(b,rho<0?0:1,247)-0.5),d+5.4,5.1,1.09,1,0,px,1.89,0.32),w);return 1
  }
  return 0;
}
// The follicle of slot k of a kind's row, if the slot holds one: where along the skin it opens (hsK), its length (hsL), the cosine and sine of its
// lean (hsC, hsS), the radius of its shaft (hsR), and how far it is from the edge of its region (hsW, with hsN the kind that grows beyond: see hairZones).
let hsK=0,hsL=0,hsC=1,hsS=0,hsR=0,hsW=1,hsN=1;
// Neighbouring pixels ask about the same few slots, so the answer for each is kept (HSM, HST: for 64 slots at a time, by k and kind) and given
// again only when every argument is the same: it is the answer the slot would give anew, wherever and in whatever order it is asked.
const HSM=new Float64Array(768).fill(NaN),HST=[];
function hairSlot(k,kind,lim,tab,dR){const o=((k*8+kind)&63)*12,M=HSM;
  if(M[o]!==k||M[o+1]!==kind||M[o+2]!==lim||M[o+3]!==dR||HST[o]!==tab){M[o]=k;M[o+1]=kind;M[o+2]=lim;M[o+3]=dR;HST[o]=tab;
    M[o+4]=hairSlot0(k,kind,lim,tab,dR);M[o+5]=hsK;M[o+6]=hsL;M[o+7]=hsC;M[o+8]=hsS;M[o+9]=hsR;M[o+10]=hsW;M[o+11]=hsN}   // (what a slot without a follicle leaves is never read)
  if(!M[o+4])return false;hsK=M[o+5];hsL=M[o+6];hsC=M[o+7];hsS=M[o+8];hsR=M[o+9];hsW=M[o+10];hsN=M[o+11];return true}
function hairSlot0(k,kind,lim,tab,dR){const P=HKP[kind],sd=HKSD[kind];
    const hO=h2(k,1,sd);if(hO>HKO[kind])return false;
    let L=mn(mix(HKL0[kind],HKL1[kind],h2(k,2,sd)),lim-110);if(L<HKLM[kind])return false;
    // its lean, a few degrees either side of the common one (hc, hs: its cosine and sine)
    const dl=0.13*(h2(k,4,sd)-0.5),hc=HKC[kind]-HKN[kind]*dl,hs=HKN[kind]+HKC[kind]*dl;
    const sk=(k+0.5+0.36*(h2(k,0,sd)-0.5))*P;
    if(tab&&tab[mn(tab.length-1,mx(0,((sk+dR)*0.004)|0))]!==kind)return false;
    let rs0=HKR0[kind]+(HKR1[kind]-HKR0[kind])*h2(k,3,sd),tw=1,kn=1;
    if(tab&&tab.w){tw=hzW(tab,(sk+dR)*0.004);   // towards the edge of its region: fewer follicles, and each shorter and finer, down to the measures of the hair beyond the edge
      if(tw<1){kn=tab.n[mn(tab.length-1,mx(0,((sk+dR)*0.004)|0))];
        if(hO>mix(kn?mn(HKO[kind],HKO[kn]*P/HKP[kn]):0,HKO[kind],tw))return false;
        const g=kn||1;kn=g;L=mix(mn(L,mix(HKL0[g],HKL1[g],h2(k,2,sd))),L,tw);rs0=mix(mn(rs0,HKR0[g]+(HKR1[g]-HKR0[g])*h2(k,3,sd)),rs0,tw)}}
    hsK=sk;hsL=L;hsC=hc;hsS=hs;hsR=rs0;hsW=tw;hsN=kn;return true}
function hairUnit(x,y,px,s,dep,j,lim,kind,fd,tab,dR){ // fd: how far the follicles have faded into the flat tone of the dermis that is used from far off (0 to 1)
  // (tab, dR: where the kind of hair changes along the skin, the list of kinds by place and what to add to s to look a place up in it. A follicle
  // is of the kind of the place where it opens, so none is cut where one region meets the next.)
  const P=HKP[kind],sd=HKSD[kind],scalp=kind>=3&&kind!==5,sp=s-dep*HKTN[kind],k0=floor(sp/P);
  for(let k=k0-1;k<=k0+1;k++){
    if(!hairSlot(k,kind,lim,tab,dR))continue;
    const patch=kind===3&&!gPl&&k>=12632&&k<=12655&&pathOn('alopecia'),fine=patch&&areataFine(k);
    const L=fine?hsL*0.66:hsL,hc=hsC,hs=hsS,sk=hsK,rs0=fine?hsR*0.3:hsR,tw=hsW,kn=hsN,ds=s-sk,a=ds*hs+dep*hc,rho=ds*hc-dep*hs,ar=abs(rho);let f=0;   // a: um down the follicle from its opening; rho: um to one side of its axis
    if(a>-85&&a<hsL+(patch?164:25)&&ar<rs0+340){const hz=h2(k,5,sd),hg=h2(k,6,sd);   // (only near the follicle are its own measures worked out)
      fuP=0.25+0.13*h2(k,7,sd);fuG=hg<0.14?0:0.72+0.5*h2(k,8,sd);fuA=h2(k,9,sd);fuB=h2(k,10,sd);
      fuZ=hz<0.5?0:(rs0+HKI[kind])*(hz<0.82?mix(0.35,1,(hz-0.5)/0.32):mix(1,1.9,(hz-0.82)/0.18));   // half are cut along the axis; a third off it, through the shaft's edge or the canal; the rest through the outer sheath alone
      fuK=kind;fuW=tw;fuN=kn;
      f=plaqueLoad?plaqueFollicle(x,y,px,a,rho,dep,j,L,rs0,fd,k):
        patch?areataUnit(x,y,px,a,rho,dep,j,L,rs0,fd,k,fine):
        gWs===TSC_FACE&&kind===5?afFollicle(x,y,px,a,rho,dep,j,L,rs0,fd,k):
        follicleU(x,y,px,a,rho,dep,j,L,rs0,scalp,fd);
      fuK=-1;fuW=1;fuP=0.3;fuG=1;fuA=0.5;fuB=0.5;fuZ=0}
    if(f===1)return true;if(f===2||px>=12||!HKA[tw<0.5?kn:kind])continue;
    // arrector pili: from the follicle below the gland up to the papillary dermis
    // End against the sectioned sheath. Some glancing cuts miss the muscle,
    // just as they miss the shaft. Turn the superficial end clear of the
    // next follicle in the crowded scalp.
    const ab=(fine?0.76:0.68)*L,rm=fine?rs0+55:rs0+mix(HKI[kn],HKI[kind],tw)+mix(HKT[kn],HKT[kind],tw),ty=150+plaqueLoad*mn(167,mx(0,ab*hc-244));
    if(dep>ty&&dep<ab*hc+rm*hs&&s<sk+ab*hs-rm*hc+48){
      const hz=h2(k,5,sd);if(hz>=0.82)continue;
      const dz=hz<0.5?0:(rs0+HKI[kind])*mix(0.35,1,(hz-0.5)/0.32);
      const b=sqrt(mx(0,rm*rm-dz*dz)),bx=sk+ab*hs-b*hc,by=ab*hc+b*hs;
      const tx=bx-(kind===6?1.39:scalp?0.8:0.9)*(by-ty),ex=tx-bx,ey=ty-by,el=hyp(ex,ey);
      const t=(dep-by)/ey,off=mx(0,sk-P*0.4-tx)*t*t*t;
      const u=((s-bx-off)*ex+(dep-by)*ey)/el,v=((s-bx-off)*ey-(dep-by)*ex)/el;
      if(u>0&&u<el&&abs(v)<mix(24,11,u/el)*sqrt(mn(1,(el-u)/54))&&ar>=b+9){
        gLab='Arrector pili muscle';smusL(u,v,px);oE+=0.05;oH+=0.035;return true}}}
  return false;
}
// The kinds of hair along an outline, a quarter of a millimetre at a time, for female and male anatomy: at(sex,X,Y) names the kind at a place.
function hairZones(sh,at){const P=sh.poly,C=sh.cum,n=P.length/2,N=Math.ceil(sh.L*4),T=[new Uint8Array(N),new Uint8Array(N)];
  for(let sx=0;sx<2;sx++){let i=0;for(let q=0;q<N;q++){const a=mn(sh.L,(q+0.5)/4);while(i<n-1&&C[i+1]<a)i++;
    const j=(i+1)%n,t=(a-C[i])/((C[i+1]-C[i])||1);T[sx][q]=at(sx,P[i*2]+(P[j*2]-P[i*2])*t,P[i*2+1]+(P[j*2+1]-P[i*2+1])*t)}
    // Hair does not stop at a line. Where a region meets one whose hair is slighter (HKRK ranks the kinds), its own hair thins out and grows finer
    // over the last HZD quarter-millimetres: w is how far a place is from that edge (0 at it, 1 clear of it), n the kind beyond.
    const K=T[sx],w=K.w=new Float32Array(N).fill(1),nb=K.n=new Uint8Array(N);
    for(let q=0;q<N;q++){const r=HKRK[K[q]];for(let d=1;d<=HZD;d++){const a=K[(q+d)%N],b=K[(q-d+N)%N],c=HKRK[a]<r&&HKRK[b]<r?(HKRK[a]<HKRK[b]?a:b):HKRK[a]<r?a:HKRK[b]<r?b:-1;
      if(c>=0){w[q]=(d-0.5)/HZD;nb[q]=c;break}}}}
  return T}
const HKRK=[0,1,3,5,4,2,4,4],HZD=14;
function hzW(tab,p){p-=0.5;const n=tab.length,i=mn(n-1,mx(0,floor(p))),f=c01(p-i),w=tab.w,v=w[i]+(w[mn(n-1,i+1)]-w[i])*f;return v>=1?1:sstep(0,1,v)}
// The junction runs from one dermal papilla to the next. Move their tips sideways, vary their
// heights independently, and give the rete ridge between them its own depth and unequal shoulders.
// Palm and sole keep a more regular spacing and the same papillary axes as the touch receptors.
let skSC=0,skSlope=0,skRow=0,skSide=0,skCount=0,skTip=0,skAxis=0,skIndex=0;
function skinNoise(q,row,seed){
  const k=floor(q),t=q-k;
  return mix(h2(k,row,seed),h2(k+1,row,seed),t*t*(3-2*t))
}
function skRete(s,base,amp,thick){
  const pitch=thick?210:142,q=thick?s/pitch+4/TAU*skinNoise(s/900,3,211)-0.75:s/pitch;
  const k=Math.round(q),axis=hi(k,5,211);
  let a=axis,u=q-k;
  if(!thick)u-=0.46*((a&255)/255-0.5);
  const dir=u<0?-1:1,b=hi(k+dir,5,211),w=thick?1:1+dir*0.46*((b&255)-(a&255))/255;
  const h=hi(dir>0?k:k-1,6,211),t=0.32+0.36*(h&255)/255;
  const tip=thick?0.20:0.32,top=thick?0.73:0.34;
  const peak=top+(1-top)*((h>>>8)&255)/255;
  // Work from the papilla on this side of the ridge towards the deepest point.
  let span=w*(dir>0?t:1-t),f=abs(u),side=dir;
  if(f>span){f=w-f;span=w-span;side=-dir;a=b}
  const start=base+amp*tip*(a>>>24)/255,rise=base+amp*peak-start;
  const z=f/span,bow=((h>>>16)/65535-0.5)*(thick?0.7:1.45),v=z+bow*z*(1-z);
  const depth=start+rise*v*v*(3-2*v);
  const run=span*pitch;
  skSlope=side*rise/run*6*v*(1-v)*(1+bow*(1-2*z));
  // Count whole basal cells along the shoulder, including its vertical rise.
  const length=hyp(run,rise);
  skSide=side>0?h:~h;
  skCount=Math.round(length/6.5);
  skRow=(z*run*run+(depth-start)*rise)/(length*length)*skCount;
  if(thick){skTip=base+amp*tip*(axis>>>24)/255;skAxis=u*pitch;skIndex=k}
  return depth
}
// Depths in um. The same profile serves the hair canals and the transitions to lip and nasal lining.
// Two fixed sets of ridges overlap at the edge of glabrous skin so none slide along the outline.
function skinProfile(s,Y,aw,lid,px,dep=1e9,ls=0){
  const face=sstep(255,170,Y),sole=Y>1500;
  const fine=det(px,10,mix(24,35,aw)),macro=det(px,45,160);
  const local=macro?(skinNoise(s/410,2,213)-0.5)*macro:0;
  const ripple=fine?fine*(skinNoise(s/68,1,208)-0.5):0;
  skSC=mix(lid?7:16-5*face,sole?310:165,aw)*(1+0.18*local+mix(0.42,0.06,aw)*ripple);
  let base=(lid?24:35-6*face)*(1+0.42*local+0.22*ripple),amp=lid?15:72-28*face;
  if(ls){
    // Keep the native papillae and fit the basal cells to their shorter
    // shoulders as the rete flattens under a thicker cornified layer.
    skSC+=ls*(34+20*skinNoise(s/250,0,9201)-4*ripple);
    base=mix(base,34+8*local+4*ripple,ls);amp*=1-0.78*ls
  }
  const pad=sole?122:98,deep=sole?216:190;
  // Above the papillae the thick keratin and upper living layers need no ridge calculation.
  if(aw===1&&fine===1&&dep<skSC+pad-55){skSlope=0;return skSC+pad}
  let ep=base+amp*0.42;
  if(fine&&aw<1)ep=mix(ep,skRete(s,base,amp,false),fine);
  if(aw>0){
    let thick=pad+deep*0.50;
    if(fine){
      const slope=skSlope,row=skRow,side=skSide,count=skCount;
      thick=mix(thick,skRete(s,pad,deep,true),fine);
      if(aw<1){skSlope=mix(slope,skSlope,aw);if(aw<0.5){skRow=row;skSide=side;skCount=count}}
    }
    ep=mix(ep,thick,aw)
  }
  skSlope=fine?skSlope*fine*skTk:0;
  return skSC+ep*skTk
}
// The middle of the basal cell at (x,y), found in steps, so that every point of a cell gives the same place. Leaves it in bcX, bcY.
let bcX=0,bcY=0;
function basalMiddle(x,y,sh,aw){
  let i=0,e=0,u=x,v=y;
  bcX=x;bcY=y;
  for(let k=0;k<5;k++){
    const X=bcX/1000,Y=bcY/1000,d=sdf(sh,X,Y),j=skinProfile(sarc(sh,X,Y)*1000,Y,aw,false,1),m=skSlope,n=hyp(1,m),r=(j+1000*d)/n,q=skRow-r*abs(m)/6.5;
    if(!k){i=floor(q);e=skSide}
    else if(skSide!==e){bcX=(bcX+u)/2;bcY=(bcY+v)/2;continue}   // (beyond the turn of the ridge: half as far)
    u=bcX;v=bcY;
    const a=(q-i-0.5)*(m<0?-6.5:6.5),b=r-3.85;
    skinStep(sh,X,Y,d,-(a+b*m)/n,(b-a*m)/n)
  }
}
function basalBare(){ // the cytoplasm of a basal cell whose nucleus gives way to a cell drawn over it
  if(gLab==='Melanocyte'){gLab='Stratum basale';oE=0.54}
  oH=0.18
}
function skinStep(sh,X,Y,d,along,inward){ // moves bcX, bcY, um along the outline and into the skin
  sdfD(sh,X,Y,d);
  const l=hyp(sgX,sgY)||1;
  bcX-=(along*sgY+inward*sgX)/l;bcY+=(along*sgX-inward*sgY)/l
}
// The same for the spinous cell of thin skin that skin() has just drawn here, its place still in vDx, vDy. s: um along the outline.
function spinousMiddle(x,y,sh,s,dep){
  const X=x/1000,Y=y/1000,a=vDx,b=vDy;
  skinProfile(s,Y,0,false,1);
  const h=dep-skSC,v=h+24*(1-1/(1+h/24))-b;
  skinProfile(s-a,Y,0,false,1);
  bcX=x;bcY=y;
  skinStep(sh,X,Y,-dep/1000,-a,skSC+(v-48+hyp(v,48))*0.5-dep)
}
// Along the basement membrane, r increases towards the surface, u runs across one cell.
function skinBasal(x,y,px,s,dep,r,aw){
  gLab='Stratum basale';
  // The pale halos and dark caps average to less H and E and a little more
  // brown than the stain of a solid row of keratinocytes. Measured on trunk and sole.
  if(px>=5){oH+=0.567;oE+=0.457;oY+=0.085+(skPg-1)*0.285;return}
  const blur=1-det(px,0.3,2.4),flat=1-det(px,1,5);
  oE+=0.55-0.093*flat;oH+=0.2-0.093*blur-0.018*(blur-flat*flat);oY+=0.085*flat*flat;
  const q=skRow-r*abs(skSlope)/6.5,i=floor(q),u=(q-i-0.5)*6.5,f=speck(s/9,dep/12);
  const w=det(px,1,4),cell=h2(i,skSide,215);
  // One nucleus per place in the row. Keep clear of the turns at either end of a shoulder,
  // and choose local minima so two melanocytes never sit side by side. Site differences
  // are illustrative. The amount of pigment in the areola is independent of this count.
  const mel=cell<0.14+0.07*sstep(255,170,y/1000)-0.055*aw&&i>0&&i<skCount-1&&
    cell<h2(i-1,skSide,215)&&cell<h2(i+1,skSide,215);
  const v=r-3.85-0.35*f,t=u+0.32*f;
  if(mel){
    const d=hyp(v/4,t/3.2),clear=w*(0.94-0.85*cell)*sstep(1.06,0.71,d);
    if(px<=2.5&&d<0.94)gLab='Melanocyte';
    oE-=0.39*clear;oH-=0.17*clear;
    oH+=mix(0.46,nucl(v,t,2.36,2.2,1,0,px,1.95,0.42),det(px,1.5,5));
    oY+=(skPg-1)*0.285*(1-clear);return
  }
  const b=2.1+0.24*f;
  oH+=mix(0.46,nucl(v,t,3,b,1,0,px,2,0.3),det(px,1.5,5));
  const pigment=vnoise(x/2.4,y/2.4,213);
  oY+=0.55*sstep(0.5,0.85,pigment)*sstep(8.5,4.5,r)*det(px,1,5)*(1-0.76*w)+(skPg-1)*(0.16+0.25*pigment);
  // Melanosomes transferred to keratinocytes collect over the superficial pole of the
  // nucleus. Resolve the fine granules last, as the cap comes into focus.
  if(w&&v>0.8&&nM<1){
    const cap=(1-nM)*sstep(0.8,2.6,v)*sstep(1.5,1.07,hyp(v/3,t/b))*sstep(8.5,7.9,r)*sstep(3.25,2.8,abs(u));
    const grain=px<1?det(px,0.27,1)*speck(x*1.8,y*1.8):0;
    const brown=w*cap*(0.28+cell+0.31*(skPg-1))*sstep(0.24,0.83,pigment+0.95*grain);
    oY+=1.2*brown;oH+=0.45*brown
  }
}
function cornified(s,dep,aw,px){
  // Loose overlapping flakes in thin skin, more compact and laminated on the palm and sole.
  const w=det(px,0.65,6),e=mix(0.285,0.55,aw);
  if(!w){oE+=e;return}
  const t=dep+mix(2.7,6,aw)*speck(s/34,dep/29)+1.7*speck(s/11,dep/6);
  const lam=speck(s/24,t/mix(1.6,3.1,aw));
  // The two sides of a cleft separate and rejoin. Keep the staggered
  // outlines faint in glabrous skin, where the lamellae lie closely packed.
  const cleft=abs(speck(s/17,t/2.5))+0.24*lam,edge=sstep(0.28,0.08,cleft);
  oE+=mix(e,mix(0.07+0.46*edge+0.31*sstep(0.03,0.48,lam),0.545+0.2*lam+0.10*edge,aw),w);
}
// A narrow ascending limb turns into a slightly wider descending one. Measure
// around the bend, so the red cells follow it in single file.
function papillaryLoop(u,v,px,k){
  const z=v-39-17*h2(k,0,221);
  if(z< -16||z>105)return false;
  const x=u+2.2*sin(z/29+k),a=9+0.035*mx(z,0),r=z<0?hyp(x,z):abs(x),d=r-a;
  const w=4.9+0.75*x/mx(10,r);
  if(abs(d)>w)return false;
  const t=z<0?a*atan2(x,-z):(x<0?-1:1)*(z+9*PI/2),f=det(px,2,8)*sstep(105,74,z);
  gLab=f>0.5?'Capillary loop':'Papillary dermis';
  const q=t/9,i=Math.round(q),h=h2(i,k,219),p=abs(t)-42-26*h2(k,t<0?2:3,218);
  const n=nucl(d-(t<0?-1:1)*(w-1.3),p,1.23,4,1,0,px,1.9,0.16);
  const wall=abs(d)>w-1.03||n>0.05;
  oE+=mix(0.48,wall?0.45:0.065,f);oH+=mix(FIBH,wall?0.08+n:0,f);
  if(!wall&&h<0.72)oR+=1.25*f*aa(mn(3.35,w-1.2)-hyp(d,(q-i+0.24*(h-0.4))*8.2),px);
  return true
}
function skin(x,y,px,dep,X,Y,acral,sh,lim,lid=false){ // acral: 0 for thin skin, 1 for the thick skin of palm and sole, or a value between where one eases into the other; lim: the depth there is for hair follicles
  gOrg='Skin';
  const aw=+acral,far=px>mix(24,35,aw),surface=dep<490+620*aw+px*0.5;acral=aw>0.5;
  const s=(aw<0.02&&dep<2400)||(surface&&px<160)?sarc(sh||S.body,X,Y)*1000:0;
  if(gPl===1&&x< -105000&&y>131000&&y<140000&&pathOn('trichilemmoma')&&trichilemmoma(x,y,px,s,dep))return;
  const macule=gPl===0&&abs(y-693100)<1810&&x>155000&&x<158000&&pathOn('sm')?smMacule(y):0;
  const ls=gPl===1&&!gSex&&y>921000&&dep<680&&pathOn('lichen-sclerosus')?lsExtent(s):0;
  const j=surface||ls?skinProfile(s,Y,aw,lid,px,dep,ls):0,sc=surface||ls?skSC:0;
  let hf=0,hg=0,hfY=HFY;   // (from very far off the follicles and their glands are not drawn one by one: hf and hg are their shares of the dermis, mixed into its colour)
  if(aw<0.02&&dep<2400){ // hair: of the kind that grows here (an outline with regions has a list of them, sh.hz; any other has one kind, sh.hk, or body hair)
    const sh0=sh||S.body,dR=sarcR*1000-s,tab=sh0.hz?sh0.hz[gSex]:null,q=(sarcR*4)|0,kind=tab?tab[mn(tab.length-1,q)]:sh0.hk===undefined?2:sh0.hk;
    const tw=tab&&kind?hzW(tab,sarcR*4):1,kn=tw<1?tab.n[mn(tab.length-1,q)]:kind;   // (towards the edge of a hairy region: see hairZones)
    const hl=mn(mix(HKHL[kn],HKHL[kind],tw),(lim||1e9)-110);hfY=mix(HKFY[kn],HKFY[kind],tw);
    const fd=sstep(36,56,px);   // between 36 and 56 um a pixel the follicles fade into the dermis, which takes up their share of the colour
    if(px<56){const L1=lim||1e9;
      if(kind&&hairUnit(x,y,px,s,dep,j,L1,kind,fd,tab,dR))return;
      if(tab){const ka=tab[mn(tab.length-1,mx(0,q-5))],kb=tab[mn(tab.length-1,q+5)];   // (within reach of the next region: its follicles too)
        if(ka&&ka!==kind&&hairUnit(x,y,px,s,dep,j,L1,ka,fd,tab,dR))return;
        if(kb&&kb!==kind&&kb!==ka&&hairUnit(x,y,px,s,dep,j,L1,kb,fd,tab,dR))return}}
    if(kind&&mn(HKHL[kind],(lim||1e9)-110)>=HKLM[kind]&&dep<hl){hf=fd*mix(HKHF[kn],HKHF[kind],tw);hg=fd*mix(HKHG[kn],HKHG[kind],tw)}}
  if(skHk&&skHk(x,y,px,dep))return;   // (something of the caller's own in the dermis, which gives way to the hairs: the smooth muscle of the nipple and areola)
  if(gWs===TSC_FACE&&dep>=j&&angiofibroma(x,y,px,s,dep))return;
  if(ls&&dep>=j&&lsDermis(x,y,px,s,dep,j,ls))return;
  if((myMode===MYDM||pathOn('lupus'))&&px<130&&dep<485&&aw===0&&lupusSkin(x,y,px,s,dep,j))return;
  // From far off the ridges have faded to their mean depth. Mix the layers by the share of the pixel each covers.
  if(far){
    if(acral&&dep>1350&&px<768&&pacinian(x,y,px,sh||S.body))return;
    const a=bandC(dep,0,sc,px),b=bandC(dep,sc,j,px),r=mx(0,1-a-b),
      da=mix(0.46,0.74,sstep(50-px*0.5,260+px*0.5,dep-j)),dE=da*(0.9785-0.0174*da-0.047*(1-aw));
    oE+=a*(ls?mix(0.27,0.78,ls):mix(0.27,0.54,aw))+b*(lid?0.51:mix(0.51,0.53,aw))+r*(dE+hf*(HFE-dE)+hg*(SGE-dE));oH+=b*(lid?0.42:mix(0.273,0.25,aw))+r*(FIBH+hf*(HFH-FIBH)+hg*(SGH-FIBH));oY+=r*hf*hfY+b*(skPg-1)*SKPY;gLab=dep<j?'Epidermis':'Dermis';return}
  const trunk=y>695754&&y<695950&&x>155780&&x<157400;
  const outlet=trunk||aw===1&&y>1750580&&x>95710&&x<95905&&px<28;
  if(outlet&&sweatDuct(x,y,px,dep,j,sc,trunk))return;
  if(dep<sc){gLab=ls>0.45?LS_PREFIX+'compact hyperkeratosis':'Stratum corneum';if(ls)lsKeratin(s,dep,px,ls);else cornified(s,dep,aw,px);return}
  if(dep<j){
    const clear=11*sstep(0.65,1,aw),gran=mix(lid?3.6:5,15,aw),d=dep-sc-clear;
    if(d<0){gLab='Stratum lucidum';oE+=0.325+(px<4?(0.025+0.1*speck(s/13,dep/2))*det(px,1,4):0);return}
    if(d<gran){gLab='Stratum granulosum';
      if(px>=3){oE+=0.45;oH+=0.599;oY+=0.018;return}
      const w=det(px,0.6,3),step=gran/Math.round(gran/5),row=floor(d/step),dx=s+4*row,k=floor(dx/12),f=h2(k,row,209)-0.5;
      const a=dx-(k+0.5)*12-3*f,b=d-(row+0.5)*step-f*0.6;
      const nucleus=outlet&&sweatDuct(x+(trunk?b:a),y+(trunk?-a:b),px,dep-b,j,sc,trunk,3.9)?0:nucl(a,b,3.8,1.2,1,0,px,1.4,0.35);
      // Coarse basophilic keratohyalin granules in the cytoplasm, outside
      // the flattened nuclei. Some cells have lost most of the nuclear stain
      // in the last row before the clear or cornified layer.
      const detail=det(px,0.25,1.4),fade=row===0&&h2(k,row,212)<0.35?0.28:1;
      const grain=detail?sstep(0.18,0.64,speck(1.64*x,1.64*y)+0.34*speck(1.9*y,2.1*x))*sstep(0,0.4,mn(d,gran-d)):0;
      const kh=mix(0.146,1.38*grain,detail)*(1-(nucleus?nM*fade:0));
      oE+=0.45+0.07*w;oH+=mix(0.599,0.29+kh+nucleus*fade,w);oY+=0.018*(1-detail);return}
    const slope=skSlope,n=hyp(1,slope),r=(j-dep)/n;
    if(r<8.5&&outlet&&px<5&&sweatBasal(x,y,px,dep,j,sc,trunk,r,slope,n))return;
    if(r<8.5){
      if(ls&&lsBasal(x,y,px,s,r,ls))return;
      if(macule){
        const old=skPg;
        skPg+=macule*(1.84+0.66*vnoise(x/84,y/133,13720));
        skinBasal(x,y,px,s,dep,r,aw);skPg=old;
        if(macule>0.5&&gLab==='Stratum basale')gLab=SM_LABEL+'basal hyperpigmentation';
        return
      }
      return skinBasal(x,y,px,s,dep,r,aw)
    }
    gLab=ls>0.65?LS_PREFIX+'thin epidermis':'Stratum spinosum';
    // Flatten towards the surface. Keep the cell lattice independent of the rete ridges below it.
    const w=det(px,2,7);
    const nuclei=lid?0.077:mix(0.104,0.126,aw);
    // Match mean transmitted light as the nuclei soften, then disappear.
    const softened=w*(1-det(px,0.4,1.9));
    oE+=mix(0.56,0.66,w)-0.022*softened;oH+=0.12-0.025*softened;oY+=0.012*(1-w);
    if(w){
      const u=1/(1+d/24);
      const v=d+24*(1-u);
      // The two closest cell centres suffice for the pale line between spinous cells.
      voro3(s,v,11.5,0.78,214);
      const gap=(vF2-vF)*0.5;
      let edge=0.25*line(gap,0.37,px);
      // At high power narrow bridges cross the pale spaces between
      // neighbouring keratinocytes. Measure along the common border
      // from its midpoint, with the same phase from either cell.
      if(px<1&&gap<0.6+px*0.5){
        const len=hyp(vDx-wDx,vDy-wDy),z=abs(vDx*wDy-vDy*wDx)/len;
        const t=0.76*z+0.45*speck(x*0.77,y*0.77),jitter=speck(y/3,x/3);
        const bridge=sstep(0.25,0.02,abs(t-Math.round(t)));
        const width=0.46+0.14*jitter-0.13*bridge;
        edge=mix(edge,(0.28-0.24*bridge)*line(gap*(vF2+vF)/len,width,px),det(px,0.25,1))
      }
      oE-=edge*w;
      let nucleus=0;
      if(vF<3+px*0.5){
        // Check the centre against both edges, even where the ridge turns sharply.
        const vc=v-vDy,dc=(vc-48+hyp(vc,48))*0.5;
        if(dc>gran+2.6&&(j-dep>55||skinProfile(s-vDx,Y,aw,lid,px,1e9,ls)-skSC-clear-dc>11.8*hyp(1,skSlope))){
          const h=h2(vI,vJ,216),a=mn(2.65+0.35*h,cellInr(vI,vJ,11.5,0.78,214)-0.24);
          const upper=sstep(35,0,dc-gran);
          // On the sole, arc length and depth run opposite x and y.
          // On the trunk they run along y and against x respectively.
          if(!outlet||!sweatDuct(x+(trunk?d-dc:vDx),y+(trunk?-vDx:d-dc),px,dep+dc-d,j,sc,trunk,a+0.45))
            nucleus=nucl(vDx,vDy,a,(0.98-0.22*upper)*a,1,0,px,1.65,0.4+0.35*h-0.1*upper)
        }
      }
      oH+=nucleus*w+nuclei*(1-w)*(1-0.5*w)}
    else oH+=nuclei;
    if(immuneStain)epidermalLangerhans(s,dep,px,j,d-gran);
    if(skPg>1)oY+=(skPg-1)*0.1*sstep(22,8.5,r);return}
  const dd=dep-j;
  // In thick skin the papillary axis comes from the same rete profile as the basal layer.
  if(aw===1&&surface&&px<12&&abs(skAxis)<22&&meissnerCorpuscle(skAxis,dep-sc-skTip,px,skIndex))return;
  if(acral&&dep>1350&&pacinian(x,y,px,sh||S.body))return;
  if(dd<180&&px<8){
    // Selected longitudinal loops between the rete ridges. Leave the papillae
    // which contain tactile corpuscles free for the entering nerve fibre.
    if(aw===1&&abs(skAxis)<27&&h2(skIndex,7,224)>=0.3&&h2(skIndex,1,219)<0.55){
      if(papillaryLoop(skAxis,dep-sc-skTip,px,skIndex))return
    }else{
      // Elsewhere a section catches small vessels transversely. Check the whole
      // profile against the wavy basement membrane at its own centre.
      voro(s,dep,75,0.9,221);
      if(vF<6&&h2(vI,vJ,222)<0.35){
        const cd=dep-vDy-skinProfile(s-vDx,Y,aw,lid,px);
        if(cd<110&&cd>10*hyp(1,skSlope)){
          gLab='Capillary';
          const a=h2(vI,vJ,216)*TAU,c=cos(a),t=sin(a),u=vDx*c+vDy*t,v=vDy*c-vDx*t;
          if(vF>4.1||u>3.2){oE+=0.44;oH+=0.11+nucl(u-4.5,v,1.06,3.15,1,0,px,1.87,0.2)}
          else{oE+=0.075;if(h2(vI,vJ,215)<0.74)oR+=1.26*aa(3.26-hyp(v,u+0.6),px)}
          return
        }
      }
    }
  }
  if(dep>1150&&px<30){voro(x,y,1700,0.9,217);   // (a coil is whole or absent: it is drawn only if all of it lies in the deep dermis)
    if(h2(vI,vJ,218)<SWP&&vF<125){
      const cx=x-vDx,cy=y-vDy,turn=h2(vI,vJ,1143)*PI;
      if(swIn(sh||S.body,cx,cy,lim||3300)&&!(apZ&&apoEcc(cx,cy))&&!(npZ&&nipEcc(cx,cy))){sweatSection(x,y,px,false,cx,cy,turn);return}}}
  gLab=dd<140?'Papillary dermis':'Reticular dermis';
  // As the fibres disappear, ease into the measured mean of the dermal field.
  const tone=px>4?1-0.047*(1-aw)*sstep(4,22,px):1;
  fibro(x,y,px,tone*mix(0.46,0.74,sstep(50,260,dd)),219);
  // At these scales fibro has set the offsets to the fibroblast centre.
  if(dd<65&&skJz&&px<5&&oH>FIBH){
    const cx=(x-vDx)/1000,cy=(y-vDy)/1000,b=sh||S.body,cd=skDp?skDp(cx,cy):-sdf(b,cx,cy)*1000;
    if(cd-skinProfile(sarc(b,cx,cy)*1000,cy,aw,lid,px)<8*hyp(1,skSlope))oH=FIBH
  }
  if(outlet&&px<5&&oH>FIBH&&sweatDuct(x-vDx,y-vDy,px,dep+(trunk?vDx:vDy),j,sc,trunk,7))oH=FIBH;
  if(macule)smSkin(x,y,px,s,dep,dd,macule);
}
// (a coil lies in the deep dermis, down to where the fat begins: skJz is set where that line is the body wall's own uneven one, as wallLayers draws it)
const SWP=0.62;let skJz=0;
let skHk=null;
let skDp=null,skLm=null;   // for skin on a part of the body with a surface or a depth of its own (the eyebrow's ridge): its depth below the surface at a point (mm in, um out), and the depth of its dermis there (um in, um out)
function swIn(sh,cx,cy,lim){const cd=skDp?skDp(cx/1000,cy/1000):-sdf(sh,cx/1000,cy/1000)*1000;if(skLm)lim=skLm(cx,cy);return cd>1275&&cd<(skJz?lim+260*(vnoise(cx/900,cy/900,203)-0.5):lim)-135}
// The body wall at a point: the depth of its skin (wSk) and of the subcutaneous fat under it (wFt), um, and how acral its skin is (returned).
// Thin skin eases into the thick skin of the hand and of the foot over a few centimetres, with no step in any layer. Whatever draws in place of
// the wall's muscle (the muscles beside the elbow) asks here where that muscle begins: wSk + wFt + WFW, under the deep fascia.
let wSk=0,wFt=0;const WFW=110;
function wallAt(x,y,X,Y){const acral=mx(sstep(1690,1720,Y),abs(X)>236&&Y<990?sstep(836,866,Y):0);wSk=mix(2300,3300,acral);wFt=regionFat(X,Y)*(0.8+0.4*vnoise(x/30000,y/30000,201));return acral}
function bodyWall(x,y,px,dB){
  if(gWs){gWs.wall(x,y,px,dB,gWs);return}   // a part of the body redrawn with an outline of its own
  const X=x/1000,Y=y/1000,acral=wallAt(x,y,X,Y),sk=wSk,ft=wFt;
  if(pathOn('amyloid')&&amyloidFat(x,y,px,-dB*1000-sk,ft))return;
  // the armpit: apocrine glands, each with its duct, among the coarse hairs and the eccrine glands
  if(apoZone(X,Y)){const dep=-dB*1000;if(dep<3500&&apoGland(x,y,px,dep,X,Y))return;apZ=1}
  wallLayers(x,y,px,-dB*1000,X,Y,acral,S.body,sk,ft);apZ=0;
}
// Two examples where the section catches both an arteriole and its accompanying
// venule in the wider fork of a septum. A round muscular wall and a thinner,
// partially flattened venous profile. Both fade back to their bed at low power.
function septalPair(x,y,px,u,v,scale){
  const vein=v>0,dx=(u+(vein?7:0))*(vein?0.75:1),dy=(v+(vein?-20:17))*(vein?1.5:1),
    r=hyp(dx,dy),R=vein?16.5:17;
  if(r>=R)return;
  const w=det(px,5*scale,22*scale),E=oE,H=oH;
  oE=0;oH=0;vesselRing(x,y,px,dx*scale,dy*scale,r*scale,R*scale,(vein?3.1:7)*scale,vein?817:818);
  gLab=w>0.5?(vein?'Venule':'Arteriole'):'Fibrous septum';
  oE=mix(E,oE,w);oH=mix(H,oH,w);oR*=w
}
// At the dermal and fascial margins classify the same fat cell the septum
// actually leaves here. A centre lost in the collagen cannot own a second
// patch of adipose tissue on either bank.
function wallCell(x,y,px,sh,sk,ft){
  const own=fatLobule(x,y),b=vBS,bank=b>13.5&&b<155;
  if(bank)fatBank(x,y,own,b-13.5);
  if(!bank||!flN)fatSeed(x,y);
  const ds=-sdf(sh,fcX/1000,fcY/1000)*1000;
  const inside=ds>=sk+260*(vnoise(fcX/900,fcY/900,203)-0.5)&&ds<sk+ft;
  // Away from the septal wall itself the cell is ready to draw. Reuse
  // its rounded outline instead of searching for the same neighbours twice.
  if(inside&&b>13.5+(px<16?0:px*0.5)){
    gOrg='Subcutis';gLab='Adipose tissue';fat(x,y,px)
  }else if(inside)wallLobule(x,y,px);
  if(bank)fcS=0;
  return inside
}
function wallLobule(x,y,px){
  gOrg='Subcutis';fatLob(x,y,px);
  if(gLab==='Fibrous septum'&&px<22){
    if(abs(y-598176)<40&&abs(x+148304)<40)septalPair(x,y,px,x+148304,y-598176,1);
    if(abs(y-594768)<40&&abs(x+89880)<40)septalPair(x,y,px,x+89880,y-594768,1)}
}
function wallLayers(x,y,px,dep,X,Y,acral,sh,sk,ft,deep,fw){ // dermis | subcutis | fascia (fw um thick, if given) | muscle (or what deep draws); at both edges of the subcutis each fat cell is kept or dropped whole
  const jz=sk+260*(vnoise(x/900,y/900,203)-0.5);
  if(px<30&&(abs(dep-jz)<150||abs(dep-sk-ft)<150)){
    if(wallCell(x,y,px,sh,sk,ft))return
  }else if(dep>=jz&&dep<sk+ft){wallLobule(x,y,px);return}
  if(dep<sk+ft*0.5){skJz=1;skin(x,y,px,dep,X,Y,acral,sh,sk);skJz=0;return}
  if(dep<sk+ft+(fw===undefined?WFW:fw)){gOrg='Deep fascia';gLab='Dense connective tissue';fibroD(x,y,px,0.85,sh,dep);return}
  if(deep){deep(x,y,px);return}
  gOrg='Skeletal muscle';muscle(x,y,px,0,1);
}
let fbC=1,fbS=0;
function fibLp(s,g){return g+16*vnoise(s/130,g/70,911)+3.5*vnoise(s/24,g/24,912)}
// A tissue can see to it that each fibroblast of such collagen, or of a septum in fat, is whole or absent whatever lies beside it. fibAlong tells which way
// the layers lie: s grows along (tx,ty) on the slide, and g to the side (ty,-tx) if n is 1, away from it if n is -1. Set fibN to 0 again afterwards. It is
// also cleared for each new point.
let fibN=0,fibX=0,fibY=1;
let fibFit=false;   // set in a layer hardly wider than a nucleus, along with cgUp and cgLow: one that lies across its border moves in instead of being left out
function fibAlong(n,tx,ty){fibN=n;fibX=tx;fibY=ty}
function fibroL(s,g,px,amt,few=1){ // collagen that runs parallel to a surface, in layer coordinates (s along it, g depth below it). few: the share of its fibroblasts
  let E=px>4?fibFar(px,amt,0.0112,0.0023,0.0083):amt,H=FIBH;
  if(px>8&&px<390)E*=1+0.135*sstep(8,20,px)*lowGrain(s*0.22,g);
  if(px<20){const d=det(px,4,20),p=fibLp(s,g),wv=3*vnoise(s/70,g/70,904);
    const n=0.6*vnoise(p/5,wv,905)+0.4*vnoise(p/3.1+17.3,9.1-wv,906);
    E*=1+d*((n-0.5)*0.62+(vnoise(s/11,g/11,908)-0.5)*0.25);if(n<0.24)E*=1-d*0.55*sstep(0.24,0.14,n);
    if(px<5){voro(s,g,36,0.9,913);const w=det(px,2,5);
      if(h2(vI,vJ,914)<0.45*few){let h=0;if(vF<8.5&&(!cgOn||cgR>=cgA*vDx+cgB*vDy)){const dx=vDx,ss=s-dx,gs=g-vDy,sl=(fibLp(ss+3,gs)-fibLp(ss-3,gs))/6,l=hyp(1,sl),e=hyp(6.5*sl,1.25)/l+0.3;let dy=vDy;
        if(fibFit&&dy<cgUp+1.2&&-dy<cgLow+1.2&&cgUp+cgLow>2.1*e)dy=mx(mn(dy,cgUp-e-0.01),0.01+e-cgLow);
        if(dy<cgUp-e&&-dy<cgLow-e)h=nucl(dx,dy,6.5,1.25,1/l,-sl/l,px,1.9,0.15);
        if(fibN&&px<CELL_PX&&(h>0||cellTry)&&!cellAsk(vI,vJ,913,dx*fibX+dy*fibN*fibY,dx*fibY-dy*fibN*fibX,7,2,(fibX-sl*fibN*fibY)/l,(fibY+sl*fibN*fibX)/l,true))h=0}H=mix(H,h,w)}else H*=1-w}
  }
  oE+=E;oH+=H;
}
function fibroD(x,y,px,amt,o,dep){ // collagen of a capsule or fascia, parallel to the surface: in layer coordinates where the shape records distance along its outline, otherwise from its distance field
  const sh=o&&(o.nx?o:o.sh);
  if(sh&&sh.cs)fibroL(sarc(sh,x/1000,y/1000)*1000,dep,px,amt);else if(sh)fibroP(x,y,px,amt,sh,dep);else fibro(x,y,px,amt,0);
}
function smusNucleus(x,i,j,dx,dy,a,px){
  const h=nucl(dx,dy,a,1.4,fbC,fbS,px,1.75,0.3);
  return cellEdge&&(h>0||cellTry)&&x===gX&&!cellAsk(i,j,52,dx,dy,a,1.4,fbC,fbS)?0:h
}
function smusF(x,y,px,cell){ // smooth muscle (or, with cell set, a cellular spindle-cell stroma) whose bundles follow the same directions as the collagen around it
  let E=cell?0.62:0.78,H=cell?0.085:0.05;   // (H: what the nuclei come to when they cannot be told apart)
  if(px>4&&px<390)E+=0.083*sstep(4,8,px)*lowGrain(x,y);
  if(px<12){const d=det(px,3,12);E+=0.26*(fibTex(x,y)-0.5)*d;
    if(px<5){const w=det(px,2,5),sz=cell?13:19,oc=cell?0.6:0.5,a=cell?5.2:7.5;
      voro2(x,y,sz,0.9,52);const d2=vF2,bx=wDx,by=wDy,bi=wI,bj=wJ;let h=0;
      if(h2(vI,vJ,53)<oc&&vF<a+1.5){const dx=vDx,dy=vDy;fibDir(x-dx,y-dy);h=smusNucleus(x,vI,vJ,dx,dy,a,px)}
      if(d2<a+1.5&&h2(bi,bj,53)<oc){fibDir(x-bx,y-by);h=mx(h,smusNucleus(x,bi,bj,bx,by,a,px))}
      H=mix(H,h,w)}}
  oE+=E;oH+=H;
}
function vesselRing(x,y,px,dx,dy,r,R,wall,sd){ // a small artery or vein cut across, centred (dx,dy) away: blood, endothelium, smooth muscle round it
  const Rl=R-wall;
  if(r<Rl-1.2){blood(x,y,px);return}
  const th=atan2(dy,dx),w=det(px,1.5,5);
  if(r<Rl+1.2){oE+=0.5;oH+=0.06+mix(0.25,w?wallRow(th,Rl,mx(4,Math.round(TAU*Rl/17)),r-Rl,0.15,4.3,0.92,px,1.9,0.2,sd,0.84):0,w);return}
  // The muscle lies in k rows. They wander, over the whole round and from place to place, but the outermost and the innermost keep to the borders of the coat.
  const k=mx(1,Math.round((wall-1.2)/5.5)),lw=(wall-1.2)/k,d=det(px,0.8,3);let t=(r-Rl-1.2)/lw;
  if(k>1&&w){
    const l=hyp(dx,dy)||1,near=k>2?vnoise(abs(th)*r/52+(sd&31),t*lw/23,17668)-0.5:0;
    t+=mn(3,0.16*k)*(vnoise(1.3*dx/l+2+(sd&63),1.3*dy/l+2,17664)-0.5)*sin(PI*c01(t/k))+mn(0.9,0.17*k)*near*mn(1,2*mx(0,mn(t,k-t)))
  }
  const li=mn(k-1,mx(0,floor(t))),rc=Rl+1.2+(li+0.5)*lw,b=mn(1.25,lw*0.4);
  oE+=0.8+(d?0.18*d*(vnoise(t*lw/2.5+1.9*vnoise(x/21,y/19,17665),abs(th)*rc/34+(sd&63),17666)-0.5):0);
  oH+=0.08+mix(0.12,w?wallRow(th,rc,mx(3,Math.round(TAU*rc/20)),(t-li-0.5)*lw,mx(0,0.5*lw-b-0.3),6.3,b,px,1.75,0.3,sd+7*li+3,0.88,k>3?rc:undefined):0,w)
}
function fibMus(x,y,px,t,amt){ // fibromuscular stroma: smooth muscle where t > 0.5, collagen elsewhere, easing from one into the other; both follow the same field
  const w=sstep(0.44,0.56,t);
  if(w<=0){fibro(x,y,px,amt,0);return}
  if(w>=1){smusF(x,y,px,0);return}
  const e0=oE,h0=oH;fibro(x,y,px,amt,0);const e1=oE-e0,h1=oH-h0;oE=e0;oH=h0;smusF(x,y,px,0);
  oE=e0+mix(e1,oE-e0,w);oH=h0+mix(h1,oH-h0,w);
}
// ----- stroma -----
// Fibre direction is set at the nodes of a coarse grid and turns smoothly from node to node. Each node carries its own wavy fibre texture in its
// own rotated frame; a pixel blends the four around it, so bundles sweep and interweave in every direction with no seam and no preferred axis,
// and a fibroblast or muscle nucleus lies along the fibre that passes through its own centre.
const FBL=140,ftLow=0.2245,ftC=new Float64Array(4),ftS=new Float64Array(4);let ftI=1e9,ftJ=1e9;
function fibFrames(x,y){const i=floor(x/FBL),j=floor(y/FBL);if(i===ftI&&j===ftJ)return;ftI=i;ftJ=j;
  for(let k=0;k<4;k++){const a=i+(k&1),b=j+(k>>1),t=4.7*vnoise(a*FBL/1500+0.31,b*FBL/1500+0.77,901)+1.6*vnoise(a*FBL/420,b*FBL/420,902);ftC[k]=cos(t);ftS[k]=sin(t)}}
let stL=0;
function streaks(u,v,s){ // value noise whose rows are staggered, so that streaks along u do not begin and end side by side. stL: the same, straight from row to row
  const j=floor(v),f=v-j,a=u+0.618034*j,i=floor(a),b=a+0.618034,k=floor(b);let p=a-i,q=b-k;p=p*p*(3-2*p);q=q*q*(3-2*q);
  const m=h2(i,j,s),n=h2(k,j+1,s),r=m+(h2(i+1,j,s)-m)*p,t=n+(h2(k+1,j+1,s)-n)*q;stL=r+(t-r)*f;return r+(t-r)*f*f*(3-2*f)}
// A cleft between the fibres is a place where one of the four textures is low (stL, which draws it out to a point at both ends). It narrows where
// that texture gives way to the next: the threshold falls with its weight, just so that there are as many clefts between the nodes as at them.
let ftGap=0;   // how far the point last asked for lies in a cleft (0..1)
function fibTex(x,y){ // streaky fibre texture in 0..1
  fibFrames(x,y);
  const fx=x/FBL-ftI,fy=y/FBL-ftJ,sx=fx*fx*(3-2*fx),sy=fy*fy*(3-2*fy),q=5*vnoise(x/260,y/260,903),A=7+13*vnoise(x/330,y/330,907);
  let n=0,ww=0;ftGap=0;
  for(let k=0;k<4;k++){const w=((k&1)?sx:1-sx)*((k>>1)?sy:1-sy);if(w<0.004)continue;
    const c=ftC[k],sn=ftS[k],u=x*c+y*sn,v=y*c-x*sn+A*sin(u/43+q)+4*sin(u/15.3+2.1*q);
    n+=w*(streaks(u/64,v/5.5,904+((ftI+k)&1)+2*((ftJ+(k>>1))&1))-0.5);ww+=w*w;
    if(stL<ftLow){const f=ftLow*w**0.4;if(stL<f)ftGap=mx(ftGap,sstep(f,f/2,stL))}}
  return 0.5+n/sqrt(ww);
}
function fibDir(x,y){ // unit vector (fbC,fbS) along the fibres at a point: the nearest node's direction, tilted by the local wave
  fibFrames(x,y);
  const k=(x/FBL-ftI>0.5?1:0)+(y/FBL-ftJ>0.5?2:0),c=ftC[k],sn=ftS[k],u=x*c+y*sn,q=5*vnoise(x/260,y/260,903),A=7+13*vnoise(x/330,y/330,907);
  const m=-(A/43*cos(u/43+q)+4/15.3*cos(u/15.3+2.1*q)),l=hyp(1,m);fbC=(c-sn*m)/l;fbS=(sn+c*m)/l;
}
function fibPw(x,y){return 10*vnoise(x/110,y/110,916)+3*vnoise(x/24,y/24,917)}
function fibroP(x,y,px,amt,sh,dep){ // collagen parallel to a surface known only by its distance field: the fibres are level lines of depth, gently waved
  let E=px>4?fibFar(px,amt,0.0112,0.0023,0.0083):amt,H=FIBH;
  if(px>8&&px<390)E*=1+0.135*sstep(8,20,px)*lowGrain(x,y);
  if(px<20){const d=det(px,4,20),p=dep+fibPw(x,y),wv=3*vnoise(x/70,y/70,904),n=0.6*vnoise(p/5,wv,905)+0.4*vnoise(p/3.1+17.3,9.1-wv,906);
    E*=1+d*((n-0.5)*0.62+(vnoise(x/11,y/11,908)-0.5)*0.25);if(n<0.24)E*=1-d*0.55*sstep(0.24,0.14,n);
    if(px<5){voro(x,y,36,0.9,909);const w=det(px,2,5);
      if(h2(vI,vJ,910)<0.45*fibFew){let h=0;
        if(vF<8.5){const dx=vDx,dy=vDy,sx=x-dx,sy=y-dy; // the nucleus lies across the gradient of depth at its own centre
          const gx=(sdf(sh,(sx-4)/1000,sy/1000)-sdf(sh,(sx+4)/1000,sy/1000))*1000+fibPw(sx+4,sy)-fibPw(sx-4,sy);
          const gy=(sdf(sh,sx/1000,(sy-4)/1000)-sdf(sh,sx/1000,(sy+4)/1000))*1000+fibPw(sx,sy+4)-fibPw(sx,sy-4),l=hyp(gx,gy)||1;
          h=nucl(dx,dy,6.5,1.25,-gy/l,gx/l,px,1.9,0.15);
          if(cellEdge&&(h>0||cellTry)&&x===gX&&!cellAsk(vI,vJ,909,dx,dy,6.5,1.25,-gy/l,gx/l))h=0}
        H=mix(H,h,w)}else H*=1-w}
  }
  oE+=E;oH+=H;
}
function septum(x,y,px,b,nx,ny,amt,hw,lobular){ // a thin fibrous septum along a Voronoi border (this point is b from it, normal nx,ny; half-width hw): fibres and nuclei run along it
  let E=amt,H=FIBH;
  if(px<20){const d=det(px,4,20),sg=nx>0||nx===0&&ny>0?1:-1,t=sg*(y*nx-x*ny),n=vnoise(t/60,sg*b/4.5+3*vnoise(t/90,0.5,921),922);
    E*=1+d*((n-0.5)*0.6+(vnoise(x/11,y/11,908)-0.5)*0.2);
    if(px<5){voro(x,y,30,0.9,923);const w=det(px,2,5);let h=0;
      if(h2(vI,vJ,924)<0.45){
        const dx=vDx,dy=vDy,i=vI,j=vJ;
        if(lobular){ // At a branching septum take one direction for the entire fibroblast nucleus.
          if(vF<8.5){fatLobule(x-dx,y-dy);if(vBS<hw-3.5){h=nucl(dx,dy,6,1.2,-vNy,vNx,px,1.9,0.15);if(fibN&&px<CELL_PX&&(h>0||cellTry)&&!cellAsk(i,j,923,dx,dy,6.6,1.9,-vNy,vNx))h=0}}
        }else if(abs(b+nx*dx+ny*dy)<hw-1.6)h=nucl(dx,dy,6,1.2,-ny,nx,px,1.9,0.15);
      }
      H=mix(H,h,w)}}
  oE+=E;oH+=H;
}
