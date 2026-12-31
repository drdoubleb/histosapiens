// ===== cirrhosis =====
// Nodules of regenerating hepatocytes between bands of scar. The lattice of nodules replaces that of the lobules, so there are no central veins at
// the middle and no portal tracts at the corners. The plates are two cells thick here and there and run in no common direction. Each septum holds
// what is left of the tracts: arteries, thin-walled channels that carry the blood past the nodules, a few ducts, ductules along the edge and
// lymphocytes. The hepatocytes are those of a lattice of their own, because the plates differ from the normal ones.
//   cirS: um inside a nodule (negative in a septum)       cirI, cirJ: which nodule
const CRN=2050,CRC=22.6;
let cirS=0,cirI=0,cirJ=0;
function crNodule(x,y){
  const X=x+420*(vnoise(x/1900,y/1800,8901)-0.5)+130*(vnoise(x/520,y/560,8902)-0.5),Y=y+420*(vnoise(x/1750,y/1900,8903)-0.5)+130*(vnoise(x/560,y/510,8904)-0.5);
  unitBorder(X,Y,CRN,0.92,8905,520,1);
  cirI=vI;cirJ=vJ;
  // Bands of scar differ in width. Some nodules are split by a thin septum.
  const w=26+150*sstep(0.36,0.86,vnoise(x/860,y/810,8906))+34*vnoise(x/170,y/160,8907);
  let d=vBS-w;
  if(h2(cirI,cirJ,8908)<0.62){
    const t=TAU*h2(cirI,cirJ,8909),u=vDx*cos(t)+vDy*sin(t)+190*(vnoise(x/600,y/560,8910)-0.5)+85*wave(x/330+4,y/310)+38*wave(y/118+9,x/126)+(h2(cirI,cirJ,8911)-0.5)*420;
    d=mn(d,abs(u)-(9+26*vnoise(x/210,y/230,8912)))}
  // Hepatocytes and collagen interlock along the edge
  return cirS=d+46*(vnoise(x/124,y/113,8918)-0.5)+17*(vnoise(x/41,y/38,8913)-0.5)+7*(vnoise(x/14,y/15,8914)-0.5)
}
// ----- plates without a common direction -----
// The sinusoids are the winding gaps between islands of cells. size: um from island to island, wide: half the width of a gap.
// Returns um inside an island. The same field serves cirrhosis, focal nodular hyperplasia, adenoma and the better-differentiated carcinomas.
// stretch: how many times longer than wide the islands are, along the direction turn. gaps: 0 where every island stands alone, larger where the
// gaps are more often interrupted, so that the plates join.
function trabecula(x,y,size,wide,seed,stretch=1,turn=0,gaps=0){
  const c=cos(turn),s=sin(turn),a=x*c+y*s,b=y*c-x*s;netBend(a,b,size,stretch);const u=netU,v=netV;
  unitBorder(u,v,size,0.92,seed,size*0.13,1);
  // Across the long islands the measure is that of the slide, at their ends it is squeezed.
  const k=stretch>1?hyp(vNx/stretch,vNy):1;
  pltI=vI;pltJ=vJ;pltB=vB/k;pltX=vDx*stretch*c-vDy*s;pltY=vDx*stretch*s+vDy*c;pltE=(vNx/stretch*c-vNy*s)/k;pltF=(vNx/stretch*s+vNy*c)/k;pltN=0;
  const K=2*(seed&15);pltR=vBS/k;pltK=pltR-wide*(1-gaps+(1+2*gaps)*(vnoiseK(K,x/27,y/25,seed+1)-0.5)*1.5+0.8*gaps*(vnoiseK(K+1,x/90,y/85,seed+2)-0.5));
  pltG=1;if(gP>2.9&&pltK<0.6+gP/2)netSlope(a,b,u,v,size,stretch,k);
  return pltK
}
let netU=0,netV=0;
function netBend(a,b,size,stretch){
  const X=a/stretch,Y=b+2.6*size*wave(a/(7.3*size)+17,b/(8.1*size));
  netU=X+0.34*size*wave(X/size*0.9,Y/size*0.9)+0.13*size*wave(Y/size*2.1+9,X/size*2.1);
  netV=Y+0.40*size*wave(Y/size*0.9+31,X/size*0.9)+0.17*size*wave(X/size*2.1+57,Y/size*2.1)
}
// How much the depth changes in a um across the sinusoid. Where a bend has pulled the net apart it is little, and the sinusoid much wider than its depth says.
// (From nearer by sheetSharp measures it.)
function netSlope(a,b,u,v,size,stretch,k){
  const h=0.05*size,m=vNx,n=vNy;netBend(a+h,b,size,stretch);const p=(netU-u)*m+(netV-v)*n;netBend(a,b+h,size,stretch);
  pltG=hyp(p,(netU-u)*m+(netV-v)*n)/h/k
}
// Which island was asked for last, um to its border, open or not, the direction of that (pltE, pltF), and the way from its middle.
// pltN: 1 for the second of two nets that share a tumor. pltU, pltV: the island of the other one. pltR: um from the middle of the channel, pltK: from its wall, pltG: see netSlope
let pltG=1,pltI=0,pltJ=0,pltB=0,pltE=1,pltF=0,pltX=0,pltY=0,pltN=0,pltU=0,pltV=0,pltR=0,pltK=0;
// ----- a sheet of hepatocytes on a lattice of its own -----
// T: what the tissue is like: size (um from cell to cell), seed, room(x,y): um of free plate around a place, nuc: half the size of a nucleus.
// crowd: how blue the nuclei make it from farther off, grain: how clearly they still show there. net: how wide the plates are
// vary(x,y): how many times larger the nuclei are at a place, nucleoli: the share of cells around a pseudogland that have one, bile: see plugFind.
// shC, shD: slot number of the cell and the distance from its middle; shB: um to the next cell. A nucleus stands only where there is room for it.
let shI=0,shJ=0,shB=0,shX=0,shY=0,shR=0,shN=0;
function sheetCell(x,y,T){
  const X=x+1.5*wave(x*0.079+11,y*0.079),Y=y+1.5*wave(y*0.079+57,x*0.079);
  unitBorder(X,Y,T.size,0.72,T.seed);
  shI=vI;shJ=vJ;shB=vB;shX=vDx;shY=vDy
}
let shT=null;   // whose cells are drawn
// The sinusoids run between the cells, so a cell belongs to one island and ends at its border, where that is open as well as where it is closed. What
// reaches beyond goes to the nearest cell there. An island without a cell of its own is one, and so is the end of a long island, more than homeFar sizes from
// any other. shBare: 1 in such a cell. T.bed: the plates, T.room if not given.
// Slots: 3 is 1 if the cell has a nucleus or its middle in a plate, 4 and 5 its site, 6 and 7 its island, 8 and 9 that of the second net
const homeFar=1.6;
let shHome=null,shBare=0,soI=1e9,soJ=1e9,soT=null,soAge=-1,soN=0;const soK=new Int32Array(25),soD=new Float64Array(25);
function homeFind(a,b,A,p){
  const T=shT,i=a-T.seed*HEPOWN,j=b,h=hi(i,j,T.seed),X=(i+0.5+((h&65535)/65536-0.5)*0.72)*T.size,Y=(j+0.5+((h>>>16)/65536-0.5)*0.72)*T.size,k=hepAt(hepSheets,a,b,sheetPlace),N=hepSheets.a,z=N[k+3];
  let u=N[k+4],v=N[k+5];
  if(!z){u=X;v=Y;for(let n=0;n<4;n++){const U=u+1.5*wave(u*0.079+11,v*0.079),V=v+1.5*wave(v*0.079+57,u*0.079);u+=X-U;v+=Y-V}}
  if((T.bed||T.room)(u,v)<2.4&&!z)return;
  A[p+3]=1;A[p+4]=X;A[p+5]=Y;A[p+6]=pltN?pltU:pltI;A[p+7]=pltN?pltV:pltJ;A[p+8]=pltN?pltI:pltU;A[p+9]=pltN?pltJ:pltV
}
// Call it when the plates have just been asked for at this place. d: the depth there
function sheetHome(x,y,T,d){
  const X=x+1.5*wave(x*0.079+11,y*0.079),Y=y+1.5*wave(y*0.079+57,x*0.079),S=T.size,i=floor(X/S),j=floor(Y/S),I=pltI,J=pltJ,s=pltN?8:6,D=soD,own=T.seed*HEPOWN;
  if(!shHome)shHome=hepTable(256,10);
  const A=shHome.a;shT=T;
  if(i!==soI||j!==soJ||T!==soT||soAge!==cellAge){
    for(let c=0;c<9;c++)soK[c]=hepAt(shHome,i+c%3-1+own,j+floor(c/3)-1,homeFind);
    soI=i;soJ=j;soT=T;soAge=cellAge;soN=9}
  let m=-1,e=1e9,b=pltB;
  for(;;){
    for(let c=0;c<soN;c++){
      const k=soK[c];D[c]=1e9;if(!A[k+3]||A[k+s]!==I||A[k+s+1]!==J)continue;
      const u=X-A[k+4],v=Y-A[k+5],f=D[c]=u*u+v*v;if(f<e){e=f;m=c}}
    if(soN>9||e<1.29*S*S)break;
    // The nearest may lie beyond the squares around this one.
    for(let c=0;c<25;c++){const g=c%5-2,h=floor(c/5)-2;if(g*g>1||h*h>1)soK[soN++]=hepAt(shHome,i+g+own,j+h,homeFind)}}
  // Across a closed border the way in um, as in sheetSharp
  if(b<1.8&&d>0.3){const bed=T.bed||T.room,f=(P,Q)=>{bed(P,Q);return pltI===I&&pltJ===J?pltB:-pltB};regKeep();const g=hyp(f(x+0.5,y)-b,f(x,y+0.5)-b)/0.5;regBack();b/=mx(0.3,g)}
  const far=m<0?99:sqrt(e)-homeFar*S;b=mn(b,abs(far));
  if(far>0){shI=3e5+(I&4095);shJ=J;shB=b;shX=pltX;shY=pltY;shBare=1;return}
  const M=soK[m];
  for(let c=0;c<soN;c++)if(c!==m&&D[c]<1e8){const k=soK[c],u=A[k+4]-A[M+4],v=A[k+5]-A[M+5],f=0.5*(D[c]-e),g=u*u+v*v;if(f*f<b*b*g)b=f/sqrt(g)}
  shBare=0;shI=A[M]-own;shJ=A[M+1];shB=b;shX=X-A[M+4];shY=Y-A[M+5]
}
function sheetPlace(a,b,A,p){
  const T=shT,i=a-T.seed*HEPOWN,j=b,h=hi(i,j,T.seed),X=(i+0.5+((h&65535)/65536-0.5)*0.72)*T.size,Y=(j+0.5+((h>>>16)/65536-0.5)*0.72)*T.size;
  // back through the bend of the borders
  let u=X,v=Y;for(let n=0;n<4;n++){const U=u+1.5*wave(u*0.079+11,v*0.079),V=v+1.5*wave(v*0.079+57,u*0.079);u+=X-U;v+=Y-V}
  const r=T.nuc*(T.vary?T.vary(u,v):1)*(0.86+0.30*h2(i,j,T.seed+3));
  // Most nuclei have plenty of room where they are.
  const free=mn(T.room(u,v),pltB),I=pltI,J=pltJ;sheetCell(u,v,T);
  if(free>1.4*r+1.5&&shI===i&&shJ===j&&shB>r+0.5){A[p+3]=r;A[p+4]=u;A[p+5]=v;return}
  // The others start a step away from the wall.
  const need=mx(0,mn(6,1.2*r+1-free));
  if(need){const f=(P,Q)=>{const e=T.room(P,Q);return mn(e,pltI===I&&pltJ===J?pltB:-pltB)},p=f(u+1.5,v)-f(u-1.5,v),q=f(u,v+1.5)-f(u,v-1.5),l=hyp(p,q);if(l>0.3){u+=need*p/l;v+=need*q/l}}
  fitInside(u,v,r,0.94,1,0,(P,Q)=>{if(T.room(P,Q)<=0.9||pltB<=0.9||pltI!==I||pltJ!==J)return false;sheetCell(P,Q,T);return shI===i&&shJ===j&&shB>0.35},4,0.70*r);
  A[p+3]=fitR;A[p+4]=u+fitX;A[p+5]=v+fitY
}
function sheetNucleus(x,y,px,T,dens,ves){
  // in the middle of its cell, moved off the wall where the plate is thin
  shT=T;const i=shI,j=shJ,k=hepAt(hepSheets,i+T.seed*HEPOWN,j,sheetPlace);
  const A=hepSheets.a;shR=A[k+3];if(!shR){shN=0;return 0}
  const dx=x-A[k+4],dy=y-A[k+5],z=h2(i,j,T.seed+4),q=T.atypia||0;
  if(dx*dx+dy*dy>1.5*shR*shR+4*px){shN=0;return 0}
  if(px<CELL_PX&&cellEdge&&!cellAsk(i,j,T.seed+5,dx,dy,shR,shR*0.94,1,0)){shN=0;return 0}
  const t=PI*z,c=cos(t),s=sin(t),n=nucl(dx*c+dy*s,dy*c-dx*s,shR,shR*(0.95-0.22*q*h2(j,i,T.seed+4)),1,0,px,dens*(1+q*(z-0.5)),ves);
  shN=nM;return n
}
let hepSheets=null;
// The cytoplasm, borders and sinusoids of such a sheet. d: um inside the island, w: how much of the fine detail is drawn. Leaves hepE and hepH.
// The bends of a net stretch it in places, and the depth in its plates then grows too slowly. At the wall of a sinusoid it is turned back into um, or the
// edge would be blurred there. The outline stays where it was. Beyond these limits the depth is as it was, and it meets them without a step.
// plate(x,y): the depth d as a function of the place
function sheetSharp(x,y,px,d,plate){
  // (From farther off the edge is as wide as a pixel. There only one that is blurred more than twice is worth the looks.)
  const near=px<1.9,w=mx(0.6,(0.65+px/2)/(1+1.3*det(px,1,3))),h=mx(1.6,w),l=near?0.8:0.5;if(d>h||d<-w||px>3)return d;
  // The first look goes towards the nearest border. There the depth changes most, and it mostly settles the matter.
  const i=pltI,j=pltJ,b=pltB,p=pltX,q=pltY,n=pltN,s=pltU,t=pltV,E=pltE,F=pltF,u=(plate(x+0.5*E,y+0.5*F)-d)/0.5,g=abs(u)<l?hyp(u,(plate(x-0.5*F,y+0.5*E)-d)/0.5):1;
  pltI=i;pltJ=j;pltB=b;pltX=p;pltY=q;pltN=n;pltU=s;pltV=t;pltE=E;pltF=F;return g<l?mx(-w,mn(h,d*(near?1:l)/mx(0.16*(near?1:l),g))):d
}
// From farther off. A pixel that holds c of one thing (e, h) and the rest of another (E, H) lets the light of both through, so its stain is not the mean of
// theirs. Leaves it in hepE and hepH. (The numbers are those of cR and cG in 09_api.js.)
function lightMix(E,H,e,h,c){
  if(c<=0){hepE=E;hepH=H;return}
  lightStain((1-c)*exp(-0.65*H-0.045*E)+c*exp(-0.65*h-0.045*e),(1-c)*exp(-0.70*H-0.85*E)+c*exp(-0.70*h-0.85*e))
}
// The share of a pixel that a disc with the radius r takes, d um from its middle. Together they make up its area.
function discShare(d,r,px){
  const a=r+px/2;return d>=a?0:px<2*r?mn(1,(a-d)/px)*r*r/(r*r+px*px/12):3*(a-d)*r*r/(a*a*a)
}
// The share of a pixel that fat droplets take, where they are smaller than it. They stand on a lattice (size S, jitter, seed). drop(i,j): the radius of one,
// 0 for none. They are kept for a while: the place, the seed, the radius and the middle.
const dropT=new Float64Array(4096*6).fill(1e9);
function fatCover(x,y,px,S,jit,seed,drop){
  const T=dropT,i=floor(x/S-0.5),j=floor(y/S-0.5);let c=0;
  for(let n=0;n<4;n++){
    const p=i+(n&1),q=j+(n>>1),k=((p&63)+((q&63)<<6))*6;
    if(T[k]!==p||T[k+1]!==q||T[k+2]!==seed){T[k]=p;T[k+1]=q;T[k+2]=seed;if((T[k+3]=drop(p,q))>0){hepSeed(p,q,S,jit,seed);T[k+4]=hepX;T[k+5]=hepY}}
    if(T[k+3]>0)c+=discShare(hyp(x-T[k+4],y-T[k+5]),T[k+3],px)}
  return mn(1,c)
}
// The same for a marker m, where the share c of the pixel holds none
function stainOpen(m,c){return c>0&&m>0.1?-Math.log((1-c)*exp(-1.6*m)+c)/1.6:m*(1-c)}
// The unevenness that is left of plates and cells where even the plates are no longer seen, on H&E and in the stains
function stainGrain(x,y,px){return px<24||px>200||!hepLumen(hepStain)?1:1+(px<48?0.50:0.42*det(px,60,200))*speck(x/27,y/27)}
function farGrain(x,y,px){return px<24||px>200?0:(px<48?0.30:0.16*det(px,60,200))*speck(x/27,y/27)}
// The sheets where a pixel is wider than most sinusoids. Each takes its true share of the pixel, and the nuclei are discs in the middle of their cells as
// long as single cells still count: up to 6 um per pixel, up to 12 where they are crowded. So a picture looks like the one from nearer by with its pixels
// put together. The plates fade where they are hardly wider than a pixel (T.net: how wide they are).
function sheetFar(x,y,px,T,d,E0,H0){
  const l=mx(0.12,pltG),open=mn(1,(d<pltK-0.05?aa(-d/l,px):line(pltR/l,mx(0,pltR-d)/l,px))*(1+0.13*sstep(7,16,px))),   // (a wide pixel also holds part of the next one)
    grain=px<(T.crowd>1.5?12:6);let tone=1;
  // (Up to 12 um per pixel single cells still count, beyond that their mean. The stains do the same.)
  shB=99;shX=shY=shI=shJ=shN=shR=0;hepNuc=0;hepOpen=open;let known=false;
  if((grain||hepStain>5&&px<12)&&d>-2-0.6*px){sheetCell(x,y,T);known=true;tone=1+0.13*(h2(shI,shJ,T.seed+6)-0.5)}
  // (the light in red and green, as in lightMix. c: the share of nuclei)
  if(!T.dark)sheetDark(T);
  const E=(E0+0.093*speck(x/20,y/20)-0.042)*tone,all=PI*T.nuc*T.nuc/T.size/T.size,
    c=grain?known?mix(all,discShare(hyp(shX,shY),T.nuc,px),det(px,8,24)):0:all*(1+(px<24?(T.crowd>1.5?0.4:1)*speck(x/19,y/19):0)),
    r=exp(-0.65*H0-0.045*E)*(1+c*T.dark[0]),g=exp(-0.70*H0-0.85*E)*(1+c*T.dark[1]);
  if(known&&grain)hepNuc=c;   // (for the stains)
  if(open>0.5)gLab='Hepatic sinusoid';
  lightStain(r+(SHLR-r)*open,g+(SHLG-g)*open);return det(px,0.75*T.net,1.5*T.net)
}
// The light that a nucleus takes away
function sheetDark(T){const h=T.dens*(T.grain||0.84);T.dark=[exp(0.0045-0.65*h)-1,exp(0.085-0.70*h)-1]}
// The mean of a sheet, from the same parts, where even its plates are no longer seen. open: the share of its sinusoids (measured in the close view)
function sheetTone(T,open,E0,H0){
  if(!T.dark)sheetDark(T);
  const E=E0-0.042,n=PI*T.nuc*T.nuc/T.size/T.size,r=exp(-0.65*H0-0.045*E)*(1+n*T.dark[0]),g=exp(-0.70*H0-0.85*E)*(1+n*T.dark[1]);
  lightStain(r+(SHLR-r)*open,g+(SHLG-g)*open)
}
const LUMR=exp(-0.65*0.024-0.045*0.135),LUMG=exp(-0.70*0.024-0.85*0.135);   // an empty sinusoid
const SHLR=exp(-0.65*0.125-0.045*0.13),SHLG=exp(-0.70*0.125-0.85*0.13);   // one with its lining
function lightStain(r,g){r=-Math.log(r);g=-Math.log(g);hepH=(0.85*r-0.045*g)/0.521;hepE=(g-0.70*hepH)/0.85}   // what lets that much light through
function sheetDraw(x,y,px,T,d,E0,H0){
  if(px>2.9)return sheetFar(x,y,px,T,d,E0,H0);
  const w=det(px,3,12),cells=det(px,1.8,3.6),fine=det(px,0.6,1),open=aa(-d*(1+1.3*det(px,1,3)),px+1.3),lining=line(abs(d-0.6),0.44,px+0.84);
  let n=0,tone=1,edge=0,m=0.11*(T.crowd||1);shB=99;shI=shJ=shN=shR=0;
  if((cells||hepStain>5)&&d>-2-0.6*px){
    shBare=0;if(cells)sheetHome(x,y,T,d);else sheetCell(x,y,T);
    if(cells&&!shBare)n=sheetNucleus(x,y,px,T,T.dens||1.55,T.ves||0.85);
    tone=1+0.13*(h2(shI,shJ,T.seed+6)-0.5);edge=fine*line(shB,0.40,px+0.3)*sstep(0.4,2.2,d)}
  hepOpen=open;hepNuc=cells?mn(1,shN):0;
  let e=(E0+0.093*speck(x/20,y/20)-0.042*sstep(0.8,2.9,px))*tone+0.27*edge-0.10*hepNuc*cells,h=H0+mix(m,n,cells)+0.1*lining+0.09*edge;
  if(open>0.5)gLab='Hepatic sinusoid';
  hepE=mix(e,0.135,open);hepH=mix(h,0.024,open);return w
}
let hepOpen=0,hepNuc=0;
// Flat endothelial nuclei and red cells along the gaps. room(X,Y): um inside an island.
let slRoom=null,slSeed=0,slOcc=0,slLoad=null;   // what sheetSinus was last asked for
function liningFind(a,j,A,p){ // endothelium: a site near a wall moves onto it
  const room=slRoom,i=a-slSeed*HEPOWN;if(h2(i,j,slSeed+1)>slOcc)return;
  hepSeed(i,j,11.5,0.8,slSeed);const X0=hepX,Y0=hepY;let X=X0,Y=Y0;
  let D=room(X,Y),u=0,v=0;if(abs(D)>7.5)return;
  for(let n=0;n<3&&(!n||abs(D)>0.1);n++){
    u=room(X+1,Y)-room(X-1,Y);v=room(X,Y+1)-room(X,Y-1);const l=hyp(u,v);if(l<0.5)return;u/=l;v/=l;
    const s=mx(-5,mn(5,-D*2/l));X+=u*s;Y+=v*s;D=room(X,Y)}
  if(abs(D)>0.35)return;
  if(hyp(X-X0,Y-Y0)>5.6||room(X-1.7*u,Y-1.7*v)>-0.4)return;
  A[p+3]=1;A[p+4]=X;A[p+5]=Y;A[p+6]=u;A[p+7]=v
}
function sinusRed(X,Y,i,j){
  const room=slRoom;if(h2(i,j,slSeed+8)>(slLoad?slLoad(X,Y):0.40))return 0;const D=room(X,Y);if(D>-1.7)return 0;
  const u=room(X+1,Y)-room(X-1,Y),v=room(X,Y+1)-room(X,Y-1),l=hyp(u,v)||1;redC=-v/l;redS=u/l;return mn(3,-D)
}
function sheetSinus(x,y,px,d,room,seed,occ,plump,load){ // d: um inside an island at (x,y). load(X,Y): the share of places with a red cell, 0.4 if not given
  if(px>3.6||d>6.5+px)return;
  slRoom=room;slSeed=seed;slOcc=occ||0.62;slLoad=load;
  const w=det(px,2,3.6),i0=floor(x/11.5),j0=floor(y/11.5),own=seed*HEPOWN,A=hepLining.a;
  for(let m=hepRound(hepLining,i0+own,j0,liningFind,8),n=0;m;n++,m>>=1){
    if(!(m&1))continue;
    const i=i0+n%3-1,j=j0+floor(n/3)-1,q=hepAt(hepLining,i+own,j,liningFind),ex=x-A[q+4],ey=y-A[q+5];if(ex*ex+ey*ey>30)continue;
    const u=A[q+6],v=A[q+7],g=h2(i,j,seed+2),l=(plump?3.7:3.3)+0.9*g,t=(plump?1.25:0.95)+0.3*g;
    if(cellEdge&&px<CELL_PX&&!cellAsk(i,j,seed,ex,ey,l,t,v,-u))continue;
    const k=nucl(ex*v-ey*u,ex*u+ey*v+0.5,l,t,1,0,px,1.8,0.25);if(k>0)hepH=mx(hepH,hepH*(1-nM)+k*w)}
  if(hepOpen>0.02){const r=redRow(x,y,px,7.4,0.6,seed+7,3.3,sinusRed);if(r>0){oR+=1.38*r*hepOpen*w;hepE*=1-0.6*r}}
}
let hepLining=null;
function sheetTables(){if(!hepSheets){hepSheets=hepTable(256,6);hepLining=hepTable(128,9)}}
// ----- the septa -----
// Profiles in the scar: arteries, dilated thin-walled veins and ducts, each whole or absent. cirK: which (1 vein, 2 duct, 3 artery), cirG: um outside it.
let cirK=0,cirG=0,cirU=0,cirV=0,cirR=0,cirH=0;
const CRP=128;
function crProfile(x,y){
  cirK=0;cirG=99;
  const i0=floor(x/CRP),j0=floor(y/CRP);
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const i=i0+a,j=j0+b,k=hepAt(hepBodies,i,j,(p,q,A,m)=>{
      hepSeed(i,j,CRP,0.7,8921);const X=hepX,Y=hepY,z=h2(i,j,8922),d=mn(-crNodule(X,Y),crTumor(X,Y));let kind=z<0.40?1:z<0.56?2:z<0.80?3:0;
      if(!kind)return;
      let r=kind===1?9+20*h2(i,j,8923):kind===2?12.5+3*h2(i,j,8923):10+8*h2(i,j,8923);r=mn(r,mn(d-7,cellInr(i,j,CRP,0.7,8921)-2));
      if(r<(kind===1?8:kind===2?12:10))return;
      A[m+3]=kind;A[m+4]=r;A[m+5]=X;A[m+6]=Y;A[m+7]=h2(j,i,8924)}),A=hepBodies.a;
    if(!A[k+3])continue;
    const u=x-A[k+5],v=y-A[k+6],kind=A[k+3],t=PI*A[k+7],c=cos(t),s=sin(t),U=(u*c+v*s)*(kind===1?0.80:1),V=(v*c-u*s)*(kind===1?1.22:1),g=hyp(U,V)-A[k+4];
    if(g<cirG){cirG=g;cirK=kind;cirU=U;cirV=V;cirR=A[k+4];cirH=(i*7919+j*104729)&0xffff}}
}
function crStrand(x,y,d,near){const a=mx(0,near)+2,b=mx(0,-d)+4;return 46*a/(a+b)+0.35*mn(b,120)+15*vnoise(x/44,y/39,8931)+4.5*vnoise(x/14,y/15,8932)}
function crStrandAt(x,y){crProfile(x,y);return crStrand(x,y,crNodule(x,y),cirG)}
// The lymphocytes and ductules of a septum. d: um inside a nodule, so negative here.
// Where lymphocytes gather: 0 to 1 in soft-edged clouds about s um across. more: a larger number leaves fewer of them.
function cloud(x,y,s,more){return sstep(more,more+0.42,0.72*wave(x/s+31,y/s)+0.42*wave(y/(0.41*s)+7,x/(0.41*s))+0.2*wave(x/(0.17*s),y/(0.17*s)+3))}
function crLoad(x,y){return 0.05+0.70*cloud(x,y,120,-0.06)}
function septalCord(x,y,d,near,share){
  bnX=bnY=0;
  const deep=30*bsN(x/20,y/19,8941,1)-3,sx=bnX*30/20,sy=bnY*30/19,cut=vnoise(x/29,y/27,8942)-1+share;
  if(cut<-0.25||d>-1.5||d<-46)return -99;
  const m=abs(-d-deep)/sqrt(1+sx*sx+sy*sy),c=mn(near-5,-d-1);drM=m;drL=mn(1.7,11*(vnoise(x/14,y/13,8945)-0.60));
  return c<-3?-99:mn(cordShape(m,4.3+1.1*vnoise(x/23,y/22,8944)+mx(0,drL),cut,c),c)
}
const crCordAt=(x,y)=>{const d=crNodule(x,y);crProfile(x,y);return septalCord(x,y,d,cirG,0.36)};
// Lymphocytes on a lattice of their own. load(X,Y): the share of places that hold one, free(X,Y): um of room.
let rcLoad=null,rcFree=null,rcSeed=0;   // what roundCells was last asked for
function roundFind(a,j,A,m){
  const S=6.2,seed=rcSeed,i=a-seed*HEPOWN;hepSeed(i,j,S,0.78,seed);const X=hepX,Y=hepY,own=h2(i,j,seed+1);if(own>=rcLoad(X,Y)||rcFree(X,Y)<3.1)return;
  // Of two that would cover each other the one with the smaller number stays.
  for(let v=-1;v<=1;v++)for(let u=-1;u<=1;u++)if(u||v){hepSeed(i+u,j+v,S,0.78,seed);if(hyp(hepX-X,hepY-Y)<4.1&&h2(i+u,j+v,seed+1)<own)return}
  A[m+3]=h2(i,j,seed+2)<0.10?2:1;A[m+4]=2.8;A[m+5]=X;A[m+6]=Y
}
function roundCells(x,y,px,load,free,seed,tint=0.42){ // tint: how dark they are together from farther off
  const w=det(px,1.4,3.9);
  if(w<1)oH+=(1-w)*tint*load(x,y)*stipple(x,y,px);
  if(!w)return 0;
  rcLoad=load;rcFree=free;rcSeed=seed;
  const i0=floor(x/6.2),j0=floor(y/6.2),own=seed*HEPOWN,A=hepCells.a;let c=0;
  for(let m=hepRound(hepCells,i0+own,j0,roundFind,7),n=0;m;n++,m>>=1){
    if(!(m&1))continue;
    const i=i0+n%3-1,j=j0+floor(n/3)-1,k=hepAt(hepCells,i+own,j,roundFind);
    if(hyp(x-A[k+5],y-A[k+6])<6+px){imK[c]=k;imP[c]=i;imQ[c++]=j}}
  return c?imDraw(x,y,c,px,w):0
}
// um between a place in the scar and the carcinoma or the vein that it has grown into
function crTumor(x,y){return hepMass==='hcc'?mn(massGap(x,y),-hccVein(x,y)):999}
function crSeptum(x,y,px,d,raw){ // raw: d before the capsule, the porta or a mass has changed it
  gLab='Fibrous septum';
  if(px<CELL_PX)cellEdge=true;
  if(px<60)crProfile(x,y);else{cirK=0;cirG=99}
  if(cirG<0){
    if(cirK===1){portalVenule(cirU,cirV,px,cirG+cirR,cirR,cirH);gLab='Septal vein';if(hepStain)hepVenous(cirG);return}
    if(cirK===2){ductRing(cirU,cirV,cirG+cirR,cirR,px,cirH);if(hepStain)hepBiliary(0.94*aa(cirG+cirR-5,px));return}
    septalArtery(x,y,px,cirU,cirV,cirG+cirR,cirR,cirH);return}
  const g=septalCord(x,y,raw,cirG,0.36);
  if(g>0){cordDraw(x,y,px,g,crCordAt,8946);if(hepStain)hepBiliary(0.94);return}
  fibroF(x,y,px,0.72,crStrand(x,y,d,cirG),crStrandAt,1,1,hepMass==='hcc'&&crTumor(x,y)<40?(X,Y)=>5.4+crTumor(X,Y):null);hepCollagen(1);
  roundCells(x,y,px,crLoad,(X,Y)=>{const e=mn(-crNodule(X,Y),crTumor(X,Y));crProfile(X,Y);return mn(mn(e,cirG),-crCordAt(X,Y))},8951)
}
// An artery in a scar, with one to three layers of muscle
function septalArtery(x,y,px,u,v,r,R,h){
  gLab='Septal artery';
  vesselRing(x,y,px,u,v,r,R,mx(4.4,0.42*R),h);
  if(hepStain)oMarker=hepStain===1?0.18*sstep(R-2,R,r):hepStain===2?0.16:hepStain===9?0.95*bandC(r,0.58*R-1.6,0.58*R+1.4,px+0.3):0
}
// ----- cirrhosis as a whole -----
const CRT={size:CRC,net:33,seed:8961,nuc:3.75,ves:0.85,dens:1.6,room:(x,y)=>mn(crNodule(x,y),crBed(x,y))};
// One direction in each nodule, bent on the way. (cirI and cirJ come from crNodule at the same place.)
function crBedIn(x,y,i,j){return trabecula(x,y,33,2.9,8971,1.9,PI*h2(i,j,8972),0.34)}
function crBed(x,y){crNodule(x,y);return crBedIn(x,y,cirI,cirJ)}
function cirrhosis(x,y,px,dep,sh,o){
  if(!hepBodies)hepTables();sheetTables();
  if(dep<40){gLab="Glisson's capsule";upperCapsule(x,y,px,0.75,o,dep);hepCollagen(1);return}
  if(sh<0){portalSheath(x,y,px);hepCollagen(0.95);return}
  const raw=crNodule(x,y);let d=raw;
  if(dep<120)d=mn(d,dep-40+30*(vnoise(x/200,y/210,8915)-0.5));
  if(sh<160)d=sMin(d,sh-6,50);
  if(hepMass==='hcc'){
    d=sMin(d,massGap(x,y)-25-120*vnoise(x/900,y/820,8917),60);
    if(px<200){if(hccVein(x,y)>0){hccVeinDraw(x,y,px);return}if(hvG>-400)d=sMin(d,-hvG-34,40)}}
  if(px>=60){ // the share of scar, in light
    const t=aa(d,1+0.8*px),far=det(px,300,1200);
    crFar(x,y,px,mix(0.83,t,far));return}
  if(d<0){crSeptum(x,y,px,d,raw);return}
  gLab='Regenerative nodule';
  if(px>=24){crFar(x,y,px,1);return}
  crParenchyma(x,y,px,d,CRT)
}
function crFar(x,y,px,t){
  gLab=t>0.5?'Regenerative nodule':'Fibrous septum';sheetTone(CRT,0.179,1.02+0.10*(vnoise(x/900,y/850,8916)-0.5),0.115);
  oE+=mix(0.62,hepE+0.8*farGrain(x,y,px),t);oH+=mix(0.13,hepH,t);if(px<230)oE+=0.12*lowGrain(x,y)*sstep(16,64,px)*det(px,60,230);
  if(hepStain)oMarker=mix(hepStain===1?0.86:hepStain===2?0.34:hepStain===6?0.17:hepStain===9?0.10:0,sheetMean(x,y)*stainGrain(x,y,px),t)
}
function sheetMean(x,y){return hepStain===1?0.012:hepStain===2?0.075:hepStain===11?0.64:hepStain===12?0.55:hepStain===13?0.42:hepStain===8?0.01+0.62*sstep(0.62,0.72,vnoise(x/170,y/160,8992)):hepStain===9?0.05:0.006}
function crParenchyma(x,y,px,d,T){
  const i=cirI,j=cirJ,b=crBedIn(x,y,i,j),D=mx(-9,b<d+1?sheetSharp(x,y,px,b,(X,Y)=>crBedIn(X,Y,i,j)):d+1),w=sheetDraw(x,y,px,T,D,1.02+0.10*(vnoise(x/900,y/850,8916)-0.5),0.115);
  sheetSinus(x,y,px,D,(X,Y)=>crNodule(X,Y)<6?9:crBedIn(X,Y,cirI,cirJ),8981,0.62);
  oE+=hepE;oH+=hepH;
  if(hepStain)sheetStain(x,y,px,D,w,d,crBed)
}
// Normal reactions of hepatocytes in a sheet. bed: the field of the sinusoids, for the fibers along them.
function sheetStain(x,y,px,d,w,edge,bed){
  const s=hepStain,q=px<12?h2(shI,shJ,8991):0.5,solid=1-hepOpen,grain=secDetail?0.10*secDetail*speck(x/1.7,y/1.8):0,mean=sheetMean(x,y);let m=0;
  if(s===1)m=0.10*line(abs(d),0.3,px+0.2)*det(px,0.6,2);
  else if(s===2){const t=det(px,4,8);m=mix(0.075,sheetFiber(x,y,px,d,bed),t)}
  else if(s===6)m=0;
  else if(s===8){const z=sstep(0.62,0.72,vnoise(x/170,y/160,8992));m=px<12?q<0.9*z?0.8*(1+0.5*grain)*(1-0.25*hepNuc):0.012:0.012+0.71*z}
  else if(s===9)m=0.62*sstep(60,10,edge)*line(abs(d-0.2),0.5,px+0.2);
  else if(s===11)m=0.74+0.16*(q-0.5)+grain+0.18*hepNuc;
  else if(s===12)m=(0.62+0.22*(q-0.5)+grain)*(1-0.25*hepNuc);
  else if(s===13)m=albuminDots(x,y,px,0.80+0.2*(q-0.5),hepNuc);
  if(s>9)m=px>2.9?stainOpen(m,hepOpen):m*solid;
  oMarker=mix(mean,m,w)
}
function sheetFiber(x,y,px,d,bed){
  if(abs(d)>2.6+px)return 0;
  // It starts from the depth before sheetSharp. (Beside a septum the field ends, and is 9.)
  const b=bed(x,y),u=bed(x+0.7,y)-bed(x-0.7,y),v=bed(x,y+0.7)-bed(x,y-0.7),g=mx(0.45,hyp(u,v)/1.4),n=vnoise(x/7,y/6.4,8703);
  return line(abs((b===9?d:b)/g-0.1),0.24+0.26*n,px+0.1)*(0.62+0.5*n)
}
