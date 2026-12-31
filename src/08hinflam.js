// ===== inflammatory hepatocellular adenoma =====
// The third benign nodule at the site of the carcinoma, on the sheets of 08liver_cirrhosis.js and with helpers of 08hbenign.js. Its hepatocytes are
// near-normal. What marks it lies between them: patches of wide sinusoids, bands of collagen with thick arteries, ductules and lymphocytes but no bile
// duct of matching size, small foci of inflammation, and some fat.
const IHA='Inflammatory adenoma · ',IHS=1180,IHF=430;
let ihBands=null,ihSpots=null;
// ihG: um outside the nearest band, focus or single vessel. ihK: which of them (1, 2, 3).
// The nearest vessel is left in the registers of fnVessel. fvK: 1 thick artery, 2 vein, 3 small artery.
let ihG=0,ihK=0;
// ----- bands of collagen -----
// Each is a bent strand that thins out to both sides, sometimes with a branch, and a collar around every vessel that lies on or beside it.
// Slots: 4, 5 the middle, 6, 7 the direction, 8 a random number, 9, 10 how far it reaches to either side, 11 half its width, 12, 13 the direction of
// the branch, 14 its length, then the radius, the place along and across the band and the collar of each vessel, the thick artery first
const IHN=5;
function ihBandFind(i,j,A,s){
  if(h2(i,j,9511)>0.86)return;
  hepSeed(i,j,IHS,0.66,9512);const X=hepX,Y=hepY,D=massIn(X,Y,'iha');if(D<340)return;
  const R=20+46*h2(i,j,9513)**1.5,t=PI*h2(i,j,9515),z=h2(j,i,9515),most=D-110,long=h2(j,i,9514)<0.60?1:0.2,q=t+(z<0.5?1:-1)*(0.9+0.9*h2(i,j,9518));
  A[s+3]=1;A[s+4]=X;A[s+5]=Y;A[s+6]=cos(t);A[s+7]=sin(t);A[s+8]=z;
  A[s+9]=mn(most,R+30+long*(70+350*h2(i,j,9514)));A[s+10]=mn(most,R+30+long*(40+270*h2(i+3,j,9514)));A[s+11]=4+9*h2(i,j,9516);
  A[s+12]=cos(q);A[s+13]=sin(q);A[s+14]=h2(j,i,9518)<0.45?mn(most,R+60+190*h2(i+3,j,9518)):0;
  A[s+15]=R;A[s+18]=14+18*h2(j,i,9516);
  for(let n=1;n<IHN;n++){
    const k=s+15+4*n,p=h2(i+7*n,j,9517),r=n%2?9+20*p*p:8+9*p,f=TAU*h2(i,j+7*n,9517),e=1.16*(R+r)+7+46*h2(i+7*n,j+3,9517),U=e*cos(f),V=0.8*e*sin(f);let ok=1;
    for(let m=0;m<n;m++){const l=s+15+4*m;if(A[l]&&hyp(U-A[l+1],V-A[l+2])<1.17*(r+A[l])+5)ok=0}
    if(ok){A[k]=r;A[k+1]=U;A[k+2]=V;A[k+3]=5+8*h2(i+3,j+7*n,9517)}}
}
function ihPut(u,v,r,kind,h){const U=u*0.86,V=v*1.08,g=hyp(U,V)-r;if(g>=fvG)return false;fvG=g;fvU=U;fvV=V;fvR=r;fvK=kind;fvH=h;return true}
function ihStrand(t,n,L,w){const q=mn(1,abs(t)/L);return hyp(n,mx(0,abs(t)-L))-(w+6)*(1-q*q*q)+6}
function ihBand(x,y){
  ihG=299;ihK=0;fvG=99;fvK=0;itX=NaN;
  // (a band of the next square reaches into this one only near their border)
  const i0=floor(x/IHS),j0=floor(y/IHS),p=x/IHS-i0,q=y/IHS-j0,A=ihBands.a;let at=-1,T=0,N=0;
  for(let b=q<0.39?-1:0;b<=(q>0.61?1:0);b++)for(let a=p<0.39?-1:0;a<=(p>0.61?1:0);a++){
    const k=hepAt(ihBands,i0+a,j0+b,ihBandFind);if(!A[k+3])continue;
    const u=x-A[k+4],v=y-A[k+5];if(u*u+v*v>420000)continue;
    const z=A[k+8],t=u*A[k+6]+v*A[k+7],m=v*A[k+6]-u*A[k+7],n=m-42*(sin(t/165+9*z)-sin(9*z));let g=ihStrand(t,n,t>0?A[k+9]:A[k+10],A[k+11]);
    if(A[k+14]){const p=u*A[k+12]+v*A[k+13];if(p>0)g=sMin(g,ihStrand(p,v*A[k+12]-u*A[k+13]+30*sin(p/120),A[k+14],A[k+11]),24)}
    if(g<ihG){ihG=g;at=k;T=t;N=m}}
  if(at<0)return;
  ihK=1;
  if(T*T+N*N<90000){   // (all its vessels lie within 230 um of the middle)
    let c=0;for(let n=0;n<IHN;n++){const k=at+15+4*n;if(A[k]&&ihPut(T-A[k+1],N-A[k+2],A[k],n?n%2?2:3:1,floor(A[at+8]*60000)+77*n))c=A[k+3]}
    ihG=sMin(ihG,fvG-c,42)}
}
// ----- foci of inflammation and single vessels -----
// Slots: 3 kind (2 focus, 3 vessel), 4, 5 the middle, 6 the radius, 7, 8 the direction, 9 the collar of a vessel, 10 which vessel, 11 a random number
function ihSpotFind(i,j,A,s){
  const z=h2(i,j,9521),q=h2(j,i,9521),kind=z<0.30?2:z<0.52?3:0,r=kind===2?20+32*q**1.4:9+20*q*q;if(!kind)return;
  hepSeed(i,j,IHF,0.7,9522);const X=hepX,Y=hepY;if(massIn(X,Y,'iha')<r+90)return;
  ihBand(X,Y);if(ihG<r+42)return;
  const t=PI*h2(i,j,9523);A[s+3]=kind;A[s+4]=X;A[s+5]=Y;A[s+6]=r;A[s+7]=cos(t);A[s+8]=sin(t);A[s+9]=2.5+15*h2(j,i,9523)**2;A[s+10]=h2(i,j,9524)<0.5?3:2;A[s+11]=floor(65535*h2(j,i,9524))
}
// itX, itY: the last place asked. Everything found there is still in the registers.
let itX=NaN,itY=NaN;
function ihTract(x,y){
  if(x===itX&&y===itY)return ihG;
  ihBand(x,y);
  const i0=floor(x/IHF),j0=floor(y/IHF),p=x/IHF-i0,q=y/IHF-j0,A=ihSpots.a;
  // (240 um from its middle, the largest focus is 130 um away. Nothing depends on more than that.)
  for(let b=q<0.41?-1:0;b<=(q>0.59?1:0);b++)for(let a=p<0.41?-1:0;a<=(p>0.59?1:0);a++){
    const k=hepAt(ihSpots,i0+a,j0+b,ihSpotFind),kind=A[k+3];if(!kind)continue;
    const u=x-A[k+4],v=y-A[k+5];if(u*u+v*v>57600)continue;
    const e=kind===2?1.32:1.12,U=(u*A[k+7]+v*A[k+8])/e,V=(v*A[k+7]-u*A[k+8])*e,g=hyp(U,V)-A[k+6];
    if(kind===2){if(g<ihG){ihG=g;ihK=2;fvG=99;fvK=0}}
    else if(g-A[k+9]<ihG){ihG=g-A[k+9];ihK=3;fvG=g;fvU=U;fvV=V;fvR=A[k+6];fvK=A[k+10];fvH=A[k+11]}}
  if(ihG<130){
    // Hepatocytes and collagen interlock. A vessel is always covered. A focus has no border of its own: it frays out between the hepatocytes.
    const m=ihK===3?0.3:1,g=ihG+m*(27*(vnoiseK(32,x/71,y/66,9525)-0.5)+(ihK===2?52:17)*(vnoiseK(33,x/27,y/25,9526)-0.5)+(ihK===2?16:8)*(vnoiseK(34,x/10,y/11,9527)-0.5));ihG=fvK?mn(g,fvG-3):g}
  itX=x;itY=y;return ihG
}
// ----- the plates -----
// The course of the patches, for the last place asked. ihW: how wide the sinusoids are, 0 to 1. ihO: 1 where the plates have given way to a pool of
// packed blood. ihC: the share of red cells elsewhere in the lumens, few in one patch and many in the next. ihF: how fatty the cells are,
// ihN: the noise behind it, for a droplet can lie a little beyond the place where that falls to zero.
// ihS: how strongly the cells make acute-phase proteins, around 0
let ihX=NaN,ihY=NaN,ihZ=0,ihW=0,ihO=0,ihC=0,ihF=0,ihN=0,ihS=0;
function ihPatch(x,y){
  if(x===ihX&&y===ihY&&hepStain===ihZ)return;
  ihX=x;ihY=y;ihZ=hepStain;
  // (turned and bent, so that no edge follows the lattice of the noise)
  const u=0.8*x+0.6*y+250*wave(x/430+3,y/390)+70*wave(y/126+11,x/134),v=0.8*y-0.6*x+250*wave(y/410+9,x/380)+70*wave(x/131+17,y/122);
  ihW=sstep(0.47,0.64,0.72*vnoiseK(35,u/960,v/900,9501)+0.28*vnoiseK(36,v/330,u/350,9502));
  ihO=0;ihC=0.40;
  if(ihW>0){ihO=ihW*ihW*sstep(0.60,0.72,0.78*vnoiseK(37,v/185+70,u/170,9505)+0.22*vnoiseK(38,u/52,v/57,9510));ihC+=(0.07+0.62*sstep(0.52,0.72,vnoiseK(39,u/1150+9,v/1090,9504))-0.40)*ihW}
  ihN=0.7*vnoiseK(40,v/780+40,u/740,9507)+0.3*vnoiseK(41,u/230,v/250,9508);ihF=sstep(0.56,0.74,ihN)*(1-ihW);
  if(hepStain===14||hepStain===15)ihS=0.7*vnoise(u/680,v/640,9494)+0.3*vnoise(v/210,u/230,9495)-0.5
}
function ihNet(x,y){ihPatch(x,y);return trabecula(x,y,66,12+32*ihO,9503,1.5,0.9,0.5)+52*(1-ihW)}
// Call ihTract first: g is its result.
function ihBed(x,y,g){
  ihPatch(x,y);
  const t=ihW,u=x+240*wave(x/1400+31,y/1300)+85*wave(y/500+13,x/540)+26*wave(y/118+15,x/131),v=y+240*wave(y/1350+27,x/1450)+85*wave(x/520+41,y/490)+26*wave(x/126+21,y/113);
  const b=t>0?ihNet(x,y):0,a=trabecula(u,v,32,2.6,9541,1.3,2.2,0.38)+2.2*t-1.7*sstep(70,4,g);   // (last, for its islands are those of the cells)
  return t>0?sMin(a,b,9):a
}
function ihFat(x,y){ihPatch(x,y);return ihN>0.50?benignFat(x,y,ihFatFind):99}
function ihFatFind(i,j,A,s){
  const S=27;hepSeed(i,j,S,0.76,9311);const X=hepX,Y=hepY;
  ihPatch(X,Y);if(h2(i,j,9312)>=0.95*ihF-0.10)return;
  const D=massIn(X,Y,'iha'),r=mn(mn(cellInr(i,j,S,0.76,9311)-0.5,2.4+9*h2(j,i,9312)**1.6),mn(D-4,ihTract(X,Y)-5));
  if(r<2.4)return;A[s+3]=r;A[s+4]=X;A[s+5]=Y
}
let ihQ=99;   // um outside the nearest droplet of fat, at the place where ihClosed was last asked
function ihClosed(x,y,g){const b=mn(ihBed(x,y,g),g+1),f=ihQ=ihFat(x,y);return f<8?sMax(b,1.6-f,2.5):b}
function ihPlate(x,y){return hmJoined(ihClosed(x,y,ihTract(x,y)),x,y,massIn(x,y,'iha'))}
function ihFree(x,y){return mn(mn(ihPlate(x,y),ihFat(x,y)+0.6),massIn(x,y,'iha'))}
function ihWall(x,y){return ihTract(x,y)<6||massIn(x,y,'iha')<4.4?9:ihPlate(x,y)}
const IHT={size:23.4,net:33,seed:9537,nuc:3.75,ves:0.84,dens:1.55,room:ihFree,bed:ihPlate};
// ----- between the plates -----
const ihCordAt=(x,y)=>{const d=ihTract(x,y);return ihK===1?septalCord(x,y,d,fvG,0.64):-99};
const ihStrandAt=(x,y)=>{const d=ihTract(x,y);return fnStrand(x,y,d,fvG)};
// Lymphocytes: dense in the foci and in the cuffs of the arteries, fewer elsewhere in the bands, single in the sinusoids beside them and in the wide ones
function ihLoad(x,y){
  const g=ihTract(x,y);
  if(g>=0){ihPatch(x,y);return ihO>0.5?0.04:(0.55-0.30*sstep(0,0.4,ihW))*sstep(60,0,g)+0.05*sstep(0.05,0.4,ihW)}
  return ihK===2?0.82:mx(0.08+0.66*cloud(x,y,92,-0.02),fvK===1||fvK===3?0.92*sstep(40,9,fvG)*sstep(0.20,0.50,vnoise(x/64,y/61,9528)):0)
}
function ihRoom(x,y){const g=ihTract(x,y);return g<0?mn(mn(-g,fvG),-ihCordAt(x,y)):mn(-ihPlate(x,y),massIn(x,y,'iha')-4)}
function ihRed(x,y){ihPatch(x,y);return ihO>0.02?0:ihC}
function ihScar(x,y,px,s){
  if(fvG<0){
    if(fvK===2){portalVenule(fvU,fvV,px,fvG+fvR,fvR,fvH);gLab='Thin-walled vein';if(hepStain)hepVenous(fvG)}
    else if(fvK===1)thickArtery(x,y,px,IHA+'thick-walled artery');
    else{septalArtery(x,y,px,fvU,fvV,fvG+fvR,fvR,fvH);gLab='Unpaired artery'}
    return}
  if(ihK===2){
    gLab=IHA+'focus of inflammation';oE+=0.62+0.13*speck(x/3.1,y/2.8)*secFibre;oH+=0.09;if(hepStain)oMarker=0;return}
  if(ihK===1){
    const g=septalCord(x,y,s,fvG,0.64);
    if(g>0){cordDraw(x,y,px,g,ihCordAt,9549);if(hepStain)hepBiliary(0.94);return}
    ihTract(x,y)}
  gLab=ihK===1?IHA+'fibrous band':'Perivascular collagen';if(px<CELL_PX)cellEdge=true;
  fibroF(x,y,px,0.62,fnStrand(x,y,s,fvG),ihStrandAt,1);hepCollagen(1)
}
// The color of the plates from farther off. The wide sinusoids show as a pale or red net and then as a tint.
let ihE=0,ihH=0,ihR=0;
function ihPink(x,y){return 0.96+0.08*vnoise(x/500,y/470,9531)}
function ihTone(x,y,px){
  ihPatch(x,y);
  const k=det(px,18,44),p=ihO>0.5?1:0;let o=0,q=0.187;
  if(ihW>0){o=(0.34+0.3*ihO)*ihW*ihW;q=mix(mix(q,0.155,sstep(0,0.4,ihW)),0.29,sstep(0.82,1,ihW))+0.2*ihO;if(k){const n=aa(-ihNet(x,y),px);o=mix(o,n,k);q=mix(q,1-0.83*(1-n),k)}}
  sheetTone(IHT,q,ihPink(x,y),0.115);lightMix(hepE,hepH,0.012,0.004,0.10*ihF);ihE=hepE;ihH=hepH;ihR=o*(p?0.92*BLR:0.60*ihC);return o
}
// How dark the lymphocytes are from farther off. In a band much of the space is taken by vessels and ductules.
function ihTint(x,y){ihTract(x,y);return ihK===1?0.17:0.40}
function ihTables(){if(!ihBands){ihBands=hepTable(32,15+4*IHN);ihSpots=hepTable(64,12);retainGeometry('iha',()=>{ihBands=ihSpots=null})}}
function ihTumor(x,y,px,D){
  ihTables();
  gLab='Inflammatory hepatocellular adenoma';
  const s=ihTract(x,y);
  if(px>=24){ihFar(x,y,px,s);return}
  if(s<0){ihScar(x,y,px,s);roundCells(x,y,px,ihLoad,ihRoom,9545,ihTint(x,y));return}
  const c=ihClosed(x,y,s),f=ihQ,fr=fatR,d=sheetSharp(x,y,px,hmJoined(c,x,y,D),s<3?ihPlate:(X,Y)=>hmJoined(ihClosed(X,Y,s),X,Y,D)),w=sheetDraw(x,y,px,IHT,d,ihPink(x,y),0.115);
  if(hepOpen<0.5)gLab=IHA+'hepatocytes';else{ihPatch(x,y);if(ihW>0.4)gLab=IHA+(ihO>0.5?'pool of blood':'dilated sinusoid')}
  hepE+=0.25*line(D-0.3,0.38,px+0.3)*det(px,0.6,1);
  sheetSinus(x,y,px,d,ihWall,9551,0.62,0,ihRed);
  if(f<px+0.6)hepNuc*=1-fatOver(f,fr,px);
  if(hepOpen>0.02){
    ihPatch(x,y);const q=ihO,o=hepOpen;
    if(q>(px<4?0.02:0.5)){
      // The packed cells of a pool have their middle well inside it, and are drawn whole. The plasma between them takes its color gradually, so that
      // a pool has no edge within a lumen.
      const E=oE,H=oH,R=oR,Y=oY,l=gLab,k=det(px,1.35,4);
      blood(x,y,px,0,(X,Y,r)=>{ihPatch(X,Y);return ihO>0.62&&-ihPlate(X,Y)>r+0.2});
      oE=E;oH=H;oR=R+mx(0,oR-R-0.28*k*(1-sstep(0.10,0.95,q))-(q>0.5?0:(1-k)*BLR))*o;oY=Y+(oY-Y)*o;gLab=l}
    if(px>2&&q<=0.5){const E=hepE,H=hepH;ihTone(x,y,px);hepE=E;hepH=H;oR+=(1-det(px,2,3.6))*ihR}}
  oE+=hepE;oH+=hepH;
  if(hepStain)benignStain(x,y,px,d,w,2,f<0?0:1,s,D,ihPlate);
  // (elsewhere none can stand)
  ihPatch(x,y);if(s<75||ihW)roundCells(x,y,px,ihLoad,ihRoom,9545)
}
// From far off the bands and foci are dark spots.
function ihFar(x,y,px,s){
  const q=aa(-s,1+0.8*px),o=ihTone(x,y,px);let E=ihE,H=ihH,R=ihR;
  if(q){const l=ihLoad(x,y);E=mix(E,ihK===2?0.47:0.60,q);H=mix(H,0.13+ihTint(x,y)*l,q);R*=1-q;if(q>0.5)gLab=IHA+(ihK===2?'focus of inflammation':'fibrous band')}
  oE+=E+farGrain(x,y,px);oH+=H;oR+=R;if(px<230)oE+=0.12*lowGrain(x,y)*sstep(16,64,px)*det(px,60,230);
  if(hepStain)oMarker=mix(benignMean(2,s)*(1-o)*stainGrain(x,y,px),ihK===2?0:hepStain===1?0.84:hepStain===2?0.32:hepStain===6?0.20:hepStain===9?0.10:0,q)
}
