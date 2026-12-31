// ===== hepatocellular adenoma and focal nodular hyperplasia =====
// Two of the four benign nodules at the site of the carcinoma, in a normal liver. Both are made of near-normal hepatocytes on the sheets of
// 08liver_cirrhosis.js. The adenoma (HNF1A-inactivated) is fatty and has vessels but no portal tracts. The hyperplasia is divided by a scar.
const HCA='Hepatocellular adenoma · ',FNH='Focal nodular hyperplasia · ';
// um inside the plates of either, before they meet those of the liver
function hbPlate(x,y,path){return path==='fnh'?mn(fnBed(x,y),fnS+1):path==='iha'?ihClosed(x,y,ihTract(x,y)):path==='bhca'?catBed(x,y):sMax(hcaBed(x,y),1.6-hcaFat(x,y),2.5)}
// ----- adenoma -----
function hcaBed(x,y){
  // (18 and 30: so that hepatocytes lie in the middle of the views that all masses share)
  const u=x+18+300*wave(x/1500,y/1400)+90*wave(y/520+3,x/560)+22*wave(y/118+5,x/131),v=y+30+300*wave(y/1450+7,x/1550)+90*wave(x/540+21,y/510)+22*wave(x/126+11,y/113);
  return trabecula(u,v,33,2.8,9301,1.35,0.7,0.27)
}
// Fresh bleeding in the middle of the nodule: um inside the pool of blood
function hcaBleed(x,y){
  const p=(x+94900)/1650,q=(y-579700)/980,r=hyp(p,q);if(r>1.6)return -900;
  return (1-r)*980+330*wave(x/420+5,y/390)+150*wave(y/145+9,x/150)+52*wave(x/47,y/45+4)
}
function hcaFatty(x,y){return 0.60+0.40*wave(x/640+12,y/610)+0.24*wave(y/230+40,x/245)}
function hcaFat(x,y){return benignFat(x,y,hcaFatFind)}
// um outside the nearest fat droplet. find: places one on a lattice of 27 um, or none
function benignFat(x,y,find){
  const S=27,i0=floor(x/S),j0=floor(y/S),A=hepFats.a;let g=99,r=0;
  for(let m=hepRound(hepFats,i0,j0,find,7),n=0;m;n++,m>>=1)if(m&1){const q=hepAt(hepFats,i0+n%3-1,j0+floor(n/3)-1,find),d=hyp(x-A[q+4],y-A[q+5])-A[q+3];if(d<g){g=d;r=A[q+3]}}
  fatR=r;return g<8?g:99
}
// The droplet over what is there: f um from its edge. From farther off it takes its share of the pixel.
function fatOver(f,r,px){
  const c=px>2.9?discShare(f+r,r,px):aa(-f,px);if(px>2.9)lightMix(hepE,hepH,0.012,0.004,c);else{hepE=mix(hepE,0.012,c);hepH=mix(hepH,0.004,c)}
  if(c>0.5)gLab='Fat droplet';return c
}
function hcaDrop(i,j){hepSeed(i,j,27,0.76,9311);return h2(i,j,9312)<hcaFatty(hepX,hepY)?mn(cellInr(i,j,27,0.76,9311)-0.5,2.6+12*h2(j,i,9312)**1.3):0}
function hcaFatFind(i,j,A,s){
  const S=27;hepSeed(i,j,S,0.76,9311);const X=hepX,Y=hepY,z=h2(i,j,9312);
  if(z>=hcaFatty(X,Y))return;
  const D=massIn(X,Y,'hca');unpaired(X,Y,560,9321,0.62,9,27,0.55);
  const r=mn(mn(cellInr(i,j,S,0.76,9311)-0.5,2.6+12*h2(j,i,9312)**1.3),mn(D-4,mn(unG-4,-hcaBleed(X,Y)-6)));
  if(r<2.4)return;A[s+3]=r;A[s+4]=X;A[s+5]=Y
}
// The plates close around the droplets.
function hcaPlate(x,y){return hmJoined(sMax(hcaBed(x,y),1.6-hcaFat(x,y),2.5),x,y,massIn(x,y,'hca'))}
function hcaSheet(x,y){const p=hcaPlate(x,y);unpaired(x,y,560,9321,0.62,9,27,0.55);return mn(p,unG+1.5)}
function hcaFree(x,y){const f=hcaFat(x,y),d=mn(mn(hcaPlate(x,y),f+0.6),massIn(x,y,'hca'));unpaired(x,y,560,9321,0.62,9,27,0.55);return mn(mn(d,unG-3),-hcaBleed(x,y)-2)}
const HCAT={size:23.4,net:33,seed:9331,nuc:3.55,ves:0.80,dens:1.5,room:hcaFree,bed:hcaSheet};
function hcaTumor(x,y,px,D){
  const bl=hcaBleed(x,y),E0=0.83+0.10*(vnoise(x/300,y/280,9332)-0.5);
  gLab='Hepatocellular adenoma';
  if(px>=24){
    sheetTone(HCAT,0.167,E0,0.10);lightMix(hepE,hepH,0.012,0.004,0.185*c01(hcaFatty(x,y)));
    oE+=hepE+farGrain(x,y,px);oH+=hepH;if(px<230)oE+=0.12*lowGrain(x,y)*sstep(16,64,px)*det(px,60,230);
    const b=aa(bl,1+0.6*px);if(b>0){oE*=1-b;oH*=1-b;oR+=0.95*b;if(b>0.5)gLab=HCA+'hemorrhage'}
    if(hepStain)oMarker=(1-b)*benignMean(0,1)*stainGrain(x,y,px);return}
  if(bl>0){blood(x,y,px);gLab=HCA+'hemorrhage';if(hepStain)oMarker=0;return}
  unpaired(x,y,560,9321,0.62,9,27,0.55);
  if(unG<0){unpairedDraw(x,y,px);return}
  const vs=unG,f=px<12?hcaFat(x,y):99,fr=fatR,d=sheetSharp(x,y,px,mn(hmJoined(sMax(hcaBed(x,y),1.6-f,2.5),x,y,D),vs+1.5),hcaSheet),
    w=sheetDraw(x,y,px,HCAT,d,E0,0.10);
  if(hepOpen<0.5)gLab=HCA+'hepatocytes';
  hepE+=0.25*line(D-0.3,0.38,px+0.3)*det(px,0.6,1);
  sheetSinus(x,y,px,d,(X,Y)=>{if(hcaBleed(X,Y)>-7||massIn(X,Y,'hca')<4.4)return 9;const p=hcaPlate(X,Y);if(abs(p)<8){unpaired(X,Y,560,9321,0.62,9,27,0.55);if(unG<7)return 9}return p},9341,0.60);
  // Sinusoids run full of blood beside the hemorrhage
  if(bl>-420&&hepOpen>0.02&&px<4)oR+=1.0*hepOpen*rbcM(x,y,px,9342,0.55*sstep(-420,-40,bl));
  if(f<px+0.6)hepNuc*=1-fatOver(f,fr,px);
  if(px>=12){const c=fatCover(x,y,px,27,0.76,9311,hcaDrop);lightMix(hepE,hepH,0.012,0.004,c);hepOpen=1-(1-hepOpen)*(1-c)}
  oE+=hepE;oH+=hepH;
  if(hepStain)benignStain(x,y,px,d,w,0,mn(f,vs)<0?0:1,vs,D,hcaPlate)
}
// ----- focal nodular hyperplasia -----
// The central scar and its rays. fnS: um outside them, negative inside. fnI, fnJ: the nodule. fnC: that distance in the middle of the nearest band,
// so that it is negative only where there is one.
const FNX=-93350,FNY=578700,FNR=[0.35,6900,300, 1.45,5200,240, 2.35,6600,280, 3.35,7600,320, 4.35,5600,260, 5.35,6400,250];
let fnS=0,fnI=0,fnJ=0,fnC=0,fsX=NaN,fsY=NaN;   // (fsX, fsY: the last place asked. What was found there is still in the registers.)
function fnScar(x,y){
  if(x===fsX&&y===fsY)return fnS;
  const p=x-FNX+330*(vnoise(x/1100,y/1000,9401)-0.5)+90*(vnoise(x/330,y/310,9402)-0.5),q=y-FNY+330*(vnoise(x/1000,y/1100,9403)-0.5)+90*(vnoise(x/310,y/330,9404)-0.5),r=hyp(p,q);
  // Every band of scar thins out on its way and ends before the edge of the lesion. off: um by which all of it shrinks in the last stretch, so that the
  // edge never cuts across a corner where bands meet
  const D=massIn(x,y,'fnh'),near=sstep(30,950,D),off=70*(1-sstep(5,240,D));let d=r-520,core=99;
  for(let k=0;k<18;k+=3){
    const c=cos(FNR[k]),s=sin(FNR[k]),l=FNR[k+1],u=p*c+q*s,v=q*c-p*s+260*sin(u/1300+k),t=mx(0,mn(l,u));
    if(u<-400)continue;
    const w=(FNR[k+2]+20)*(1-(t/l)**0.62)*near-20+14*near,e=hyp(v,u-t);if(e<w+150)core=mn(core,-w);
    d=sMin(d,e-w,220)}
  // Finer septa divide the segments into nodules. Some of them stop short.
  unitBorder(p,q,1750,0.88,9405,240,1);fnI=vI;fnJ=vJ;
  const w=(60*vnoise(x/700,y/640,9406)-1)*near-9;fnC=mn(core,-w)+off;d=sMin(d,vBS-w,60)+off;
  fsX=x;fsY=y;return fnS=d+13*(vnoise(x/39,y/41,9407)-0.5)+7*(vnoise(x/14,y/15,9408)-0.5)
}
// Thick-walled arteries of the scar, some of them large and lopsided
const FNPT=330;
let fvG=0,fvU=0,fvV=0,fvR=0,fvH=0,fvK=0;
function fnVessel(x,y){
  fvG=99;fvK=0;const i0=floor(x/FNPT),j0=floor(y/FNPT);
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const i=i0+a,j=j0+b,k=hepAt(hepBodies,i,j,(m,n,A,s)=>{
      hepSeed(i,j,FNPT,0.6,9411);const X=hepX,Y=hepY,z=h2(i,j,9412);if(z>0.86)return;
      const r=mn(mn(18+110*h2(i,j,9413)**1.6,-fnScar(X,Y)-9),cellInr(i,j,FNPT,0.6,9411)-4);if(r<13)return;
      A[s+3]=z<0.66?1:2;A[s+4]=r;A[s+5]=X;A[s+6]=Y;A[s+7]=h2(j,i,9412)}),A=hepBodies.a;
    if(!A[k+3])continue;
    const u=x-A[k+5],v=y-A[k+6],t=PI*A[k+7],c=cos(t),s=sin(t),U=(u*c+v*s)*0.92,V=(v*c-u*s)*1.09,g=hyp(U,V)-A[k+4];
    if(g<fvG){fvG=g;fvU=U;fvV=V;fvR=A[k+4];fvK=A[k+3];fvH=(i*7919+j*104729)&0xffff}}
}
function fnBedIn(x,y,i,j){return trabecula(x,y,33,2.9,9424,1.7,PI*h2(i,j,9422),0.36)}   // (seeds of nets that are used together differ in their last four bits: see unitBorder)
function fnBed(x,y){fnScar(x,y);return fnBedIn(x,y,fnI,fnJ)}
function fnPlate(x,y){const b=fnBed(x,y),s=fnS,D=massIn(x,y,'fnh');return D>HMJ?mn(b,s+1):hmJoined(mn(b,s+1),x,y,D)}
function fnFree(x,y){const p=fnPlate(x,y);fnScar(x,y);return mn(mn(p,fnS),massIn(x,y,'fnh'))}
const FNT={size:23.2,net:33,seed:9431,nuc:3.7,ves:0.85,dens:1.55,room:fnFree,bed:fnPlate};
// The artery that fnVessel or ihTract has found. Its lumen lies off the middle, so the coat is thicker on one side. It is drawn as an even one, stretched.
function thickArtery(x,y,px,lab){
  const r=fvG+fvR,W=fvR*0.52,wall=fvR*(0.52+0.14*cos(atan2(fvV,fvU)-fvH)),q=r<fvR-wall?r*(fvR-W)/(fvR-wall):fvR-(fvR-r)*W/wall,m=q/(r+1e-6);
  vesselRing(x,y,px,fvU*m,fvV*m,q,fvR,W,fvH);
  // Collagen and loose matrix part the muscle of the thickened wall.
  if(r>fvR-wall+2){const k=0.75*sstep(0.45,0.66,vnoise(x/19,y/17,9444));oE=mix(oE,0.52,k*0.7);oH*=1-0.6*k}
  gLab=lab;
  if(hepStain)oMarker=hepStain===1?0.30*sstep(0.45,0.66,vnoise(x/19,y/17,9444))+0.15:hepStain===2?0.16:hepStain===9?0.95*bandC(r,fvR-wall-1.6,fvR-wall+1.4,px+0.3):0
}
const fnCordAt=(x,y)=>{const d=fnScar(x,y);fnVessel(x,y);return septalCord(x,y,d,fvG,0.80)};
function fnStrand(x,y,d,near){const a=mx(0,near)+2,b=mx(0,-d)+4;return 52*a/(a+b)+0.35*mn(b,160)+17*vnoise(x/52,y/47,9441)+4.5*vnoise(x/14,y/15,9442)}
function fnStrandAt(x,y){const d=fnScar(x,y);fnVessel(x,y);return fnStrand(x,y,d,fvG)}
function fnTumor(x,y,px,D){
  const s=fnScar(x,y),i=fnI,j=fnJ,scar=sstep(-2,-10,fnC),E0=1.0+0.08*(vnoise(x/500,y/470,9443)-0.5);gLab='Focal nodular hyperplasia';
  if(px>=24&&(px>=60||s>0)){
    const t=aa(s,1+0.8*px);sheetTone(FNT,0.174,E0,0.115);
    oE+=mix(0.60,hepE+farGrain(x,y,px),t);oH+=mix(0.15,hepH,t);if(px<230)oE+=0.12*lowGrain(x,y)*sstep(16,64,px)*det(px,60,230);if(t<0.5)gLab=FNH+'scar';
    if(hepStain)oMarker=mix(hepStain===1?0.84:hepStain===2?0.32:hepStain===6?0.34:hepStain===9?0.10:0,benignMean(1,s)*stainGrain(x,y,px),t);return}
  if(s<0){
    fnVessel(x,y);
    if(fvG<0){
      if(fvK===2){portalVenule(fvU,fvV,px,fvG+fvR,fvR,fvH);gLab=FNH+'vein';if(hepStain)hepVenous(fvG);return}
      thickArtery(x,y,px,FNH+'thick-walled artery');return}
    const g=septalCord(x,y,s,fvG,0.80);
    if(g>0){cordDraw(x,y,px,g,fnCordAt,9451);if(hepStain)hepBiliary(0.94);return}
    gLab=s<-150?FNH+'central scar':FNH+'fibrous septum';if(px<CELL_PX)cellEdge=true;
    fibroF(x,y,px,0.66,fnStrand(x,y,s,fvG),fnStrandAt,1);hepCollagen(1);
    roundCells(x,y,px,(X,Y)=>0.05+0.55*cloud(X,Y,105,-0.05)*sstep(-150,-15,fnScar(X,Y)),(X,Y)=>{const e=-fnScar(X,Y);fnVessel(X,Y);return mn(mn(e,fvG),-fnCordAt(X,Y))},9462);return}
  const d=sheetSharp(x,y,px,hmJoined(mn(fnBedIn(x,y,i,j),s+1),x,y,D),fnPlate),w=sheetDraw(x,y,px,FNT,d,E0,0.115);
  if(hepOpen<0.5)gLab=FNH+'hepatocytes';
  hepE+=0.25*line(D-0.3,0.38,px+0.3)*det(px,0.6,1);
  const bed=(X,Y)=>{fnScar(X,Y);return fnS<6||massIn(X,Y,'fnh')<4.4?9:fnPlate(X,Y)};
  sheetSinus(x,y,px,d,bed,9471,0.62);
  oE+=hepE;oH+=hepH;
  if(hepStain)benignStain(x,y,px,d,w,1,1,s,D,bed,scar)
}
// ----- the four in special stains -----
// k: 0 the fatty adenoma, 1 the hyperplasia, 2 the inflammatory adenoma, 3 the one with activated beta-catenin. s: um to the nearest vessel or scar
// Glutamine synthetase in the hyperplasia: broad fields that keep away from the septa and run together like the lands of a map
function fnMap(x,y,s,soft=14){return sstep(-soft,soft,s-mx(95,150+330*wave(x/420+8,y/400)+150*wave(y/150+3,x/160))+46*(vnoise(x/46,y/43,9482)-0.5))}
function benignMean(k,s){const t=hepStain;return t===1?0.012:t===2?0.075:t===6?0.004:t===8?(k===1?0.74*fnMap(gX,gY,s,40):k===3?0.69:0.02):t===9?(k===1?0.03:0.06):t===11?(k?0.64:0.46):t===12?(k?0.52:0.012):t===13?(k?0.42:0.31):t===16?catMean()+(k===3?0.35*catHot(gX,gY):0):t>13&&k===2?0.86*acuteMean(gX,gY,t):t===14?0.03:0.005}
// The acute-phase proteins of the inflammatory adenoma: CRP in nearly every cell, serum amyloid A in broader patches
function acuteMean(x,y,t){ihPatch(x,y);return t===14?0.57+0.34*ihS:0.49+0.80*ihS}
function benignStain(x,y,px,d,w,k,solidHere,s,D,bed,scar=1){
  const t=hepStain,one=px<12,q=one?h2(shI,shJ,9491):0.5,solid=(1-hepOpen)*solidHere,grain=secDetail?0.10*secDetail*speck(x/1.7,y/1.8):0;let m=0;
  if(t===1)m=0.10*line(abs(d),0.3,px+0.2)*det(px,0.6,2);
  else if(t===2)m=mix(0.075,sheetFiber(x,y,px,d,bed),det(px,4,8))*solidHere;
  else if(t===6){const p=k===1||k===2?(k===1?0.5:0.12)*sstep(46,8,s)*scar:0;m=one?q<p?0.35+0.3*q:0:0.45*p}
  else if(t===8){
    // The whole cell takes the side of its middle.
    if(k===1){const X=x-shX,Y=y-shY,p=fnMap(X,Y,fnScar(X,Y));m=one?h2(shJ,shI,9492)<p?(0.86+0.2*(q-0.5)+grain)*(1-0.22*hepNuc):0.012:0.012+0.80*p}
    else if(k===3)m=((q<0.05?0.45:0.84)+(one?0.22*(h2(shJ,shI,9492)-0.5):-0.02)+grain)*(1-0.22*hepNuc);
    else m=one?q<0.6*sstep(30,6,s)?0.45+0.4*q:0.012:0.012+0.35*sstep(30,6,s)}
  else if(t===9)m=(k===1?0.80*sstep(130,20,s)*scar:0.85*mx(k?sstep(110,20,s):0,sstep(0.52,0.64,vnoise(x/150,y/140,9493)+(k===3?0.07:0))))*line(abs(d-0.2),0.55,px+0.2);
  else if(t===11)m=0.70+0.16*(q-0.5)+grain+0.18*hepNuc;
  else if(t===12)m=k?(0.62+0.22*(q-0.5)+grain)*(1-0.25*hepNuc):0.010;
  else if(t===13)m=albuminDots(x,y,px,0.80+0.2*(q-0.5),hepNuc);
  else if(t===16){const p=k===3?catHot(x-shX,y-shY):0;m=one?catCell(px,shB,d,q<p,grain):0.085+0.43*p}
  else if(t>13)m=k===2?mx(0.05,acuteMean(x-shX,y-shY,t)+(t===14?0.42:0.5)*(q-0.5)+grain)*(1-0.55*hepNuc):t===14?0.02+0.04*q:0.006;
  if(t>6&&t!==9)m=px>2.9?stainOpen(m,solidHere?hepOpen:1):m*solid;
  oMarker=mix(benignMean(k,s),m,w)
}
function hbTumor(x,y,px,D,path){
  if(!hepBodies)hepTables();sheetTables();
  if(path==='hca')hcaTumor(x,y,px,D);else if(path==='iha')ihTumor(x,y,px,D);else if(path==='bhca')catTumor(x,y,px,D);else fnTumor(x,y,px,D)
}
