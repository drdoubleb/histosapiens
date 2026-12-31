// ===== hepatocellular adenoma with activated beta-catenin =====
// The fourth benign nodule at the site of the carcinoma, on the sheets of 08liver_cirrhosis.js. Its plates are one to three cells wide. In patches they
// widen and open into pseudoglands (08hcc.js), the nuclei grow a little larger and less even, or bile stays behind between the cells. It has vessels but
// no portal tracts, and neither fat nor inflammation.
const CAT='β-catenin-activated adenoma · ';
// How the growth changes across the tumor, 0 to 1 each: pseudoglands, atypia of the nuclei, and bile
function catGlandy(x,y){
  const u=0.8*x+0.6*y+250*wave(x/530+3,y/490),v=0.8*y-0.6*x+250*wave(y/510+9,x/500);
  return sstep(0.50,0.66,0.72*vnoiseK(42,u/1250,v/1150,9661)+0.28*vnoiseK(43,v/420,u/440,9662))
}
function catOdd(x,y){
  const u=0.6*x-0.8*y+260*wave(x/700+23,y/650),v=0.6*y+0.8*x+260*wave(y/690+29,x/720);
  return sstep(0.38,0.70,0.75*vnoiseK(44,u/1400,v/1300,9663)+0.25*vnoiseK(45,x/380,y/400,9664))
}
function catBile(x,y){
  const u=0.9*x+0.45*y+240*wave(x/640+37,y/600),v=0.9*y-0.45*x+240*wave(y/620+43,x/660);
  return sstep(0.52,0.70,0.70*vnoiseK(46,u/900,v/980,9665)+0.30*vnoiseK(47,x/250,y/260,9666))
}
// um inside the plates. Where there are pseudoglands a second, wider net takes the place of the first.
function catBed(x,y){
  const p=catGlandy(x,y),u=x+310*wave(x/1700+41,y/1500)+92*wave(y/520+33,x/560)+22*wave(y/121+35,x/127),v=y+310*wave(y/1600+47,x/1650)+92*wave(x/540+51,y/500)+22*wave(x/123+31,y/117),
    a=p<1?trabecula(u,v,43,2.5,9669,1.35,0.9,0.24):0,I=pltI,J=pltJ,B=pltB,X=pltX,Y=pltY,E=pltE,F=pltF;
  if(p<=0)return a;
  const b=trabecula(u,v,57,2.6,9674,1.30,2.3,0.10);
  if(p<0.5){pltU=pltI;pltV=pltJ;pltI=I;pltJ=J;pltB=B;pltX=X;pltY=Y;pltE=E;pltF=F}else{pltN=1;pltU=I;pltV=J}
  return p<1?netJoin(a,b,p):b
}
function catVessel(x,y){unpaired(x,y,640,9685,0.60,9,30,0.6);return unG}
function catPlate(x,y){const v=catVessel(x,y);return mn(hmJoined(catBed(x,y),x,y,massIn(x,y,'bhca')),v+1.5)}
const CATPS={id:'bhca',t:null,bile:0.80,
  wish(X,Y,i,j){if(h2(i,j,9131)>=0.05+0.90*catGlandy(X,Y))return 0;psBed=catBed;return 3+11*h2(i,j,9137)**1.7},
  clear(X,Y,r){return massIn(X,Y,'bhca')>HMJ+r+PSGH&&catVessel(X,Y)>=r+PSGH+4}};
function catLumen(x,y){psOf=CATPS;return psLumen(x,y)}
function catFree(x,y){return mn(mn(mn(catPlate(x,y),unG-3),massIn(x,y,'bhca')),catLumen(x,y)-PSGH-1.6)}
const CATT={size:20.4,net:45,seed:9680,nuc:3.8,ves:0.78,dens:1.6,atypia:0.32,nucleoli:0.35,bile:(x,y)=>0.015+0.33*catBile(x,y),crowd:1.25,room:catFree,bed:catPlate,vary:(x,y)=>1+0.26*catOdd(x,y)};
function catWall(x,y){return catVessel(x,y)<7||massIn(x,y,'bhca')<4.4?9:catPlate(x,y)}
function catTumor(x,y,px,D){
  psOf=CATPS;gLab='β-catenin-activated adenoma';
  const vs=catVessel(x,y);
  if(px>=24){catFar(x,y,px,vs);return}
  if(vs<0){unpairedDraw(x,y,px);return}
  const L=px<9?catLumen(x,y):99,LZ=hcLZ,LR=hcLR,LU=hcLU,LV=hcLV,E0=0.99+0.08*(vnoiseK(48,x/420,y/390,9691)-0.5),H0=0.147,
    bed=sheetSharp(x,y,px,mn(hmJoined(catBed(x,y),x,y,D),vs+1.5),catPlate),d=mx(bed,mn(9,PSGH+2-L)),w=sheetDraw(x,y,px,CATT,d,E0,H0),plug=px<=2.9&&d>3.4&&L>PSGH+2?sheetPlug(x,y,px,CATT):0,
    ring=L<PSGH+2&&psCells(x,y,px,CATT,E0,H0);
  if(hepOpen<0.5)gLab=CAT+(ring?'pseudogland':'hepatocytes');
  if(ring){shX=LU;shY=LV}
  else if(px<1.3&&hepNuc>0.3&&shR>3.7&&h2(shI,shJ,9694)<0.42){
    const q=hepAt(hepSheets,shI+CATT.seed*HEPOWN,shJ,sheetPlace),A=hepSheets.a,z=h2(shJ,shI,9694);
    hepH+=1.3*aa(0.70+0.35*z-hyp(x-A[q+4]-0.9*(z-0.5),y-A[q+5]+0.6),px)*det(px,0.5,1.3)}
  hepE+=0.25*line(D-0.3,0.38,px+0.3)*det(px,0.6,1);
  const lab=gLab,nI=shI,nJ=shJ,nX=shX,nY=shY,nB=shB;
  sheetSinus(x,y,px,d,catWall,9693,0.62);gLab=lab;
  let Y=0;
  if(plug)Y=plugDraw(x,y,px,plug);
  if(L<px+0.6)Y=psFill(x,y,px,L,LZ,LR,LU,LV,Y,CAT+'pseudogland lumen');
  oE+=hepE;oH+=hepH;oY+=Y*w;
  if(hepStain){shI=nI;shJ=nJ;shX=nX;shY=nY;shB=nB;benignStain(x,y,px,d,w,3,L<0?0:1,vs,D,catPlate)}
}
// The color from farther off, in ihE and ihH. The vessels stay until a pixel is wider than they are.
function catTone(x,y,px,vs){
  const v=aa(-vs,px)*det(px,20,60);sheetTone(CATT,0.155,0.99+0.08*(vnoiseK(48,x/420,y/390,9691)-0.5),0.147);
  ihE=mix(hepE,0.30,v);ihH=mix(hepH,0.05,v)
}
function catHot(x,y){return 0.012+0.32*sstep(0.62,0.80,vnoise(x/95,y/88,9698))}   // the share of cells with beta-catenin in the nucleus
function catFar(x,y,px,vs){
  catTone(x,y,px,vs);oE+=ihE+farGrain(x,y,px);oH+=ihH;if(px<230)oE+=0.12*lowGrain(x,y)*sstep(16,64,px)*det(px,60,230);
  if(hepStain)oMarker=benignMean(3,vs)*(1-aa(-vs,px)*det(px,20,60))*stainGrain(x,y,px)
}
