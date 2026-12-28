// ===== special stains of the cross-cut muscle =====
// Four enzyme and special stains with colors of their own, then the immunostains, which use the shared brown chromogen. All read the fibers, nuclei,
// capillaries and cells of the H&E.
const MYST=['gomori','cox-sdh','atpase','nadh','mhc1','cd8','mxa','c5b9','p62','dystrophin','spectrin'];
let myStain=0;                   // 1 to 11, in the order above; 0 for any other stain
// Mitochondria in the sarcoplasm: fine dots, which blur to a mottle. About -0.4 to 0.6.
function myGrain(x,y,px){
  if(px>=3)return 0;
  const m=0.30*speck(x*0.47+y*0.2,y*0.47-x*0.2)*det(px,1,3),d=det(px,0.35,1.1);if(!d)return m;
  voro(x,y,1.5,0.9,1930);return m+d*(sstep(0.82,0.28,vF)*(0.7+0.6*h2(vI,vJ,1931))-0.34)
}
// Sarcoplasm. myM: red, brown or black product, or the immunostain; myZ: for the trichrome the share of muscle, otherwise blue formazan.
const MYCOXT=[0.90,0.50,0.25],MYNADT=[0.80,0.50,0.30],MYATPT=[0.06,0.90,0.80];
function myFiberStain(x,y,px,F,n,s){
  const st=F.st[n],t=F.t[n],v=F.v[n]-0.5,d=det(px,0.7,3),grain=myGrain(x,y,px);
  if(myStain===1){                                                   // trichrome
    myZ=st===MYFAT?0.05:st===MYPHA?0.30:st===MYNEC?0.62:st===MYREG?0.75:1;
    myM=t===0?0.055+0.16*mx(0,grain):0.02+0.06*mx(0,grain);
    if(st===MYRRF)myM=mx(myM,0.93*myRimT*myRimT+0.12*myRimT);
    else if(st===MYVAC){myM=mx(myM,0.85*myRimV+0.30*myClot);if(myE<0.4)myZ*=0.15}
    else if(st===MYPFA||st===MYANG)myM+=0.09;
    else if(st===MYHYP)myZ=1.25;
    else if(st===MYHOLE&&myE<0.5)myZ*=0.2;
    if(myH>0.45&&px<4)myZ*=0.4;
    return}
  if(myStain===2){                                                   // COX, then SDH
    myM=MYCOXT[t]*(1+0.18*v);myZ=0;
    const rim=0.22*sstep(5,0.5,s)*vnoise(x/5,y/5,1931);
    if(st===MYRRF){myRagged(x,y,px,F,n,s);myM=0;myZ=0.24+0.84*myRimT}
    else if(st===MYCOX){myM=0.03;myZ=(t===0?0.52:0.33)*(1+0.2*v)+rim}
    else if(st===MYNEC||st===MYPHA||st===MYFAT)myM=0.03;
    else if(st===MYREG)myM=0.34;
    else if(st===MYCLU)myM=0.2;
    else if(st===MYPFA)myM*=0.62;
    else if(st===MYHOLE&&myE<0.5||st===MYVAC&&myE<0.4)myM*=0.1;
    else if(st===MYTGT){const q=myTarget(x,y,px,F,n);myM*=q<0?1+0.94*q:1+0.25*q}
    if(myM>0.1)myM=myM*(1+1.0*grain)+(t===0?rim:0.4*rim);
    if(myZ>0.1)myZ*=1+0.8*grain;
    myE=myH=0;return}
  if(myStain===3){                                                   // ATPase
    myM=st===MYNEC||st===MYPHA?0.10:st===MYFAT?0:st===MYREG?0.55:st===MYCLU?0.45:MYATPT[t]*(1+0.10*v)*(1+0.12*grain);
    if(st===MYHOLE&&myE<0.5||st===MYVAC&&myE<0.4)myM*=0.1;
    myE=myH=0;return}
  if(myStain===4){                                                   // NADH-TR
    myZ=MYNADT[t]*(1+0.15*v);
    if(st===MYNEC||st===MYPHA||st===MYFAT)myZ=0.05;
    else if(st===MYANG||st===MYCLU)myZ=1.05;
    else if(st===MYREG)myZ=0.6;
    else if(st===MYRRF)myZ=0.55+0.65*myRimT;
    else if(st===MYTGT){const q=myTarget(x,y,px,F,n);myZ*=q<0?1+0.97*q:1+0.55*q}
    else if(st===MYHOLE&&myE<0.5||st===MYVAC&&myE<0.4)myZ*=0.1;
    myZ*=1+0.7*grain;
    myE=myH=0;return}
  // Immunostains: hematoxylin leaves the sarcoplasm a pale blue.
  if(st!==MYFAT)myH+=0.095;myE*=0.25;
  if(myStain===5&&(myMode===MYPM||myMode===MYIBM||myMode===MYDM&&F.tone[n]>0.3))myH*=myH<0.3?0.45:1;
  const dead=st===MYNEC||st===MYPHA;
  if(myStain===5)myM=dead?0.34:st===MYREG?0.42:myMode===MYPM||myMode===MYIBM?0.15+0.06*v:myMode===MYDM?0.05+0.42*F.tone[n]:0;
  else if(myStain===7)myM=myMode===MYDM&&!dead?c01(0.98*F.tone[n]*(0.72+0.7*(v+0.5))-0.10):0;
  else if(myStain===8)myM=dead?0.62+0.6*(vnoise(x/7,y/7,1933)-0.5):0;
  else if(myStain===9)myM=myClumps(x,y,px,F,n);
  if(myM>0&&myStain!==9)myM*=1+0.35*grain;
  if(st===MYFAT)myM=0;
  if(st===MYHOLE&&myE<0.12||st===MYVAC&&myH<0.13&&myE<0.09)myM*=0.15
}
// Aggregates of p62: coarse grains and short threads in fibers with vacuoles, and in some without.
function myClumps(x,y,px,F,n){
  if(myMode!==MYIBM)return 0;
  const st=F.st[n],k=F.v[n]*53%1;if(st!==MYVAC&&(k>0.075||st===MYFAT||st===MYPHA||st===MYNEC))return 0;
  if(st===MYVAC)myVacuole(x,y,px,F,n);
  const rim=st===MYVAC?0.9*mx(myRimV,myClot):0;
  voro(x+1.3*(vnoise(x/1.7,y/1.7,1934)-0.5),y+1.3*(vnoise(x/1.7+5,y/1.7,1934)-0.5),st===MYVAC?6.6:8.8,0.9,1935);
  const i=vI,j=vJ,h=h2(i,j,1936),r=h<0.42?0.55+1.35*h2(i,j,1937):0,q=hyp(vDx*(0.62+0.7*h2(i,j,1938)),vDy);
  if(!r||q>r+px)return rim;
  // A grain lies whole within its fiber.
  const c=myC,cp=myK,in1=myFiberAt(F,x-vDx,y-vDy)>r*1.6+0.4;myC=c;myK=cp;
  return in1?mx(rim,aa(r-q,px+0.35)):rim
}
// A stain along the membrane: a thin line at the edge of each fiber, one on either side of the endomysium.
function myMembrane(px,F,n,s,gap){
  const st=F.st[n],dead=st===MYNEC||st===MYPHA;let k=0;
  if(st===MYFAT)return;
  if(myStain===5)k=myMode===MYPM||myMode===MYIBM?0.95:myMode===MYDM?0.10+0.88*F.tone[n]:st===MYREG||dead?0.5:0;
  else if(myStain===10)k=dead?0:myMode===MYDMD?st===MYREV?0.92:0:0.96;
  else if(myStain===11)k=dead?0.10:0.94;
  else if(myStain===7)k=0.7*myM;
  if(k<=0)return;
  // From some way off, the membrane of the next fiber falls within the same pixel where the two lie close together.
  const w=myStain===5?0.78:0.62,two=px>1?c01(2.6-gap/px):0,c=mn(1,line(s,w,px)+(two?two*line(s+gap,w,px):0));
  myM=mix(myM,mx(myM,k),c)
}
function myCapStain(x,y,px,wall,r,h){
  if(myStain===5)myM=mx(myM,0.95*wall);
  else if(myStain===7&&myMode===MYDM)myM=mx(myM,0.85*wall);
  else if(myStain===8&&myMode===MYDM&&(h*7919&15)<(r>4?13:5))myM=mx(myM,mn(1,1.25*wall));   // most at the edge of the fascicle
  else if(myStain===3)myM=mx(myM,0.75*wall);
  else if(myStain<5&&myStain!==1){myE=myH=0}
}
function myVesselStain(px,q,w){
  const wall=aa(q-w.R+w.wall,px);
  if(myStain===5)oMarker+=0.8*wall;
  else if(myStain===7&&myMode===MYDM)oMarker+=0.6*wall;
}
// Cells of the infiltrate. d: um inside the cell.
function myGuestStain(px,d,big,h,w,place){
  const t=myStain===5?0.9:myStain===6?big?0:h<(myMode===MYDM?0.20:0.80)?1:0:myStain===8?0:0;
  if(!t)return;
  // The membrane, seen partly from above, with a little stain over the cell.
  const x=gX,y=gY,u=0.30*speck(x*0.33,y*0.33)+0.16*speck(x*1.1,y*1.1)*det(px,0.4,1.6),k=aa(d+0.55,px+0.5)*(0.20+0.85*aa(1.05+0.9*u-d,px+0.7));
  myM=mx(myM,c01(k*(0.86+0.5*u)*t)*w)
}
// From far off each stain takes the tone that its detail averages to: eosin, haematoxylin, myM and myZ, measured at 1 um per pixel for the fascicles
// of each case, for the band of small fibers in dermatomyositis (7), for the foci of polymyositis (8) and inclusion body myositis (9), for fat (10) and,
// in neurogenic atrophy, for patches of slow (11) and fast fibers (12, 13) and of wasted ones (14).
const MYTONE={0:[0.811,0.033,0,0],1:[0.812,0,0.056,0.979],2:[0,0,0.519,0.022],3:[0,0,0.354,0.1],4:[0,0,0.5,0.51],5:[0.191,0.118,0.008,0],
  6:[0.191,0.118,0.005,0],7:[0.191,0.118,0.005,0],8:[0.191,0.118,0.005,0],9:[0.191,0.118,0.005,0],10:[0.201,0.119,0.068,0],11:[0.201,0.119,0.067,0],
  12:[0.8,0.034,0,0],13:[0.848,0.01,0.05,0.875],14:[0,0,0.5,0.024],17:[0.218,0.062,0.219,0],18:[0.192,0.118,0.005,0],24:[0.8,0.036,0,0],
  29:[0.215,0.119,0.062,0],31:[0.188,0.12,0.008,0],32:[0.187,0.12,0.006,0],36:[0.728,0.043,0,0],37:[0.759,0.031,0.05,0.67],38:[0,0,0.387,0.047],
  41:[0.233,0.064,0.202,0],42:[0.207,0.113,0.006,0],45:[0.217,0.112,0.013,0],48:[0.803,0.053,0,0],49:[0.841,0.05,0.053,0.827],
  50:[0,0,0.382,0.116],60:[0.553,0.034,0,0],70:[0.245,0.074,0.006,0],71:[0.264,0.074,0.045,0],84:[0.671,0.133,0,0],89:[0.174,0.122,0.462,0],
  91:[0.581,0.172,0.656,0],92:[0.169,0.207,0.012,0],96:[0.509,0.167,0,0],97:[0.58,0.11,0.05,0.353],98:[0,0,0.22,0.039],101:[0.128,0.173,0.325,0],
  102:[0.191,0.198,0.127,0],108:[0.471,0.127,0,0],109:[0.54,0.05,0.05,0.287],110:[0,0,0.15,0.061],113:[0.24,0.126,0.3,0],114:[0.195,0.15,0.133,0],
  117:[0.158,0.154,0.02,0],120:[0.184,0.009,0,0],121:[0.18,0.071,0,0.023],122:[0,0,0.049,0.009],125:[0.123,0.015,0.005,0],126:[0.121,0.015,0.002,0],
  129:[0.121,0.015,0.002,0],130:[0.121,0.015,0.002,0],131:[0.122,0.015,0.009,0],132:[0.774,0.037,0,0],135:[0,0,0.076,0.1],136:[0,0,0.5,0.66],
  144:[0.785,0.03,0,0],147:[0,0,0.686,0.1],148:[0,0,0.5,0.446],156:[0.782,0.026,0,0],159:[0,0,0.6,0.1],160:[0,0,0.5,0.286],168:[0.724,0.081,0,0],
  171:[0,0,0.322,0.1],172:[0,0,0.5,0.648]};
const MYLIKE=[0,0,0,0,0,0,0,2,1,3,0,6,6,6,6];
function myToneOf(k){return MYTONE[k*12+myStain]||MYTONE[MYLIKE[k]*12+myStain]||MYTONE[myStain]||MYTONE[0]}
function myMixTone(k,w){const T=myToneOf(k);myE=mix(myE,T[0],w);myH=mix(myH,T[1],w);myM=mix(myM,T[2],w);myZ=mix(myZ,T[3],w)}
// Colors. Tissue outside the muscle section keeps a faint image of its H&E.
function myoColor(){
  const m=mn(1.25,oMarker),z=oMyo,h=oH,e=oE,r=oR;
  if(myStain===1){
    // Blue-green sarcoplasm, paler green collagen, red mitochondria and purple nuclei.
    const c=mx(0,e-0.86*z);
    let R=0.80*z+0.62*c+0.46*h+0.30*r,G=0.255*z+0.20*c+0.92*h+0.26*r,B=0.225*z+0.29*c+0.50*h+0.34*r;
    const k=mn(1,m);R=mix(R,0.17+0.22*h,k);G=mix(G,1.66,k);B=mix(B,0.90,k);
    cR=250*exp(-R-oK-0.1*oY);cG=249*exp(-G-oK-0.3*oY);cB=248*exp(-B-oK-0.7*oY);return}
  // The three enzyme stains have no counterstain. Red cells keep some of their own peroxidase.
  const f=0.05*e+0.05*h;
  if(myStain===2){
    const b=m+0.55*mn(1,r);
    cR=247*exp(-0.37*b-1.02*z-f);cG=245*exp(-0.90*b-0.98*z-f);cB=246*exp(-1.42*b-0.40*z-0.8*f);return}
  if(myStain===3){cR=247*exp(-1.42*m-f-0.10*r);cG=245*exp(-1.60*m-1.1*f-0.22*r);cB=241*exp(-1.62*m-1.2*f-0.30*r);return}
  cR=247*exp(-1.30*z-f-0.08*r);cG=245*exp(-1.36*z-1.1*f-0.16*r);cB=248*exp(-0.62*z-0.7*f-0.14*r)
}
