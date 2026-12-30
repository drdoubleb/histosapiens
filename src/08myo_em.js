// ===== skeletal muscle under the electron microscope =====
// The same fibers, nuclei and capillaries as on H&E (05z_tissues_myofibers.js), drawn as electron density like the glomerulus (04c_tissues_tuft_em.js).
// Muscle cut across is never cut quite straight. Every fiber leans a little, so the plane climbs through its sarcomeres, and their bands lie side by side
// as broad stripes. Each myofibril stands or gives way as a whole, by its middle. All lengths are in um.
const MES=1.30,MEI=0.50,MEH=1.13;   // half a sarcomere; from the Z disc to the ends of the thick filaments, and of the thin ones
const MEF=1.06;                    // from one myofibril to the next
const MEA=0.044;                   // from one thick filament to the next
// What stands at a place of one of the lattices, asked once at its middle. A small view holds thousands of them, so they have a store of their own.
const MEN=8192,meKI=new Int32Array(MEN),meKJ=new Int32Array(MEN),meKS=new Int32Array(MEN).fill(-1),meKA=new Int32Array(MEN),meKV=new Int16Array(MEN);
function meOnce(i,j,sd,x,y,rule){
  const k=(i*73+j*4099+sd*1777)&(MEN-1);
  if(meKS[k]===sd&&meKI[k]===i&&meKJ[k]===j&&meKA[k]===cellAge)return meKV[k];
  const v=askFinest(rule,x,y,i,j);meKI[k]=i;meKJ[k]=j;meKS[k]=sd;meKA[k]=cellAge;return meKV[k]=v
}
// How far the plane lies from the nearest Z disc in the myofibril (i,j) of fiber n: 0 in the disc to MES in the M line
function meBand(F,n,x,y,i,j){
  const v=F.v[n],t=v*97%1*TAU,z=((x-F.x[n])*cos(t)+(y-F.y[n])*sin(t))*(0.070+0.060*(v*31%1))+0.60*(vnoise(x/11,y/11,3001)-0.5)+0.17*(h2(i,j,3002)-0.5)+3*v,p=z/(2*MES);
  return abs(p-floor(p)-0.5)*2*MES
}
// um inside the places where mitochondria crowd out the myofibrils: a thin layer beneath the membrane, thicker here and there, and in a ragged red fiber
// the crescents and strands of H&E (myRagged). s: um beneath the membrane.
function meZone(F,n,x,y,s){
  const a=atan2(y-F.y[n],x-F.x[n])/TAU+0.5;
  if(F.st[n]!==MYRRF)return 0.12+(F.t[n]===2?0.55:1.15)*sstep(0.55,0.90,vn1p(a*11,11,3003+n*3))-s;
  const q=vn1p(a*7,7,1883+n*7),z=vn1p(a*19,19,1884+n*5),rim=0.7+11.5*sstep(0.36,0.92,q)+3.2*(z-0.3)+0.8*(vnoise(x/1.9,y/1.9,3004)-0.5)-s;
  if(rim>0.6)return rim;
  voroB(x+3.4*(vnoise(x/3.1,y/3.1,1888)-0.5),y+3.4*(vnoise(x/3.1+9,y/3.1,1888)-0.5),4.7,0.95,1885);
  const f=vnoise(x/4.3,y/4.3,1886);
  return mx(rim,(0.30+1.15*f)*sstep(0.22,0.50,f)-vB)
}
// um outside the nearest nucleus of fiber n, negative within. meN: its place in F.nuc.
let meN=-1;
function meNucleus(F,n,x,y){
  const N=F.nuc,dx=x-F.x[n],dy=y-F.y[n];let d=99;meN=-1;
  for(let q=F.na[n],e=F.na[n+1];q<e;q+=6){
    const u=dx-N[q],t=dy-N[q+1];if(u*u+t*t>120)continue;
    const c=N[q+2],s=N[q+3],a=(u*c+t*s)/N[q+4],b=(t*c-u*s)/N[q+5],r=hyp(a,b)+1e-6,g=(r-1)*r/hyp(a/N[q+4],b/N[q+5]);   // (to first order the distance from the ellipse)
    if(g<d){d=g;meN=q}}
  return d
}
// The fiber to which a place belongs, plus 2, if something that needs r um of room can stand there, else 1. myofibril: whether it is one, which stays out
// of the mitochondria. Leaves how deep it lies in meS.
let meS=0;
function mePlace(x,y,r,fibril){
  return myAside(()=>{
    const g=myInside(x,y);if(g<0)return 1;
    const F=myFibers(myC),s=myAt(F,x,y,g),n=myN;
    if(n<0||s<r||F.st[n]===MYFAT||F.st[n]===MYPHA||F.st[n]===MYNEC)return 1;
    if(meNucleus(F,n,x,y)<(fibril?0.42:0.8*r+0.05))return 1;
    if(F.st[n]===MYVAC){const o=myVacuole(x,y,0.3,F,n);if(mx(o,mx(myRimV>0.35?1:0,myClot))>0.4)return 1}
    if(fibril)return meZone(F,n,x,y,s)>0?1:n+2;
    // A mitochondrion stands where a myofibril has given way.
    meCell(x,y);const b=vB,i=vNI,j=vNJ,v=meHas(vI,vJ)===n+2||b<0.8*r&&meHas(i,j)===n+2?1:n+2;meS=s;return v})
}
function meFibril(x,y){return mePlace(x,y,0.42,true)}
// The middle of a place (i,j) in a lattice, the same for every point that asks: meX, meY
let meX=0,meY=0;
function meMid(i,j,size,jit,sd){const h=hi(i,j,sd);meX=(i+0.5+((h&65535)/65536-0.5)*jit)*size;meY=(j+0.5+((h>>>16)/65536-0.5)*jit)*size}
// The fiber plus 2 whose myofibril, large or small mitochondrion stands there, or 1 for none
function meHas(i,j){meMid(i,j,MEF,0.80,3093);return meOnce(i,j,3094,meX,meY,meFibril)}
function meHasBig(i,j){meMid(i,j,MEG,0.85,3030);return meOnce(i,j,3033,meX,meY,meBig)}
function meHasSmall(i,j){meMid(i,j,MEW,0.80,3038);return meOnce(i,j,3039,meX,meY,meSmall)}
// The place in the lattice of the myofibrils. Its borders are gently bent.
function meCell(x,y){voroB(x+0.16*(vnoise(x*1.3,y*1.3,3092)-0.5),y+0.16*(vnoise(x*1.3+7,y*1.3,3092)-0.5),MEF,0.80,3093,0.075)}
// ----- the contractile filaments -----
function meHex(X,Y){const H=MEA*1.7320508;let u=X-MEA*Math.round(X/MEA),v=Y-H*Math.round(Y/H),r=u*u+v*v;u=X-MEA*(floor(X/MEA)+0.5);v=Y-H*(floor(Y/H)+0.5);const q=u*u+v*v;return sqrt(q<r?q:r)}
const MED=[0.68,0.31,0.475,0.44,0.55];   // the mean of the Z disc, I band, overlap, bare zone and M line
const MEMEAN=0.42;                 // and of a whole myofibril
// The inside of a myofibril, cut at the distance z from the Z disc. (dx,dy): from its middle; b: um inside its edge
function meFilaments(x,y,px,dx,dy,i,j,z,b){
  const t=h2(i,j,3010)*PI/3,c=cos(t),s=sin(t),w=det(px,0.005,0.017),soft=0.012+px;
  // the shares of the bands at this point
  const pale=det(px,0.30,1.6);
  const inZ=aa(0.050-z+0.012*(vnoise(x*13,y*13,3011)-0.5),soft),inA=aa(z-MEI+0.02*(vnoise(x*9,y*9,3012)-0.5),soft),inH=aa(z-MEH,soft),inM=aa(z-MES+0.045,soft);
  let D=mix(MEMEAN,mix(mix(MED[1],MED[0],inZ),mix(mix(MED[2],MED[3],inH),MED[4],inM),inA),pale)+0.030*(vnoise(x*3.1,y*3.1,3013)-0.5)*pale;
  gLab=inZ>0.5?'Z disc':inA<0.5?'I band':inM>0.5?'M line':inH>0.5?'Bare zone of the A band':'A band';
  if(w){
    const X=dx*c+dy*s+3.7+0.0042*(vnoise(x*24,y*24,3014)-0.5)*2,Y=dy*c-dx*s+5.1+0.0042*(vnoise(x*24+9,y*24,3014)-0.5)*2;
    let q=0;
    if(inZ>0){ // a square weave
      const u=X*TAU/0.022,v=Y*TAU/0.022;q+=inZ*(0.15*cos(u)*cos(v)+0.07*cos(u)+0.07*cos(v))}
    if(inZ<1){
      const e=MEA/1.7320508,r2=mn(meHex(X,Y-e),meHex(X,Y+e)),thin=aa(0.0036-r2,px+0.0012)*(1-inH)*(1-inZ);
      q+=thin*(inA>0.5?0.20:0.34)-0.046*(1-inH)*(1-inZ)*(inA>0.5?0.20:0.34);
      if(inA>0){
        const r1=meHex(X,Y),a=0.0079+0.0012*(vnoise(x*110,y*110,3015)-0.5)*2,thick=aa(a-r1,px+0.0014);
        q+=inA*(0.42*(thick-0.115)+0.10*(aa(0.0130-r1,0.008)-0.31)*(1-inH));   // myosin heads blur the outline where they reach the thin filaments
        if(inM>0){ // bridges join the thick filaments
          const k=mn(abs(Y-MEA*0.8660254*Math.round(Y/(MEA*0.8660254))),1);q+=inM*0.20*(line(k,0.0028,px+0.001)-0.15)}}}
    D+=w*q}
  return D
}
// ----- mitochondria -----
// u, v: from its middle, u along it; d: um inside its outline; A, B: half its length and width; id: a number of its own. kind: 0 with ordinary cristae,
// 1 with stacks of crystals, 2 with cristae in rings, 3 with stiff cristae that meet at angles, 4 swollen and nearly empty, 5 dense
function meMito(x,y,px,u,v,d,A,B,kind,id){
  const w=det(px,0.012,0.05),fine=0.05*(vnoise(x*31,y*31,3020)-0.5)*det(px,0.01,0.04)+0.05*(vnoise(x*7,y*7,3021)-0.5);
  let D=[0.54,0.52,0.50,0.54,0.23,0.70][kind]+fine;
  gLab='Mitochondrion';
  if(kind===1){
    // Crystals: blocks in rows, each between two cristae. They stand where all of a block fits.
    const P=0.150,L=0.30+0.22*h2(id,1,3022),a=0.10*(h2(id,2,3022)-0.5),U=u+a*v,V=v-a*u,k=Math.round(V/P),o=h2(id,k,3023),m=floor(U/L+o),cu=(m+0.5-o)*L,cv=k*P,hw=P*0.36,hl=L*0.5-0.030,
      fits=(p,q)=>hyp(p/(A-0.075),q/(B-0.075))<1,ok=h2(id*7+m,k,3024)<0.84&&fits(cu-hl,cv-hw)&&fits(cu+hl,cv-hw)&&fits(cu-hl,cv+hw)&&fits(cu+hl,cv+hw);
    if(ok){
      const e=mn(mn(hw-abs(V-cv),hl-abs(U-cu)),d-0.036),in1=aa(e,px),z=det(px,0.0028,0.010),rows=0.5+0.5*cos((V-cv)*TAU/0.0180),dots=0.5+0.5*cos((U-cu)*TAU/0.0125+(Math.round((V-cv)/0.018)&1)*PI);
      D=mix(D,0.70+z*(0.24*(rows-0.5)+0.09*(dots-0.5)*rows),in1*mix(0.75,1,w));D+=w*0.25*line(abs(e+0.006),0.005,px);
      if(in1>0.5)gLab='Paracrystalline inclusion'}
    else if(w){const q=abs(V-(k+(V>cv?0.5:-0.5))*P);D+=w*0.22*line(q,0.006,px)*aa(d-0.04,px)}
  }else if(kind===2){
    const e=d+0.010*(vnoise(u*5,v*5,3025)-0.5),k=Math.round((e-0.045)/0.046),q=abs(e-0.045-k*0.046);
    if(k>=0&&k<4+id%4)D+=w*(0.34*line(abs(q-0.007),0.0042,px)-0.12*aa(0.004-q,px));else if(k>0)D-=0.09*sstep(0.45,0.60,vnoise(u*3.1+id,v*3.1,3025));
    D+=0.06*(1-w)
  }else if(kind===3){
    // stiff cristae in polygons round a dense core
    let p=0;for(let g=0;g<3;g++){const z=(g*0.94+(id%11)*0.3)*(id&1?1:0.86);p=mx(p,abs((u*0.88+0.05*B)*cos(z)+v*sin(z)))}
    const core=(0.22+0.20*h2(id,3,3029))*B-p,q=abs(p-0.056*Math.round(p/0.056)),gap=h2(Math.round(p/0.056),id,3099)<0.72&&p<core+p+0.056*(4+id%3);
    D=mix(D,0.69+fine,aa(core,px));if(core<0&&gap)D+=w*(0.32*line(abs(q-0.0065),0.0040,px)-0.16*aa(0.0042-q,px))*aa(d-0.03,px)
  }else{
    // Cristae: flat folds that reach in from either side by turns
    const P=kind===4?0.17:0.072,k=Math.round(u/P),q=k&1?v:-v,reach=kind===4?0.70+0.3*h2(id,k,3026):0.10+0.55*h2(id,k,3026),half=B*sqrt(mx(0.02,1-(k*P/A)*(k*P/A))),
      e=0.0100-hyp(u-k*P-0.016*sin(v*17+k*2.1+id),mx(0,q-half*(1-1.9*(1-reach)))),c=line(abs(e),0.0045,px),f=aa(e-0.002,px);
    D+=w*(0.30*c-0.22*f)*aa(d-0.026,px);
    if(kind===0&&px<0.03){voro(x,y,0.30,0.8,3027);if(h2(vI,vJ,3028)<0.35)D=mix(D,0.88,aa(0.016-vF,px)*det(px,0.01,0.03)*aa(d-0.05,px))}   // dense granules
  }
  // its two membranes
  D+=w*(0.34*line(abs(d-0.005),0.0045,px)-0.16*line(abs(d-0.0125),0.0035,px)+0.30*line(abs(d-0.020),0.0042,px));
  return D
}
// What kinds stand in a ragged red fiber, large ones first
const MEK1=[1,1,1,2,3,3,0,4,2,1,3,0],MEK2=[0,0,0,0,0,1,1,1,2,3,4,5];
function meBig(x,y,i,j){
  const R=0.50+0.72*h2(i,j,3031)**1.4,n=mePlace(x,y,R+0.12,false);
  if(n<2||h2(i,j,3032)>0.72)return 1;
  return myAside(()=>{const F=myFibers(myStep(x,y));return F.st[n-2]===MYRRF&&meZone(F,n-2,x,y,meS)>0.35*R?n:1})
}
function meSmall(x,y,i,j){
  const r=0.21+0.23*h2(i,j,3034),n=mePlace(x,y,0.7*r+0.09,false);
  if(n<2||h2(i,j,3035)>0.94)return 1;
  voroB(x,y,MEG,0.85,3030);
  const a=vI,b=vJ,dx=vDx,dy=vDy;
  if(meHasBig(a,b)===n&&meOval(dx,dy,a,b,3031,true)>-0.55*r)return 1;
  return n
}
const MEG=2.35,MEW=0.76;          // the spacing of the large and of the small ones
// um inside the oval of the mitochondrion (i,j); leaves its axes and the point in its own frame
let meU=0,meV=0,meLA=0,meLB=0;
function meOval(dx,dy,i,j,sd,big){
  const t=h2(i,j,sd+4)*PI,c=cos(t),s=sin(t),f=h2(i,j,sd+5);
  meLB=big?0.50+0.72*h2(i,j,3031)**1.4:0.21+0.23*h2(i,j,3034);meLA=meLB*(1+(big?0.9:1.5)*f*f);
  meU=dx*c+dy*s;meV=dy*c-dx*s;const V=meV+0.18*meU*meU/meLA*(f-0.4);   // (some are bent)
  const r=hyp(meU/meLA,V/meLB)+1e-6;return (1-r)*r/hyp(meU/meLA/meLA,V/meLB/meLB)
}
// ----- between the myofibrils -----
function meSarcoplasm(x,y,px,sugar){ // glycogen lies in it as dense granules
  let D=0.225+0.05*(vnoise(x*5,y*5,3040)-0.5)+0.05*(vnoise(x*23,y*23,3041)-0.5)*det(px,0.012,0.05);
  const w=det(px,0.008,0.028),heap=sugar*(0.30+1.35*sstep(0.34,0.70,0.65*vnoise(x*1.3,y*1.3,3048)+0.35*vnoise(x*4.1,y*4.1,3049)));
  gLab='Sarcoplasm';
  D+=0.13*heap*(1-w);
  if(w){
    voro(x,y,0.043,0.9,3042);const r=0.0100+0.0050*h2(vI,vJ,3043);
    if(h2(vI,vJ,3044)<heap){const c=aa(r-vF,px);D=mix(D,0.82,c*w);if(c>0.5)gLab='Glycogen'}}
  return D
}
// The narrow space between two myofibrils: tubules of the reticulum, and at the end of the thick filaments a T tubule between two cisterns. b: um from
// the middle of the space, positive on one side of it; t: um along it
function meReticulum(x,y,px,b,t,z,triad){
  let D=meSarcoplasm(x,y,px,z<MEI?0.62:0.26);const w=det(px,0.010,0.035),q0=b;b=abs(b);   // (more glycogen lies beside the I band)
  if(!w)return D+0.05;
  if(triad>0.5){
    const T=0.017,C=0.024,E=0.074;
    D=mix(D,0.12,w*aa(T-b,px));D=mix(D,0.48+0.10*(vnoise(x*60,y*60,3045)-0.5),w*aa(mn(b-C,E-b),px));
    D+=w*(0.42*line(abs(b-T),0.0040,px)+0.36*line(abs(b-C),0.0036,px)+0.36*line(abs(b-E),0.0036,px));
    gLab=b<T?'T tubule':'Terminal cistern'
  }else{
    const k=floor(t/0.19),f=h2(k,floor(z*3),3046),g=h2(k,7,3047),q=t-(k+0.32+0.36*g)*0.19,e=0.011+0.009*g-hyp(q0-0.012*(f-0.4),mx(0,abs(q)-0.075*f));
    if(f<0.80){D=mix(D,0.17,w*aa(e,px));D+=w*0.40*line(abs(e),0.0040,px);if(e>0)gLab='Sarcoplasmic reticulum'}}
  return D
}
// ----- outside the fiber -----
// q: um from the cell membrane. The basement membrane follows it. Beyond lie fine collagen fibrils, most of them cut across.
function meOutside(x,y,px,q){
  const w=det(px,0.02,0.09),wave=0.5*vnoise(x/0.9,y/0.9,3050)+0.5*vnoise(x/0.31,y/0.31,3051);
  let D=0.055+0.03*(vnoise(x*4,y*4,3052)-0.5);gLab='Endomysium';
  const dense=sstep(0.28,0.66,0.6*vnoise(x*0.9+0.6*wave,y*0.9,3053)+0.4*vnoise(x*2.3+wave,y*2.3,3054));
  D+=0.05+0.09*mix(0.5,dense,det(px,0.06,0.3))*(1-det(px,0.010,0.05));
  if(px<0.05){
    voro(x,y,0.066,0.75,3055);const c=aa(0.0205+0.004*h2(vI,vJ,3056)-vF,px)*(h2(vI,vJ,3057)<0.50+0.45*dense?1:0)*sstep(0.075,0.10,q);
    D=mix(D,0.47,c*det(px,0.010,0.05));if(c>0.5)gLab='Collagen fibril'}
  // a thin process of a fibroblast here and there
  const p=q-0.50-0.42*wave,o=0.055*sstep(0.55,0.66,vnoise(x/3.7,y/3.7,3058))-abs(p);
  if(o>-px){const c=aa(o,px);D=mix(D,0.50+0.3*emSkin(o,px),c);if(c>0.5)gLab='Process of a fibroblast'}
  const lam=aa(mn(q-0.020,0.058-q),px+0.006);if(lam>0){D=mix(D,mix(0.34,0.46+0.05*(vnoise(x*40,y*40,3059)-0.5),w),lam);if(lam>0.5)gLab='Basement membrane of the fiber'}
  return D
}
// ----- capillaries -----
// (dx,dy): from the middle; r: the outer radius of the endothelium; h: a number of its own, as in myCapDraw
function meCapillary(x,y,px,dx,dy,r,h){
  const q=hyp(dx,dy),a=(h&63)/64*TAU,th=atan2(dy*cos(a)-dx*sin(a),dx*cos(a)+dy*sin(a)),e0=q-r;   // th: the angle from the nucleus
  if(e0>0){ // its own basement membrane, with a thin arm of a pericyte in it
    const arm=(0.05+0.17*sstep(0.45,0.75,vn1p(th/TAU*5+2.5,5,3060+h)))*sstep(0.40,0.52,vn1p(th/TAU*5+2.5,5,3060+h)),o=mn(e0-0.050,0.050+2*arm-e0);
    if(e0>(arm>0.02?2*arm+0.105:0.055))return -1;
    let D=mix(0.40,0.43,det(px,0.02,0.08))+0.05*(vnoise(x*40,y*40,3059)-0.5)*det(px,0.02,0.08)-0.24*aa(0.012-e0,px+0.004);gLab='Basement membrane of a capillary';
    if(arm>0.02&&o>-px){const c=aa(o,px);D=mix(D,emCytoplasm(x,y,px,o,0.50,0.6)+0.32*emSkin(o,px),c);if(c>0.5)gLab='Pericyte'}
    return D}
  const swell=myMode===MYDM?0.42:0,R=r-0.95,nuc=(h&256)?hyp((q-R)/0.98,th*R/2.3):9,
    wall=0.13+0.10*vn1p(th/TAU*9+4.5,9,3061+h)+swell*(0.45+0.9*vn1p(th/TAU*4+2,4,3062+h)+1.1*sstep(1.5,0.4,abs(th-((h&512)?1.12:-1.05))*R))+((h&256)?1.85*(1-mn(1,abs(th)*R/3.4)**4)**1.5:0.5*sstep(0.9,0.2,abs(th+1.9))),
    in1=-e0,d=mn(in1,wall-in1+0.03*(vnoise(x*4,y*4,3063)-0.5));
  let D,lumen=in1-wall;
  if((h>>9)<4){redCut(dx,dy,mx(px,0.001),mn(3.4,r-1.05),h*7919,0.9);const c=aa(mn(redSection.edge,lumen-0.10),px);if(c>0.5){gLab='Red blood cell';return 0.90+0.03*(vnoise(x*1.7,y*1.7,2283)-0.5)}}
  if(nuc<1){D=emChromatin(x,y,(1-nuc)*0.98,px,0.25)+0.3*line(abs((1-nuc)*0.98-0.012),0.010,px);gLab='Endothelial nucleus';return D}
  if(d>0){
    D=emCytoplasm(x,y,px,d-0.03,0.53,0.7,false)+0.34*emSkin(d,px);gLab='Endothelium';
    if(px<0.06){ // small vesicles
      voro(x,y,0.13,0.85,3064);const o=mn(0.030-vF,d-0.012);if(h2(vI,vJ,3065)<0.42&&o>-px){D=mix(D,0.16,aa(o,px)*det(px,0.012,0.05));D+=0.34*line(abs(o),0.004,px)*det(px,0.012,0.05)}}
    if(myMode===MYDM&&nuc>1.12)D=meInclusion(x,y,px,in1,wall,th,R,d,h,D);
    const joint=abs(wrapA(th-2.45-0.5*in1))*q;if(joint<0.012+px){D=mix(D,0.80,line(joint,0.006,px)*sstep(0.02,0.05,d))}   // where two cells meet
    return D}
  gLab='Capillary lumen';
  return 0.12+(0.12*(vnoise(x*37,y*37,2269)-0.5)*det(px,0.012,0.05)+0.10*(vnoise(x*13,y*13,2270)-0.5))*det(px,0.03,0.2)
}
// The tubuloreticular inclusion of dermatomyositis: a knot of fine, branching tubules in the swollen endothelium beside the nucleus
function meInclusion(x,y,px,in1,wall,th,R,d,h,D){
  const a=(th-((h&512)?1.12:-1.05))*R,b=in1-0.5*wall,e=mn((1-hyp(a/(0.46+0.14*(h%7)/6),b/mx(0.12,0.36*wall)))*mx(0.12,0.36*wall)+0.05*(vnoise(x*6,y*6,2415)-0.5),d-0.05);
  if(e<0)return emTubules(x,y,px,d,D);
  const w=det(px,0.012,0.07),X=x+0.020*sin(y*61)+0.008*sin(y*133),Y=y+0.020*sin(x*57)+0.008*sin(x*121);voro(X,Y,0.040,0.62,2414);
  gLab='Tubuloreticular inclusion';
  return mix(D,mix(0.60,0.31+0.50*line(abs(vF-0.0128),0.0042,px),det(px,0.004,0.02)),mix(0.6,1,w)*aa(e,px))
}
// ----- inclusion body myositis -----
// Tubules of 15 to 18 nm in loose sheaves that cross each other. Each sheaf bends a little and frays at its ends.
const MESH=0.37;
function meTubulofilaments(x,y,px){
  const w=det(px,0.004,0.018);let D=0.385+0.10*(vnoise(x*5,y*5,3070)-0.5)+0.07*(vnoise(x*17,y*17,3071)-0.5)*det(px,0.02,0.06),m=0,c1=0;
  gLab='Tubulofilaments';
  if(w){
    const i0=floor(x/MESH),j0=floor(y/MESH);
    for(let e=0;e<9;e++){
      const i=i0+e%3-1,j=j0+floor(e/3)-1,h=hi(i,j,3072),X=x-(i+0.5+((h&255)/256-0.5)*0.6)*MESH,Y=y-(j+0.5+((h>>>8&255)/256-0.5)*0.6)*MESH,
        t=(vnoise(i*0.31,j*0.31,3073)*1.5+0.75*((h>>>16&255)/256-0.5))*PI,c=cos(t),q=sin(t),u=X*c+Y*q,B=0.06+0.10*(h>>>24)/256,v=Y*c-X*q+0.35*((h>>>4&255)/256-0.5)*u*u+0.006*sin(u*17+i);
      if(abs(v)>B+0.02||abs(u)>0.44)continue;
      const P=0.0250,k=Math.round(v/P),f=h2(k,i*31+j,3074),g=h2(k,i*31+j,3075);
      if(f>0.80||abs(k*P)>B)continue;
      const d=abs(v-k*P-0.005*(g-0.5)),end=aa(0.24+0.20*g-abs(u-0.10*(f-0.4)),px+0.02);
      m=mx(m,end*line(abs(d-0.0056),0.0024,px+0.0008));c1=mx(c1,end*aa(0.0034-d,px))}
    D+=w*(0.38*m-0.10*c1*(1-m))}
  return D
}
// A vacuole holds whorls of membrane, dense scraps and glycogen. open, rim, clot: as left by myVacuole
const MESC=[1.5,0.62];
function meScrapR(i,j,e){return mn((e?0.13:0.32)+(e?0.12:0.42)*h2(i,j,3085),cellInr(i,j,MESC[e],0.80,3081+e)-0.02)}
// Whether a scrap of radius R fits into the vacuole or its rim as a whole. More of them lie in the rim.
function meFits(x,y,R,i,j,e){
  return myAside(()=>{
    const g=myInside(x,y);if(g<0)return 1;
    const F=myFibers(myC);myAt(F,x,y,g);const n=myN;if(n<0||F.st[n]!==MYVAC)return 1;
    let at=0;for(let k=0;k<7;k++){const r=k?1.15*R:0,o=myVacuole(x+r*cos(k*PI/3),y+r*sin(k*PI/3),0.02,F,n);if(myClot>0.5||mx(o,myRimV)<=0.5)return 1;if(!k)at=myRimV}
    return h2(i,j,3105+e)<(e?0.40:0.46)+0.5*at?2:1})
}
function meScrap0(x,y,i,j){return meFits(x,y,meScrapR(i,j,0),i,j,0)}
function meScrap1(x,y,i,j){return meFits(x,y,meScrapR(i,j,1),i,j,1)}
function meVacuole(x,y,px,open,rim){
  let D=mix(0.24,0.07,open)+0.05*(vnoise(x*3,y*3,3080)-0.5);gLab='Rimmed vacuole';
  if(rim>0.2){const z=c01(1.4*rim)*(1-0.8*open);D=mix(D,meSarcoplasm(x,y,px,0.40),z);gLab='Rimmed vacuole'}
  const w=det(px,0.010,0.045);
  for(let e=0;e<2;e++){ // large ones, then small ones between them
    voro(x,y,MESC[e],0.80,3081+e);
    const i=vI,j=vJ,dx=vDx,dy=vDy,z=h2(i,j,3083+e),R=meScrapR(i,j,e),share=0.66;
    if(z>share||hyp(dx,dy)>1.2*R+px||meOnce(i,j,3103+e,x-dx,y-dy,e?meScrap1:meScrap0)<2)continue;
    const d=R-hyp(dx,dy)*(1+0.10*sin(2*atan2(dy,dx)+9*z)+0.05*sin(5*atan2(dy,dx)+31*z));if(d<-px)continue;
    const c=aa(d,px),k=z/share;
    if(k<0.58){const g=d+0.012*(vnoise(x*7,y*7,3086)-0.5),q=abs(g-0.030*Math.round(g/0.030)),in1=sstep(R*0.72,R*0.60,d);D=mix(D,mix(0.40,mix(0.22,0.17+0.62*line(q,0.0055,px),in1),w),c);if(c>0.5)gLab='Membranous whorl'}
    else{D=mix(D,0.60+0.22*(vnoise(x*9,y*9,3087)-0.5)+0.12*(vnoise(x*31,y*31,3088)-0.5)*w,c);if(c>0.5)gLab='Dense debris'}
    break}
  return D
}
// A cell of the infiltrate, in the seats of myGuests. Returns its density, or -1 where there is none.
function meGuest(x,y,px){
  if(!myQ)myQ=new Float64Array(MYQN*MYQW).fill(-1e9);
  const ix=floor(x/MYQ),iy=floor(y/MYQ),cp=myK,T=myQ;let best=-9,at=-1;
  for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++){const k=mySeat(ix+a,iy+b);if(k<0)continue;const d=T[k+6]-hyp(x-T[k+4],y-T[k+5]);if(d>best){best=d;at=k}}
  myK=cp;if(best<=0)return -1;
  const dx=x-T[at+4],dy=y-T[at+5],r=T[at+6],h=T[at+7],big=T[at+3]===2,a=h*TAU,ca=cos(a),sa=sin(a),d=mn(best,best+0.35*(vnoise(x*1.3,y*1.3,3089)-0.62));
  if(d<0)return -1;
  const u=dx*ca+dy*sa,v=dy*ca-dx*sa,n=big?(1-hyp((u-0.20*r)/(0.44*r),(v-0.05*u*u*(h>0.5?1:-1))/(0.62*r)))*0.44*r:(1-hyp(u-0.35,v/(0.86+0.12*h))/(r-0.72))*(r-0.72);
  gLab=big?'Macrophage':'Endomysial lymphocyte';
  if(n>0)return emChromatin(x,y,n,px,big?0.6:0.15)+0.3*line(abs(n-0.012),0.010,px);
  return emCytoplasm(x,y,px,d-0.04,0.46,big?1:0.5)+0.34*emSkin(d,px)
}
// ----- one point -----
// s: um beneath the cell membrane of fiber n, negative outside it. Returns the density.
function meFiber(x,y,px,F,n,s){
  s+=0.10*(vnoise(x/1.7,y/1.7,3090)-0.5)+0.045*(vnoise(x*2.6,y*2.6,3091)-0.5);
  const st=F.st[n];
  if(s<0){const D=meOutside(x,y,px,-s);return D+0.42*line(abs(s-0.004),0.0042,px)*det(px,0.012,0.05)}
  if(st===MYPHA||st===MYNEC){gLab=st===MYNEC?'Necrotic muscle fiber':'Necrotic fiber with macrophages';return 0.33+0.24*(vnoise(x*0.9,y*0.9,3101)-0.5)+0.16*(vnoise(x*4,y*4,3102)-0.5)*det(px,0.1,0.4)}
  if(st===MYFAT){gLab='Adipocyte';return mix(0.11,0.50,aa(0.25-s,px))}
  const nuc=meNucleus(F,n,x,y);
  if(nuc<0){gLab='Myonucleus';return emChromatin(x,y,-nuc,px,0.35)+0.3*line(abs(nuc+0.012),0.010,px)}
  const w=det(px,0.12,0.6);
  let vac=0,rim=0,clot=0;if(st===MYVAC){vac=myVacuole(x,y,mx(px,0.02),F,n);rim=myRimV;clot=myClot}
  if(clot>0.5)return meTubulofilaments(x,y,px);
  if(vac>0.5||rim>0.5)return meVacuole(x,y,px,vac,rim);
  // the myofibril whose place this is, and its neighbor across the nearest border
  meCell(x,y);
  const i=vI,j=vJ,dx=vDx,dy=vDy,raw=vB,soft=vBS,b0=mx(0,vBS),nx=vNx,ny=vNy,ni=vNI,nj=vNJ,own=meHas(i,j)===n+2,z=meBand(F,n,x,y,i,j);
  const side=i<ni||i===ni&&j<nj?1:-1,along=(y*nx-x*ny)*side,near=sstep(0.050,0.030,abs(z-MEI)),triad=near*(h2(mn(i,ni)*7+mx(i,ni),mn(j,nj)*5+mx(j,nj),3095)<0.55?1:0),
    // Mitochondria wind between the myofibrils on either side of the Z disc, more of them in slow fibers. Their width changes along the way, they lean to
    // one side or the other, and their ends are round. mito: um inside one.
    many=F.t[n]===0?0.47:F.t[n]===1?0.55:0.67;
  let mito=-9;
  if(w>0&&z<0.56&&s>0.15){
    const L=(0.68*vnoise(x/1.35,y/1.35,3096)+0.32*vnoise(x/0.48,y/0.48,3098)-many)*1.5-0.55*sstep(0.34,0.52,z);
    if(L>-0.15){
      const corner=sstep(0.001,0.016,raw-soft),W=0.070+0.150*vnoise(x/0.62,y/0.62,3107)+0.05*corner,off=0.15*(vnoise(x/0.95,y/0.95,3108)-0.5)*(1-corner),e=mx(0,W-L);
      mito=W-hyp(mix(abs(raw*side-off),b0,corner)+0.030*(vnoise(x*3.4,y*3.4,3109)-0.5),e)}}
  let D;
  if(own){
    const hw=0.030+0.052*(triad>0.5?1:0),b=mn(mn(mn(b0-hw,-mito-0.022),s-0.10),nuc-0.09),in1=aa(b,px);
    const fil=in1>0?meFilaments(x,y,px,dx,dy,i,j,z,b):0,lab=gLab;
    if(in1<1){
      if(mito>-px){const id=(mn(i,ni)*31+mn(j,nj)*17)&1023,c=aa(mito,px),g=meReticulum(x,y,px,raw*side,along,z,0);D=mix(g,meMito(x,y,px,along,raw*side,mito,9,0.16,0,id),c);gLab=c>0.5?'Intermyofibrillar mitochondrion':'Sarcoplasm'}
      else D=s<0.12||nuc<0.10?meSarcoplasm(x,y,px,0.35):meReticulum(x,y,px,raw*side,along,z,triad);
      D=mix(D,fil,in1);if(in1>0.5)gLab=lab}
    else D=fil;
    if(w<1){D=mix(mix(MEMEAN,mix(MED[1],MED[2],sstep(MEI-0.3,MEI+0.3,z)),det(px,0.30,1.6))*0.94+0.02,D,w);if(gLab!=='I band'&&gLab!=='A band')gLab=z<MEI?'I band':'A band'}
    return D}
  // ----- no myofibril here: mitochondria, glycogen and fat -----
  const next=meHas(ni,nj)===n+2?b0-0.035:9,room=mn(mn(s-0.075,nuc-0.05),next),sick=st===MYRRF;
  D=meSarcoplasm(x,y,px,sick?0.50:0.40);
  let best=-9,kind=0,id=0,A=0,B=0,U=0,V=0,fat=false;
  if(sick){
    voroB(x,y,MEG,0.85,3030);const a=vI,c=vJ,ex=vDx,ey=vDy,g=vB;
    if(meHasBig(a,c)===n+2){const o=meOval(ex,ey,a,c,3031,true)+0.05*(vnoise(x*2.3,y*2.3,3097)-0.5),z=mx(0,0.30-abs(o-g+0.03)),d=mn(o,g-0.03)-z*z/1.2;best=d;kind=MEK1[floor(h2(a,c,3036)*12)];id=(a*13+c*29)&1023;A=meLA;B=meLB;U=meU;V=meV}}
  if(best<0.02){
    voroB(x,y,MEW,0.80,3038);const a=vI,c=vJ,ex=vDx,ey=vDy,g=vB;
    if(meHasSmall(a,c)===n+2){const o=meOval(ex,ey,a,c,3034,false)+0.03*(vnoise(x*4.3,y*4.3,3097)-0.5),h=mn(g-0.016,-best-0.03),z=mx(0,0.15-abs(o-h)),d=mn(o,h)-z*z/0.60;
      if(d>best){best=d;const f=h2(a,c,3037);fat=f<(sick?0.10:F.t[n]===0?0.12:0.03);kind=sick?MEK2[floor(h2(a,c,3036)*12)]:0;id=(a*13+c*29)&1023;A=meLA;B=meLB;U=meU;V=meV}}}
  // Neighbors press on it, but its corners stay round.
  const round=mn(0.16,0.45*B),t=mx(0,round-abs(best-room)),d=mn(best,room)-t*t/(4*round+1e-6);
  if(best>-5&&d>-px){
    const c=aa(d,px),lab=gLab;
    if(fat){D=mix(D,0.13+0.10*line(abs(d-0.006),0.006,px),c);gLab='Lipid droplet'}
    else{D=mix(D,meMito(x,y,px,U,V,d,A,B,kind,id),c);if(gLab==='Mitochondrion')gLab=sick?s<4?'Abnormal mitochondrion':'Abnormal mitochondrion':'Subsarcolemmal mitochondrion'}
    if(c<0.5)gLab=lab}
  return D
}
// From far off single organelles cannot be made out. The tones are the means of the near view (measured).
function meFar(x,y,px,F,n,s,k){
  const st=F.st[n],gap=2*myHalf,cov=mn(1,c01(0.5-s/px)-c01(0.5-(s+gap)/px)+(s<-gap?1:0)),d=det(px,1.5,8);
  let D=st===MYRRF?0.42+0.30*(0.55*vnoise(x/1.7,y/1.7,3100)+0.45*vnoise(x/4.1,y/4.1,3106)-0.5)*d:st===MYPHA||st===MYNEC?0.33:st===MYFAT?0.12:0.413;
  if(px<1.6&&st!==MYFAT&&st!==MYPHA&&st!==MYNEC){const z=meBand(F,n,x,y,0,0);D+=(mix(MED[1],MED[2],sstep(MEI-0.14,MEI+0.14,z))-MEMEAN+0.12*aa(0.08-z,0.10+px))*det(px,0.30,1.6)*(st===MYRRF?0.45:0.94)}
  gLab=st===MYRRF?'Ragged red fiber':st===MYFAT?'Adipocyte':st===MYNEC?'Necrotic muscle fiber':st===MYPHA?'Necrotic fiber with macrophages':st===MYVAC?'Fiber with rimmed vacuoles':st===MYCOX?'COX-deficient fiber':'Muscle fiber';
  if(st===MYVAC){const o=myVacuole(x,y,px,F,n);D=mix(D,0.40,myRimV);D=mix(D,0.14,o);if(o>0.5)gLab='Rimmed vacuole'}
  if(s<9||F.deep[n]){const q=aa(-meNucleus(F,n,x,y),px)*det(px,3,9);D=mix(D,0.53,q);if(q>0.5)gLab='Myonucleus'}
  D=mix(D,0.17,cov);if(cov>0.5)gLab='Endomysium';
  if((myHere>0.01||st===MYPHA)&&px<9){const q=meGuest(x,y,px);if(q>=0)D=mix(D,0.51,det(px,3,9))}
  if(k>=0){const dx=x-F.cap[k],dy=y-F.cap[k+1],r=F.cap[k+2],q=hyp(dx,dy),w=det(px,3,7),in1=aa(r-q,px)*w,l=aa(r-0.6-q,px)*w;
    D=mix(D,0.54,in1);D=mix(D,(F.cap[k+3]>>9)<4?0.55:0.13,l);if(in1>0.5)gLab=l>0.5?'Capillary lumen':'Endothelium'}
  return D
}
// Called by myoSection for the electron microscope. g: um inside the fascicle.
function myoEm(x,y,px,g){
  if(myMode===MYDM)myHere=myLoad(x,y);
  myFarTone(x,y,px,g);
  const far=0.035+0.40*myE+0.50*myH;
  if(px>=MYFAR){gLab='Muscle fascicle';oMarker=1+far;return}
  const F=myFibers(myC),s=myAt(F,x,y,g),n=myN,k=myK;
  if(n<0){gLab='Muscle fascicle';oMarker=1+far;return}
  const w=det(px,0.45,0.90);let D=0;
  if(w){
    D=-1;
    if(k>=0&&s<2&&hyp(x-F.cap[k],y-F.cap[k+1])<F.cap[k+2]+0.45)D=meCapillary(x,y,px,x-F.cap[k],y-F.cap[k+1],F.cap[k+2],F.cap[k+3]);
    if(D<0&&(myHere>0.01||F.st[n]===MYPHA)&&(s<0.4||F.st[n]===MYPHA))D=meGuest(x,y,px);
    if(D<0)D=meFiber(x,y,px,F,n,s)}
  if(w<1){const near=gLab,f=meFar(x,y,px,F,n,s,k);D=mix(f,D,w);if(w>0.5)gLab=near}
  oMarker=1+mx(0,mn(1,mix(far,D+emGrain(x,y,px),det(px,3,18))))
}
