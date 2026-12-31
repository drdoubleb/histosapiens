// ===== hepatocellular carcinoma =====
// A nodule with a fibrous capsule in a cirrhotic liver. Thin septa divide it into regions that differ in the thickness and direction of their plates,
// in pseudoglands, fat and atypia. The sheets of cells are those of 08liver_cirrhosis.js with other sizes. A vein beside the capsule holds tumor.
const HCC='Hepatocellular carcinoma · ';
//   hcK: the pattern of a region (0 thick plates, 1 pseudoglands, 2 solid, 3 fatty)     hcS: um inside a region, negative in a septum
let hcK=0,hcS=0,hcI=0,hcJ=0;
function hccRegion(x,y){
  const X=x+520*(vnoise(x/1500,y/1400,9101)-0.5),Y=y+520*(vnoise(x/1400,y/1500,9102)-0.5);
  unitBorder(X,Y,3300,0.86,9103,500,1);hcI=vI;hcJ=vJ;
  const z=h2(hcI,hcJ,9104);
  hcK=z<0.46?0:z<0.68?1:z<0.86?2:3;
  return hcS=vBS-(46*vnoise(x/420,y/400,9105)-13)+14*(vnoise(x/52,y/47,9106)-0.5)
}
// The capsule varies in thickness and is missing where the tumor has grown through it.
function hccCapsule(x,y){return mx(0,-40+330*vnoise(x/1300,y/1200,9111)+60*(vnoise(x/260,y/240,9112)-0.5)+16*(vnoise(x/52,y/47,9113)-0.5)+8*(vnoise(x/17,y/16,9114)-0.5))}
// um inside the plates of a region
function hccBedIn(x,y,k,i,j){
  const t=PI*h2(i,j,9121);
  return k===0?trabecula(x,y,74,3.3,9122,2.1,t,0.12):k===1?trabecula(x,y,92,2.8,9123,1.5,t,0.30):k===2?trabecula(x,y,150,1.7,9124,1.5,t,0.75):trabecula(x,y,86,2.4,9126,1.6,t,0.34)
}
function hccBed(x,y){hccRegion(x,y);return hccBedIn(x,y,hcK,hcI,hcJ)}
function hccPlates(x,y){return mn(hccBed(x,y),hcS)}
// ----- pseudoglands -----
// A lumen in the middle of a plate, with a ring of tumor cells of its own, in the carcinoma and in the adenoma of 08hbeta.js. Each place of a lattice
// climbs to where its plate is widest. The lumen is as large as the plate allows with a whole cell on every side, so it never meets a sinusoid. Of two
// rings that would overlap one is left out. psOf tells whose they are. wish(X,Y,i,j): the largest radius wanted at a place, or 0. It leaves the plates
// there in psBed. clear(X,Y,r): is nothing else in the way? bile: the share of lumens without any.
// Slots: 3 radius, 4 and 5 the middle, 6 what it holds, 7 its number, 8: 1 it stands, 2 it does not, 9 the direction in which it is longer.
const PSGS=58,PSGH=15.2;        // from place to place, and the height of the cells around a lumen
let psOf=null,psBed=null;
const HCPS={id:'hcc',t:null,bile:0.66,
  wish(X,Y,i,j){
    if(hccRegion(X,Y)<30)return 0;
    const k=hcK,p=hcI,q=hcJ;if(h2(i,j,9131)>=[0.13,0.93,0.10,0][k])return 0;
    psBed=(a,b)=>hccBedIn(a,b,k,p,q);return k===1?3.4+13*h2(i,j,9137)**1.5:2.8+3*h2(i,j,9137)},
  clear(X,Y,r){
    if(hccRegion(X,Y)<r+PSGH+6||massIn(X,Y,'hcc')-hccCapsule(X,Y)<r+PSGH+4||hcK===2&&hccDead(X,Y,hcS)>0.02)return false;
    unpaired(X,Y,760,9151,0.62,13,38,0.7);return unG>=r+PSGH+6}};
function psFind(i,j,A,s){
  hepSeed(i,j,PSGS,0.62,9134);let X=hepX,Y=hepY;
  const most=psOf.wish(X,Y,i,j);if(!most)return;
  const bed=psBed,X0=X,Y0=Y;let d=bed(X,Y);
  for(let n=0;n<8;n++){
    const u=bed(X+2,Y)-bed(X-2,Y),v=bed(X,Y+2)-bed(X,Y-2),l=hyp(u,v);if(l<0.5)break;
    const a=X+2.8*u/l,b=Y+2.8*v/l,e=bed(a,b);if(e<d+0.2||hyp(a-X0,b-Y0)>15)break;X=a;Y=b;d=e}
  let r=mn(d-PSGH+1,most);
  for(let n=0;n<8&&r>=2.8;n++){const l=r+PSGH-1.5,a=X+l*cos(n*PI/4),b=Y+l*sin(n*PI/4);if(bed(a,b)<1.6){r-=1.6;n=-1}}
  if(r<2.8||!psOf.clear(X,Y,r))return;
  A[s+3]=r;A[s+4]=X;A[s+5]=Y;A[s+6]=h2(j,i,9139);A[s+7]=h2(i,j,9133);A[s+9]=PI*h2(i,j,9136)
}
function psStands(T,i,j){
  const k=hepAt(T,i,j,psFind),A=T.a;if(!A[k+3])return -1;
  if(!A[k+8]){
    const r=A[k+3],X=A[k+4],Y=A[k+5],own=A[k+7];let ok=1;
    for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++)if(a||b){const l=hepAt(T,i+a,j+b,psFind);if(A[l+3]&&A[l+7]<own&&hyp(A[l+4]-X,A[l+5]-Y)<r+A[l+3]+2*PSGH+1)ok=2}
    A[hepAt(T,i,j,psFind)+8]=ok}
  return A[k+8]===1?k:-1
}
// The distance from the middle of a lumen to its edge in the direction t
function psEdge(R,t,a,i,j){const c=cos(t-a),s=sin(t-a);return R*(1+0.26*(vnoise(1.7*cos(t)+i%91,1.7*sin(t)+j%87,9138)-0.5))/hyp(c/1.18,s*1.10)}
// hcL: um outside the nearest lumen, hcLZ: what it holds. Its middle (from the point), radius, direction and place follow.
let hcL=0,hcLZ=0,hcLU=0,hcLV=0,hcLR=0,hcLA=0,hcLI=0,hcLJ=0;
function hccLumen(x,y,k){hcL=99;if(k===3)return 99;psOf=HCPS;return psLumen(x,y)}
function psLumen(x,y){
  hcL=99;
  if(!psOf.t){const o=psOf;o.t=hepTable(64,11);retainGeometry(o.id,()=>{o.t=null})}
  const T=psOf.t,i0=floor(x/PSGS),j0=floor(y/PSGS),A=T.a;
  // Slot 10 of a place keeps which of the nine around it hold a gland, a bit for each above the lowest. Most hold none.
  let m=A[hepAt(T,i0,j0,psFind)+10];
  if(!m){m=1;for(let n=0;n<9;n++)if(psStands(T,i0+n%3-1,j0+floor(n/3)-1)>=0)m+=2<<n;A[hepAt(T,i0,j0,psFind)+10]=m}
  for(let n=0;m>1;n++){
    m>>=1;if(!(m&1))continue;
    const i=i0+n%3-1,j=j0+floor(n/3)-1,q=psStands(T,i,j);
    const u=x-A[q+4],v=y-A[q+5],r=hyp(u,v),R=A[q+3];if(r>1.35*R+PSGH+14)continue;
    const g=r-psEdge(R,atan2(v,u),A[q+9],i,j);
    if(g<hcL){hcL=g;hcLZ=A[q+6];hcLU=u;hcLV=v;hcLR=R;hcLA=A[q+9];hcLI=i;hcLJ=j}}
  return hcL
}
// The cells around a lumen, in place of those of the sheet: wedges with the nucleus away from the lumen. Leaves the registers of sheetDraw.
function psCells(x,y,px,T,E0,H0){
  const cells=det(px,1.8,3.6),fine=det(px,0.6,1),L=hcL,R=hcLR,I=hcLI,J=hcLJ,t=atan2(hcLV,hcLU),r=hyp(hcLU,hcLV),n=mx(5,Math.round(TAU*(R+8)/12.8)),q=(t/TAU+0.5)*n,
    k=floor(q)%n,z=h2(k+I*31,J,9140),high=PSGH+2.2*(z-0.5);
  if(L>high)return false;
  const f=q-floor(q)-0.5,side=(0.5-abs(f))*TAU/n*r;
  shI=I*64+k+7e5;shJ=J;shB=mn(side,high-L);
  let m=0;hepNuc=0;
  const dots=px>2.9&&px<(T.crowd>1.5?12:6);   // (as in sheetFar)
  if(cells||dots){
    const w=h2(J,k+I*31,9140),t1=((k+0.5+0.16*(w-0.5))/n-0.5)*TAU,rn=T.nuc*(0.88+0.24*z),d=psEdge(R,t1,hcLA,I,J)+high-rn-1.9-1.3*w,c=cos(t1),s=sin(t1),dx=hcLU-d*c,dy=hcLV-d*s,
      a=dx*c+dy*s,b=dy*c-dx*s;
    if(dots){
      const e=(E0+0.093*speck(x/20,y/20)-0.042)*(1+0.12*(z-0.5)),n=hepNuc=discShare(hyp(dx,dy),rn,px);hepOpen=0;
      lightStain(exp(-0.65*H0-0.045*e)*(1+n*T.dark[0]),exp(-0.70*H0-0.85*e)*(1+n*T.dark[1]));return true}
    if(px>=CELL_PX||!cellEdge||cellAsk(I*64+k,J,9140,dx,dy,rn,rn,1,0)){m=nucl(a,b,rn,rn*(0.90+0.08*w),1,0,px,T.dens*(1+T.atypia*(z-0.5)),T.ves);hepNuc=mn(1,nM)}
    if(px<1.3&&w<T.nucleoli)m+=1.5*hepNuc*aa(0.75+0.5*w-hyp(a-0.6,b+0.7*(w-0.3)),px)*det(px,0.5,1.3)}
  const tone=1+0.12*(z-0.5),edge=fine*mx(line(side,0.40,px+0.3)*sstep(0,3,L),line(high-L,0.40,px+0.3));
  hepOpen=0;hepE=(E0+0.093*speck(x/20,y/20)-0.042*sstep(0.8,2.9,px))*tone+0.27*edge+0.20*line(L-0.5,0.55,px+0.2)*det(px,1,3)-0.10*hepNuc*cells;
  hepH=H0+mix(0.11*T.crowd,m,cells)+0.09*edge;return true
}
// What a lumen holds: pale pink fluid that has drawn back a little from the cells, a clump of bile in a clear space, or nothing. The registers of the
// lumen are given as they were found. Y: the bile there so far.
function psFill(x,y,px,L,LZ,LR,LU,LV,Y,lab){
  const c=aa(-L,px),fluid=LZ<0.42?aa(-L-0.5-1.6*vnoise(x/4.6,y/4.8,9195),px+0.4):0,b=LZ>psOf.bile?aa(LR*(0.62+0.24*vnoise(x/5.2,y/5.6,9197))-hyp(LU+0.12*LR,LV-0.1*LR)+0.5*speck(x*0.6,y*0.6),px+0.2):0;
  hepE=mix(mix(hepE,0.04+0.27*fluid*(0.8+0.4*vnoise(x/6,y/6,9195)),c),0.26+0.10*speck(x/1.6,y/1.6)*secFibre,b);hepH=mix(mix(hepH,0.012+0.02*fluid,c),0.21,b);hepNuc*=1-c;
  if(c>0.5)gLab=b>0.5?'Bile in a pseudogland':lab;
  return b?mx(Y,b*(1.30+0.40*vnoise(x/3.1,y/3.3,9196))):Y
}
// Bile that stays behind in a canaliculus, halfway along the wall between a cell and its nearest neighbor. (That point always lies on their wall.) T.bile:
// the share of cells with such a plug. Slots: 3 its radius, 4 and 5 the middle, 6 and 7 the direction of the wall, 8 how long it is, 9 for hepRound.
let psPlugs=null,psQ=0;         // psQ: um inside the plug, which all but fills the widened canaliculus
function plugFind(a,b,A,p){
  const T=shT,o=T.seed*HEPOWN,i=a-o,j=b,S=T.size;
  hepSeed(i,j,S,0.72,T.seed);const X=hepX,Y=hepY;let g=1e9,U=0,V=0,m=0;
  for(let n=0;n<9;n++)if(n!==4){hepSeed(i+n%3-1,j+floor(n/3)-1,S,0.72,T.seed);const l=hyp(hepX-X,hepY-Y);if(l<g){g=l;U=hepX;V=hepY;m=n}}
  // (two cells that are each other's nearest neighbors find the same plug)
  const I=i+m%3-1,J=j+floor(m/3)-1,first=j<J||j===J&&i<I,e=first?i:I,f=first?j:J,q=h2(e,f,9193);if(q>=0.36)return;
  let x=(X+U)/2,y=(Y+V)/2;const P=x,Q=y,z=h2(f,e,9193),l=1+0.9*h2(e,f,9194);
  for(let n=0;n<4;n++){const u=x+1.5*wave(x*0.079+11,y*0.079),v=y+1.5*wave(y*0.079+57,x*0.079);x+=P-u;y+=Q-v}   // back through the bend of the walls
  if(q>=T.bile(x,y)||(T.bed||T.room)(x,y)<1.1+2.2)return;
  // Both lie in the island of this place, or there is no wall between them here.
  const H=shHome.a,h=pltN?8:6;for(const k of [hepAt(shHome,a,b,homeFind),hepAt(shHome,I+o,J,homeFind)])if(!H[k+3]||H[k+h]!==pltI||H[k+h+1]!==pltJ)return;
  const c=(Y-V)/g,s=(U-X)/g,N=hepSheets.a;let r=mn(1.3+1.8*z*z,T.room(x,y)-2.2);
  // clear of both nuclei
  for(const k of [hepAt(hepSheets,a,b,sheetPlace),hepAt(hepSheets,I+o,J,sheetPlace)])if(N[k+3]){const u=N[k+4]-x,v=N[k+5]-y,d=hyp(u,v)+1e-6;r=mn(r,(d-1.04*N[k+3]-0.4)/(1+(l-1)*abs(u*c+v*s)/d))}
  if(r<1.1)return;
  A[p+3]=r;A[p+4]=x;A[p+5]=y;A[p+6]=c;A[p+7]=s;A[p+8]=l
}
function sheetPlug(x,y,px,T){ // how much of the pixel lies in such a canaliculus. Call it when the cell has been looked up.
  if(!psPlugs){psPlugs=hepTable(256,10);retainGeometry(psOf.id,()=>{psPlugs=null})}
  shT=T;const A=psPlugs.a,a=shI+T.seed*HEPOWN;let g=-9;
  for(let m=hepRound(psPlugs,a,shJ,plugFind,9),n=0;m;n++,m>>=1)if(m&1){
    const k=hepAt(psPlugs,a+n%3-1,shJ+floor(n/3)-1,plugFind),u=x-A[k+4],v=y-A[k+5];if(u*u+v*v<64)g=mx(g,A[k+3]-hyp((u*A[k+6]+v*A[k+7])/A[k+8],v*A[k+6]-u*A[k+7]))}
  psQ=g-0.35;return aa(g,px+0.1)
}
function plugDraw(x,y,px,c){ // the stain of the bile
  const q=aa(psQ,px+0.1)*det(px,2,2.9);c*=det(px,1,3);
  hepE=mix(mix(hepE,0.10,c),0.25,q);hepH=mix(mix(hepH,0.02,c),0.20,q);hepNuc*=1-mx(c,q);if(q>0.5)gLab='Bile plug';return q*(1.20+0.40*vnoise(x/2.3,y/2.5,9196))
}
let fatR=0;   // the radius of the droplet that hccFat or benignFat has found
function hccFat(x,y){ // um outside a fat droplet
  const S=25,i0=floor(x/S),j0=floor(y/S),A=hepFats.a;let g=99,r=0;
  for(let m=hepRound(hepFats,i0,j0,hccFatFind,7),n=0;m;n++,m>>=1)if(m&1){const q=hepAt(hepFats,i0+n%3-1,j0+floor(n/3)-1,hccFatFind),d=hyp(x-A[q+4],y-A[q+5])-A[q+3];if(d<g){g=d;r=A[q+3]}}
  fatR=r;return g   // (a search for a droplet may ask for others)
}
// From farther off half of the places that a droplet could take hold one (the others are too close to a sinusoid), and then only their share is left.
function hccDrop(i,j){return h2(i,j,9141)<0.40*sstep(0.2,0.55,vnoise(i*25/260,j*25/240,9142))?mn(cellInr(i,j,25,0.7,9143)-0.5,2.5+10*h2(i,j,9144)**1.4):0}
// The same for the lumens of the pseudoglands
function hccGlands(x,y,px){return px<48?fatCover(x,y,px,PSGS,0.62,9134,hccLumenDrop):0.027}
function hccLumenDrop(i,j){return h2(i,j,9131)<0.38?3.4+10*h2(i,j,9137)**1.5:0}
function hccFatMean(x,y,px){return px<24?fatCover(x,y,px,25,0.7,9143,hccDrop):0.107*sstep(0.2,0.55,vnoise(x/260,y/240,9142))}
function hccFatFind(i,j,A,s){
  const S=25,z=h2(i,j,9141);if(z>=0.80)return;
  hepSeed(i,j,S,0.7,9143);const X=hepX,Y=hepY,bed=hccBed(X,Y);
  if(z>=(hcK===3?0.80*sstep(0.2,0.55,vnoise(i*S/260,j*S/240,9142)):0.035))return;
  const r=mn(cellInr(i,j,S,0.7,9143)-0.5,2.5+10*h2(i,j,9144)**1.4);
  if(r<2.4||bed<r+1.4||hcS<r+3||hccLumen(X,Y,hcK)<PSGH+r+1)return;A[s+3]=r;A[s+4]=X;A[s+5]=Y
}
// Free plate around a place in the tumor
function hccFree(x,y){
  let d=mn(hccBed(x,y),hcS);const k=hcK;
  d=mn(d,hccLumen(x,y,k)-PSGH-1.6);d=mn(d,hccFat(x,y)-0.6);
  d=mn(d,massIn(x,y,'hcc')-hccCapsule(x,y));
  unpaired(x,y,760,9151,0.62,13,38,0.7);return mn(d,unG-5)
}
const HCT=[0,1,2,3].map(k=>({size:[17.4,17.8,16.2,18.6][k],seed:9161+20*k,nuc:[4.7,4.5,5.3,4.3][k],ves:0.62,dens:[1.85,1.8,2.05,1.7][k],atypia:[0.55,0.4,1,0.3][k],nucleoli:0.6,bile:()=>k===1?0.14:0.05,net:[74,92,150,86][k],crowd:1.85,grain:[0.74,0.72,0.55,0.74][k],room:hccFree}));
// How much of the solid growth has died here
function hccDead(x,y,S){return sstep(0.60,0.66,0.5+0.31*wave(x/330+4,y/300)+0.15*wave(y/118+11,x/126)+0.05*wave(x/36,y/34+7))*sstep(60,200,S)}
function hccTumor(x,y,px,D){
  if(!hepBodies)hepTables();sheetTables();psOf=HCPS;
  const cap=hccCapsule(x,y);
  if(px>=60){
    // From far off the septa and the necrosis fade into the whole.
    hccRegion(x,y);const f=det(px,150,900),n=hcK===2?f*hccDead(x,y,hcS):0;
    hccFar(x,y,px,aa(D-cap,1+0.8*px)*mix(1,aa(hcS,1+0.8*px),f),hcK);
    if(n){oE=mix(oE,0.67,n);oH=mix(oH,0.10,n);if(hepStain)oMarker*=1-n;if(n>0.5)gLab=HCC+'necrosis'}
    return}
  if(D<cap&&cap>0)return hccShell(x,y,px,D,cap);
  hccRegion(x,y);const k=hcK,S=hcS,i=hcI,j=hcJ;
  if(S<0){
    gLab=HCC+'septum';if(px<CELL_PX)cellEdge=true;
    fibroF(x,y,px,0.66,1.2*S+13*vnoise(x/40,y/38,9171),(X,Y)=>1.2*hccRegion(X,Y)+13*vnoise(X/40,Y/38,9171),0.9);hepCollagen(1);
    roundCells(x,y,px,(X,Y)=>0.08+0.5*cloud(X,Y,90,0.12),(X,Y)=>-hccRegion(X,Y),9173);return}
  unpaired(x,y,760,9151,0.62,13,38,0.7);
  if(unG<0){unpairedDraw(x,y,px);return}
  if(unG<4){gLab=HCC+'stroma';oE+=0.62;oH+=0.06;hepCollagen(0.9);return}
  const nec=k===2?hccDead(x,y,S):0;
  if(nec>0.5){ // coagulative necrosis: granular pink with dust
    gLab=HCC+'necrosis';const g=0.5+0.5*speck(x/2.1,y/2.3)*secFibre;
    oE+=0.60+0.22*(vnoise(x/16,y/14,9177)-0.5)+0.14*g;oH+=0.06;
    if(px<5){const w=det(px,1.4,5);voro(x,y,9.5,0.9,9178);if(h2(vI,vJ,9179)<0.36)oH+=w*nucl(vDx,vDy,0.8+1.1*h2(vJ,vI,9179),0.8+0.8*h2(vI,vJ,9180),1,0,px,2.4,0)}
    if(hepStain)oMarker=0.02;return}
  if(px>=48){hccFar(x,y,px,1,k);return}
  const bed=hccBedIn(x,y,k,i,j);
  hccCells(x,y,px,k,px>2.9?bed:mn(bed,S),hccFree,(X,Y)=>{const q=hccRegion(X,Y);return q<6||massIn(X,Y,'hcc')-hccCapsule(X,Y)<6?9:hccBedIn(X,Y,hcK,hcI,hcJ)})
}
function hccPink(x,y,k){return (k===3?0.70:0.82)+0.16*vnoise(x/330,y/300,9182)}   // how eosinophilic the cells are
function hccFar(x,y,px,t,k){
  gLab=t>0.5?'Hepatocellular carcinoma':HCC+'capsule';
  sheetTone(HCT[k],[0.139,0.101,0.062,0.096][k],hccPink(x,y,k),0.165);
  if(k===3)lightMix(hepE,hepH,0.012,0.004,hccFatMean(x,y,px));else if(k===1)lightMix(hepE,hepH,0.12,0.02,hccGlands(x,y,px));
  oE+=mix(0.62,hepE,t);oH+=mix(0.09,hepH,t);if(px<230)oE+=0.12*lowGrain(x,y)*sstep(16,64,px)*det(px,60,230)+t*farGrain(x,y,px);
  if(hepStain)oMarker=mix(hepStain===1?0.9:hepStain===2?0.3:0,hccMean(k)*stainGrain(x,y,px),t)
}
function hccPatch(x,y){return vnoise(x/310,y/280,9203)}   // where the cells hold more of a marker
function hccMean(k){const s=hepStain;return s===1?0.02:s===2?0.022:s===8?0.66:s===9?0.045:s===10?0.03+0.46*sstep(0.16,0.44,hccPatch(gX,gY)):s===11?0.26+0.49*sstep(0.1,0.8,0.5*hccPatch(gX,gY)+0.25):s===12?0.34:s===13?0.45:0.004}
function hccCells(x,y,px,k,bed,free,line2){
  gLab=HCC+['thick plates','pseudoglands','solid growth','fatty change'][k];
  const lab=gLab,T=HCT[k],F=px<12?hccFat(x,y):99,FR=fatR,L=px<9?hccLumen(x,y,k):99,LZ=hcLZ,LR=hcLR,LU=hcLU,LV=hcLV,E0=hccPink(x,y,k),
    d=mx(sheetSharp(x,y,px,bed,hccPlates),mn(9,PSGH+2-L)),w=sheetDraw(x,y,px,T,d,E0,0.165),plug=px<=2.9&&d>3.4&&L>PSGH+2&&F>4?sheetPlug(x,y,px,T):0,ring=L<PSGH+2&&psCells(x,y,px,T,E0,0.165);
  if(hepOpen<0.5)gLab=lab;
  // Prominent nucleoli, a few inclusions of cytoplasm in the nucleus, and mitoses
  if(px<1.3&&shR&&!ring){
    const q=hepAt(hepSheets,shI+T.seed*HEPOWN,shJ,()=>{}),A=hepSheets.a,dx=x-A[q+4],dy=y-A[q+5],z=h2(shI,shJ,9183),r=hyp(dx,dy);
    if(z<0.62&&hepNuc>0.3)hepH+=1.5*aa(0.75+0.55*z-hyp(dx-0.9*(z-0.3),dy+0.7),px)*det(px,0.5,1.3);
    if(z>0.982&&shR>4.4){const m=aa(0.52*shR-r,px);hepH=mix(hepH,0.12,m);hepE=mix(hepE,0.85,m);if(m>0.5)gLab=HCC+'nuclear pseudoinclusion'}}
  if(px<4&&!ring){
    const z=h2(shI,shJ,9184),mit=k===2?0.0052:0.0022;
    if(z<mit&&shR){
      const q=hepAt(hepSheets,shI+T.seed*HEPOWN,shJ,()=>{}),A=hepSheets.a,X=A[q+4],Y=A[q+5];
      if(hepOnce(shI,shJ,9185+k,X,Y,(a,b)=>free(a,b)>5.4?1:0)){
        const t=TAU*h2(shJ,shI,9184),dx=x-X,dy=y-Y,r=hyp(dx,dy),c=det(px,1.6,4);
        if(r<8){hepH=mix(hepH,0.10,aa(shR+1.4-r,px)*c);hepH+=c*mitosis(dx*cos(t)+dy*sin(t),dy*cos(t)-dx*sin(t),5.0,h2(shI,shJ,9186),px,z<0.0004?3:2,9);if(r<5.5&&nM>0.3)gLab=HCC+'mitosis'}}}}
  sheetSinus(x,y,px,d,line2,9191,0.80,true);
  let Y=plug?plugDraw(x,y,px,plug):0;   // bile between the tumor cells
  if(L<px+0.6)Y=psFill(x,y,px,L,LZ,LR,LU,LV,Y,HCC+'pseudogland lumen');
  if(F<px+0.6){const c=fatOver(F,FR,px);hepNuc*=1-c;Y*=1-c}
  else if(px>=9&&(k===1||k===3&&px>=12)){const c=k===3?hccFatMean(x,y,px):hccGlands(x,y,px);if(k===3)lightMix(hepE,hepH,0.012,0.004,c);else lightMix(hepE,hepH,0.12,0.02,c);hepOpen=1-(1-hepOpen)*(1-c)}
  oE+=mix(0.71,hepE,w);oH+=mix(k===2?0.46:0.34,hepH,w);oY+=Y*w;
  if(hepStain)hccStain(x,y,px,d,w,k,mn(L,F),line2)
}
function hccStain(x,y,px,d,w,k,hole,bed){
  const s=hepStain,q=px<12?h2(shI,shJ,9201):0.5,q2=px<12?h2(shI,shJ,9202):0.5,solid=(1-hepOpen)*(hole<0?0:1),grain=secDetail?0.12*secDetail*speck(x/1.6,y/1.7):0,patch=hccPatch(x,y),nuc=hepNuc;let m=0;
  if(s===1)m=0.10*line(abs(d),0.3,px+0.2)*det(px,0.6,2);
  else if(s===2)m=sheetFiber(x,y,px,d,bed)*sstep(0.50,0.64,vnoise(x/34,y/31,9204))*0.9*det(px,1.6,6);   // only scraps of the framework are left
  else if(s===8)m=(0.80+0.24*(q-0.5)+grain)*(1-0.20*nuc);
  else if(s===9)m=0.98*mx(line(abs(d-0.1),0.75,px+0.2),0);
  else if(s===10){
    // (from farther off each pixel holds stained cells and others)
    const p=0.86*sstep(0.16,0.44,patch),v=px<12?det(px,6,26):0;
    m=v?(q<p?0.34+0.62*q2+grain+0.22*line(shB,0.7,px+0.3):0.03)*(1-0.80*nuc):0;if(v<1)m=mix(0.03+(k===2?0.56:0.60)*p,m,v)}
  else if(s===11)m=(0.30+0.56*sstep(0.1,0.8,0.5*patch+0.5*q)+grain)+0.16*nuc;
  else if(s===12)m=(0.36+0.3*(q-0.5)+grain)*(1-0.25*nuc);
  else if(s===13)m=albuminDots(x,y,px,0.45+0.45*q,nuc);
  if(s>2&&s!==9)m=px>2.9?stainOpen(m,hole<0?1:hepOpen):m*solid;
  oMarker=mix(hccMean(k),m,w)
}
// The capsule: collagen along the edge, with flattened vessels, trapped ductules and lymphocytes
function hccShell(x,y,px,D,cap){
  gLab=HCC+'capsule';if(px<CELL_PX)cellEdge=true;
  const f=(X,Y)=>1.25*massIn(X,Y,'hcc')+11*vnoise(X/46,Y/43,9211)+4*vnoise(X/15,Y/16,9212);
  fibroF(x,y,px,0.80,f(x,y),f,1.15);hepCollagen(1);
  roundCells(x,y,px,(X,Y)=>0.03+0.55*cloud(X,Y,115,0.20),(X,Y)=>{const g=massIn(X,Y,'hcc');return mn(g,hccCapsule(X,Y)-g)},9214)
}
// ----- tumor in a vein -----
// A branch of the portal vein just outside the capsule, in the coordinates of the liver before it was pushed aside. hvG: um inside its wall.
const HVX=-100640,HVY=585480,HVA=430,HVB=285,HVT=0.9;
let hvG=0,hvQ=0;
function hccVein(x,y){
  const p=x-HVX,q=y-HVY;if(abs(p)>900||abs(q)>900)return hvG=-900;
  const c=cos(HVT),s=sin(HVT),u=p*c+q*s,v=q*c-p*s,r=hyp(u/HVA,v/HVB)+1e-6,g=hyp(u/(HVA*HVA*r),v/(HVB*HVB*r));
  // The cast of tumor fills most of the lumen and clings to one side.
  hvQ=(1-hyp((u+66)/(HVA-104),(v-34)/(HVB-66)))/hyp((u+66)/((HVA-104)**2),(v-34)/((HVB-66)**2))*hyp((u+66)/(HVA-104),(v-34)/(HVB-66))+46*(vnoise(x/92,y/85,9221)-0.5)+15*(vnoise(x/29,y/27,9222)-0.5);
  return hvG=(1-r)/g+20*(vnoise(x/150,y/140,9223)-0.5)
}
const HVW=15;
const HVTUM={size:17.4,net:80,seed:9231,nuc:4.7,ves:0.62,dens:1.9,atypia:0.6,crowd:1.25,room:(x,y)=>{hccVein(x,y);return mn(mn(hvG-HVW-4,hvQ),hvBed(x,y))}};
function hvBed(x,y){return trabecula(x,y,80,3.0,9248,1.7,1.9,0.2)}
function hccVeinDraw(x,y,px){
  const g=hvG,q=mn(hvQ,g-HVW-4);
  if(!hepBodies)hepTables();sheetTables();
  if(g<HVW){
    gLab='Portal vein · wall';
    fibroF(x,y,px,0.72,1.3*g,(X,Y)=>1.3*hccVein(X,Y),1.2,1,(X,Y)=>{const G=hccVein(X,Y);return 5.4+mn(G,HVW-2.4-G)});hepCollagen(0.85);
    if(px<4&&g>HVW-2.4-px){ // the endothelium
      const p=x-HVX,v=y-HVY,c=cos(HVT),s=sin(HVT),t=atan2((v*c-p*s)/HVB,(p*c+v*s)/HVA),k=floor((t/TAU+0.5)*88),m=bandC(g,HVW-2.4,HVW,px);
      oE=mix(oE,0.45,m);oH=mix(oH,h2(k,3,9225)<0.75?nucl((t-((k+0.5)/88-0.5)*TAU)*hyp(HVA*sin(t),HVB*cos(t)),g-HVW+1.2,5.2,1.1,1,0,px,1.9,0.2):0,m);
      if(hepStain===9)oMarker=0.95*m;if(m>0.5)gLab='Portal vein · endothelium'}
    return}
  if(q<=0){
    if(q>-2.2){gLab='Endothelium over the tumor';oE+=0.48;oH+=0.10;if(hepStain===9)oMarker=0.95;return}
    blood(x,y,px);gLab='Portal vein · blood';if(hepStain)oMarker=0;return}
  gLab=HCC+'tumor in a portal vein';
  const lab=gLab,d=sheetSharp(x,y,px,hvBed(x,y),hvBed),W=px<12?sheetDraw(x,y,px,HVTUM,d,0.92,0.165):0;
  if(!W){oE+=0.74;oH+=0.30;if(hepStain)oMarker=hccMean(0);return}
  if(px<1.3&&hepNuc>0.3&&shR){const p=hepAt(hepSheets,shI+HVTUM.seed*HEPOWN,shJ,()=>{}),A=hepSheets.a;hepH+=1.5*aa(1.0-hyp(x-A[p+4]-0.4,y-A[p+5]+0.6),px)*det(px,0.5,1.3)}
  sheetSinus(x,y,px,d,hvBed,9251,0.8,true);if(hepOpen<0.5)gLab=lab;
  oE+=mix(0.74,hepE,W);oH+=mix(0.30,hepH,W);
  if(hepStain)hccStain(x,y,px,d,W,0,99,hvBed)
}
