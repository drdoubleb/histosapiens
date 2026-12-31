// ===== extrahepatic (perihilar) cholangiocarcinoma =====
// A large duct adenocarcinoma of the common hepatic duct just below the confluence. It grows inside the wall and has no outline of its own. Its first
// glands lie deep to a normal lining. Then the wall thickens on both sides, the lining turns dysplastic and the lumen narrows like a funnel to a slit.
// On the left the tumor frays into the fat, on the right it stops at the adventitia of the portal vein. Everything is measured from the outline of the
// real duct (ec0). Above the stricture the hepatic ducts are wide (hepaticWiden) and the liver is cholestatic (the rule 'ecca' in 08liver.js).
const ECC='Perihilar cholangiocarcinoma · ';
const ECT=639.6,ECNX=-36420,ECNY=641350;     // the level of the stricture (mm) and the middle of the nerve (um)
const ECWALL=800,ECVEIN=610;                 // um from the lumen: the thickness of the normal wall, and on the right the adventitia of the vein
let ecDuct=null,ecLiver=null,ecMid=null;
// The middle of the duct at each level, every 0.25 mm from 628 mm down. The course is that of the common hepatic duct in 06_world.js.
function hilarMiddle(Y){
  if(!ecMid){
    const p=crSpline([[-44,621],[-39,625.5],[-34,630.5],[-33,642],[-33.5,656],[-33,670]],false,0.1);ecMid=[];
    for(let j=0,i=0;j<112;j++){const y=628+j/4;while(p[i+3]<y)i+=2;ecMid.push(mix(p[i],p[i+2],(y-p[i+1])/(p[i+3]-p[i+1])))}}
  const t=mx(0,mn(110,(Y-628)*4)),k=floor(t);return mix(ecMid[k],ecMid[k+1],t-k)
}
function hilarCarcinoma(cbd,liver){
  ecDuct=cbd.sh;ecLiver=liver;
  NEW(add('Common hepatic duct',mkShape([-40.6,630.4,-28.4,630.4,-28.4,651.4,-40.6,651.4],0.6,0.2,true),0,hilarField,{path:'ecca'}));
  ORG.splice(ORG.indexOf(cbd),0,ORG.pop())
}
// How far the hepatic ducts above the stricture are widened (um). r: the radius of the branch (mm), u: mm beyond the outlet of the tree.
let hepWide=0;
function hepaticWiden(r,u){return hepWide?mix(22,560,sstep(0.04,1.3,r))*(u===undefined?1:sstep(-3,1.5,u)):0}
function hilarEase(a,b,t){const u=c01((t-a)/(b-a));return u*u*u*(u*(6*u-15)+10)}
//   ecK: how much of the wall the tumor has taken at this level (0 to 1)    ecS: how far the lumen has narrowed there    ec0: um from the old lumen
//   ecG: um from the lumen, negative in it    ecD: um inside the tumor    ecA: um along the duct
let ecS=0,ecK=0,ec0=0,ecG=0,ecD=0,ecA=0;
function hilarAt(x,y){
  const X=x/1000,Y=y/1000,side=X<hilarMiddle(Y)?0:1,t=Y-ECT+(side?-0.35:0.25);ecA=y;
  ecK=hilarEase(-7.2,-2.4,t)*hilarEase(10.6,5.2,t);
  if(!ecK){ecS=0;ecD=-1e3;return}
  ecS=hilarEase(-5.4,-0.2,t)*hilarEase(8.4,2.4,t);
  const z=ec0=sdf(ecDuct,X,Y)*1000,rough=sstep(0.06,0.42,ecK);
  ecG=z+ecS*(1590+(side?-190:190)*(vnoise(y/1700,5,9604)-0.5)*2+80*(vnoise(y/430,side,9605)-0.5)+42*(vnoise(y/120,side+2,9605)-0.5));
  let D=(side?0:2350*sstep(0.30,1,ecK)*(0.60+0.80*vnoise(y/2300,1,9602)))-120+1040*c01(ecK/0.42)-z+rough*(260*(vnoise(x/235,y/205,9606)-0.5)+84*(vnoise(x/74,y/68,9607)-0.5)+34*(vnoise(x/23,y/21,9610)-0.5));
  if(side)D=mn(D,ECVEIN-z+30*(vnoise(y/90,3,9608)-0.5));
  else if(z>500)D=mn(D,sdf(ecLiver,X,Y)*1000-90+60*(vnoise(x/80,y/75,9609)-0.5));
  ecD=D
}
// ----- the nerve -----
// A cross section of a nerve with tumor in its sheath. ecR: um outside the fibers, ecQ: the depth of the sheath here.
let ecR=0,ecQ=0,ecT=0;
function hilarNerve(x,y){
  const p=x-ECNX,q=(y-ECNY)*1.12;if(abs(p)>420||abs(q)>420)return ecR=999;
  ecT=atan2(q,p);ecR=hyp(p,q)-(150+9*sin(3*ecT));
  ecQ=11+(sstep(2.5,1.7,abs(wrapA(ecT-0.9)))*(66+13*sin(4*ecT)+8*sin(9*ecT)));return ecR
}
// ----- glands -----
//   egE: um inside the epithelium, negative in the stroma; beyond egW it is lumen
let egE=0,egW=0;
function hilarGlands(x,y){
  const X=x+46*wave(x/118,y/109)+19*wave(y/41+7,x/43),Y=y+46*wave(y/112+23,x/121)+19*wave(x/40+3,y/42);
  unitBorder(X*0.92,Y*1.09,205,0.94,9611,36,1);
  const z=h2(vI,vJ,9612)/(0.45+1.1*vnoise(x/1150,y/1050,9618)),q=h2(vJ,vI,9612),in0=sstep(-40,700,ecD);
  egW=17+9*q+7*(vnoise(x/43,y/47,9613)-0.5);
  if(z>0.34+0.50*in0){egE=-60;return}
  // A slot pulled out along one axis, with a fold or two
  const t=PI*h2(vI,vJ,9614),c=cos(t),s=sin(t),k=1+1.5*q,u=(vDx*c+vDy*s)/k,v=(vDy*c-vDx*s)*(1+0.24*q),r=hyp(u,v)+0.1,
    R=26+44*h2(vI,vJ,9615)*(0.6+0.8*z);
  egE=sMin(R*(1+0.52*(vnoise(1.5*u/r+vI%50,1.5*v/r+vJ%50,9616)-0.5)+0.24*(vnoise(4*u/r,4*v/r+vI%50,9617)-0.5))-r,vB-9,12)
}
// Epithelium of the tumor around a place, in the glands or in the sheath of the nerve. Glands keep clear of the mucosa and of the fat at the front.
function hilarEpi(x,y){
  hilarAt(x,y);hilarNerve(x,y);
  if(ecR<ecQ+14){egW=20+4*sin(6*ecT);return egE=mn(ecR-6,ecQ-13-ecR)}
  hilarGlands(x,y);
  return egE=mn(mn(egE,hilarRoom()),ecR-ecQ-12)
}
function hilarRoom(){return mn(ecD-(ec0>ECWALL-60?330:6),ecG-mix(ECM+40,58,sstep(0.2,0.6,ecK)))}
const ECN={};
function hilarNuclei(x,y,px,at,seed){ // tall, crowded nuclei that stand on the base; at(X,Y): um inside the epithelium. One table for each such field.
  if(!ECN[seed]){ECN[seed]=hepTable(256,11);retainGeometry('ecca',()=>{ECN[seed]=null})}
  return epiNuclei(x,y,px,ECN[seed],ECNS,(i,j,A,p)=>{
    hepSeed(i,j,ECNS,0.62,seed);const X=hepX,Y=hepY,e=at(X,Y),w=egW;if(e<1.2||e>0.84*w)return;
    const r=3.4+1.8*h2(i,j,seed+1),k=0.56+0.26*h2(i,j,seed+3),u=at(X+3,Y)-at(X-3,Y),v=at(X,Y+3)-at(X,Y-3),l=hyp(u,v)+1e-6,t=atan2(v,u)+0.9*(h2(i,j,seed+2)-0.5),
      s=mx(0,r+1.2-e)-mx(0,e+r+2-w),X1=X+s*u/l,Y1=Y+s*v/l;   // a step to where it fits between the base and the lumen
    fitInside(X1,Y1,r,k,cos(t),sin(t),(m,n)=>{const f=at(m,n);return f>0.8&&f<egW-1.6},3.4,2.6);if(!fitR)return;
    A[p+3]=fitR;A[p+4]=X1+fitX;A[p+5]=Y1+fitY;A[p+6]=cos(t);A[p+7]=sin(t);A[p+8]=k;A[p+9]=h2(j,i,seed+1)},1.75,0.58,0.45)
}
const ECNS=7.3;
function hilarEpithelium(x,y,px,e,w,at,seed,lab){
  const f=det(px,1.3,3.9),lum=aa(e-w,px),apex=sstep(0.45,0.95,e/w);
  gLab=lum>0.5?ECC+'gland lumen':lab;
  let H=0.15-0.05*apex,E=0.40-0.07*apex+0.09*speck(x/2.1,y/2.3)*secFibre+0.15*line(e,0.5,px+0.2);
  if(f)H+=mix(0.40*stipple(x,y,px),hilarNuclei(x,y,px,at,seed),f);else{H+=0.40*stipple(x,y,px);hepNuc=0.3}
  const mu=0.20*sstep(0.42,0.70,vnoise(x/52,y/47,9621));
  oE+=mix(E,0.04+0.5*mu,lum);oH+=mix(H,0.02+0.25*mu,lum);oY+=0.02*(1-f);
  if(hepStain)oMarker=(1-lum)*(hepStain===6?(0.88+0.2*(vnoise(x/60,y/55,9622)-0.5))*(1-0.35*hepNuc):hepStain===13?0.012:0.004)
}
// ----- the lining and the front -----
const ECM=110,ECFRONT=900;    // um: the normal mucosa, and how far on either side of its edge tumor and fat mix
function hilarDysplastic(){return ecK>0.30+0.16*(vnoise(ecA/420,ec0<-900?1:0,9630)-0.5)}
function hilarLin(){return mix(27,40,vnoise(ecA/170,2,9631))}
// In parts of the narrowest stretch the lining is lost.
function hilarUlcer(){return sstep(0.50,0.62,vnoise(ecA/1500,ecG<ec0+1?12:9,9632))*sstep(0.80,1,ecS)}
// Does a cell of the fat still stand here? Decided at its middle. Tongues of tumor run out into the fat, and islands of fat are caught behind the front.
let ecFat=null;                // slots: 3: 1 it stands, 2 it does not, 4 and 5 its middle
function hilarFat(x,y){
  fatPatch(x,y);const X=fcX,Y=fcY,i=fcI,j=fcJ;
  if(!ecFat){ecFat=hepTable(64,6);retainGeometry('ecca',()=>{ecFat=null})}
  const k=hepAt(ecFat,i,j,()=>{}),A=ecFat.a;
  // (two lattices of fat cells meet at the septa, so the middle belongs to the answer)
  if(!A[k+3]||A[k+4]!==X||A[k+5]!==Y){regKeep();const s=askFinest(hilarFatStands,X,Y,i,j)?1:2;regBack();A[k]=i;A[k+1]=j;A[k+2]=cellAge;A[k+3]=s;A[k+4]=X;A[k+5]=Y}
  return A[k+3]===1
}
function hilarFatStands(X,Y,i,j){
  hilarAt(X,Y);const D=ecD;if(!ecK||D<-ECFRONT||ec0<ECWALL-30)return true;
  if(D>ECFRONT||hilarEpi(X,Y)>-54)return false;
  return 0.20*h2(i,j,9661)+0.50*vnoise(X/470,Y/430,9662)+0.30*vnoise(X/160,Y/150,9663)>0.47+0.40*D/ECFRONT
}
function hilarField(x,y,px,d,o){
  hilarAt(x,y);
  if(!ecK)return false;
  const g=ecG,z=ec0,D=ecD,K=ecK,a=ecA,far=px>=14;
  // The lumen and the mucosa of the duct go on as they are until the tumor narrows them.
  if(g<0){if(ecS<0.0006)return false;gLab='Lumen';bileLum(x,y,px,g*0.4-60);return}
  const dys=hilarDysplastic(),lam=24+(ECM-24)*sstep(0.21,0.06,K);
  if(!dys&&g<lam){
    if(ecS<0.0006)return false;
    if(px>=25){gLab='Mucosa';oH+=0.145;oE+=0.337;if(hepStain)hepAround();return}
    if(g<24){gLab='Columnar epithelium';colEpi(sarc(ecDuct,x/1000,y/1000)*1000,g,24,px,5.4,0,11,0.5);if(g<1.3)oE+=0.22*det(px,0.6,2.5);return}
    gLab='Lamina propria';lamina(x,y,px);return}
  if(z>ECWALL){
    if(D<-ECFRONT-60||x/1000>hilarMiddle(y/1000))return false;   // (on the right the portal vein begins here)
    if(D<ECFRONT+60&&hilarFat(x,y))return false;
  }else if(D<0)return false;
  if(!hepBodies)hepTables();
  const lin=hilarLin(),ulcer=dys?hilarUlcer():0;
  if(dys&&g<lin&&ulcer<0.5){
    if(far){gLab=ECC+'dysplastic lining';oE+=0.36;oH+=0.47;if(hepStain===6)oMarker=0.7;return}
    // Depth is counted from the base of the lining.
    hilarEpithelium(x,y,px,lin-g,lin+6,(X,Y)=>{hilarAt(X,Y);egW=hilarLin()+0.4;return egW-0.4-ecG},9641,'Biliary intraepithelial neoplasia');return}
  if(ulcer>0.5&&px<14&&g<7+27*vnoise(a/48,4,9635)){ // fibrin with dust of dead cells
    gLab=ECC+'ulcer';const f=0.5+0.5*speck(x/2.3,y/1.7)*secFibre;oE+=0.62+0.30*f;oH+=0.09;if(hepStain)oMarker=0;
    if(px<4){voro(x,y,8.5,0.9,9636);if(h2(vI,vJ,9637)<0.55)oH+=det(px,1.4,4)*nucl(vDx,vDy,0.9+1.2*h2(vJ,vI,9637),0.9+0.7*h2(vI,vJ,9638),1,0,px,2.3,0)}
    return}
  const front=z>ECWALL?mx(D,1):D;
  if(far){
    // The glands are looked up as long as a pixel can still show them. After that their share stands in.
    const k=det(px,14,56);let q=sstep(-40,700,front)*0.115*sstep(40,260,g)*(0.45+1.1*vnoise(x/1150,y/1050,9618)),l=0.34*q;gLab='Perihilar cholangiocarcinoma';q*=1.18;
    if(k>0){
      hilarNerve(x,y);const nr=ecR,nq=ecQ;hilarGlands(x,y);const e=mn(mn(egE,hilarRoom()),nr-nq-12);
      l=mix(l,aa(e-egW,px),k);q=mix(q,aa(e,px),k);
      if(nr<nq){const n=aa(nq-nr,px)*k;q*=1-n;l*=1-n;gLab='Nerve fascicle'}}
    const p=mx(0,q-l),c=0.42*(0.03+0.42*cloud(x,y,115,0.12)*det(px,14,90)+0.05*(1-det(px,14,90)))*sstep(0,300,front);
    oE+=mix(mix(0.645,0.42,p),0.06,l);oH+=mix(mix(0.020+c,0.54,p),0.03,l);if(px<230)oE+=0.12*lowGrain(x,y)*det(px,60,230);
    if(hepStain)oMarker=(1-l)*(hepStain===1?0.92*(1-p):hepStain===2?0.3*(1-p):hepStain===6?0.86*p:0.004);return}
  // the nerve
  hilarNerve(x,y);const nr=ecR,nq=ecQ,nt=ecT;
  if(nr<0){
    gLab='Nerve fascicle';peripheralSeed(x,y,px);const bx=vDx,by=vDy;
    peripheralX(px,px<7?-(hyp(x-bx-ECNX,1.12*(y-by-ECNY))-150)/1.12:0);if(hepStain)oMarker=0;return}
  if(nr<nq){
    if(nr>nq-10){perineurium(px,nr-nq+10,10,nt,158+nq,0);if(hepStain)hepCollagen(0.7);return}
    const e=mn(nr-6,nq-13-nr);
    if(e>0){hilarEpithelium(x,y,px,e,20+4*sin(6*nt),hilarEpi,9661,ECC+'perineural invasion');return}
    gLab='Endoneurium';fibro(x,y,px,0.41,9662);oH=0;if(hepStain)hepCollagen(0.5);return}
  hilarGlands(x,y);const e=mn(mn(egE,hilarRoom()),nr-nq-12),w=egW;
  if(e>0){hilarEpithelium(x,y,px,e,w,hilarEpi,9671,ECC+'malignant gland');return}
  gLab=ECC+(ulcer>0.5&&g<130?'ulcer':'desmoplastic stroma');if(px<CELL_PX)cellEdge=true;
  const way=(X,Y,q,G)=>0.8*mx(q,-46)+0.16*G+17*vnoise(X/58,Y/53,9672)+4.5*vnoise(X/14,Y/15,9673),f=(X,Y)=>{const q=hilarEpi(X,Y);return way(X,Y,q,ecG)};
  const v=hilarVessel(x,y),capillary=stK===1;if(stromaVenule(px,v,ECC))return;
  if(!capillary||v>-px){
    fibroF(x,y,px,0.66-0.2*ulcer*sstep(130,10,g),way(x,y,e,g),f,1.35,0.5,hilarVessel);hepCollagen(1);
    roundCells(x,y,px,(X,Y)=>{hilarAt(X,Y);return (0.03+0.42*cloud(X,Y,115,0.12))*sstep(0,300,ecD)+(hilarDysplastic()?0.72*hilarUlcer()*sstep(190,40,ecG):0)},(X,Y)=>mn(hilarFree(X,Y),hilarVessel(X,Y)),9675)}
  if(capillary&&v<px){hilarVessel(x,y);stromaCapillary(px,v,9677,ECC)}
}
// um of collagen between a place and the glands, the lining, the nerve and the edge of the tumor
function hilarFree(x,y){const q=hilarEpi(x,y);return mn(mn(mn(-q,ecR-ecQ),ecG-(!hilarDysplastic()?ECM:hilarUlcer()>0.5?34:hilarLin())),ecD-(ec0>ECWALL-60?640:0))}
function hilarVessel(x,y){return stromaVessel(x,y,9676,()=>0.42,hilarFree)}
