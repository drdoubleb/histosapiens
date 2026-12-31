// ===== extrahepatic (perihilar) cholangiocarcinoma =====
// A large duct adenocarcinoma of the common hepatic duct just below the confluence. The lumen narrows to a slit. Irregular glands in dense collagen
// replace the wall and spread into the tissue around it, along a nerve and up to the portal vein. Above the stricture the hepatic ducts are wide
// (hepaticWiden) and the liver is cholestatic (the rule 'ecca' in 08liver.js).
const ECC='Perihilar cholangiocarcinoma · ';
const ECT=639.6,ECNX=-36420,ECNY=641350;     // the level of the stricture (mm) and the middle of the nerve (um)
let ecVein=null,ecMid=null;
// The middle of the duct at each level, every 0.25 mm from 628 mm down. The course is that of the common hepatic duct in 06_world.js.
function hilarMiddle(Y){
  if(!ecMid){
    const p=crSpline([[-44,621],[-39,625.5],[-34,630.5],[-33,642],[-33.5,656],[-33,670]],false,0.1);ecMid=[];
    for(let j=0,i=0;j<112;j++){const y=628+j/4;while(p[i+3]<y)i+=2;ecMid.push(mix(p[i],p[i+2],(y-p[i+1])/(p[i+3]-p[i+1])))}}
  const t=mx(0,mn(110,(Y-628)*4)),k=floor(t);return mix(ecMid[k],ecMid[k+1],t-k)
}
function hilarCarcinoma(cbd,portal){
  ecVein=portal;
  NEW(add('Common hepatic duct',mkShape([-40.6,630.4,-28.4,630.4,-28.4,650.8,-40.6,650.8],0.6,0.2,true),0,hilarField,{path:'ecca'}));
  ORG.splice(ORG.indexOf(cbd),0,ORG.pop())
}
// How far the hepatic ducts above the stricture are widened (um). r: the radius of the branch (mm), u: mm beyond the outlet of the tree.
let hepWide=0;
function hepaticWiden(r,u){return hepWide?mix(22,560,sstep(0.04,1.3,r))*(u===undefined?1:sstep(-3,1.5,u)):0}
//   ecS: how much of the tumor there is at this level (0 to 1)    ecG: um from the lumen, negative in it    ecD: um inside the tumor
//   ecA: um along the duct
let ecS=0,ecG=0,ecD=0,ecA=0;
function hilarAt(x,y){
  const X=x/1000,Y=y/1000,n=X-hilarMiddle(Y),a=ecA=y,t=Y-ECT,k=ecS=sstep(-7.6,-3.4,t)*sstep(9.2,4.2,t);
  if(!k){ecD=-1e3;return}
  const wide=1000*(1.52+0.034*mx(0,Y-630)),slit=mix(wide,250+130*vnoise(a/900,3,9601),k),
    side=n<0?0:1,out=k*(900+2700*vnoise(a/2300,side*7+2,9602))+700*k*(vnoise(x/520,y/480,9603)-0.5);
  ecG=abs(n*1000+210*k*(vnoise(a/1700,5,9604)-0.5))-slit*(1+0.30*k*(vnoise(a/310,side,9605)-0.5));
  // The tumor has to cover the old lumen and wall before it can leave them.
  ecD=(wide-slit)+780*sstep(0,0.12,k)+out-ecG+210*(vnoise(x/210,y/190,9606)-0.5)+70*(vnoise(x/72,y/66,9607)-0.5);
  const v=sdf(ecVein.sh,X,Y)*1000;ecV=v;
  if(n>0||x>-32600)ecD=mn(ecD,v+520+170*(vnoise(x/330,y/300,9608)-0.5))
}
let ecV=0;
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
  const z=h2(vI,vJ,9612),q=h2(vJ,vI,9612),in0=sstep(-60,420,ecD);
  egW=17+9*q+7*(vnoise(x/43,y/47,9613)-0.5);
  if(z>0.40+0.42*in0){egE=-60;return}
  // A slot pulled out along one axis, with a fold or two
  const t=PI*h2(vI,vJ,9614),c=cos(t),s=sin(t),k=1+1.5*q,u=(vDx*c+vDy*s)/k,v=(vDy*c-vDx*s)*(1+0.24*q),r=hyp(u,v)+0.1,
    R=26+44*h2(vI,vJ,9615)*(0.6+0.8*z);
  egE=sMin(R*(1+0.52*(vnoise(1.5*u/r+vI%50,1.5*v/r+vJ%50,9616)-0.5)+0.24*(vnoise(4*u/r,4*v/r+vI%50,9617)-0.5))-r,vB-9,12)
}
// Epithelium of the tumor around a place, in the glands or in the sheath of the nerve
function hilarEpi(x,y){
  hilarAt(x,y);hilarNerve(x,y);
  if(ecR<ecQ+14){egW=20+4*sin(6*ecT);return egE=mn(ecR-6,ecQ-13-ecR)}
  hilarGlands(x,y);
  return egE=mn(mn(egE,ecD-6),mn(ecR-ecQ-12,ecG-150))
}
const ECN={};
function hilarNuclei(x,y,px,at,seed){ // tall, crowded nuclei that stand on the base; at(X,Y): um inside the epithelium. One table for each such field.
  if(!ECN[seed]){ECN[seed]=hepTable(192,11);retainGeometry('ecca',()=>{ECN[seed]=null})}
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
// ----- the lining of the stricture -----
// Dysplastic epithelium in the ends of the narrowed stretch, an ulcer in the middle
function hilarField(x,y,px,d,o){
  hilarAt(x,y);
  if(!ecS||ecD<-40)return false;
  const g=ecG,D=ecD,S=ecS,a=ecA,far=px>=14;
  if(g<0){gLab='Lumen';bileLum(x,y,px,g*0.4-60);return}
  const inVein=ecV<0;
  if(D<0)return false;
  if(!hepBodies)hepTables();
  if(inVein&&D<150){gLab='Portal vein · wall beside the tumor';fibMus(x,y,px,0.62,0.62);if(hepStain)hepCollagen(0.5);return}
  const lin=mix(27,40,vnoise(a/170,2,9631)),ulcer=sstep(0.55,0.66,vnoise(a/1400,9,9632))*sstep(0.75,1,S);
  if(g<lin&&ulcer<0.5){
    if(far){gLab=ECC+'dysplastic lining';oE+=0.36;oH+=0.47;if(hepStain===6)oMarker=0.7;return}
    // Depth is counted from the base of the lining.
    hilarEpithelium(x,y,px,lin-g,lin+6,(X,Y)=>{hilarAt(X,Y);egW=mix(27,40,vnoise(ecA/170,2,9631))+0.4;return egW-0.4-ecG},9641,'Biliary intraepithelial neoplasia');return}
  if(far){
    const den=sstep(-60,420,D)*0.115*sstep(60,260,g);gLab='Perihilar cholangiocarcinoma';
    oE+=mix(0.59,0.49,den);oH+=0.052+0.33*den+0.05*vnoise(x/300,y/280,9651);if(px<230)oE+=0.12*lowGrain(x,y)*det(px,60,230);
    if(hepStain)oMarker=hepStain===1?0.92-den:hepStain===2?0.3:hepStain===6?0.8*den:0.004;return}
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
  hilarGlands(x,y);const e=mn(mn(egE,D-6),mn(nr-nq-12,g-150)),w=egW;
  if(e>0){hilarEpithelium(x,y,px,e,w,hilarEpi,9671,ECC+'malignant gland');return}
  gLab=ECC+(ulcer>0.5&&g<130?'ulcer':'desmoplastic stroma');if(px<CELL_PX)cellEdge=true;
  const way=(X,Y,q,G)=>0.8*mx(q,-46)+0.16*G+17*vnoise(X/58,Y/53,9672)+4.5*vnoise(X/14,Y/15,9673),f=(X,Y)=>{const q=hilarEpi(X,Y);return way(X,Y,q,ecG)};
  const v=hilarVessel(x,y),capillary=stK===1;if(stromaVenule(px,v,ECC))return;
  if(!capillary||v>-px){
    fibroF(x,y,px,0.66-(ulcer>0.5?0.2*sstep(130,10,g):0),way(x,y,e,g),f,1.35,0.5,hilarVessel);hepCollagen(1);
    roundCells(x,y,px,(X,Y)=>{hilarAt(X,Y);return 0.03+0.42*cloud(X,Y,115,0.12)+(ulcer>0.5?0.6*sstep(150,20,ecG):0)},(X,Y)=>mn(hilarFree(X,Y),hilarVessel(X,Y)),9675)}
  if(capillary&&v<px){hilarVessel(x,y);stromaCapillary(px,v,9677,ECC)}
}
// um of collagen between a place and the glands, the lining, the nerve and the edge of the tumor
function hilarFree(x,y){const q=hilarEpi(x,y);return mn(mn(mn(-q,ecR-ecQ),ecG-mix(27,40,vnoise(ecA/170,2,9631))),ecD)}
function hilarVessel(x,y){return stromaVessel(x,y,9676,()=>0.42,hilarFree)}
