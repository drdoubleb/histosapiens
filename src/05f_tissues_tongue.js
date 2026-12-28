// ===== the upper surface of the tongue: filiform and fungiform papillae, and a circumvallate papilla with its trench, taste buds and ducts =====
// The surface is described by three fields, each the distance (um) of a point inside a shape: tgO inside the tissue, tgV inside the living
// epithelium (what lies between those two is keratin) and tgC inside the connective tissue (between tgV and tgC is epithelium). Each papilla adds
// its own three nested shapes to the flat surface, joined to it through a fillet. t is distance along the surface (it grows towards the tip of the
// tongue), h height above the level of the surface between the papillae.
let tgCV=0,tgTip=0;   // um along the outline of the mouth: the middle of the circumvallate papilla, and the front end of the tongue's upper surface
const TGP=440;        // um of surface to each filiform papilla
let tgO=0,tgV=0,tgC=0,tgK=0,tgU=0,tgA=0,tgI=0,tgS=0,tgSd=0,tgKj=1,tgWt=0,tgRch=0;   // (tgRch: how far out in the lumen the inner shapes are still wanted)
const tgB=new Float64Array(18);   // the papillae within reach of a point, six numbers to each: kind, place, height, width and the like
function ucap(u,v,r1,r2,hh){ // how far inside a tapering capsule a point is (negative outside): circles of radius r1 at the origin and r2 at height hh, and the cone between them
  u=abs(u);const b=(r1-r2)/hh,a=sqrt(1-b*b),k=v*a-u*b;
  if(k<0)return r1-hyp(u,v);
  if(k>a*hh)return r2-hyp(u,v-hh);
  return r1-(u*a+v*b);
}
function sMax(a,b,k){const h=mx(k-abs(a-b),0)/k;return mx(a,b)+h*h*k*0.25}   // the union of two shapes, with a fillet where they meet
function sMin(a,b,k){const h=mx(k-abs(a-b),0)/k;return mn(a,b)-h*h*k*0.25}
function tgGrow(t){return t>tgCV+3100&&t<tgTip-2600?1:sstep(tgCV+1900,tgCV+3100,t)*sstep(tgTip-500,tgTip-2600,t)}   // papillae rise from nothing in front of the circumvallate papilla, and die away at the front of the mouth
function tgFung(K){ // is the pair of places K taken by one fungiform papilla instead of two filiform? More often so towards the tip
  const t=(2*K+1)*TGP+tgCV;return tgGrow(t-TGP)>0.98&&tgGrow(t+TGP)>0.98&&h2(K,1,651)<mix(0.11,0.36,sstep(tgTip-17000,tgTip-3500,t));
}
function tgField(t,h){ // sets tgO, tgV, tgC and which papilla the point belongs to (tgK: 1 filiform, 2 fungiform, 3 circumvallate, 0 none)
  const d=t-tgCV;
  tgKj=1-0.45*sstep(-1500,-900,d)*sstep(tgTip-500,tgTip-1300,t);   // the epithelium between papillae is about half as thick as that of the smooth mucosa either side
  const J=(330+sqWave(t))*tgKj;
  const kk=12*(1-tgKj)/0.45;   // keratin on the surface between the papillae
  let O=-h,V=-h-kk,C=-h-J;tgK=0;tgWt=0;
  if(abs(d)<2600){ // The circumvallate papilla: a broad low dome sunk in the surface, with a trench round it that leans in under its edge.
    const au=abs(d),Wp=1000,D=1150,tr=105,hb=-D+tr,hc=h>hb?h:hb,uc=Wp+tr+0.15*mn(hc,0),ds=hyp(au-uc,h-hc)-tr;   // ds: um outside the trench
    const g0=(au<Wp?55*(1-au*au/(Wp*Wp)):0)-h;
    if(ds<160||au<uc){tgK=3;tgU=d;tgS=ds;tgSd=au<uc?-1:1}
    tgWt=sstep(190,90,ds)*sstep(-60,-220,h);   // how far a point is down the wall of the trench (0 on the upper surface, 1 well within): there the epithelium is thin and bare of keratin
    tgO=sMin(g0,ds,70);tgV=sMin(g0-kk,ds,70);tgC=sMin(g0-J,ds-74,60);return}   // (keratin on the upper surface only; the epithelium of the trench is thin)
  if(h>-430&&d>1700&&t<tgTip){
    const hp=h>0?h:0,tw=t+0.25*hp+0.0003*hp*hp,k0=floor((tw-tgCV)/TGP),K0=floor((k0-1)/2),K1=floor((k0+1)/2),f0=tgFung(K0),f1=K1===K0?f0:tgFung(K1);   // (tw: filiform papillae lean back towards the throat, and curve)
    let best=-1e9,lastK=1e9,n=0;
    for(let k=k0-1;k<=k0+1;k++){const K=floor(k/2);
      if(K===K0?f0:f1){if(K===lastK)continue;lastK=K;
        // A fungiform papilla: a mushroom, narrower at its foot, under a thin epithelium that connective tissue indents from below.
        const c=(2*K+1+0.3*(h2(K,4,654)-0.5))*TGP+tgCV-30,A=640+170*h2(K,5,654),W=255+50*h2(K,6,654),u=t-c,us=abs(u)*(1+0.42*sstep(0.55*A,-20,h)),r=W-25;
        const qx=us-(W-r),qy=abs(h-(A-120)/2)-((A+120)/2-r),bx=r-(hyp(mx(qx,0),mx(qy,0))+mn(mx(qx,qy),0));
        if(bx>-260){O=sMax(O,bx,50);tgB[n]=2;tgB[n+1]=u;tgB[n+2]=A;tgB[n+3]=W;tgB[n+4]=bx;tgB[n+5]=K;n+=6;
          if(bx>-h&&bx>best){best=bx;tgK=2;tgU=u;tgA=A;tgI=K}}}
      else{const kf=tgGrow((k+0.5)*TGP+tgCV);if(kf<0.08)continue;
        // A filiform papilla: a cone of epithelium on a core of connective tissue, ending in a spine of keratin.
        const A=(600+240*h2(k,2,653))*kf,r1=mn(150,0.4*A+40),u=tw-(k+0.5+0.3*(h2(k,3,653)-0.5))*TGP-tgCV,c1=ucap(u,h+60,r1,12,A+48);
        if(c1>-260){O=sMax(O,c1,40);tgB[n]=1;tgB[n+1]=u;tgB[n+2]=A;tgB[n+3]=r1;n+=6;
          if(c1>-h&&c1>best){best=c1;tgK=1;tgU=u;tgA=A;tgI=k}}}}
    if(O<-tgRch){tgO=O;tgV=O;tgC=O;return}   // out in the lumen: the inner shapes are not needed
    for(let i=0;i<n;i+=6){const u=tgB[i+1],A=tgB[i+2];
      if(tgB[i]===1){const r1=tgB[i+3];V=sMax(V,ucap(u,h+60,r1-13,mn(26,r1-20),0.5*A+60),40);C=sMax(C,ucap(u,h+200,mn(70,r1-40),16,0.34*A+184),50)}
      else{ // the core of a fungiform papilla is one with the connective tissue below it
        const bx=tgB[i+4],W=tgB[i+3],z=h-0.35*A,q=TAU*(z>0?atan2(u,z)*W:(u>0?1:-1)*(PI/2*W-z))/95,
          k=1+0.42*sstep(0.55*A,-20,h),stem=W-abs(u)*k-0.6*mx(0,-150-h);
        V=sMax(V,bx-3,50);C=sMax(C,((h<(A-120)/2?stem:bx)-88-20*sin(q+tgB[i+5])*mix(mn(1,abs(u)/40)*sstep(-165,-45,h),1,sstep(0,60,z)))/k,50)}}}
  tgO=O;tgV=V;tgC=C;
}
function tgCov(t,gm){if(gm>=0)return 1;const A=700*tgGrow(t);return -gm<A?0.84*(1+gm/A):0}   // from far off: how much of each level above the surface the papillae fill
function tgBud(dq,de,th,px,sd){ // a taste bud: a barrel of long pale cells that stand across the epithelium and converge on a pore at its surface
  gLab='Taste bud';
  if(de<6.5&&abs(dq)<3+0.3*de){gLab='Taste pore';oE+=0.04;return}
  const z=(de-0.52*th)/(0.62*th),wb=27*sqrt(mx(0.02,1-z*z)),a=dq/wb*3.3,j=Math.round(a),fj=a-j;
  let E=0.3+0.14*(h2(j,sd,662)-0.3),H=0.03;
  if(px<5){const w=det(px,1.5,5);E-=0.12*line((0.5-abs(fj))*wb/3.3,0.4,px)*w;
    H+=mix(0.12,nucl(de-(0.52+0.24*(h2(j,sd,663)-0.5))*th,fj*wb/3.3,6.2,2.3,1,0,px,1.6,0.45),w)}
  else H+=0.12;
  oE+=E;oH+=H;
}
// The basal cells stand in one row along the outline of the connective tissue, their nuclei 4.5 um from it. The outline is followed once for each
// stretch of the surface, from one trough between papillae to another, and a nucleus set beside it every 6.2 um or so.
const tgRows=[];let tgRowAt=0,tgDn=0,tgDs=0,tgRX=0,tgRY=0;
function tgRowOf(k){ // stretch k: 880 um with two filiform papillae or a fungiform one, or (k 2) the circumvallate papilla and all behind it
  for(const r of tgRows)if(r.k===k&&r.cv===tgCV)return r;
  const reach=tgRch,a=tgCV+(k>2?k*2*TGP:-1520),b=tgCV+(k+1)*2*TGP,c=(t,h)=>{tgField(t,h);return tgC},P=[];
  let lo=-900,hi=60,t=a,h=0,s=0;tgRch=1e9;
  for(let n=0;n<24;n++){h=(lo+hi)/2;if(c(t,h)>0)lo=h;else hi=h}
  for(let n=0;n<6000&&t<b;n++){ // the tissue lies to the right of the way
    const v=c(t,h),p=(c(t+0.5,h)-v)*2,q=(c(t,h+0.5)-v)*2,l=p*p+q*q,m=sqrt(l);
    t-=v*p/l;h-=v*q/l;
    const x=t-4.5*p/m-tgCV,y=h-4.5*q/m,e=P.length;if(e)s+=hyp(x-P[e-5],y-P[e-4]);
    P.push(x,y,p/m,q/m,s);t-=4*q/m;h+=4*p/m}
  tgRch=reach;
  const n=mx(1,Math.round(s/6.2)),r=tgRows[tgRowAt]||(tgRows[tgRowAt]={});tgRowAt=(tgRowAt+1)%6;
  r.k=k;r.cv=tgCV;r.p=new Float32Array(4*n);r.next=new Int16Array(n);r.head=new Int16Array(1024).fill(-1);
  for(let i=0,j=0;i<n;i++){
    const w=(i+0.5)*s/n;while(j+9<P.length&&P[j+9]<w)j+=5;
    const g=j+9<P.length?j+5:j,f=g>j?(w-P[j+4])/(P[g+4]-P[j+4]):0,x=mix(P[j],P[g],f),y=mix(P[j+1],P[g+1],f),d=(floor(x/12)*73+floor(y/12)*179)&1023;
    r.p.set([x,y,mix(P[j+2],P[g+2],f),mix(P[j+3],P[g+3],f)],4*i);r.next[i]=r.head[d];r.head[d]=i}
  return r
}
// The nucleus of the row next to a point: tgDn um from its middle toward the connective tissue, tgDs um along the row. (tgRX,tgRY): its middle, from tgCV.
function tgRow(t,h){
  const d=t-tgCV,k=mx(2,floor(d/(2*TGP))),i=floor(d/12),j=floor(h/12);let best=1e9;
  for(let q=mx(2,floor((d-9)/(2*TGP)));q<=floor((d+9)/(2*TGP))||q===k;q++){
    const r=tgRowOf(q),p=r.p;
    for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++)for(let n=r.head[((i+a)*73+(j+b)*179)&1023];n>=0;n=r.next[n]){
      const x=d-p[4*n],y=h-p[4*n+1],e=x*x+y*y;
      if(e<best){best=e;tgDn=x*p[4*n+2]+y*p[4*n+3];tgDs=y*p[4*n+2]-x*p[4*n+3];tgRX=p[4*n];tgRY=p[4*n+1]}}}
  return sqrt(best)
}
function tgEpi(x,y,px,ker,t,h){ // the cells of the epithelium, at a point where tgV>0>tgC. ker (0 to 1): how far this is the keratinised epithelium of the papillae, with a granular layer at its top; otherwise its top cells are pale and flat
  const f=tgV/(tgV-tgC);let basal=tgC> -9;
  if(px<5&&tgC> -18){const c=tgC,k=tgK,s=tgSd;if(tgRow(t,h)<9)basal=tgDn> -4.5;tgC=c;tgK=k;tgSd=s}   // (following the row uses the same fields)
  if(basal){
    gLab='Basal layer';oE+=0.5;oH+=0.25;
    const w=det(px,1.5,5);oH+=mix(0.47,w?nucl(tgDn,tgDs,3.4,2.1,1,0,px,2,0.3):0,w);return}
  gLab='Stratified squamous epithelium';const w=det(px,2,7);
  let E=mix(mix(0.62,0.3,sstep(0.75,0.3,f)),mix(0.7,0.58,sstep(0.05,0.5,f)),ker),H=0.08+0.2*ker*sstep(0.1,0.04,f);
  if(w>0){
    voroB(x,y,12.5,0.85,655);if(px<2.5)sqFit(vI,vJ,655,3,2.5);else{sqU=sqV=0;sqS=1}
    const u=vDx-sqU,v=vDy-sqV,s=sqS;let n=s?nucl(u,v,3*s,2.5*s,1,0,px,1.7,0.5):nM=0;
    if(px<CELL_PX&&(tgC> -26||tgV<8))cellEdge=true;
    if(s&&cellEdge&&(n>0||cellTry)&&!cellAsk(vI,vJ,655,u,v,3*s,2.5*s,1,0))n=nM=0;   // (a nucleus is whole or absent)
    E-=0.2*line(vB,0.45,px)*w;H+=mix(0.25,n,w)}
  else H+=0.25;
  oE+=E;oH+=H;
}
// From 20 um per pixel the papillae are drawn by shares: lumen, keratin, epithelium and connective tissue each by how much of the pixel it covers,
// mixed by the light each lets through. The three shapes are distances, so a share is how far the pixel's middle lies inside a shape, in pixels;
// where a papilla is narrower than a pixel its far side is taken off as well (u: um from the papilla's axis), so a spine fades instead of
// swelling to a pixel's width. The papillae then stand as a fringe for as long as they are a pixel or two apart.
function tgCv(d,u,px){const c=aa(d,px);return u<0?c:mx(0,c-aa(-2*u-d,px))}
function tgFar(x,y,px,h,kz){
  if(tgO<0){if(tgK===3&&h<30)gLab='Trench of the circumvallate papilla';else{gOrg='Oral cavity';gLab='Lumen'}}
  else if(tgV<0)gLab=tgK===1?'Filiform papilla · keratin':'Keratin layer';
  else if(tgC<0)gLab=tgK===1?'Filiform papilla · epithelium':tgK===2?'Fungiform papilla · epithelium':tgK===3&&tgSd<0?'Circumvallate papilla · epithelium':'Stratified squamous epithelium';
  else gLab=tgK===1&&h>-20?'Filiform papilla · core':tgK===2&&h>-40?'Fungiform papilla · core':tgK===3&&tgSd<0&&h>-1150?'Circumvallate papilla · core':'Lamina propria';
  const u=(tgK===1||tgK===2)&&h>0?abs(tgU):-1,cO=tgCv(tgO,u,px);if(cO<=0)return;
  let cV=tgCv(tgV,u,px),cC=tgCv(tgC,u,px);if(cV>cO)cV=cO;if(cC>cV)cC=cV;
  const sK=cO-cV,sE=cV-cC,ker=tgK===2?0:kz*(1-tgWt);
  let eE=mix(0.452,0.613,ker),hE=0.33+0.014*ker,eC=0,hC=0;   // the epithelium: its mean, or (where the pixel's middle lies in it) what it is at that depth
  if(sE>0&&tgV>0&&tgC<0){const f=tgV/(tgV-tgC);eE=mix(mix(0.62,0.3,sstep(0.75,0.3,f)),mix(0.7,0.58,sstep(0.05,0.5,f)),ker);hE=0.33+0.2*ker*sstep(0.1,0.04,f)}
  if(cC>0){const e0=oE,h0=oH,wd=sstep(110,330,tgC>0?tgC:0)*kz;lamina(x,y,px);eC=oE-e0;hC=oH-h0;oE=e0;oH=h0;
    if(wd>0){fibro(x,y,px,0.66,656);eC=mix(eC,oE-e0,wd);hC=mix(hC,oH-h0,wd);oE=e0;oH=h0}}
  const dK=0.85*0.9+0.7*0.03+0.35*0.05,dE=0.85*eE+0.7*hE,dC=0.85*eC+0.7*hC,den=sK*dK+sE*dE+cC*dC;if(den<1e-9)return;
  const k=-Math.log(1-cO+sK*exp(-dK)+sE*exp(-dE)+cC*exp(-dC))/den;
  oE+=k*(sK*0.9+sE*eE+cC*eC);oH+=k*(sK*0.03+sE*hE+cC*hC);oY+=k*sK*0.05;
}
function mucTongue(t,gm,px,x,y,tm){
  if(t<=tgCV-1500||t>=tgTip-500){ // behind the circumvallate papilla, and at the very front: plain squamous mucosa, flat from 70 um per pixel
    if(px>=70){if(gm<0){gOrg='Oral cavity';gLab='Lumen'}else{gLab='Mucosa';oH+=mcH;oE+=mcE}return}
    mucEso(t,gm,px,x,y,1e9);if(gm<0)gOrg='Oral cavity';
    if(px>24.5){const w=det(px,24.5,70),c=gm<0?0:1;oH=mix(mcH*c,oH,w);oE=mix(mcE*c,oE,w);oR*=w}
    return}
  const h=-gm;tgRch=px>=20?px*0.5:0;tgField(t,h);
  const kz=(1-tgKj)/0.45;
  if(px>=20&&!(tgK===3&&h<-1120&&px<40&&tgO>=0)){tgFar(x,y,px,h,kz);
    const eb=mn(t-tgCV+1500,tgTip-500-t);   // towards either end the surface eases into the plain mucosa beyond, as that is drawn at this distance
    if(eb<600&&px>24.5){const w=1-sstep(600,0,eb)*(1-det(px,24.5,70)),c=tgCov(t,gm);oH=mix(mcH*c,oH,w);oE=mix(mcE*c,oE,w);oY*=w}
    return}
  if(tgO<0){if(tgK===3&&h<30)gLab='Trench of the circumvallate papilla';else{gOrg='Oral cavity';gLab='Lumen'}return}
  if(px<20&&h<-1120&&tgDuct(t-tgCV,gm,px))return;
  if(tgV<0){gLab=tgK===1?'Filiform papilla · keratin':'Keratin layer';oE+=0.9+0.14*sin(tgO*TAU/6.5)*det(px,1,3.5);oH+=0.03;oY+=0.05;return}
  if(tgC<0){
    if(px<14){const th=tgO-tgC;
      if(tgK===3&&tgWt>0.9){ // taste buds in the walls of the trench: a row down the side of the papilla, a few in the wall that faces it
        const q=h<0?-h:0,kb=Math.round((q-180)/84),sd=(tgU>0?50:0)+(tgSd>0?100:0)+kb,qb=180+kb*84+10*(h2(sd,1,664)-0.5);
        if(kb>=0&&kb<=9&&h2(sd,2,664)<(tgSd<0?0.88:0.3)&&hyp((q-qb)/27,(tgS-0.52*th)/(0.62*th))<1){tgBud(q-qb,tgS,th,px,sd);return}}
      else if(tgK===2&&h>tgA-th-40){ // and a few on the top of a fungiform papilla
        const sg=tgU>0?1:-1,sd=tgI*2+(sg>0?1:0),ub=sg*(55+90*h2(sd,3,665));
        if(h2(sd,4,665)<0.62&&hyp((tgU-ub)/25,(tgO-0.52*th)/(0.62*th))<1){tgBud(tgU-ub,tgO,th,px,sd+500);return}}}
    tgEpi(x,y,px,tgK===2?0:kz*(1-tgWt),t,h);
    if(tgK&&gLab!=='Basal layer')gLab=tgK===1?'Filiform papilla · epithelium':tgK===2?'Fungiform papilla · epithelium':tgSd<0?'Circumvallate papilla · epithelium':gLab;
    return}
  // connective tissue: loose and full of cells under the epithelium and in the cores of the papillae, denser below
  const wd=sstep(110,330,tgC)*kz;
  if((tgC<7||wd)&&px<CELL_PX)cellEdge=true;
  if(px<8&&tgC>7){voro(x,y,tgK===2?42:70,0.9,658);
    if(vF<11&&px<CELL_PX&&h2(vI,vJ,659)<(tgK===2?0.55:0.3))cellEdge=true;   // (a cell beside a capillary, and a capillary beside the epithelium, is whole or absent)
    if(h2(vI,vJ,659)<(tgK===2?0.55:0.3)&&vF<5.6&&(!cellEdge||cellAsk(vI,vJ,658,vDx,vDy,5.6,5.6,1,0))){gLab='Capillary';if(vF>4.1){oE+=0.3;oH+=0.5}else{oE+=0.07;oR+=rbcM(x,y,px,660,0.8)*1.4}return}}
  gLab=tgK===1&&h>-20?'Filiform papilla · core':tgK===2&&h>-40?'Fungiform papilla · core':tgK===3&&tgSd<0&&h>-1150?'Circumvallate papilla · core':'Lamina propria';
  laminaTo(x,y,px,wd,0.66,656)
}

// Continue each serous duct through the lamina propria into its lobule.
// The same coordinates serve on either side of the mucosa-muscle boundary.
// The two terminal profiles narrow into acinar lumens in this plane.
function tgDuct(u,g,px){
  const end=u>0?2329:2461,q=g-1150;
  if(g>end||abs(abs(u)-948-0.3*q)>60)return false;
  const h=sstep(1150,end,g),z=sstep(end-180,end,g),
    r=abs(abs(u)-948-0.3*q+(u>0?9.2:2)*h+14*sin(h*TAU*1.4)*4*h*(1-h))/1.044,
    lumen=8.5-6*z,wall=lumen+10.5-6.5*z;
  if(r>wall)return false;
  gLab="Duct of von Ebner's gland";
  if(r<lumen){oE+=0.05;return true}
  const k=floor(q/7.6),a=q-(k+0.5)*7.6;
  oE+=0.57;oH+=0.11+mix(0.34,nucl(a,r-mix(lumen,wall,0.57),2.45,2.35-z,1,0,px,1.72,0.28),det(px,1.5,5));
  return true
}
