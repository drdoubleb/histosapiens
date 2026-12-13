// ===== apocrine sweat glands (the armpit) =====
// Each belongs to a hair follicle. Its coil lies below the bulb, in the deep dermis and the upper subcutis: a tubule far wider than an eccrine one,
// wound on itself and so cut many times, lined by one layer of eosinophilic cells of uneven height whose tops bulge into the lumen (the apical
// snouts), on a layer of myoepithelial cells. Its duct, narrow and two cells thick, runs up beside the follicle and opens into the follicular canal
// above the sebaceous gland. Every second follicle of the armpit's coarse hair may have one, so that the coils do not crowd.
// The coil is laid out in the skin's own coordinates (s along the surface, dep below it), and so is the duct.
const APE=0.392,APH=0.066;   // a coil from far off: the mean of its tubules, their lumens and the tissue between them (measured)
const APT=150;               // um from one cut of the tubule to the next
let apZ=0;                   // set while the skin of an apocrine region is drawn (see bodyWall)
let apS=0,apD=0,apR=0,apF=0; // the coil of the follicle last looked up: its centre (um along the skin, um deep), its radius, and how far the follicle is cut off its axis (0: along it)
function apoZone(X,Y){const ax=abs(X);return ax>140&&ax<200&&Y>365&&Y<465}
function apoCoil(k,tab,dR){ // the gland of the follicle in slot k of the coarse hair's row, if it has one (then the follicle's own measures are left in hs*)
  if(k&1||h2(k,13,252)>0.85||!hairSlot(k,4,2300,tab,dR)||hsW<0.6)return false;
  apR=430+190*h2(k,11,252);apD=2080+apR+60*h2(k,12,252);apS=hsK+apD*hsS/hsC+0.4*apR;apF=h2(k,5,252);return true}
function apoOut(x,y){return 0.86+0.28*vnoise(x/300,y/300,741)}   // the uneven outline of a coil, as a multiple of its radius
function segD(px,py,ax,ay,bx,by){const ex=bx-ax,ey=by-ay,t=c01(((px-ax)*ex+(py-ay)*ey)/(ex*ex+ey*ey));return hyp(px-ax-t*ex,py-ay-t*ey)}
function apoDuctD(s,dep){ // um from the middle of the duct of the gland last looked up (after apoCoil)
  const hc=hsC,hs=hsS,L=hsL,ro=hsR+59,a1=L-60,r1=1.5*ro+30,a2=0.17*L+20,r2=ro+16,s0=apS-0.2*apR,d0=apD-0.8*apR,
        s1=hsK+a1*hs+r1*hc,d1=a1*hc-r1*hs,s2=hsK+a2*hs+r2*hc,d2=a2*hc-r2*hs,a3=0.17*L-40,r3=hsR+6,s3=hsK+a3*hs+r3*hc,d3=a3*hc-r3*hs;
  let d=mn(segD(s,dep,s0,d0,s1,d1),segD(s,dep,s1,d1,s2,d2));
  if(apF<0.5)d=mn(d,segD(s,dep,s2,d2,s3,d3));   // (it is seen to enter the canal only where the follicle is cut along its axis)
  return d}
// Is this point (um; s along the skin, dep below it) too near an apocrine gland or its duct for something else to stand there? (m: um to spare)
function apoNear(s,dep,m,tab,dR){const k0=floor((s-dep*HT)/950);
  for(let k=k0-2;k<=k0+2;k++)if(apoCoil(k,tab,dR)&&(hyp(s-apS,dep-apD)<apR*1.14+m||apoDuctD(s,dep)<16+m))return true;
  return false}
function apoEcc(cx,cy){const sh=S.body,X=cx/1000,Y=cy/1000,s=sarc(sh,X,Y)*1000;return apoNear(s,-sdf(sh,X,Y)*1000,140,sh.hz[gSex],sarcR*1000-s)}   // an eccrine coil with its middle here would run into an apocrine gland
function apoGland(x,y,px,dep,X,Y){
  const sh=S.body,s=sarc(sh,X,Y)*1000,dR=sarcR*1000-s,tab=sh.hz[gSex],k0=floor((s-dep*HT)/950);let jz=NaN;   // (jz: where the fat begins, as the body wall draws it; looked up only near a coil)
  for(let k=k0-2;k<=k0+2;k++){if(!apoCoil(k,tab,dR))continue;
    const r=hyp(s-apS,dep-apD),R=apR,Ro=R*apoOut(x,y);
    if(r<R*1.14+100){
      if(px>=30){if(r>=Ro)continue;gOrg='Skin';gLab='Apocrine sweat gland';oE+=APE;oH+=APH;return true}
      // A fat cell stays out of the coil whole: one whose centre lies within 40 um of the outline is left out, and the tissue round the coil takes its place.
      let fatC=false;if(jz!==jz)jz=2300+260*(vnoise(x/900,y/900,203)-0.5);
      if(dep>jz-80&&r>Ro-60){fatSeed(x,y);const fX=fcX/1000,fY=fcY/1000,fd=-sdf(sh,fX,fY)*1000;
        if(fd>=2300+260*(vnoise(fcX/900,fcY/900,203)-0.5)){if(hyp(sarc(sh,fX,fY)*1000-dR-apS,fd-apD)>R*apoOut(fcX,fcY)+40)continue;fatC=true}}
      if(r>=Ro+60&&!fatC)continue;
      // the tubule, cut again and again: each cut is whole, and belongs to the coil if its own middle lies well inside the outline. Such a cut is
      // drawn whole even where it reaches a little past the outline (by up to 60 um); beyond the outline nothing else of the coil is.
      voroB(x,y,APT,0.85,742,22);const cx=x-vDx,cy=y-vDy,inr=cellInr(vI,vJ,APT,0.85,742),d=vBS-4,ti=vI,tj=vJ,th=atan2(vDy,vDx),rt=vF,cX=cx/1000,cY=cy/1000;
      const own=d>0&&hyp(sarc(sh,cX,cY)*1000-dR-apS,-sdf(sh,cX,cY)*1000-apD)<R*apoOut(cx,cy)-inr*0.8;
      if(r>=Ro&&!fatC&&!own)continue;
      gOrg='Skin';
      const wl=det(px,14,30),e0=oE,h0=oH;
      if(!own){gLab='Periglandular connective tissue';const q=sstep(Ro-70,Ro,r)*sstep(jz+30,jz-60,dep);fibro(x,y,px,mix(0.42,0.74,q),219);cellsN(x,y,px,15,0.3*(1-q),2.3,1.9,0.2,744)}   // (it runs into the dermis round it with no line)
      else{const hh=mn(inr*0.42,9+15*h2(ti,tj,745)),n=mx(6,Math.round(TAU*(inr-6-hh*0.5)/8.5)),t=(th/TAU+0.5)*n,c=floor(t),f=t-c-0.5,
          bump=(1.5+4*h2(c,ti*7+tj,746))*(h2(c,ti*7+tj,747)<0.7?1:0.25)*sqrt(mx(0,1-5.2*f*f))*det(px,1,4);   // the snout of this cell
        if(d<3.4){gLab='Myoepithelial cells';oE+=0.86;oH+=0.05+mix(0.22,ringN(th,rt,d,1.7,mx(4,Math.round(n*0.45)),1.15,4.6,px,2,0.15,ti*5+tj+9),det(px,1.2,4))}
        else if(d<3.4+hh+bump){gLab='Apocrine secretory cells';const ap=sstep(3.4+hh*0.55,3.4+hh+bump,d);
          oE+=mix(0.8,0.56,ap)*(1+0.14*(vnoise(x/1.6,y/1.6,748)-0.5)*det(px,0.5,2.5));oH+=0.045+mix(0.2*sstep(3.4+hh,3.4+hh*0.3,d),ringN(th,rt,d,3.4+4.3,n,2.9,2.7,px,1.8,0.5,ti*5+tj),det(px,1.5,5))}
        else{gLab='Apocrine gland · lumen';oE+=0.035+(h2(ti,tj,749)<0.45?0.09+0.04*vnoise(x/7,y/7,750):0)}}
      if(wl<1){oE=e0+mix(APE,oE-e0,wl);oH=h0+mix(APH,oH-h0,wl);if(wl<0.5)gLab='Apocrine sweat gland'}
      return true}
    if(px<16&&dep>150){const dd=apoDuctD(s,dep);
      if(dd<16){const a=(s-hsK)*hsS+dep*hsC,rho=(s-hsK)*hsC-dep*hsS;
        if(a<0.17*hsL+20&&rho<hsR+15+(a<110?(110-a)*0.45:0)+3)continue;   // (inside the follicular canal the duct has ended)
        gOrg='Skin';gLab='Apocrine duct';if(dd<4.5){oE+=0.05;return true}
        oE+=0.6;oH+=0.09;cellsN(x,y,px,7.2,0.85,2.4,1.9,0.3,751);return true}}}
  return false;
}
