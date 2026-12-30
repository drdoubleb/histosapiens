// ===== malignant hypertension =====
// A sudden, very high pressure tears the lining of the small vessels. Plasma seeps into their walls: the intima of the arteries swells and then grows in
// layers like an onion, and arterioles turn into smears of fibrin (fibrinoid necrosis). The tufts behind them clot or collapse. Where an arteriole
// bursts, blood runs into the tubules and the interstitium, and the surface of the kidney looks flea-bitten. tubMode is 5 here: 08tub.js draws the
// tubules, 04d_tissues_renal_vessels.js the arteries and 08gn.js the tufts. All lengths are in um.
// How much blood lies at a place, 0 to 1. The hemorrhages are small and stand on a lattice, most of them near the capsule.
const MHB=1250;
function mhBlood(x,y){
  voro(x,y,MHB,0.8,2701);
  const i=vI,j=vJ,d=vF,r=mn(150+330*h2(i,j,2703)**2,cellInr(i,j,MHB,0.8,2701)-20);
  if(d>1.5*r||h2(i,j,2702)>unitOnce(i,j,2704,x-vDx,y-vDy,mhOdds))return 0;
  return sstep(1.08,0.72,d/r+0.95*(vnoise(x/115,y/105,2705)-0.5)+0.45*(vnoise(x/41,y/38,2706)-0.5))
}
function mhOdds(x,y){return hnKid?mix(0.20,0.62,sstep(3600,900,renalDepth(hnKid,x,y))):0.3}
// ----- the arteries -----
// What has become of an artery (renalArtery): 1 layered like an onion, 2 swollen and pale, 3 clotted, its wall soaked with fibrin.
function mhForm(i,j,arc,R){const z=h2(i,j,2707);return arc?2:R<44&&z<0.34?3:z>0.86?2:1}
function mhShare(i,j,form){const z=h2(i,j,2708);return form===3?1.04:form===2?0.52+0.20*z:0.74+0.13*z}   // of the room inside the muscle that the intima fills
// The intima. lum, lum0: the radius of the lumen and of the elastic lamina in this direction; s, L: um along the wall, and all the way round.
let mhE=0,mhH=0,mhM=0,mhR=0,mhPart='';
function mhIntima(x,y,px,n,lum,lum0,s,L,f,black){
  const A=RA,sd=A[n+14],form=A[n+21],th=raTh,q=0.5+0.5*A[n+9],t=lum0-lum,all=raThick(n),
    // The layers wander a little, together with the cells between them, and less in the tight turns next to the lumen.
    way=(1.9*(raLoop(raM/11,s,L,26,2709)-0.5)+0.9*(raLoop(raM/6,s,L,13,2710)-0.5))*sstep(3,0.75*lum0,raM),g=raM-lum,G=g+way*2*sstep(0,3.5,g)*sstep(0,3.5,t-g),w=det(px,1.1,5),
    rows=mx(2,Math.round(all/3.7)),z=G/mx(t,1)*rows,l=mn(rows-1,mx(0,floor(z))),each=t/rows,off=(z-l-0.5)*each,
    // The inner part is often still swollen and pale.
    pale=form===2?0.80:0.10+0.34*h2(sd,1,2711),m=sstep(pale+0.13,pale-0.13,G/mx(t,1)+0.30*(raLoop(sd,s,L,31,2712)-0.5));
  // ----- layers: thin plates of collagen with spindle cells between them -----
  const edge=abs(z-Math.round(z))*each,here=sstep(0.22,0.46,raLoop(raM/3.1,s,L,37,2713)),ply=line(edge,0.42,px+0.25)*here,cleft=line(abs(edge-1.05),0.30,px+0.2)*(1-here)*w;
  let E=0.40+0.10*(raLoop(raM/1.4,s,L,15,2714)-0.5)*w+(0.34*(ply-0.22)-0.17*cleft)*w,H=0.055,M=black?0.10+0.62*(ply-0.10)*w:0.26+0.46*(ply-0.14)*w,cell=0;
  if(f&&t>2.5){
    // (what a row holds does not depend on the direction, so that every nucleus is whole)
    const at=(l+0.5)/rows,soft=at<pale,mid=(lum0-(1-at)*all)*q;
    cell=ringLoose(th,mid,mx(2,Math.round(TAU*mid/(23+17*h2(l,sd,2715)))),off,mn(soft?4.6:5.7,0.52*mid),mn(soft?1.2:1.05,0.36*each),px,soft?1.5:1.75,0.28,sd+31*l+7,soft?0.36:0.66)}
  const seen=f&&t>2.5?rlM:0;
  // ----- the swollen part: pale, bluish and loose, with a few star-shaped cells -----
  if(m>0){
    const web=0.5*vnoise(x*0.46+0.4*vnoise(x*0.2,y*0.2,2716),y*0.46,2717)+0.5*raLoop(raM/1.9,s,L,9,2718),str=sstep(0.56,0.70,web)*w;
    E=mix(E,0.15+0.17*str,m);H=mix(H,0.085+0.02*str,m);M=mix(M,(black?0.05:0.13)+(black?0.24:0.12)*str,m)}
  // The endothelium is swollen, and its nuclei bulge.
  const rim=f?f*ringLoose(th,(lum0-all+1.7)*q,mx(3,Math.round(TAU*(lum0-all)*q/17)),g-1.7,3.6,1.3,px,1.85,0.22,sd+3,0.62):0;
  if(g<3.4){const c=aa(3.0-g,px+0.6)*(form===3?0.3:1);E=mix(E,0.44,c);H=mix(H,0.05,c);M=mix(M,black?0.05:0.16,c);}
  if(f)rlM=mx(seen,form===3?0:rlM);
  if(form!==3)cell=mx(cell,rim);
  mhPart=m>0.5?' \u00b7 mucoid intima':' \u00b7 onion-skin intima';mhR=0;
  // Red cells and pieces of red cells caught in the wall
  if(px<4&&g>1){const r=mhBits(x,y,px,n,form===3?0.42:0.045+0.12*m);if(r>0){const k=1-c01(1.6*cell),c=redSection.mask*k;mhR=1.35*r*k;E*=1-0.75*c;H*=1-c;M*=1-0.8*c}}else if(px>=4)mhR=0.025+0.03*m;
  H+=f*cell;
  mhE=E;mhH=H;mhM=M
}
// Pieces of red cells in the wall of the artery n, each whole
function mhBits(x,y,px,n,share){
  const M=raM,T=raTh,V=raV,D=raD,i0=floor(x/7),j0=floor(y/7);let m=0,k=0;
  for(let e=0;e<9;e++){
    const i=i0+e%3-1,j=j0+floor(e/3)-1,h=hi(i,j,2719),X=(i+0.5+((h&65535)/65536-0.5)*0.6)*7,Y=(j+0.5+((h>>>16)/65536-0.5)*0.6)*7,dx=x-X,dy=y-Y;
    if(dx*dx+dy*dy>16||h2(i,j,2720)>share*(0.15+2.6*sstep(0.48,0.70,vnoise(X/21,Y/19,2755))))continue;
    const r=1.1+1.7*h2(i,j,2721);raFind(n,X,Y);
    if(raV||(raM-raLumen(n,raTh))*raD<r+1.6||(RA[n+6]-raCoat(n)-RA[n+12]-raM)*raD<r+0.8)continue;
    const c=mhChip(dx,dy,px,r,h);if(redSection.mask>k)k=redSection.mask;m=mx(m,c)}
  raM=M;raTh=T;raV=V;raD=D;redSection.mask=k;
  return m
}
// A piece of a red cell: rounded on one side, straight or hollow on the other
function mhChip(dx,dy,px,r,h){
  const t=(h&255)/255*TAU,c=cos(t),s=sin(t),u=dx*c+dy*s,v=dy*c-dx*s,d=mn(r-hyp(u,v*(1.05+0.5*((h>>>8)&255)/255)),r*(0.2+0.5*((h>>>16)&255)/255)-u+0.12*v*v/r);
  return redSection.mask=aa(d,px+0.15)
}
// ----- fibrin in a wall -----
// Color of a wall that has turned to fibrin, with the dust of dead nuclei in it: fbE, fbH, fbR and fbM (PAS or silver).
let fbE=0,fbH=0,fbR=0,fbM=0;
function mhFibrin(x,y,px){
  const w=det(px,1,4),a=vnoise(x*0.33+1.6*vnoise(x*0.12,y*0.12,2722),y*0.33,2723),b=vnoise(x*1.15+0.5*y,y*0.62,2724),c=speck(x*0.9,y*0.9);
  fbE=1.02+(0.42*(a-0.5)+0.26*(b-0.5)+0.09*c)*w;fbR=0.20+0.22*(a-0.4)*w;fbH=0.045;fbM=renalStain===1?0.50+0.22*(b-0.5)*w:0.07+0.10*(b-0.5)*w;
  if(px<3){ // dust
    voro(x,y,4.4,0.9,2725);
    const z=h2(vI,vJ,2726);if(z<0.34*sstep(0.40,0.66,vnoise(x/13,y/12,2756))){const d=aa(0.35+2.2*z-hyp(vDx,vDy*(0.8+z)),px+0.1);fbH=mix(fbH,2.1,d);fbE=mix(fbE,0.4,d);fbR*=1-d;fbM*=1-d}}
}
// ----- arterioles between the tubules -----
// They take the place of single tubules, as in nephrosclerosis (hnTubule).
function mhStands(x,y,i,j){
  if(h2(i,j,2727)>0.034)return 0;
  const r=28*hnRound(i,j)+3;
  return r>16&&renalDepth(hnKid,x,y)>r+70&&hnClear(x,y,r)?3:0
}
function mhHere(i,j){const k=(90&15)*80;return unitOnce(i,j,2728,sides[k+78],sides[k+79],mhStands)}
// (dx,dy): the point from its middle; r: its radius. Most are layered like the arteries, the others necrotic.
function mhArteriole(x,y,px,dx,dy,r,i,j){
  const sd=(i*31+j*7)|0,z=h2(i,j,2729),nec=z<0.42,t0=TAU*h2(i,j,2730),w=det(px,1.2,5),R=hyp(dx,dy),th=atan2(dy,dx),
    r1=r*(0.93+0.045*cos(2*th+sd)+0.025*cos(3*th+1.7*sd)),rl=nec?r*0.10:r*(0.16+0.10*h2(i,j,2731)),ex=0.11*r*cos(t0),ey=0.11*r*sin(t0),a=dx-ex,b=dy-ey,d=hyp(a,b),ph=atan2(b,a),lum=rl*(1+0.22*cos(2*ph+sd))-d,open=aa(lum,px)*(nec?0:1),
    cover=aa(r1-R,px+1.1);
  // Between the lumen and the outline: 0 to 1
  const e0=mx(0,-lum),q=e0/mx(0.1,e0+r1-R),all=0.80*r-rl,rows=mx(3,Math.round(all/2.9)),way=1.1*(vnoise(cos(th)*0.95+sd%37,sin(th)*0.95+R/9,2732)-0.5),
    v=(q+way/all*2*sstep(0,0.15,q)*sstep(1,0.85,q))*rows,l=mn(rows-1,mx(0,floor(v))),each=(e0+r1-R)/rows,edge=abs(v-Math.round(v))*each,mid=rl+(l+0.5)*all/rows;
  let e=0.44+0.26*(line(edge,0.36,px+0.25)-0.22)*w,h=0.05,n=0,red=0,m=renalStain===2?0.12+0.55*(line(edge,0.36,px+0.25)-0.1)*w:0.28+0.42*(line(edge,0.36,px+0.25)-0.15)*w;
  if(w)n=w*ringLoose(th,mx(3,mid),mx(2,Math.round(TAU*mid/21)),(v-l-0.5)*each,mn(4.7,0.55*mid),mn(1.05,0.34*all/rows),px,1.8,0.25,sd+17*l,0.62);
  gLab='Arteriole \u00b7 onion-skin wall';
  if(nec){ // fibrin from the lumen outwards, farther on one side
    const c=aa(r*(0.80+0.16*cos(th-t0))-R+1.6*(vnoise(x/3.4,y/3.4,2733)-0.5),px+0.7);
    if(c>0){
      mhFibrin(x,y,px);e=mix(e,fbE,c);h=mix(h,fbH,c);n*=1-c;red=fbR*c;m=mix(m,fbM,c);
      if(px<3&&R<0.7*r){voro(x,y,6.2,0.6,2734);const g=hi(vI,vJ,2735);if((g&255)<120){const k=mhChip(vDx,vDy,px,1.2+1.1*((g>>>8)&255)/255,g);red=mix(red,1.35,k);e*=1-0.75*k;h*=1-k}}
      if(c>0.5)gLab='Fibrinoid necrosis'}
  }else if(rl>2.6&&(sd&1)){const k=redCut(a,b,px,mn(3.0,rl-0.4),hi(i,j,2736),0.8);red=1.4*k*open}
  if(open>0.5)gLab='Arteriole \u00b7 lumen';
  oE+=0.40*(1-cover)+cover*(mix(0.44,e,w)*(1-open)+0.03*open);oH+=cover*mix(0.12,h*(1-open)+n*(1-open),w);oR+=cover*red;
  if(renalStain&&renalStain<3)oMarker=cover*m*(1-open)*(1-c01(n));
  if(stainMode==='sma')oMarker=cover*(1-open)*(nec?0.3:0.75)*(1-c01(n))
}
// The afferent arteriole of a glomerulus that is cut through its pole (glomPole). r: um from the axis of its rounded profile, whose radius is R; t: um
// along the axis from the tuft. Adds to what is drawn there already.
function mhPole(x,y,px,r,R,t,seed){
  const c=aa(R-1.3-r+2.2*(vnoise(x/4.2,y/4.2,2737)-0.5),px+0.6)*sstep(0.18,0.42,vnoise(x/11,y/11,2738)+0.35*sstep(26,4,t))*det(px,4,14);
  if(c<=0)return;
  mhFibrin(x,y,px);let e=fbE,h=fbH,red=fbR,m=fbM;
  if(px<3&&r<R-4){voro(x,y,6.4,0.6,2739);const g=hi(vI,vJ,2740);if((g&255)<130){const k=mhChip(vDx,vDy,px,1.2+1.4*((g>>>8)&255)/255,g);red=mix(red,1.35,k);e*=1-0.75*k;h*=1-k;m*=1-k}}
  oE=mix(oE,e,c);oH=mix(oH,h,c);oR=mix(oR,red,c);
  if(renalStain&&renalStain<3)oMarker=mix(oMarker,m,c);
  if(stainMode==='sma')oMarker*=1-0.8*c;
  if(c>0.5)gLab='Fibrinoid necrosis'
}
// ----- blood in the interstitium -----
const MHC=5.7;
function mhLoose(x,y,i,j){
  return h2(i,j,2742)<0.90&&mhBlood(x,y)>0.30+0.55*h2(i,j,2743)&&tubGap(x,y)>2.9&&tubFree(x,y,2.9)?1:0
}
// Red cells in the tissue: adds to oR and gives back how much of the pixel they cover.
function mhSpill(x,y,px){
  const i0=floor(x/MHC),j0=floor(y/MHC);let m=0,k=0;
  for(let e=0;e<9;e++){
    const i=i0+e%3-1,j=j0+floor(e/3)-1,h=hi(i,j,2741),X=(i+0.5+((h&65535)/65536-0.5)*0.7)*MHC,Y=(j+0.5+((h>>>16)/65536-0.5)*0.7)*MHC,dx=x-X,dy=y-Y;
    if(dx*dx+dy*dy>14||!unitOnce(i,j,2741,X,Y,mhLoose))continue;
    const c=redFree(dx,dy,px,3.0,hi(i,j,2744));if(redSection.mask>k)k=redSection.mask;m=mx(m,c)}
  if(k>0.5)gLab='Red cells in the interstitium';
  oR+=1.4*m;return k
}
// ----- the tufts -----
// 0 spared, 1 collapsed for lack of blood, 2 clotted. The tuft of the guided fields is clotted.
function mhTuft(i,j){if(i===tfShowI&&j===tfShowJ)return 2;const z=h2(i,j,2745);return z<0.34?0:z<0.72?1:2}
// Under the electron microscope a pale gap lies between the basement membrane and the endothelium. in1: um from the membrane; in2: um from the lumen.
function emFluff(x,y,px,in1,in2,s,id){
  const a=vnoise(x*2.1,y*2.1,2746),b=vnoise(x*6.5+2*a,y*6.5,2747),c=vnoise(x*23,y*23,2748),far=det(px,0.05,0.25),
    dense=sstep(0.58,0.76,0.62*vnoise(x*0.85,y*0.85,2749)+0.38*a),   // strands of fibrin and debris
    floc=sstep(0.44,0.66,0.45*b+0.55*vnoise(x*3.3+0.8*b,y*3.9,2757));
  let D=0.105+(0.10*(a-0.5)+0.15*(floc-0.4))*far+0.09*(c-0.5)*det(px,0.012,0.05);
  gLab='Subendothelial widening';
  if(dense>0&&in1>0.05&&in2>0.05){
    voro(x*1.0,y*1.0,0.62,0.8,2750);const h=hi(vI,vJ,2751),t=(h&1023)/1024*PI,u=vDx*cos(t)+vDy*sin(t),v=vDy*cos(t)-vDx*sin(t),d=0.045*(1-u*u/0.075)-abs(v);
    D=mix(D,0.30+0.20*(b-0.5),0.7*dense);if(d>-px&&(h>>>28)<4)D=mix(D,0.66,aa(d,px)*dense)}
  return D
}
