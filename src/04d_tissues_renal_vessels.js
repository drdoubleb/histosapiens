// ===== the vessels of the renal cortex =====
// The corpuscles lie on a lattice of 650 um. Where a cell of the lattice has no room for a corpuscle, or none by lot, a small artery often takes its place,
// with a vein beside it: an arcuate artery next to the medulla, a cortical radial (interlobular) artery farther out. What a cell holds is decided once,
// at its middle, so that no corpuscle or vessel is cut where a border of the cortex passes by.
// A slot: i, j, age, plane, radius of the corpuscle (0 for none), room to the border of the cell, then the artery: outer radius (0 for none), x, y,
// elongation, cos and sin of its long axis, thickness of the media and intima, kind (0 cortical radial, 1 arcuate), a number of its own, and the
// vein: radius (0 for none), x, y. Last how far hypertension has changed the artery, 0 to 1, what has become of the corpuscle
// (hnFate), how far from the middle the artery and its vein reach, and what malignant hypertension has made of the artery (mhForm).
const RAF=22,RAQ=256,RA=new Float64Array(RAF*RAQ).fill(1e9);
function renalSeat(o,i,j,gh){
  const n=((i*31+j*173+gPl*97)&(RAQ-1))*RAF,A=RA;
  if(A[n]!==i||A[n+1]!==j||A[n+2]!==cellAge||A[n+3]!==gPl){
    const h=hi(i,j,80),x=(i+0.5+((h&65535)/65536-0.5)*0.85)*650,y=(j+0.5+((h>>>16)/65536-0.5)*0.85)*650,reach=cellInr(i,j,650,0.85,80),X=x/1000,Y=y/1000,
      dep=renalDepth(o,x,y),near=renalInner(o,x,y),deep=dep<5200?1e9:kjQ(o,x,y);
    let R=gh<0.72?mn(86+24*h2(i,j,82)-20*sstep(0.35,0,h2(i,j,85)),reach-14):0;
    if(R<62||near<R+62||deep<R+40||dep<R+90)R=0;
    const fate=R&&tubMode===4?hnFate(x,y,i,j):0;
    if(fate)R*=fate===2?0.56+0.20*h2(i,j,2631):0.90;else if(R&&tubMode===4)R=mn(R*1.07,mx(R,reach-14));   // the nephrons that are left work harder
    A[n+19]=fate;A[n]=i;A[n+1]=j;A[n+2]=cellAge;A[n+3]=gPl;A[n+4]=R;A[n+5]=reach;A[n+6]=A[n+15]=A[n+18]=A[n+21]=0;
    if(!R&&h2(i,j,2601)<0.86)renalArtery(o,n,i,j,x,y,reach,dep,near,deep)}
  return n
}
function renalArtery(o,n,i,j,x,y,reach,dep,near,deep){
  const A=RA,z=h2(i,j,2602),f=h2(i,j,2603),g=h2(i,j,2604),arc=deep<470&&reach>150;
  const R=arc?mn(104+46*z,reach-22):mn(33+31*z*z,reach-20);
  if(R<30||dep<R+190||near<R+90||deep<R+(arc?26:60))return;
  // A cortical radial artery runs towards the capsule, an arcuate one along the medulla.
  const a=sdf(o.sh,(x+60)/1000,y/1000)-sdf(o.sh,(x-60)/1000,y/1000),b=sdf(o.sh,x/1000,(y+60)/1000)-sdf(o.sh,x/1000,(y-60)/1000),t=atan2(b,a)+(arc?PI/2:0)+0.9*(g-0.5),
    q=mn(1+(arc?0.55:1.0)*f*f,(reach-16)/R),c=cos(t),s=sin(t);
  A[n+6]=R;A[n+7]=x;A[n+8]=y;A[n+9]=mx(1,q);A[n+10]=c;A[n+11]=s;A[n+12]=arc?0.25*R+3:0.31*R+1.5;A[n+13]=arc?1:0;A[n+14]=(i*131+j*17)|0;
  if(tubMode===4)A[n+18]=mn(1,(arc?0.55:0.30)+0.35*h2(i,j,2616)+0.45*tubLoad(x,y));
  if(tubMode===5){A[n+21]=mhForm(i,j,arc,R);A[n+18]=mhShare(i,j,A[n+21]);A[n+12]*=0.80}
  // The vein lies at its side, wider and with a thin wall.
  const V=R*(1.0+0.45*h2(i,j,2605)),off=R+V+9+0.12*R,k=h2(i,j,2606)<0.5?1:-1,X=x-k*s*off,Y=y+k*c*off;
  if(h2(i,j,2607)<0.72&&off+V+14<reach&&dep-off-V>150&&near-off-V>60&&deep-off-V>20){A[n+15]=V;A[n+16]=X;A[n+17]=Y}
  A[n+20]=mx(1.08*R*A[n+9],A[n+15]?off+1.28*V*A[n+9]:0)+16
}
// um outside the vessels of slot n, negative inside one. raM: the place across the wall, as a radius; raTh: the angle round it; raV: whether it is the vein.
let raM=0,raTh=0,raV=0,raD=0;
function raBend(t,sd,v){return 1+(v?0.055:0.030)*cos(2*t+sd)+(v?0.045:0.022)*cos(3*t+1.7*sd)+0.010*cos(5*t+2.3*sd)}   // none is a perfect round
function raFind(n,x,y){
  const A=RA,c=A[n+10],s=A[n+11],q=A[n+9],sd=A[n+14]%97;
  let dx=x-A[n+7],dy=y-A[n+8],u=(dx*c+dy*s)/q,v=dy*c-dx*s,m=hyp(u,v)+1e-9,k=m/(hyp(u/q,v)+1e-9);
  raTh=atan2(v,u);m/=raBend(raTh,sd,0);let g=(m-A[n+6])*k;
  raM=m;raV=0;raD=k;   // raD: um on the section for one of raM
  if(A[n+15]){
    dx=x-A[n+16];dy=y-A[n+17];u=(dx*c+dy*s)/(q*1.15);v=dy*c-dx*s;m=hyp(u,v)+1e-9;k=m/(hyp(u/(q*1.15),v)+1e-9);const t=atan2(v,u);m/=raBend(t,sd+3,1);const e=(m-A[n+15])*k;
    if(e<g){g=e;raM=m;raTh=t;raV=1;raD=k}}
  return g
}
// Whether a tubular nucleus with this middle is clear of them.
function raClear(n,x,y){return raFind(n,x,y)>10.4}
// The radius of an artery's lumen in the direction t. In hypertension the intima grows from all sides, on one more than on the other.
function raCoat(n){const R=RA[n+6];return RA[n+13]?13:5+0.05*R}
function raThick(n){const v=RA[n+18];return v?(RA[n+6]-raCoat(n)-RA[n+12])*(RA[n+21]?v:0.16+0.40*v):0}   // of the intima, on average
function raIntima(n,t){const v=raThick(n),f=RA[n+21];return v?v*(1+(f===3?0:f===2?0.34:f?0.55*(1-RA[n+18]):0.42)*cos(t-RA[n+14]%6.28)+(f===1||f===2?0.035*cos(2*t+RA[n+14]%5):0)):0}
function raLumen(n,t){return RA[n+6]-raCoat(n)-RA[n+12]-raIntima(n,t)}
function raVein(n){return RA[n+13]?5.5:3.6}   // the wall of the vein
// Red cells, each whole.
function raRed(x,y,px,n,sd){
  const rad=3.3,size=7.2,ix=floor(x/size),iy=floor(y/size),lim=1.15*rad+0.5*px+0.5,M=raM,T=raTh,V=raV,D=raD;let m=0;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    const h=hi(ix+a,iy+b,2608),X=(ix+a+0.5+((h&65535)/65536-0.5)*0.55)*size,Y=(iy+b+0.5+((h>>>16)/65536-0.5)*0.55)*size,dx=x-X,dy=y-Y;
    if(dx*dx+dy*dy>=lim*lim||h2(ix+a,iy+b,2609)>0.9)continue;
    raFind(n,X,Y);
    if(raV===V&&((V?RA[n+15]-raVein(n):raLumen(n,raTh))-0.5-raM)*raD>0.96*rad)m=mx(m,redFree(dx,dy,px,rad,hi(ix+a,iy+b,2610)))}
  raM=M;raTh=T;raV=V;raD=D;
  return m
}
// Noise along the wall that closes on itself. a: across the wall; s: um along it, from -L/2 to L/2; d: um per unit of the noise.
function raLoop(a,s,L,d,sd){
  const m=vnoise(a,s/d,sd),w=sstep(0.30*L,0.5*L,s);
  return w?mix(m,vnoise(a,(s-L)/d,sd),w):m
}
function raWave(s,L,d){const n=mx(3,Math.round(L/(TAU*d)));return s/L*TAU*n}   // a whole number of waves round the wall, about d um each per radian
// From far off: the layers as flat tones, each with the share of the pixel that it covers. E and H of the lumen, muscle and adventitia (measured).
const RAF_E=[0.03,0.71,0.385],RAF_H=[0.004,0.175,0.055],RAF_P=[0,0.21,0.20],RAF_S=[0,0.10,0.158];
function raFar(x,y,px,n,g){
  const A=RA,all=aa(-g,px);let e=RCE*(1-all),h=RCH*(1-all),m=renalStain&&renalStain<3?RCM[renalStain-1]*(1-all):0,red=0;
  if(raV){
    const open=mn(all,aa((A[n+15]-raVein(n)-raM)*raD,px)),w=all-open;
    e+=0.12*open+0.46*w;h+=0.08*w;red=0.47*open;m+=0.3*w
  }else{
    const coat=raCoat(n),R=A[n+6],form=A[n+21],open=mn(all,aa((raLumen(n,raTh)-raM)*raD,px)),full=h2(A[n+14],3,2611)<0.55;
    let mus=mx(0,mn(all,aa((R-coat-raM)*raD,px))-open);const adv=all-open-mus;
    if(form){ // the swollen intima is paler than the muscle, and fibrin is brighter
      const own=mx(0,mn(mus,aa((R-coat-A[n+12]*(form===3?0.55:1)-raM)*raD,px)-open)),F=RAF_F[form-1];
      mus-=own;e+=F[0]*own;h+=F[1]*own;red+=F[2]*own;if(renalStain&&renalStain<3)m+=F[2+renalStain]*own}
    e+=(full?0.11:0.03)*open+RAF_E[1]*mus+RAF_E[2]*adv;h+=RAF_H[1]*mus+RAF_H[2]*adv;if(full)red+=0.46*open;
    if(renalStain&&renalStain<3){const M=renalStain===1?RAF_P:RAF_S;m+=M[1]*mus+M[2]*adv}}
  gLab=(A[n+13]===1?'Arcuate ':'Cortical radial ')+(raV?'vein':'artery');
  oE+=e;oH+=h;oR+=red;
  if(renalStain&&renalStain<3)oMarker=m
}
// The same for the intima in malignant hypertension, by mhForm: eosin, hematoxylin, red cells, PAS and silver
const RAF_F=[[0.29,0.15,0.01,0.25,0.15],[0.21,0.125,0.015,0.18,0.13],[0.90,0.07,0.19,0.47,0.07]];
const RAE=0.70,RAH=0.055;   // the wall of an artery from far off (measured)
function raWall(x,y,px,n){
  const A=RA,q=A[n+9],arc=A[n+13]===1,name=arc?'Arcuate ':'Cortical radial ',sd=A[n+14],th=raTh,rr=raM,f=det(px,1.4,5.5),far=det(px,6,14),k=0.5+0.5*q,
    stain=renalStain&&renalStain<3,black=renalStain===2;
  if(raV){ // ----- the vein -----
    const R=A[n+15],lum=R-raVein(n),open=aa((lum-rr)*raD,px);
    gLab=name+(open>0.5?'vein · lumen':'vein');
    if(open>0){if(px<3){oR+=open*1.25*raRed(x,y,px,n,sd+1);oE+=0.14*open}else{oR+=0.47*open;oE+=0.12*open}}
    if(open<1){
      const H=f?ringLoose(th,rr*k,mx(4,Math.round(TAU*R*k/25)),rr-lum-0.9,5,0.85,px,1.85,0.2,sd+3,0.7):0;
      oE+=(1-open)*(0.50+0.10*speck(x*0.4,y*0.4)*secDetail);oH+=(1-open)*mix(0.10,0.02+H,f);
      if(stain)oMarker=(1-open)*(black?0.22:0.40)*(1-rlM*f)}
    return}
  const R=A[n+6],coat=raCoat(n),med=A[n+12],sev=A[n+18],lum0=R-coat-med,lum=raLumen(n,th),s=th*R*q,L=TAU*R*q;
  // ----- the artery: lumen, endothelium, inner elastic lamina, muscle, adventitia -----
  const open=aa((lum-rr)*raD,px);
  gLab=name+'artery';
  if(open>0){
    if(h2(sd,3,2611)<0.55){if(px<3){oR+=open*1.25*raRed(x,y,px,n,sd);oE+=0.12*open}else{oR+=0.46*open;oE+=0.11*open}}else oE+=0.03*open;
    if(open>0.5)gLab=name+'artery · lumen'}
  if(open===1)return;
  const iel=lum0+3.4+(0.75-0.4*sev)*sin(raWave(s,L,3.1)+2*raLoop(sd,s,L,27,2612)),el=line(abs(rr-iel),0.7,px),m0=lum0+4.0,mw=R-coat-m0;
  let E,H=0.035,M=0;
  if(rr<m0&&!el&&A[n+21]){mhIntima(x,y,px,n,lum,lum0,s,L,f,black);E=mhE;H=mhH;M=mhM;oR+=(1-open)*mhR;if(px<2&&open<0.5)gLab+=mhPart
  }else if(rr<m0&&!el){ // the intima: hardly more than the endothelium, unless hypertension has thickened it
    const g=rr-lum,deep=sev?sstep(2,5,g):0;
    E=0.46;H+=f?f*ringLoose(th,rr*k,mx(5,Math.round(TAU*lum*k/22)),g-1.0,5.2,0.85,px,1.9,0.2,sd,0.74):0;M=0.25;
    if(deep>0){ // layers of collagen and elastic fibers, with a few cells between them
      const t=lum0-lum,rows=floor(0.58*raThick(n)/4),z=(g-2.4)/mx(t,1)*mx(rows,1),l=mn(mx(rows,1)-1,mx(0,floor(z))),lam=raLoop((rr+1.6*sin(raWave(s,L,23)+l))/1.7,s,L,64,2617),
        ply=sstep(0.60,0.72,raLoop((rr+1.2*sin(raWave(s,L,9)))/2.3,s,L,110,2618));
      E=mix(E,0.50+0.26*det(px,1.2,5)*(lam-0.5)+0.18*ply*det(px,1,4),deep);
      if(f&&rows)H+=f*ringLoose(th,(lum0-0.6*t)*k,mx(3,Math.round(TAU*(lum0-0.6*t)*k/50)),(z-l-0.5)*t/rows,6.4,1.1,px,1.7,0.25,sd+23*l+71,0.55);
      M=mix(M,(black?0.10+0.36*ply*sstep(0.30,0.55,raLoop(raM/1.1,s,L,21,2758))*det(px,1,4):0.24+0.55*ply*det(px,1,4)),deep)}
    if(px<2&&open<0.5)gLab+=deep>0.5?' · thickened intima':' · intima'
  }else if(rr<R-coat){
    const rows=mx(1,Math.round(mw/5.4)),lw=mw/rows,li=mn(rows-1,mx(0,floor((rr-m0)/lw))),mid=m0+(li+0.5)*lw,
      // In the smallest arteries hyaline replaces a little of the muscle.
      hy=sev&&!A[n+21]&&R<40?aa(8*(vnoise(cos(th)*1.3+sd%31,sin(th)*1.3,2619)-0.84+0.22*sev),px+0.6):0;
    E=0.77+0.19*det(px,1.4,6)*(raLoop((rr+1.4*sin(raWave(s,L,17)))/2.6,s,L,36,2613)-0.5);
    H=mix(0.10,0.045+(f?ringLoose(th,mid*k,mx(4,Math.round(TAU*mid*k/27)),rr-mid,7.4,mn(1.45,0.4*lw),px,1.75,0.3,sd+11*li+17,0.72-0.22*sev):0),f);
    // fine membranes round the muscle cells
    M=(black?0.05:0.16)+0.34*det(px,0.6,2.2)*line(abs(rr-m0-(li+(rr-m0-li*lw>lw/2?1:0))*lw+0.7*sin(raWave(s,L,9)+li)),0.28,px+0.15);
    if(hy>0){E=mix(E,1.04,hy);H=mix(H,0.03,hy);M=mix(M,black?0.10:0.82,hy)}
    if(px<2.5)gLab+=hy>0.5?' · hyalinosis':' · media'
  }else{ // the adventitia: strands of collagen that loosen outwards
    const g=(R-rr)/coat,z=raLoop((rr+3.2*raLoop(sd,s,L,26,2614))/2.4,s,L,50,2615),w=det(px,1.5,7);
    E=mix(0.30,0.50,g)+w*(0.34*(sstep(0.35,0.62,z)-0.5)+0.10*(raLoop(rr/0.9,s,L,19,2620)-0.5)*secFibre);
    H=0.03+(f?f*ringLoose(th,rr*k,mx(4,Math.round(TAU*R*k/40)),rr-R+coat*0.5,5.6,1.05,px,1.75,0.22,sd+5,0.55):0);M=(black?0.16:0.20)*(1+w*0.9*(z-0.5));
    if(px<2.5)gLab+=' · adventitia'}
  if(A[n+21]===3&&px<9){ // fibrin has soaked the wall from the lumen outwards
    const c=aa(lum0+(0.55+0.40*cos(th+sd))*mw-rr+2.6*(raLoop(rr/6,s,L,12,2752)-0.5),px+0.8)*(1-open);
    if(c>0){mhFibrin(x,y,px);const r=mhR*(rr<m0?1:0);E=mix(E,fbE*(1-0.55*c01(r)),c);H=mix(H,fbH,c);M=mix(M,fbM,c);oR+=c*fbR;if(c>0.5&&px<2.5)gLab=name+'artery \u00b7 fibrinoid necrosis'}}
  if(el>0){E=mix(E,1.0,el);H*=1-el;M=mix(M,black?0.75:0.80,el);if(el>0.5&&px<2.5)gLab=name+'artery · inner elastic lamina'}
  const c=1-open;
  oE+=c*mix(RAE,E,far);oH+=c*mix(RAH,H,far);
  if(stain)oMarker=c*mix(black?0.14:0.26,M,far)*(1-(f?rlM*f:0));
  if(stainMode==='sma')oMarker=c*(rr>m0&&rr<R-coat?0.9*(1-rlM*f):0)
}
