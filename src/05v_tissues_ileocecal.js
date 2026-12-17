// Coronal section of the ileocecal valve. Trace the lining from the terminal
// ileum, around each free margin and back to the wall of the large bowel.
// The upper lip projects further into the lumen. The two lips stay apart.
function ileocecalValve(ile,asc){
  function lip(sign,p,m){
    const c=mkCurve(crSpline(p,false,0.045),2.55,0.070);
    const a=p[0],b=p[p.length-1],si=sarc(ile.sh,a[0],a[1]),sc=sarc(asc.sh,b[0],b[1]);
    let k=0;for(let j=1;j<c.cum.length;j++)if(c.pts[2*j]<c.pts[2*k])k=j;
    const t=c.cum[k];
    // Count from a gap between two crypts on either side of the change.
    const ti=6.4*Math.round((186*Math.round((1000*(si+sign*t)-31)/186)+31+sign*6)/6.4);
    const tc=6.6*Math.round(78*Math.round(1000*(sc+sign*(t-c.L))/78)/6.6);
    // Beyond the band the grid has no side. Never interpolate that sentinel
    // with a negative depth. The core uses unsigned distance on both sides.
    const axis=mkCurve(crSpline(m,false,0.09),0.8,0.095);
    for(let i=0;i<c.n.length;i++)if(abs(c.n[i])>2.54)c.n[i]=NaN;
    for(let i=0;i<axis.n.length;i++)axis.n[i]=abs(axis.n[i]);
    return {c,t,ti,tc,axis}
  }
  const top=lip(1,[[-109.65,801.175],[-110.55,801.105],[-111.65,801.39],
    [-113.3,802.01],[-114.82,802.32],[-115.73,802.16],[-116.39,801.55],
    [-116.53,800.71],[-116.17,800.03],[-115.41,799.67],[-114.49,799.63],
    [-113.51,799.65],[-112.78,799.36],[-112.42,798.62],[-112.43,797.82],[-112.51,797.16]],
    [[-109.23,800.03],[-110.64,799.98],[-112.08,800.36],[-113.82,800.85],[-115.29,800.94]]);
  const bottom=lip(-1,[[-109.15,807.99],[-110.1,807.55],[-111.42,806.8],
    [-113.25,805.46],[-114.25,804.92],[-115.01,804.91],[-115.66,805.38],
    [-115.86,806.13],[-115.5,806.9],[-114.71,807.32],[-113.5,807.73],
    [-112.58,808.12],[-111.9,808.74],[-111.57,809.57],[-111.49,810.49],[-111.46,811.11]],
    [[-109.79,809.04],[-110.44,808.71],[-111.46,807.91],[-113.11,806.71],[-114.67,806.08]]);
  return {top,bottom,ile,asc}
}
function valveMuscle(c,X,Y){
  if(!curveAt(c,X,Y)||cvN>0.45)return 1;
  return cvN-0.145-sstep(0.6,2.3,cvS)*sstep(6.1,3.2,cvS)*(0.085+0.085*(vnoise(X*2.3,Y*2.3,1171)-0.5))
}
// The old wall is still there beneath the base of each lip. Its depth
// includes the rounding where the original two tubes met (see tube).
function valveBase(a,b){
  const k=mx(0,1-abs(a-b)/1.5);
  return mn(a,b)-0.375*k*k
}
// The same sparse vessels as in the rest of the submucosa. Test all the
// margins at the vessel's centre so neither muscle nor mucosa cuts it off.
function valveStroma(x,y,px,V,l,dir,base){
  if(base>0.83)return false;
  let deep=base>0.72;
  if(px<40){
    voro(x,y,520,0.9,158);
    const i=vI,j=vJ,h=h2(i,j,159),dx=vDx,dy=vDy,r=vF;
    if(h<0.45&&r<72){
      const R=mn(22+50*h2(i,j,160),cellInr(i,j,520,0.9,158)-6);
      if(r<R&&R>12){
        const X=(x-dx)/1000,Y=(y-dy)/1000,m=R/1000+0.025;
        deep=valveBase(sdf(V.ile.sh,X,Y),sdf(V.asc.sh,X,Y))>0.72;
        if(!deep&&curveAt(l.c,X,Y)&&-dir*cvN>m+mix(0.30,0.52,sstep(-0.82,0.82,cvS-l.t))&&valveMuscle(l.axis,X,Y)>m){
          gLab=h<0.22?'Submucosal arteriole':'Submucosal venule';
          vesselRing(x,y,px,dx,dy,r,R,h<0.22?R*0.4:R*0.14+2,i*5+j);
          if(px>16){
            const E=oE,H=oH,w=det(px,16,40);oE=0;oH=0;oR*=w;
            fibro(x,y,px,0.4,161);oE=mix(oE,E,w);oH=mix(oH,H,w)}
          return true}}}}
  if(deep)return false;
  gLab='Submucosa';fibro(x,y,px,0.4,161);return true
}
function valveTissue(x,y,px,V){
  const X=x/1000,Y=y/1000,up=Y<803.55,l=up?V.top:V.bottom,dir=up?1:-1;
  if(!curveAt(l.c,X,Y))return false;
  const s=cvS,e=l.c.L-s;
  let g=-dir*cvN;
  if(s<=0.002||e<=0.002||!(g> -0.55&&g<2.3))return false;
  const I=V.ile,C=V.asc,gi=sdf(I.sh,X,Y),gc=sdf(C.sh,X,Y),base=valveBase(gi,gc);
  const z=s-l.t,small=z<0,o=small?I:C;
  let t=(small?l.ti:l.tc)+dir*z*1000;
  // On the attachments use the original coordinate of the adjacent wall.
  const w=sstep(0,1.15,mn(s,e));
  if(w<1){
    g=mix(small?gi:gc,g,w);
    t=mix(1000*sarc(o.sh,X,Y),t,w)}
  const tm=mix(I.tm,C.tm,sstep(-0.82,0.82,z));
  g*=1000;
  if(g<tm){
    const j=sstep(0,-0.9,z),cut=o.cut;
    // Even at 32 µm per pixel there are several pixels across each
    // villus. Keep its silhouette after the individual cells disappear,
    // then ease it into the mean coverage when the gaps close.
    let cover=g>=0?1:0;
    if(px>cut*0.35&&g<0&&small&&j>0){
      cover=0.5*sstep(I.height,0.68*I.height,-g/j);
      if(px<105){
        const k=floor(t/186),h=h2(k,0,134),u=t-(k+0.5)*186-(h-0.5)*14;
        const a=50-(0.74+0.26*h)*I.height*j;
        cover=mix(cover,aa(50-hyp(u,mx(0,a-g)),px),sstep(105,26,px))}}
    // Allow for stain in the crypts and ease back to the ordinary
    // bowel tone at the two attachments.
    const a=sstep(-0.3,0.3,z),H=(mix(I.mH,C.mH,a)+(g>=0?0.012*w:0))*cover,E=(mix(I.mE,C.mE,a)+(g>=0?0.019*w:0))*cover;
    if(px>=cut){gLab=cover?'Mucosa':'Lumen';oH+=H;oE+=E}
    else{
      if(small){vilJ=j;mucSmall(t,g,px,x,y,tm,I.height,I.gob,z> -0.12?l.ti:0);vilJ=1}
      else mucColon(t,g,px,x,y,tm,l.tc);
      const f=det(px,cut*0.35,cut);if(f<1){oH=mix(H,oH,f);oE=mix(E,oE,f);oR*=f}}
  }else{
    // A tongue of circular muscle extends into the submucosal core.
    const muscle=valveMuscle(l.axis,X,Y)<0;
    if(muscle){gLab='Circular smooth muscle';smusX(x,y,px)}
    else if(!valveStroma(x,y,px,V,l,dir,base))return false}
  if(gLab!=='Lumen')gOrg=up?'Ileocecal valve · upper lip':'Ileocecal valve · lower lip';
  else if(!small)gOrg=up?C.name:'Caecum';
  return true
}
