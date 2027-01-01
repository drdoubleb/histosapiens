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
  let g=-dir*cvN;
  const s=cvAlong(l.c,X,Y,cvS),e=l.c.L-s;   // (smoothly round the corners of its polyline: a jump there would slice every cell it crosses)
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
  if(o.hold===null)gutPrep(o);
  vilO=o;vilIll=0;gOrg=o.name;
  if(g<tm){t+=gutSway(o,t,g,tm);g=gutDepth(o,t,g,tm)}
  if(g<tm){
    const j=sstep(0,-0.9,z),cut=o.cut;
    lipD=dir;lipT=small?l.ti:l.tc;lipA=I.tm;lipB=C.tm;
    // Even at 32 µm per pixel there are several pixels across each
    // villus. Keep its silhouette after the individual cells disappear,
    // then ease it into the mean coverage when the gaps close.
    let cover=g>=0?1:0;
    if(small){vilO=I;vilJ=j}
    if(px>cut*0.35&&g<0&&small&&j>0)cover=vilCover(t,g,px,I.height,z> -0.12?l.ti:0);
    // Allow for stain in the crypts and ease back to the ordinary
    // bowel tone at the two attachments.
    const cat=stainMode==='beta-catenin',a=sstep(-0.3,0.3,z);let H=0,E=0,F=0;
    if(px>=cut*0.35){
      gutTone(true,g,px,cover,tm,t);H=gtH;E=gtE;F=gtY;gutTone(false,g,px,cover,tm,t);
      H=mix(H,gtH,a)*(cat?mix(0.87,0.77,a):1);E=mix(E,gtE,a);F=mix(F,gtY,a)}
    if(px>=cut){gLab=cover?'Mucosa':'Lumen';oH+=H;oE+=E;oY+=F;if(cat)oMarker=mix(1.27,1.08,a)*H}
    else{
      if(small)mucSmall(t,g,px,x,y,tm,I.height,I.gob,z> -0.12?l.ti:0);
      else mucColon(t,g,px,x,y,tm,l.tc);
      const f=det(px,cut*0.35,cut);if(f<1){oH=mix(H,oH,f);oE=mix(E,oE,f);oY=mix(F,oY,f);oR*=f;if(cat)oMarker=mix(mix(1.27,1.08,a)*H,oMarker,f)}}
  }else{
    // A tongue of circular muscle extends into the submucosal core.
    const muscle=valveMuscle(l.axis,X,Y)<0;
    if(muscle){gLab='Circular smooth muscle';smusX(x,y,px)}
    else if(!valveStroma(x,y,px,V,l,dir,base))return false}
  vilJ=1;lipD=0;
  if(gLab!=='Lumen')gOrg=up?'Ileocecal valve · upper lip':'Ileocecal valve · lower lip';
  else if(!small)gOrg=up?C.name:'Caecum';
  return true
}

// In the terminal ileum a Peyer's patch spans several follicles on one
// side. In the appendix there are follicles in both walls. t and g are
// distances along and below the lining (µm). Each field ends between crypts.
// um inside the outline of the small follicle (i,j) of a submucosa at the point (x,y), (dx,dy) from its middle, or -1e9 if none stands there. Each is as large as
// its place allows (follR). There are none where the wall merges with another tube's, and they leave room for the larger ones that cross the muscularis mucosae.
let follR=0;
function follField(x,y,i,j,dx,dy){
  const inr=cellInr(i,j,820,0.7,611);
  tubeDepth(tbO,x-dx,y-dy,tbFA);
  follR=mn(mn(inr-30,tdGm-tbTm-12),tbEnd-tdG-12);
  if(follR<110||tdJ<3000||gutField(sAlong(tbO,x-dx,y-dy),tbO.galt)>-follR*1.2-120)return -1e9;
  return 0.8*follR*lyO(x,y)-hyp(dx,dy)
}
function gutField(t,kind){
  return kind===2?3906-abs(t-10788):6630-mn(abs(t-25350),abs(t-59670))
}
function gutRise(u){
  const a=mx(0,1-(u/lwF0)**2);
  return lwF1*a*a
}
function gutBorder(u,g,f){
  // The subepithelial dome narrows into the lymphoid follicle. Evaluate
  // this at each lymphocyte centre to keep it clear of the epithelium.
  const e=lwF0-abs(u),d=g+gutRise(u)-26;
  const wav=34*(vnoise(u/114,g/133,1959)-0.5),a=mn(e-39-mx(g,0)*0.55,lwT-g+27)+wav;
  return mn(mn(e-6,d),mx(f+42,a)+mx(0,115-abs(f+42-a))**2/460)
}
// The extent of one dome along the lining. It ends beside an open crypt on either side. Between two domes of the ileum stand one to three villi.
function gutDomeAt(i,kind,start){
  const seed=hi(i,start,1955);
  // In the appendix a dome is 5 to 15 crypts wide, and the smaller it is, the more crypts stand beside it.
  if(kind!==2){const a=start+i*1326,w=5+floor(10.99*sqrt((seed>>>4&63)/63)),l=1+(seed>>>12&15)%(16-w);return [a+l*78,a+(l+w)*78,seed]}
  // (the third keeps its width: Crohn's disease has an aphtha there)
  const a=start+i*1302,l=i===2?3*(seed&1):seed%5,r=i===2?3:3+(seed>>>5)%4;
  return [a+62*l+31,a+1302-62*r-31,seed]
}
function gutDome(t,g,px,kind){
  // Leave ordinary villi (ileum) or groups of complete crypts (appendix)
  // between successive domes. Spare the regular mucosa outside this field.
  const ile=kind===2,P=ile?1302:1326,start=ile?6882:t<42000?18720:53040;
  const i=floor((t-start)/P),[left,right,seed]=gutDomeAt(i,kind,start);
  const u=t-(left+right)/2;
  lwF0=(right-left)/2;
  if(abs(u)>lwF0)return false;
  lwF1=ile?96+(seed>>>8&127):55+(seed>>>8&63);
  lwT=ile?300:420;
  // Keep the row in register with the ordinary surface cells at
  // both shoulders, including the curve into the last open crypt.
  const edge=lwF0-abs(u);
  let z=g+gutRise(u);
  if(ile&&i===2&&pathOn('crohn')&&ibdAphtha(t,g,px,u,z)){ibdLabel(IBD_CD);return true}
  if(ile&&edge<32&&z<32){
    const k=Math.round((t-u+(u<0?-1:1)*(lwF0+31))/62);
    const d=abs(t-k*62)-4.2;
    z-=mx(0,28-abs(d-z))**2/112}
  if(z<0){gLab='Lumen';return true}
  if(z<(ile?23:21)){
    gLab='Follicle-associated epithelium';
    const q=ile||!secDetail?t:t+secDetail*(2.9*speck(t/54,g/42)+0.83*speck(t/11,g/8));
    const cw=ile?6.4:6.6,near=lwF0-abs(u+(floor(q/cw)+0.5)*cw-t)<16;
    colEpi(q,z,ile?23:21,px,cw,near?(ile?0.215:0.22):ile?0.035:0.09,ile?floor(t/186)+50:7,ile?0.6:0.55,0,near?(ile?0.082:0.033):0.15);
    if(ile&&z<1.7)oE+=0.3*det(px,0.5,2.5);
    return true}
  // The follicle is seldom quite in the middle of its dome.
  const R=mn(lwF0*0.73,(ile?260:229)+(seed>>>16&127)),v=g-(ile?376:mn(429,R+205))-(seed>>>24&127),off=ile&&i===2?0:(h2(i,start,1966)-0.5)*mn(170,1.1*(lwF0-R));
  // A few bundles of muscularis mucosae run past the last crypt and
  // taper among lymphocytes at the shoulder of the dome.
  const mm=ile?38:42;
  if(g>lwT-mm&&g<lwT&&edge<142&&abs(g-lwT+mm/2)<mm/2*sstep(142,8,edge)){
    gLab='Muscularis mucosae';smusL(t,g,px);return true}
  const f=R*lyO(t,g)-hyp(u-off,v),b=gutBorder(u,g,f);
  if(b< -24&&g>=lwT)return false;
  lwTon=2;lwRp=80;lwOff=off;
  const gc=(seed>>>25)%6?R*(0.27+0.27*h2(i,start,1956)):1e9;
  lymphWall(t,g,px,f,gc,R,u-off,v,b);
  if(px>=14&&b>0)gLab=ile?"Peyer's patch":f>0?'Lymphoid follicle':'Diffuse lymphoid tissue';
  else if(gLab==='Diffuse lymphoid tissue'&&g<lwT)gLab='Subepithelial dome';
  return true
}
