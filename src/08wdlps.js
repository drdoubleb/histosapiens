// Atypical lipomatous tumor (well-differentiated liposarcoma) of the
// thigh. In this lipoma-like example, most of the volume is mature fat.
// The atypical cells are best sought along the broad fibrous septa.
const wdLabel='ALT · ';

// Return micrometres into a lobule. Save the local septal normal in
// vNx,vNy. A small vessel can follow the same curve as the septum.
function wdBands(u,v){
  const x=u+167*sin(v/656)+119*sin((u+v)/713)+21*sin((u-0.4*v)/108),
    y=0.78*v+164*sin(u/580)+76*cos((v-u)/493)+25*sin((u+v)/136);
  unitBorder(x,y,1440,0.94,13100,173,1);
  const width=13+137*vnoise(u/1032,v/1258,13101)**2+19*vnoise(u/175,v/264,13102);
  return vBS-width
}
// A single position and nuclear mask drive H&E, both immunostains and
// the two fluorescent probes. Nearby non-neoplastic nuclei are balanced.
function wdStudy(X,Y,a,b,i,j,px,tumor,nucleus){
  if(!nucleus)return;
  if(stainMode==='mdm2'||stainMode==='cdk4'){
    const mdm=stainMode==='mdm2',load=h2(i,j,mdm?13115:13116);
    if(tumor&&load>(mdm?0.36:0.11))oMarker=mx(oMarker,nucleus*((mdm?0.69:0.78)+(mdm?0.31:0.22)*h2(i,j,13117)));
    return
  }
  if(stainMode!=='mdm2-fish'||px>=2.4)return;
  const w=nucleus*det(px,0.44,2.4),angle=TAU*h2(i,j,13120),c=cos(angle),s=sin(angle),
    gx=a*c*0.57,gy=b*s*0.57;
  const arc=angle+0.94*(h2(i,j,13177)-0.5),
    green=wdSpot(X-gx,Y-gy,px)+wdSpot(X+0.47*a*cos(arc),Y+0.47*b*sin(arc),px);
  let red=0;
  if(tumor){
    // Most extra signals lie in one or two clusters with a few
    // isolated dots in the rest of the nucleus.
    const n=12+floor(15*h2(i,j,13121)),split=h2(i,j,13122);
    for(let k=0;k<n;k++){
      const h=hi(i,j,13123+k),r=sqrt((h&65535)/65536),t=TAU*(h>>>16)/65536,
        group=k<4?0:k<n*split?-1:1,spread=group?0.4:0.78,
        dx=X-a*(group*0.39*s+spread*r*cos(t)),dy=Y-b*(-group*0.39*c+spread*r*sin(t));
      red+=wdSpot(dx,dy,px)
    }
  }else{
    const t=angle+0.91*(h2(i,j,13178)-0.5);
    red=wdSpot(X+0.48*a*sin(t),Y-0.48*b*cos(t),px)+wdSpot(X-0.61*a*s,Y+0.61*b*c,px)
  }
  wdLight.red=mx(wdLight.red,w*red);
  wdLight.green=mx(wdLight.green,w*green)
}
const wdLight={red:0,green:0};
function wdSpot(x,y,px){
  const r=x*x+y*y;
  if(r>5)return 0;
  const q=r/(0.096+0.24*px*px);
  return (1.22*exp(-q)+0.148*exp(-0.17*q))/(1+0.65*px*px)
}
function wdFishColor(x,y){
  const r=wdLight.red,g=wdLight.green;
  wdLight.red=wdLight.green=0;
  // A blue DNA counterstain across the section. Keep the fat spaces
  // dark. The light from each probe adds to the counterstain.
  const grain=secDetail?secDetail*speck(x/2,y/2):0,
    h=(1-exp(-0.81*oH))*(0.93+0.21*grain),
    blue=4+177*h+5*oE;
  cR=mn(255,3+16*h+245*(1-exp(-2.3*r))+24*c01(g));
  cG=mn(255,4+34*h+244*(1-exp(-2.4*g))+49*c01(r));
  cB=mn(255,blue+31*c01(r)+64*c01(g))
}

// The collagen varies in cellularity. Determine which profiles fit at
// their centres so nuclei do not stop at a fat droplet or vessel wall.
function wdSpindle(u,v,dx,dy,i,j,px,w){
  const x=u-dx,y=v-dy,patch=vnoise(x/166,y/157,13105);
  if(h2(i,j,13106)>0.33+0.46*patch)return;
  const q=h2(i,j,13107),tumor=q<0.09+0.33*patch,
    fit=cellInr(i,j,16,0.76,13119),
    a=mn(fit+0.55,tumor?6+4.6*h2(i,j,13108):4.5+2.4*h2(i,j,13108)),
    b=mn(0.79*fit,tumor?3.25+2.11*h2(i,j,13109):1.37+0.92*h2(i,j,13109));
  if(fit<(tumor?4.8:3.1))return;
  if(dx*dx+dy*dy>(a+px+1)**2)return;
  if(wdBands(x,y)>-a-1||vB<a+6)return;
  const angle=atan2(vNx,-vNy)+(h2(i,j,13110)-0.5)*(tumor?2.2:1.13),
    c=cos(angle),s=sin(angle),X=dx*c+dy*s,Y=dy*c-dx*s,
    bend=h2(i,j,13161),fold=0.4*speck(u/3,v/3),
    U=tumor?X+0.51*sin(Y*0.7+bend*6)+fold:X,
    V=tumor?Y+0.027*(2*bend-1)*X*X+(0.24+0.8*bend)*sin(X*0.52+q*17)+fold:Y,
    h=nucl(U,V,a,b,1,0,px,tumor?2.13+0.87*h2(i,j,13111):1.7,tumor?0.29:0.43),
    mask=nM;
  oH+=h*w;
  if(mask>0.42)gLab=wdLabel+(tumor?'atypical stromal cell':'bland stromal cell');
  if(stainMode)wdStudy(X,Y,a,b,i,j,px,tumor,w*mask)
}
function wdSeptum(u,v,px,edge,axis,core){
  const w=det(px,1.1,6),fine=det(px,4,18),patch=vnoise(u/166,v/157,13105),
    caliber=7.6*sstep(0.44,0.76,vnoise(u/240,v/214,13112)),width=core-caliber;
  gLab=wdLabel+'fibrous septum';
  oE=0.459+0.17*vnoise(u/255,v/202,13103);
  if(fine){
    const p=axis+9*vnoise(u/64,v/66,13104)+1.55*speck(u/12,v/12);
    oE+=fine*(0.35*(vnoise(p/4.5,(u+v)/190,13113)-0.5)+0.23*(fibTex(u,v)-0.5)+0.095*speck(u/5,v/5))
  }
  const cells=(0.33+0.46*patch)*(0.47+0.53*sstep(3,31,-edge));
  oH=0.016+(1-w)*0.179*cells;
  if(stainMode==='mdm2'||stainMode==='cdk4')oMarker=(1-w)*cells*(stainMode==='mdm2'?0.05:0.067);
  if(caliber>0.6&&width<3+px&&px<19){
    const k=det(px,4,19)*sstep(0.6,2.1,caliber),lumen=aa(-width,px),rim=aa(2.5-width,px),
      h=nucl(voro(u,v,18,0.86,13114),width-1.16,5,1.04,1,0,px,1.8,0.24);
    oE=mix(oE,0.65-0.61*lumen,k*rim);
    oH+=w*k*h;
    voro(u,v,7.5,0.83,13118);
    oR+=k*lumen*mix(0.31,h2(vI,vJ,13176)<0.8?redFree(vDx,vDy,px,3.1,hi(vI,vJ,13118)):0,w);
    if(k*rim>0.5)gLab=wdLabel+'septal capillary'
  }
  if(w){
    voro2(u,v,16,0.76,13119);
    const dx=wDx,dy=wDy,i=wI,j=wJ,f=vF2;
    wdSpindle(u,v,vDx,vDy,vI,vJ,px,w);
    if(f<12+px)wdSpindle(u,v,dx,dy,i,j,px,w)
  }
}

// A rare multivacuolated lipoblast. Several droplets indent the same
// hyperchromatic nucleus. A pink rim separates the lipid spaces.
function wdLipoblast(dx,dy,i,j,px,r,d,fine){
  const angle=TAU*h2(i,j,13163),c=cos(angle),s=sin(angle),
    x=dx*c+dy*s,y=dy*c-dx*s,grain=speck(gX/4,gY/4),
    first=mn(hyp(x-0.396*r,1.04*(y+0.185*r))-0.439*r,hyp(x+0.082*r,y-0.586*r)-0.31*r),
    second=mn(hyp(x+0.61*r,y+0.12*r)-0.283*r,hyp(x+0.175*r,y+0.762*r)-0.353*r),
    gap=mx(1.18-d,mn(first,second)+0.39*grain),
    vac=aa(-gap,px),w=det(px,1.3,7),a=0.38*r,b=0.35*r,
    h=nucl(x+0.14*r,y,a,b,1,0,px,2.68,0.28),inset=aa(gap-0.69,px),
    nucleus=w*nM*inset;
  oE=mix(oE,mix(0.36+0.13*grain+0.28*line(d,1,px),0.029,vac),fine);
  oH=mix(oH,0.023+mix(0.095,h*inset,w),fine);
  gLab=wdLabel+'lipoblast';
  if(stainMode)wdStudy(x+0.14*r,y,a,b,i,j,px,true,nucleus)
}

function wdFat(u,v,px,limit){
  // Groups of small adipocytes are interspersed with much larger ones.
  // Round the last cells against both the lobular septa and the capsule.
  const fine=det(px,9,36),w=det(px,1.6,5);
  gLab=wdLabel+'adipocytes';
  oE=0.105+0.08*lowGrain(u,v)+0.046*(vnoise(u/324,v/286,13179)-0.5);oH=0.009;
  if(!fine)return;
  const x=u+6*sin(v/74)+3*cos((u+v)/44),y=v+5*sin(u/66);
  unitBorder(x,y,86,0.96,13151,21,1);
  const group=h2(vI,vJ,13152)<0.045+0.24*vnoise((x-vDx)/272,(y-vDy)/361,13180),
    outer=sMin(limit,vBS,17);
  if(group)unitBorder(x,y,36,0.95,13153,9,1);
  const i=vI,j=vJ,dx=vDx,dy=vDy,r=vF,
    bound=group?sMin(vBS,outer,9):outer,
    d=sMin(bound,(group?21:43)*(1+0.77*h2(i,j,13154))-r,group?7:14),
    grain=speck(u/5,v/5),rim=line(d-0.54,0.54,px),gap=aa(-d,px);
  if(!group&&h2(i,j,13162)<0.009&&d>0){
    const fit=cellInr(i,j,86,0.96,13151);
    // Test the fixed cell center in the warped grid, allowing for the
    // displacement so the decision stays the same across the profile.
    if(fit>21&&wdBands(x-dx,y-dy)>48){wdLipoblast(dx,dy,i,j,px,mn(33,fit),d,fine);return}
  }
  let h=0;
  if(w&&d>0&&d<5+px&&r>6&&h2(i,j,13181)<(group?0.46:0.83)){
    const angle=h2(i,j,13155)*TAU,along=wrapA(atan2(dy,dx)-angle)*r;
    if(abs(along)<9)h=nucl(along,d-2.13,5.24,1.53,1,0,px,1.83,0.31)
  }
  oH=mix(oH,0.024*gap+0.006*rim+mix(0.006,h,w),fine);
  oE=mix(oE,0.026+0.005*grain+gap*(0.377+0.147*grain)+0.79*rim,fine)
}
function wdMass(x,y,px,d,o){
  const u=x-145000,v=y-1080000,depth=-1000*d;
  let inner=1000;
  if(depth<520){
    // Bend and compress residual fascicles at the pushing border.
    // Displacement and its slope vanish at the outer limit of the mass.
    const band=104+131*vnoise(u/1620,v/1780,13172)+28*sin(v/336),
      dist=depth-band;
    if(dist<0){
      const gradient=(sdf(o.sh,(x-8)/1000,y/1000)-sdf(o.sh,(x+8)/1000,y/1000))/0.016,
        shift=gradient*0.34*depth*depth/band;
      muscle(x+shift,y,px,sin(-10*BDG),cos(-10*BDG));
      gLab=wdLabel+'compressed muscle';return
    }
    const ripple=px<112?17*det(px,28,112)*speck(u/112,v/112):0;
    inner=dist-56-79*vnoise(u/823,v/593,13173)-ripple;
    if(inner<0){
      gLab=wdLabel+'fibrous rim';
      fibroP(x,y,px,0.66,o.sh,depth);return
    }
  }
  const edge=wdBands(u,v),axis=vBS,core=vB;
  if(edge<0)wdSeptum(u,v,px,edge,axis,core);
  else wdFat(u,v,px,mn(inner,edge));
  if(px>8&&abs(edge)<px){
    // Keep a subpixel septum visible without a serrated boundary.
    const k=det(px,8,28),m=aa(-edge,px);
    oE=mix(0.105+0.44*m,oE,k);
    oH=mix(0.008+0.075*m,oH,k);
    if(immuneStain&&stainMode!=='muc4')oMarker=mix(0.023*m,oMarker,k)
  }
}
