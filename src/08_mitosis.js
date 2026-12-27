// Condensed chromosomes of a dividing cell, shared by the tumors and the
// regenerating crypts. (u,v) is the offset from the middle of the figure, r the
// half-length of its plate (both µm) and z its own number between 0 and 1, which
// sets the phase, bend, thickness and teeth. Most plates lie edge-on. Some show
// their face as a ring, some are still gathering and few are parting, as in
// sections. The body stays whole. Arms of chromosomes stand out from its edge,
// uneven in length and spacing, distinct in some figures and slight in others.
// Web pictures often blur them away, but they show in a sharp section.
// With three poles the plate is a Y, or three groups part. No arm reaches farther
// than 1.2r. room is the distance from here to the border of the cell, or to a
// lumen or vessel that cuts into it, and the chromosomes stay inside. Like nucl,
// this returns the stain and leaves its coverage in nM. mitClear is what remains of
// the cytoplasm's color in the paler zone around the chromosomes. mitNear holds
// for the whole figure with its spindle, which the label names.
let mitClear=1,mitPhase=0,mitNear=false;
// A mitosis is drawn whole or not at all, so what decides it is asked at the
// middle of the cell. Drawing the site there from afar leaves its clearance in
// mitRoom, whatever sets it. The stain is then put back. A site that uses this
// names itself in mitSite and its shape in mitO.
let mitSite=null,mitO=null,mitRoom=0,mitKey=0,mitIn=null,mitFits=false;
function mitosisRoom(x,y){
  const h=oH,e=oE,r=oR,c=oY,k=oK,m=oMarker,lab=gLab,org=gOrg;
  mitRoom=-1;
  mitSite(x,y,29,sdf(mitO.sh,x/1000,y/1000),mitO);
  oH=h;oE=e;oR=r;oY=c;oK=k;oMarker=m;gLab=lab;gOrg=org;
  return mitRoom
}
// Is there room for a whole figure around (x,y)? A slit may be narrower than the
// clearance suggests, so ask at six places around the middle, too. key is the
// cell's own number.
function mitosisFits(x,y,key,need){
  if(mitKey===key&&mitIn===mitO)return mitFits;
  let fits=mitosisRoom(x,y)>need;
  for(let n=0;fits&&n<6;n++)
    fits=mitosisRoom(x+0.8*need*cos(n*PI/3),y+0.8*need*sin(n*PI/3))>0.15*need;
  mitKey=key;mitIn=mitO;
  return mitFits=fits
}
// A bar with blunt, rounded ends. l is its half-width and h its half-length.
function mitBar(u,v,l,h){
  const c=0.88*mn(l,h),a=abs(u)-l+c,b=abs(v)-h+c;
  return c-hyp(mx(a,0),mx(b,0))-mn(mx(a,b),0)
}
// Teeth on an edge. t is the distance outside the body, s the place along the
// edge, up to end on both sides, and top the length of the longest tooth. p is
// their spacing (all µm). Around a ring, n is the number of places, and the arms
// are less even. The result is the depth inside the nearest tooth.
function mitTeeth(t,s,end,p,top,key,n){
  let d=-9;
  s/=p;
  for(let k=floor(s)-1,e=k+2;k<=e;k++){
    const h=hi(n?(k%n+n)%n:k,key,9916),a=(h&1023)/1023,b=(h>>>10&1023)/1023,g=(h>>>20&1023)/1023,
      c=k+0.5+(n?0.95:0.7)*(g-0.5);
    if(a<(n?0.37:0.24)||!n&&abs(c)*p>end)continue;
    d=mx(d,p*(n?0.24+0.26*b:0.27+0.17*b)-hyp((s-c)*p-0.6*(b-0.5)*mx(0,t),mx(0,t-top*(a-0.2)*(a-0.2)*1.56)))
  }
  return d
}
// The unevenness of a ring or clump in the direction of (u,v), with more lobes for
// a larger f. It stays the same from the middle outward, so that no fragment
// comes loose.
function mitSide(u,v,f,m){const s=f/(hyp(u,v)+1e-6);return speck(u*s+m,v*s+3.1)}
function mitosis(u,v,r,z,px,poles=2,room=99){
  const key=floor(z*1048573),f=h2(key,1,9917),g=h2(key,2,9917),k=h2(key,3,9917)-0.5,
    q=h2(key,4,9917),m=key&127,p=mn(1.5,0.74+0.112*r),
    lump=speck(u/2.2+m,v/2.2+3.1),fine=px<1.1?det(px,0.35,1.1)*speck(u/0.83+m,v/0.83+7.7):0,
    // One figure in six is a little out of focus and harder to call.
    blur=h2(key,11,9917)<0.16?0.24+0.3*q:0,
    // A third of the figures have distinct teeth and the rest slight ones.
    top=mn(1.3,0.24*r)*(q<0.34?0.78+0.7*q:0.16+0.5*q)*det(px,0.45,1.5)*(blur?0.7:1);
  let d=-99,hole=0,pale=0.1;
  if(poles>2){
    mitPhase=f<0.62?5:6;
    for(let j=0;j<3;j++){
      const e=h2(key,5+j,9917),w=h2(key,8+j,9917),a=TAU*j/3+(mitPhase>5?0.3:0.5)*(e-0.5)+0.2*k,c=cos(a),b=sin(a),
        x=u*c+v*b,y=v*c-u*b;
      if(mitPhase===5){
        // One of three arms that meet.
        const l=r*(0.8+0.28*w),t=y-0.55*(e-0.5)*x*x/r,
          D=mitBar(t,x-0.42*l,r*(0.165+0.05*e+0.05*x/r),0.58*l)+0.24*lump;
        d=sMax(d,sMax(D,mitTeeth(-D,x-0.42*l,0.5*l,p,top,key+2*j+(t<0?1:0),0),0.55),0.9)
      }else{
        // One of three groups that face the poles.
        const l=r*(0.38+0.12*w),t=x-r*(0.66+0.09*w)+0.36*y*y/r,
          D=mitBar(t,y,r*(0.16+0.05*e),l)+0.24*lump;
        d=mx(d,t<0?sMax(D,mitTeeth(-D,y,0.6*l,p,0.8*top+0.1,key+2*j,0),0.55):D)
      }
    }
  }else if(f<0.57){
    // The plate from its side, slightly bent and often thicker at one end. A
    // few are tilted and look broader.
    mitPhase=1;
    const x=u-(0.52*k*v*v/r+0.34*speck(v/3.3+m,0.5)),h=r*(0.87+0.13*q);
    d=mitBar(x,v,mx(0.86,r*(g>0.87?0.46:0.225+0.13*g))*(1+0.55*k*v/r),h)+0.29*lump;
    d=sMax(d,mitTeeth(-d,v,0.88*h,p,top,key+(x<0?1:0),0),0.55)
  }else if(f<0.71){
    // The plate from a pole, a ring or disc with a paler center. Its arms are
    // long on one stretch of the rim and short on the next.
    mitPhase=2;
    const R=(0.73+0.07*g)*r,o=hyp(u*(1+0.24*g),v+0.2*k*u),n=Math.round(TAU*R/(1.04*p)),
      side=mitSide(u,v,R/2.2,m);
    d=R-o+0.38*side+0.55*mitSide(u,v,0.8,m+23);
    d=sMax(d,mitTeeth(-d,(atan2(v,u)/TAU+0.5)*n*p,0,p,(1.5*top+0.3)*c01(0.5+1.5*mitSide(u,v,1.1,m+57)),key,n),0.55);
    hole=(g<0.7?1:0.45)*sstep(0.45,-0.55,o-r*(0.26+0.13*q)-0.45*side+0.4*fine);
    pale=0.13
  }else if(f<0.94){
    // Still gathering, a lobed clump with paler places between chromosomes.
    mitPhase=3;
    const R=(0.66+0.08*g)*r,o=hyp(u*(1+0.36*g),v+0.4*k*u),n=Math.round(TAU*R/(1.2*p));
    d=R-o+1.05*mitSide(u,v,R/2.2,m);
    d=sMax(d,mitTeeth(-d,(atan2(v,u)/TAU+0.5)*n*p,0,p,0.8*top+0.13,key,n),0.55);
    pale=0.44
  }else{
    // Two equal plates part. Their ends and arms trail toward the equator, and
    // the side that faces a pole is smooth.
    mitPhase=4;
    for(let e=-1;e<2;e+=2){
      const x=e*u-r*(0.66+0.07*g)+(0.13+0.13*q)*v*v/r-0.25*e*k*v,
        D=mitBar(x,v,mx(0.8,r*(0.18+0.04*g)),0.66*r)+0.26*lump;
      d=mx(d,x<0?sMax(D,mitTeeth(-D,v,0.57*r,p,1.1*top+0.16,key+e+1,0),0.55):D)
    }
  }
  d=sMin(d,mn(1.2*r-hyp(u,v),room-0.45),0.5)+0.17*fine;
  nM=aa(d,mx(px,0.22+blur))*(1-hole);
  mitNear=nM>0.35||hyp(u,v)<0.8*r;
  mitClear=1-(blur?0.05:0.08+0.3*q)*sstep(-3,0,d)*(1-nM)*(1-0.8*hole);
  return nM&&nM*(2.62-0.9*blur+0.95*sstep(0,0.75,d)+0.42*speck(1.6*u+m,1.6*v))*
    (1-pale*sstep(0.1,0.8,d)*sstep(0.34,0.02,abs(speck(0.68*u+0.31*v+m,0.68*v-0.31*u)+0.3*fine)))
}
