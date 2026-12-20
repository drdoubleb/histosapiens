// Myeloma casts. Select whole distal and collecting profiles in both kidneys.
// Keep the native basement membrane, then stretch the epithelium around
// an expanded lumen. Cracks and giant cell nuclei use physical distances.
function mmHasCast(i,j,t){
  return h2(i,j,4800)<(t>=0.9?0.37:0.24)
}
// Return the stain to renalCortex so the capillary rims remain continuous.
const mmProfile={e:0,h:0};
function mmCast(x,y,px,b,i,j){
  profileN(90,1,px);
  // Use the fitted center but remove the wall distortion for straight clefts.
  const id=hi(i,j,4801),q=h2(i,j,4802),d=det(px,2,7),
    axis=TAU*h2(i,j,4803),c=cos(axis),s=sin(axis),
    k=(90&15)*80,
    dx=x-sides[k+78]-vDx+profX,dy=y-sides[k+79]-vDy+profY,
    u=dx*c+dy*s,v=dy*c-dx*s;
  const mean=profMean,noise=speck(x*0.12,y*0.12),
    radius=mean*(0.665+0.113*q)+0.74*(profWall-mean),
    depth=mn(radius-profR+noise*0.84,b-6.1),lumen=aa(depth,px+0.78);
  // Flattened lining, with scant cytoplasm overlying the cast.
  const tilt=atan2(profY,profX),n=mx(6,Math.round(mean*0.336)),
    nuc=d?ringN(tilt,mean,b,3.85,n,1.47,3.5,px,1.85,0.52,id):0,
    wall=0.574+noise*0.112+0.24*line(abs(b-1.46),0.49,px+0.7);
  let E=mix(wall,0.031,lumen),H=(0.036+mix(0.079,nuc*sstep(1.25,2.08,b),d))*(1-lumen);
  let cast=0;
  if(lumen>0){
    // Wedge-shaped spaces split the dense protein into angular fragments.
    const jitter=h2(i,j,4809),grain=speck(x*0.42,y*0.42),
      v1=v-mean*(0.41*q-0.145),a=u+mean*0.54*(q-0.54)+0.32*abs(v1)-0.51*mx(0,v1-7),
      b1=v1+u*(0.18-0.65*h2(i,j,4804))+0.18*abs(u-3);
    let sep=abs(a+0.26*noise)-(0.52+0.034*abs(v1)+0.61*q);
    if(jitter>0.4){
      // Opposite clefts can meet the main crack at different levels.
      const cut=b1+0.49*noise+(a<0?mean*(0.38*jitter-0.17):0);
      sep=mn(sep,abs(cut)-mx(0.23,0.63+0.28*q-0.034*u))
    }else if(id&1)sep=mn(sep,mx(a,abs(b1)-0.66-0.046*abs(a)));
    if(id&4)sep=mn(sep,mx(-a-1.1,abs(v1+9.1+0.49*u)-0.86));
    const edge=depth-0.71-0.77*noise,crack=sep+0.23*grain,
      mass=aa(edge,px+0.42)*mix(0.84,aa(crack,px+0.42),d),
      rim=line(abs(mn(edge,crack)-1.02),0.86,px+0.53)*d;
    const tint=h2(i,j,4805),fragment=0.1*sstep(-0.5,0.5,b1)-0.13*sstep(-0.5,0.5,a),
      body=1.16+0.55*tint+0.19*noise+0.095*grain+0.31*rim+fragment;
    cast=mass*(0.88+0.12*tint);
    E=mix(E,body,mass);H=mix(H,0.053+0.148*q+0.067*rim,mass);
    if(mass>0.44)gLab='Myeloma · fractured cast';
    else if(depth>2&&crack<0)gLab='Myeloma · fracture cleft';
    // A foreign-body giant cell embraces one side of the broken cast.
    if(id>0x77ffffff&&mean>27.5&&jitter>0.31){
      const X=u-mean*0.298,Y=v+2.8*(q-0.5),z=X+0.018*Y*Y;
      const a1=11*(1-hyp(z/11,Y/16.4))+1.87*noise+0.7*grain;
      const cell=aa(mn(a1,depth),px+0.64);
      if(cell){
        let gn=0;
        if(d){
          for(let t=0;t<6;t++){
            if(t===5&&q<0.5||t===4&&q>0.81)break;
            const j0=t>>1,cy=(j0-1)*7.6+((t&1)?1.6:-1.6)+2.09*(h2(t,id,4806)-0.5),
              cx=(t&1?3.35:-3.35)-0.018*cy*cy+1.97*(h2(t,id,4807)-0.5);
            const turn=PI*h2(t,id,4808);
            gn+=nucl(X-cx,Y-cy,3.17,2.41,cos(turn),sin(turn),px,1.86,0.79)
          }
        }
        E=mix(E,0.65+0.167*noise+0.19*grain,cell);
        H=mix(H,0.091+mix(0.193,gn,d),cell);
        cast*=1-cell;
        if(cell>0.5)gLab='Myeloma · multinucleated giant cell'
      }
    }
  }
  if(stainMode==='lambda')oMarker=cast;
  mmProfile.e=E;mmProfile.h=H;return mmProfile
}

// Long sections in the medulla. Choose short stretches of a collecting
// duct and split the column into fragments across its local long axis.
function mmDuctCast(x,y,px,u,k,pk,dl,dr,open){
  const band=u/520+h2(k,pk,4811),i=floor(band),seed=hi(k,pk,4812);
  if(h2(i,seed,4813)>0.31)return;
  const along=520*(band-0.5-i),across=0.5*(dl-dr),q=h2(i,seed,4814);
  const end=49+116*q-abs(along+0.34*across)-0.04*across*across;
  if(end<-px)return;
  const stride=23+18*h2(i,seed,4815),j=Math.round(along/stride),
    angle=1.26*(h2(j,seed,4816)-0.5),rough=speck(x/8,y/8),
    crack=abs(along-j*stride+across*angle+0.63*rough)-1.28-0.052*across;
  const edge=mn(end,mn(dl,dr)-11+0.8*rough),
    mass=open*aa(edge,px+0.46)*mix(0.89,aa(crack,px+0.42),det(px,2,7));
  if(!mass)return;
  oE+=mass*(1.17+0.46*q+0.21*rough);
  oH+=mass*(0.08+0.09*q);
  if(stainMode==='lambda')oMarker=0.95*mass*detL(px,1.5,16);
  if(mass>0.44)gLab='Myeloma · collecting duct cast'
}
