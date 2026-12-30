// ===== tissues that first appear in the sagittal section: spine and cord, pituitary, eye, tongue, teeth, breast, penis, and others =====
// The matrix grades from dense wavy lamellae through the fibrocartilage of
// the inner annulus into the pale hydrated nucleus. One set of cell sites
// crosses all three. The spindle cells round up and acquire lacunae inward.
// s and n in µm along and across the fibres, edge in mm to the disc margin.
function discMatrix(s,n,px,inner,pulp,edge,bands){
  const fib=1-pulp;
  let E=mix(0.67-0.14*inner,0.2,pulp),H=mix(0.055+0.085*inner,0.17,pulp);
  if(fib>0&&px<205){
    const w=n+55*(vnoise(s/540,n/520,431)-0.5)+12*(vnoise(s/105,n/130,432)-0.5);
    E+=fib*bands*(0.125-0.065*inner)*sin(w/65)*det(px,35,205);
    if(px<16)E+=fib*det(px,3,16)*(0.24*(vnoise(s/50,w/6,433)-0.5)+0.16*(vnoise(s/11,w/4,430)-0.5))
  }
  if(pulp>0)E+=pulp*0.09*(vnoise(s/300,n/300,434)-0.5);
  if(px<12&&edge>0.011){
    voro(s,n,43,0.72,435);
    if(vF<11&&h2(vI,vJ,436)<0.47-0.32*pulp){
      const w=det(px,2,12)*sstep(0.011,0.037,edge),r=inner*(1-pulp*0.14),
        q=hyp(vDx/8,vDy/(3+4*r)),lac=aa((1-q)*(3+4*r),px)*w*r;
      E=mix(E,0.08,lac)+0.31*aa((0.7-q)*6,px)*lac;
      H=mix(H,0.025,lac)+w*nucl(vDx,vDy,4.7-1.85*r,1.35+1.2*r,1,0,px,1.9,0.24)
    }
  }
  // Match the mean light through the lamellae and lacunae as they fade.
  const far=1-detL(px,0.7,16);
  oE+=E-mix(0.045,0.011,pulp)*far;oH+=H+0.003*(1-inner)*far;
}
function intervertebral(b,A,t,h,px){ // mm from the posterior ligament, disc depth, fraction down the disc, its height
  const u=b/A-0.47,v=t-0.5,r=hyp(u/0.27,v/0.43),inner=sstep(1.64,1.03,r),pulp=sstep(1.17,0.82,r);
  gLab=pulp>0.5?'Nucleus pulposus':'Annulus fibrosus';
  // Lamellae bow out midway between the endplates, more in the inner annulus.
  const n=b-2.8*u*t*(1-t)*h*(1-1.6*abs(u));
  discMatrix(t*h*1000,n*1000,px,inner,pulp,mn(mn(b,A-b),mn(t,1-t)*h),1)
}
// The pubic bones with their hyaline caps lie to either side of this
// midline cut. It passes through the disc and its reinforcing ligaments.
function pubicJoint(x,y,px,d,o){
  const X=x/1000+71,Y=y/1000-885,s=Y*cos(0.2)-X*sin(0.2),n=X*cos(0.2)+Y*sin(0.2),
    r=hyp(s/10.5,(n-0.35)/4.8);
  if(r<1){
    gLab='Fibrocartilaginous disc';
    discMatrix(s*1000,n*1000,px,0.55+0.45*sstep(1,0.4,r),0,(1-r)*4.8,0);return
  }
  gLab=s<-9?'Superior pubic ligament':s>8?'Inferior pubic ligament':n<0?'Anterior pubic ligament':'Posterior pubic ligament';
  fibroP(x,y,px,0.82,o.sh,-d*1000)
}
// A shrunken fibre has drawn in from its place by muSlim um. Its nucleus lies along the new surface, clear of the corners.
let muSlim=0;
const muNuc=new Float64Array(6*32).fill(NaN);
function slimNucleus(x,y,i,j,slim,ang){
  const k=6*((i&7)+((j&3)<<3)),F=muNuc;
  if(F[k]!==i||F[k+1]!==j){
    const at=(u,v)=>{voroB(u,v,52,0.8,477);return vI===i&&vJ===j?vB-slim:-1},a=x-vDx,b=y-vDy,c=cos(ang),s=sin(ang);
    let r=30,u=0,v=0,nx=1,ny=0;
    while(r>0&&at(a+r*c,b+r*s)<2.6)r-=0.5;
    u=a+r*c;v=b+r*s;
    for(let n=0;n<6;n++){
      const e=at(u,v),p=at(u+0.2,v)-e,q=at(u,v+0.2)-e,h=hyp(p,q)||1;nx=p/h;ny=q/h;
      u+=(2.6-e)*nx;v+=(2.6-e)*ny;
      const l=at(u-3.4*ny,v+3.4*nx),m=at(u+3.4*ny,v-3.4*nx),z=l<1.7&&l<m?1:m<1.7?-1:0;   // a corner near one end
      if(!z)break;
      u+=1.6*z*ny;v-=1.6*z*nx
    }
    F[k]=i;F[k+1]=j;F[k+2]=u;F[k+3]=v;F[k+4]=nx;F[k+5]=ny
  }
  const u=x-F[k+2],v=y-F[k+3],n=u*F[k+4]+v*F[k+5],t=v*F[k+4]-u*F[k+5];
  return (1-hyp(n/1.5,t/3.2))*1.5
}
function muscleX(x,y,px){ // skeletal muscle cut across
  gLab='Skeletal muscle (cross-section)';let E=0.98,H=0.045;
  if(px<25){const d=det(px,5,25);voroB(x,y,52,0.8,477);E=mix(E,0.18,line(vB,0.9,px)*d)*(1+0.07*(h2(vI,vJ,478)-0.5)*d);
    if(px<6){const ang=h2(vI,vJ,479)*TAU,da=abs(wrapA(atan2(vDy,vDx)-ang));
      H=mix(H,1.8*aa(muSlim?slimNucleus(x,y,vI,vJ,muSlim,ang):(1-hyp((vB-2.6)/1.5,da*vF/3.2))*1.5,px),det(px,2.5,6))}}
  oE+=E;oH+=H;
}
function canalSlope(x,y,n,o){const X=x/1000,Y=y/1000;curveAt(o.cv,X+0.5,Y);sgX=(cvN-n)*2;curveAt(o.cv,X,Y+0.5);sgY=(cvN-n)*2}   // how the distance from the axis of the canal grows with x and y
function canal(x,y,px,s,n,o,cw){
  const an=abs(n);gOrg='Spinal canal';
  const rc=o.cordR(s),ft=1.1*sstep(3,17,s),dt=0.1+0.3*sstep(0,8,s);   // at the foramen magnum the dura lies on the bone, as it does in the skull; the epidural fat begins below
  if(n>0&&s<1.3&&an>rc){csf(x,y,px);return}   // behind, the rim of the foramen magnum lies a little lower than in front
  // The dural sac narrows to a point at S2. Below the cord the filum terminale runs down its middle and on beyond its tip, in the epidural fat.
  const sac=(cw-ft)*sstep(o.sDura+1,o.sDura-26,s),fil=0.23*sstep(o.sConus-3,o.sConus-0.8,s);
  if(an>sac&&an>=fil){gLab='Epidural fat';fat(x,y,px);return}
  if(an>sac-dt&&an>=fil){gLab='Dura mater';fibro(x,y,px,0.85,451);return}
  // The arachnoid: distance along it (S, um) continues that of the skull, which runs down the front of the canal and up the back.
  const z=1000*(sac-dt-an),S=n<0?1000*s+o.arF:o.arB-1000*s;
  if(an>=fil&&z<30){const f=arachnoidSheet(x,y,px,S,z,0,0,0,1,0);gOrg='Spinal canal';if(f)return}
  if(an<rc){gOrg='Spinal cord';
    const w=mix(30,50,sstep(0.1,6,s)),q=1000*(rc-an);   // the pia, which thickens from the brainstem down
    if(q<w+PIR){let nx=0,ny=1;
      if(px<5.5){const t=o.cordR(s+0.5)-o.cordR(s-0.5),k=n<0?1:-1;canalSlope(x,y,n,o);nx=k*sgX-t*sgY;ny=k*sgY+t*sgX}   // (at the conus the surface slopes in)
      if(piaSheet(x,y,px,q,w,nx,ny))return}
    if((q<w+10||an<0.076)&&px<CELL_PX)cellEdge=true;
    // The canal closes just before the end of the conus. Its ependyma
    // continues around the tip, matching the transverse section.
    if(an<0.066){
      const dc=hyp(an,mx(0,s-o.sConus+1.6));
      if(dc<0.05){gLab='Central canal';return}
      if(dc<0.066){const e=mx(0,s-o.sConus+1.6);ependymaEnd(px,1000*dc-50,1000*n,1000*(s-e-o.sConus+1.6),1000*e);return}}
    // Motor neurons are identified in the ventral horn on the transverse slide.
    if(an<rc*(0.15+0.21*sstep(36,0,s)+0.3*sstep(o.sConus-78,o.sConus-23,s))){cortexG(x,y,px,1200);if(gLab==='Cerebral cortex')gLab='Grey matter';else if(gLab==='Pyramidal neuron')gLab='Neuron';return}
    whiteM(x,y,px);gLab='White matter (funiculus)';return}
  if(an<fil){gLab='Filum terminale';fibro(x,y,px,0.8,454);return}
  if(s>o.sConus-28&&an>0.32){
    // Bundles fan out alongside the conus, then leave the plane at
    // different levels. Their width and meander vary independently.
    const side=n>0?1:-1;
    const u=(an-0.32)/0.74+sstep(0.32,1.9,an)*(0.45*sin(0.79*n+s/10)+0.55*(vnoise(n/2,s/13,457)-0.5));
    const i=floor(u),j=(i+1)*side,centre=i+0.5+0.19*(h2(j,1,454)-0.5)+0.24*(vnoise(s/17,j,453)-0.5);
    const start=o.sConus-28+10*h2(j,2,454);
    const end=mix(o.sConus+28,o.sDura-4,c01(1-(i+h2(j,5,455))/9));
    const r=(0.17+0.11*h2(j,3,454))*sstep(start,start+8,s)*sstep(end,end-10,s);
    if(abs(u-centre)<r){gOrg='Cauda equina';gLab='Nerve root';
      if(r-abs(u-centre)<0.021){gLab='Root sheath';oE+=0.62;oH+=0.14;return}
      axons(s*1000,(u-centre)*740,px);return}}
  const reach=n<0?ARF:ARB;
  if(z<30+reach){
    let nx=0,ny=1;
    if(px<6){const k=n<0?1:-1;canalSlope(x,y,n,o);nx=sgX*k;ny=sgY*k}
    const f=arachnoidSheet(x,y,px,S,z,0,reach,nx,ny,-0.31);gOrg='Spinal canal';if(f)return}
  csf(x,y,px);
}
function spLerp(T,iv,s,key){ // a per-vertebra quantity read smoothly along the column: interpolated between the centres of neighbouring vertebrae
  const v=T.v[iv],j=s<v.sc?iv-1:iv+1;if(j<0||j>=T.v.length)return v[key];const u=T.v[j];return mix(v[key],u[key],(s-v.sc)/(u.sc-v.sc));
}
// The coccyx: four small segments fused into one tapering bone with a rounded tip, wrapped in the ligaments that run down to it from the sacrum.
// sl: mm along it; hv: its length; n: mm behind the axis of the canal; cw: what is left of the canal's half-width.
function coccyx(x,y,px,sl,hv,n,cw){
  const t=sl/hv;let hw=mix(6.2,1.5,Math.pow(t,0.8)),jn=0;
  for(let k=0;k<3;k++){const u=(t-(k===0?0.34:k===1?0.6:0.82))*hv;hw*=1-0.14*exp(-u*u/1.7);if(abs(u)<0.3)jn=1}   // a slight waist, and a remnant of the disc, where two segments met
  const nc=-(cw+0.8+hw),rc=mn(1.5,hw),qx=abs(sl-hv/2)-(hv/2-rc),qy=abs(n-nc)-(hw-rc),dd=rc-hyp(mx(qx,0),mx(qy,0))-mn(mx(qx,qy),0);
  if(dd>0){gOrg='Coccyx vertebral body';if(jn&&dd>0.5){cartilage(x,y,px,300);gLab='Fused disc remnant';return}bone(x,y,px,dd,0.5,0.7);return}
  const back=n>nc,W=back?1.2+(9+2*cw)*Math.pow(1-c01(sl/12),1.3):mix(1.6,1.2,sstep(0,6,sl));   // behind, the ligaments of the sacrum run on and thin out; in front they are thin throughout
  if((sl<rc?abs(n-nc)-hw:-dd)<W){gOrg='Vertebral column';gLab=back?'Posterior sacrococcygeal ligament':'Anterior sacrococcygeal ligament';fibro(x,y,px,0.78,447);return}
  return false;
}
// Depth where two faces at distances a and b meet in a rounded corner.
function spineCorner(a,b,r){
  const u=r-a,v=r-b;
  return r-hyp(mx(u,0),mx(v,0))-mn(mx(u,v),0)
}
// A thin bony plate remains between the hyaline endplate and the marrow.
// The cartilage thins to nothing at the peripheral ring of cortical bone.
function vertebralBone(x,y,px,dep,b,A,plate){
  const cap=plate?0.58*sstep(1.8,3.6,mn(b,A-b)):0;
  if(dep<cap){
    // Sample parallel to the plate. Keep a lacuna, including a pair, only
    // if the site has room on both sides of it in the thinning cartilage.
    const u=1000*(plate+dep),v=1000*b;
    if(px<30&&mn(dep,cap-dep)<0.04){
      voro(u,v,36,0.85,58);
      const centre=dep-vDx/1000,at=b-vDy/1000;
      if(centre<0.017||centre>0.58*sstep(1.8,3.6,mn(at,A-at))-0.017){
        oH+=0.46;oE+=0.2;gLab='Cartilaginous endplate';return
      }
    }
    cartilage(u,v,px,300);gLab='Cartilaginous endplate';
    const far=1-detL(px,0.7,16);oH-=0.021*far;oE-=0.026*far;return
  }
  // Dense subendplate bands in the adult osteopetrosis example.
  const band=boneMode>0&&plate?0.44*sstep(5.7,1.6,dep)*sstep(0,2.8,mn(b,A-b)-dep):0;
  bone(x,y,px,dep-0.8*cap,0.7,0.92,1+band)
}
function spineFront(x,y,px,T,iv,sl,b){
  const v=T.v[iv],next=T.v[iv+1],hv=v.h,t=mx(0,(sl-hv)/v.hd),joint=v.name==='S5',
    A=mix(v.A,next.A,v.fused&&!joint?sstep(0,hv+v.hd,sl):t);
  gOrg='Vertebral column';
  if(b<0||b>=A){
    if(b>=A+1.6)return false;
    gLab=joint?(b<0?'Posterior sacrococcygeal ligament':'Anterior sacrococcygeal ligament'):
      b<0?'Posterior longitudinal ligament':'Anterior longitudinal ligament';
    fibroL((v.s0+sl)*1000,(b<0?b:b-A)*1000,px,0.82);return
  }
  const rim=mn(b,A-b);
  if(!v.fused){
    if(sl>=hv){gOrg=v.disc;intervertebral(b,A,t,v.hd,px);return}
    const face=mn(sl,hv-sl),dep=iv===1?-axisBone(sl,b,hv,A):spineCorner(face,rim,2.5);
    if(dep>0){
      gOrg=v.name+' vertebral body';
      const plate=face<rim?(sl<hv/2?(iv===1?0:v.s0):v.s0+hv):0;
      vertebralBone(x,y,px,dep,b,A,plate);return
    }
  }else{
    // Continuous sacral cortex and trabeculae bridge S1 to S5. At each
    // transverse ridge only a short, tapering trace of the disc remains.
    if(joint&&sl>=hv){
      gOrg='Sacrococcygeal joint';gLab='Fibrocartilaginous disc';
      discMatrix(b*1000,(sl-hv)*1000,px,0.9,0,mn(rim,mn(t,1-t)*v.hd),0);return
    }
    const top=v.name==='S1',face=top?sl:joint?hv-sl:1e3,
      dep=spineCorner(face,rim,2.5);
    if(dep>0){
      gOrg=v.name+' vertebral body';
      if(!joint&&t>0){
        // Leave a fine bony rim between the remnant and the marrow.
        const q=abs(b-A/2)/A,gap=hyp((t-0.5)*v.hd,A*mx(0,q-0.30))-0.22+0.15*sstep(0.05,0.30,q);
        if(gap<0){gLab='Fused disc remnant';discMatrix(b*1000,sl*1000,px,1,0,-gap,0);return}
        if(gap<0.18){bone(x,y,px,0.58+gap,0.7,0.92);return}
      }
      vertebralBone(x,y,px,dep,b,A,top&&face<rim?v.s0:0);return
    }
  }
  gLab=b<A/2?'Posterior longitudinal ligament':'Anterior longitudinal ligament';
  fibroL((v.s0+sl)*1000,(b<A/2?b:b-A)*1000,px,0.8)
}
// The fused laminae form the roof of the sacral canal down to the
// hiatus. The four low eminences behind it make one median crest.
function sacralArch(x,y,px,T,iv,s,p){
  const v=T.v[iv],start=s-v.s0,u=start/(v.h+v.hd),span=T.cs0-s,
    first=v.name==='S1',last=v.name==='S4';
  const ridge=8.5-2.8*sstep(0,1,abs(u-0.55)/0.42),
    face=first?start-2:last?v.h-start-2:v.sp?100:-1,
    edge=4.5+ridge*sstep(0,9,face),
    dep=spineCorner(face,mn(p,edge-p),2);
  if(dep>0){
    gOrg=p<4.5?v.name+' lamina':'Median sacral crest';bone(x,y,px,dep,0.65,0.85);return
  }
  // Continue the posterior surface from the L5 tip onto the sacrum
  // and over the hiatus into the posterior sacrococcygeal ligament.
  const reach=14.3-4.9*sstep(32,1,span)+(first?17.5*sstep(17,-7,start):0);
  if(p>=reach)return false;
  gOrg='Vertebral column';
  if(first&&face<0&&p<4.5){gLab='Ligamentum flavum';fibroL(s*1000,p*1000,px,0.72);oY+=0.08;return}
  if(first&&start<9&&p>edge&&p<reach-1.3){gLab='Interspinous ligament';fibro(x,y,px,0.7,445);return}
  gLab=span<23?'Posterior sacrococcygeal ligament':'Thoracolumbar fascia';
  fibroL(s*1000,p*1000,px,0.78)
}
function spineBack(x,y,px,T,iv,s,p){
  const v=T.v[iv],sl=s-v.s0;
  if(v.fused)return sacralArch(x,y,px,T,iv,s,p);
  const q=p-4.5,env=v.name==='L5'?8.5+17.5*sstep(17,-7,sl-v.h-v.hd):spLerp(T,iv,s,'spMax')*sstep(T.c1,T.c1+16,s);
  if(q>=env+1.3)return false;
  // Join the spinous process to its lamina, with a continuous cortical
  // shell and marrow at the root. The thoracic tips hang over the next level.
  let dep=spineCorner(mn(sl-v.h*0.12,v.h*0.9-sl),mn(p,-q),1.3),process=null;
  for(let k=iv;k>=iv-1&&k>0;k--){
    const c=T.v[k];if(q>c.sp||q< -3.5)continue;
    const h=c.st*0.5*(1-0.3*mx(q,0)/c.sp),tip=mn(3,h*0.92),
      ds=h-abs(s-c.s0-c.h*0.55-q*c.sl),
      proc=mn(q+3,spineCorner(ds,c.sp-q,tip)),
      smooth=mx(0,1-abs(dep-proc)/1.7);
    if(proc>dep)process=c;
    dep=mx(dep,proc)+0.425*smooth*smooth
  }
  if(dep>0){gOrg=process?process.name+' spinous process':v.name+' lamina';bone(x,y,px,dep,0.65,0.85);return}
  gOrg='Vertebral column';
  if(q<0){gLab='Ligamentum flavum';fibroL(s*1000,p*1000,px,0.72);oY+=0.08;return}
  const nuchal=iv<6||(iv===6&&sl<v.h*0.55+q*v.sl);
  if(q>=env||nuchal){
    gLab=nuchal?'Nuchal ligament':'Supraspinous ligament';fibroL(s*1000,q*1000,px,0.85);return
  }
  gLab='Interspinous ligament';fibro(x,y,px,0.7,445)
}
function spine(x,y,px,d,o){
  if(!curveAt(o.cv,x/1000,y/1000))return false;
  const s=cvS,n=cvN,T=o.tab;
  if(s<=0.02||s>=o.cv.L-0.02)return false;
  // The half-millimetre bin can straddle an endplate. Resolve that last
  // fraction before computing the relative height through the disc.
  let iv=T.idx[(s*2)|0];if(iv+1<T.v.length&&s>=T.v[iv+1].s0)iv++;
  const v=T.v[iv],cw=spLerp(T,iv,s,'cw')*sstep(T.cs0+5,T.cs0-16,s);
  if(abs(n)<cw){canal(x,y,px,s,n,o,cw);return}
  const sl=s-v.s0;
  if(iv===T.v.length-1)return coccyx(x,y,px,sl,v.h,n,cw);
  if(iv===0)return n<0?atlasFront(x,y,px,sl,-n-cw,v.h,T.v[1]):atlasBack(x,y,px,sl,n-cw,v.h);
  return n<0?spineFront(x,y,px,T,iv,sl,-n-cw-0.8):spineBack(x,y,px,T,iv,s,n-cw)
}
// The level of the atlas, which has no body. In front of the canal the dens of C2 stands up from the body below, held against the anterior arch of the
// atlas by the transverse ligament; behind the canal lies the posterior arch, with membranes above and below it in place of ligamenta flava.
// The axis in the midline: its body with the dens standing on it, one bone, the dens a little waisted above shoulders that slope into the body.
// sl: mm below the top of the body of C2 (negative up the dens); b: mm in front of the lining of the canal; hv, A: the height and depth of the body.
function axisBone(sl,b,hv,A){
  const qx=abs(sl-hv/2)-(hv/2-2.5),qy=abs(b-A/2)-(A/2-2.5),body=hyp(mx(qx,0),mx(qy,0))+mn(mx(qx,qy),0)-2.5;
  const u=(sl+0.5)/1.6,dens=hyp(b-6.5,sl-mx(-7.7,mn(6,sl)))-(5-0.45*exp(-u*u)),h=c01(0.5+0.5*(dens-body)/2.6);
  return mix(dens,body,h)-2.6*h*(1-h);
}
function archBone(sl,b){   // the anterior arch of the atlas, cut across
  const qx=abs(sl-10.5)-2.4,qy=abs(b-14.9)-0.4;
  return hyp(mx(qx,0),mx(qy,0))+mn(mx(qx,qy),0)-2.2
}
// The lower end of the clivus, and what joins it to the dens and the atlas. The skull above goes by the outline of the cranial cavity and the spine
// below by the axis of the canal. Here the bone has an outline of its own (o.tip), which tapers to the basion, and the lining of the cavity runs on in
// one line (o.lin: the face of the dura) into that of the canal. Between y 146 and 148.5 mm both ease over from the skull's.
// The band of dura on the clivus keeps its thickness. From below, the tectorial membrane takes up more and more of it.
function basion(x,y,px,d,o){
  const X=x/1000,Y=y/1000,q=sdf(S.cavS,X,Y),w=sstep(146,148.5,Y),b=7.4-X,sl=Y-155;
  let c=b;   // mm in front of the tectorial membrane
  if(Y<157.5){
    let n=curveAt(o.lin,X,Y)?cvN:2.5,s=o.arc-cvS;
    if(w<1){n=mix(q-0.25,n,w);s=mix(sarc(S.cavS,X,Y),s,w)}
    if(n<=0){if(n>-0.125&&arachnoidSheet(x,y,px,1000*s,-1000*n,0,mix(87,ARF,w),sin(w*PI/2),cos(w*PI/2),mix(0.31,-0.31,w)))return;
      gOrg='Meninges';csf(x,y,px);return}
    const T=0.8*sstep(147,157,Y);
    if(n<0.95-T){gOrg='Dura mater';gLab='Dense connective tissue';fibro(x,y,px,0.8,301);return}
    if(n<0.95){gOrg='Vertebral column';gLab='Tectorial membrane';fibro(x,y,px,0.8,441);return}
    c=n-0.95}
  else if(b<0)return false;
  let dep=-sdf(o.tip,X,Y);if(w<1)dep=mix(mn(q-1.2,7.4-q),dep,w);
  if(dep>0){gOrg='Skull';bone(x,y,px,dep,1.6-0.66*sstep(147,155,Y),0.8);return}   // (the cortex thins towards the tip)
  const dn=axisBone(sl-o.H,b,o.c2.h,o.c2.A),ar=archBone(sl,b);
  if(dn<0||ar<0||(sl>5.9&&b>14.9))return false;
  gOrg='Vertebral column';
  // The anterior atlanto-occipital membrane, broader at both ends. In front of it lie the prevertebral muscles.
  const m=curveAt(o.mem,X,Y)?cvN:7,u=cvS,   // (known as far as 7 mm: used only in front of x 3.4)
    k=o.mem.L-u,W=0.6+0.4*(exp(-u*u/5)+exp(-k*k/5));
  if(X<2.4&&(m>W||Y<153)){
    if(q>=7.4||sl>5.9)return false;
    gOrg='Rectus capitis anterior';prevertebral(x,y,px,d,o.rec);return}
  if(X<3.4&&abs(m)<W){gLab='Anterior atlanto-occipital membrane';fibroL(u*1000,m*1000,px,0.8);return}
  // The upper band of the cruciate ligament, up to the back of the basion.
  const C=0.6+1.2*sstep(157,161.5,Y);
  if(c<C){gLab='Cruciate ligament of the atlas';fibro(x,y,px,0.78,447);return}
  // The apical ligament, from the tip of the dens to the underside of the basion.
  const ax=X-1.5,ay=Y-159.6,v=ax*0.608+ay*0.794,t=ax*0.794-ay*0.608;
  if(abs(v)<0.72+0.45*(exp(-t*t/0.9)+exp(-(t-4)*(t-4)/0.9))){gLab='Apical ligament of the dens';fibroL(t*1000,v*1000,px,0.8);return}
  if(dn+ar<2.3||dn+c-C<0.9){gLab='Joint capsule';fibro(x,y,px,0.78,447);return}
  gLab='Loose connective tissue';fibro(x,y,px,0.55,448)
}
// The back rim of the foramen magnum. The dura and the arachnoid turn from the occipital bone into the canal in one curve (o.lin). The dura thins on
// the way, and the posterior atlanto-occipital membrane takes the place it leaves.
function opisthion(x,y,px,d,o){
  const X=x/1000,Y=y/1000,q=sdf(S.cavS,X,Y);
  if(!curveAt(o.lin,X,Y))return false;
  const w=sstep(27,25.8,X),t=cvS;let n=-cvN,s=o.arc+cvS;
  if(w<1){n=mix(q-0.25,n,w);s=mix(sarc(S.cavS,X,Y),s,w)}
  if(n<=0){const f=PI/2*sstep(1.9,4,t);if(n>-0.15&&arachnoidSheet(x,y,px,1000*s,-1000*n,0,mix(87,ARB,w),-cos(f),-sin(f),mix(0.31,-0.31,w)))return;
    gOrg='Meninges';csf(x,y,px);return}
  if(n<mix(0.195,0.95,sstep(2.2,5.6,t))){gOrg='Dura mater';gLab='Dense connective tissue';fibro(x,y,px,0.8,301);return}
  if(q>1.2)return false;
  gOrg='Vertebral column';gLab='Posterior atlanto-occipital membrane';fibro(x,y,px,0.72,444)
}
function atlasFront(x,y,px,sl,a,H,c2){
  gOrg='Vertebral column';
  if(a<0.8){gLab='Tectorial membrane';fibro(x,y,px,0.8,441);return}
  const b=a-0.8,dn=axisBone(sl-H,b,c2.h,c2.A);
  if(dn<0){gOrg='C2 · dens';bone(x,y,px,-dn,0.7,0.92);return}
  const ar=archBone(sl,b);
  if(ar<0){gOrg='C1 (atlas) · anterior arch';bone(x,y,px,-ar,0.6,0.88);return}
  if(b>11.5&&b<12.3&&abs(sl-10.5)<2.9){if(b>11.78&&b<12.02){gLab='Median atlanto-axial joint';return}cartilage(x,y,px,300);gLab='Articular cartilage';return}
  if(sl<5.9)return false;   // (above the arch: basion(), which stands before the column in the list)
  if(b>=15.6+3.7*(1-Math.pow(1-c01((sl-5.9)/2.6),1.6))-2.2*sstep(H-4.5,H-0.5,sl))return false;
  gLab=b<1.8?(sl>6.5&&sl<14.5?'Transverse ligament of the atlas':'Cruciate ligament of the atlas'):b<12.3?'Joint capsule':
    b>17.5?'Anterior longitudinal ligament':'Anterior atlanto-axial membrane';
  fibro(x,y,px,0.78,447);
}
function atlasBack(x,y,px,sl,p,H){
  const qx=abs(sl-(H-3.6))-0.5,qy=abs(p-4.6)-1.8,ar=hyp(mx(qx,0),mx(qy,0))+mn(mx(qx,qy),0)-2.4;
  if(ar<0){gOrg='C1 (atlas) · posterior arch';bone(x,y,px,-ar,0.6,0.85);return}
  // The occipital bone ends at the back of the foramen magnum in a rounded rim (the opisthion), with cortex round it, as the clivus does in front.
  if(p<4.4){const d=sdf(S.cavS,x/1000,y/1000);
    if(d>1.2&&d<7.4){const tip=3.1-hyp(d-4.3,4.4-p);
      if(tip>0){gOrg='Skull';bone(x,y,px,tip,1.6,0.8);return}
      gOrg='Vertebral column';gLab='Posterior atlanto-occipital membrane';fibro(x,y,px,0.72,444);return}}
  if(p<1.3&&sl>2.1){gOrg='Vertebral column';gLab=sl<H-3.6?'Posterior atlanto-occipital membrane':'Posterior atlanto-axial membrane';fibro(x,y,px,0.72,444);return}   // (it hangs from the rim of the foramen magnum, a little below the start of the canal)
  return false;
}
// The neural lobe lies behind and above, tapering up into the stalk; the anterior lobe cups it from in front and below.
function pitB(Y,cy){const yn=(Y-cy)/3.6;return 1.05+0.5*yn-1.6*sstep(-0.35,-1,yn)+0.16*(vnoise(Y*2.3,7,459)-0.5)}   // mm behind the gland's centre at which the neural lobe begins, at height Y (mm)
let pitFX=-3100,pitFY=100500;   // a point up the stalk from which the axons of the neural lobe fan out (um)
function neuroHyp(x,y,px){ // neural lobe and stalk: unmyelinated axons fanning out from the stalk, pituicytes, Herring bodies
  gLab='Pars nervosa';
  const dx=x-pitFX,dy=y-pitFY;oE+=0.36*(1+0.2*(vnoise(atan2(dx,dy)*420,hyp(dx,dy)/16,462)-0.5)*det(px,2,10));oH+=0.03;
  if(px<6){voro(x,y,150,0.9,464);if(h2(vI,vJ,465)<0.3&&vF<9){gLab='Herring body';oE+=0.45*aa(8-vF,px);return}}
  if(cellsN(x,y,px,20,0.35,2.4,1.7,0.3,463)>0.5)gLab='Pituicyte';
}
const PTE=0.66,PTH=0.27,PIE=0.55,PIH=0.38;   // what the cells of the pars distalis and of the pars intermedia come to, unresolved
function pituitary(x,y,px,d,o){
  const dep=-d*1000,X=x/1000-o.cx,Y=y/1000;
  let s=(X-pitB(Y,o.cy))*1000;                                    // um into the neural lobe
  if(dep<60&&!(s>0&&Y-o.cy<-2.7&&abs(X-0.3)<0.72)){gLab='Capsule';fibroD(x,y,px,0.7,o,dep);return}   // no capsule where the stalk enters: the neural lobe runs straight on into it
  let cell=false;
  if(s>-16&&s<16&&px<8){voroB(x,y,13.5,0.85,468);cell=true;s=((x-vDx)/1000-o.cx-pitB((y-vDy)/1000,o.cy))*1000>0?1:-1}  // at the border a cell belongs to the side its own centre is on
  if(s>0){gOrg='Pituitary · posterior lobe';neuroHyp(x,y,px);return}
  const inter=s>-450;
  gOrg=inter?'Pituitary · pars intermedia':'Pituitary · anterior lobe';
  if(s< -560&&pathOn('pitnet')&&pitNodule(x,y,px,o,s))return;
  if(stainMode==='reticulin'&&!inter)oMarker=pitNetwork(x,y,px);
  pitLobe(x,y,px,o,s,cell)
}
function pitLobe(x,y,px,o,s,cell){
  // the mean of the cells from far off (more basophils towards the neural lobe), and of the sinusoids between them
  const ki=sstep(-750,-300,s),Em=mix(PTE,PIE,ki),Hm=mix(PTH,PIH,ki);
  // Fade the whole field, including cysts and sinusoids. Broadening
  // every sinusoid in isolation made the lobe flash pale at 40 µm.
  if(px<=10){pitCells(x,y,px,o,s,ki,Em,Hm,cell);return}
  const e=oE,h=oH,w=detL(px,10,40);
  if(w)pitCells(x,y,px,o,s,ki,Em,Hm,cell);
  oE=e+mix(mix(Em,0.08,0.14),oE-e,w);oH=h+mix(Hm*0.86,oH-h,w);
  if(stainMode==='chga')oMarker=mix(0.31,oMarker,w);
  if(stainMode==='prolactin'&&s<= -450)oMarker=mix(0.073,oMarker,w);
  if(px>=20)gLab=s> -450?'Pars intermedia':'Pars distalis'
}
function pitCells(x,y,px,o,s,ki,Em,Hm,cell){
  // colloid cysts of the pars intermedia: round and whole, each sized to fit inside the zone and its own neighbourhood
  let cyR=0,cyDx=0,cyDy=0;
  if(s>-560&&px<30){voroB(x,y,125,0.85,458);cell=false;
    const sc=((x-vDx)/1000-o.cx-pitB((y-vDy)/1000,o.cy))*1000,hc=h2(vI,vJ,460),R=mn(mn(cellInr(vI,vJ,125,0.85,458)-5,20+40*hc),mn(-sc-9,sc+450));
    if(R>=14&&h2(vI,vJ,461)<0.75){const r=vF;cyR=R;cyDx=vDx;cyDy=vDy;
      if(r<R){
        if(r>R-6.5){gLab='Cyst lining';oE+=0.5;oH+=0.1+mix(0.4,ringN(atan2(vDy,vDx),r,R-r,3.4,mx(6,Math.round(TAU*(R-3.4)/6.6)),2.5,2.3,px,1.8,0.4,vI*31+vJ),det(px,1.5,5));return}
        gLab='Colloid cyst';oE+=(0.5+0.4*hc)*aa(R-8-r+2.5*vnoise(x/9,y/9,457),px)+0.02;oH+=0.03;return}}}
  // sinusoids: sharp at high power; from further off their edge softens until they are a share of the mean, so they do not appear from one zoom level to the next
  const sn=abs(vnoise(x/46,y/46,466)-0.5),sw=mn(0.006*px,0.3),sc=cyR>0&&hyp(cyDx,cyDy)<cyR+3?0:px<2.5?(sn<0.035?1:0):sstep(0.035+sw,0.035-sw,sn);
  if(sc>=1){gLab='Sinusoid';oE+=0.08;if(px<6)oR+=redRow(x,y,px,7.1,0.6,467,3.3,pitRed)*1.3*det(px,2,6);return}
  if(!cell)voroB(x,y,13.5,0.85,468);
  const t=h2(vI,vJ,469),reg=vnoise(x/420,y/420,470),w=det(px,2,8),pa=mix(0.3+0.3*reg,0.07,ki),pb=mix(0.15+0.2*(1-reg),0.6,ki);   // towards the neural lobe the cells are mostly basophils
  let E,H;if(t<pa){gLab='Acidophil';E=1.05;H=0.02}else if(t<pa+pb){gLab='Basophil';E=0.55;H=0.5}else{gLab='Chromophobe';E=0.3;H=0.05}
  E-=0.18*line(vB,0.4,px)*w;
  // a nucleus is drawn only if its cell is clear of the sinusoid and the cyst beside it
  const fits=px>=8||abs(vnoise((x-vDx)/46,(y-vDy)/46,466)-0.5)>0.05&&!(cyR>0&&hyp(cyDx-vDx,cyDy-vDy)<cyR+3.2);
  oE+=mix(mix(Em,E,det(px,6,40)),0.08,sc);oH+=mix(Hm,H+(fits?nucl(vDx,vDy,2.7,2.6,1,0,px,1.75,0.4):0),w)*(1-sc);
  if(stainMode==='chga'){
    const amount=0.18+0.64*h2(vI,vJ,14740),nucleus=w&&fits?nM:0;
    oMarker=(1-sc)*mix(0.39,chromogranin(x,y,px,0.89*nucleus,amount),w)
  }
  if(stainMode==='prolactin'&&s<= -450){
    // Scattered native lactotrophs retain more widespread cytoplasmic
    // granules. Assign them at the centre of acidophilic or pale cells
    // so the displaced residual gland carries its stain with it.
    let signal=0;
    if(w){
      const u=x-vDx,v=y-vDy,zone=vnoise(u/420,v/420,470),
        k=sstep(-750,-300,u-1000*(o.cx+pitB(v/1000,o.cy))),
        acid=mix(0.3+0.3*zone,0.07,k),baso=mix(0.15+0.2*(1-zone),0.6,k),
        fraction=t<acid?0.238:t>acid+baso?0.127:0;
      if(h2(vI,vJ,15023)<fraction){
        const amount=0.598+0.34*h2(vI,vJ,15024),
          body=sMin(vB-0.21,7.78+0.58*speck(x/4,y/4)-vF,1.47);
        signal=aa(body,px+0.62)*chromogranin(x,y,px,fits?nM:0,amount)
      }
    }
    oMarker=(1-sc)*mix(0.084,signal,w);
    if(oMarker>0.41)gLab='Lactotroph'
  }
  if(sc>0.5){gLab='Sinusoid';if(px<6)oR+=redRow(x,y,px,7.1,0.6,467,3.3,pitRed)*1.3*det(px,2,6)*sc}
}
function pitWay(x,y){wayOut=0.035;return vnoise(x/46,y/46,466)-0.5}
function pitRed(x,y,i,j){const room=h2(i,j,472)>0.71?0:0.93*redMid(x,y,pitWay,2.3);return room<1.3?0:mn(3.07,room)}
const VEE=0.74,VEH=0.33;   // the glands of von Ebner from far off
function veZ(x,y){const a=x/1000+40.5,b=y/1000-170.75;return hyp((a*0.894+b*0.447)/2.7,(b*0.894-a*0.447)/1.05)}   // under the circumvallate papilla: 1 at the edge of the zone that holds its glands
function tongue(x,y,px,d,o){
  // The serous glands of von Ebner: lobules among the muscle under the circumvallate papilla, into the trench of which their ducts open.
  const vz=veZ(x,y);let wv=0;
  if(vz<1.25){
    if(px<20&&vz>0.5&&tgDuct(sAlong(o.gut,x,y)-tgCV,1000*sdf(o.gut.sh,x/1000,y/1000),px))return;
    if(px>=160)wv=0.7*sstep(1.15,0.85,vz);   // (from very far off: their share of the zone)
    else if(px>=12){if(glandF(x,y)>=0.36+0.5*sstep(0.75,1.2,vz)){gLab="Von Ebner's glands";oE+=VEE;oH+=VEH;return}}
    else if(glandCell(x,y,0.36,px)&&glandF(gaX,gaY)>=0.36+0.5*sstep(0.75,1.2,veZ(gaX,gaY))){gaSer=true;glandDraw(x,y,px);gaSer=false;if(gLab==='Serous gland')gLab="Von Ebner's gland";return}}
  tongueM(x,y,px);
  if(wv>0){oE=mix(oE,VEE,wv);oH=mix(oH,VEH,wv)}
}
// The body of the tongue: muscle in three directions, septa of connective tissue through it, fat cells in some of the septa, and lobules of
// minor salivary glands among the muscle. Below 30 um per pixel each is drawn as it is. From 30 the septa and the glands are laid over the
// muscle by the share of each pixel they cover (as light: lobMix), so a septum narrower than a pixel is a fainter line and not a broken one,
// and nothing drops out at one pixel size. The fat cells are still drawn one by one to 48 um per pixel, as beads along the septa; from there
// they too are a share of the pixel. From 300 um per pixel all three are too fine to see, and their shares of the whole tongue are in its tone.
// (TGS, TGM, TGB, TGL: um per unit of each field near its threshold, measured. TGF: the half-width of the fat in a septum that gives the fat
// cells' own share. TGC: the shares of septum, fat and glands in the whole; measured.)
const TGS=1000,TGM=390,TGB=6100,TGL=670,TGF=0.045,TGC=[0.096,0.072,0.073];
function tongueM(x,y,px){
  if(px<48){voro(x,y,84,0.9,11);const cx=x-vDx,cy=y-vDy;   // fat in the septa: whole cells only (by where the cell's centre lies), rounded, a few together
    if(abs(vnoise(cx/520,cy/520,472)-0.5)<0.045&&vnoise(cx/200,cy/200,473)>0.5)fatIn(x,y,px,'Adipose tissue',px<30?tongueT:tongueF);
    else if(px<30)tongueT(x,y,px);else tongueF(x,y,px);
    return}
  tongueF(x,y,px);
}
function tongueF(x,y,px){ // from 30 um per pixel: septa and glands (and from 48 the fat) over the muscle, by their shares of the pixel
  const e0=oE,h0=oH;tongueMu(x,y,px);let cs=TGC[0],cf=TGC[1],cg=TGC[2];
  if(px<300){const d=abs(vnoise(x/520,y/520,472)-0.5)*TGS;
    cs=line(d,0.03*TGS,px);cf=px<48?0:line(d,TGF*TGS,px)*aa((vnoise(x/200,y/200,473)-0.5)*TGM,px);
    cg=aa((vnoise(x/3000,y/3000,475)-0.64)*TGB,px);if(cg>0)cg*=aa((glandF(x,y)-0.62)*TGL,px)}
  if(cs>0){lobMix(cs,0.485,FIBH,e0,h0);if(cs>0.5)gLab='Connective tissue septum'}
  if(cg>0){lobMix(cg,0.42,0.3,e0,h0);if(cg>0.5)gLab='Seromucous glands'}
  if(cf>0){lobMix(cf,FATE,FATH,e0,h0);if(cf>0.5)gLab='Adipose tissue'}
}
function tongueT(x,y,px){ // below 30 um per pixel: the glands among the muscle, the septa, the muscle
  if(px<12){if(glandCell(x,y,0.62,px)&&vnoise(gaX/3000,gaY/3000,475)>0.64){glandDraw(x,y,px);return}}
  else if(vnoise(x/3000,y/3000,475)>0.64&&glands(x,y,px,0.62))return;
  if(abs(vnoise(x/520,y/520,472)-0.5)<0.03){gLab='Connective tissue septum';fibro(x,y,px,0.5,474);return}
  tongueMu(x,y,px);
}
function tongueMu(x,y,px){const w=vnoise(x/1300,y/1300,471);musPlain=1;if(w<0.36)muscle(x,y,px,0,1);else if(w<0.68)muscle(x,y,px,1,0);else muscleX(x,y,px);musPlain=0}
function lobO(x,y){return 0.7+0.4*vnoise(x/300,y/300,498)+0.2*vnoise(x/105,y/105,503)} // irregular outline of a breast lobule, as a multiple of its nominal radius
const LBE=0.256,LBH=0.089;let brD=0;   // a breast lobule from far off; brD: set while a lobule's detail is being drawn to be mixed into that tone
// Round luminal nuclei and flattened outer myoepithelial nuclei. Count each
// row on its own circumference, so a small acinus does not crowd its inner row.
function brWall(th,r,R,seed,px,duct){
  const w=det(px,1.5,5);
  gLab=duct?'Lactiferous duct':'Acinus';
  oE+=mix(0.435,0.5,w);oH+=0.06+(duct?0.27:0.34)*(1-w);oY+=0.026*(1-w);
  if(!w){if(brsMode)brsWallFar(duct);return}
  const a=R-(duct?8:6.7),b=R-1.9;
  const inner=ringN(th,a,r,a,Math.round(TAU*a/6.6),2.55,2.35,px,1.8,0.4,seed);
  const outer=ringN(th,b,r,b,Math.round(TAU*b/12),1.05,3.15,px,2,0.2,seed+3);
  if(px<=2&&mx(inner,outer)>0.7)gLab=outer>inner?'Myoepithelial cell':'Luminal epithelial cell';
  oH+=w*mx(inner,outer);
  if(brsMode)brsWall(th,r,R,Math.round(TAU*a/6.6),seed,px,w,inner,outer,duct)
}
function brAcRadius(i,j){return cellInr(i,j,64,0.75,495)*(0.79+0.16*h2(i,j,502))}
// A stromal nucleus needs room for its whole profile, including where a
// duct turns into a side branch. Reserve a circle round each oblique acinus.
function brRoom(cx,cy,margin,lcis){
  if(nipDuctD(cx,cy,3)<margin+12)return false;
  if(lcis)return lcisDepth(cx,cy)< -margin;
  voro(cx,cy,64,0.75,495);
  const r=brAcRadius(vI,vJ);
  return r<14||vF>r+margin||!idcSpares(cx-vDx,cy-vDy,vI,vJ)
}
let brUnder=1e9;   // um below the dermis: its dense collagen eases into the stroma of the breast
// The lobule (buK 1) or the lactiferous duct cut across (2) that the point is nearest to, 0 where there is none: its place in the lattice (buI, buJ), the offset
// from its middle, its radius and, for a lobule, how far inside its irregular outline the point lies (buL, um). Each is whole or absent: it gives way to
// a lactiferous duct coming down from the nipple (a lobule entered by one of the five is kept), to the dermis and to the back of the breast, and to a
// mass that pushes into the breast (tnClear). What is found for one is kept until the case changes, so it must depend on nothing else.
let buK=0,buI=0,buJ=0,buX=0,buY=0,buF=1,buR=0,buL=0;
const buT=new Float64Array(64*5).fill(-1);
function buUnit(x,y){
  voro(x,y,4200,0.9,492);buI=vI;buJ=vJ;buX=vDx;buY=vDy;buF=vF||1e-3;
  const p=((vI*5+vJ*11)&63)*5,T=buT;
  if(T[p]!==buI||T[p+1]!==buJ||T[p+2]!==cellAge){
    const i=buI,j=buJ,h=hi(i,j,492),cx=(i+0.5+((h&65535)/65536-0.5)*0.9)*4200,cy=(j+0.5+((h>>>16)/65536-0.5)*0.9)*4200,
      hL=h2(i,j,493),lim=cellInr(i,j,4200,0.9,492);let k=0,R=0;
    if(hL<0.62){R=mn(420+520*h2(i,j,494),lim*0.66);if(brWhole(cx,cy,1.27*R+45)&&nipClear(cx,cy,R+170,false))k=1}
    else if(hL>0.84&&lim>260){R=70+50*h2(i,j,498);if(brWhole(cx,cy,R+130)&&nipClear(cx,cy,R+180,true))k=2}
    if(k===1&&pathOn('ilc')&&lcisHere(i,j))R=mn(1.2*R,lim*0.8);
    T[p]=i;T[p+1]=j;T[p+2]=cellAge;T[p+3]=k;T[p+4]=R}
  buK=T[p+3];buR=T[p+4];buL=buK===1?buR*lobO(x,y)-buF:-1e9
}
// Does a sheet of collagen pass here (more than 0)? The last answer is kept, as all points of a fat cell ask at its middle.
let bqX=NaN,bqY=NaN,bqN=-1,bqV=0;
function brSheet(x,y){
  const n=2*cellAge+(ilcOn?1:0);
  if(x!==bqX||y!==bqY||n!==bqN){bqX=x;bqY=y;bqN=n;bqV=brSheetBy(x,y)}
  return bqV>0
}
function brSheetBy(x,y){
  // (two scales of noise on turned axes, so the sheets of stroma wander between the fat lobules with no straight edges; they taper off behind)
  const u=0.83*x+0.56*y,v=0.83*y-0.56*x;
  return 0.6*vnoise(u/2900,v/2900,491)+0.4*vnoise((0.45*u+0.89*v)/1250+31,(0.45*v-0.89*u)/1250+17,503)-0.5-0.55*sstep(2500,260,brBack(x,y))+(ilcOn?0.17*ilcLoad(x,y):0)
}
// In a notch of the outline a lobule comes close from the side, too, and leaves no room for a fat cell. The last answer is kept.
let brQX=NaN,brQY=NaN,brQR=0,brQV=false;
function brNotch(x,y,R,X,Y){
  if(x!==brQX||y!==brQY||R!==brQR){
    brQX=x;brQY=y;brQR=R;brQV=false;
    for(let n=0;n<8&&!brQV;n++){const a=62*cos(n*PI/4),b=62*sin(n*PI/4);brQV=R*lobO(x+a,y+b)-hyp(X+a,Y+b)>-5}}
  return brQV
}
// Fat or collagen? Asked once per fat cell, at its middle, so that adipocytes meet the stroma whole. (X,Y): from the middle of the unit of kind k and radius R.
function brFat(x,y,k,R,X,Y){
  if(brSheet(x,y))return false;
  if(k===2&&hyp(X,Y)<=R+135)return false;
  if(k===1){const v=R*lobO(x,y)-hyp(X,Y);if(v>=-115||v>-330&&brNotch(x,y,R,X,Y))return false}
  return !npO||gSex===1||nipFat(x,y)
}
// How far inside the outline of the lobule at hand a point lies, for the middle of each cell at its edge.
let blX=0,blY=0,blR=0;
function brLob(x,y){return blR*lobO(x,y)-hyp(x-blX,y-blY)}
function breast(x,y,px){
  gOrg='Breast';
  let kind=0,lob=-1e9,Lx=0,Ly=0,LF=1,R=0,ui=0,uj=0;
  if(px<700){buUnit(x,y);kind=buK;lob=buL;Lx=buX;Ly=buY;LF=buF;R=buR;ui=buI;uj=buJ}
  if(kind===2&&LF<R+14){
    if(LF<R){gLab='Duct lumen';oE+=0.05;return}
    brWall(atan2(Ly,Lx),LF,R+14,ui*3+uj,px,true);return}
  if(kind===1&&lob>0&&px>16&&!brD){ // From far off a lobule is one flat tone: the mean of its acini and of the loose stroma between them (measured). The acini come
    // into view between 40 and 16 um a pixel, the lobule keeping that mean throughout.
    if(ilcOn&&lcisHere(ui,uj)){lcisFar(x,y,px);return}
    const wl=det(px,16,40),e0=oE,h0=oH,r0=oR,y0=oY;if(wl>0){brD=1;breast(x,y,px);brD=0}
    if(brsMode)oMarker=mix(brsLobuleFar(),oMarker,wl);
    oE=e0+mix(LBE,oE-e0,wl);oH=h0+mix(LBH,oH-h0,wl);oR=r0+(oR-r0)*wl;oY=y0+(oY-y0)*wl;gOrg='Breast';if(wl<0.5)gLab='Lobule';return}
  if(kind===1&&lob>(ilcOn?-190:-70)&&(px<40||brD)){
    if(ilcOn&&lcisHere(ui,uj)){if(lcisAcini(x,y,px,R,x-Lx,y-Ly))return}   // (these can bulge far beyond the outline of the lobule)
    else{ // acini: one belongs to the lobule if its own centre is inside the outline, so none is cut by the lobule's edge
      voro(x,y,64,0.75,495);const r=vF,ax=vDx,ay=vDy,ai=vI,aj=vJ,R2=brAcRadius(ai,aj);
      // Only sections large enough to fit both rows of cells. In a lobule
      // containing a terminal duct, spare it room for the lining and acini.
      if(R2>=14&&r<R2&&R*lobO(x-ax,y-ay)-hyp(Lx-ax,Ly-ay)>R2+10&&nipDuctD(x-ax,y-ay,3)>R2+19&&idcSpares(x-ax,y-ay,ai,aj)){
        const theta=PI*h2(ai,aj,504),short=ax*cos(theta)+ay*sin(theta);
        const rho=sqrt(r*r+0.51*h2(ai,aj,505)*short*short); // round to obliquely cut
        if(rho<R2-11){gLab='Acinar lumen';oE+=0.06+(h2(ai,aj,496)<0.3?0.35:0);return}
        if(rho<R2){brWall(atan2(ay,ax),rho,R2,ai*5+aj,px,false);return}}}}
  if(!(kind===1&&lob>-5)){   // (the middle of a fat cell keeps well away from a lobule, but its near side may come close)
    let fx=x,fy=y;if(px<30){fatPatch(x,y);fx=fcX;fy=fcY}
    if(brFat(fx,fy,kind,R,Lx-x+fx,Ly-y+fy)){if(ilcOn)ilcFat(x,y,px);else fatLob(x,y,px);return}}
  // stroma: one sheet of collagen, dense between lobules, denser still in a collar around each lobule and duct, loose and cellular inside the lobule
  let amt=0.56;gLab='Fibrous stroma';
  if(kind===1){
    amt=mix(mix(0.56,0.66,sstep(-170,-50,lob)),0.25,sstep(-45,25,lob));if(lob>-10)gLab='Intralobular stroma';
    if(lob>-60){const q=idcOutside(x,y);if(q<150)amt=mix(0.62,amt,sstep(0,150,q))}}   // (it turns fibrous toward an invasive front)
  else if(kind===2){amt=mix(0.66,0.56,sstep(R+60,R+210,LF));if(LF<R+110)gLab='Periductal stroma'}
  if(npO&&!gSex){const wc=kind===1&&lob>-170?0:nipCol(x,y);if(wc>0)amt=mix(amt,0.74,wc);const nd=nipDuctD(x,y);if(nd<210&&npR>=42){amt=mix(0.66,amt,sstep(60,210,nd));if(nd<110)gLab='Periductal stroma'}}
  if(brUnder<900&&lob<0)amt=mix(0.705,amt,sstep(-60,900,brUnder));
  if(ilcOn&&lob<-6){ilcStroma(x,y,px,amt,kind,R,ui,uj,x-Lx,y-Ly,kind===1?-lob:kind===2?LF-R-14:1e9);return}
  const h0=oH,lcis=ilcOn&&kind===1&&lcisHere(ui,uj);
  fibro(x,y,px,amt,500);
  if(kind===1&&lob>-60){
    // At these resolutions fibro and cellsG each leave the offset to the
    // nearest nucleus. Test its centre only if the nucleus actually shows.
    if(px<5&&oH>h0+0.03&&!brRoom(x-vDx,y-vDy,7,lcis))oH=h0;
    const h1=oH;
    blX=x-Lx;blY=y-Ly;blR=R;cellsG(x,y,px,14,0.3,2.3,1.8,0.3,497,lob,-45,25,brLob);
    if(px<5&&oH>h1+0.05&&!brRoom(x-vDx,y-vDy,3,lcis))oH=h1
  }
}
const CVE=0.233,CVH=0.023,CVR=0.156;   // erectile tissue from far off: the stain that gives the mean colour of its sinuses, their blood and its trabeculae (measured)
const CV0=[0.232,0.021,0.045],CV1=[0.243,0.025,0.291];   // one sinus with the trabeculae round it, as one tone: empty, and full of blood (measured)
function cavernous(x,y,px,lab,margin){ // erectile tissue: blood sinuses between trabeculae
  gLab=lab;
  if(px>300){oE+=CVE;oH+=CVH;oR+=CVR;return}   // (the mean colour of the sinuses and trabeculae drawn at high power)
  voroB(x,y,280,0.9,501);const inr=cellInr(vI,vJ,280,0.9,501),ov=mx(0,vF-inr),rad=vB-0.5*ov*ov/inr,rb=margin===undefined?rad:sMin(rad,margin,72),wl=detL(px,20,90),tr=14+16*h2(vI,vJ,502),full=h2(vI,vJ,503)<0.45;
  // Between the view that shows the trabeculae and the one too far to tell one sinus from the next, each sinus is one tone, redder if it holds
  // blood: the tissue stays mottled, and any patch of it keeps its own colour, until the sinuses are smaller than a pixel.
  const C=full?CV1:CV0,w2=detL(px,110,300),fE=mix(CVE,C[0],w2),fH=mix(CVH,C[1],w2),fR=mix(CVR,C[2],w2);
  if(rb>tr){gLab='Vascular sinus';
    if(rb<tr+2.2){
      let h=0.35;
      if(lab!=='Venous plexus'&&px<4){
        // Flat endothelial nuclei follow each sinus. Use an integer count
        // around the lumen so the row also closes at the angle wrap.
        const n=mx(4,Math.round(TAU*inr/36)),q=(atan2(vDy,vDx)/TAU+0.5)*n,k=floor(q);
        const s=(q-k-0.5+0.3*(h2(k,hi(vI,vJ,501),502)-0.5))*TAU*vF/n;
        const w=det(px,1,4),z=nucl(rb-tr-1.1,s,0.94,4.1,1,0,px,1.95,0.26);
        h=mix(h,0.065+z,w);if(nM*w>0.5)gLab='Sinusoidal endothelium'}
      oE+=mix(fE,0.45,wl);oH+=mix(fH,h,wl);oR+=fR*(1-wl);return}
    // Oblique cuts cover less of a full sinus. Match their mean light at 4 µm/px to the unresolved blood at 8.
    const R=full?(px<5?rbcM(x,y,px,504,0.91)*1.4:0.52):0;
    oE+=mix(fE,0.04,wl);oR+=mix(fR,R,wl);oH+=mix(fH,0,wl);return}
  gLab='Trabecula';if(wl<=0){oE+=fE;oH+=fH;oR+=fR;return}
  const e0=oE,h0=oH,r0=oR;fibMus(x,y,px,1-vnoise(x/90,y/90,505),0.6);
  if(wl<1){oE=e0+mix(fE,oE-e0,wl);oH=h0+mix(fH,oH-h0,wl);oR=r0+mix(fR,oR-r0,wl)}   // the trabeculae come into view at the same rate as the sinuses between them
}
// The two faces of a fold share a narrow connective tissue core. Bend the
// folds, round their bases and open some into neighbouring recesses. At
// the outlet use the very same flared lumen as the duct through the coat.
function seminalDepth(x,y,o){
  const w=900+1000*sdf(o.sh,x/1000,y/1000),d=1000*sdf(o.duct,x/1000,y/1000);
  const X=x+56*(vnoise(x/110,y/110,517)-0.5),Y=y+56*(vnoise(x/110,y/110,518)-0.5);
  unitBorder(X,Y,250,0.9,512,67,1);
  const fold=25-mix(vB,vBS,sstep(0,32,vB));
  const recess=365*(0.73-vnoise((0.8*x+0.6*y)/170,(0.8*y-0.6*x)/170,519));
  return sMax(sMin(sMin(fold,recess,31),d-425,120),sMin(w,d,440),44)}

// Principal nuclei lie partway up the column, with flatter basal nuclei
// below. Evaluate depth and normal once at each prospective centre, so a
// bend or the change of nearest fold cannot slice a nucleus in two.
const svN=new Float64Array(6*256);
function seminalNuclei(x,y,px,o){
  voro(x,y,7.1,0.43,513);
  const i=vI,j=vJ,dx=vDx,dy=vDy,p=svN,k=((i&63)+64*(j&3))*6;
  if(p[k]!==i||p[k+1]!==j){
    const h=hi(i,j,513),X=(i+0.5+((h&65535)/65536-0.5)*0.43)*7.1,Y=(j+0.5+((h>>>16)/65536-0.5)*0.43)*7.1;
    const d=seminalDepth(X,Y,o),a=seminalDepth(X+1,Y,o)-d,b=seminalDepth(X,Y+1,o)-d,l=hyp(a,b)||1;
    p[k]=i;p[k+1]=j;p[k+2]=d;p[k+3]=a/l;p[k+4]=b/l;
    p[k+5]=mn(cellInr(i,j,7.1,0.43,513),mn(d,18-d)/mx(1,l))}
  const d=p[k+2],r=p[k+5];
  if(r<1.65||d<5||d>12.3&&d<14)return 0;
  const basal=d>=14;
  const h=nucl(dx,dy,basal?1.6:mn(r,3.85),basal?mn(r,2.7):2.22,p[k+3],p[k+4],px,basal?2:1.8,basal?0.21:0.4);
  if(nM>0.5)gLab=basal?'Basal cell':'Secretory columnar cell';
  return h}
function seminalVesicle(x,y,px,d,o){
  const dep=-d*1000;
  // The inner wall turns into the duct. Carry this side of its lining
  // around the lip until the duct is closer than the vesicle floor.
  if(dep<730||dep<840&&sMin(900-dep,1000*sdf(o.duct,x/1000,y/1000),440)>=60){
    if(dep<120){gLab='Adventitia';fibro(x,y,px,0.6,511)}
    else if(dep<390){gLab='Outer longitudinal smooth muscle';smusF(x,y,px,0)}
    else{gLab='Circular smooth muscle';smusX(x,y,px);
      const far=1-det(px,1.5,5);oH-=0.044*far;oE-=0.098*far}
    return}
  gLab='Mucosal folds';
  if(px>60){oE+=0.37;oH+=0.085;return}
  const wl=det(px,20,60),b=seminalDepth(x,y,o);
  if(b>=18){gLab='Lamina propria';lamina(x,y,px)}
  else if(b>0){
    gLab='Pseudostratified columnar epithelium';
    const w=det(px,1.5,5);
    oH+=0.058+mix(0.216,w?seminalNuclei(x,y,px,o):0,w);
    oE+=0.47+0.045*w;
    if(w)oY+=0.25*sstep(0.6,0.8,vnoise(x/2.5,y/2.5,515))*w}
  else{gLab='Secretion in the lumen';oE+=0.25+0.2*vnoise(x/90,y/90,516);oH+=0.02}
  oE=mix(0.37,oE,wl);oH=mix(0.085,oH,wl)}
// Flatten the basal ridges towards the junction, ending between two
// basal nuclei. Both epithelia meet on the same basement membrane.
function cervicalBase(t,f){return mix(24,330+sqWave(t),f)}
function cervicalLip(e,a,depth,x,y,px){
  const d=(e.aJ-a)*1000,f=sstep(0,480,d),limit=mix(24,430,f);
  if(depth>=limit)return false;
  if(px>=30){gLab='Ectocervix · mucosa';oH+=ECH;oE+=ECE;return true}
  const end=e.tK+e.tD*e.aJ*1000,t=end-e.tD*d+(6.2*Math.round(end/6.2)-end)*sstep(100,0,d);
  sqJ=cervicalBase(t,f);sqA=f;
  const ep=squamous(t,depth,px);
  sqJ=sqA=0;
  if(!ep){
    // Blend the papillary connective tissue into the cervical stroma.
    const k=f*sstep(0,65,limit-depth);
    gLab=k>0.5?'Lamina propria':'Cervical stroma';laminaTo(x,y,px,1-k,0.62,523)}
  gLab='Ectocervix · '+gLab.charAt(0).toLowerCase()+gLab.slice(1);return true
}
function cervicalArc(t,x,y){return t+150+120*(vnoise(x/700,y/700,521)-0.5)}
function mucEndocx(t,gm,px,x,y,tm){ // endocervix: clefts lined by tall mucinous cells
  if(gm<0){gLab='Endocervical canal';const f=sstep(-40,0,gm);oE+=0.05*f;oH+=0.04*f;return}
  // The squamocolumnar junction lies 1.95 mm up each lip. Leave
  // complete clefts between there and the internal os (21 mm up the
  // canal), allowing for the difference in arc length on the two walls.
  // Even at full excursion a cleft and both its walls fit in its pitch.
  t=cervicalArc(t,x,y);
  const P=330,k=floor(t/P),centre=(k+0.5)*P-150,hk=h2(k,0,522),
    clear=centre>2210&&centre<21130||centre>98720&&centre<116880,
    dx=t-(k+0.5)*P-(hk-0.5)*80+58*sin(gm/260+hk*9),rl=20+16*hk,
    end=tm*(0.45+0.5*hk)-rl,dcap=hyp(dx,mx(0,gm-end))-rl,inG=clear&&dcap<gm,R=30,turn=clear&&gm<R&&dcap<R;
  if(turn)shoulder(dcap,gm,R,3);
  const dl=turn?shD:inG?dcap:gm;
  if(dl<0){gLab='Endocervical gland';oE+=0.06;oH+=0.06;return}
  if(dl<24){
    gLab='Mucinous columnar epithelium';
    // A whole number of cells lines each cleft, and the surface between two.
    let c=0,f=0,d=dl;
    if(px<5){
      if(turn){c=3*(2*k+(dx>0?1:0))+shC;f=shF;d=shA}
      else if(inG){const r=rl+20,l=end-R+PI*r/2,q=(uterineQ(gm,dx,end,r,0)/l+1)*0.5*Math.round(2*l/6.4);c=floor(q);f=(q-c-0.5)*6.4;c+=k*977}
      else{const s=dx>0?1:-1,n=k+s,hn=h2(n,0,522),to=(n+0.5)*P-150,open=to>2210&&to<21130||to>98720&&to<116880,a=clear?rl+R:0,b=open?20+16*hn+R:0,
          e=abs(dx)-a,u=abs(t-(n+0.5)*P-(hn-0.5)*80+58*sin(gm/260+hn*9))-b;
        levelCell(s>0?e:u,s>0?u:e,P+s*((hn-hk)*80-58*(sin(hn*9)-sin(hk*9)))-a-b,6.4);c=shC+64*(s>0?k:n);f=shF*mn(1,6.4/shW)}}
    const h=h2(c,0,524),m=sstep(16+2*h,11+2*h,dl),far=0.59*sstep(15.5,19,dl);
    oE+=mix(0.45,0.1,m);
    oH+=0.05+0.06*m+mix(far,nucl(d-20-h,f,2.6,2.4,1,0,px,2,0.3),det(px,1.5,5));return}
  if(px<CELL_PX&&(dl<34||gm>tm-10))cellEdge=true;
  uterineStroma(x,y,px,0,true)
}
function brunner(x,y,px,_g,_t,k){ // mucous glands of the duodenal submucosa
  // k(x, y): where the glands thin out along the duodenum, how much of the submucosa they fill (1 to 0). They thin by lobules: each acinus is kept
  // or left out by a slowly varying field at its own centre, so none is cut. From far off the layer is the mix of the two, in that share.
  if(px>=20){const f=k?brK(k(x,y)):1;if(f<=0)return false;gLab=f>0.5?'Brunner glands':'Submucosa';
    if(f<1){const e0=oE,h0=oH;submucosa(x,y,px);oE=e0+(oE-e0)*(1-f);oH=h0+(oH-h0)*(1-f);gLab=f>0.5?'Brunner glands':'Submucosa'}
    oE+=0.218*f;oH+=0.123*f;if(stainMode==='beta-catenin')oMarker=0.075*f;return true}   // (the layer from far off, glands and the tissue between them: measured)
  voroB(x,y,38,0.8,531);const i=vI,j=vJ,r=vF,inr=cellInr(i,j,38,0.8,531),ov=mx(0,r-inr),b=vB-0.6*ov*ov/inr,dx=vDx,dy=vDy;
  if(b<9&&px<CELL_PX)cellEdge=true;
  if(b<1.2)return false;
  brThin=k;
  if(!cellOnce(i,j,531,x-dx,y-dy,brStands))return false;
  gLab='Brunner glands';if(r<2.5){oE+=0.05;return true}
  oE+=0.14*(1+0.5*(vnoise(x/2.2,y/2.2,532)-0.5));oH+=0.08+mix(0.09,px<5?acinusN(dx,dy,i,j,38,0.8,531,2.6,1.3,3.2,px,1.9,0.2):0,det(px,1.5,5));
  if(stainMode==='beta-catenin')bcAcinus(dx,dy,((i+37*j)&255)*6*ACN,px);
  return true;
}
let brThin=null;
function brStands(x,y){   // whether an acinus stands at (x,y), its own centre
  if(brThin){const k=brThin(x,y);if(k<1&&0.6*vnoise(x/420,y/420,533)+0.4*vnoise(x/150,y/150,534)>k*1.1-0.05)return false}   // (a lobule, or part of one, left out)
  tubeDepth(tbO,x,y,tbFA);
  if(tdGm<tbTm+24||tdG>tbEnd-24||tdO<24)return false;   // (it belongs to the submucosa only if its centre does, and lies clear of a duct that runs through it: tdO)
  return subClear(x,y,27)   // (it makes room for the vessels of the submucosa too)
}
function brK(k){return k>=1?1:k<=0?0:sstep(0.18,0.82,k)}   // (the share of the layer the kept lobules fill, for a given k: measured)
function turbinate(x,y,px,d,o){
  const gm=-d*1000,sup=o.sensory,tm=sup?OLTM:300;
  if(gm<tm){
    if(gm<0&&px>=6)return false;
    const t=px<14||sup?sarc(o.sh,x/1000,y/1000)*1000:0;
    const u=sup?abs(t-o.sh.L*750)-OLHALF:1e9; // three quarters of the way around this ellipse is the middle of its upper face
    if(u<0){
      if(gm<-6)return false;
      if(px>=14){gLab='Olfactory mucosa';oH+=0.1;oE+=0.43;return}
      mucOlf(t-o.sh.L*750,gm,px,x,y,tm,true);return}
    // Seromucous acini in the deep lamina propria. Judge a whole acinus by its centre;
    // leave space at both faces and beside the sensory patch.
    if(u>60&&gm>80&&px<55){
      if(px>=12){if(gm>120&&gm<tm-40&&glands(x,y,px,0.59))return}
      else if(glandCell(x,y,0.59,px)){
        const z=-sdf(o.sh,gaX/1000,gaY/1000)*1000;
        if(z>120&&z<tm-40&&(!sup||abs(sarc(o.sh,gaX/1000,gaY/1000)*1000-o.sh.L*750)>OLHALF+110)){glandDraw(x,y,px);return}}}
    if(px>=14){gLab='Respiratory mucosa';oH+=0.07;oE+=0.45;return}
    mucResp(t,gm,px,x,y,tm);return}
  // Keep a wall around the sinuses where they abut the mucosa and bone.
  if(gm<o.core){cavernous(x,y,px,'Venous plexus',mn(gm-tm,o.core-gm));return}
  bone(x,y,px,(gm-o.core)/1000,sup?0.54:0.32,0.3);
}
// The frontal bone, from the forehead to the back of the orbital roof. Its own outline gives the depth, so that both tables and the marrow between
// them run on without a break. Over the last few millimetres at either end it eases to the depth by which the rest of the skull is drawn.
function frontalBone(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  if(Y<61.081)return false;   // (a level at which no canal or cell lies across the change of depth)
  if(d>0){
    if(X>-47)gOrg='Sphenoid bone';
    if(X>-48&&X< -36&&d<0.1&&sdf(S.cavS,X,Y)>1.25){gLab='Periosteum';fibro(x,y,px,0.75,29);return}   // (a hairline between the outlines of bone and orbit)
    if(X>-40){
      // Where the roof of the optic canal thins to an edge, the dura of the cranial floor turns round it into the sheath of the nerve.
      if(d>2.4)return false;
      const q=sdf(S.cavS,X,Y);if(q<=1.2||q>=7.4||!curveAt(o.nv,X,Y)||cvN<0)return false;
      gOrg='Dura mater';gLab='Dense connective tissue';fibro(x,y,px,0.8,301);return}
    // Under the rounded upper rim the fat of the orbit fills the angle.
    if(d>0.25||X< -88.8||X> -80||sdf(o.orb,X,Y)>0.25)return false;
    gOrg='Orbit';fatLob(x,y,px);return}
  const w=sstep(61.081,65,Y);
  let dep=-d;
  if(w<1){const q=sdf(S.cavS,X,Y);dep=mix(mn(q-1.2,7.4-q),dep,w)}
  if(dep<=0)return false;
  if(X>-49&&X< -37){
    // Behind the suture the roof of the orbit is the lesser wing of the sphenoid. Its edge interlocks with the frontal bone's. Each has a thin cortex there.
    const u=X+47.1+0.24*(Y-104.5)+0.17*sin(Y*4.3)+0.24*(vnoise(Y*2.3,0,1660)-0.5),g=(abs(u)-0.1)*0.94;
    if(u>0)gOrg='Sphenoid bone';
    if(g<=0){gLab='Sphenofrontal suture';fibroL(u*1000,y,px,0.62);return}
    if(g<1.2)dep=sMin(dep,g*2.2,0.3)}
  bone(x,y,px,dep,1.6,0.8,1,o.sh)
}
// The diaphragma sellae: a shelf of dura from the rim of the sella to the top of the dorsum, over the pituitary, open round the stalk. o.top is its upper
// surface. The arachnoid of the cranial floor runs on over it and over the gland in the opening, from which the tissue under the line is nothing.
function diaphragmaSellae(x,y,px,d,o){
  const X=x/1000,Y=y/1000;if(!curveAt(o.top,X,Y))return false;
  // At either end it eases over to the dura of the bone.
  const w=mn(sstep(-18.7,-18,X),sstep(-8.4,-9.1,X)),s=(cvS+o.arc)*1000,n=w<1?mix(sdf(o.bone,X,Y)-0.95,cvN,w):cvN;
  if(n>0)return arachnoidSheet(x,y,px,s,n*1000,0,87,0,1,0.31)?undefined:false;
  gLab='Dense connective tissue';fibro(x,y,px,0.8,301)
}
// A venous channel between the layers of the dura: endothelium and blood.
function duralChannel(x,y,px,d,o){
  const g=-d*1000;
  if(g>3.2){blood(x,y,px);return}
  gLab='Endothelium';oE+=0.47;oH+=0.055;
  if(px<5){const L=o.sh.L*1000,N=Math.round(L/21),p=sarc(o.sh,x/1000,y/1000)*N/o.sh.L,k=floor(p);if(h2(k,N,1661)<0.75)oH+=nucl((p-k-0.5)*L/N,g-1.7,5.2,1.35,1,0,px,1.8,0.2)*det(px,1.5,5)}else oH+=0.2
}
// Great cerebral vein (vein of Galen) and straight sinus. One lumen
// carries the same endothelium across the mouth. The thin wall of the
// free vein is embedded in dura where it enters the tentorium.
function galenicOutflow(x,y,px,d,o){
  const sinus=x>=o.mouth;
  if(d<=0.0032){
    if(sinus)gOrg='Straight sinus';
    if(d<0){blood(x,y,px,px<4&&pathOn('myeloma')?o:null);return}
    return duralChannel(x,y,px,d-0.0032,o)
  }
  const w=o.w/1000;
  if(d>mix(w,o.ext,sstep(o.mouth-1500,o.mouth,x)))return false;
  // The adventitia blends into dura before the inner layers do.
  if(!sinus&&d<=w){
    const t=sstep(o.mouth-550,o.mouth,x+250*d/w);
    if(!t)return vessel(x,y,px,d,o);
    if(t<1){
      const e=oE,h=oH;
      vessel(x,y,px,d,o);
      const ve=oE,vh=oH;
      oE=e;oH=h;fibroD(x,y,px,0.85,o,d*1000);
      oE=mix(ve,oE,t);oH=mix(vh,oH,t);
      if(t>=0.5){gOrg='Tentorium cerebelli';gLab='Dura mater'}
      return
    }
  }
  gOrg='Tentorium cerebelli';gLab='Dura mater';
  fibroD(x,y,px,0.85,o,d*1000)
}

// The prevertebral muscles, from the clivus down the front of the spine, and the retropharyngeal space in front of them. The fibres of a muscle that is
// attached to the clivus pass over into short tendons, some earlier than others.
function prevertebral(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  if(Y<158&&o.bone){
    const b=Y<137?sdf(o.bone,X,Y):Y<146?sdf(S.cavS,X,Y)-7.4:sdf(S.tip,X,Y);
    if(b<2){const v=x*o.sx-y*o.cx,t=0.35+0.95*vnoise(v/240,0,1662)+0.3*det(px,3,12)*(vnoise(v/9,0,1663)-0.5);   // (the fibres and septa pass into the tendon in fingers)
      if(b<t){gLab='Tendon';fibroL(x*o.cx+y*o.sx,v,px,0.86);return}}}
  muscle(x,y,px,o.cx,o.sx)
}
function retropharyngeal(x,y,px,d,o){
  const X=x/1000,Y=y/1000;let m=1e9;
  for(const q of o.mus)m=mn(m,sdf(q,X,Y));
  if(m<0.15){gLab='Prevertebral fascia';fibroL(y,x,px,0.72);return}
  gLab='Loose connective tissue';fibro(x,y,px,0.36,613)
}
// The body of the sphenoid. Over the clivus it eases to the depth by which the rest of the skull is drawn. On its cranial side it carries its own
// dura and arachnoid, because the sella and the dorsum stand away from the outline of the cranial cavity (S.cavS) that the skull goes by.
function sphenoidBone(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  if(Y>134)return false;
  if(d>0){
    // In front the bone thins to an edge between the orbit and the ethmoid. The suture runs on past it.
    if(X< -43?d<0.6&&Y>120:X< -36&&d<0.1){gLab='Periosteum';fibro(x,y,px,0.75,29);return}
    const q=sdf(S.cavS,X,Y),gd=sdf(o.pit,X,Y);
    if(q>=1.25&&gd>1.2&&X<(Y<126?-6:0)&&!(q<7.4&&X>-36&&curveAt(o.nv,X,Y)&&abs(cvN)<3))return false;
    // In front of the sella the membranes go by the skull's outline. They ease over to the bone's own where the sella leaves it.
    const w=sstep(-21,-19.5,X),e=w<1?mix(1.2-q,d,w):d;
    if(e<1.4&&gd>0.02){
      const z=1000*(e-0.95);
      if(z>=0&&arachnoidSheet(x,y,px,1000*(w<1?mix(sarc(S.cavS,X,Y),o.arc+sarc(o.sh,X,Y),w):o.arc+sarc(o.sh,X,Y)),z,0,87,0,1,0.31))return}
    if(e<0.95){gOrg='Dura mater';gLab='Dense connective tissue';fibro(x,y,px,0.8,301);return}
    if(q<0.125)return false;
    gOrg='Meninges';csf(x,y,px);return}
  const w=sstep(134,129,Y);let dep=-d;
  if(w<1){const q=sdf(S.cavS,X,Y);dep=mix(mn(q-1.2,7.4-q),dep,w)}
  if(dep<=0)return false;
  bone(x,y,px,dep,1.6-0.4*w,0.8-0.3*w,1,o.sh)
}
function airSinus(x,y,px,d,o){
  const g=d*1000;
  if(g<0&&(g<-6.5||px>=6)){gLab='Air space';return}
  // Lower than the nasal respiratory epithelium, with fewer goblet cells. Stagger the
  // columnar nuclei above a discontinuous layer of smaller, darker basal cells.
  if(g<30){
    if(g<0){mucResp(sarc(o.sh,x/1000,y/1000)*1000,g,px,x,y,30);return}
    gLab='Respiratory epithelium';
    if(g<1.4){oE+=0.87;return}
    if(px>=4){oE+=0.49;oH+=0.19;return}
    // Integer number of cells on the closed perimeter, so neither row breaks at the origin.
    const N=Math.round(o.sh.L*1000/7.7),p=sarc(o.sh,x/1000,y/1000)*N/o.sh.L;
    const k=floor(p),f=(p-k-0.5)*7.7,w=det(px,0.9,4);
    const gob=h2(k,0,533)<0.06;
    const m=gob?aa(3.2*(1-hyp(f/3.2,(g-9.4)/7.6)),px)*w:0;
    if(m>0.5)gLab='Goblet cell';
    const z=gob?19.5:9.5+8*h2(k,1,533);
    let h=nucl(f+1.6*(h2(k,2,533)-0.5),g-z,2.1,gob?2.5:3.8,1,0,px,1.85,0.35);
    const b=floor(p+0.5),i=b===N?0:b;
    if(g>21&&h2(i,3,533)<0.62)h+=nucl((p-b)*7.7,g-25-2*h2(i,4,533),2.4,2.1,1,0,px,2.05,0.18);
    oE+=0.49+0.03*w-0.44*m;oH+=0.06+mix(0.13,h,w);return}
  if(g<33){gLab='Basement membrane';oE+=0.78;return}
  // The mucoperiosteum rests on a thin bony plate, even over a marrow space.
  if(g>=155){gLab='Cortical bone';boneM(x,y,px);return}
  if(g>=110){gLab='Periosteum';fibro(x,y,px,0.75,29);return}
  gLab='Lamina propria';fibro(x,y,px,0.45,533);
}
// The ciliary body, in the meridional plane (ax: mm in front of the centre of the eye; rho: mm from its axis; at: the angle from straight ahead; w: um inside
// the inner surface of the sclera). A wedge on the sclera, thick in front, where its face looks into the angle of the anterior chamber, and thinning
// backward to the flat part that ends at the retina; from its thick part the ciliary processes reach in towards the edge of the lens.
// Returns um inside it (negative outside) and sets ciP (1 in a process).
let ciP=0,ciQ=0,ciW=0;
const CIP=[8.2,0.06,1000,6.75,7.76,0.02,1350,7,7.32,-0.03,1450,7.4,6.9,-0.07,1300,7.9];   // each process: where it stands (ax), how it tilts, how long it is (um), and where its root lies in the body (rho)
function ciliaryD(ax,rho,at,w,r){
  const H=at<0.8?720+160*sstep(0.66,0.74,at):at<0.97?mix(880,170,sstep(0.8,0.97,at)):mix(170,105,sstep(0.97,1.12,at));
  const ciA=(at-0.657)*r*1000;let dd=sMin(H-w,ciA,90);ciP=ciW=0;
  if(rho<8.2&&ax>6.3&&ax<8.7){
    for(let i=0;i<16;i+=4){
      const L=CIP[i+2],v=(CIP[i+3]-rho)*1000,u=(ax-CIP[i]-CIP[i+1]*v/1000)*1000+26*sin(v/95+i),c=ucap(u,v,150,88,L);
      if(c<=-160)continue;
      if(c>dd-70){
        if(c>dd-30&&v>150)ciP=1;
        // Count the cells down one flank, round the tip and up the other.
        ciW=sstep(-14,65,c-dd);
        ciQ=v>L?80*atan2(u,v-L):(u>0?1:-1)*(PI*40+L-v)}
      dd=sMax(dd,c,70)}}
  return dd;
}
// Three fibres per process. Each starts inside the capsule near the equator
// and ends just inside the fold, so both ends are hidden at every power.
const ZON=[];
for(let i=0;i<16;i+=4)for(let j=-1;j<=1;j++){
  const v=CIP[i+2]-95+j*46,r=CIP[i+3]-v/1000,
    a=CIP[i]+CIP[i+1]*v/1000-0.026*sin(v/95+i)+j*0.055,b=8.17-i*0.065+j*0.077;
  ZON.push(b,(a-b)/(r-4.6),r)}
function zonule(ax,rho,px){
  for(let i=0;i<ZON.length;i+=3)
    if(rho<ZON[i+2]&&abs(ax-ZON[i]-(rho-4.6)*ZON[i+1])*1000<1.3+px*0.5)return true;
  return false;
}
// A single row of nuclei in layer coordinates. In the cornea these
// flatten at both free surfaces and stand upright against Bowman's layer.
function ocularRow(s,g,px,step,a,b,seed){
  const w=det(px,1.3,4.5);
  let h=0;
  if(w>0){
    const k=Math.round(s/step),du=s-step*k-(h2(k,1,seed)-0.5)*(step-2*a)*0.68;
    h=nucl(du,g+(h2(k,2,seed)-0.5)*b*0.48,a,b,1,0,px,1.8,0.26)}
  oH+=mix(PI*a/(step*3),h,w);
}
function eye(x,y,px,d,o){
  const lx=x/1000-o.cx,ly=y/1000-o.cy,ax=-lx,r=hyp(lx,ly),tha=atan2(ly,ax),at=abs(tha),rho=abs(ly),um=-d*1000; // ax: mm anterior of the centre; um: depth below the outer surface
  if(lx>10&&rho<2.55&&opticHead(x,y,px,um,o))return;
  // The outer coat: cornea in front and sclera behind. They meet at the limbus along a slanting line, the sclera overlapping the cornea on the outside;
  // at its inner side lie the trabecular meshwork and the canal of Schlemm, through which the aqueous drains, and behind them the scleral spur.
  const T=mix(560+110*sstep(0.35,0.62,at),800,sstep(0.6,0.78,at));
  if(um<T){
    const lb=0.57+0.07*um/T,cw=sstep(lb+0.03,lb-0.03,at),sA=tha*(r*1000+um);   // cw: 1 in the cornea, 0 in the sclera
    let te=0;
    if(cw>0){te=52*(1+0.45*sstep(0.48,0.6,at))*sstep(0.668,0.625,at);
      if(um<te){gOrg='Eye · cornea';gLab=at>0.585?'Limbal epithelium':'Corneal epithelium';oE+=0.55;oH+=0.1;
        if(um>te-13)ocularRow(sA,te-um-6.5,px,8.6,2.5,3.9,555);
        else if(um<6)ocularRow(sA,um-3,px,18,4.3,1.5,556);
        else if(um<13)ocularRow(sA+7,um-9.5,px,14,3.6,1.9,557);
        else cellsBand(sA,um,px,8,0.93,2.7,1.8,0.3,551,13,te-13,0);
        return}
      if(um<te+12&&at<0.585){gOrg='Eye · cornea';gLab="Bowman's layer";oE+=0.7;return}
      if(at<0.6){
        if(um>T-6){gOrg='Eye · cornea';gLab='Corneal endothelium';oE+=0.5;oH+=0.08;ocularRow(sA,T-um-3,px,19,4.1,1.6,558);return}
        if(um>T-18){gOrg='Eye · cornea';gLab="Descemet's membrane";oE+=0.85;return}}}
    if(at>0.595&&at<0.685){gOrg='Eye · limbus';
      const da=(at-0.636)*r*1000,q=hyp(da/235,(um-(T-195))/30);
      if(q<1&&px<50){if(q>0.8){gLab="Schlemm's canal · endothelium";oE+=0.45;oH+=0.45}else{gLab="Schlemm's canal";oE+=0.02}return}
      const tw=sstep(0.6,0.612,at)*sstep(0.662,0.648,at);
      if(um>T-140*tw){gLab='Trabecular meshwork';   // beams of connective tissue, each wrapped in flat cells, with the spaces between them open to the aqueous
        if(px>10){oE+=0.3;oH+=0.09;return}
        voroB(x,y,13,0.75,731);const bm=line(vB,2.1,px);oE+=0.05+0.62*bm;oH+=0.02+0.5*bm*sstep(0.55,0.8,vnoise(x/4,y/4,732))*det(px,1,4);return}
      if(at>0.655&&um>T-170&&at<0.68){gLab='Scleral spur';fibro(x,y,px,0.92,554);return}}
    let cE=0,cH=0,sE=0,sH=0;
    if(cw>0){cE=0.5*(1+0.1*sin(um*TAU/7)*det(px,1,4));
      // The flattened nuclei of keratocytes lie parallel to the stromal lamellae.
      if(px<5){voro(sA*0.32,um,22,0.9,552);const depth=um-vDy;
        if(depth>te+14&&depth<T-20&&h2(vI,vJ,553)<0.3)cH=nucl(vDx/0.32,vDy,6,1,1,0,px,1.8,0.2)}
      cH=mix(0.005,cH,det(px,1,5))}
    if(cw<1){const e0=oE,h0=oH;fibro(x,y,px,0.88,554);sE=oE-e0;sH=oH-h0;oE=e0;oH=h0}
    oE+=mix(sE,cE,cw);oH+=mix(sH,cH,cw);
    if(cw>0.5){gOrg='Eye · cornea';gLab=cH>0.6?'Keratocyte':'Corneal stroma'}else{gOrg='Eye · sclera';gLab='Sclera'}
    return}
  // The lens: a capsule, thick in front; under it, in front and round the edge, one layer of epithelium; and the fibres. At the edge the epithelial
  // cells lengthen into fibres, and the nuclei of the youngest fibres trail inward and forward from there in an arc (the bow).
  const lq=hyp((ax-7.8)/2,ly/4.6);
  if(lq<1){gOrg='Eye · lens';const lu=(1-lq)*lq/hyp((ax-7.8)/4,ly/21.16)*1000,tc=mix(5,15,sstep(7.3,8.3,ax)),sL=atan2(rho,ax-7.8);   // lu: um below its surface; sL: the angle round the lens from its front pole
    if(lu<tc){gLab='Lens capsule';oE+=0.8;return}
    if(lu<tc+11&&ax>7.48){gLab='Lens epithelium';oE+=0.5;oH+=0.12+mix(0.35,nucl(lu-tc-5.5,(sL*3300)-9.5*Math.round(sL*3300/9.5),3.2,3,1,0,px,1.8,0.4),det(px,1.5,5));return}
    gLab='Lens fibres';oE+=mix(0.66,0.76,sstep(0.8,0.45,lq))*(1+0.07*sin(lq*130)*det(px,1,5));
    if(px<6&&ax>7.3&&ax<8.5){const lb2=22+340*sstep(7.42,8.4,ax),g=lu-lb2;   // the bow
      if(abs(g)<34){const q=sL*4300+g*1.3,k=Math.round(q/15);if(h2(k,7,733)<0.8)oH+=nucl(g-16*(h2(k,8,733)-0.5),q-k*15,1.6,4.4,1,0,px,1.7,0.3)*sstep(8.42,8.2,ax)*det(px,2,6);gLab='Lens fibres (bow)'}}
    return}
  // iris: a thin diaphragm resting on the lens, thickest at the collarette, tapering to its root on the ciliary body and to a rounded pupillary margin
  const it=mn(1,mx(0,(rho-1.7)/4.9)),iT0=(0.27+0.27*Math.exp(-(it-0.28)*(it-0.28)/0.09))*(1+0.16*(vnoise(rho*5.5,ly>0?3:9,567)-0.5)),iMid=9.7-1.25*Math.pow(it,1.5)+iT0*0.5;
  // The anterior face of the wedge stops at the angle. Its folds extend
  // well in front of that plane, as far inward as the posterior chamber.
  const w=um-T;
  let dc=at<1.14&&(at>0.64||rho>5.5&&ax>6.3&&ax<8.7)?ciliaryD(ax,rho,at,w,r):-1e9;
  if(rho>1.7&&rho<6.95&&ax>7.9&&ax<10.5){
    const cap=rho<1.98?sqrt(1-(1.98-rho)*(1.98-rho)/0.0784):1,half=iT0*cap*500,gm=(ax-iMid)*1000;let gp=gm+half,ga=half-gm;   // um from the mid-plane, the back surface and the front surface
    // The iris is rooted in the stroma. Round both recesses, counting the
    // pigment layer from the exposed back face only, never through the root.
    const iris=mn(gp,ga)>dc;
    if(rho>5.9&&dc>-140){
      dc=sMax(dc,mn(gp,ga),130);
      if(gm<0)gp=dc;else ga=dc}
    if(ga<24&&rho>3&&rho<5&&pathOn('lisch')&&lischNodule(x,y,px,ly,ga))return;
    if(iris&&gp>0&&ga>0){gOrg='Eye · iris';
      const pigment=mix(46,30,sstep(6.28,6.47,rho));
      if(gp<pigment||rho<1.722){gLab='Iris pigment epithelium';oE+=0.4;oK+=1.3-0.4*sstep(6.28,6.47,rho);oY+=0.6;return}                                 // it curls round the pupillary margin
      // The meridional cut runs along the radial dilator and across
      // the circular sphincter at the pupillary margin.
      if(gp<60&&it>0.16&&rho<6.25){gLab='Dilator pupillae';oE+=0.8;oH+=0.06;ocularRow(ly*1000,gp-53,px,41,7.5,1.65,575);return}
      const sq=hyp((rho-2.35)/0.5,(gm+0.1*iT0*1000)/(0.2*iT0*1000));
      if(sq<1){gLab='Sphincter pupillae';smusX(x,y,px);return}
      gLab='Iris stroma';
      if(px<8){voro(x,y,95,0.85,568);const R=7+7*h2(vI,vJ,569),gc=gm+vDx;                                                  // small thick-walled vessels, each wholly inside the stroma
        if(h2(vI,vJ,570)<0.55&&half-gc>R+26&&gc+half>R+66&&vF<R&&hyp((rho-2.35)/0.5,(gc+0.1*iT0*1000)/(0.2*iT0*1000))>1.25){gLab='Iris vessel';
          if(vF>R-3.4){oE+=0.7;oH+=0.25}else if(px<5)oR+=rbcM(x,y,px,571,0.7)*1.3;else oR+=0.5;return}}
      const bl=sstep(30,8,ga);                                                                                             // the anterior border layer: denser, more pigmented
      oE+=0.3+0.2*bl+0.08*(vnoise(x/40,y/40,572)-0.5);oY+=(0.3+0.5*bl)*sstep(0.45,0.7,vnoise(x/14,y/14,555));
      cellsBand(ly*1000,gp,px,15,0.45+0.3*bl,2.3,1.8,0.3,556,62,half*2-3,0);return}}
  if(at<1.14){ // the ciliary body, then the chambers
    if(dc>0){gOrg='Eye · ciliary body';
      if(dc<30&&ax<8.55){ // two layers of epithelium on every surface that faces the aqueous or the vitreous: the inner one clear, the outer one pigmented
        const clear=dc<15;
        gLab=clear?'Ciliary epithelium (non-pigmented)':'Ciliary epithelium (pigmented)';
        oE+=0.45;
        const mel=clear?sstep(8.32,8.43,ax)*sstep(6.26,6.47,rho):1;
        oK+=0.9*mel;oY+=0.5*mel;
        let h=0.22;
        if(px<5){
          const t=(ciW>0?ciQ:0)+(clear?0:4),k=Math.round(t/10),u=t-k*10;
          const v=dc-(clear?6.6:23)+2.1*(h2(k,3,734)-0.5);
          // At the bases the two sides of a valley meet. Keep the row
          // here too, with irregular spacing on the flat part.
          const dots=ciW<1?1.15*sstep(4.4,2.4,abs(dc-(clear?6.6:23)))*sstep(0.32,0.7,vnoise(x/5,y/5,734)):0;
          h=mix(h,mix(dots,nucl(u,v,3.05,3.7,1,0,px,1.55,0.32),ciW),det(px,1,5));
          oE+=ciW*0.1*line(5-abs(u),0.7,px)*det(px,1,4)}
        oH+=0.08+h;return}
      if(ciP||at>0.9||w>0.62*sstep(0.9,0.74,at)*(dc+w)){gLab=ciP?'Ciliary process':'Ciliary body · stroma';
        // Test the centre of each capillary against the lining, so it is
        // either entirely inside the fold or entirely absent.
        if(px<10){
          voro(x,y,42,0.55,735);
          if(vF<9&&h2(vI,vJ,736)<0.6){
            const a=ax+vDx/1000,b=abs(ly-vDy/1000),t=atan2(b,a),u=-sdf(o.sh,o.cx-a,o.cy-b)*1000-mix(560+110*sstep(0.35,0.62,t),800,sstep(0.6,0.78,t));
            const z=ciliaryD(a,b,t,u,hyp(a,b));
            if(z>44&&a<8.39&&t<1.138&&(ciP||t>0.9||u>0.62*sstep(0.9,0.74,t)*(z+u)+26)){
              gLab='Capillary';if(vF>7.4){oE+=0.3;oH+=0.5}else{oE+=0.06;oR+=rbcM(x,y,px,737,0.75)*1.3}return}}}
        oE+=0.32+0.08*(vnoise(x/40,y/40,738)-0.5);oY+=0.3*sstep(0.5,0.75,vnoise(x/12,y/12,739));cellsN(x,y,px,13,0.4,2.3,1.9,0.25,740);return}
      gLab='Ciliary muscle';smusF(x,y,px,0);return}
    gOrg='Eye';
    if(px<12&&rho>4.4&&rho<6.8&&ax>6.55&&ax<8.5&&zonule(ax,rho,px)){
      gLab='Zonular fibres';oE+=0.5*det(px,2,12);return}
    const z=ax-7.25+0.34*mx(0,rho-4.6);
    if(z>0&&rho<7.6){
      gLab=ax>(rho>1.7?iMid:9.75)?'Anterior chamber (aqueous)':'Posterior chamber (aqueous)';
      oE+=mix(0.015,0.03+0.02*vnoise(x/900,y/900,566),sstep(0.8,0,z));return}
    gLab='Vitreous body';oE+=0.03+0.02*vnoise(x/900,y/900,566);return}
  const chT=905+95*sstep(1.14,1.22,at);   // (the choroid thickens from the thin stroma of the ciliary body that it continues)
  if(um<chT){gOrg='Eye · choroid';gLab='Choroid';
    if(px<10){voro(x,y,60,0.9,557);if(h2(vI,vJ,558)<0.5&&vF<14){gLab='Choroidal vessel';oR+=px<5?rbcM(x,y,px,559,0.8)*1.3:0.7;return}}
    oE+=0.35;oY+=0.55;oK+=0.25*sstep(0.4,0.7,vnoise(x/6,y/6,560));return}
  const rf=mx(0.14,sstep(1.14,1.27,at));   // (the retina begins thin at the ora serrata, where the flat part of the ciliary body ends)
  if(um<chT+250*rf){gOrg='Eye · retina';const v=(chT+250*rf-um)/rf; // um from the inner surface, as it would be in the full thickness
    const t=tha*(r*1000-v*rf); // distance along the retina, measured at its inner surface so the layers are not sheared
    if(v>186&&pathOn('fap')&&fapFundus(t,v,px))return;
    if(v>235){gLab='Retinal pigment epithelium';
      // Nuclei basal, most of the melanin apical against the photoreceptors.
      const grain=px<4?(vnoise(t/2.5,v/2.5,576)-0.5)*det(px,0.5,4):0;
      oE+=0.45;oY+=0.9;oK+=0.44+0.25*sstep(246,238,v)+0.5*grain;
      ocularRow(t,v-244,px/rf,15,3.2,2.6,577);return}
    // the layers share one eosin profile that eases from each into the next, and a nucleus is drawn only where it fits whole inside its own layer
    let E=0.36*(1+0.2*(vnoise(t/30,v/4,565)-0.5)*det(px,1,6));
    E=mix(E,0.36,sstep(22,26,v));E=mix(E,0.42*(1+0.1*(vnoise(x/3,y/3,563)-0.5)*det(px,0.6,3)),sstep(43,47,v));E=mix(E,0.25,sstep(83,87,v));
    E=mix(E,0.4,sstep(118,122,v));E=mix(E,0.25,sstep(133,137,v));E=mix(E,0.4*(1+0.25*sin(t*TAU/2.2)*det(px,0.5,1.6)),sstep(183,187,v));oE+=E;
    gLab=v>185?'Photoreceptor segments':v>135?'Outer nuclear layer':v>120?'Outer plexiform layer':v>85?'Inner nuclear layer':v>45?'Inner plexiform layer':v>24?'Ganglion cell layer':'Nerve fibre layer';
    const end=at>2.9&&rho<1.42?opticEdge(1000*rho)+1:0; // keep whole nuclei at the disc margin
    if(v>129&&v<191)cellsBand(t,v,px,5.6,0.95,2.3,2.2,0.05,561,mx(135,end),185,0);
    else if(v>79&&v<126)cellsBand(t,v,px,6.4,0.9,2.5,2,0.15,562,mx(85,end),120,0);
    else if(v>18&&v<51)cellsBand(t,v,px,17,0.6,4,1.2,0.9,564,mx(24,end),45,0);
    return}
  gOrg='Eye';gLab='Vitreous body';oE+=0.03+0.02*vnoise(x/900,y/900,566);
}
// From the apex of the prostate to the navicular fossa. The prostatic
// urothelium gives way to a non-ciliated columnar lining. Nuclei at
// different heights, with smaller darker cells along the basement membrane.
function urethralColumn(t,g,px,x,y,te){
  // Preserve the vascular lamina propria under the old 64 µm lining.
  // Between that depth and the new basement membrane, continue its fibres.
  if(g>=64){mucUro(t,g,px,x,y,260);return}
  if(g>=te){gLab='Lamina propria';fibro(x,y,px,0.5,577);return}
  gLab='Pseudostratified columnar epithelium';
  const c=floor(t/6.25),u=t-(c+0.5)*6.25,h=h2(c,1,574),v=te-g,w=det(px,1.5,5);
  let hn=0;
  if(w){
    const k=h2(c,2,574),f=u+0.82*(h-0.5);
    const d=g-te*(0.245+0.23*k);
    hn=nucl(f,d,2.01+0.37*h,3.65+0.74*k,1,0,px,1.75,0.44);
    if(v<8&&h2(c,3,574)<0.86){
      hn=nucl(f,v-3.9-1.4*(h-0.5),2.05,2.65,1,0,px,2,0.24);
      if(nM>0.5)gLab='Basal cell'}
    else if(v>=8&&h2(c,4,574)<0.63)hn=mx(hn,nucl(u,v-10.8-1.4*k,2.12,2.75,1,0,px,1.8,0.36))}
  oE+=0.46+0.1*sstep(0,te,g)+w*(0.1*(h-0.5)-0.1*line(3.125-abs(u),0.35,px));
  oH+=0.065+mix(0.2,hn,w);
  if(immuneStain)uroMark(v<8?0:1,h2(c,5,574),hn?mn(1,hn):0,w);
}
// Female urethra. A short urothelial segment continues from the
// bladder. A variable length of columnar lining gives way to stratified
// squamous epithelium towards the vestibule. Count from either end of
// the closed outline so both joins fall between cells on both walls.
function femaleUrethralLining(t,g,px,x,y,tm){
  if(g<0){gLab='Lumen';return}
  const z=mn(t-11750,98400-t);
  if(z<0){mucUro(t,g,px,x,y,tm,null,0,0.85*sstep(0,-45,z));return}
  const d=mn(t-21400,88625-t);
  if(d<0){urethralColumn(t,g,px,x,y,38+26*sstep(200,0,z));return}
  sqJ=esoK*(38+(124+19*sin(TAU*t/270+2*vn1p(t/700,80,391)))*sstep(0,490,d));
  const sq=squamous(t,g,px);sqJ=0;
  if(!sq){gLab='Lamina propria';fibro(x,y,px,0.5,577)}
  else{ // Compensate for the darkening as squamous nuclei are averaged.
    const a=sstep(0.5,4,px)*det(px,4,8);oH-=0.052*a;oE-=0.038*a}
}
// Small thin-walled veins form the subepithelial plexus. Count along
// the wall so an obliquely cut vein is long in the direction of the
// urethra. Omit the profile altogether if its wall would be cut.
function femaleUrethralPlexus(x,y,px,g,t){
  if(y<897000||y>930000)return false;
  gLab='Submucosa';
  const w=detL(px,52,240);
  if(w>0){
    const s=1000*sarc(tbO.sh,x/1000,y/1000);
    voro(s/1.55,g,225,0.68,584);
    const i=vI,j=vJ,dx=vDx,dy=vDy,r=vF;
    if(r<94&&h2(i,j,585)<0.83){
      const R=mn(51+43*h2(i,j,586),cellInr(i,j,225,0.68,584)-5),
        centre=mn(s-1.55*dx,110100-s+1.55*dx);
      if(r<R&&g-dy>R+4&&g-dy<t-R-4&&centre>10500&&centre<43000){
        // Let some profiles be partly collapsed and vary their inclination.
        const k=0.62+0.38*h2(i,j,588),a=h2(i,j,589)-0.5,c=cos(a),sn=sin(a),
          u=c*dx+sn*dy,v=(c*dy-sn*dx)/k;
        const b=hyp(u,v);
        if(b<R){vesselRing(x,y,px,u,v,b,R,4+R*0.055,i*5+j);gLab='Urethral venous plexus'}}}}
  if(gLab==='Submucosa'&&w>0)fibro(x,y,px,0.4,161);
  // The thin veins disappear into a slightly redder band when they
  // cease to resolve. Fade this too at the scale of the entire wall.
  if(w<1){const f=detL(px,280,600);
    oE=mix(0.39-0.04*f,oE,w);oH=mix(FIBH+0.01*f,oH,w);oR=mix(0.09*f,oR,w)}
  return true
}
// The circular striated fibres of both external sphincters are seen
// in cross section in the sagittal plane. As in the esophagus, account
// for the small area occupied by nuclei and endomysium as they fade.
function externalUrethralSphincter(x,y,px){
  muscleX(x,y,px);
  oE-=0.052*(1-det(px,0.5,5))+0.071*(1-det(px,5,23));
  oH-=0.037*(1-det(px,2,6));
  gLab='External urethral sphincter'
}
// In the male it surrounds the membranous urethra. Along either border of
// the coat, w um thick, a fiber is drawn whole or gives way to collagen.
function membranousSphincter(x,y,px,g,w,o,tm){
  if(px<12&&mn(g,w-g)<70){
    voro(x,y,52,0.8,477);
    const q=1000*sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)-tm;
    if(mn(q,w-q)<31){gLab='Interstitial connective tissue';fibro(x,y,px,0.45,0);return}}
  externalUrethralSphincter(x,y,px)
}
// The striated rhabdosphincter wraps the mid-urethra, outside the
// smooth muscle. Keep each fibre whole as the cuff thins at its ends.
function femaleUrethralCuff(x,y){
  return sstep(898000,904000,y)*sstep(924000,917000,y)*(490+135*(vnoise(x/260,y/260,587)-0.5))
}
function femaleUrethralMuscle(x,y,px,g,w,o,tm,s){
  if(y>897000&&y<925000&&g>0.32*w){
    voro(x,y,52,0.8,477);
    const X=x-vDx,Y=y-vDy,q=1000*sdf(o.sh,X/1000,Y/1000)-tm;
    if(q<w-63&&q>w-63-femaleUrethralCuff(X,Y)){
      externalUrethralSphincter(x,y,px);return}}
  // The smooth muscle ends inside the cuff. Its bundles round off there.
  const k=sstep(893000,898000,y)*sstep(929000,924000,y);
  mbSh=o.sh;detrusor(x,y,px,y<897000?'Urethral sphincter':'Smooth muscle',o.weave,g,w-g-(k?k*(63+femaleUrethralCuff(x,y)):0))
}
function mucUrethra(t,g,px,x,y,tm){
  if(g<0){gLab='Lumen';return}
  // End on a whole umbrella cell on each side just below the apex.
  // Arc lengths go up on one side of the wall and down on the other.
  const z=mn(t-31350,107800-t);
  if(z<0){mucUro(t,g,px,x,y,tm,null,0,0.85*sstep(0,-30,z));return}
  urethralColumn(t,g,px,x,y,38+26*sstep(200,0,z));
}
// The longitudinal section of the bulb and the section along the shaft
// overlap for 10 mm. Carry one count of cells along each wall, and one
// depth, by the time the outline of the shaft takes over from the body.
function urethralArc(s,side){return (side>0?58.2+s:80.65-s)*1000}
function penileLining(x,y,px,t,g,widen){
  if(g<0){gLab='Lumen';return}
  if(px<20)urethralColumn(t,g,px,x,y,38);
  // Mean light of lining and stroma. As the latter widens in the shaft,
  // the nuclear row makes a smaller contribution to the whole band.
  const w=det(px,7,20);
  if(w<1){oE=mix(0.456,oE,w);oH=mix(0.05-0.016*widen,oH,w);oR*=w;if(px>=20)gLab='Mucosa'}
}
// At the meatus, depth is measured from both the lumen and the surface
// of the glans. The two walls round a lip rather than cutting each other.
function urethralMouth(x,y,px,a,t,g,ep,dep,side){
  const z=dep-g,d=sMin(g,dep,680);
  if(d<0){gLab='Lumen';return}
  if(z<-490){skin(x,y,px,d,x/1000,y/1000,0,a.sh,600);return}
  const q=t+side*g*sstep(2200,680,dep),k=sstep(670,-490,z);
  let j=ep+0.15*(ep-38)*sin(q/63+2*vnoise(q/475,1,577));
  if(k){
    const s=sarc(a.sh,x/1000,y/1000)*1000;
    j=mix(j,skinProfile(s,y/1000,0,false,px),k);
    const sc=skSC*sstep(0,-490,z);
    if(d<sc){gOrg='Skin';gLab='Stratum corneum';cornified(s,d,0,px);return}}
  if(d<j){
    // Let each layer settle to the mean light of the fine nuclei.
    const w=det(px,1,5),basal=j-d<9;
    if(w){sqJ=j;squamous(q,d,px);sqJ=0}
    if(w<1){
      if(!w)gLab='Stratified squamous epithelium';
      oH=mix(basal?0.68:0.25,oH,w*w);
      oE=mix(basal?0.43:mix(0.53,0.22,sstep(0.75,0.3,d/j)),oE,w);
      oY+=(basal?0.03:0.014)*(1-w)}
    return}
  gLab='Lamina propria';fibro(x,y,px,mix(0.5,0.74,k),577);
}
function penisBody(x,y,px,a,dep=1e6){ // inside the skin of the penis: coordinates along and across its axis. a.root: the part inside the body, where only the two corpora are drawn
  gOrg='Penis';
  if(!curveAt(a.cv,x/1000,y/1000)){if(a.root)return false;gLab='Loose connective tissue';fibro(x,y,px,0.4,571);return}
  const c=a.cv,L=c.L;let s=cvS,n=cvN;
  if(s>L-3.5){const m=c.pts.length,ex=c.pts[m-2],ey=c.pts[m-1],ux=ex-c.pts[m-4],uy=ey-c.pts[m-3],ul=hyp(ux,uy),dx=x/1000-ex,dy=y/1000-ey,se=L+(dx*ux+dy*uy)/ul,w=sstep(L-3,L-1,se);
    s=mix(s,se,w);n=mix(n,(dx*uy-dy*ux)/ul,w)} // towards and past the end of the course, carry straight on
  const e=L-s; // mm short of the end of the course; the glans is roughly the last 19
  // The corpus cavernosum ends in a rounded tip buried in the glans. The corpus spongiosum flares out round it to become the glans, and the urethra
  // runs on through it, drifting towards the middle and widening into the fossa navicularis, where its lining turns squamous.
  const dc=abs(n+3.6),qc=s<7?hyp(dc/5.3,(7-s)/6.6):e>=20?dc/5.3:e>14?hyp(dc/5.3,(20-e)/6):9;   // (rounded at its root as at its tip)
  if(qc<1){gOrg='Corpus cavernosum';if(qc>0.81){gLab='Tunica albuginea';fibro(x,y,px,0.9,573);return}cavernous(x,y,px,'Erectile tissue',5300*(0.81-qc));return}
  // The corona: the hind edge of the glans slants from the back of the shaft, where it reaches furthest up, forward to the frenulum, and is rounded where
  // it meets the skin. glT is how far (mm) a point lies short of that edge.
  const gq=mx(0,-n-4),glT=e+0.45*n-1-0.03*gq*gq,gu=c01((25-glT)/10),fl=gu*gu*(3-2*gu),ws=3.4+36*fl*fl;
  const axis=n-(5.6-4.1*sstep(21,5,e)),dsp=hyp(axis,s<3.2?3.2-s:0);   // (at its root it rounds off into the bulb)
  if(dsp<ws){const gl=e<19||dsp>3.4;gOrg=gl?'Glans penis':'Corpus spongiosum';
    // The navicular fossa widens in the glans, then narrows to the meatus.
    const widen=sstep(9,18,s),lum=mix(mix(0.45,0.62+0.22*sin(s*1.3),widen),0.89,sstep(14,4,e))-0.27*sstep(-4,-12,e);
    const g=(dsp-lum)*1000,sq=sstep(10,6,e),ep=38+207*sq;
    if(sMin(g-ep-mix(222,550,widen),dep-1350,780)<0&&!(a.root&&s<8)){
      gOrg='Penile urethra';
      const side=axis<0?1:-1,t=urethralArc(s,side);
      // Begin the squamous lining at a cell margin, 10 mm before the
      // end of the curve. Start its own basal row exactly there.
      const end=6.25*Math.round(urethralArc(L-10,side)/6.25);
      if(side*(t-end)<0)penileLining(x,y,px,t,g,widen);
      else urethralMouth(x,y,px,a,t-end,g,ep,dep,side);
      return}
    const margin=ws<5.5?ws-dsp-0.4:(ws-dsp)/hyp(1,43*fl*gu*(1-gu))-0.3;
    if(margin<0){gLab='Tunica albuginea';fibro(x,y,px,0.8,575);return}   // (round the corpus spongiosum, and along the corona)
    cavernous(x,y,px,gl?'Corpus spongiosum':'Erectile tissue',mn(margin*1000,g-ep-mix(222,550,widen)));return}
  if(a.root&&!(s>0.5&&(qc<1.16||dsp<ws+0.85*sstep(0.5,3.5,s))))return false;   // in the root the fascia is only a thin sheath round each corpus
  gLab="Buck's fascia";fibro(x,y,px,0.5,576);
}
function penisWall(x,y,px,dS,a){
  let dep=-dS*1000;
  const onAxis=dep<2600&&curveAt(a.cv,x/1000,y/1000);
  if(onAxis&&cvN<-7){ // the coronal sulcus: a groove in the skin on the back of the shaft, just behind the corona
    const u=(a.cv.L-cvS-27.3)/0.85;dep-=1150*exp(-u*u)*sstep(-7,-10,cvN);
    if(dep<0){gOrg='Penis';gLab='Coronal sulcus';return}}
  // Only the tip needs the opening of the urethra through the surface.
  if(y>993000&&abs(x+94500)<4000)return penisBody(x,y,px,a,dep);
  // Dartos of the shaft tapers out at the corona. On the glans the
  // connective tissue under the surface continues down to erectile tissue.
  let dermis=950;
  if(onAxis&&dep<1350&&y>950000){
    const q=mx(0,-cvN-4),edge=a.cv.L-cvS+0.45*cvN-1-0.03*q*q;
    dermis+=400*sstep(20,16,edge)}
  if(dep<dermis){skin(x,y,px,dep,x/1000,y/1000,false,a.sh,600);return}
  if(dep<1350){gOrg='Penis';detrusor(x,y,px,'Dartos fascia',a.weave||(a.weave=dartosWeave(135,0.438,4.2,a.sh)),dep-dermis,1350-dep);return}
  penisBody(x,y,px,a);
}
// The outline of the breast closes inside the trunk, whose own wall takes over along the line where both outlines are equally far. brBack: um from a
// point to that line. The breast ends before it, and the retromammary fat behind it is one with the fat of the chest wall. (Nothing is that near in front.)
function brBack(x,y){return x<-97000?1e9:500*(sdf(PL[1].body,x/1000,y/1000)-sdf(npO.sh,x/1000,y/1000))}
// Does a lobule or duct of radius r about (x,y) lie clear of the dermis and of the back of the breast?
function brWhole(x,y,r){return brBack(x,y)>r+290&&-1000*sdf(npO.sh,x/1000,y/1000)>brDermis(x,y)+r&&(!pathOn('idc-tnbc')||tnClear(x,y,r))}
// The depth of the dermis: the uneven line that wallLayers draws, 0.4 mm nearer the surface over most of the breast.
function brDermis(x,y){return 1900+400*sstep(3400,0,brBack(x,y))+260*(vnoise(x/900,y/900,203)-0.5)}
function breastWall(x,y,px,dS,a){
  const dep=-dS*1000;
  if(npO&&nipDuct(x,y,px,dep))return;   // the lactiferous ducts, wherever they run
  // Each fat cell at the lower edge of the dermis is whole or absent, as in the wall of the trunk.
  const jz=dep<3000?brDermis(x,y):1900;let der=dep<jz;
  if(px<30&&abs(dep-jz)<150){fatPatch(x,y);der=-sdf(a.sh,fcX/1000,fcY/1000)*1000<brDermis(fcX,fcY)}
  if(npO&&nipple(x,y,px,dep,a,der))return;   // the nipple and the areola
  if(der){skJz=1;skin(x,y,px,dep,x/1000,y/1000,false,a.sh,1900);skJz=0;return}
  brUnder=dep-jz;breast(x,y,px);
}
// ----- the peritoneal cavity -----
// In a section the peritoneal cavity is a slit: two serous surfaces face each other across a gap of a few um, each a single layer of flattened
// mesothelial cells on a thin layer of loose collagen. It runs between the folds of peritoneum that hold fat (the omenta and the mesenteries),
// round each loop of bowel except where its mesentery reaches it, over the viscera that the peritoneum covers, and along the wall, which the
// parietal peritoneum lines. Each region of the fat is an organ of its own drawn by periF, and all of them share the plane's slits (o.pc):
//   cav: the whole region the fat can fill;
//   sl: slits between two folds, each a course (mkCurve) whose ends lie inside an organ or the wall, with the box it can show in (bx, mm);
//   os: the surfaces of organs that face the cavity: {sh: the organ's outline, T: mm from it to the organ's outer surface (or a function of
//       X,Y), m(X,Y): how far open the slit beside it is, 0 to 1, bx};
// and each region its own: o.pe(X,Y), how far open the slit along its edge with the wall is (none where the region is attached to the wall).
// A slit closes, narrowing to nothing, where the fold it runs along becomes attached. Fat cells beside a slit end at its collagen.
// From far off a slit is a line of its mean tone, its own width or half a pixel, whichever is wider, as the fissures of the lungs are.
const PWG=12,PWM=2.5,PWC=10,PWB=PWG+PWM+PWC;   // um: half the gap, the mesothelium, the collagen under it; PWB: half the width of a slit
const PWE=0.206,PWH=0.035;   // the slit from far off: the stain that gives the mean light of its gap, mesothelium and collagen (measured)
// For each tile, the slits that can reach it: those whose distance from its centre (a lower bound, read off their grids, less the grids' error) is within
// the tile's reach (R, as cull gives it) and a slit's own (as periF counts it, at the tile's pixel size). Organ surfaces whose depth varies (T a function) are kept.
function periCull(o,cx,cy,R,px){
  if(!(px>0)){o.pxC=-1;return}
  const r=R+(mx(PWB,px*0.5)+px+2*PWB)/1000,P=o.pc,S=o.pcS,O=o.pcO,St=o.pcSt||(o.pcSt=[]),Ot=o.pcOt||(o.pcOt=[]);let n=0;
  o.pxC=px;o.peT=o.pe&&-sdf(P.cav,cx,cy)-2*P.cav.h<=r?o.pe:null;
  for(let i=0;i<S.length;i++){const c=S[i];if((curveAt(c,cx,cy)?abs(cvN):c.band)-2*c.h<=r)St[n++]=c}St.length=n;n=0;   // (beyond its grid a curve is further than its band)
  for(let i=0;i<O.length;i++){
    const c=O[i],b=c.bx;
    if(cx+r<b[0]||cx-r>b[2]||cy+r<b[1]||cy-r>b[3])continue;
    if(c.gap||typeof c.T!=='number'||abs(sdf(c.sh,cx,cy)-c.T)-2*c.sh.h<=r)Ot[n++]=c}Ot.length=n;
}
function periF(x,y,px,d,o){
  const X=x/1000,Y=y/1000,P=o.pc,dc=P.cav===o.sh?d:sdf(P.cav,X,Y);if(dc>o.ext)return false;
  const R=(px<16?PWB:mx(PWB,px*0.5))+px;   // how near a slit must be to show here, um
  let best=R,f=0,m=1,k=0,s=0,kc=null;   // the nearest slit near enough: um from its middle, how far open, kind (0 between folds, 1 beside an organ, 2 along the wall), um along it
  const T=px<=o.pxC;   // (the lists culled for this tile hold every slit that can reach it)
  if(T?o.peT:o.pe){const q=-dc*1000;if(q<R+2*PWB){const w=o.pe(X,Y);if(w>0){const v=q-PWB*w,e=abs(v)-PWB*w;if(e<best){best=e;f=v;m=w;k=2}}}}
  const S=T?o.pcSt:o.pcS;
  for(let i=0;i<S.length;i++){const c=S[i];if((c.sex!==undefined&&c.sex!==gSex)||X<c.bx[0]||Y<c.bx[1]||X>c.bx[2]||Y>c.bx[3])continue;
    if(!curveAt(c,X,Y)||cvS<=0||cvS>=c.L)continue;const v=cvN*1000,e=abs(v)-PWB;if(e<best){best=e;f=v;m=1;k=0;s=cvS*1000}}
  const O=T?o.pcOt:o.pcO;
  for(let i=0;i<O.length;i++){const c=O[i];if((c.sex!==undefined&&c.sex!==gSex)||X<c.bx[0]||Y<c.bx[1]||X>c.bx[2]||Y>c.bx[3])continue;
    const d0=sdf(c.sh,X,Y),q=(c.gap?c.gap(X,Y,d0):d0-(typeof c.T==='number'?c.T:c.T(X,Y)))*1000;
    if(q>R+2*PWB)continue;
    const w=c.m(X,Y);if(w<=0)continue;const v=q-PWG*w,e=abs(v)-PWB*w;if(e<best){best=e;f=v;m=w;k=1;kc=c}}
  if(best>=R){if(P.front&&dc>-0.07&&px<30&&x<-70000&&!o.pe&&abwOut(x,y,px,dc*1000))return;fatLob(x,y,px);return}   // (the front of the abdomen has no peritoneum there)
  const a=abs(f),g=PWG*m,me=(PWG+PWM)*m,B=PWB*m,e0=oE,h0=oH;
  if(px>=16){ // from far off: a line of the slit's mean tone over the fat
    const c=line(f,mx(B,px*0.5*m),px);fatLob(x,y,px);if(c<=0)return;
    oE=e0+mix(oE-e0,PWE,c);oH=h0+mix(oH-h0,PWH,c);if(c>0.5)gLab='Peritoneum';return}
  if(k===2)s=sarc(P.cav,X,Y)*1000;else if(k===1)s=kc.sh.cs?sarc(kc.sh,X,Y)*1000:X*700+Y*700;   // (um along the slit, for its texture: wanted only from near)
  const cg=line(f,g,px),c1=line(f,me,px),c2=line(f,B,px),cm=c1-cg,cc=c2-c1,cf=1-c2;
  let fE=0,fH=0,lab='';
  if(cf>0){fatLob(x,y,px,a-B);fE=oE-e0;fH=oH-h0;lab=gLab;oE=e0;oH=h0}
  if(cm+cc>0){cgUp=a-me;cgLow=B-a;fibFit=true;fibroL(s,mx(0,a-me),px,0.45);fibFit=false;cgUp=cgLow=1e9;const cE=oE-e0,cH=oH-h0;oE=e0;oH=h0;fE=fE*cf+cE*(cm+cc);fH=fH*cf+cH*(cm+cc);
    if(cm>0){let h=0.5;   // the mesothelium: flat cells, each with a flat nucleus along the surface (from far off, their mean)
      const w=det(px,2,5);if(w>0){const sd=f<0?1:0,u=s/24+(sd?0.5:0),i=floor(u),du=(u-i-0.5)*24+5*(h2(i,sd+7*k,991)-0.5);
        h=mix(h,0.06+nucl(du,a-(g+me)/2,4.2,0.85,1,0,px,1.9,0.2),w)}
      fH+=h*cm}}
  else{fE*=cf;fH*=cf}
  oE=e0+fE;oH=h0+fH;
  const top=mx(mx(cg,cm),mx(cc,cf));
  gLab=top===cg?'Peritoneal cavity':top===cm?'Mesothelium':top===cc?(o.parietal||k===2&&f<0?'Parietal peritoneum':'Serosa'):lab;
}
// How thick the fat under the skin is in the midline, um, before it is made uneven (no step where one region's fat meets the next).
function sagFat(X,Y){return mix(mix(1700,mix(6500,7000,sstep(15,45,X)),sstep(215,300,Y)),5500,sstep(870,920,Y))}
function sagWall(x,y,px,dB){
  if(gWs&&gWs.wall){gWs.wall(x,y,px,dB,gWs);return}   // a part of the body redrawn with an outline of its own
  const X=x/1000,Y=y/1000;
  if(X<-84&&Y>91&&Y<111&&sdf(bwO.sh,X,Y)<0.4){browWall(x,y,px,-dB*1000,X,Y);if(gOrg==='Skin'&&PL[1].body.hz[gSex][mn(PL[1].body.hz[0].length-1,(sarcR*4)|0)]===6)gOrg='Eyebrow';return}   // the eyebrow
  let ft=sagFat(X,Y);
  if(X<-60&&Y>ABW0&&Y<ABW1){ // the rectus abdominis in its sheath
    ft=abwFat(X,Y);abwG=-dB*1000-2300-ft;
    wallLayers(x,y,px,-dB*1000,X,Y,false,PL[1].body,2300,ft,abwDeep,-400);return}
  ft*=0.8+0.4*vnoise(x/30000,y/30000,541);
  if(scalpZone(X,Y)){scalpWall(x,y,px,-dB*1000,X,Y,PL[1].body,ft);return}
  wallLayers(x,y,px,-dB*1000,X,Y,false,PL[1].body,2300,ft);
}
function mucSquam(t,gm,px,x,y,tm){mucEso(t,gm,px,x,y,1e9)} // squamous mucosa without a muscularis mucosae
// The fatty zone at the front of the hard palate, asked at the center of each fat cell.
// Its lobules have uneven edges, and toward the back they shrink and stop at different
// places. Each cell lies whole between the bone and the lining (palateBed, set as the
// plane is built: the zone's outline, the bones, and the two outlines of the mouth).
let palateBed=null;
function palatalFat(x,y){
  if(x>-69000)return false;
  const X=x/1000,Y=y/1000,b=palateBed;
  if(sdf(b.zone,X,Y)> -0.06||sdf(b.bone,X,Y)<0.07||sdf(b.jaw,X,Y)<0.07)return false;
  const g=sdf(b.gut,X,Y);
  if((X< -82?sMin(g,sdf(b.oral,X,Y),0.7):g)<1.16)return false;
  const u=0.82*x+0.57*y,v=0.82*y-0.57*x;
  return vnoise(x/900,y/900,633)+0.44*(vnoise(u/470,v/410,636)-0.5)+0.09*(vnoise(v/190,u/190,637)-0.5)-
    0.33*sstep(-73800,-69300,x)>0.6
}
