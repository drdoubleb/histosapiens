// Meissner corpuscles stand on end in a subset of the papillae of glabrous skin.
// u is across the papilla, z is the depth from its tip. A short length of the
// incoming fibre sometimes lies in this section. Its pale myelin stops at the base.
function meissnerCorpuscle(u,z,px,seed){
  if(z<25||z>235)return false;
  const cut=h2(seed,7,224);
  if(cut>=0.3)return false;
  const a=16+2*h2(seed,1,224),b=49+6*h2(seed,2,224),v=z-82;
  const t=u+(h2(seed,3,224)-0.5)*0.052*v,r=hyp(t/a,v/b);
  const w=det(px,1.2,5),vis=det(px,5,12);
  if(cut<0.16&&v>b-8){
    const l=v-b,side=h2(seed,4,224)>0.5?1:-1;
    const s=t+side*(5*sin(l/19)+2*sin(l/8)),d=hyp(s,0.42*mx(0,l-78));
    if(d<6.4&&(r>=1||abs(s)<2.5&&l>-6)){
      gLab=r<1?'Meissner corpuscle':'Sensory nerve fibre';
      const sheath=sstep(-2,7,l),n=w?nucl(s-4.32*side,l-39,1.34,5.63,1,0,px,1.84,0.25):0;
      const axon=0.56*sstep(-6,1,l)*line(d,1.95,px);
      const e=mix(0.65,0.31-0.16*sheath+axon+0.36*sheath*line(d-5.53,0.78,px),sstep(94,64,l));
      oE+=mix(0.52,mix(0.406,e,w),vis);oH+=mix(FIBH,mix(0.045,0.026+n,w),vis);return true
    }
  }
  if(r>=1)return false;
  gLab='Meissner corpuscle';
  let e=0.351,h=0.13;
  if(w){
    // Lamellar cells overlap across the short axis. Stagger their nuclei,
    // shortening the rows at the two poles. The capsule has its own nuclei.
    const f=v/b*5.46+0.016*t+0.19*speck(t/16,v/22),k=Math.round(f);
    const p=h2(k,seed,1210),q=h2(k,seed,1211);
    const d=(f-k-0.32*(p-0.5))*b/5.46;
    const centre=(k&1?-1:1)*(2.1+5.4*q)*(1-0.032*k*k);
    const n=abs(k)<5?nucl(t-centre,d,4.5+1.1*p,1.45+0.48*q,1,0,px,1.87,0.35):0;
    const cap=nucl(t-(t<0?-1:1)*(a-1.75)*sqrt(mx(0,1-v*v/(b*b))),v-(t<0?-14:9),0.95,5,1,0,px,1.76,0.22);
    const edge=sstep(0.79,0.98,r);
    e=mix(e,0.25+0.18*line(d,2.6,px)+0.12*speck(t/12,v/3)+0.19*edge,w);
    h=mix(h,0.032+mx(n,cap),w)
  }
  oE+=mix(0.46,e,vis);oH+=mix(FIBH,h,vis);return true
}

// Test the whole corpuscle once per site. In the hand the thickness of
// dermis changes even across a single profile. Use the value at its centre
// (handWall, wallAt), or a tapering region cuts across the lamellae.
let pcShape=null;
let pcCol=0,pcRow=0,pcFits=0,pcCos=0,pcSin=0;
function pcRoom(i,j,sh){
  const p=hi(i,j,225),x=(i+0.5+0.6*((p&65535)/65536-0.5))*2300,y=(j+0.5+0.6*((p>>>16)/65536-0.5))*2300;
  const X=x/1000,Y=y/1000,depth=-sdf(sh,X,Y)*1000;
  const level=gWs?(abs(X)-HO[0])*HSN+(Y-HO[1])*HCS:Y;
  if(level<(gWs?52.42:1705.42)||depth<=1800)return 0;
  const lim=gWs?2300+1000*sstep(37,67,level)-550*sstep(70,89,level):2300+1000*sstep(1690,1720,Y);
  if(depth>=lim-470)return 0;
  const angle=PI*h2(i,j,228),c=pcCos=cos(angle),sn=pcSin=sin(angle);
  // Reserve a disk for each nearby eccrine coil. The distance to the tangent
  // of the enclosing ellipse is a lower bound on the clearance from its wall.
  const a=floor(x/1700),b=floor(y/1700);
  for(let m=a-1;m<=a+1;m++)for(let n=b-1;n<=b+1;n++){
    if(h2(m,n,218)>=SWP)continue;
    const k=hi(m,n,217),dx=(m+0.5+0.9*((k&65535)/65536-0.5))*1700-x;
    const dy=(n+0.5+0.9*((k>>>16)/65536-0.5))*1700-y;
    if(dx*dx+dy*dy>540*540)continue;
    const u=(dx*c+dy*sn)/411,v=(dy*c-dx*sn)/262,r=hyp(u,v);
    if(r<=1||r*(r-1)<128*hyp(u/411,v/262))return 0
  }
  return 1
}

// Oblique section through a lamellated corpuscle in deep reticular dermis.
// Tangential nuclei follow the same undulating lamellae as the cytoplasm.
// The section crosses the axon, so its continuation lies outside this plane.
const PCE=0.19,PCH=0.042;   // Mean light of the resolved lamellae.
function pacinian(x,y,px,sh){
  voro(x,y,2300,0.6,225);
  if(vF>=411||h2(vI,vJ,226)>=0.45)return false;
  if(pcShape!==sh||pcCol!==vI||pcRow!==vJ){
    pcShape=sh;pcCol=vI;pcRow=vJ;pcFits=pcRoom(vI,vJ,sh)
  }
  if(!pcFits)return false;
  const u=(vDx*pcCos+vDy*pcSin)/400,v=(vDy*pcCos-vDx*pcSin)/255;
  const r0=hyp(u,v),r=r0*(1+0.05*(vnoise(x/90,y/90,229)-0.5));
  if(r>=1)return false;
  gLab='Pacinian corpuscle';
  const w=det(px,2,9),seed=hi(vI,vJ,228);
  if(!w){
    // The 0.8 mm profile still spans 25 pixels at 32 um per pixel. Keep
    // its measured mean light until the whole profile becomes unresolved.
    const f=sstep(768,64,px);
    if(px>35)gLab='Dermis';
    oE+=mix(DRE,PCE,f);oH+=mix(FIBH,PCH,f);return true
  }
  let e,h;
  if(r<0.10){
    // The inner core has more tightly apposed lamellae in two halves.
    // Its central axon has shed its myelin.
    const d=r*255+0.41*speck(x/9,y/9),gap=line(v*255,1.1,px)*sstep(5,10,d);
    const sheath=line(d-3.5*Math.round(d/3.5),0.73,px);
    const axon=aa(3.25-d,px),halo=line(d-4.3,0.9,px);
    const n=ringN(atan2(v,u),30,d,22,5,1.26,4.23,px,1.82,0.26,seed);
    e=mix(0.33+0.24*sheath-0.22*gap-0.12*halo,0.88,axon);
    h=0.044+n;
    if(axon>0.5&&px<=2.5)gLab='Pacinian corpuscle · axon'
  }else{
    // The spaces widen outwards. Scale radial and circumferential distances
    // separately so the membranes and nuclei keep their width around the oval.
    const z=sqrt(r),rate=24/(1-sqrt(0.10)),q=rate*(z-sqrt(0.10)),i=floor(q);
    const k=hyp(255*u,400*v)/r0,step=2*z/rate*102000/k;
    const p=h2(i,seed,1212),wav=speck(x/36,y/36);
    const d=(q-i-0.5+0.18*(p-0.5)+0.14*wav)*step;
    const membrane=line(d,1.04+0.52*p,px),rim=sstep(0.956,0.998,r);
    e=0.105+0.045*wav+(0.43+0.16*p)*membrane+0.31*rim;
    h=0.017+0.018*membrane;
    if(abs(d)<3.7&&px<5){
      const a=wrapA(atan2(v,u)+TAU*h2(i,seed,1213)),rr=sqrt(0.10)+(i+0.5)/rate;
      const n=Math.round(26*rr*rr);
      h+=det(px,1.5,5)*ringN(a,k*r,d,0,n,1.18,5.8,px,1.91,0.21,seed+i)
    }
  }
  oE+=mix(PCE,e,w);oH+=mix(PCH,h,w);return true
}
