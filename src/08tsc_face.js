// Three small domes along the nose. Use the original skin arc (µm) so
// neighboring follicles and the full epidermis rise with each papule.
// The extra height tapers away before the deep dermis and nasal skeleton.
const TSC_FACE={x0:-115,x1:-101,y0:127,y1:141,
  relief(X,Y,dB){
    if(dB< -1.45||dB>0.83)return null;
    const h=afRise(1000*sarc(PL[1].body,X,Y));
    return h?dB-0.001*h*sstep(-1.45,0,dB):null
  }};
function afRise(s){
  const t=s<197950?(s-195960)/1340:s<201610?(s-199780)/1720:(s-203180)/1140;
  if(abs(t)>=1)return 0;
  const h=s<197950?515:s<201610?785:425;
  return h*(1-t*t)**2*(1+0.16*t)
}
const afLabel='Facial angiofibroma · ';
// Dense perifollicular collagen can compress a follicle and its gland.
// Use the rise at its opening for the entire unit. The mouth stays put,
// the narrowest part lies in the dermis and the bulb turns back out.
function afLoad(k){return sstep(160,610,afRise(hsK))*(0.46+0.54*h2(k,0,13218))}
function afPinch(a,L,load){return load*sstep(46,0.55*L,a)*(1-0.57*sstep(0.56*L,L,a))}
function afShrink(load){return 1-0.58*load}   // (what is left of the gland)
function afBend(k,pinch){return (h2(k,0,13218)>0.6?86:-74)*pinch}
function afFollicle(x,y,px,a,rho,d,j,L,rs,fd,k){
  const load=afLoad(k),pinch=afPinch(a,L,load),u=rho-afBend(k,pinch),
    narrow=1+pinch*(0.42+0.53*sstep(166,32,abs(u)));
  fuG*=afShrink(load);fuF*=afShrink(load);
  const f=follicleU(x,y,px,a,u*narrow,d,j,L,rs,false,fd);
  if(f===1||!load||a<68||d<=j||abs(u)>113||px>=34||fuZ>rs+90)return f;
  // A longitudinal cut through the cuff shows curving bands on either
  // side of the sheath. Keep the gland and its duct continuous through it.
  const radius=sqrt(mx(0,(rs+21)**2-fuZ*fuZ))/narrow*sstep(L+6,L-34,a),
    edge=abs(u)-radius,wide=load*sstep(68,235,a)*sstep(L-6,L-115,a);
  if(edge>wide*82||!wide)return f;
  const v=edge+9*vnoise(a/79,u/56,13219)+2.7*sin(a/26);
  if(v>wide*64)return f;
  gLab=afLabel+'perifollicular fibrosis';
  fibroL(a,v,px,0.79+0.12*vnoise(a/48,u/16,13220));
  const folds=vnoise(a/91,v/4.7,13221);
  oE*=1+wide*det(px,2,12)*(0.63*(folds-0.5)-0.21*sstep(0.23,0.1,folds));
  return 1
}
// Estimate the clearance of a vessel at its centre, before drawing
// any part of it. Leave room for the bent sheath and the gland beside it.
function afRoom(s,d){
  if(d>940)return 64;
  const tab=PL[1].body.hz[gSex],k0=floor((s-d*HKTN[10]*tab.l[mn(tab.length-1,mx(0,(s*0.004)|0))]/100)/HKP[10]);
  let room=64;
  for(let k=k0-1;k<=k0+1;k++){
    if(!hairSlot(k,10,2300,tab,0))continue;
    const q=hsD*(s-hsK),a=q*hsS+d*hsC;
    if(a>hsL+60||a<-60)continue;
    const load=afLoad(k),p=afPinch(a,hsL,load),t=mx(0,a/hsL),u=q*hsC-d*hsS-hsV*t*t-afBend(k,p),
      wall=39+load*51*sstep(65,205,a)*sstep(hsL+40,hsL-90,a),G=(u<0?hsG:hsF)*HKG[10]*afShrink(load),
      gland=G&&a>hsP-130*G?(40+230*G*sstep(hsP-130*G,hsP+40,a)*sstep(hsP+350*G,hsP+190*G,a))/(1+0.42*p):0;
    room=mn(room,abs(u)-mx(wall,gland))
  }
  return room
}
function angiofibroma(x,y,px,s,d){
  const h=afRise(s),zone=sstep(18,196,h)*sstep(465+h,226+0.9*h,d);
  if(!zone)return false;
  const w=det(px,5,26),u=s+8*sin(d/88),v=d+11*sin(s/65);
  gLab=afLabel+'fibrous papule';
  // Ectatic thin-walled vessels among the collagen bundles.
  // Decide shape and patency at each vessel centre, including at the edge.
  let near=0;
  if(w){
    voro(u,v,106,0.76,13200);
    const i=vI,j=vJ,z=h2(i,j,13201),a=u-vDx,b=v-vDy,height=afRise(a);
    if(b>163&&height>64&&b<345+0.8*height&&z<0.73){
      const dx=vDx,dy=vDy,t=PI*h2(i,j,13202),c=cos(t),sn=sin(t),
        f=0.52+0.43*h2(i,j,13203),p=dx*c+dy*sn,q=(dy*c-dx*sn)/f,
        r=hyp(p,q),R=mn(14+25*h2(i,j,13204),cellInr(i,j,106,0.76,13200)-2);
      near=sstep(43,9,r-R);
      if(r<R+4&&afRoom(a-8*sin(b/88),b-11*sin(a/65))>R+6){
        const k=det(px,1.2,5);
        if(r<R-1.6){
          const m=0.28+0.62*z;
          oE=0.072;oR=mix(m*0.89,1.38*rbcM(x,y,px,13205,m),k);
          gLab=afLabel+'dilated vessel'
        }else{
          const n=k?wallRow(atan2(q,p),R,mx(5,Math.round(TAU*R/18)),r-R,0.3,4.8,1.18,px,1.92,0.28,hi(i,j,13206),0.9):0;
          oH=0.028+mix(0.18,n,k);oE=0.64;
          gLab=afLabel+'vessel wall'
        }
        oE=mix(0.65,oE,w);oH=mix(0.048,oH,w);oR=mix(0.034,oR,w);return true
      }
    }
  }
  // Some coarse superficial bundles run into the papule from the
  // epidermis. Interlace them with irregular deeper dermal collagen.
  const amt=0.68+0.17*vnoise(s/61,d/84,13207),tex=det(px,4,20);
  oE=px>4?fibFar(px,amt,0.0288,0.0073,0.0174)-0.044*sstep(4,23,px):amt;
  if(tex){
    const across=s+52*vnoise(d/85,s/126,13212)+6*sin(d/24+s/96),
      along=vnoise(across/6+3*vnoise(d/24,s/30,13213),d/99,13214),
      upright=0.58*sstep(680,96,d)+0.29*vnoise(s/83,d/93,13215),
      t=mix(fibTex(x,y),along,upright);
    oE*=1+tex*(0.69*(t-0.5)+0.25*(vnoise(x/11,y/11,908)-0.5)-0.34*sstep(0.19,0.09,t))
  }
  oE-=0.016*det(px,3,11)*sstep(0.62,2.8,px);
  oR=0.034*(1-w)*zone;
  // A shared set of centres keeps the spindle, oval and stellate cells
  // apart. The cells near the ectatic vessels are plumper.
  const fine=det(px,1.45,6);
  let n=0;
  if(fine){
    voro(x,y,28,0.96,13208);
    const i=vI,j=vJ,q=h2(i,j,13209),z=h2(i,j,13211);
    if(vF<14&&q<0.9){
      const room=cellInr(i,j,28,0.96,13208)-0.15,r=mn(4+1.6*z,room),
        a=PI*h2(i,j,13210),plump=q<0.47;
      if(plump){
        const t=atan2(vDy,vDx)-a,b=h2(i,j,13213),m=3+floor(2*z),
          arm=0.5+0.5*cos(m*t+0.91*sin(t+5*z)+0.49*sin(2*t+a)),
          base=r+0.87+1.06*cos(2*t),
          reach=mn(room,13.45)-base,
          edge=base+mx(0,reach)*(0.48+0.52*b)*(0.83+0.17*sin(t+a))*arm**4-vF,
          cyt=aa(edge,px+0.84),halo=line(abs(edge),0.52,px+0.9);
        n=nucl(vDx,vDy,r,(0.4+0.28*z+0.11*near)*r,cos(a),sin(a),px,2.07,0.49);
        n+=0.111*cyt;
        oE+=fine*((0.26+0.064*near)*cyt-0.59*nM-0.26*halo);
        if(nM>0.3)gLab=afLabel+(b>0.35?'stellate fibroblast':'oval fibroblast')
      }else{
        const t=0.71*a+2.74*vnoise((x-vDx)/58,(y-vDy)/76,13217);
        n=nucl(vDx,vDy,mn(room,r+1.12),1.14+0.83*h2(i,j,13216),cos(t),sin(t),px,1.99,0.24)
      }
    }
  }
  oH=mix(0.028,n,fine);
  if(zone<1){
    const e=oE,hc=oH;
    oE=oH=0;
    fibro(x,y,px,mix(0.46,0.74,sstep(70,280,d)),0);
    oE=mix(oE,e,zone);oH=mix(oH,hc,zone)
  }
  return true
}
