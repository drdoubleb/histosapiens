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
function angiofibroma(x,y,px,s,d){
  const h=afRise(s),zone=sstep(18,196,h)*sstep(465+h,218+0.68*h,d);
  if(!zone)return false;
  const w=det(px,5,26),u=s+8*sin(d/88),v=d+11*sin(s/65);
  gLab=afLabel+'fibrous papule';
  // Ectatic thin-walled vessels among the collagen bundles.
  // Decide shape and patency at each vessel centre, including at the edge.
  if(w){
    voro(u,v,106,0.76,13200);
    const i=vI,j=vJ,z=h2(i,j,13201),a=u-vDx,b=v-vDy,height=afRise(a);
    if(b>163&&height>64&&b<345+0.8*height&&z<0.73){
      const dx=vDx,dy=vDy,t=PI*h2(i,j,13202),c=cos(t),sn=sin(t),
        f=0.52+0.43*h2(i,j,13203),p=dx*c+dy*sn,q=(dy*c-dx*sn)/f,
        r=hyp(p,q),R=mn(14+25*h2(i,j,13204),cellInr(i,j,106,0.76,13200)-2);
      if(r<R+4){
        const k=det(px,1.2,5);
        if(r<R-1.6){
          const m=0.28+0.62*z;
          oE=0.072;oR=mix(m*0.89,1.38*rbcM(x,y,px,13205,m),k);
          gLab=afLabel+'dilated vessel'
        }else{
          const n=k?ringN(atan2(q,p),r,-r,-R,mx(5,Math.round(TAU*R/18)),1.2,4.1,px,1.92,0.28,13206):0;
          oH=0.028+mix(0.18,n,k);oE=0.64;
          gLab=afLabel+'vessel wall'
        }
        oE=mix(0.65,oE,w);oH=mix(0.048,oH,w);oR=mix(0.053,oR,w);return true
      }
    }
  }
  // Coarse, nearly vertical collagen bundles and plump stellate cells.
  const amt=0.71+0.12*vnoise(s/61,d/84,13207);
  fibroL(d,s+18*sin(d/101)+0.09*d,px,amt);
  if(zone<1){
    const e=oE,hc=oH;
    oE=oH=0;
    fibro(x,y,px,mix(0.46,0.74,sstep(70,280,d)),0);
    oE=mix(oE,e,zone);oH=mix(oH,hc,zone)
  }
  oR=0.053*(1-w)*zone;
  const k=det(px,1.45,6);
  let n=0;
  if(k){
    voro(x,y,28,0.76,13208);
    if(vF<14&&h2(vI,vJ,13209)<0.58*zone){
      const a=PI*h2(vI,vJ,13210),z=h2(vI,vJ,13211),
        r=mn(3.8+1.45*z,cellInr(vI,vJ,28,0.76,13208)),t=atan2(vDy,vDx)-a,
        arms=0.5+0.5*cos((2+floor(3*z))*t+1.1*sin(t+5*z)+0.4*sin(3*t+a)),
        edge=r+0.86+1.05*cos(2*t)+(5+3*sin(t+a))*arms**6-vF,
        cyt=aa(edge,px+0.71),halo=line(abs(edge),0.48,px+0.83);
      n=nucl(vDx,vDy,r,(0.48+0.31*z)*r,cos(a),sin(a),px,2.07,0.49);
      oE+=k*(0.245*cyt-0.48*nM-0.155*halo);
      oH*=1-k*cyt;
      if(nM>0.3)gLab=afLabel+'stellate fibroblast'
    }
  }
  oH+=mix(0.036*zone,n,k);
  return true
}
