// Sections of a coiled sweat tubule. Each tube turns in its own direction,
// within a disk clear of adjacent profiles and the edge of the coil. The
// minor axis varies from cut to cut. As the wall becomes unresolved, keep
// the dark ducts distinct from the paler secretory tubules.
function sweatSection(x,y,px,ear,cx,cy,turn){
  const size=ear?80:43,seed=ear?683:220,lim=ear?190:125,dist=hyp(x-cx,y-cy);
  const blend=det(px,7,24)*sstep(lim,lim*0.58,dist);
  const farE=mix(0.71,ear?0.48:0.44,blend),farH=mix(FIBH,ear?0.09:0.126,blend);
  const name=ear?'Ceruminous gland':'Eccrine sweat gland';
  gLab=name;
  const w=det(px,1.2,4),vis=det(px,5,13);
  if(!vis){oE+=farE;oH+=farH;return}
  // Distort the lattice gently over the whole coil so nuclei stay in register with their wall.
  const a0=cos(turn),b0=sin(turn);
  const dx=cx+(x-cx)*a0-(y-cy)*b0+size*0.26*(vnoise(x/size,y/size,1143)-0.5);
  const dy=cy+(y-cy)*a0+(x-cx)*b0+size*0.26*(vnoise(x/size,y/size,1144)-0.5);
  voro(dx,dy,size,0.39,seed);
  const k=hi(vI,vJ,seed),duct=!ear&&h2(vI,vJ,1145)<0.29;
  const R=mn(cellInr(vI,vJ,size,0.39,seed)-1.1,(duct?14.8:ear?38:20.4)+(h2(k,0,1146)-0.5)*2.8);
  let e=-1,h=0;
  if(R>(ear?26:duct?12.6:14.8)&&vF<R&&hyp(dx-vDx-cx,dy-vDy-cy)+R<lim-size*0.19){
    const ang=PI*h2(k,0,1147),a=cos(ang),b=sin(ang);
    const u=vDx*a+vDy*b,v=(vDy*a-vDx*b)*(1+0.26*h2(k,0,1148)),r=hyp(u,v),d=R-r;
    if(d>=0){
      const th=atan2(v,u),grain=w?speck(x*0.49,y*0.49)*w:0;
      if(duct){
        // Two staggered rows of small dark cuboidal cells and an eosinophilic cuticle.
        const lumen=2.5+1.4*h2(k,0,1149),t=R-lumen;
        gLab='Eccrine duct';
        if(r<lumen){e=0.036;h=0}
        else{
          const outer=0.25*t,inner=0.72*t;
          const n1=Math.round(TAU*(R-outer)/6.7),n2=Math.round(TAU*(R-inner)/6.4);
          const z=w?mx(ringN(th,R-outer,d,outer,n1,mn(1.78,0.155*t),2.04,px,2.07,0.22,k),
            ringN(th,R-inner,d,inner,n2,mn(1.65,0.145*t),2,px,2.12,0.23,k+1)):0;
          e=0.74+0.11*grain+0.36*line(r-lumen,0.88,px);
          h=0.17+mix(0.34,z,w)}
      }else{
        // Flattened myoepithelial nuclei beneath one secretory row. In the
        // ear, taller eosinophilic cells shed apical blebs into a wider lumen.
        const depth=ear?12.2+3.1*h2(k,0,1150):10.6+1.55*h2(k,0,1150);
        const n=mx(6,Math.round(TAU*(R-6.5)/(ear?8.65:7.8))),t=(th/TAU+0.5)*n,c=floor(t),f=t-c-0.5;
        const cap=ear?mx(0,7*h2(c,k,1151)-1.4)*sqrt(mx(0,1-(4.4+3*h2(c,k,1154))*f*f))*w:0;
        if(d>depth+cap){
          e=ear?0.075+0.08*h2(k,0,1152):0.034;h=0.004;
          if(ear){oY+=0.125*vis;gLab='Ceruminous gland · lumen'}
        }else{
          const z=w?ringN(th,R-6.5,d,6.5,n,2.34,2.44,px,1.82,0.46,k):0;
          const basal=w&&d<4?ringN(th,R-1.56,d,1.56,mx(3,Math.round(n/3.5)),0.94,3.88,px,2.18,0.16,k+1):0;
          const ap=sstep(depth-3,depth+cap,d);
          e=(ear?0.75+0.14*h2(c,k,1153)-0.15*ap:0.34+0.26*h2(c,k,1153))+0.12*grain;
          e+=0.25*line(d-0.54,0.56,px);
          h=0.062+mix(0.186,mx(z,basal),w);
          if(ear){
            oY+=vis*ap*(0.088+0.83*w*sstep(0.15,0.51,grain));gLab='Ceruminous secretory cells'}
          if(basal*w>0.8)gLab='Myoepithelial cell'}
      }
    }
  }
  if(e<0){
    // Follow the collagen and fibroblasts of the dermis through the coil.
    const amt=mix(0.48,0.74,sstep(lim*0.5,lim,dist));
    const prevE=oE,prevH=oH;
    fibro(x,y,px,amt,219);
    if(vis===1){
      // Below 5 um/pixel fibro has set the fibroblast offsets. Omit a
      // fibroblast if its centre puts either tip in the tubular wall.
      if(px<5&&oH>prevH+FIBH){
        const fx=x-vDx,fy=y-vDy;
        if(hyp(fx-cx,fy-cy)<lim-7){
          const u=cx+(fx-cx)*a0-(fy-cy)*b0+size*0.26*(vnoise(fx/size,fy/size,1143)-0.5);
          const v=cy+(fy-cy)*a0+(fx-cx)*b0+size*0.26*(vnoise(fx/size,fy/size,1144)-0.5);
          voro(u,v,size,0.39,seed);
          if(vF<(ear?48.4:30.8))oH=prevH+FIBH;
        }
      }
      return
    }
    e=oE-prevE;h=oH-prevH;oE=prevE;oH=prevH;
  }
  if(vis<0.5)gLab=name;
  oE+=mix(farE,e,vis);oH+=mix(farH,h,vis);
}
