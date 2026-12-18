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
  // Two neighbouring cuts are joined by sweatDuct at each demonstration site.
  const joined=!ear&&(vJ===40708&&(vI===2227||vI===2228)&&abs(cx-95780)<1||
    vI===3623&&(vJ===16181||vJ===16182)&&abs(cx-155724)<1);
  if(!joined&&R>(ear?26:duct?12.6:14.8)&&vF<R&&hyp(dx-vDx-cx,dy-vDy-cy)+R<lim-size*0.19){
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
          // One mixed row. Dark cells are fuller at the lumen and contain
          // apical granules. The paler clear cells have broad basal ends.
          // Shift the common border only beyond the nuclear row.
          let cell=c;
          if(!ear&&w&&abs(f)>0.25){
            const other=(c+(f<0?n-1:1))%n;
            const spread=0.23*w*(sstep(7.4,depth,d)-sstep(5.2,1.5,d));
            const flank=((h2(other,k,1153)>0.56)-(h2(c,k,1153)>0.56))*spread;
            if(abs(f)+flank>0.5)cell=other
          }
          const tone=h2(cell,k,1153),dark=!ear&&tone>0.56,mid=ear?6.5:dark?7.1:5.95;
          const z=w?ringN(th,R-mid,d,mid,n,dark?2.14:2.34,dark?2.24:2.44,px,dark?1.99:1.82,dark?0.28:0.46,k):0;
          const basal=w&&d<4?ringN(th,R-1.56,d,1.56,mx(3,Math.round(n/3.5)),0.94,3.88,px,2.18,0.16,k+1):0;
          const ap=sstep(depth-3,depth+cap,d);
          e=(ear?0.75+0.14*tone-0.15*ap:0.267+0.17*tone+(dark?0.2:0))+0.12*grain;
          e+=0.25*line(d-0.54,0.56,px);
          h=0.062+mix(0.186,mx(z,basal),w);
          if(ear){
            oY+=vis*ap*(0.088+0.83*w*sstep(0.15,0.51,grain));gLab='Ceruminous secretory cells'}
          else{
            if(dark)h+=0.058+0.34*w*ap*sstep(0.04,0.56,speck(x*1.44,y*1.44));
            if(w>0.5&&d>2.4)gLab=dark?'Eccrine dark cell':'Eccrine clear cell'
          }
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

// Two favourable sections, one through thick skin on the heel, the other
// through thin skin on the trunk. Join adjacent profiles through a quarter
// turn and follow the lumen towards a rete ridge. Project the terminal
// spiral into the section, one turn on the trunk and several on the heel.
// With clearance, test a nearby nuclear centre without drawing anything.
function sweatDuct(x,y,px,dep,j,sc,trunk,clearance=0){
  const t=trunk?x-155855:y-1750653,off=trunk?y-695789:x-95741,arc=37*PI/2;
  let r,side,s,bend=arc,cap=null;
  if(t<0){
    const u=off;
    if(u<0){
      // Round end where the secretory tubule leaves this section.
      r=hyp(u,t+37);cap=atan2(t+37,-u);s=0;side=1;
    }else{
      const d=hyp(u,t)-37;
      r=abs(d);side=d<0?-1:1;s=37*atan2(u,-t);bend=s;
    }
  }else{
    // The broad bends die away where the duct enters the epidermis.
    // Measure across the local normal so a tilted segment stays narrow.
    // Leave the adjacent Pacinian corpuscle intact. The last turns
    // vary in pitch, with the widest excursions in the cornified layer.
    const span=trunk?1350:1768,ramp=trunk?56:128;
    const q=c01(t/span),a=sin(PI*q),p=c01(t/770),b=trunk?0:sin(PI*p);
    const u=c01((t-(trunk?1357:1818))/ramp),h=t-(trunk?1376:1793);
    const v=h*TAU/139+0.41*sin(h/104)+0.28*sin(h/56),dv=TAU/139+0.41/104*cos(h/104)+0.28/56*cos(h/56);
    const amp=(trunk?11:16.7)+2.45*sin(t/51);
    const roll=28*sin(t/104)+17*sin(t/63)+8*sin(t/37),turn=amp*u*u*(3-2*u);
    const mid=37+56*q*q*(3-2*q)+a*a*roll+90*b*b+turn*sin(v);
    const z=off-mid;
    if(abs(z)>46)return false;
    const slope=(56*6*q*(1-q)+TAU*a*cos(PI*q)*roll)/span
      +a*a*(28/104*cos(t/104)+17/63*cos(t/63)+8/37*cos(t/37))
      +90*TAU/770*b*cos(PI*p)+turn*dv*cos(v)
      +(amp*6*u*(1-u)/ramp+2.45/51*cos(t/51)*u*u*(3-2*u))*sin(v);
    const f=1+slope*slope;
    r=abs(z)/sqrt(f);side=z<0?-1:1;s=arc+t+z*slope/f;
  }
  // One row of paler secretory cells gives way to two rows of dark
  // cuboidal cells. In the viable epidermis the lining flattens, then
  // the nuclei disappear. A keratin rim follows the channel to its lip.
  const coil=sstep(24,9,s),epi=trunk?sstep(1345,1398,t):sstep(1768,1843,t);
  const ker=sc?sstep(sc+(trunk?19:35),sc+3,dep):0;
  const lip=sstep(trunk?25:38,0,dep),fine=det(px,1.2,4),vis=det(px,10,trunk?24:28);
  const lumen=3.22+1.87*coil+1.44*epi+0.85*ker+6.4*lip+0.35*sin(s/17)+0.21*sin(s/6);
  const outer=lumen+11.4-0.9*epi-5*ker-1.6*lip;
  if(clearance)return r<outer+clearance;
  if(r>=outer+px*0.5)return false;
  const wall=aa(outer-r,px)*vis,open=line(r,lumen,px);
  const grain=fine?speck(x*0.49,y*0.49)*fine:0;
  let stain=0;
  if(fine&&ker<1&&r>lumen-1.5){
    if(cap!==null){
      stain=mx(ringN(cap,10,r,10,8,2.34,2.44,px,1.82,0.46,1160),
        ringN(cap,15,r,15,4,0.94,3.88,px,2.18,0.16,1161));
    }else{
      // Extra arc length on the outside of the bend. Each side has
      // its own phase and spacing along the basement membrane.
      const row=side===1?1:3;
      const inner=s+side*7.7*bend/37,base=s+side*11.8*bend/37;
      const p=inner/6.61,k=floor(p),m=base/6.92,l=floor(m);
      const a=(p-k-0.5+0.31*(h2(k,row,1162)-0.5))*6.61;
      const b=(m-l-0.5+0.31*(h2(l,row,1163)-0.5))*6.92;
      const c=r-lumen-3.12-1.97*coil+1.02*(h2(k,row,1164)-0.5);
      const d=r-outer+2.95-1.33*coil+1.03*(h2(l,row,1165)-0.5);
      stain=nucl(c,a,1.71+0.46*coil-0.38*epi,2.05+0.28*epi,1,0,px,2.05-0.25*coil,0.25);
      if(l>=(side===1?3:2)||l===0)stain=mx(stain,nucl(d,b,1.75-0.83*coil-0.29*epi,2.09+0.89*coil,1,0,px,2.05,0.22));
    }
  }
  const cut=line(r-lumen-0.71,0.81,px);
  const e=0.742-0.249*coil-0.056*epi+0.15*grain+0.36*cut+0.16*line(outer-r-0.46,0.58,px)
    +ker*(0.11+0.12*fine*cos((r-lumen)*3+0.16*s));
  const h=(1-ker)*(0.17-0.11*coil-0.068*epi+mix(0.33-0.13*coil,stain,fine));
  const E=dep<sc?(trunk?0.27:0.56):dep<j?0.61:mix(0.46,0.71,sstep(50,260,dep-j));
  const H=dep<sc?0:dep<j?0.25:FIBH;
  oE+=mix(E,mix(e,0.031*(1-lip),open),wall);
  oH+=mix(H,h*(1-open),wall);
  if(r<lumen&&dep<(trunk?20:35))gLab='Sweat pore';
  else if(dep<j)gLab=r<lumen?'Acrosyringium · lumen':'Acrosyringium';
  else if(coil>0.5)gLab='Eccrine sweat gland';
  else gLab=r<lumen?'Eccrine duct · lumen':'Eccrine duct';
  return true;
}

// Keep the basal row intact where the duct enters a ridge. Resolve the
// offset to its nuclear centre along and across the basement membrane,
// then express this in the axes of the particular section.
function sweatBasal(x,y,px,dep,j,sc,trunk,r,slope,n){
  const q=skRow-r*abs(slope)/6.5,u=(q-floor(q)-0.5)*6.5*(slope<0?-1:1);
  const ds=((3.85-r)*slope-u)/n,dd=(r-3.85-u*slope)/n;
  if(!sweatDuct(x-(trunk?dd:ds),y+(trunk?ds:-dd),px,dep+dd,j,sc,trunk,trunk?3.3:4))return false;
  gLab='Stratum basale';oE+=0.55;oH+=0.2+0.46*(1-det(px,1.5,5));return true
}
