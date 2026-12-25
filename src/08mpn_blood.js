// Blood in the MPNs. These are proportions of cut profiles, not
// laboratory counts. A platelet occupies a vacant red-cell site. Keep
// the same red-cell geometry as in ordinary blood, with less space
// between cells in PV and wider variation in size and shape in overt PMF.
const mpnBloodMix={
  pv: {step:5.64,red:236,pl:255,large:0,wbc:0.18,r:1.061,h:0.021,e:0.055,dab:0.014},
  et: {step:6.23,red:205,pl:253,large:47,wbc:0.095,r:0.883,h:0.035,e:0.071,dab:0.043},
  'pre-pmf':{step:6.23,red:200,pl:242,large:43,wbc:0.18,r:0.868,h:0.036,e:0.073,dab:0.036},
  pmf:{step:6.82,red:168,pl:175,large:88,wbc:0.21,r:0.702,h:0.021,e:0.079,dab:0.011},
  cml:{step:6.46,red:189,pl:205,large:0,wbc:0.81,r:0.741,h:0.043,e:0.095,dab:0.01}
};

// A dacrocyte has a rounded pole and a tapered tail. The central pallor
// stays at the broad end. Vary the direction from cell to cell.
function mpnTear(dx,dy,px,k){
  const a=(k>>>15)&63,c=redAngles[a+32],s=redAngles[a],dir=k&1?1:-1,
    u=dir*(dx*c+dy*s)+1.09,v=dy*c-dx*s+0.018*u*u*(k&2?1:-1),
    r=2.72+0.47*(k>>>24)/255,
    d=mn(6.4-u,r*(1-sstep(0,6.4,u))-hyp(mn(u,0),v));
  redSection.edge=d;
  return aa(d,px+0.22)*(0.97-0.4*sstep(1.94,0.28,hyp(u,v)))
}

// A 39 µm lattice with limited jitter leaves at least 9.75 µm to the
// nearest edge. A cell with its clearing fits entirely in one square.
// With px zero, ask at a red-cell or platelet center whether it can fit.
function mpnCirculating(x,y,px,m){
  const i=floor(x/39),j=floor(y/39),k=hi(i,j,8340);
  if((k>>>24)>=256*m.wbc)return 0;
  const dx=x-(i+0.25+0.5*(k&4095)/4096)*39,dy=y-(j+0.25+0.5*((k>>>12)&4095)/4096)*39;
  if(dx*dx+dy*dy>94)return 0;
  const z=h2(i,j,8341),cml=m===mpnBloodMix.cml,pmf=m===mpnBloodMix.pmf,
    normo=pmf&&z<0.16,young=cml?z<0.46:pmf&&z>=0.16&&z<0.48;
  if(!px)return dx*dx+dy*dy<(normo?42:young?85:67)?1:0;
  const r=hyp(dx,dy),q=h2(i,j,8342),a=q*TAU,u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a);
  if(!young&&!normo){
    // Retain the ordinary mature cell shapes. In CML, increase basophils
    // with their coarse purple granules and the bilobed eosinophils.
    // Pre-PMF shares ET’s platelet lattice. Additional white cells in
    // this thrombocytotic example are mature neutrophils.
    const extra=m===mpnBloodMix['pre-pmf']&&(k>>>24)>=256*mpnBloodMix.et.wbc,
      t=cml?(z<0.548?0.996:z<0.598?0.967:z<0.64?0.71:q*0.6):extra?q*0.6:q,
      cover=leuko(u,v,r,px,t);
    if(cover>=0.5)gLab=mpnLabel+gLab.toLowerCase();
    return cover
  }
  if(normo){
    const cover=aa(4.87-r,px),n=nucl(u-0.73,v,2.62,2.43,1,0,px,3.1,0.035);
    oH+=cover*(0.13+n);oE+=0.16*cover;oR+=0.92*cover*(1-nM);
    if(cover>=0.5)gLab=mpnLabel+'nucleated red cell';
    return cover
  }
  // Follow the nucleus from an eccentric oval to a kidney and a band.
  const t=cml?z/0.46:(z-0.16)/0.32,early=t<0.43,band=t>0.73,
    cover=aa((early?7.62:band?6.39:6.95)-r,px);
  if(cover){
    const bend=sstep(0,4.1,abs(u)),d=v+1.09-2.33*bend,
      n=early?nucl(u,v+1.2,4.72,3.86,1,0,px,1.91,0.42):
        band?nucl(mx(abs(hyp(u,v-0.37)-3.23),v-1.88),0,1.47,1.47,1,0,px,2.42,0.17):
        nucl(u,d,4.72,2.47+0.48*bend,1,0,px,2.08,0.26),
      grain=speck(x*1.7,y*1.7)*det(px,0.43,1.4);
    oH+=cover*(n+(1-nM)*(early?0.16:0.064));
    oE+=cover*(0.31+(1-nM)*(0.12+0.29*grain));
    if(cover>=0.5)gLab=mpnLabel+(early?'myelocyte':band?'band neutrophil':'metamyelocyte')
  }
  return cover
}

// MPN and CLL blood use the same red cells and platelets. Ask the
// circulating cell renderer for clearance at each candidate site.
function packedBlood(x,y,px,m,label,circulating){
  const pmf=m===mpnBloodMix.pmf,
    step=m.step,u=(0.8*x+0.6*y)/step,v=(0.8*y-0.6*x)/step;
  gLab=label+'blood';
  if(stainMode==='cd61')oMarker+=m.dab*sstep(0.8,2.9,px);
  if(stainMode==='reticulin')oY+=0.049*sstep(0.9,4,px);
  if(px>=4){
    oE+=m.e;oH+=m.h;oR+=m.r;
    if(px<48)oR+=0.13*lowGrain(x,y)*sstep(4,8,px)*det(px,8,48);
    return
  }
  const w=det(px,1.3,4),fade=det(px,1.65,3.6),lim=(pmf?5.75:4.46)+px*0.87,
    reach=lim/step-0.175,i1=floor(u+reach),j1=floor(v+reach);
  let first=-1e6,second=-1e6,r=0,tear=false,plate=0,core=0,giant=false;
  for(let j=floor(v-reach);j<=j1;j++)for(let i=floor(u-reach);i<=i1;i++){
    const h=hi(i,j,41),z=h>>>24;
    if(z>=m.pl)continue;
    const plt=z>=m.red,b=plt?0.25:0.65,
      dx=(i+0.5+((h&4095)/4096-0.5)*b-u)*step,dy=(j+0.5+(((h>>>12)&4095)/4096-0.5)*b-v)*step;
    if(dx*dx+dy*dy>lim*lim||circulating(x+0.8*dx-0.6*dy,y+0.6*dx+0.8*dy,0,m))continue;
    const k=hi(i,j,43);
    if(plt){
      const large=(k&255)<m.large,a=(k>>>16)&63,c=redAngles[a+32],s=redAngles[a],
        size=(large?2.59:1.07)+(large?0.89:0.54)*((k>>>8)&255)/255,
        d=size-hyp(dx*c+dy*s,(dy*c-dx*s)*1.24);
      if(d>-px*0.5){
        const f=aa(d,px)*det(px,large?1.3:0.69,large?3.1:2.1);
        if(f>plate){plate=f;giant=large;core=sstep(0,0.52*size,d)}
      }
      continue
    }
    const pointed=pmf&&(k&255)<39,
      f=pointed?mpnTear(dx,dy,px,k):redFree(dx,dy,px,pmf?3.04+1.16*(k>>>24)/255:3.65,k),
      depth=redSection.edge;
    if(depth>first){second=first;first=depth;r=f;tear=pointed}
    else if(depth>second)second=depth
  }
  if(plate){
    const grain=speck(x*2,y*2)*det(px,0.43,1.32);
    oH+=plate*(0.19+(0.81+grain*0.81)*core);oE+=0.17*plate;
    if(stainMode==='cd61')oMarker+=plate;
    if(plate>=0.5)gLab=label+(giant?'large platelet':'platelet')
  }
  if(second>-0.45)r*=1-0.37*sstep(0.66,0,first-second)*det(px,0.4,1.6);
  if(first>0&&plate<0.5&&px<2.5)gLab=label+(tear?'teardrop cell':'erythrocyte');
  // Resolve the white cells, then blend into the measured whole field.
  const E=oE,H=oH,R=oR,leuk=fade?circulating(x,y,px,m):0,back=1-mx(plate,leuk*fade);
  oH=mix(H,oH,fade)+m.h*(1-w);oE=mix(E,oE,fade)+mix(m.e,0.16,w);
  oR=mix(R,oR,fade)+mix(m.r,0.28-Math.log(1-0.71*c01(r))/0.82,w)*back;
  // Correct the slight edge darkening as pixels approach cell size.
  oR-=0.032*sstep(0.42,1.75,px)*w;
  oY+=0.044*r*w*back
}
