// Porokeratosis of Mibelli. This cut crosses the rim twice. Distances
// along the left forearm in µm. Positive t faces the centre of the plaque.
function poroIn(s){return mn(s-857907,867980-s)}
function poroCore(t,d,top){
  // The columns tip toward each other, with a less oblique lower rim.
  return t+(d-40)*(top?0.344:0.216)+3.6*sin(d/26)+2.1*sin(d/15)
}
function poroMargin(u,d,top){
  const w=(top?39:32)+0.082*d+2.6*sin(d/11+0.3)+2.2*sin(d/20),
    tip=d+(top?172:123)-u*u*0.023+0.24*u+3*sin(u/7);
  return mn(w-abs(u),tip)
}
function poroShoulder(t){return (31+5*sin(t/32)+4*sin(t/18))*sstep(251,46,abs(t))}
// Local change in surface distance, in mm. Reuse the forearm's arc
// length and skin profile instead of allocating a second outline grid.
const PORO_RIM={x0:267,x1:272,y0:678,y1:691,wall:poroWall,
  relief(X,Y,dB){
    const d=-1000*dB;
    if(d>395||d< -248)return null;
    const s=sarc(S.body,X,Y)*1000,t=poroIn(s);
    if(t< -425)return null;
    if(t>251||d>100)return dB;
    const top=s<862944,a=poroMargin(poroCore(t,d,top),d,top);
    return dB-mx(poroShoulder(t),a-d)/1000
  }}
function poroLayer(u,d){return d+0.005*u*u+2.4*sin(d/23+u/29)+1.26*speck(u/22,d/14)}
function poroColumn(u,d,px,top){
  gLab='Porokeratosis · Cornoid lamella';
  const w=det(px,0.95,5.2);
  oH=0.042;oE=0.668;
  if(!w)return;
  // Follow the same gently bowed layers through both the compact
  // eosinophilic keratin and the thin clefts between adjacent scales.
  const z=poroLayer(u,d),q=z/4.6,k=floor(q),v=z-(k+0.5)*4.6,
    edge=Math.round(q),split=sstep(0.19,0.89,vnoise(u/17,edge,9204)),
    fold=0.54*speck(u/12,z/6)+0.33*speck(u/29,z/8),
    cleft=line((q-edge)*4.6+fold,0.13+0.52*split,px+0.34),
    lam=0.735+0.13*speck(u/21,z/4.4)+0.165*speck(u/12,(z+fold)/1.4);
  oE=mix(oE,lam-(0.14+0.34*split)*cleft,w);
  oH=mix(oH,0.036+0.016*speck(u/19,z/2.2),w);
  // Most scales have lost their nuclei. Scattered flattened remnants
  // fade at different rates, particularly towards the projecting tip.
  const step=13+3*h2(k,top,9201),a=u+step*h2(k,top,9202),
    i=floor(a/step),h=h2(i,k,9203),fade=sstep(0,-24,k);
  if(h>0.74+0.15*fade){
    // Test the centre of a nucleus against both flanks and the curved
    // base, so the parakeratotic nuclei finish clear of the notch.
    const dx=a-(i+0.5)*step,uc=u-dx,z0=(k+0.5)*4.6;
    let dc=z0-0.005*uc*uc;
    for(let j=0;j<2;j++)dc+=z0-poroLayer(uc,dc);
    const tc=uc-poroCore(0,dc,top);
    if(poroMargin(uc,dc,top)<5||dc>10+42*sstep(81,6,abs(tc)+4))return;
    const b=v+0.21*sin(k+dx/5),t=h2(i,k,9205),
      dens=(0.225+0.66*t*t)*(1-0.25*fade),
      m=nucl(dx,b,2.75+1.67*h2(i,k,9206),0.49+0.24*t,1,0,px,dens,0.33);
    oH+=m*w;
    if(m>0.145&&px<2)gLab='Porokeratosis · Retained nucleus'
  }
}
function poroInjury(s,d,px){
  // Replace individual cells of the spinous lattice used by skin(). A
  // second, independent lattice would leave half nuclei around each halo.
  const w=det(px,1.5,6);
  if(!w)return;
  const v=d+24*(1-1/(1+d/24));
  voro3(s,v,11.5,0.78,214);
  const t=poroIn(s-vDx),vc=v-vDy,dc=(vc-48+hyp(vc,48))*0.5,kind=h2(vI,vJ,9206);
  if(abs(t)>32||dc<9||dc>25||kind<0.13)return;
  const fit=cellInr(vI,vJ,11.5,0.78,214),r=mn(5.9,fit+0.3),
    red=kind>0.68,k=w*sstep(r,r-1.18,vF);
  if(k){
    oE=mix(oE,red?1.23:0.14,k);
    oH=mix(oH,0.09+nucl(vDx-0.34,vDy,red?1.58:2.01,red?1.67:2.02,1,0,px,red?2.7:1.53,0.22),k);
    oR+=red?0.25*k:0;
    if(k>0.55)gLab=red?'Porokeratosis · Dyskeratotic keratinocyte':'Porokeratosis · Vacuolated keratinocyte'
  }
}
function poroThickness(t){
  return 1+0.16*sstep(346,55,abs(t))-0.4*sstep(114,653,t)
}
function poroInflammation(y,px,s,z,band){
  gLab='Porokeratosis · Lymphocytic infiltrate';
  const w=det(px,1.1,5);
  oH+=0.12*band*(1-w);
  if(!w)return;
  voro(s,z,9.3,0.67,9207);
  const u=s-vDx,v=z-vDy,t=poroIn(u),ramp=sstep(340,55,abs(t));
  if(h2(vI,vJ,9208)>=0.38*ramp)return;
  // Site each lymphocyte relative to the junction at its centre.
  skTk=poroThickness(t);
  const b=v-skinProfile(u,y/1000,0,false,px);
  skTk=1;
  if(b<10*hyp(1,skSlope)||b>116)return;
  const r=mn(3.26,cellInr(vI,vJ,9.3,0.67,9207)-0.12),dx=vDx,dy=vDy;
  // Keep lymphocytes out of the little capillaries in skin().
  voro(u,v,75,0.9,221);
  if(vF<9.5&&h2(vI,vJ,222)<0.35)return;
  const n=nucl(dx,dy,r,r*0.93,1,0,px,2.6,0.12);
  oH=mx(oH,w*n);
  if(n>1.3)gLab='Porokeratosis · Lymphocyte'
}
function poroWall(x,y,px){
  const X=x/1000,Y=y/1000,s=sarc(S.body,X,Y)*1000,t=poroIn(s),top=s<862944,
    dep=-1000*sdf(S.body,X,Y),notch=42*sstep(81,6,abs(t)),rim=sstep(346,55,abs(t)),
    central=sstep(114,653,t),shift=notch*sstep(210,65,dep),z=dep-shift;
  gOrg='Skin';
  skTk=poroThickness(t);
  const j=skinProfile(s,Y,0,false,px),d=z-skSC;
  if(d<0&&abs(t)<251){
    skTk=1;
    const u=poroCore(t,dep,top),a=poroMargin(u,dep,top);
    if(a>0){poroColumn(u,dep,px,top);return}
    const lift=poroShoulder(t);
    cornified(s,dep+lift,0,px);
    oE+=0.095*sstep(251,46,abs(t));
    gLab=lift>3?'Porokeratosis · Lamellar hyperkeratosis':'Stratum corneum';return
  }
  skJz=1;
  skin(x,y,px,mx(0,z),X,Y,0,S.body,2300);
  skJz=0;skTk=1;
  if(d>=0&&d<32&&abs(t)<82&&z<j-8){
    const w=sstep(68,34,abs(t));
    if(d<5){
      oE=mix(oE,0.55,w);oH=mix(oH,0.13,w);
      if(w>0.5)gLab='Porokeratosis · Loss of granular layer'
    }
    if(gLab==='Stratum spinosum')poroInjury(s,d,px)
  }
  if(gLab==='Papillary dermis'||gLab==='Reticular dermis'||gLab==='Dermis'){
    const band=rim*sstep(135,43,z-j)*sstep(4,18,z-j);
    if(band>0)poroInflammation(y,px,s,z,band)
  }else if(central>0.5&&(gLab==='Stratum basale'||gLab==='Stratum spinosum'||gLab==='Epidermis'))gLab='Porokeratosis · Attenuated epidermis'
}
