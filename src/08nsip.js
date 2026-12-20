// Fibrotic NSIP. Both bases are involved to much the same degree,
// with relative sparing of the first millimetre beneath the pleura.
const NSIP='NSIP · ';
function nsipGrade(x,y,dep){
  if(y<364000||dep<900)return 0;
  const base=y>474000?1:sstep(381000,457000,y+34000*(vnoise(x/15730,y/14832,4521)-0.5)),
    edge=dep>=1990?1:sstep(990,1900,dep+180*(vnoise(x/2743,y/3615,4522)-0.5));
  return base*edge
}
// Widen the normal septa in place. The ducts stay open. The fibrous
// tips projecting into them and the angles between septa round off.
function nsipDepth(x,y,q,orient){
  const u=x+34*(vnoise(x/95,y/95,131)-0.5),v=y+34*(vnoise(x/95,y/95,132)-0.5);
  const end=244-voro(u,v,820,0.8,95),sx=vDx,sy=vDy;
  const a=2.7+q*(12+8.2*vnoise(x/307,y/242,4523)+3.3*(vnoise(x/66,y/81,4524)-0.5));
  roundUnit(u,v,215,0.95,94,9+26*q);
  // At a duct mouth turn the surface cells around the free end.
  const b=mx(0,vBS);
  if(end<=0)return a-b;
  if(orient&&end<30){
    const k=end/(244-end),ax=b*vNx+k*sx,ay=b*vNy+k*sy,r=hyp(ax,ay);
    if(r>0){vNx=ax/r;vNy=ay/r}
  }
  return a-hyp(b,end)
}
function nsipCell(x,y,px,w,sh){
  voro(x,y,11.8,0.6,4525);
  const i=vI,j=vJ,r=vF,dx=vDx,dy=vDy;
  if(r>7)return;
  // Use the wall thickness, orientation and clearance at the cell
  // centre, even across the taper into spared subpleural lung.
  const u=x-dx,v=y-dy,dep=-1000*sdf(sh,u/1000,v/1000),q=nsipGrade(u,v,dep),
    z=h2(i,j,4526),b=h2(i,j,4527),d=nsipDepth(u,v,q,true),
    fit=cellInr(i,j,11.8,0.6,4525);
  if(d< -0.7||fit<2.94)return;
  if(d<3.7){
    if(q>0.3&&fit>4&&z<0.08+0.87*sstep(0.41,0.69,vnoise(u/87,v/83,4528))){
      // Plump regenerating cells bulge into the airspace. Pale
      // vesicular nuclei stand out against granular cytoplasm.
      const radius=mn(fit,5.45+1.4*b),s=dx*vNy-dy*vNx,t=dx*vNx+dy*vNy,
        m=aa(0.9*radius-sqrt(r*r-0.72*(s*t)*(s*t)/(r*r+0.01)),px)*w;
      if(m>0.5)gLab=NSIP+'reactive type II pneumocyte';
      oE=mix(oE,0.51+0.18*speck(x,y),m);
      oH=mix(oH,0.14,m)+w*nucl(dx,dy,radius*0.68,radius*0.61,1,0,px,1.95,0.81)
    }else if(d>=0&&d<2.1){
      const m=aa(1.63-hyp((dx*vNy-dy*vNx)*1.63/mn(fit,5.3),dx*vNx+dy*vNy),px)*w;
      oE=mx(oE,0.54*m);oH+=w*nucl(dx,dy,mn(4.91,fit),1.28,-vNy,vNx,px,1.9,0.27);
      if(w*nM>0.5)gLab='Type I pneumocyte'
    }
    return
  }
  const room=mn(fit,d*0.88),cluster=sstep(0.23,0.79,vnoise(u/112,v/124,4529))*q;
  if(z<0.13&&room>3.3){
    const a=mn(6,room),s=dx*vNy-dy*vNx,t=dx*vNx+dy*vNy,
      m=aa(3.15-hyp(s*3.15/a,t),px)*w;
    if(m>0.5)gLab='Alveolar capillary';
    oE=mix(oE,0.04,m);oH*=1-m;
    if(b>0.27)oR+=m*1.65*redCut(s,t,px,3,hi(i,j,4530),0.88)
  }else if(z<0.22+0.47*cluster){
    if(room>4.6&&b<0.15&&q>0.5){
      oH+=w*plasmaCell(dx,dy,px,w,room,TAU*z);
      if(gLab==='Plasma cell')gLab=NSIP+'interstitial plasma cell'
    }else{
      const m=aa(mn(room,3.65)-r,px)*w;
      if(m>0.5)gLab=NSIP+'interstitial lymphocyte';
      oE-=0.19*m;oH+=w*nucl(dx,dy,2.39+b*0.54,2.54,1,0,px,2.42,0.07)
    }
  }else if(z<0.77){
    const a=atan2(vNx,-vNy)+0.76*(b-0.5);
    oH+=w*nucl(dx,dy,mn(5.78,room),1.34,cos(a),sin(a),px,1.86,0.24);
    if(w*nM>0.5)gLab=NSIP+'spindle cell'
  }
}
function nsipLung(x,y,px,dep,sh){
  const q=nsipGrade(x,y,dep);
  if(!q)return false;
  const wall=detL(px,12,126),cells=det(px,1.8,6.7);
  if(wall){
    const d=nsipDepth(x,y,q,false),m=mn(aa(d,px),(5.4+32*q)/px),
      grain=secDetail&&m?secDetail*(0.42*(vnoise(x/42+y/76,d/3.4,4532)-0.5)
        +0.18*(vnoise(x/24-y/29,d/1.7,4531)-0.5)):0;
    oE+=(0.54+grain)*m;oH+=m*mix(0.134,0.023,cells);
    if(d>=0)gLab=NSIP+'fibrotic septum';
    if(cells&&d> -16)nsipCell(x,y,px,cells,sh)
  }
  if(wall<1){
    if(wall<0.5)gLab=NSIP+'interstitial fibrosis';
    // Mean light measured across the lower lobe at 0.5 µm/px.
    oE=mix(0.021+0.077*q,oE,wall);
    oH=mix(0.004+0.029*q,oH,wall);
    oY+=0.013*q*(1-wall)
  }
  // Blend back the ordinary capillaries and pneumocytes over the
  // last few alveoli. No cell is cut by the limit of involvement.
  if(q<0.18){
    const t=sstep(0,0.18,q),e=oE,h=oH,r=oR,lab=gLab;
    oE=oH=oR=0;gLab='Alveoli';
    normalAlveoli(x,y,px);
    oE=mix(oE,e,t);oH=mix(oH,h,t);oR=mix(oR,r,t);oY*=t;oK*=1-t;
    if(t>0.5)gLab=lab
  }
  return true
}
