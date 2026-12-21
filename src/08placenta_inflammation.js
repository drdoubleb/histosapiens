// Acute chorioamnionitis. The maternal response in the free membranes
// and the fetal response in the cord have separate centres and routes.
// A broad front determines how far cells have migrated. Within it the
// density varies between patches and again over individual cell groups.
function placentalActivity(x,y){
  const a=0.16+0.47*vnoise(x/892,y/386,9488)+0.49*vnoise(x/161,y/107,9489);
  return c01(a*(0.12+1.32*vnoise(x/54,y/36,9481)))
}
function placentalPmn(x,y,px,front,fetal){
  const w=det(px,1.25,5.6),h=oH,e=oE;
  if(w<1){
    const q=front*placentalActivity(x,y)*(1-w);
    // Mean transmitted light through the small dark lobes and
    // intervening cytoplasm, replacing the covered tissue beneath.
    oH+=q*(0.196-0.075*e-0.47*h);
    oE+=q*(0.109-0.471*e);
    oY+=q*0.032
  }
  if(!w)return;
  // Test a whole cell at its own centre, then feather the extent of the
  // infiltrate so that the boundary never cuts a nucleus in two.
  voro(x,y,11.7,0.72,9482);
  if(vF>6.8+px*0.5)return;
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(h2(i,j,9483)>=placentalActivity(x-dx,y-dy))return;
  // Vary the angle and degree of flattening within the collagen. Through
  // the section a neutrophil may show two, three or four linked lobes.
  const a=TAU*h2(i,j,9485),c=cos(a),s=sin(a),z=h2(i,j,9484),
    k=mx(1.02+0.25*z,4.89/mx(2.96,cellInr(i,j,11.7,0.72,9482))),
    u=(c*dx+s*dy)*k,v=(c*dy-s*dx)*k*(1.01+0.39*h2(i,j,9486)),
    m=aa(6.24-hyp(u,v)+0.59*speck(x/4,y/4),px*k)*w*front;
  if(!m)return;
  const t=h2(i,j,9487),off=t>0.84?0:t<0.25?-0.19:0.97,
    skew=v-off-0.21*s*u;
  let d=hyp((abs(u)-2.52)*(1.04+0.09*c),skew*(0.84+0.16*z));
  if(t>=0.25)d=mn(d,hyp((u-0.54*c)*0.89,(t>0.84?abs(v):-v)-2.48));
  const strand=abs(hyp(u,v-0.14)-2.54),
    lobe=nucl(d,0,1.93,1.93,1,0,px*k,2.49-0.23*z,0.12),
    thin=v<off+0.18?1.68*aa(0.27-strand,px*k)*det(px,0.4,1.46):0;
  oH+=m*(mx(lobe,thin)*(1-0.24*sstep(0.55,1.9,px))-h);
  oE+=m*(0.31+0.16*det(px,0.43,1.6)*speck(x*1.5,y*1.5)-e);
  if(m>0.4&&px<2)gLab=fetal?'Fetal neutrophil':'Maternal neutrophil'
}

// In the posterior reflected membranes the infiltrate traverses smooth
// chorion and reaches the amnion. Keep the epithelial lining intact.
function maternalChorio(x,y,px,d){
  if(x< -23200||y<776000||y>852000||d<20)return;
  const spread=sstep(-23200,-12000,x)*sstep(776000,816000,y)*sstep(852000,844000,y),
    front=spread*sstep(20,67,d)*sstep(250,207,d);
  if(front>0.18)gLab='Acute chorioamnionitis · '+gLab;
  placentalPmn(x,y,px,front,false)
}

// The vein and one of the two arteries show mural neutrophils migrating
// into the adjacent jelly. Follow the vein's undulating outer edge. Spare
// the luminal blood, intact endothelium and the opposite artery.
function inflamedCord(x,y,px,u,g,depth){
  if(u< -1880||u>4740)return;
  const gap=abs(u-115*sin(g/955))-1520-84*sin(g/1246),
    vein=sstep(590,35,gap)*(u<0?sstep(-1880,-1540,u):1),
    artery=sstep(1640,2100,u)*sstep(4680,3870,u)*sstep(-2900,-6800,g)*sstep(-13300,-10400,g),
    front=mx(vein,artery)*sstep(-2600,-5040,g)*sstep(0,12,depth);
  if(!front)return;
  if(front>0.18)gLab='Funisitis · '+(gLab==='Umbilical vein'?'Umbilical phlebitis':
    gLab==='Umbilical artery'?'Umbilical arteritis':"Wharton's jelly");
  placentalPmn(x,y,px,front,true)
}
