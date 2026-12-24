// Papillary fibroelastoma. The section runs down the pedicle, then in
// and out of a fan of much finer avascular fronds. Coordinates in µm
// along the stalk and across it, with the origin on the atrial surface.
function pfeBranches(){
  const {paths,branch}=branchList();
  branch(0, -25,0,299, 425,-60,208, 810,-38,254, 1220,37,320, 1560,-80,178, 2020,-160,97, 2360,-135,121);
  branch(0, 980,-90,202, 1270,-508,163, 1660,-795,115, 1992,-950,130, 2370,-1210,86, 2750,-1410,107);
  branch(0, 1320,-520,104, 1350,-952,75, 1300,-1320,112, 1330,-1720,87, 1500,-2060,62);
  branch(0, 1310,-1100,59, 1110,-1330,51, 1000,-1620,72);
  branch(0, 1460,-663,123, 1634,-1118,57, 1880,-1460,88, 2070,-1815,56, 2380,-2110,69);
  branch(0, 1860,-1410,62, 1940,-1800,42, 1880,-2060,88);
  branch(0, 1990,-965,92, 2370,-867,52, 2915,-965,104, 3440,-1110,78, 3840,-1360,66);
  branch(0, 2780,-948,57, 3110,-1200,52, 3300,-1470,81, 3540,-1630,37);
  branch(0, 978,-120,141, 910,-466,72, 975,-800,94, 908,-1000,64);
  branch(0, 1340,-64,155, 1900,-488,110, 2260,-575,96, 2680,-539,53);
  branch(0, 1980,-143,83, 2510,-340,52, 2920,-315,88, 3420,-502,105, 4050,-433,91);
  branch(0, 2900,-332,56, 3270,-212,64, 3600,-193,44, 3890,-54,76);
  branch(0, 1200,115,189, 1750,185,135, 2280,282,73, 2710,152,89, 3070,120,69, 3310,195,39);
  branch(0, 1820,198,107, 2140,514,87, 2680,680,125, 2940,799,75, 3360,743,92, 3720,812,52);
  branch(0, 2630,700,93, 2900,1143,67, 3170,1350,103, 3560,1450,71);
  branch(0, 3040,1250,71, 3210,1605,39, 3390,1860,62);
  branch(0, 1020,65,168, 1370,497,160, 1555,907,97, 1870,1240,135, 2080,1600,101, 2130,1830,59);
  branch(0, 1580,949,88, 1920,954,74, 2200,1194,104, 2540,1260,76);
  branch(0, 1410,580,99, 1740,590,68, 2060,758,51);
  branch(0, 1135,262,93, 1000,671,101, 1090,986,67, 1330,1340,83, 1355,1690,53);
  branch(0, 1010,690,55, 740,1030,63, 691,1320,39);
  branch(0, 1750,1160,81, 1680,1480,51, 1800,1710,77, 1760,2090,62);
  // Keep transverse and oblique profiles clear of one another and of
  // the long branches. Most are cut across small twigs near the tips.
  const grid=branchGrid(paths,74,144,64,214),cuts=[];
  for(let i=0;i<2470;i++){
    const u=465+4010*h2(i,0,4211),v=4920*h2(i,1,4211)-2460;
    if(hyp((u-2470)/2150,v/2400)>0.87+0.26*h2(i,2,4211))continue;
    const a=atan2(v,u-721)+0.94*(h2(i,3,4211)-0.5),c=cos(a),s=sin(a);
    const r=30+79*h2(i,4,4211),z=h2(i,5,4211),l=r*(0.13+3.91*z*z);
    let clear=true;
    for(let j=0,n=Math.ceil(2*l/48);j<=n&&clear;j++){
      const x=u+c*l*(2*j/n-1),y=v+s*l*(2*j/n-1);
      if(pfeDistance(grid,x,y)<r+23)clear=false;
      for(const b of cuts){
        const dx=x-b.u,dy=y-b.v,t=mx(-b.l,mn(b.l,dx*b.c+dy*b.s));
        if(hyp(dx-t*b.c,dy-t*b.s)<r+b.r+21){clear=false;break}
      }
    }
    if(!clear)continue;
    cuts.push({u,v,l,c,s,r});
    branch(1,u-c*l,v-s*l,r*(0.58+0.46*h2(i,6,4211)), u,v,r, u+c*l,v+s*l,r*(0.57+0.52*h2(i,7,4211)))
  }
  return branchGrid(paths,74,144,64,216)
}

let pfeRadius=0;
function pfeDistance(grid,u,v){
  const list=grid[floor(u/144)+64*floor(v/144)];
  let best=160,radius=0;
  if(!list){pfeRadius=0;return best}
  for(let i=0;i<list.length;){
    const p=list[i].p;
    let d=1e4,r=0;
    do{
      const e=list[i++],x=u-e.X,y=v-e.Y,t=c01((x*e.dx+y*e.dy)*e.q);
      const R=e.r+t*e.dr,D=hyp(x-t*e.dx,y-t*e.dy)-R;
      if(D<d){d=D;r=R}
    }while(i<list.length&&list[i].p===p);
    const k=p.name?4:mn(56,r*0.7);
    radius=mix(radius,r,sstep(k,-k,d-best));best=sMin(best,d,k)
  }
  pfeRadius=radius;
  return best
}

// Fewer erythrocytes remain between the fronds. Sample the washout
// at cell centres on the chamber's own packedRed lattice. An individual
// cell is present or absent as a whole, even at the edge of a pale gap.
function pfeFill(x,y,wash){
  const patch=0.32*speck(x/358,y/411)+0.21*speck(y/127,x/164)+0.095*speck(x/39,y/47);
  return 1-wash*c01(0.94+patch)
}
function pfeFits(x,y,rank,grid,edge){
  const a=0.916515*(x-42012)-0.4*(y-455792),b=0.4*(x-42012)+0.916515*(y-455792);
  return rank<233*pfeFill(x,y,pfeWash(a,b))&&(edge>=23||pfeEdge(grid,a,b,x,y)>=5.2)
}
function pfeWash(u,v){
  return sstep(1.19,0.52,hyp((u-2530)/2410,v/2450))*sstep(0,726,u)
}
function pfeEdge(grid,u,v,x,y){
  const U=u+49*speck(x/238,y/212)+13*speck(x/64,y/71);
  const V=v+76*speck(y/215,x/310)+12*speck(y/87,x/50);
  return pfeDistance(grid,U,V)
}
function papillaryFibroelastoma(x,y,px,d,o){
  const dx=x-42012,dy=y-455792,u=0.916515*dx-0.4*dy,v=0.4*dx+0.916515*dy;
  if(px>=390||u< -160||u>5520||abs(v)>3320)return false;
  if(!o.fan){o.fan=pfeBranches();retainFields(o,'fan')}
  const edge=pfeEdge(o.fan,u,v,x,y),r=pfeRadius;
  const face=u<520?1000*sdf(o.leaf.sh,x/1000,y/1000):1000;
  const foot=u<380&&abs(v)<550&&edge<146;
  // Insert the stalk into the superficial collagen, keeping the deeper
  // leaflet layers intact. A single lining turns onto the stalk.
  const depth=foot?-sMin(face,edge,149):-edge;
  if(face<=0&&(!foot||edge>132||face< -104))return false;
  const t=depth+1.9*speck(x/21,y/25)+0.8*speck(x/7,y/6);
  // Section a single layer of flattened nuclei. A tangential cut
  // through a cell catches less of its nucleus or misses it altogether.
  let nucleus=0;
  if(t<6&&t> -3){
    voro(x,y,13.9,0.83,4221);
    const a=5.1+1.6*h2(vI,vJ,4222),b=1.55+0.87*h2(vI,vJ,4223);
    nucleus=aa((1-hyp(vF/a,(t-0.68)/b))*b,px+0.19)
  }
  if(t<0&&nucleus<0.14){
    const wash=pfeWash(u,v);
    if(face<=0||!wash)return false;
    const fraction=pfeFill(x,y,wash),w=det(px,1.35,4);
    const red=w?cardiacRed(x,y,px,pfeFits,o.fan,edge):0;
    oR+=mix(fraction*(0.952+0.048*fraction),0.28*fraction-Math.log(1-0.71*red)/0.82,w);
    if(px>1&&px<48)oR+=sqrt(fraction)*sstep(1,4,px)*(0.16*speck(x/6.5,y/6.2)*det(px,4,10)+0.13*lowGrain(x,y)*det(px,8,48));
    oE+=mix(0.06,0.16,w)*(0.28+0.72*fraction);oY+=0.044*red*w;
    gOrg='Left ventricle';gLab='Blood';return true
  }
  const coat=mn(r*0.61,31)*(0.78+0.68*speck(y/96,x/84)+0.46*speck(x/52,y/71));
  // The denser fibroelastic centre may nearly fill the papilla or
  // leave a broad, eccentric, pale myxoid zone beneath the endothelium.
  const core=sstep(-4,4,t-coat),w=det(px,2,7);
  const fold=t+4*speck(x/39,y/47)+1.3*speck(x/16,y/14);
  const lamella=0.175*speck(fold/3.1,(x+y)/73)+0.174*speck(fold/8,(x-y)/64);
  oE+=mix(0.147,0.603+0.17*speck(x/68,y/77)+lamella*det(px,3,15),core);
  oH+=mix(0.135,0.093,core)+0.048*speck(x/13,y/15);
  if(t>3&&w){
    voro(x,y,42,0.94,4215);
    if(vF<6&&h2(vI,vJ,4216)<0.30){
      const a=h2(vI,vJ,4217)*PI;
      oH+=nucl(vDx,vDy,4.9,1.48,cos(a),sin(a),px,1.74,0.33)*w*sstep(3,7,t)*(1-0.85*core)
    }
  }
  gLab=u<810?'Fibroelastoma · stalk':core>0.5?'Fibroelastoma · fibroelastic core':'Fibroelastoma · myxoid layer';
  if(t<6){
    const layer=aa(2.2+0.58*nucleus-t,px);
    oE+=layer*0.25;
    oH+=mix(0.37*layer,0.12*layer+1.86*nucleus*(1+0.21*speck(x,y)),w);
    if(layer>0.5)gLab='Fibroelastoma · endothelium'
  }
  if(face<0){
    const keep=mx(sstep(0,-92,face),sstep(22,132,edge));
    const h=oH,e=oE;
    oH=oE=0;
    valveLeaflet(x,y,px,edge>120?face/1000:mn(-0.003,face/1000),o.leaf);
    oE=mix(e,oE,keep);oH=mix(h,oH,keep);
    if(keep<0.5)gLab='Fibroelastoma · stalk'
  }
  return true
}
