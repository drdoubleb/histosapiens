// Patchy fibrosis in dependent, peripheral lung. The distance for this
// pattern extends farther from the surface than the thin pleural grid.
// Keep that second grid local to a lung first visited with UIP selected.
const UIP='UIP · ',uipGroups=[
  [-131000,515000,6100,9500,4171],[-128500,539600,5100,10000,4172],
  [-101000,539700,8000,4800,4173],[129700,539000,5400,10200,4174],
  [130000,496000,5800,9300,4175],[108000,536000,5400,6000,4176]
];
// Positive in old scar. Emphasize the septa between secondary lobules,
// with an irregular inner edge and islands of spared parenchyma.
function uipField(x,y,o){
  const depth=-1000*sdf(o.uipPleura,x/1000,y/1000),
    base=sstep(370000,533000,y),outer=sstep(66000,126000,abs(x)),
    sub=sstep(23500,1200,depth),
    a=x+1230*(vnoise(x/3400,y/4600,4110)-0.5),b=y+1800*(vnoise(x/5300,y/5110,4111)-0.5);
  unitBorder(a,b,12300,0.75,4112,1130,1);
  const band=sstep(2000,70,vBS);
  let q=5600*(0.58*base+0.15*outer+sub*(0.16+0.27*outer+0.04*base)+0.22*band-1.05)
    +4320*(vnoise(a/14400,b/11800,4113)-0.5)+2310*(vnoise(a/4550,b/3900,4114)-0.5)
    +1490*(vnoise(x/1090,y/862,4115)-0.5)+440*(vnoise(x/376,y/382,4116)-0.5);
  // Even the oldest scars retain small groups of distorted ducts.
  // Let the same pockets indent the edges of denser honeycomb fields.
  const pockets=2210*sstep(0.49,0.94,vnoise(x/1542,y/1276,4118))+
    1120*sstep(0.45,0.95,vnoise(x/372,y/504,4119));
  q-=pockets*sstep(-800,1030,q);
  if(y>475000)for(const r of uipGroups){
    const u=(x-r[0])/r[2],v=(y-r[1])/r[3];
    if(abs(u)<2.4&&abs(v)<2.4){
      const t=hyp(u,v),k=sstep(0.93,1.34,t);
      q=sMax(q,7600*(1.22-t)+k*(3150*(vnoise(a/2830,b/2920,4117)-0.5)-pockets),740)
    }
  }
  return q
}
// The finest variation of the lobular pattern spans hundreds of
// microns. Interpolate from the same grid at every power. A small
// rolling patch per lung keeps high-power tiles off the slow path.
function uipNode(o,i,j){
  const k=(i&127)+((j&127)<<7),id=i+2048*j;
  if(o.uipKeys[k]!==id){
    o.uipKeys[k]=id;
    o.uipValues[k]=uipField(i*96,j*96,o)
  }
  return o.uipValues[k]
}
function uipGrade(o,x,y){
  const u=x/96,v=y/96,i=floor(u),j=floor(v);
  return mix(mix(uipNode(o,i,j),uipNode(o,i+1,j),u-i),
             mix(uipNode(o,i,j+1),uipNode(o,i+1,j+1),u-i),v-j)
}
// Leave the native duct lattice in place at a scar's margin. As the
// wall thickens, progressively smaller, misshapen air spaces remain.
function uipAir(x,y,f){
  const drag=105*f;
  const a=x+34*(vnoise(x/95,y/95,131)-0.5)+drag*sin(y/327+x/653),
    b=y+34*(vnoise(x/95,y/95,132)-0.5)+drag*sin(x/235-y/541);
  const duct=240-voro(a,b,820,0.8,95);
  // Use the normal, scale-aware rounding. Overview workers may not
  // yet have initialized the grain used at cellular magnifications.
  if(secDetail)roundUnit(a,b,215,0.95,94,9);
  else unitBorder(a,b,215,0.95,94,9,1);
  return sMax(vBS-2.7-132*f,duct-298*f,14)
}
// Place an advancing front across an air space near a scar. Evaluate
// its orientation and eligibility at the center of the entire profile.
let uipU=0,uipV=0,uipHeight=0,uipWeight=0,uipRadius=0,uipPeak=0;
function uipFront(x,y,o){
  uipWeight=0;
  // The entire transition fits inside one 1.7 mm square, even
  // after jittering the centre. Store one decision per square.
  const i=floor(x/1700),j=floor(y/1700),row=i+128*j,cache=o.uipSites;
  let r=cache.get(row);
  if(r===undefined){
    const z=hi(i,j,4120),cx=(i+0.5+((z&65535)/65536-0.5)*0.24)*1700,
      cy=(j+0.5+((z>>>16)/65536-0.5)*0.24)*1700,q=uipField(cx,cy,o);
    r=null;
    if(abs(q)<365&&-sdf(o.sh,cx/1000,cy/1000)>=0.72){
      const nx=uipField(cx+280,cy,o)-uipField(cx-280,cy,o),
        ny=uipField(cx,cy+280,o)-uipField(cx,cy-280,o),l=hyp(nx,ny);
      // A small arterial or bronchiolar wall cannot cross the tuft.
      voro(cx,cy,5200,0.85,91);
      const h=h2(vI,vJ,92),R=190+430*h,L=1.55*R+6;
      if(l>155&&(h>=0.78||vF>R+661&&hyp(vDx-L*cos(70*h),vDy-L*sin(70*h))>0.55*R+661))
        r={cx,cy,c:nx/l,s:ny/l,r:12*floor(14+10*h2(row,0,4121)),h:64+49*h2(row,0,4122)}
    }
    cache.set(row,r)
  }
  if(!r)return;
  const dx=x-r.cx,dy=y-r.cy,dist=hyp(dx,dy);
  if(dist>=602)return;
  const u=uipU=dx*r.s-dy*r.c;
  uipV=dx*r.c+dy*r.s+13*sin(u/108)+8*sin(u/71);
  uipRadius=r.r;
  uipPeak=r.h;
  uipWeight=sstep(602,340,dist);
  uipHeight=uipDome(u)
}
function uipDome(u){
  const a=mx(0,1-u*u/(uipRadius*uipRadius));
  return a*a*(uipPeak+11*sin(u/63)+6*cos(u/38))
}
// Extend the young matrix into the underlying scar. Give its deep
// border a shallower curve than the surface, with the same two ends.
// The air space and its lining depend only on the original dome.
function uipRoot(u){
  const a=mx(0,1-u*u/(uipRadius*uipRadius));
  return 0.5*uipPeak*a*(0.4+0.6*a)
}
// A convex subepithelial cap of loose, pale matrix with stacked
// myofibroblasts. Count the epithelial cells along the curved surface.
function uipBud(x,y,px,d){
  const u=uipU,h=uipHeight,k=det(px,1.4,5.6);
  if(d<12){
    const n=floor(u/12),a=h2(n,1,4123),t=u-(n+0.5)*12,v=d-6.4-1.1*(a-0.5);
    gLab=UIP+'reactive type II pneumocytes';
    oE+=0.445+0.16*(a-0.5)+0.15*line(d-0.8,0.64,px)+0.084*line(6-abs(t),0.24,px);
    oH+=mix(0.372,0.098+nucl(t+(a-0.5)*2,v,3.86,3.38,1,0,px,1.79,0.75),k);
    return
  }
  const depth=h+uipRoot(u),fade=sstep(0,28,depth)*sstep(depth+10,depth-15,d-12);
  gLab=UIP+'fibroblastic focus';
  if(fade<1){
    fibro(x,y,px,0.61,4150);
    if(fade<0.5)gLab=UIP+'dense fibrosis';
    oH*=1-fade;oE*=1-fade
  }
  if(!fade)return;
  const w=uipV+0.56*h,v=w+3.5*sin(u/31+w/53);
  voro(u*0.57,v,12.6,0.66,4124);
  const i=vI,j=vJ;
  let n=0;
  if(k&&vF<5.5){
    // Keep each spindle between lining and scar. Test its centre in
    // the same curved coordinates used for the rows of spindle cells.
    const du=vDx/0.57,U=u-du,H=uipDome(U),V=v-vDy,
      W=V-3.5*sin(U/31+V/53),clear=mn(W+0.44*H-12,12+uipRoot(U)+0.56*H-W);
    if(clear>5){
      const a=0.53*(h2(i,j,4125)-0.5),r=mn(5.23+2.63*h2(i,j,4126),1.49*cellInr(i,j,12.6,0.66,4124));
      n=nucl(du,vDy,r,1.65+0.53*h2(i,j,4127),cos(a),sin(a),px,1.99,0.43);
      if(n>0.25)gLab=UIP+'myofibroblast'
    }
  }
  oH+=fade*(0.037+mix(0.101,n,k));
  oE+=fade*(0.192+0.096*vnoise(x/18,y/17,4128)+0.089*sin(v/2.4)*det(px,1,6)+0.19*mx(0,1-abs(vDy)*0.3))
}
function uipLung(x,y,px,o){
  if(y<344000)return false;
  if(y>480000)for(const r of uipGroups){
    if(abs(x-r[0])<=r[2]&&abs(y-r[1])<=r[3]&&uipHoney(x,y,px,r[0],r[1],r[2],r[3],r[4],o))return true
  }
  if(!o.uipPleura){
    retainGeometry('uip',()=>{o.uipPleura=o.uipValues=o.uipKeys=o.uipSites=null});
    o.uipPleura=mkShape(o.sh.poly,28,1.6);
    o.uipValues=new Float32Array(128*128);
    o.uipKeys=new Int32Array(128*128);
    o.uipSites=new Map()
  }
  // At overview scale most grid nodes would be used only once.
  const q=px<85?uipGrade(o,x,y):uipField(x,y,o);
  uipFront(x,y,o);
  const w=uipWeight;
  if(!w&&q< -680)return false;
  const f=sstep(-680,1260,q),fine=detL(px,13,141);
  if(f<1||w){
    const air=mx(0,1-f*1.65),far=0.021+0.561*(1-air*air),farH=0.004+0.021*sstep(0,0.33,f);
    if(!fine&&!w){
      gLab=UIP+'patchy fibrosis';oE+=far;oH+=farH;return true
    }
    let space=w!==1&&f<1?uipAir(x,y,f):-170;
    if(w)space=mix(space,-uipV-uipHeight,w);
    if(space>0){
      gLab=UIP+'residual air space'
    }else if(w===1&&abs(uipU)<uipRadius+12&&uipV<45+uipRoot(uipU)){
      uipBud(x,y,px,-space)
    }else{
      gLab=UIP+'fibrotic septum';
      fibro(x,y,px,0.61,4150)
    }
    if(!w&&f<0.06){
      const t=sstep(0,0.06,f),e=oE,h=oH,lab=gLab;
      oE=oH=0;gLab='Alveoli';
      normalAlveoli(x,y,px);
      oE=mix(oE,e,t);oH=mix(oH,h,t);oK*=1-t;oR*=1-t;
      if(t>0.5)gLab=lab
    }
    if(w<1&&fine<1){
      const k=mix(fine,1,w);
      oE=mix(far,oE,k);oH=mix(farH,oH,k);
      if(k<0.5)gLab=UIP+'patchy fibrosis'
    }
    return true
  }
  // Vary the collagen and include small groups of lymphocytes.
  // Taper both into the shared walls of honeycomb spaces.
  gLab=UIP+'dense fibrosis';
  // The lymphocytes grow fewer towards the edge of a group and the
  // fibroblasts more, each whole.
  const tone=sstep(1260,1580,q)*sstep(1920,1610,q),n=vnoise(x/264,y/185,4141),
    c=tone*sstep(0.68,0.87,n);
  if(px<CELL_PX&&n>0.55&&q>1235&&q<1945)cellEdge=true;
  fibFew=1-c;fibro(x,y,px,0.61+0.24*tone*(n-0.5),4150);fibFew=1;
  if(c){
    oH-=c*FIBH*(1-det(px,2,5));
    if(cellsN(x,y,px,10.7,0.74*c,2.71,2.32,0.09,4142)>0.5)gLab=UIP+'lymphocyte'
  }
  return true
}
