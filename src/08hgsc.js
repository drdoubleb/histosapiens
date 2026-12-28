// High-grade serous carcinoma. A dominant mass incorporates the lateral
// part of the right ovary. Leave the distal tube and the medial pole
// visible. Smaller deposits straddle the surface of the other ovary.
function hgMass(name,sh,kind,capsule){
  NEW(add(name,sh,0.3,hgTumor,{path:'hgsc',sex:0,hgKind:kind,hgCapsule:capsule}))
}
function hgOvaries(){
  hgMass('Right ovary',SP([[-61,820],[-58,818.6],[-54,819.1],[-49,823],[-47.3,827.7],
    [-48,831],[-46.4,834.8],[-46,839.7],[-42,840.6],[-40.4,842],[-36.6,842.9],
    [-37.9,845.7],[-36.6,847],[-40.6,849.8],[-43.1,849],[-48,847.4],[-52.8,850.1],
    [-57.5,850.45],[-60,848],[-64,845.7],[-65.9,840.6],[-65,837],[-66.4,834],
    [-65.5,830],[-63,827.7],[-63.3,823]],1.7,false,0.16),0);
  hgMass('Left ovary',SP([[47.5,839.1],[50.5,837.8],[53.8,838.7],[54,841.6],
    [52,843.1],[52.83,844.9],[51.6,845.94],[49,845.77],[47.9,845.16],[49.1,843.9],
    [47.4,842.2]],1,false,0.085),1);
  hgMass('Left ovary',EL(46.78,838.08,0.74,1.21,0.37,0.75),1)
}
function hgHepatic(capsule){
  hgMass('Liver surface',EL(-45.5,551.15,7.2,1.55,-0.059,1.2),2,capsule);
  hgMass('Liver surface',EL(-57,552.1,2.6,0.96,-0.11,0.9),2,capsule)
}
function hgPeritoneum(){
  hgMass('Rectouterine pouch',EL(9.6,876.55,2.4,1.3,-0.05,0.87),2);
  hgMass('Rectouterine pouch',EL(6.86,876.565,0.25,0.27,0,0.56),2);
  hgMass('Greater omentum',SP([[-81,705],[-79.1,703.5],[-77.8,706.5],[-78.5,710],
    [-77.4,715],[-78.3,722],[-77.7,728],[-78.4,731.5],[-77.4,738.8],[-78,742],[-77.8,746.1],
    [-79.4,750],[-81.6,748.6],[-82.1,744],[-81.1,741],[-82.6,736],[-81.3,730.8],
    [-82.8,726],[-81.8,719],[-82.3,713.6],[-81,710.6]],1.6,false,0.17),3);
  hgMass('Greater omentum',EL(-79.8,754.8,1.75,2.54,0.13,1.4),3);
  hgMass('Greater omentum',EL(-81,760.4,1.24,1.05,0.29,1),3);
  hgMass('Greater omentum',EL(-79.3,763.1,0.5,0.61,0,0.61),3)
}

// Millimeter-scale differences in the proportions of solid and papillary
// growth. Smaller implants have more intervening stroma. Cystic cavities
// are continuous with the clefts between papillae.
let hgSolid=0,hgCyst=0,hgRim=0,hgDead=0;
function hgDepth(x,y,d,kind){
  return -1000*d+(kind?176:302)*(vnoise(x/360,y/418,6331)-0.5)+
    63*(vnoise(x/81,y/93,6332)-0.5)
}
function hgGross(x,y,d,o){
  const kind=o.hgKind,p=vnoise(x/1580,y/1790,6333),m=vnoise(x/456,y/516,6334);
  hgRim=hgDepth(x,y,d,kind);
  // Leave a thin fibrous interface over the intact hepatic capsule.
  if(o.hgCapsule)hgRim=mn(hgRim,1000*sdf(o.hgCapsule,x/1000,y/1000)+61);
  hgCyst=-3000;hgDead=-3000;
  if(!kind){
    const u=x+56200,v=y-833500;
    hgCyst=mx(mx(4080-hyp(u+1190,v+4590),2810-hyp(u-1960,1.3*v-8160)),
      mx(1950-hyp(u+5580,v-6540),1220-hyp(u-5060,1.34*v+4050)))+1160*(m-0.5);
    hgDead=2150-hyp(u-2840,(v-110)*0.86)+1100*(m-0.5)+276*(vnoise(x/123,y/114,6335)-0.5)
  }
  hgSolid=c01(0.63+1.36*(p-0.5)+0.6*(m-0.5)+
    0.39*sstep(-750,130,hgDead)-0.78*sstep(-1430,80,hgCyst));
}
// Positive within tumor epithelium. The capillary follows the axial
// core. Interrupting branches produces free tips and detached clusters.
// In solid regions folds fuse, leaving narrow, angulated slits.
let hgChannel=0,hgBase=0;
function hgField(x,y,o){
  const u=x+48*sin(y/119)+31*(vnoise(x/71,y/66,6336)-0.5),
    v=y+53*sin(u/104)+34*(vnoise(u/94,y/78,6337)-0.5),
    s=hgSolid,g=o.hgKind===3?1:0,bulk=vnoise(x/179,y/205,6338),
    tip=mx(hgCyst+694*(bulk-0.58),194*(bulk-0.68)+25*sin(y/37)+92*sstep(0.77,1,s)),
    wiggle=vnoise(x/35,y/40,6340);
  unitBorder(u,v,224,0.91,6339,46,1);
  const axis=hyp(mx(0,vBS),mx(0,tip)),thick=11+16*bulk+4*s+g*13+7*wiggle;
  hgChannel=hyp(vB,mx(0,tip+8));
  hgBase=mn(axis-thick,hgRim-123-74*(1-s)-32*(bulk-0.5));
  // Accompanying slit-like lumina cross part of a solid nest.
  let gap=thick+26+93*s*s+32*(wiggle-0.5)+22*(vnoise(u/52,v/45,6341)-0.5)-axis;
  if(s>0.25){
    voro(0.49*u+0.22*v,2.04*v,94,0.93,6342);
    gap=mn(gap,vF-10-38*(s-0.82)-13*(h2(vI,vJ,6343)-0.5))
  }
  return mn(hgBase,gap)
}
const hgLabel='High-grade serous carcinoma · ',hgMet='Metastatic serous carcinoma · ';
function hgTumor(x,y,px,d,o){
  const kind=o.hgKind,label=kind?hgMet:hgLabel;
  hgGross(x,y,d,o);
  const rim=hgRim,solid=hgSolid,cyst=hgCyst,dead=hgDead;
  // Cells of the stroma stand clear of the epithelium, the vessels, the fat and the native tissue.
  if(px<CELL_PX&&rim>(kind===3?-160:-30))cellEdge=true;
  if(kind===3&&rim<1070){
    // Choose whole fat cells along the lobulated front. Preserve isolated
    // islands within the cake where tumor grows around the omental fat.
    if(rim< -160)return false;
    fatSeed(x,y);
    const dep=hgDepth(fcX,fcY,sdf(o.sh,fcX/1000,fcY/1000),kind);
    if(dep<0||dep<1100*(vnoise(fcX/221,fcY/319,6346)-0.41)+158*(h2(fcI,fcJ,6352)-0.5))return false
  }else if(rim<0)return false;
  if(cyst>510){gLab=label+'cystic space';oE=0.037;oH=0.007;return}
  if(dead>0){
    gLab=label+'tumor necrosis';
    oE=0.47+0.21*(vnoise(x/49,y/57,6350)-0.5)+0.045*lowGrain(x,y);
    oH=0.031;
    cellsN(x,y,px,5.7,0.09+0.29*sstep(430,0,dead),1.37,1.29,0.23,6351);
    return
  }
  const w=detL(px,11,132);
  if(w){
    const ep=hgField(x,y,o);
    if(ep>0){
      gLab=label+(solid<0.44?'papillary growth':solid>0.79?'solid growth':'fused papillae');
      hgCells(x,y,px,o,label,ep)
    }else if(hgBase<0){
      const core=hgChannel<25&&rim>200;
      gLab=label+(core?'fibrovascular core':'desmoplasia');
      hgStroma(x,y,px,label,core,o)
    }else{
      gLab=label+(cyst>0?'cystic space':solid>0.45?'slit-like space':'papillary space');
      oE=0.037;oH=0.007
    }
    if(w===1)return
  }else gLab=label+(rim<110?'desmoplasia':cyst>70?'cystic space':solid<0.44?'papillary growth':'invasive tumor');
  const ih=stainMode==='p53',space=sstep(-160,309,cyst),edge=sstep(210,30,rim),
    h=mix(ih?0.076+0.042*solid:0.14+0.135*solid-(kind===3?0.024:0),0.036,edge),e=mix(0.246+0.106*solid,0.538,edge);
  oH=mix(mix(h,0.007,space),oH,w);oE=mix(mix(e,0.037,space),oE,w);
  oY=mix(0.024*(1-space),oY,w);oR*=w;
  if(ih)oMarker=mix((1-space)*(1-edge)*(0.081+0.069*solid-(kind===3?0.022:0)),oMarker,w)
}

function hgStroma(x,y,px,label,core,o){
  const w=det(px,1.2,6),axis=hgChannel,room=-hgBase;
  fibro(x,y,px,core?0.41:0.564,6355);
  if(core){
    const lumen=line(axis,5.15,px);
    oE=mix(oE,0.075,lumen);oH*=1-lumen;
    if(axis<10){
      const cells=w?rbcM(x,y,px,6356,0.82):0;
      oR=lumen*mix(0.56,1.53*cells,w);
      if(cells>0.3&&axis<5.15)gLab=label+'capillary'
    }
  }else{
    // Rare laminated calcifications in the fibrous rim. Test the
    // center so the entire body belongs to the same side of the front.
    if(hgRim<132&&o.hgKind!==3){
      voro(x,y,316,0.94,6357);
      if(vF<23&&h2(vI,vJ,6358)<0.35){
        const r=14+8*h2(vI,vJ,6359),dx=vDx,dy=vDy,u=x-dx,v=y-dy,
          dep=hgDepth(u,v,sdf(o.sh,u/1000,v/1000),o.hgKind),
          t=hyp(dx,dy+0.07*dx)+0.55*sin(dx/4);
        if(t<r&&dep>43&&dep<75){
          oH=1.22+det(px,0.7,4)*(0.48*sin(1.57*t)+0.142*sin(2.7*t));
          oE=0.25+0.18*sstep(r,0,t);gLab=label+'psammoma body';return
        }
      }
    }
    // A patchy lymphocytic response in fibrous stroma.
    if(room>3)cellsN(x,y,px,10.5,0.49*sstep(0.34,0.9,vnoise(x/118,y/95,6360)),2.91,2.39,0.15,6361)
  }
}

// Re-evaluate the epithelial limits at each cell center. The cache is
// keyed by lesion as well as lattice site, independent of magnification.
let hgFit=null;
function hgNucleus(i,j,dx,dy,px,o,label,room){
  const k=((i+37*j)&255)*8,F=hgFit;
  if(F[k]!==i||F[k+1]!==j||F[k+2]!==o.hgKind){
    const h=hi(i,j,6364),x=(i+0.5+0.73*((h&65535)/65536-0.5))*11.8,
      y=(j+0.5+0.73*((h>>>16)/65536-0.5))*11.8;
    hgGross(x,y,sdf(o.sh,x/1000,y/1000),o);
    const edge=mn(-hgDead,hgField(x,y,o)),angle=PI*h2(i,j,6365),
      size=h2(i,j,6366),r=3.72+4.54*size*size;
    F[k]=i;F[k+1]=j;F[k+2]=o.hgKind;
    F[k+3]=edge<3.65?0:mn(0.77*edge,mn(r,mx(3.35,1.21*cellInr(i,j,11.8,0.73,6364))));
    F[k+4]=cos(angle);F[k+5]=sin(angle);F[k+6]=0.61+0.4*h2(i,j,6367);F[k+7]=size
  }
  const r=F[k+3];
  if(!r)return 0;
  // Fat cells left within the omental cake would slice the nuclei beside them.
  if(cellEdge&&o.hgKind===3&&(cellTry||dx*dx+dy*dy<(r+1)*(r+1))&&!cellAsk(i,j,6364,dx,dy,r,F[k+6]*r,F[k+4],F[k+5]))return 0;
  const u=dx*F[k+4]+dy*F[k+5],v=dy*F[k+4]-dx*F[k+5],t=h2(i,j,6368),z=h2(i,j,6369);
  if(t<0.022&&r>4.21){
    // Some of the dividing cells have three poles.
    const n=mitosis(u,v,mn(r,6.3),h2(i,j,33923),px,z<0.4?3:2,room);
    if(mitNear)gLab=label+(z<0.4?'atypical mitosis':'mitotic figure');
    return n
  }
  const q=F[k+7],b=F[k+6]*r,
    n=nucl(u+0.22*v*(t-0.5),v+0.135*(z-0.5)*(u*u-5)+0.66*q*sin(0.83*u+7*t),
      r,b,1,0,px,1.98+0.92*z,0.21+0.77*t);
  if(!n)return 0;
  if(stainMode==='p53'&&h2(i,j,6370)<0.963)oMarker=mx(oMarker,nM*(0.94+0.06*z));
  if(px<2&&nM>0.48)gLab=label+(r>5.85?'pleomorphic nucleus':'tumor nucleus');
  if(t<0.41||px>=1.55)return n;
  const d=hyp(u+0.21*r,v-0.26*b),w=aa(0.64+0.78*q-d,px)*det(px,0.48,1.55);
  if(w>0.4)gLab=label+'prominent nucleolus';
  oE+=0.53*w;
  return n+1.59*w
}
// ep is the distance here to the edge of the epithelium.
function hgCells(x,y,px,o,label,ep){
  const w=det(px,1.22,3.98);
  let h=0;
  oE=0.332;
  if(w){
    if(!hgFit)hgFit=new Float64Array(256*8).fill(NaN);
    voro2(x,y,11.8,0.73,6364);
    const a=wDx,b=wDy,i=wI,j=wJ,r=vF2,t=vF,z=h2(vI,vJ,6371),
      // The distance to the border between both cells.
      side=(r*r-t*t)/(2*hyp(vDx-a,vDy-b));
    mitClear=1;
    h=hgNucleus(vI,vJ,vDx,vDy,px,o,label,mn(side,ep));
    if(r<8.6+px)h=mx(h,hgNucleus(i,j,a,b,px,o,label,mn(-side,ep)));
    oE+=w*(0.067+0.165*(z-0.5)-0.116*mn(1,h)-0.078*line((r-t)*0.5,0.5,px));
    oE*=mix(1,mitClear,w)
  }
  const ih=stainMode==='p53';
  oH=mix(ih?0.138:0.394,0.087+h*(1-0.145*sstep(0.6,1.7,px)),w)-(ih?0.237:0.096)*w*(1-w);
  oY+=0.025*(1-w);
  if(ih)oMarker=mix(0.277,oMarker,w)
}
