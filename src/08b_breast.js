// Invasive breast carcinoma of no special type. This section takes the
// projected breast as the right one. App 1 is its sagittal outline. A
// small group of in situ ducts occupies a native duct site on the upper
// shoulder of the mass. All coordinates within each tissue are in um.
function idcBreast(){
  // Li-Fraumeni shares the primary and in situ ducts. The axillary
  // deposit belongs only to the case illustrating regional spread.
  const ducts=EL(-91.16,405.52,1.29,1.14,-0.38,0.38);
  // The projections are asymmetric. Dense scar at the centre, tapering
  // bands of collagen and small groups of tumour at the tips.
  const P=[[-103.7,409.4],[-105.8,408.7],[-102.8,408.3],[-102.2,407.5],
    [-103.4,405.8],[-105.7,404.3],[-102.2,405.2],[-101.3,406],[-100.8,404.6],[-102.5,401.1],[-99.5,404.2],
    [-98.8,403.4],[-98.7,402.8],[-97.95,403.1],[-96.7,404.2],[-95.9,403.4],
    [-95.4,400.8],[-96.1,398.4],[-94.4,400.5],[-94.1,403.3],[-93.7,404.7],[-92.9,404.4],[-92.1,404.9],
    [-91.9,406.4],[-90,406.72],[-88.6,405.93],[-89.3,407.64],[-89.66,408.71],
    [-88.6,409.13],[-85.5,408.8],[-88.7,410.11],[-90.1,410.8],[-89.3,412.5],
    [-88.5,414],[-89.1,416.5],[-90.4,413.2],[-91.2,413.7],[-91.3,414.9],[-92.4,414.8],
    [-94.4,415.8],[-93.3,416.4],[-95.2,416.9],[-96.8,417.2],[-98,417.75],
    [-98.1,419.5],[-99.2,416.7],[-99,414.9],[-100.9,415.9],[-104.9,420.3],
    [-102.5,415.2],[-102.7,413.5],[-104.3,413.8],[-106.9,413.8],[-108.3,415.4],[-106.1,412.8],[-104.4,412.5],
    [-104.3,411.1],[-109.5,410.8]];
  const mass=mkShape(crSpline(P,true,0.28),2.2,0.082);
  for(const path of ['idc','lfs']){
    const extra={path,sex:0,app:1};
    NEW(add('Breast',ducts,0,idcDucts,extra));
    NEW(add('Breast',mass,0.61,idcMass,extra))
  }
}
function idcAxilla(){
  // Match the long axis of the right axillary node. Keep its capsule,
  // hilum and a rim of lymphoid tissue, including the far cortex.
  const P=[[-152.9,396.78],[-152.2,395.91],[-150.85,395.78],[-149.57,396.21],
    [-148.79,396.36],[-147.59,397.51],[-146.93,398.84],[-147.01,399.77],
    [-147.73,400.03],[-148.75,399.7],[-149.6,400.12],[-150.55,399.3],
    [-151.78,398.99],[-151.97,398.17],[-152.97,397.7]];
  NEW(add('Axillary lymph node',mkShape(crSpline(P,true,0.17),1.42,0.05),0.26,idcMass,
    {path:'idc',sex:0,node:true}))
}
function idcDepth(x,y,d,node){
  return -1000*d+(node?164:528)*(vnoise(x/644,y/644,2311)-0.5)+
    (node?87:193)*(vnoise(x/158,y/158,2312)-0.5)
}
// The same smooth field sets the front of invasion in the desmoplastic
// stroma and the positions of adipocytes trapped along its outer edge.
function idcMargin(x,y,depth){
  return mn(depth,depth-1210*(vnoise(x/300,y/300,2313)-0.51))
}
// A thin cuff of lymphoid tissue separates the deposit in a node from the sinus: um inside its uneven edge.
function idcRim(x,y,depth){return depth-25-38*vnoise(x/52,y/52,2315)}
function idcMass(x,y,px,d,o){
  const node=!!o.node,depth=idcDepth(x,y,d,node);
  if(depth< -231)return false;
  // Decide at the fat cell centre. Leave whole adipocytes caught inside
  // the spicules, both individually and in groups. Normal lobular fat
  // is allowed right up to the outer margin.
  if(!node&&px<CELL_PX&&depth<1400)cellEdge=true;
  if(!node&&depth<1350){
    fatSeed(x,y);
    const e=idcDepth(fcX,fcY,sdf(o.sh,fcX/1000,fcY/1000),false);
    if(e<0)return false;
    if(idcMargin(fcX,fcY,e)<111*(h2(fcI,fcJ,2314)-0.42)){
      gLab='Adipose tissue';fat(x,y,px);return}
  }else if(depth<0)return false;
  const label=node?'Metastatic breast carcinoma':'Invasive ductal carcinoma';
  if(node){
    const rim=idcRim(x,y,depth);
    if(px<CELL_PX&&abs(rim)<(rim<0?38:9))cellEdge=true;
    if(rim<0)return false}
  const den=idcCrowd(x,y,node),w=det(px,14,82);
  if(w){
    idcDetail(x,y,px,o,label,depth,den);
    if(w===1)return
  }else gLab=label;
  // Fits to area means of transmitted light, binned by local cell
  // density. The node has a more cellular stromal background.
  const H=node?0.14+0.084*den:0.115+0.106*den;
  oH=mix(H,oH,w)-0.034*w*(1-w);
  oE=mix(0.522-0.214*den+0.071*den*den,oE,w);
  oY=mix((node?0.015:0.013)+0.006*den,oY,w)
}
function idcCrowd(x,y,node){
  const scar=node?0:sstep(4490,680,hyp(x+97400,y-409400));
  return c01((node?0.71:0.44)+1.11*(vnoise(x/1030,y/1030,2316)-0.5)+
    0.61*(vnoise(x/314,y/314,2317)-0.5)-0.61*scar)
}
// The same architecture throughout the breast and node. Shear twice
// so neighbours bend together. A variable number form angular tubules.
// Others grow in solid sheets, narrow cords or irregular cohesive nests.
let idcWall=0,idcTubule=0,idcCord=0;
function idcField(x,y,o,den){
  const u=x+55*sin(y/97)+39*(vnoise(x/86,y/105,2318)-0.5),
    v=y+49*sin(u/78)+23*(vnoise(u/64,y/60,2319)-0.5);
  unitBorder(0.81*u,1.13*v,141,0.89,2320,37,1);
  // A single decision per transformed profile, even if the wall
  // traverses several patches. Spacing varies in the surrounding field.
  const k=(2320&15)*80,cx=sides[k+78]/0.81,cy=sides[k+79]/1.13,
    patch=vnoise(cx/332,cy/332,2321),turn=vnoise(x/43,y/43,2322)-0.5,
    gap=28-28*den+22*(h2(vI,vJ,2323)-0.5),
    tubule=h2(vI,vJ,2324)<0.69*patch+(o.node?-0.09:0.027);
  let e=0.78*vBS+0.22*(70-vF)-gap+(tubule?9:22)*turn;
  idcCord=0;
  if(!tubule){
    // A tongue of solid epithelium may taper to a cord a few cells across.
    const q=vnoise(cx/266,cy/266,2325);
    if(q<0.48){
      const c=14-abs(vDx*0.38+vDy-22*sin(vDx/30))+76*sstep(0.23,0.48,q);
      e=sMin(e,c,13);idcCord=c<27?1:0
    }
  }
  e=mn(e,vBS-3);
  // Taper the advancing nests to solid strands between islands of fat.
  const d=sdf(o.sh,x/1000,y/1000);
  if(d> -1.15){
    const depth=idcDepth(x,y,d,!!o.node),room=o.node?depth-60:idcMargin(x,y,depth);
    e=sMin(e,0.31*(room-112),21)
  }
  idcTubule=tubule?1:0;
  idcWall=tubule?19+9*h2(vI,vJ,2326)+4*turn:1e5;
  return e
}
function idcDetail(x,y,px,o,label,depth,den){
  const node=!!o.node;
  if(depth<108)return idcScar(x,y,px,o,label,den,depth);
  const e=idcField(x,y,o,den);
  if(e<0){
    if(px<11&&e< -1){
      voro(x,y,83,0.87,2327);
      const r=6+8*h2(vI,vJ,2328);
      if(vF<r&&h2(vI,vJ,2329)<0.46){
        // Fit the entire profile between nests and clear of trapped fat.
        const a=vDx,b=vDy,t=vF,i=vI,j=vJ,u=x-a,v=y-b,
          d=idcDepth(u,v,sdf(o.sh,u/1000,v/1000),node);
        if((node?d>153:idcMargin(u,v,d)>336)&&idcField(u,v,o,idcCrowd(u,v,node))< -1.67*r){
          vesselRing(x,y,px,a,b,t,r,2.4,hi(i,j,2330));
          gLab=label+' · stromal vessel';return
        }
      }
    }
    return idcScar(x,y,px,o,label,den,depth)
  }
  if(e>idcWall){gLab=label+' · tubule lumen';oE+=0.054+0.16*h2(vI,vJ,2331);oH+=0.017;return}
  gLab=label+(idcTubule?' · angular tubule':idcCord?' · cord':' · solid nest');
  idcCells(x,y,px,node?1:0,label,o)
}
// Do not interrupt the collagen texture at a nest. Keep fibroblast
// and lymphocyte nuclei on the stromal side and out of one another.
function idcScar(x,y,px,o,label,den,depth){
  const node=!!o.node;
  gLab=label+(node?' · stroma':' · desmoplasia');
  const f=sstep(0.46,0.86,vnoise(x/212,y/212,2332)),cuff=node?sstep(213,78,depth):0;
  let dense=0.67-0.15*den-0.13*f-0.115*cuff;
  // The collagen frays into the lymphoid tissue, here over a few um, there over several cells.
  if(node&&depth<130)dense=mix(0.3,dense,sstep(-4,14+52*vnoise(x/61,y/61,23041)+17*(vnoise(x/13,y/13,23042)-0.5),idcRim(x,y,depth)));
  fibro(x,y,px,dense,2333);
  if(px<5&&oH>0.018&&idcField(x-vDx,y-vDy,o,den)> -7)oH=0;
  const w=det(px,1.2,5.4),occ=0.14+0.43*f+(node?0.18:0)+0.27*cuff;
  let n=0;
  if(w){
    // Let the lymphoid background of a node continue into the stroma.
    voro(x,y,10.8,0.81,2334);
    if(vF<3.2+px/2&&h2(vI,vJ,2335)<occ){
      const a=vDx,b=vDy,u=x-a,v=y-b,i=vI,j=vJ,
        r=mn(cellInr(i,j,10.8,0.81,2334),2.63*(0.85+0.3*h2(i,j,2336)));
      if(idcField(u,v,o,idcCrowd(u,v,node))< -3.4){
        voro(u,v,36,0.9,909);
        if(vF>9.4||h2(vI,vJ,910)>=0.45){
          n=nucl(a,b,r,0.88*r,1,0,px,2.29,0.14);
          if(cellEdge&&(n>0||cellTry)&&!cellAsk(i,j,2334,a,b,r,0.88*r,1,0))n=0}
      }
    }
  }
  oH+=mix(0.159*occ,n*(1-0.13*sstep(0.65,2,px)),w);
  const z=sstep(0.6,4.8,px);oE*=1-0.031*z;oY+=0.011*z
}
// Malignant nuclei are measured in a common cell lattice. Fit each one
// against both the outside of the nest and any nearby lumen at its own
// centre. The cache is independent of magnification and tile position.
let idcCache=null;
function idcNucleus(i,j,dx,dy,px,form,label,o,room){
  const F=idcCache,k=((i+17*j)&255)*7;
  if(F[k]!==i||F[k+1]!==j||F[k+2]!==form){
    const h=hi(i,j,2335),x=10.67*(i+0.5+0.79*((h&65535)/65536-0.5)),
      y=10.67*(j+0.5+0.79*((h>>>16)/65536-0.5)),node=form===1,
      e=form>=2?idcDuctRoom(x,y,form-2):idcField(x,y,o,idcCrowd(x,y,node)),
      room=form>=2?e:mn(e,idcWall-e),z=h2(i,j,2336),a=PI*h2(i,j,2337);
    F[k]=i;F[k+1]=j;F[k+2]=form;
    const size=mn(3.82+2.42*z,mx(3,1.12*cellInr(i,j,10.67,0.79,2335)));
    F[k+3]=room<4.1?0:mn(size,0.81*room);
    F[k+4]=0.66+0.32*h2(i,j,2338);F[k+5]=cos(a);F[k+6]=sin(a)
  }
  const r=F[k+3];if(!r)return 0;
  const v=h2(i,j,2339),c=F[k+5],s=F[k+6],u=dx*c+dy*s,t=-dx*s+dy*c;
  if(idcFat&&(cellTry||u*u+t*t<r*r+9)&&!cellAsk(i,j,2335,dx,dy,r,r*F[k+4],c,s))return 0;
  if(r>4.8&&v<0.0035){
    const n=mitosis(u,t,mn(0.88*r,5.5),h2(i,j,33923),px,2,room);
    if(mitNear)gLab=label+' · mitotic figure';
    return n
  }
  const z=h2(i,j,2340),n=nucl(u+0.063*t,t+(0.11*z-0.055)*(u*u-6),r,r*F[k+4],1,0,px,
    1.91+0.58*z,0.36+0.64*v);
  // Some of the larger vesicular nuclei have an eccentric nucleolus.
  if(n>0&&r>4.66&&v>0.59&&px<1.35){
    const r0=0.78+0.41*z,d=hyp(u-1.32,t+0.28+0.44*z);
    return n+1.18*aa(r0-d,px)*det(px,0.46,1.35)
  }
  return n
}
// idcFat: a fat cell between the nests may be close enough to cut a nucleus.
let idcFat=false;
function idcCells(x,y,px,form,label,o){
  const w=det(px,1.1,4.8),slim=form<2&&(idcCord||idcTubule);
  idcFat=cellEdge&&form===0&&x===gX&&(fcB<16||cellTry);
  let h=0,e=0.34;
  if(w){
    if(!idcCache)idcCache=new Float64Array(256*7).fill(NaN);
    voro2(x,y,10.67,0.79,2335);
    const i=vI,j=vJ,a=vDx,b=vDy,f=vF2,r=vF,i2=wI,j2=wJ,a2=wDx,b2=wDy;
    mitClear=1;
    // The distance to the border between both cells.
    const side=(f*f-r*r)/(2*hyp(a-a2,b-b2)),first=idcNucleus(i,j,a,b,px,form,label,o,side);
    h=f<7.4+px?mx(first,idcNucleus(i2,j2,a2,b2,px,form,label,o,-side)):first;
    e=(0.443+0.126*(h2(i,j,2341)-0.5)-0.096*mn(1,h)-0.132*line(0.5*(f-r),0.42,px))*mitClear
  }
  oH+=mix(slim?0.316:form<2?0.384:0.402,0.096+h*(1-0.123*sstep(0.53,1.41,px)),w)-0.098*w*(1-w);
  oE+=mix(slim?0.359:0.348,e,w);oY+=(slim?0.02:0.024)*(1-w)
}
// Expanded ducts at the edge of the primary. The central profile is
// solid with comedo necrosis and dystrophic calcification. Neighbouring
// cribriform ducts have bridges around sharply punched-out spaces.
// x, y, long radius, compression, rotation.
const IDC_DUCTS=[[-91163,405518,331,1.29,-0.4],[-91697,405267,241,1.26,-0.78],
  [-90687,405019,232,1.41,0.32],[-90805,405972,198,1.12,-0.17],
  [-91536,405976,178,1.42,0.96],[-90545,405481,147,1.19,0.73]];
function idcDuctEdge(x,y,i){
  const p=IDC_DUCTS[i],c=cos(p[4]),s=sin(p[4]),a=x-p[0],b=y-p[1],
    u=c*a+s*b,v=(c*b-s*a)*p[3],r=hyp(u,v),t=atan2(v,u);
  return p[2]-r+7*sin(3*t+i)+12*sin(5*t+2*i)+9*(vnoise(x/63,y/59,2342)-0.5)
}
function idcHole(x,y,i,e){
  if(i===0)return e-103+29*(vnoise(x/51,y/51,2343)-0.5)+17*sin(y/38);
  voro(x+6*sin(y/27),y+7*sin(x/46),79,0.7,2344);
  const radius=mn(15+16*h2(vI,vJ,2345),cellInr(vI,vJ,79,0.7,2344)-8.4);
  return sMin(radius-vF,e-36,18)
}
function idcDuctRoom(x,y,i){
  const e=idcDuctEdge(x,y,i);
  return mn(e-8,-idcHole(x,y,i,e))
}
function idcComedo(x,y,px){
  const w=det(px,1,6);
  // Brittle fragments in a clump. Dark blue mineral and karyorrhectic
  // dust differ in size and staining.
  const u=x+91165,v=y-405497;
  if(hyp(u,v)<115){
    voro(x,y,25,0.74,2346);
    const p=u-vDx,q=v-vDy;
    if(hyp(p+q*0.34,q*1.67)<82&&h2(vI,vJ,2347)<0.72&&
       vF<12+8*(vnoise(x/6,y/6,2348)-0.5)){
      gLab='Ductal carcinoma in situ · calcification';
      oH+=mix(1.57,1.67,w)+w*0.72*speck(x*0.71,y*0.71);oE+=mix(0.056,0.09,w);return
    }
  }
  gLab='Ductal carcinoma in situ · comedo necrosis';
  let H=0.176-0.006*w,E=mix(0.422,0.496,w);oY+=0.013*(1-w);
  if(w){
    voro(x,y,12.32,0.97,2349);
    E+=w*(0.24*(h2(vI,vJ,2350)-0.5)-0.16*line(vF-4.3,0.79,px)+0.21*speck(x/3,y/3));
    voro(x,y,5.2,0.95,2351);
    const r=0.57+1.45*h2(vI,vJ,2352),n=h2(vI,vJ,2353)<0.48?nucl(vDx,vDy,r,0.74*r,1,0,px,2.3,0.06):0;
    H+=w*(n-0.074)
  }
  oE+=E;oH+=H
}
function idcDucts(x,y,px){
  let best=-1e5,i=0;
  for(let k=0;k<IDC_DUCTS.length;k++){
    const a=idcDuctEdge(x,y,k);if(a>best){best=a;i=k}
  }
  if(px<CELL_PX&&best<0&&best> -240)cellEdge=true;
  if(best< -36){
    if(best< -231)return false;
    fatSeed(x,y);
    let e=-1e5;
    for(let k=0;k<IDC_DUCTS.length;k++)e=mx(e,idcDuctEdge(fcX,fcY,k));
    if(e< -122)return false
  }
  const label='Ductal carcinoma in situ';
  if(best<0){
    gLab='Periductal stroma';fibro(x,y,px,0.616,2354);
    cellsN(x,y,px,11.3,0.34,2.6,2.12,0.17,2355);return
  }
  if(best<3.6){gLab=label+' · basement membrane';oE+=mix(0.847,0.91,det(px,1,5));oH+=0.1;return}
  if(best<9.3){
    // A continuous myoepithelial cuff distinguishes these ducts from
    // the small tubules invading the adjacent stroma.
    const p=IDC_DUCTS[i],r=p[2],th=atan2(y-p[1],x-p[0]);
    gLab=label+' · myoepithelial layer';
    oH+=0.09+mix(0.296,ringN(th,r,best,6.45,Math.round(TAU*r/13),1.47,3.86,px,2.22,0.25,2357+i),det(px,1.1,4));
    oE+=mix(0.466,0.53,det(px,1.1,4));oY+=0.031*(1-det(px,1.1,4));return
  }
  if(idcHole(x,y,i,best)>0){
    if(i===0)return idcComedo(x,y,px);
    gLab=label+' · cribriform lumen';oE+=0.067;oH+=0.019;return
  }
  gLab=label+(i===0?' · solid growth':' · cribriform growth');
  idcCells(x,y,px,2+i,label)
}
