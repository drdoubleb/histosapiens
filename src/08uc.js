// Invasive urothelial carcinoma of the renal pelvis, ureter, bladder and
// male urethra. One population of cells grows at four sites. Each site has
// a rigid frame in µm: u runs along the wall and v outwards through it.
// Branching cores carry the papillary part. Cords and nests, rasterized the
// same way, enter whatever tissue that wall is made of. A site supplies
//   depth(u,v)      depth in its wall, negative in the lumen
//   edge(u,v)       distance along the wall from the nearer end of the tumor
//   base(u,v)       depth of the normal epithelium's lower edge
//   bed(u)          how much deeper the tumor's own base may lie, in µm
//   lining(u,v,g)   thickness of the tumor's epithelium at depth g
//   also(o,u,v,g)   clearance within other ducts it lines, where there are any
//   spared(u,v)     distance from glands that the nests grow around, likewise
//   reach(u,v,g,q)  breadth of the reaction around its cells at depth g, q from
//                   the nearer end
//   grow(o)         the cores and nests, built when they are first needed.
const ucName='Urothelial carcinoma',ucSize=13.6,ucJit=0.7;
let ucU=0,ucV=0;
function ucFrame(o,x,y){
  const a=x-o.ox,b=y-o.oy;
  ucU=a*o.ux+b*o.uy;ucV=(a*o.uy-b*o.ux)*o.side
}
function ucX(o,u,v){return (o.ox+u*o.ux+v*o.uy*o.side)/1000}
function ucY(o,u,v){return (o.oy+u*o.uy-v*o.ux*o.side)/1000}
// Join each node of a jittered lattice to a neighbour nearer the root. The
// branches spread without crossing. plan(u,v,a,b) receives the place of a
// node and two random numbers. It returns its rank and radius, with a root
// to start from, a family to keep to, or alone when it stays unattached.
function ucBranches(size,x0,x1,y0,y1,seed,plan){
  const nodes=new Map(),paths=[];
  for(let j=floor(y0/size);j*size<y1;j++)for(let i=floor(x0/size);i*size<x1;i++){
    const h=hi(i,j,seed),n=plan((i+0.5+0.86*((h&65535)/65536-0.5))*size,
      (j+0.5+0.86*((h>>>16)/65536-0.5))*size,h2(i,j,seed+1),h2(i,j,seed+2));
    if(n)nodes.set(i+j*8192,n)
  }
  for(const [k,n] of nodes){
    let best=1e9,p=null;
    if(!n.alone){
      for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
        const m=nodes.get(k+i+j*8192);
        if(!m||m.rank>n.rank-0.2*size||m.kin&&n.kin&&m.kin!==n.kin)continue;
        const c=hyp(m.u-n.u,m.v-n.v)-0.55*(n.rank-m.rank);
        if(c<best){best=c;p=m}
      }
      if(!p)p=n.root
    }
    if(!p){paths.push([n.u,n.v,n.r]);continue}
    const bend=0.3*(h2(k,1,seed)-0.5),r=n.neck||0.9*mn(n.r,p.r);
    paths.push([p.u,p.v,p.r,mix(p.u,n.u,0.5)+bend*(p.v-n.v),mix(p.v,n.v,0.5)-bend*(p.u-n.u),r,n.u,n.v,n.r])
  }
  return paths
}
// Thickness of the lining. Neighbouring fronds fuse where it is greatest.
// free rises from 0 in the depth of the tumor to 1 at its surface.
function ucThick(u,v,free){
  // Stay within the 250 µm over which the distance from a core is known.
  return mn(238,mix(150+105*vnoise(u/470,v/430,9605),108+40*vnoise(u/290,v/310,9605),free)+30*(vnoise(u/71,v/63,9606)-0.5))
}
// The flat lining thins towards each end, q µm away. Fronds that lean out
// over the end keep their full thickness.
function ucFull(q,g){return mx(sstep(420,1300,q),sstep(-260,-900,g))}
// Lateral drift of the invading front with depth, so its sides are uneven.
function ucDrift(v,seed){return 1500*(vnoise(v/1150,3,seed)-0.5)+420*(vnoise(v/370,5,seed)-0.5)}
// How far inside the epithelium of the papillary part a point lies from the
// nearest core, or from the connective tissue of the wall beneath it.
let ucC=0;
function ucCover(o,u,v,g){
  if(g>250)return -250;
  const a=u+58*(vnoise(u/138,v/117,9601)-0.5)+14*(vnoise(u/31,v/36,9602)-0.5),
    b=v+56*(vnoise(u/123,v/141,9603)-0.5)+13*(vnoise(u/34,v/29,9604)-0.5);
  return sMin(sdf(o.fronds,a,b),o.base(u,v)+o.bed(u)*vnoise(u/290,3,9644)*sstep(330,1200,o.edge(u,v))-g,46)
}
function ucNest(o,u,v){
  const a=u+62*(vnoise(u/94,v/118,9607)-0.5)+17*(vnoise(u/24,v/29,9608)-0.5),
    b=v+58*(vnoise(u/111,v/98,9609)-0.5)+16*(vnoise(u/27,v/25,9610)-0.5);
  return -sdf(o.nests,a,b)
}
// Clearance inside the cells of the tumor, negative in connective tissue.
// ucSlit falls below zero in the lumen of an involved duct.
let ucSlit=1e3;
function ucMass(o,u,v,g){
  const c=ucC=ucCover(o,u,v,g);
  ucSlit=1e3;
  if(o.also){
    const s=o.also(o,u,v,g);
    if(s> -200)return mn(ucSlit,c> -60&&s> -60?sMax(c,s,12):mx(c,s))
  }
  if(g< -40)return c;
  let n=ucNest(o,u,v);
  if(o.spared&&n> -169)n=sMin(n,o.spared(u,v),22);
  return c> -250&&n> -169?sMax(c,n,34):mx(c,n)
}
// The same around a nucleus, which also needs room below the free surface
// and beside the first normal cells. The umbrella cells are the widest.
function ucRoom(o,u,v){
  const g=o.depth(u,v),m=ucMass(o,u,v,g);
  if(g>=o.base(u,v))return m;
  const q=g<0?1e3:0.9*(o.edge(u,v)-(g<16?345:339));
  return q<0?-1:mn(q,g>30?m:mn(m,o.lining(u,v,g)-ucC))
}
// Round the outermost cells away from the connective tissue.
function ucScallop(u,v,d,k){
  if(abs(d)>=13)return d;
  const r=voro(u,v,ucSize,ucJit,9612);
  return d+k*sstep(13,3,abs(d))*(0.62*(5.4-mn(10.8,r))+0.9*(vnoise(u/4.4,v/4.1,9611)-0.5))
}
// Finding a nucleus's surroundings costs far more than drawing it. Each is
// worked out once, at its own center, and kept in a small table: the room it
// has or whether it is drawn at all (ucSpace), and the direction it runs in.
// block and kind tell the lattices and uses apart, and uc the tumors.
const ucSeen=new Float64Array(5120).fill(-1),ucSpace=new Float32Array(5120),
  ucTurnC=new Float32Array(5120),ucTurnS=new Float32Array(5120),ucInU=new Float32Array(1024),ucInV=new Float32Array(1024),ucInR=new Float32Array(1024);
let ucNew=false;
function ucPlace(o,block,kind,i,j){
  const n=1024*block+(i&63)+64*(j&15),key=kind+3*(o.uc+8*(i+32768+65536*(j+32768)));
  ucNew=ucSeen[n]!==key;
  ucSeen[n]=key;
  return n
}
// Turn a nucleus along the nearest edge, a few µm from it.
function ucBeside(o,n,a,b,d){
  const p=ucRoom(o,a+6,b)-d,q=ucRoom(o,a,b+6)-d,l=hyp(p,q)||1;
  ucTurnC[n]=q/l;ucTurnS[n]=-p/l
}
// A nucleus with no room to stand beside the edge lies along it, and in a thin
// cord along the cord. This finds that direction, in ucRunC and ucRunS, from the
// clearance around the center (x,y) of the cell, which is e inside the outline.
// The nucleus also draws in from the edge, by ucRunIn, until all of it fits. The
// result is its half-width, at most wide, or 0 where there is no room for it.
function ucEdgeways(o,x,y,e,r,wide,fit,room){
  let p=0,q=0,X=0,Y=0;
  for(let k=0;k<4;k++){
    const a=7*cos(k*PI/4),b=7*sin(k*PI/4),m=room(o,x+a,y+b),n=room(o,x-a,y-b),f=k<2?m+n:-m-n;
    if(k%2)q+=f;else p+=f;
    X+=(m-n)*a;Y+=(m-n)*b
  }
  // (p,q) tells how the clearance curves and (X,Y) how it rises.
  const l=14*hyp(X,Y)||1,t=0.5*atan2(q-2*X*Y/l,p-(X*X-Y*Y)/l),a=0.85*r*(ucRunC=cos(t)),b=0.85*r*(ucRunS=sin(t)),
    side=Y*a>X*b?1:-1;
  for(let w=mn(wide,0.5*(e+fit)+0.1);w>1.5;w*=0.86){
    const d=mx(0,w+0.4-e),u=x-side*d*ucRunS,v=y+side*d*ucRunC;
    if(room(o,u,v)>w+0.15&&mn(room(o,u+a,v+b),room(o,u-a,v-b))>0.53*w){ucRunIn=side*d;return w}
  }
  return 0
}
// High-grade cells. Crowded nuclei differ in size, shape and stain, without
// a row of umbrella cells. pink rises towards the invading front, where the
// cytoplasm is fuller. margin is the clearance here, ends included. room(o,u,v)
// gives that around a nucleus.
function ucCells(o,u,v,px,margin,room,label,pink){
  gLab=label;
  // The outermost strip holds few nuclei, so it is paler from afar.
  const tint=vnoise(u/83,v/67,9613)-0.5,w=det(px,1.2,6.5),rim=0.63*c01(1-margin/3.5);
  oH=0.485+0.12*tint-0.07*pink-0.31*rim;oE=0.335-0.06*tint+0.13*pink+0.07*rim;oY=0.02*(1-w);
  const situ=immuneStain&&(o.uc>3||label.startsWith(ucSitu));
  if(!w){if(immuneStain)ucMark(u,v,0,0,0,0,rim,situ);return}
  unitBorder(u,v,ucSize,ucJit,9612,2.6);
  const i=vI,j=vJ,dx=vDx,dy=vDy,far=vF,edge=vBS,
    a=h2(i,j,9614),b=h2(i,j,9615),kind=h2(i,j,9616),
    fit=cellInr(i,j,ucSize,ucJit,9612),r=mn(fit+0.9*a,4.2+3.3*a),
    grain=speck(u/3.6,v/3.9),round=fit+1.1;
  // A dying cell shrinks to a red body, which needs more room than a nucleus.
  let dead=kind<0.008&&fit>3.6,h=0,m=0,c=1,s=0,free=r>1.9&&far<(dead?round:kind>0.987?1.17*r:r)+px+(margin<10?3:0),
    wide=r*(0.6+0.36*b),lies=false,divides=false,nx=dx,ny=dy,scale=1;
  if(free&&margin<44){
    const n=ucPlace(o,0,0,i,j);
    if(ucNew){
      const x=u-dx,y=v-dy,turn=PI*h2(i,j,9617);
      let e=room(o,x,y),c=cos(turn),s=sin(turn);
      ucInU[n]=ucInV[n]=0;ucInR[n]=1;
      if(e<=0.9*r){
        e=e> -2?-ucEdgeways(o,x,y,e,r,wide,fit,room):0;
        if(e){c=ucRunC;s=ucRunS;ucInU[n]=-ucRunIn*s;ucInV[n]=ucRunIn*c}
      }else if(e<27){
        // The basal cells stand on the connective tissue. Those at a free
        // surface reach it with one pole.
        const p=room(o,x+5,y)-e,q=room(o,x,y+5)-e,t=1.5*(b-0.5),l=hyp(p-t*q,q+t*p)||1;
        c=(p-t*q)/l;s=(q+t*p)/l;
        if(e<r+3.4){
          const f=r/(hyp(p,q)||1),z=room(o,x-f*p,y-f*q);
          if(z<0.8){const k=mn(2.6,(0.8-z)*r/mx(1,e-z))/r;ucInU[n]=k*f*p;ucInV[n]=k*f*q}
        }
      }
      if(e&&e<r+3.4){
        // Its sides can meet the edge, too. It also stays inside its own cell.
        fitInside(x+ucInU[n],y+ucInV[n],r,(e<0?-e:wide)/r,c,s,(p,q)=>{
          voro2(p,q,ucSize,ucJit,9612);
          return vI===i&&vJ===j&&vF2-vF>1.1&&room(o,p,q)>0.25
        },2.4,0.5*r);
        if(fitR){ucInU[n]+=fitX;ucInV[n]+=fitY;ucInR[n]=fitR/r}else e=0
      }
      ucSpace[n]=e;ucTurnC[n]=c;ucTurnS[n]=s
    }
    const e=ucSpace[n];scale=ucInR[n];
    dead=dead&&e>round;free=e!==0;c=ucTurnC[n];s=ucTurnS[n];
    if(e<0){lies=true;wide=-e}
    nx-=ucInU[n];ny-=ucInV[n]
  }else if(free){const turn=PI*h2(i,j,9617);c=cos(turn);s=sin(turn)}
  if(free){
    if(dead)h=nucl(dx,dy,2.2,1.8,c,s,px,2.95,0.06);
    else if(kind>0.987&&r>4.3&&!lies){
      h=mitosis(dx*c+dy*s,dy*c-dx*s,mn(0.97*fit,mn(r,5.8)),h2(i,j,9650),px,2,mn(edge,margin));
      divides=true;
      if(far<r&&px<2)gLab=ucName+' · mitotic figure';
      // Keratins leave the chromosomes free.
      if(stainMode==='ck7'||stainMode==='ck20')m=nM
    }else{
      h=nucl(nx+0.62*speck(u/5.1,v/4.7),ny+0.55*speck(v/5.3,u/4.9),r*scale,wide*scale,c,s,px,
        1.5+0.95*kind,a>0.45?0.6+0.4*b:0.25+0.4*b);
      m=nM
    }
  }
  const gap=line(edge,0.36,px+0.2),body=dead?sstep(0,1.2,mn(edge,round-far)):0;
  oH=mix(oH,mix(0.185-0.05*pink,0.06,body)+0.05*grain+0.08*tint+h,w)-0.07*w*(1-w);
  oE=mix(oE,mix(0.41+0.15*pink,1.1,body)+0.15*(b-0.5)+0.09*grain-0.1*mn(1,h)-0.13*gap,w);
  if(divides)oE*=mix(1,mitClear,w);
  if(dead&&px<2&&body>0.5)gLab=ucName+' · apoptotic cell';
  if(immuneStain)ucMark(u-dx,v-dy,i,j,m,w,rim,situ)
}
const ucSitu='Urothelial carcinoma in situ';
// Immunostains of urothelium, normal and neoplastic. The nuclei express GATA3
// and the cytoplasm of every layer CK7. CK20 normally stays in the umbrella
// cells, and few nuclei stain for p53. layer is 0 for the basal cells, 1 for
// those above and 2 for the umbrella cells. z is a number of the cell, n the
// share of the pixel under its nucleus and w the share that is resolved.
function uroMark(layer,z,n,w){
  const y=z*61%1;
  if(stainMode==='ck7'||stainMode==='ck20'){
    const ck=stainMode==='ck7',mean=ck?0.44+0.17*layer:layer===2?0.8:0;
    oMarker=mix(mean,(ck?mean+0.05+0.24*(y-0.5):mean&&z<0.92?0.74+0.26*y:0)*(1-0.9*n),w)
  }else if(stainMode==='gata3'){
    oMarker=mix(layer===2?0.1:0.155,z<0.94?n*(0.56+0.38*y):0.06*n,w);
    oH*=mix(0.5,1,w)
  }else if(stainMode==='p53')oMarker=mix(0.009,z<0.13?n*(0.2+0.3*y):0,w)
}
// The same lining from afar, as a line over the mucosa. d is its thickness.
function uroBand(g,d,px){
  const m=stainMode==='ck7'?0.6:stainMode==='ck20'?0.16:stainMode==='gata3'?0.145:stainMode==='p53'?0.008:0;
  if(m)oMarker=m*c01((mn(d,g+px*0.5)-mx(0,g-px*0.5))/px)
}
// Fields of stronger and weaker staining, some 0.3 mm across, with ragged
// borders that do not follow the lattice of the noise.
function ucPatch(u,v){
  const a=0.83*u+0.56*v,b=0.83*v-0.56*u,k=vnoise(a/173,b/151,9746)-0.5;
  return c01(vnoise((a+190*k)/390,(b-170*k)/340,9747)+0.55*k)
}
// The carcinomas. p53 accumulates in nearly every nucleus. CK20 extends
// through the whole thickness in situ and varies from field to field below.
function ucMark(u,v,i,j,n,w,rim,situ){
  const z=h2(i,j,9745),y=z*61%1,few=1-0.6*rim;
  if(stainMode==='p53'){
    oMarker=mix(0.325*few,z<0.96?n*(0.84+0.16*y):0,w);oH*=mix(0.6,1,w)
  }else if(stainMode==='gata3'){
    oMarker=mix(0.235*few,n*(z<0.95?0.5+0.42*y:0.1),w);oH*=mix(0.68,1,w)
  }else if(stainMode==='ck7'){
    const a=0.62+0.2*ucPatch(u,v);
    oMarker=mix(0.78*a+0.16*rim,(a+0.3*(y-0.5))*(1-0.92*n),w)
  }else if(stainMode==='ck20'){
    const p=situ?0.96:sstep(0.3,0.62,ucPatch(u,v));
    oMarker=mix((0.59+0.12*rim)*p,z<p?(0.62+0.38*y)*(1-0.92*n):0,w)
  }
}
// Distance inside the thin-walled vessel of a core, d µm from its edge. Its
// ends are blunt.
function ucCapillary(u,v,d){
  const r=6.5+7.5*vnoise(u/73,v/79,9620),a=62*(vnoise(u/88,v/84,9621)-0.44),b=mn(d-8.4,8.4+2*r-d);
  return a<r&&b<r?r-hyp(r-a,r-b):mn(a,b)
}
// Connective tissue of a papillary core, g µm deep and d µm from its cells.
// It passes into the stroma of the wall without a seam.
function ucStalk(o,u,v,px,d,g){
  const open=ucCapillary(u,v,d),w=det(px,1.4,7);
  if(open>0){
    gLab=ucName+' · capillary in core';
    const full=0.5+0.45*vnoise(u/160,v/150,9622);
    oE=0.05;oR=full*mix(0.31,w?1.3*rbcM(u,v,px,9623,0.86*full):0,w);
    return
  }
  gLab=ucName+' · fibrovascular core';
  ucCollagen(u,v,px,d,sstep(-110,0,g));
  if(open> -2.1){oE=mix(oE,0.66,w);oH=mix(oH,0.1,w)}
  oH+=0.047*(1-w);
  if(w){ucCoreNuclei(o,u,v,px,w);if(g> -9)ucWallNuclei(o,u,v,px,w)}
}
// Slender nuclei of endothelium and stroma turn with the core. Each nucleus
// belongs to the core or to the wall, and both are drawn near its base.
function ucCoreNuclei(o,u,v,px,w){
  voro(u,v,17,0.85,9625);
  const dx=vDx,dy=vDy,i=vI,j=vJ;
  if(vF>6+px||h2(i,j,9626)>0.76)return;
  const n=ucPlace(o,1,0,i,j);
  if(ucNew){
    const a=u-dx,b=v-dy,d=-ucRoom(o,a,b);
    ucSpace[n]=0;
    if(d>=3.4&&o.depth(a,b)<0&&ucCapillary(a,b,d)<= -1.6){
      ucBeside(o,n,a,b,-d);
      const c=5*ucTurnC[n],q=5*ucTurnS[n];
      if(mx(ucCapillary(a+c,b+q,d),ucCapillary(a-c,b-q,d))<= -1)ucSpace[n]=1
    }
  }
  if(ucSpace[n])oH+=w*nucl(dx,dy,mn(5.1,0.8*cellInr(i,j,17,0.85,9625)),1.3,ucTurnC[n],ucTurnS[n],px,1.75,0.25)
}
// Loose, fibroblastic tissue provoked by the invading cells. dist is the
// distance from the nearest cells. Collagen follows the cords where they
// are close. Lymphocytes gather in patches. ucBed is the clearance from the
// lining alone, under which the tissue does not part from the cells.
let ucBed=0,ucNear=false,ucTight=false,ucRunC=1,ucRunS=0,ucRunIn=0,ucHug=1e3;
// Beneath a broad core the reaction fills the whole base.
function ucBase(g){return 230*sstep(90,10,g)}
// Whether the reaction around the tumor includes a cell centered here, d away.
function ucWithin(o,u,v,d){
  return !ucNear||d+16*speck(u/23,v/21)<0.86*o.reach(u,v,o.depth(u,v),o.edge(u,v))-7
}
// Collagen dist µm from the nearest tumor cell. k falls from 1 in the wall to
// 0 in the cores, where it is looser.
function ucCollagen(u,v,px,dist,k){
  const myxoid=k*sstep(0.42,0.77,vnoise(u/210,v/185,9630))*sstep(120,16,dist);
  fibro(u,v,px,mix(0.37,0.6-0.21*myxoid,k),9632);
  if(px<5&&oH>FIBH&&dist<130)oH=FIBH;
  oH+=0.034*myxoid;
  const near=mn(dist,ucHug);
  if(near<52&&k>0){
    const wrap=k*sstep(52,5,near)*(0.45+0.4*vnoise(u/77,v/69,9633)),fine=det(px,1.7,9);
    if(fine){
      const t=near+4.4*speck(u/47,v/55)+1.4*speck(u/14,v/19),
        weave=0.3*speck(t/4.6,17+u/61)+0.19*speck(t/2.7,v/36);
      oE=mix(oE,0.52-0.15*myxoid+fine*weave,wrap);
      // The cords shrink away from their bed in places.
      if(dist<5.5)oE*=1-0.93*fine*sstep(-9,-26,ucBed+dist)*aa(5.2*sstep(0.5,0.72,vnoise(u/58,v/63,9634))-dist,mx(px,0.6))
    }
  }
}
// Desmoplastic stroma at depth g. ucTight marks stroma between structures that
// survive, and the site's fit(...) then says whether a nucleus has room there.
function ucStroma(o,u,v,px,dist,g){
  gLab=ucName+' · desmoplastic stroma';
  ucCollagen(u,v,px,dist,1);
  // From afar its nuclei and the clefts beside the cells are only a tone.
  const w=det(px,1.3,6);
  oH+=(0.065*sstep(0,14,dist)+(0.035+0.11*sstep(0.55,0.83,vnoise(u/265,v/240,9631)))*sstep(120,16,dist))*(1-w);
  oE-=(0.11-0.07*sstep(0,14,dist))*(1-w);
  if(w){ucWallNuclei(o,u,v,px,w);if(g<9)ucCoreNuclei(o,u,v,px,w)}
}
function ucWallNuclei(o,u,v,px,w){
  const kind=ucTight?2:ucNear?1:0;
  voro(u,v,11.6,0.84,9635);
  let dx=vDx,dy=vDy,i=vI,j=vJ,dice=h2(i,j,9636);
  if(vF<3+px&&dice<0.61){
    const n=ucPlace(o,2,kind,i,j);
    if(ucNew){
      const a=u-dx,b=v-dy,d=-ucRoom(o,a,b);
      ucSpace[n]=d>=5&&dice<0.19*sstep(170,20,d)+0.42*sstep(0.55,0.83,vnoise(a/265,b/240,9631))&&o.depth(a,b)>=0&&
        (ucTight?ucFit(o,a,b,1,0,3.3,3.3):ucWithin(o,a,b,d))?1:0
    }
    if(ucSpace[n]){
      const r=mn(2.95,cellInr(i,j,11.6,0.84,9635));
      oH+=w*nucl(dx,dy,r,0.93*r,1,0,px,2.35,0.16);
      if(nM>0.5){gLab=ucName+' · stromal lymphocyte';return}
    }
  }
  // Plump fibroblasts turn with the collagen around each cord.
  voro(u,v,17,0.8,9629);
  dx=vDx;dy=vDy;i=vI;j=vJ;dice=h2(i,j,9628);
  if(vF>7+px||dice>0.78)return;
  const z=h2(i,j,9637),r=mn(4.2+2.8*z,cellInr(i,j,17,0.8,9629)-0.2),wide=1.35+0.75*h2(i,j,9638),n=ucPlace(o,3,kind,i,j);
  if(ucNew){
    const a=u-dx,b=v-dy,d=-ucRoom(o,a,b);
    ucSpace[n]=0;
    if(d>=mx(5,r+1)&&dice<=0.23+0.55*sstep(190,30,d)&&o.depth(a,b)>=0&&(ucTight||ucWithin(o,a,b,d))){
      if(d<48)ucBeside(o,n,a,b,-d);
      else{fibDir(a,b);ucTurnC[n]=fbC;ucTurnS[n]=fbS}
      if(!ucTight||ucFit(o,a,b,ucTurnC[n],ucTurnS[n],r+0.4,wide+0.4))ucSpace[n]=1;
      else if(ucStrand(o,a,b)&&ucFit(o,a,b,ucRunC,ucRunS,r+0.4,wide+0.4)){ucTurnC[n]=ucRunC;ucTurnS[n]=ucRunS;ucSpace[n]=1}
    }
  }
  if(ucSpace[n])oH+=w*nucl(dx,dy,r,wide,ucTurnC[n],ucTurnS[n],px,1.45+0.4*z,0.35)
}
// Decide which side of a boundary a normal urothelial cell lies on from its
// own center, on the lattices used by mucUro(). past(t) is positive beyond it.
function ucNormalCell(t,g,past){
  if(g<13){
    let c=floor(t/25),lo=c*25+3.4*(h2(c,0,149)-0.5),hi0=(c+1)*25+3.4*(h2(c+1,0,149)-0.5);
    if(t<lo){hi0=lo;c--;lo=c*25+3.4*(h2(c,0,149)-0.5)}
    else if(t>=hi0){lo=hi0;c++;hi0=(c+1)*25+3.4*(h2(c+1,0,149)-0.5)}
    return past((lo+hi0)/2)<0
  }
  const z=(g-13)*49/51;
  voro(t+1.36*sin(z*0.12+t*0.028),z,9.8,0.663,141);
  return past(t-vDx)<0
}
// Paint the cells and cores at depth g, q from the nearer end. label names
// the cells where they form a flat lining rather than fronds. Return their
// clearance: positive once drawn, or minus the distance from the nearest cell
// of a point left to the wall. NaN marks the lumen.
function ucPaint(o,u,v,px,g,q,label){
  if(!o.fronds){o.grow(o);retainFields(o,'fronds','nests')}
  const m=ucMass(o,u,v,g),c=ucBed=ucC,T=g<30?o.lining(u,v,g):1e3;
  if(g<30&&c>=T||ucSlit<=0){gLab='Lumen';return NaN}
  const deep=g>150&&m>c+8,duct=o.also&&ucTip,e=ucScallop(u,v,m,duct?0.35:g>64?1:0.4);
  if(duct&&e<=0&&ucSlit<20){gLab='Lumen';return NaN}
  if(e>0){
    ucCells(o,u,v,px,mn(mn(e,T-c),g>=0&&g<o.base(u,v)+20?mx(0.5,q-340):1e3),ucRoom,label?label+(duct&&ucDuctD>4&&g>14?' · collecting duct':''):
      ucName+(deep?' · invasive nest':g>0&&q<900?' · flat margin':' · papillary frond'),deep&&!label?sstep(200,2600,g):0);
    return e
  }
  if(g<0){ucStalk(o,u,v,px,-e,g);return 1}
  return e
}
// Fat near the tumor. The closest cells are lost. Beyond them collagen runs
// out between the others in strands that thin and end, along uneven tongues.
// ucFatLoss tells how far the outline of fat cell (i,j) has drawn in, in µm,
// or 99 where the cell is gone. It is measured once at the center of the cell,
// which lies (dx,dy) from the point (u,v) in the normal slide. Where the fat
// has been pushed aside, that place is found by iteration.
const ucFatRim=150;
function ucFatLoss(o,u,v,i,j,dx,dy){
  const n=ucPlace(o,4,0,i,j);
  if(ucNew){
    let x=1000*ucX(o,u,v),y=1000*ucY(o,u,v),X=x+dx,Y=y+dy;
    if(o.native){
      o.native(x,y);
      const a=ucNX+dx,b=ucNY+dy;
      x=X;y=Y;
      for(let k=0;k<7;k++){o.native(x,y);x+=0.64*(a-ucNX);y+=0.64*(b-ucNY)}
      X=x;Y=y
    }
    ucFrame(o,X,Y);
    const a=ucU,b=ucV,d=-ucRoom(o,a,b)-0.86*o.reach(a,b,o.depth(a,b),o.edge(a,b))+7-54*(h2(i,j,9639)-0.5);
    ucSpace[n]=d<0?99:16*sstep(ucFatRim*(0.45+0.55*sstep(0.25,0.75,vnoise(a/210,b/190,9757))),0,d)
  }
  return ucSpace[n]
}
// Depth of a point inside a smaller fat cell, whose corners are rounder the
// more it has shrunk. The cell is the one last drawn, moulded to a septum or
// to the wall, out µm away, where it touches them.
function ucFatDepth(s,out){
  const soft=5+0.6*s,x=fcPX,y=fcPY;
  let a=0,c=0;
  if(fcS){fatSeed(x,y,soft);a=vNx;c=vNy}
  else{
    fatLobule(x,y);
    const best=fcF*fcF;
    let d=vBS-13.5,sum=mx(0,exp(-d/soft)-0.049787);
    a=vNx;c=vNy;
    for(let n=0;n<flN;n++){
      const k=flList[n],u=flSites[k+2]-fcX,v=flSites[k+3]-fcY,l=hyp(u,v),r=(x-flSites[k+2])**2+(y-flSites[k+3])**2;
      if(!l||r>(fcF+6*soft)**2)continue;
      const b=(r-best)/(2*l);
      if(b<d){d=b;a=u/l;c=v/l}
      if(b<3*soft)sum+=exp(-b/soft)-0.049787
    }
    fcD=sum>0?mn(d,-soft*Math.log(sum*1.052396)):d
  }
  // Its nucleus keeps its length where the wall runs aslant.
  fcF/=mx(0.3,abs(a*fcDx+c*fcDy)/(fcF||1));
  return (out<90?sMin(fcD,out,2*soft):fcD)-s
}
// Clearance of a point (u,v) of the scar from the tissue that survives in it,
// negative within a fat cell or any other native structure. It is 99 where
// none is near enough to matter.
function ucClear(o,u,v){
  if(o.lost){const k=o.lost(u,v);if(k)return k}
  let x=1000*ucX(o,u,v),y=1000*ucY(o,u,v);
  if(o.native){o.native(x,y);x=ucNX;y=ucNY}
  const out=o.outside(x,y);
  if(out>0){
    const own=fatLobule(x,y),bank=vBS-13.5;
    if(bank>0){
      if(bank<141.5)fatBank(x,y,own,bank);else fatSeed(x,y);
      if(o.keeps?o.keeps():o.outside(fcX,fcY)>9){
        const s=ucFatLoss(o,u,v,fcI,fcJ,fcX-x,fcY-y);
        if(s===99)return s;
        fcS=bank<141.5?0:5;
        const d=ucFatDepth(s,out);
        fcS=0;
        return -d
      }
    }
  }
  return ucWithin(o,u,v,-ucRoom(o,u,v))?99:-99
}
// Whether a nucleus of half-length r and half-width s, lying along (c,q), has
// room in the scar. ucStrand turns it to run with the strand it lies in.
function ucFit(o,u,v,c,q,r,s){
  for(let k=0;k<8;k++){
    const e=r*cos(k*PI/4),f=s*sin(k*PI/4);
    if(ucClear(o,u+e*c-f*q,v+e*q+f*c)<=0)return false
  }
  return true
}
function ucStrand(o,u,v){
  if(o.run&&o.run(u,v))return true;
  const d=ucClear(o,u,v),p=ucClear(o,u+2,v)-d,q=ucClear(o,u,v+2)-d,l=hyp(p,q);
  ucRunC=q/l;ucRunS=-p/l;
  return d>0&&d<90&&l>0
}
// Fat lying d µm outside the wall. The cells beside it end there with their
// own membrane. One whose center is not outside gives way to collagen, which
// is left to the caller when the answer is false.
function ucFatBeside(o,x,y,px,d){
  if(px>=30||d>90){fatLob(x,y,px);return true}
  fatLob(x,y,px,d);
  if(gLab!=='Adipose tissue'||o.outside(fcX,fcY)>9)return true;
  oE=oH=0;gLab='Adventitia';
  return false
}
// The share of the reaction at a point of depth g and q from the nearer end:
// 1 where nothing of the native tissue shows, which then need not be drawn.
let ucReach=0,ucShare=0;
function ucTakes(o,u,v,px,e,g,q){
  ucReach=o.reach(u,v,g,q);
  return ucShare=sstep(ucReach,ucReach*0.72-14,-e+(px<20?16*speck(u/23,v/21):0))
}
// Lay it over the wall already drawn. The two tissues blend into each other,
// but each nucleus belongs to one of them. out is the distance beyond the
// outer surface of the wall, positive in the fat.
function ucReact(o,u,v,px,e,g,out=-1e3){
  const reach=ucReach,cell=px<30&&gLab==='Adipose tissue';
  let k=ucShare;
  if(cell){
    if(-e>reach+300)return false;
    const s=ucFatLoss(o,u,v,fcI,fcJ,fcX-fcPX,fcY-fcPY);
    if(!s)return false;
    k=1;oE=oH=0;
    if(s<99){
      // Draw the smaller cell again, and see how much of the point it leaves.
      fcD=ucFatDepth(s,out);ucHug=-fcD;fcS=10;
      k=fat(fcPX,fcPY,px,undefined,true);
      fcS=0;
      if(k<=0){ucHug=1e3;return true}
    }
  }else if(px<30&&(gLab==='Fibrous septum'||gLab==='Loose connective tissue')){
    // A septum passes into the scar over some distance, its edges first.
    let edge=0;
    if(gLab==='Fibrous septum'){
      const x=1000*ucX(o,u,v),y=1000*ucY(o,u,v);
      if(o.native){o.native(x,y);fatLobule(ucNX,ucNY)}else fatLobule(x,y);
      edge=sstep(4,13.5,vBS)
    }
    k=mx(k,mx(sstep(reach+110,reach*0.6,-e),sstep(reach+40,reach*0.8,-e)*edge))
  }else if(px>=30&&out>0)k=sstep(reach+120,reach-80,-e);   // (the share that the resolved strands take up, measured)
  if(k<=0)return false;
  const E=oE,H=oH,l=gLab;
  oE=oH=oR=0;oMarker*=1-k;
  ucNear=px<4;ucTight=px<4&&out>-14;
  ucStroma(o,u,v,px,-e,g);
  ucNear=ucTight=false;ucHug=1e3;
  if(cell){
    // The last strands are as loose as the tissue between normal fat cells.
    const thin=sstep(reach+ucFatRim,reach*0.8,-e);
    oE=E+k*mix(FATSE,oE,thin);oH=H+k*(mix(FATSH,mn(oH,0.15),thin)+mx(0,oH-0.15))
  }
  else{
    oE=mix(E,oE,k);
    // Those of the wall fade out over a few µm.
    oH=px<4?mix(mn(H,0.15),mn(oH,0.15),k)+mx(0,H-0.15)*(k===1?0:sstep(0.86*reach-15,0.86*reach+1,-e))+mx(0,oH-0.15):mix(H,oH,k)
  }
  if(k<0.5)gLab=l;
  return true
}
// Solid nests of urothelium in the lamina propria. Each entry gives two
// ends of a capsule along the wall and in depth, with their radii.
function ucBrunn(list,k,g){
  let best=-1e3;
  if(g<560)for(const [a,b,r,c,e,f] of list){
    if(k<mn(a,c)-190||k>mx(a,c)+190)continue;
    const p=k+15*(vnoise(k/53,g/61,9651)-0.5)-a,q=g+14*(vnoise(k/59,g/47,9652)-0.5)-b,dx=c-a,dy=e-b,L=hyp(dx,dy);
    best=mx(best,L>abs(r-f)?ucap((p*dy-q*dx)/L,(p*dx+q*dy)/L,r,f,L):r-hyp(p,q))
  }
  return best
}
// Their usual cells: small oval nuclei of one size, in a tidy outer row.
function ucQuietCells(list,k,g,px,d){
  gLab='Von Brunn nest';
  const w=det(px,1.5,6);
  voroB(k,g,9.8,0.68,9653);
  const dx=vDx,dy=vDy,b=vB,r=mn(2.75,cellInr(vI,vJ,9.8,0.68,9653)-0.15);
  let n=0;
  if(w&&vF<r+px&&(d>16||ucBrunn(list,k-dx,g-dy)>r+0.3))n=nucl(dx,dy,r,0.84*r,1,0,px,1.75,0.5);
  oE+=0.36+det(px,1,4)*(0.06-0.22*line(b,0.4,px));
  oH+=0.07+(d<9?0.08:0)+mix(0.155,n,w);
  if(immuneStain)uroMark(d<9?0:1,h2(vI,vJ,9748),n?nM:0,w)
}
// Lymphocytes, plasma cells and engorged capillaries over a lamina propria
// already drawn. amt(k) gives their density. clear(k,g) keeps them out of
// nests.
// (nx,ny): the direction into the wall, for cells that must fit whole where the distance along it jumps.
function ucInflamed(k,g,px,amt,clear,nx,ny){
  const w=det(px,1.4,6),here=amt(k),fade=here*sstep(430,140,g)*sstep(0.28,0.6,vnoise(k/190,g/150,9654));
  oE*=1-0.22*here*vnoise(k/130,g/90,9655);
  // The long axes of the vessels follow the wall.
  voro(k*0.55,g,62,0.8,9656);
  const h=h2(vI,vJ,9657),r=8+11*h,X=vDx/0.55,Y=vDy,a=r*(1.3+0.9*h2(vI,vJ,9658)),q=hyp(X/a,Y/r);
  if(q<1+2/r&&h<0.75*amt(k-X)&&g-Y>70+r&&g-Y<390&&clear(k-X,g-Y)< -r-4){
    gLab='Dilated capillary';
    if(q<1){oE=0.05;oH=0;oR=mix(0.36,w?1.32*rbcM(k,g,px,9659,0.8):0,w)}
    else{oE=0.6;oH=0.3}
    return
  }
  if(!w){oH+=0.23*fade;return}
  voro(k,g,10.6,0.82,9660);
  const dx=vDx,dy=vDy,i=vI,j=vJ,b=g-dy,dice=h2(i,j,9661);
  let n=0;
  if(vF<5+px&&b>69&&dice<0.78*amt(k-dx)*sstep(430,140,b)*sstep(0.28,0.6,vnoise((k-dx)/190,b/150,9654))&&clear(k-dx,b)< -4){
    const plasma=dice*37%1<0.4,r=mn(2.8,cellInr(i,j,10.6,0.82,9660));
    n=nucl(dx,dy,r,0.93*r,1,0,px,plasma?1.95:2.3,plasma?0.5:0.15);
    const stands=!cellEdge||!nx||hyp(dx,dy)>7||cellAsk(i,j,9660,dx*ny+dy*nx,dy*ny-dx*nx,r,0.93*r,ny,-nx,true);
    if(!stands)n=nM=0;
    if(plasma&&px<2&&stands){
      // The cytoplasm of a plasma cell lies to one side of its nucleus.
      const t=TAU*h2(i,j,9662),m=aa(4.3-hyp(dx-2*cos(t),dy-2*sin(t)),px)*(1-nM);
      oE=mix(oE,0.52,m);oH=mix(oH,0.2,m)
    }
    if(nM>0.5)gLab=plasma?'Plasma cell':'Lymphocyte'
  }
  oH+=mix(0.23*fade,n,w)
}
// Malignant cells shed into the urine, mostly in small loose groups.
// density(k,g) gives the share of places taken around a point.
function ucShed(k,g,px,density){
  if(px>9)return false;
  voro(k,g,19,0.72,9663);
  const dx=vDx,dy=vDy,i=vI,j=vJ,a=h2(i,j,9664),b=h2(i,j,9667),turn=TAU*b,c=cos(turn),s=sin(turn),
    r=mn(6.3+2.2*a,cellInr(i,j,19,0.72,9663)-0.5),f=hyp((dx*c+dy*s)/(1.02+0.1*b),dx*s-dy*c)+0.5*speck(k/5,g/5);
  if(f>r+px||r<4.8||h2(i,j,9665)>density(k-dx,g-dy)*sstep(0.66,0.8,vnoise((k-dx)/52,(g-dy)/47,9666)))return false;
  const m=aa(r-f,px);
  if(m<=0)return false;
  gLab=ucName+' · shed cells';
  oE=0.4*m;oH=0.2*m+nucl(dx+c,dy+s,mn(r-1.6,3.7+1.7*a),mn(r-2.2,2.9+1.5*a),s,-c,px,1.9+0.5*b,0.4);
  if(immuneStain){ucMark(k-dx,g-dy,i,j,nM,1,0,true);oMarker*=m}
  return true
}
