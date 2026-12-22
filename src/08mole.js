// Whole villi of very different sizes have to pack together. Place the
// largest profiles first, then fit successively smaller cuts into the gaps.
// Store just the sites that can reach each 400 um square. The complete
// specimen fills the cavity. Only the anterior disc needs the partial map.
let moleComplete=null,molePartial=null;
function moleSites(partial){
  const nx=partial?95:190,ny=320,bins=new Array(nx*ny),sites=[];
  // attempts, radius range and minimum centre separation as a fraction
  // of the combined radii. Close profiles can share a branching contour.
  const bands=partial?[[1500,420,1210,0.94],[1200,230,470,0.92],[58750,43,148,0.82]]:
    [[4600,680,1860,0.93],[7800,285,855,0.91],[17500,108,390,0.89]];
  let seed=partial?8491:8481;
  for(const [count,minR,maxR,fit] of bands){
    seed++;
    next:for(let j=0;j<count;j++){
      const x=h2(j,1,seed)*nx*400,y=h2(j,2,seed)*ny*400,
        r=minR+(maxR-minR)*h2(j,3,seed);
      const reach=r+(partial?130:190),i0=mx(0,floor((x-reach)/400)),i1=mn(nx-1,floor((x+reach)/400)),
        j0=mx(0,floor((y-reach)/400)),j1=mn(ny-1,floor((y+reach)/400));
      for(let b=j0;b<=j1;b++)for(let a=i0;a<=i1;a++){
        const row=bins[a+nx*b];
        if(row)for(const k of row){
          // Keep the two populations separate even when both
          // border the same narrow cleft.
          const dx=sites[k]-x,dy=sites[k+1]-y,R=sites[k+2],
            d=partial&&r<180&&R>180?R+r+46:(R+r)*fit;
          if(dx*dx+dy*dy<d*d)continue next
        }
      }
      const k=sites.length;
      sites.push(x,y,r,h2(j,4,seed));
      for(let b=j0;b<=j1;b++)for(let a=i0;a<=i1;a++){
        const t=a+nx*b;
        if(!bins[t])bins[t]=[];
        bins[t].push(k)
      }
    }
  }
  const offsets=new Int32Array(bins.length+1);
  for(let i=0;i<bins.length;i++)offsets[i+1]=offsets[i]+(bins[i]?bins[i].length:0);
  const list=new Int32Array(offsets[bins.length]);
  for(let i=0;i<bins.length;i++)if(bins[i])list.set(bins[i],offsets[i]);
  return {nx,sites:new Float32Array(sites),offsets,list}
}

// Distort the entire field before resolving individual contours so the
// surfaces on opposite sides of a narrow intervillous slit stay together.
// Positive depth is inside the stroma. The outer margin also includes the
// variable thickness of trophoblast. All dimensions are in micrometres.
let molEdge=0,molCistern=0,molRadius=0,molFold=0;
function moleCoreDepth(x,y,partial,clearance=1e6){
  const map=partial?(molePartial||(molePartial=moleSites(true))):(moleComplete||(moleComplete=moleSites(false)));
  const {nx,sites,offsets,list}=map;
  const u=x+80000+832*(vnoise(x/1410,y/1611,8495)-0.5)+149*(vnoise(x/416,y/367,8496)-0.5),
    v=y-742000+763*(vnoise(x/1570,y/1260,8497)-0.5)+138*(vnoise(x/370,y/391,8498)-0.5),
    t=floor(u/400)+nx*floor(v/400);
  const relief=vnoise(x/183,y/156,8499),jag=vnoise(x/63,y/78,8500),
    cut=partial?0.39*sstep(0.51,0.89,vnoise(x/229,y/268,8501))+0.19*sstep(0.69,0.94,relief):0;
  // Indent each villus *before* choosing the nearest one. Otherwise a
  // deep cleft can slice through a small villus in the intervening space.
  let top=-220,second=-220,site=-1,inclusion=0,depth=0;
  for(let l=offsets[t];l<offsets[t+1];l++){
    const k=list[l],r=sites[k+2],dx=u-sites[k],dy=v-sites[k+1],raw=r-hyp(dx,dy);
    if(raw<second-24||raw<top-74)continue;
    let d=raw+mn(51,r*0.21)*(relief-0.54),fold=0;
    if(partial&&r>180){
      d-=mn(r,790)*sstep(180,490,r)*cut;
      // A second cut through an infolded rim encloses a small island
      // of intervillous space, separate in this section from the cleft.
      const q=sites[k+3];
      if(q<0.64&&d> -56){
        const hole=mn(74,r*0.12)*(0.63+0.6*q)-hyp(dx-r*(q-0.5),dy-0.45*r);
        if(hole> -d)fold=1;
        d=sMin(d,-hole,28)
      }
    }
    if(d>top){second=top;top=d;site=k;inclusion=fold;depth=raw}
    else if(d>second)second=d
  }
  molEdge=-152;molCistern=-1e5;molFold=inclusion;molRadius=0;
  if(top<=(partial?-117:-180))return top;
  const r=sites[site+2],q=sites[site+3],large=sstep(180,490,r),gap=clearance-25-23*relief;
  molRadius=r;
  let core=sMin(-sMin(-top,-second,49)+18*(jag-0.53),gap,64);
  const texture=3.7*(vnoise(x/16,y/17,8502)-0.5),
    bud=0.56*vnoise(x/111,y/135,8503)+0.29*jag+0.15*vnoise(x/31,y/29,8504),
    tuft=vnoise(x/348,y/371,8510),
    thick=partial?12+4*relief+(34+47*large)*sstep(0.58,0.79,bud+0.16*(tuft-0.5)):
      16+19*tuft+(58+69*sstep(0.34,0.76,tuft))*sstep(0.33,0.71,bud);
  // Outlying buds and tangential cuts through tufts form small
  // irregular nests of trophoblast without a visible stromal centre.
  let outer=core+thick+texture;
  if(!partial&&core<0){
    const nest=124*(relief-0.63)+67*(jag-0.5)+35*(bud-0.5)+texture;
    outer=-sMin(-outer,-mn(nest,core+154),32)
  }
  molEdge=sMin(outer,clearance-6-8*jag,17);
  if(core>0&&r>260){
    // A cistern has no separate wall. Leave a variable rim of loose
    // mesenchyme between the empty space and every fold of the surface.
    const wave=vnoise(x/301,y/279,8505),side=mn(1,r/681),
      space=depth-r*((partial?0.45:0.17)+0.78*q)-101*(1-large)+side*(293*(wave-0.5)+62*(jag-0.5));
    molCistern=sMin(space,core-58-90*relief,96);
    core=mn(core,-molCistern)
  }
  return core
}

function molarVilli(x,y,px,clearance,partial,clot=false){
  const fine=detL(px,62,455);
  if(fine){
    const core=moleCoreDepth(x,y,partial,clearance),edge=molEdge,small=partial&&molRadius<180;
    if(edge<=0&&clot){
      blood(x,y,px);gLab='Hemorrhage'
    }else if(edge<=0){
      placentalBlood(x,y,px);
      // placentalBlood leaves the offset of this red cell in vDx/vDy.
      // Exclude cells centred inside a villus, even on a steep rim.
      let free=sstep(0,3.6,mn(clearance,-edge));
      if(px<4.8&&edge> -30&&oR>0.05&&clearance>70){
        moleCoreDepth(x-vDx,y-vDy,partial);
        free*=sstep(-3,-6,molEdge)
      }
      if(px>1)oR=mix(oR,0.016+0.078*sstep(0.22,0.86,vnoise(x/381,y/425,8513)),sstep(1,10,px));
      oR*=free;
      if(free<0.45)gLab='Intervillous space'
    }else if(molCistern>0){
      gLab='Hydropic villus · cistern';oE+=0.012+0.013*vnoise(x/110,y/129,8512)
    }else if(core<=0)moleMantle(x,y,px,edge,-core,partial,molFold,clearance);
    else moleStroma(x,y,px,core,partial,small,clearance)
  }
  if(fine<1){
    const grain=0.055*lowGrain(x,y)+0.026*(vnoise(x/715,y/693,8511)-0.5);
    oH=mix((partial?0.085:0.062)+grain,oH,fine);
    oE=mix((partial?0.138:0.118)+grain,oE,fine);
    oR=mix(0.042,oR,fine);
    if(partial&&stainMode==='p57')oMarker=mix(0.042,oMarker,fine);
    if(!fine)gLab='Hydropic chorionic villi'
  }
}

// Fit each candidate nucleus at its centre, not independently at each
// pixel on the two sides of a fold. Align the long axis with the nearest
// surface and reduce the short axis where the rim narrows. Separate banks
// for the two sections, with a fine grid for the multinucleated syncytium.
let moleNuclei=null;
function moleFit(i,j,partial,outer){
  if(!moleNuclei)moleNuclei=new Float64Array(4*128*6).fill(NaN);
  const k=6*((outer?256:0)+(partial?128:0)+((i+17*j)&127)),f=moleNuclei;
  if(f[k]===i&&f[k+1]===j)return k;
  const seed=outer?8518:8515,size=outer?6.28:11.2,jit=outer?0.76:0.74,
    h=hi(i,j,seed),x=size*(i+0.5+jit*((h&65535)/65536-0.5)),y=size*(j+0.5+jit*((h>>>16)/65536-0.5)),
    inner=-moleCoreDepth(x,y,partial),edge=molEdge,r=h2(i,j,seed+1),q=h2(i,j,seed+2),
    knot=vnoise(x/32,y/28,8514),band=7.3+4.1*(knot-0.5),
    sync=edge<band||knot>0.696&&inner+edge>29&&inner>6;
  f[k]=i;f[k+1]=j;f[k+2]=0;
  if(sync!==outer||molCistern>0||mn(inner,edge)<1.56||outer&&q>0.39+0.89*knot)return k;
  let angle=PI*r,room=8;
  if(mn(inner,edge)<16){
    const a=-moleCoreDepth(x+1.7,y,partial),b=molEdge,
      c=-moleCoreDepth(x,y+1.7,partial),d=molEdge,
      near=edge<inner,dx=near?b-edge:a-inner,dy=near?d-edge:c-inner;
    angle=atan2(dx,-dy)+0.45*(r-0.5);
    room=1.59*mn(inner,edge)/mx(1.17,hyp(dx,dy))
  }
  if(room<1.39)return k;
  const b=mn(room,outer?1.91+0.88*r:mn(3.14+1.01*r,cellInr(i,j,size,jit,seed)));
  f[k+2]=mn(1.74*b,outer?2.76+1.22*q:mn(4.62,cellInr(i,j,size,jit,seed)+0.39));
  f[k+3]=b;f[k+4]=cos(angle);f[k+5]=sin(angle);
  return k
}

// The continuous syncytium has clusters of dark nuclei in dense pink
// cytoplasm. Under it are individually outlined, paler cytotrophoblasts.
// Additional syncytial knots interrupt the thicker proliferations.
function moleMantle(x,y,px,edge,inside,partial,fold,clearance){
  const w=det(px,1.25,5.3),knot=vnoise(x/32,y/28,8514),thick=edge+inside,
    m=mx(7.3+4.1*(knot-0.5)-edge,mn((knot-0.696)*43,mn(thick-29,inside-6)));
  let sync=sstep(-1.35,1.35,m),n=0,marker=0,cyto=0.364,pink=0.721;
  if(w){
    // A plate flattens the rim independently of its free contour.
    // Here fit by the width left between the plate and the stroma.
    const grain=speck(x/5.8,y/6.6),cap=sstep(99,57,clearance);
    if(m<6){
      voroB(x,y,11.2,0.74,8515,0.84);
      const r=h2(vI,vJ,8516),q=h2(vI,vJ,8517),cleft=sstep(0.65,-0.16,vBS);
      cyto+=0.17*(r-0.5)-0.21*cleft+0.16*line(abs(vBS-0.8),0.43,px)+0.097*grain;
      if(vF<6&&q>0.088){
        const k=moleFit(vI,vJ,partial,false),f=moleNuclei;
        if(f[k+2]||cap){
          const fitted=f[k+2],body=sstep(0,1.85,mn(inside,edge))*(1-cap*sync)*(fitted?1:cap),
            a=fitted||mn(3.94,cellInr(vI,vJ,11.2,0.74,8515));
          n=body*nucl(vDx,vDy,a,fitted?f[k+3]:a*0.85,fitted?f[k+4]:cos(PI*r),
            fitted?f[k+5]:sin(PI*r),px,1.51+q*0.57,0.73);
          if(stainMode==='p57'&&partial)marker=nM*body*(0.87+0.13*q);
          if(n>0&&q>0.45)n+=0.82*body*aa(0.93-hyp(vDx-1.1,vDy-0.48),px);
          sync*=1-nM*body
        }
      }
    }
    if(m> -7){
      voro2(x,y,6.28,0.76,8518);
      let dark=0;
      for(let j=0;j<2;j++){
        const dx=j?wDx:vDx,dy=j?wDy:vDy;
        if(dx*dx+dy*dy>31)continue;
        const a=j?wI:vI,b=j?wJ:vJ,k=moleFit(a,b,partial,true),f=moleNuclei;
        if(f[k+2])dark=mx(dark,nucl(dx,dy,f[k+2],f[k+3],f[k+4],f[k+5],px,2.15+0.53*h2(a,b,8519),0.23))
        else if(cap&&h2(a,b,8520)<0.71)
          dark=mx(dark,cap*sync*nucl(dx,dy,2.53,2.31,1,0,px,2.31,0.23))
      }
      dark*=sstep(0.1,1.61,mn(edge,inside));
      if(dark>n){sync=mx(sync,c01(dark));n=dark;marker=0}
      pink+=0.116*grain+0.081*speck(y/1.19,x/1.31)
    }
  }
  oH+=mix(0.309+0.205*sync,0.067+n,w);
  oE+=mix(cyto,pink,sync);
  if(partial&&stainMode==='p57')oMarker=mix(0.24*(1-sync),marker,w);
  gLab=fold?'Trophoblastic pseudoinclusion':sync>0.5?'Syncytiotrophoblast':'Villous cytotrophoblast'
}
