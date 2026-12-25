// Three patterns of small B-cell lymphoma at the same nodal station.
// Distances are in micrometres. Sample the distribution at cell centers
// for H&E and all markers and use the same fractions at low power.
function sbZones(x,y,o,room){
  const sll=o.path==='sll',mz=o.path==='nmzl',
    pitch=sll?559:mz?1150:1012,seed=sll?14501:mz?14502:14503,
    u=x-67771,v=y-289423,h=hi(0,0,seed),
    a=pitch*(0.5+0.82*((h&65535)/65536-0.5)),
    b=pitch*(0.5+0.82*((h>>>16)/65536-0.5)),
    X=0.8*u+0.6*v+pitch*(0.104*sin(v/421)+0.043*sin((u+v)/187)),
    Y=0.8*v-0.6*u+pitch*(0.123*sin(u/373)+0.047*sin((v-u)/154));
  unitBorder(X+a,Y+b,pitch,0.82,seed,0.38*pitch,1);
  const r=vF,i=vI,j=vJ,z=h2(i,j,14504),focus=i===0&&j===0,
    ripple=(vnoise(x/78,y/93,14505)-0.5)*65+19*(vnoise(x/27,y/41,14506)-0.5);
  if(sll){
    // Irregular pale proliferation centers fade into a continuous bed of
    // small lymphocytes. Some areas contain only scattered larger forms.
    const radius=focus?162:72+130*z,
      pc=sstep(-71,73,mn(radius-r+ripple,room-103))*(focus?1:sstep(0.13,0.49,h2(i,j,14507)));
    return {pc,gc:0,mesh:0,mantle:0,tumor:1,outer:1}
  }
  // Leave irregular, less cellular T-cell corridors between the broad
  // mantles. Narrow stretches disappear where two nodules coalesce.
  const width=97*vnoise(x/409,y/366,14508)-21,
    edge=sMin(sMin(vBS-width,pitch*(0.35+0.36*z)-r,158),room-58,112)+ripple,
    outer=sstep(-82,86,edge),
    size=focus?(mz?193:142):(mz?52:66)+(mz?196:157)*h2(i,j,14509),
    core=mn(edge-66,size-r+ripple*0.53),
    mesh=sstep(-31,26,core)*(focus?1:sstep(0.12,0.48,h2(i,j,14510)));
  if(!mz)return {pc:0,gc:mesh,mesh,mantle:0,tumor:(1-mesh)*(0.14+0.86*outer),outer};
  // An incomplete dark mantle separates remnant follicles from the broad,
  // pale marginal zone. Cross the mantle in patches and colonize the center.
  const invasion=sstep(0.26,0.77,0.69*vnoise(x/115,y/143,14511)+0.31*vnoise(x/41,y/39,14512)),
    gc=mesh*(1-0.94*invasion),
    mantle=(1-mesh)*sstep(-106,-23,core)*outer*(1-invasion),
    tumor=(1-mantle-gc)*(0.47+0.53*outer);
  return {pc:0,gc,mesh,mantle,tumor,outer}
}
// Subsets identify the cells that actually occupy the profile. CD5
// includes T cells. CD23 on the CLL clone is distinct from the follicular
// dendritic meshwork, and the paler centers contain more cycling nuclei.
function sbMark(u,v,r,i,j,px,kind,large,border){
  const mode=stainMode,z=h2(i,j,14523),t=kind==='T',cll=kind==='sll',gc=kind==='gc';
  if(nuclearStain){
    let dab=0;
    if(mode==='pax5'&&!t)dab=0.84+0.16*z;
    if(mode==='cyclind1'&&kind==='mcl'&&z>0.042)dab=0.57+0.42*z;
    if(mode==='ki67'){
      const rate=gc?(large?0.91:0.56):large?0.71:cll?0.018:kind==='mcl'?0.132:kind==='nmzl'?0.052:0.026;
      if(h2(i,j,14524)<rate)dab=0.97
    }
    oMarker=mx(oMarker,nM*dab);return
  }
  if(mode==='cd23'&&!cll)return;
  if(lnDabProjection()){
    if(mode==='cd5'&&!t&&!cll&&kind!=='mcl'||mode==='bcl2'&&gc)return;
    const d=sMin(r+(kind==='nmzl'?2.6:large?2.17:1.39)-hyp(u,v*1.045),border+0.45,1.29),
      strength=mode==='cd23'?(large?1.02:0.77):mode==='cd5'?(t?1.1:cll?0.87:0.96):1;
    oMarker=mx(oMarker,strength*lnDab(u,v,r,d,i,j,px));return
  }
  if(nM===1)return;
  let strength=0;
  if(mode==='cd20'&&!t)strength=cll?(large?0.78:0.26+0.31*z):1;
  if(mode==='cd3'&&t||mode==='cd10'&&gc)strength=1;
  if(!strength)return;
  const rim=kind==='nmzl'?2.52:large?1.95:1.13,
    d=sMin(r+rim-hyp(u,v*1.045),border+0.23,1.29),
    dab=surfaceDAB(d,px,h2(i,j,14525));
  oMarker=mx(oMarker,strength*dab)
}
function sbMean(o,z){
  const sll=o.path==='sll',mcl=o.path==='mcl',
    t=0.095*z.gc+0.06*z.mantle+0.092*z.tumor+0.79*(1-z.gc-z.mantle-z.tumor);
  switch(stainMode){
    case 'cd3':return 0.41*t;
    case 'cd20':return sll?0.144+0.038*z.pc:0.333*(1-t)-0.061*z.gc;
    case 'pax5':return (sll?0.349-0.12*z.pc:mcl?0.292:0.205)*(1-t);
    case 'cd5':return 0.45*t+(mcl||sll?0.438*z.tumor:0);
    case 'cd23':return sll?0.358+0.027*z.pc:0.106*z.mesh;
    case 'cd10':return 0.28*z.gc;
    case 'bcl2':return (1-z.gc)*0.512+0.04*z.gc;
    case 'cyclind1':return mcl?0.224*z.tumor:0;
    case 'ki67':return 0.143*z.gc+(sll?0.008+0.083*z.pc:mcl?0.038:0.013)*(1-z.gc);
    default:return 0
  }
}
function sbLargeKind(x,y,i,j,o,room){
  const space=room<260?flRoom(x,y,o):1000;
  if(space<10)return '';
  const t=h2(i,j,14536),z=sbZones(x,y,o,space);
  if(t<0.47*z.gc)return 'gc';
  if(o.path==='sll'&&t<0.013+0.753*z.pc)return 'sll';
  if(o.path==='mcl'){
    if(t>0.99-0.069*(1-z.outer)&&z.gc<0.4)return 'vessel';
    return t>0.971-0.05*(1-z.outer)?'histiocyte':''
  }
  if(t>0.972&&z.gc<0.4)return 'vessel';
  return t>0.932?'histiocyte':''
}
function sbLargeRadius(kind,q){
  return kind==='sll'&&q<=0.58?3.45+1.48*q:4.48+1.22*q
}
// A lymphocyte can straddle two large-cell sites. Test both neighbors
// at its center, so an occupied site cannot slice off half a nucleus.
// Remember only the phenotype. The cache is local to one node.
function sbCrowded(x,y,dx,dy,i,j,o,room){
  const d=hyp(dx,dy);
  if(d>10.1)return false;
  const kind=sbLargeKind(x-dx,y-dy,i,j,o,room);
  if(!kind)return false;
  if(kind==='vessel'||kind==='histiocyte')return d<9.28;
  return d<sbLargeRadius(kind,h2(i,j,14537))+4.02
}
function sbType(x,y,i,j,o,room){
  if(!o.sbSites){
    o.sbSites=new Array(512);
    retainFields(o,'sbSites')
  }
  const k=(i+j*43)&511,last=o.sbSites[k];
  if(last&&last.i===i&&last.j===j)return last.kind;
  const space=room<260?flRoom(x,y,o):1000;
  let kind='';
  if(space>3.35){
    voro2(x,y,21.5,0.39,14535);
    const a=wDx,b=wDy,m=wI,n=wJ;
    if(!sbCrowded(x,y,vDx,vDy,vI,vJ,o,room)&&!sbCrowded(x,y,a,b,m,n,o,room)){
      const zone=sbZones(x,y,o,space),t=h2(i,j,14527),
        group=t<zone.gc?'gc':t<zone.gc+zone.mantle?'mantle':t<zone.gc+zone.mantle+zone.tumor?o.path:'other';
      kind=h2(i,j,14529)<(group==='other'?0.79:group==='mantle'?0.06:0.092)?'T':group;
      const occupied=o.path==='mcl'?0.721+0.266*zone.outer-0.309*zone.gc:
        kind==='nmzl'?0.78:kind==='gc'?0.81:kind==='sll'?0.986-0.212*zone.pc:0.942;
      if(h2(i,j,14528)>occupied)kind=''
    }
  }
  o.sbSites[k]={i,j,kind};
  return kind
}
function sbSmall(x,y,dx,dy,i,j,border,px,o,room,pitch,kind=sbType(x-dx,y-dy,i,j,o,room)){
  if(!kind)return 0;
  const z=h2(i,j,14528),sll=kind==='sll',mcl=kind==='mcl',mz=kind==='nmzl',gc=kind==='gc';
  const q=h2(i,j,14530),a=TAU*h2(i,j,14531),c=cos(a),s=sin(a),
    u=dx*c+dy*s,v=dy*c-dx*s,
    r=mn(mx(mcl?1.84:1.59,cellInr(i,j,pitch,0.81,14526)*1.06+(mcl?0.34:0.16)),(mcl?3.21:mz?3.14:gc?3.36:sll?2.73:2.76)+q*(sll?0.34:0.56)),
    bend=h2(i,j,14532),cut=mcl||gc||mz?
      (mz?0.131:0.078)*u*u*bend+(gc?1.81:mcl?1.34:0.69)*bend*sstep(0,0.8*r,v)*sstep(2.1,0,abs(u+0.24*v)):0,
    height=sll?0.923+0.07*z:mcl||mz?0.74+0.195*z:0.87+0.098*z;
  const angular=mcl?0.066*cos(3*atan2(v,u)+q*TAU):0;
  let h=nucl(u*(1+angular),v*(1+angular)+cut,r,height*r,1,0,px,(sll?2.1:mcl?2.17:mz?1.64:gc?1.42:2.07)+0.39*q,gc?0.54:mz?0.36:mcl?0.23:0.13);
  if(sll&&nM&&px<1.35){
    // Coarse blocks of condensed chromatin in the small round cells.
    h*=1+0.73*det(px,0.4,1.35)*speck(u*0.81+i,v*0.81+j)
  }
  if(mz&&border>=0){
    // Abundant, pale cytoplasm of the monocytoid cells, with an
    // indistinct pink border where adjacent profiles meet.
    const edge=sMin(r+2.4-hyp(u-0.52,v),border,1.07)+0.49*speck(x/3,y/3);
    oE+=det(px,1.36,5.7)*(0.048*line(abs(edge),0.37,px+0.74)-0.066*aa(edge-0.31,px+0.7))
  }
  if(nM>0.5&&px<1.6){
    if(sll)gLab='CLL/SLL · small lymphocyte';
    if(mcl)gLab='MCL · irregular mantle cell';
    if(mz)gLab='NMZL · monocytoid B cell';
    if(gc)gLab=(o.path==='mcl'?'MCL':'NMZL')+' · germinal center cell'
  }
  if(nodeStain)sbMark(u,v,r,i,j,px,kind,false,border);
  return h
}
// Larger cells occupy a separate sparse lattice. Make room for each whole
// cell, including the rim of cytoplasm, before placing small lymphocytes.
function sbCells(x,y,px,o,room,z){
  voro(x,y,21.5,0.39,14535);
  const bx=vDx,by=vDy,i=vI,j=vJ,dist=vF;
  let h=0;
  if(dist<8.4+px){
    const kind=sbLargeKind(x-bx,y-by,i,j,o,room);
    if(kind){
      const q=h2(i,j,14537),a=TAU*h2(i,j,14538),c=cos(a),s=sin(a),
        u=bx*c+by*s,v=by*c-bx*s;
      if(kind==='vessel'){
        if(dist<6.7){
          vesselRing(x,y,px,u,v,dist,6.7,1.64,i+j*5);gLab='Small vessel';return
        }
      }else if(kind==='histiocyte'){
        h=nucl(u+0.78,v+0.105*u*u,3.98,2.47,1,0,px,1.31,0.8);
        oE+=0.084*aa(6.7-dist,px)
      }else{
        const gc=kind==='gc',blast=gc||q>0.58,r=sbLargeRadius(kind,q);
        h=nucl(u,v,r,0.91*r,1,0,px,1.51+0.12*q,blast?0.81:0.59);
        const nu=gc?mn(hyp(u-0.56*r,v+1.14),hyp(u+0.34*r,v-0.54*r)):hyp(u-0.13*r,v+0.07*r);
        h+=nM*aa((gc?0.66:blast?1.03:0.72)-nu,px)*1.81*det(px,0.63,2.22);
        if(nM>0.5&&px<2)gLab=gc?(o.path==='mcl'?'MCL':'NMZL')+' · centroblast':
          'CLL/SLL · '+(blast?'paraimmunoblast':'prolymphocyte');
        if(nodeStain)sbMark(u,v,r,i,j,px,kind,true,20)
      }
    }
  }
  const pitch=o.path==='sll'?5.88:o.path==='mcl'?6.47:7.27;
  voro2(x,y,pitch,0.81,14526);
  const u=wDx,v=wDy,k=wI,l=wJ,f=vF2,border=0.5*(f-vF);
  h=mx(h,sbSmall(x,y,vDx,vDy,vI,vJ,border,px,o,room,pitch));
  if(f<5+px*0.5)h=mx(h,sbSmall(x,y,u,v,k,l,-border,px,o,room,pitch));
  if(stainMode==='cd23'&&z.mesh)oMarker=lnMesh(x,y,px)*z.mesh;
  if(nodeStain&&!nuclearStain&&!lnDabProjection())oMarker*=1-sstep(0.17,1.31,h);
  oH=h*(1-0.15*sstep(0.38,1.4,px)-0.073*sstep(1.4,3.4,px));
  oE+=0.071*speck(x/4,y/4)
}
function smallBNode(x,y,px,d,o){
  if(d>=0)return expandedNodeMargin(x,y,px,d,o);
  const q=flHilum(x,y,o),dep=-1000*d;
  if(q<0){lnHilum(x,y,px,q+750,o);return}
  const sll=o.path==='sll',mcl=o.path==='mcl',prefix=sll?'CLL/SLL · ':mcl?'MCL · ':'NMZL · ';
  if(dep<58){fibroD(x,y,px,0.72,o,dep);gLab=prefix+'capsule';return}
  const room=mn(dep-58,q),z=sbZones(x,y,o,room),
    w=det(px,1.15,6.5),grain=lowGrain(x,y);
  gLab=prefix+(sll?z.pc>0.5?'proliferation center':'small lymphocytes':
    mcl?z.gc>0.5?'residual germinal center':z.outer>0.5?'expanded mantle zone':'internodular region':
    z.mesh>0.5?z.gc>0.68?'residual germinal center':'colonized follicle':
    z.mantle>0.4?'residual mantle':z.outer>0.5?'expanded marginal zone':'interfollicular infiltrate');
  const h0=sll?0.634-0.264*z.pc:mcl?0.361+0.274*z.outer-0.343*z.gc:
    0.387-0.073*z.outer+0.142*z.mantle+0.006*z.gc;
  oE=sll?0.236+0.054*z.pc:mcl?0.292-0.068*z.outer+0.06*z.gc:0.257-0.055*z.tumor;
  oH=0;
  if(w)sbCells(x,y,px,o,room,z);
  // In the crowded cuffs, the cytoplasm between nuclei retains a
  // faint basophilic blush as individual cell profiles resolve.
  if(mcl&&w)oH+=0.048*z.tumor*(1+speck(0.32*x,0.29*y));
  oH=mix(h0,oH+0.038,w)+0.118*grain;
  oE*=0.871+0.129*w;
  oR*=w;oY+=0.046*(1-w);
  if(nodeStain){
    const mean=sbMean(o,z);
    oMarker=mix(mean,oMarker,w);
    if(nuclearStain)oH*=1-mean*((1-w)*(1.59+2.46*w)+0.21*w*sstep(0.46,1.48,px));
    else oMarker*=1+0.19*det(px,2.34,6.5)*sstep(0.41,1.96,px)
  }
}
