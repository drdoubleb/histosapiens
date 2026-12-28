// A radiating fibrous center in this oncocytoma. Carry the same bends
// through the trunk and each tapering arm. The last nests peter out in
// widening bands of connective tissue before the scar becomes confluent.
function oncScarRay(u,v,len,width){
  const s=mn(len,mx(0,u));
  return hyp(v,u-s)-mix(width,36,s/len)
}
function oncScar(x,y){
  x-=67000;y-=711000;
  if(abs(x)>5500||abs(y)>5200)return 1e4;
  const u=x+143*sin(y/630)+64*sin((x-y)/251),
    v=y+203*sin(x/874)+54*sin((x+y)/196);
  let d=hyp(u*0.86,v)-1080;
  d=sMin(d,oncScarRay(0.92*u-0.39*v,0.39*u+0.92*v,4850,576),594);
  d=sMin(d,oncScarRay(0.36*u+0.93*v,0.93*u-0.36*v,3270,439),458);
  d=sMin(d,oncScarRay(-0.73*u+0.68*v,0.68*u+0.73*v,4540,628),516);
  d=sMin(d,oncScarRay(-0.97*u-0.24*v,0.24*u-0.97*v,3330,418),625);
  d=sMin(d,oncScarRay(-0.17*u-0.99*v,0.99*u-0.17*v,2850,537),448);
  return d+215*(vnoise(x/191,y/182,15800)-0.5)+91*(vnoise(x/75,y/87,15801)-0.5)
}

// Small rounded nests and occasional lumina in the oncocytoma. Wider
// sheets with incomplete vascular septa in chromophobe carcinoma.
let oncSeptum=0,oncLumen=0;
function oncBed(x,y,onco,scar,loose){
  const u=x+28*sin(y/52)+15*sin((x+y)/62)+7*speck(x/33,y/34),
    v=y+38*sin(u/76)+18*sin((x-y)/72)+6*speck(y/42+23,x/37),
    p=0.47*loose+0.53*vnoise(x/155,y/112,15802);
  unitBorder(u,v,onco?122:231,0.93,15803,onco?49:34,1);
  const width=onco?-2.8+18*sstep(0.29,0.82,p)+14*sstep(0.64,0.92,loose)+
    103*sstep(336,-152,scar):-6+17*sstep(0.29,0.78,p);
  oncSeptum=vBS-width;oncLumen=1e4;
  if(onco&&vF<47&&h2(vI,vJ,15804)<0.27&&cellInr(vI,vJ,122,0.93,15803)>30)
    oncLumen=hyp(vDx*1.09,vDy*0.86)-5.2-7*h2(vI,vJ,15805);
  return mn(oncSeptum,oncLumen)
}
// Capillaries follow the parting between nests. Where the septum
// broadens there is a looser, poorly cellular collagenous matrix.
function oncChannel(x,y,scar){
  return sMax(oncSeptum+2.4,
    mix(hyp(vB,2)-0.82,vBS,0.38)-10.1*vnoise(x/83,y/97,15806)+2.75,5)+
    15*sstep(143,-46,scar)
}
// Each red cell is judged at its own middle.
let oncKind=false;
function oncRed(x,y,i,j){
  if((hi(i,j,15808)>>>24)>=162||!renalMassFits(x,y,4))return 0;
  const scar=oncKind?oncScar(x,y):1e4;
  oncBed(x,y,oncKind,scar,vnoise(x/658,y/530,15816));
  redC=-vNy;redS=vNx;
  const room=-oncChannel(x,y,scar);
  return room>1.39?mn(2.93,0.92*room):0
}
function oncConnective(x,y,px,scar,lab,onco){
  const w=det(px,1.1,4),lumen=oncChannel(x,y,scar);
  if(lumen<0){
    let red=0;
    if(w){oncKind=onco;red=redRow(x,y,px,6.75,0.53,15807,3.15,oncRed)}
    gLab=lab+'capillary';oR+=mix(0.28,1.86*red,w);oE+=0.08;return
  }
  if(lumen<2.4){
    let h=0;
    if(w){
      voro(x,y,12.8,0.73,15822);
      if(h2(vI,vJ,15827)<0.42)h=nucl(vF,lumen-1.22,4.84,1.07,1,0,px,2.14,0.18)
    }
    oH+=mix(0.098,0.046+h,w);oE+=0.43;gLab=lab+'fibrovascular septum';return
  }
  gLab=lab+(scar<0?'stellate scar':'fibrous stroma');
  const loose=0.145+0.25*vnoise(x/91,y/108,15809);
  if(px<CELL_PX&&lumen<12)cellEdge=true;
  fibro(x,y,px,scar<300?mix(loose,oncScarTone(x,y),sstep(300,-116,scar)):loose,15810);
  if(w&&px>=CELL_PX)oH*=1-w*sstep(6,2.4,lumen)
}
function oncScarTone(x,y){return 0.34+0.18*vnoise(x/246,y/221,15820)}
function oncScarStroma(x,y,px,lab){
  if(px<65){
    voro(x,y,385,0.85,15823);
    const r=mn(22+59*h2(vI,vJ,15824),cellInr(vI,vJ,385,0.85,15823)-6);
    if(vF<r&&h2(vI,vJ,15825)<0.52&&oncScar(x-vDx,y-vDy)<-152-1.7*r){
      vesselRing(x,y,px,vDx,vDy,vF,r,5+0.21*r,15826);
      gLab=lab+'scar vessel';return
    }
  }
  gLab=lab+'stellate scar';
  fibro(x,y,px,oncScarTone(x,y),15820)
}

// Nuclei in the carcinoma have folded, irregular contours. A large
// enough cell may contain a pair within a common clear zone.
function oncNucleus(x,y,r,px,onco,z){
  if(onco)return nucl(x,y,r,r*(0.87+0.12*z),1,0,px,2.09,0.72+0.21*z);
  const fold=0.018+0.169*sstep(0.15,0.91,z);
  return nucl(x+fold*r*sin(y*3.6/r+3*z),y+fold*r*cos(x*4.3/r),r,r*(0.66+0.22*z),
    1,0,px,1.98+0.38*z,0.26+0.34*z)
}
function oncCell(x,y,px,depth,onco,lab,scar,gap,tone){
  const pitch=onco?16.7:20.8,jit=onco?0.68:0.78,
    u=x+1.48*sin(y/10)+5.6*sin(y/69),v=y+1.28*sin(u/12)+5.4*sin(u/63);
  unitBorder(u,v,pitch,jit,15811);
  const i=vI,j=vJ,dx=vDx,dy=vDy,z=h2(i,j,15812),a=h2(i,j,15813),t=PI*h2(i,j,15814),
    inr=cellInr(i,j,pitch,jit,15811),b=mn(vB,gap),
    pair=!onco&&inr>7.2&&h2(i,j,15815)<0.17,
    r=pair?3.06:mn(inr*(onco?0.91:0.81),onco?3.41+0.92*z:3.95+1.71*z),
    extent=pair?7.2:onco?r:r*1.2,cy=v-dy-1.28*sin((u-dx)/12)-5.4*sin((u-dx)/63),
    cx=u-dx-1.48*sin(cy/10)-5.6*sin(cy/69),
    full=r>2.35&&a>0.063&&(depth>25||renalMassFits(cx,cy,extent))&&
      (gap>22||oncBed(cx,cy,onco,scar<500?oncScar(cx,cy):scar,
        vnoise(cx/658,cy/530,15816))>1.23*extent);
  let H=0,n=0,halo=0;
  if(full){
    const ca=cos(t),sa=sin(t),du=ca*dx+sa*dy,dv=ca*dy-sa*dx,
      f=pair?abs(du)-3.62:du;
    const second=pair&&du<0;
    H=oncNucleus(f,dv,second?0.94*r:r,px,onco,h2(i,j,second?15830:15828));n=nM;
    if(!onco){
      const clear=sstep(0.08,0.73,h2(i,j,15829)),
        rr=hyp(f,dv*1.07)+0.78*speck(x/3,y/3);
      halo=(0.31+0.69*clear)*sstep(r+2.45+4.3*a,r+0.58,rr)*sstep(0.4,2.2,b)
    }
  }
  const fine=det(px,0.45,2.6),grain=fine*speck(x*1.21,y*1.14),
    membrane=line(b,onco?0.36:0.58,px),pink=onco?1:c01(0.53*tone+0.46*z+0.41*sstep(0.8,1,a));
  gLab=lab+(onco?'oncocyte':pair&&full?'binucleate cell':pink>0.66?'eosinophilic cell':'pale cell');
  const e=onco?0.63+0.41*z+0.16*tone+0.43*grain:
    (0.123+0.79*pink+0.16*grain)*(1-0.93*halo);
  oE+=e*(1-0.56*n)+(onco?0.125:0.39)*membrane;
  oH+=H*(1-0.092*sstep(0.31,1.6,px))+0.049+(onco?0.052:0.111)*membrane;
  if(stainMode==='ck7'||stainMode==='cd117'){
    const f=h2(i,j,15817);
    if(stainMode==='ck7'){
      if(!onco||full&&h2(i,j,15818)<0.022)
        oMarker=(1-n)*c01((0.46+0.43*f+0.19*grain)*(1-0.75*halo)+0.29*line(b,0.96,px))
    }else{
      // A tangential cut through the membrane spreads the label farther
      // into one cell. Preserve the stronger outline in chromophobe RCC.
      const side=speck(x/6.6,y/5.3),oblique=sstep(-0.53,0.43,side+0.55*(z-0.5)),
        edge=line(b,0.63+0.58*oblique,px+0.65),
        spill=sstep(1.6+3.1*oblique,0.46,b);
      oMarker=(1-n)*c01((0.096+0.31*f+0.21*grain)*(1-0.58*halo)+
        (onco?0.31:0.51)*edge+(0.078+0.23*oblique)*spill)
    }
  }
}
function renalOncocytic(x,y,px,depth,onco){
  const lab=onco?'Oncocytoma · ':'Chromophobe RCC · ',scar=onco?oncScar(x,y):1e4,
    loose=vnoise(x/658,y/530,15816),tone=sstep(0.09,0.91,vnoise(x/332,y/390,15819)),
    nests=detL(px,9,80),cells=detL(px,1.65,9),
    ck=stainMode==='ck7',kit=stainMode==='cd117';
  if(scar< -152)return oncScarStroma(x,y,px,lab);
  const farH=onco?0.15:0.155,farE=onco?0.735+0.15*tone:0.278+0.29*tone,
    marker=ck?(onco?0.009:0.61):onco?0.397:0.374;
  gLab=lab+(onco?'oncocyte':'tumor cells');
  if(nests){
    const gap=oncBed(x,y,onco,scar,loose);
    if(oncSeptum<0)oncConnective(x,y,px,scar,lab,onco);
    else if(oncLumen<0)gLab=lab+'tubular lumen';
    else{
      if(cells)oncCell(x,y,px,depth,onco,lab,scar,gap,tone);
      if(cells<1){
        oH=mix(farH,oH,cells)-0.084*cells*(1-cells);oE=mix(farE,oE,cells);
        oY+=(onco?0.007:0.016)*(1-cells);
        if(ck||kit)oMarker=mix(marker,oMarker,cells)
      }
    }
  }
  if(nests<1){
    const tissue=onco?(0.81-0.23*sstep(0.18,0.73,loose)-0.34*sstep(0.63,0.92,loose))*
      sstep(5,307,scar):1-0.17*sstep(0.11,0.91,loose);
    oH=mix(mix(0.04,farH,tissue),oH,nests);
    oE=mix(mix(0.288+0.124*sstep(311,-136,scar),farE,tissue),oE,nests);
    oR*=nests;oY=mix(tissue*0.018,oY,nests);
    if(px<390)oH+=0.089*(1-nests)*lowGrain(x,y);
    if(ck||kit)oMarker=mix(tissue*marker,oMarker,nests)
  }
}
