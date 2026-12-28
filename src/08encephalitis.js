// Cerebral cortex injured by infection. The same drawing serves amebic
// meningoencephalitis (kind 1, frontal base in the sagittal section) and
// herpes simplex encephalitis (kind 2, temporal lobe in the coronal one).
// Where the load falls to nothing it gives the native cortex exactly, so
// neither lesion has a line for an edge.
let enK=0,enR=0,enS=0,enDx=0,enDy=0,enF=0,enI=0,enJ=0;
function enLoad(X,Y,dc){
  // Share of the full injury at a place (mm), dc millimeters below the pia.
  if(dc>2.35)return 0;
  const deep=sstep(2.35,1.8,dc),u=enK===1?(X+61)/19:(abs(X)-27)/14,v=enK===1?(Y-94)/11.5:(Y-108.5)/8.5,
    q=hyp(u,v)*(enK===2&&X<0?1.3:1)+0.34*(vnoise(X/2.6,Y/2.6,9001)-0.5)+0.12*(vnoise(X/0.7,Y/0.7,9002)-0.5);
  return deep*sstep(1,0.62,q)*(enK===2&&X<0?0.42:1)
}
function enAt(x,y,o){const X=x/1000,Y=y/1000;return enLoad(X,Y,cerDepth(X,Y,o))}
// The small vessels that carry the reaction. Each lies in a widened
// perivascular space. Sets the offset from the nearest one (enDx, enDy,
// enF), its radius (enR) and that of its space (enS).
const enV=Array.from({length:64},()=>({i:1e9,j:0,k:0,o:null,r:0,s:0}));
function enVessel(x,y,o){
  voro(x,y,285,0.66,9003);
  enDx=vDx;enDy=vDy;enF=vF;enI=vI;enJ=vJ;
  const a=enV[(vI+11*vJ)&63];
  if(a.i!==vI||a.j!==vJ||a.k!==enK||a.o!==o){
    const i=vI,j=vJ,h=hi(i,j,9003),
      X=(i+0.5+((h&65535)/65536-0.5)*0.66)*285,Y=(j+0.5+((h>>>16)/65536-0.5)*0.66)*285,l=enAt(X,Y,o),z=h2(i,j,9004);
    a.i=i;a.j=j;a.k=enK;a.o=o;a.r=a.s=0;
    if(l>0.12&&z<0.9){
      const r=7+11*h2(i,j,9005),s=r+(enK===1?13+22*h2(i,j,9006)*l:9+19*h2(i,j,9006)*l);
      if(cerDepth(X/1000,Y/1000,o)*1000>s+34&&pvFind(X,Y)>s+8){a.r=r;a.s=s}
    }
  }
  enR=a.r;enS=a.s
}
function enOut(x,y,o){enVessel(x,y,o);return enS?enF-enS:1e3} // µm outside the perivascular space
// ---- cells ----
// A neuron after ischemic or viral injury: a shrunken, evenly eosinophilic
// body with a dark nucleus, or a swollen nucleus filled by an inclusion.
function enNeuron(a,px,E,sick){
  const r=a.r*(sick?1.02:0.83),u=(vDy*a.x-vDx*a.y)/r,v=(vDx*a.x+vDy*a.y)/r,
    q=1-hyp(u/((a.pyr?0.70:0.82)*(1-(a.pyr?0.33:0.08)*mx(-1,mn(1.2,v)))),v*0.80),
    c=aa(q*r+0.6*speck(gX/5,gY/5),px+0.4)*sstep(0,2,a.reach-vF),halo=sick?0:aa(q*r+2.4,px+0.6);
  cxE=mix(E,0.10,0.75*halo);cxH=0;
  if(c<=0)return;
  gLab=sick?'Neuron with viral inclusion':'Eosinophilic neuron';
  cxE=mix(cxE,sick?0.52:1.02,c);cxH=(sick?0.17:0.10)*c;
  const n=sick?mn(5.6,0.62*a.r+0.9):mn(2.7,0.40*r),x=r*u-0.12*n,y=r*v+0.1*n;
  if(sick)hvInclusion(x,y,n,a.tint,px,c);
  else{
    const m=aa(n*(1-hyp(x/(0.8*n),y/n)),px+0.2)*c;
    cxE=mix(cxE,0.72,m);cxH=mix(cxH,1.42,m)
  }
  if(sick&&stainMode==='hsv')oMarker=mx(oMarker,0.78*c)
}
// ---- drawing ----
// Patches of hemorrhage with a feathered outline that favors no direction.
function enBleed(x,y){
  const u=0.8*x-0.6*y,v=0.6*x+0.8*y,p=80*vnoise(x/140,y/140,9007),q=80*vnoise(x/140+31,y/140,9007);
  return sstep(0.50,0.68,0.44*vnoise((u+p)/410,(v+q)/370,9008)+0.30*vnoise((x+q)/190,(y+p)/210,9009)+0.18*vnoise(v/72,u/80,9010)+0.08*vnoise(x/21,y/23,9010))
}
// The red cells of a patch. Each asks how much blood lies at its own center,
// so none is cut where the patch thins out. The answer is kept for the other
// samples of the cell: b is the share of hemorrhage, on says it is there.
let enCells=null;
function enCell(i,j,o){
  if(!enCells)enCells=Array.from({length:1024},()=>({i:1e9,j:0,k:0,o:null,x:0,y:0,b:0,on:false,h:0}));
  const a=enCells[(i&31)|(j&31)<<5];
  if(a.i!==i||a.j!==j||a.k!==enK||a.o!==o){
    const h=hi(i,j,9013),X=(i+0.5+((h&65535)/65536-0.5)*0.8)*7.6,Y=(j+0.5+((h>>>16)/65536-0.5)*0.8)*7.6,l=enAt(X,Y,o);
    a.i=i;a.j=j;a.k=enK;a.o=o;a.x=X;a.y=Y;a.b=l&&l*enBleed(X,Y);
    a.on=h2(i,j,9014)<0.9*a.b&&cerDepth(X/1000,Y/1000,o)>0.0162;   // (whole beneath the pia)
    a.h=hi(i,j,9015)
  }
  return a
}
function enRed(x,y,px,o){
  const I=floor(x/7.6),J=floor(y/7.6),lim=3.97+0.5*px+0.5,u=x/7.6-I,v=y/7.6-J,q=lim/7.6-0.1; // a center keeps a tenth of the pitch from its square
  let m=0;
  for(let j=v<q?-1:0;j<=(1-v<q?1:0);j++)for(let i=u<q?-1:0;i<=(1-u<q?1:0);i++){
    const a=enCell(I+i,J+j,o);
    if(!a.on)continue;
    const dx=x-a.x,dy=y-a.y;
    if(dx*dx+dy*dy<lim*lim)m=mx(m,redFree(dx,dy,px,3.45,a.h))
  }
  return m
}
// The arterioles and venules of the normal cortex stay as they are, over the injured tissue. (Where there is no injury cerebrum draws them.)
function enCortex(x,y,px,dc,o){
  const g=px<PVX?pvFind(x,y):1e9;
  if(g>PVR+px)return enCortexT(x,y,px,dc,o);
  const n=pvN,t=pvT,u=pvU,e=oE,h=oH,r=oR;
  oE=oH=oR=0;
  if(enCortexT(x,y,px,dc,o)===false){oE=e;oH=h;oR=r;return false}
  pvDraw(x,y,px,g,n,t,u);oE+=e;oH+=h;oR+=r;return true
}
function enCortexT(x,y,px,dc,o){
  const load=enLoad(x/1000,y/1000,dc);
  if(!load)return false;
  const dp=dc*1000,kind=enK,name=kind===1?NGL:HVL;
  cxO=o;cxReg(o,x/1000,y/1000);
  const ly=cxLay(dp),occ=cxOc,L=dp>200?gmLoad(occ,cxS0,cxS1,1):0,
    fine=det(px,3,14),bleed=px<5?enCell(floor(x/7.6),floor(y/7.6),o).b:load*enBleed(x,y),
    swell=sstep(0.12,0.8,load);
  gLab=load>0.35?name+(bleed>0.45?'hemorrhagic cortex':kind===1?'necrotic cortex':'inflamed cortex'):CXN[ly];
  // Mean tone from far off, native and injured.
  const eF=mix(GME+1.2e-4*L,0.24,swell),hF=mix(GMH+(cxS0<5?3.9e-4:2.4e-4)*L,kind===1?0.024:0.040,swell);
  if(px>=14){
    oE+=eF+(px<390?0.067*lowGrain(x,y):0)+0.06*bleed;oH+=hF;oR+=0.18*bleed;return true
  }
  enVessel(x,y,o);
  const vx=enDx,vy=enDy,vf=enF,vr=enR,vs=enS,vi=enI,vj=enJ;
  if(vs&&vf<vs+1.5&&px<9){
    if(vf<vr){
      const w=det(px,2,9);
      if(w>0.5)gLab='Small vessel';
      vesselRing(x,y,px,vx,vy,vf,vr,1.9,vi+13*vj);return true
    }
    // The space has an uneven outline, inside the limit kept for it.
    const rag=vf-vs+3.4*vnoise(x/13,y/13,9012);
    if(rag<0){
      gLab=name+'perivascular space';oE+=0.10+0.09*sstep(-7,0,rag)+0.06*secDetail*speck(x/6,y/6);
      if(kind===1)ngPerivascular(x,y,px,vx,vy,vf,vr,vs-3.4);else hvCuff(x,y,px,vx,vy,vf,vr,vs-3.4);
      return true
    }
  }
  // Swollen neuropil with small vacuoles.
  let E=0.34*(1+0.16*(vnoise(x/2.6,y/2.6,119)-0.5)*det(px,0.6,3)),H=0,R=0;
  if(swell){
    E*=1-swell*(0.22+0.16*(vnoise(x/31,y/27,9010)-0.5));
    if(px<6){
      const X=x+2.4*speck(y/11,x/11),Y=y+2.4*speck(x/11+40,y/11);
      voro(X,Y,7.4,0.9,9011);
      // Each vacuole is present whole or not at all. Measure only one that is.
      const z=h2(vI,vJ,9012);
      if(z<0.52*swell&&z<0.52*swell*sstep(0.25,0.7,vnoise((X-vDx)/9,(Y-vDy)/8,9009)*0.4+vnoise((X-vDx)/31,(Y-vDy)/27,9010)*0.6)){
        voroB(X,Y,7.4,0.9,9011,1.5);
        E=mix(E,0.055,sstep(-0.1,1.0,vBS)*det(px,1.2,6))
      }
    }
  }
  if(bleed>0&&px<14||load>0.02&&px<5){
    // Red cells spread between the fibers of the neuropil.
    const m=px<5?enRed(x,y,px,o):0.42*bleed,k=det(px,2,8);
    R=0.92*mix(0.36*bleed,m,k);E=mix(E,0.12,mix(0.36*bleed,m,k))
  }
  if(dp>200){
    voro(x,y,46,0.9,113);
    const a=cxSite(vI,vJ),i=vI,j=vJ;
    if(a.reach&&vF<a.reach+3){
      const X=x-vDx,Y=y-vDy,dx=vDx,dy=vDy,f=vF,l=enAt(X,Y,o),z=h2(i,j,9014),gone=(kind===1?0.42:0.34)*l;
      if(z>=gone&&(l<0.12||enOut(X,Y,o)>a.reach)){
        vDx=dx;vDy=dy;vF=f;vI=i;vJ=j;cxE=E;cxH=0;
        const t=(z-gone)/(1-gone);
        if(t<(kind===2?0.40*sstep(0.12,0.85,l):0)&&a.r>5)enNeuron(a,px,E,1);
        else if(t<0.92*sstep(0.12,0.6,l))enNeuron(a,px,E,0);
        else if(f<a.reach)cxSoma(a,px,E,false);
        if(cxH>0||cxE!==E){E=cxE;H=cxH;if(H>0.06)R=0}
      }
    }
  }
  voro(x,y,24,0.9,116);
  const g=h2(vI,vJ,120);
  if(g<0.3){
    const rr=2.2+2.1*g,dx=vDx,dy=vDy;
    if(vF<rr+px*0.5&&cxClear(x-dx,y-dy,rr)&&enFree(x-dx,y-dy,rr,load,o)){
      H=mx(H,nucl(dx,dy,rr,rr*0.92,1,0,px,2,0.15));R*=1-c01(nM)
    }
  }
  if(px<6){
    voro(x,y,130,0.9,121);
    if(h2(vI,vJ,122)<0.4&&vF<5){
      const dx=vDx,dy=vDy,f=vF,i=vI,j=vJ;
      if(cxClear(x-dx,y-dy,5)&&enFree(x-dx,y-dy,5,load,o)){
        gLab='Capillary';R=0;
        if(f>3.4){E=0.5;H=0.4}else{E=0.05;H=0;if(h2(i,j,143)<0.5)oR+=1.2*redFree(dx,dy,px,2.9,hi(i,j,144))}
      }
    }
  }
  const w=fine;
  oE+=mix(eF+0.06*bleed,E,w);oH+=mix(hF,H,w)-(1-w)*w*hF;oR+=mix(0.18*bleed,R,w);
  if(kind===1)ngParenchyma(x,y,px,load,o);else hvParenchyma(x,y,px,load,o);
  return true
}
// Is a small native cell clear of the vessels and of what the lesion adds?
function enFree(x,y,r,load,o){
  if(load<0.1)return true;
  if(enOut(x,y,o)<r+0.5)return false;
  return enK===1?ngClear(x,y,r,o):hvClear(x,y,r,o)
}
