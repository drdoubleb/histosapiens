// Lewy body disease. Parkinson disease (lbMode 1) empties the pars compacta and the locus coeruleus and leaves the neocortex alone in this example.
// Dementia with Lewy bodies (lbMode 2) also has Lewy bodies in the small pyramids of the deep cortical layers and neurites in CA2 and CA3. Both use
// the neurons of the normal slide: each site decides once whether its neuron is lost, leaves its pigment behind or holds an inclusion.
let lbMode=0;
const LBL=['','Parkinson · ','Lewy body dementia · '],LBV='Dorsal motor nucleus of the vagus';
function lewySelect(){lbMode=pathOn('parkinson')?1:pathOn('dlb')?2:0}
// ---- pigmented nuclei ----
// The share of the pigmented neurons that is gone. The ventrolateral part of the nigra suffers most.
function lewyLoss(x,y,place){
  if(place===3)return lbMode===1?0.66:0.56;
  const f=gPl===2?sstep(4.5,12.5,abs(x/1000-S.nigT.cx)):gPl===0?sstep(100.6,105.6,y/1000):sstep(93,103,y/1000);
  return lbMode===1?mix(0.60,0.90,f):mix(0.36,0.68,f)
}
function lewyFate(n){
  const A=SN,z=h2(A[n],A[n+1],8760),lost=lewyLoss(A[n+4],A[n+5],A[n+3]===2?3:2);
  if(z<lost)return z<0.78*lost?1:2;
  return (z-lost)/(1-lost)<0.19&&A[n+7]>9.5?3:0
}
function lewySize(n){const A=SN;return mn(0.56*A[n+7],4.1+3.4*h2(A[n],A[n+1],8761))}
// The classic inclusion: a dense, faintly layered pink core in a pale halo. (u,v): um from its middle, r: radius of the core, c: how much of the
// pixel its cell covers.
function lewyInclusion(x,y,px,u,v,r,c){
  const f=hyp(u,v)+0.35*secDetail*speck(x/2.7,y/2.7),halo=sstep(r+2.9,r+0.9,f)*c,k=aa(r-f,px+0.35)*c;
  if(halo<=0)return;
  oE=mix(oE,0.17,halo);oH=mix(oH,0.055,halo);oY*=1-halo;oK*=1-halo;
  const lay=det(px,0.5,1.6)*0.05*cos(f*2.6),q=f/r;
  oE=mix(oE,0.84+lay-0.10*q*q,k);oH=mix(oH,0.15-0.05*q,k);
  // Antibodies to α-synuclein take the rim more than the core.
  if(stainMode==='asyn')oMarker=mx(oMarker,mx(k*(0.46+0.54*sstep(0.45,0.85,q)),halo*0.62*sstep(r+1.7,r-0.2,f)));
  if(halo>0.5)gLab='Lewy body'
}
// Pigment left behind by a lost neuron: loose grains, or clumps in a macrophage.
function lewyDebris(x,y,px,w,n,dx,dy){
  const A=SN,i=A[n],j=A[n+1],cell=h2(i,j,8762)<0.62,R=cell?6.6+1.8*h2(i,j,8763):11,f=hyp(dx,dy);
  if(f>R+2)return false;
  let m=0,b=0;
  for(let k=0;k<(cell?6:8);k++){
    const h=hi(i*8+k,j,8764),a=TAU*(h&255)/256,q=R*(cell?0.25+0.48*((h>>>8)&255)/255:sqrt(((h>>>8)&255)/255)),r=(cell?1.7:0.9)+1.3*((h>>>16)&255)/255;
    m=mx(m,aa(r-hyp(dx-q*cos(a),dy-q*sin(a))+0.3*secDetail*speck(x/1.3,y/1.3),px+0.1))
  }
  if(cell){
    b=aa(R-f+0.6*secDetail*speck(x/4,y/4),px+0.2)*w;
    oE=mix(oE,0.30,b);oH=mix(oH,0.05,b);
    const a=TAU*h2(i,j,8765),q=nucl(dx-0.58*R*cos(a),dy-0.58*R*sin(a),3.3,2.4,-sin(a),cos(a),px,2.0,0.3);
    if(q>0){oH=mx(oH,q*w);m*=1-nM}
  }
  if(m>0){const k=m*w;oY=mix(oY,immuneStain?2.4:1.55,k);oK=mix(oK,immuneStain?0.53:0.62,k);oMarker*=1-k;oE=mix(oE,0.35,k);oH*=1-0.6*k}
  if(m*w>0.5||b>0.5)gLab=LBL[lbMode]+(cell?'pigment-laden macrophage':'extraneuronal neuromelanin');
  return m*w>0.02||b>0
}
// Reactive glia in the emptied nucleus: pale oval nuclei of astrocytes and the rods of microglia.
function lewyGliosis(x,y,px,lost,place){
  const near=(place===3?1:place-1)*lost;
  if(place>1.5)gLab=LBL[lbMode]+'neuronal loss in the '+(place===3?'locus coeruleus':'pars compacta');
  oE+=0.03*near;
  const w=det(px,1.6,6.5);oH+=0.030*near*(1-w);
  if(!w)return;
  voro(x,y,21,0.86,8766);
  const i=vI,j=vJ,dx=vDx,dy=vDy,z=h2(i,j,8767);
  if(vF>7||z>0.34*near||!snClear(x-dx,y-dy,4.2))return;
  const rod=z<0.12*near,a=TAU*h2(i,j,8768),n=rod?nucl(dx,dy,5.4,1.35,cos(a),sin(a),px,2.0,0.2):nucl(dx,dy,3.9,3.1,cos(a),sin(a),px,1.35,0.85);
  oH=mx(oH,n*w);if(nM>0.5&&px<2)gLab=rod?'Microglia':'Reactive astrocyte'
}
// ---- neurites ----
// Lewy neurites, seen on α-synuclein alone: fine threads, dots where they are cut across, and a few swollen lengths. load: how many, 0 to 1.
function lewyThreads(x,y,px,load){
  if(load<=0)return;
  const w=det(px,0.9,6.5);
  oMarker=mx(oMarker,0.10*load*(1-w)*(1-0.4*w));
  if(!w)return;
  voro(x,y,17.5,0.74,8770);
  const i=vI,j=vJ,z=h2(i,j,8771);
  if(vF<9.5&&z<0.60*load){
    const a=PI*h2(i,j,8772),k=h2(i,j,8773),q=h2(i,j,8769),u=vDx*cos(a)+vDy*sin(a),v=vDy*cos(a)-vDx*sin(a),fat=k>0.91,dot=k<0.44,
      len=fat?5+3*q:dot?0.7+1.2*k:3.5+5.3*h2(i,j,8774),wd=fat?1.15+0.5*q:dot?0.55+0.9*k:0.26+0.40*k,
      taper=mx(0,1-(u/len)*(u/len)),bead=fat?1+0.16*sin(0.9*u+9*q):dot?1:0.72+0.75*sstep(0.35,1,sin((0.62+0.5*q)*u+9*k)),
      m=aa(wd*bead*taper**(fat?0.45:0.3)-abs(v+0.085*(q-0.5)*u*u+(dot?0:0.40*sin(0.42*u+k*20))),px+0.15)*aa(len-abs(u),px+0.4);
    if(m>0){oMarker=mx(oMarker,0.92*m*w*(1-cxCov)*sstep(1.2,0.2,oH));if(m*w*(1-cxCov)>0.5)gLab='Lewy neurite'}
  }
}
// How heavily each part of the cortex is involved: limbic and temporal cortex and the insula most of all.
function lewyCortexLoad(X,Y){
  if(lbMode!==2||gPl)return 0;
  const A=abs(X);
  return mn(1,0.30+0.70*mx(mx(sstep(18,12,A)*sstep(36,41,Y)*sstep(60,55,Y),sstep(9,5,hyp((A-43.5)/1,(Y-76)/2.1))),sstep(92,97,Y)*sstep(60,40,A)))
}
function lewyCortex(x,y,px,dc){
  dlbPlaque(x,y,px,dc);
  if(stainMode==='asyn')lewyThreads(x,y,px,lewyCortexLoad(x/1000,y/1000)*(0.12+0.46*sstep(0.8,1.8,dc))*sstep(3.05,2.15,dc+0.25*(vnoise(x/260,y/260,8785)-0.5)));   // (a few run on into the white matter)
}
// The dorsal motor nucleus of the vagus, thinning out at its edge.
function lewyVagus(x,y){
  const u=abs(x/1000-21.5)-2.8,v=y/1000-51+5.3;
  return sstep(1.22,0.55,hyp(u,v)/0.85+0.3*(vnoise(x/210,y/210,8786)-0.5))
}
// ---- inclusions in neurons without pigment ----
// Called for each soma as it is drawn. (u,v) lies in units of its radius along its axes, v towards the apical dendrite. The nucleus moves aside.
function lewySoma(a,u,v,px,c){
  if(a.ca)return;
  const X=(gX-vDx)/1000,Y=(gY-vDy)/1000,vagus=gPl===2;
  let p=0;
  if(vagus)p=tvLg===LBV?0.13*lewyVagus(1000*X,1000*Y):0;
  else if(cxL&&lbMode===2&&!gPl){const dq=cerDepth(X,Y,cxO);p=lewyCortexLoad(X,Y)*(dq>1.43?0.050:dq>0.75?0.014:0)}
  const r=a.r;
  if(h2(vI,vJ,8775)>=p||r<6.2||a.betz)return;
  const k=h2(vI,vJ,8776),s=mn(vagus?5:4.5,0.44*r+0.35),side=k<0.5?-1:1,nx=0.10*side,ny=-0.36,x=r*(u+0.05*side),y=r*(v-0.38),f=hyp(x,y*0.96)+0.3*secDetail*speck(gX/2.6,gY/2.6),
    n=mn(a.n,0.46*r),g=hyp(r*(u-nx)*1.0,r*(v-ny)*1.22),m=aa(n-g,px+0.25),b=aa(s-f,px+0.45),h=sstep(s+(vagus?2.2:1.3),s+0.4,f);
  let E=0.55,H=0.16+0.10*k;
  E=mix(E,0.30,m);H=mix(H,0.62+0.5*sstep(0.7,1,g/n)+0.3*speck(gX*0.7,gY*0.7),m);
  const pale=vagus?0.85:0.42;   // (in the cortex the halo is faint or absent)
  E=mix(E,0.24,h*pale);H=mix(H,0.06,h*pale);
  E=mix(E,0.80,b);H=mix(H,0.13,b);
  cxE=mix(cxE,E,c);cxH=mix(cxH,H,c);
  if(stainMode==='asyn')oMarker=mx(oMarker,c*b*(vagus?0.55+0.45*sstep(0.4,0.85,f/s):0.93));
  if(b*c>0.45)gLab=vagus?'Lewy body':'Cortical Lewy body'
}
// ---- hippocampus ----
// Neurites crowd the pyramidal layer of CA2 and CA3, while CA1 and the dentate gyrus have few.
function hippocampusCase(x,y,px,d,o){
  if(isMode===1)return hypoxicHippocampus(x,y,px,d,o);
  cxCov=0;
  if(hippocampus(x,y,px,d,o)===false)return false;
  if(lbMode!==2||stainMode!=='asyn'||gLab==='Alveus'||gLab==='Pia mater'||gLab==='Hippocampal sulcus')return;
  const n=curveBand(o.ca,abs(x)/1000,y/1000),s=cvS/o.ca.L;
  if(n>520)return;
  lewyThreads(x,y,px,sstep(520,170,n)*(0.08+1.45*sstep(0.545,0.60,s)*sstep(0.83,0.74,s)))
}
// ---- amyloid in dementia with Lewy bodies ----
// Many brains also have Aβ plaques, most of them diffuse. Each has a place of its own, clear of the others and of the vessels.
let dpX=0,dpY=0,dpR=0,dpD=false;
function plaqueSpot(x,y,size,seed,occ,least){
  // The deposit whose square holds or borders this point, if one stands within reach. A spot too close to one with a higher number yields.
  const I=floor(x/size-0.5),J=floor(y/size-0.5);
  for(let b=0;b<2;b++)for(let a=0;a<2;a++){
    const i=I+a,j=J+b,h=hi(i,j,seed),X=(i+(h&65535)/65536)*size,Y=(j+(h>>>16)/65536)*size;
    if(abs(x-X)>48||abs(y-Y)>48)continue;
    if(!cellOnce(i,j,seed,X,Y,(u,v)=>{
      if(!occ(u,v,h2(i,j,seed+1)))return false;
      const w=h2(i,j,seed+2);
      for(let q=-1;q<=1;q++)for(let p=-1;p<=1;p++){
        if(!p&&!q)continue;
        const k=hi(i+p,j+q,seed),U=(i+p+(k&65535)/65536)*size,V=(j+q+(k>>>16)/65536)*size;
        if(h2(i+p,j+q,seed+2)>w&&hyp(U-u,V-v)<least&&occ(U,V,h2(i+p,j+q,seed+1)))return false
      }
      return true
    }))continue;
    dpX=X;dpY=Y;dpR=17+20*h2(i,j,seed+3);dpD=h2(i,j,seed+4);
    return true
  }
  return false
}
function dlbSpot(X,Y,z){
  const dc=cerDepth(X/1000,Y/1000,S.cortex)*1000;
  return dc>70&&dc<2300&&z<0.50*(0.35+0.65*lewyCortexLoad(X/1000,Y/1000))*(0.3+1.4*vnoise(X/900,Y/800,8784))&&pvFind(X,Y)>46
}
function dlbPlaque(x,y,px,dc){
  if(lbMode!==2||gPl)return;   // (the cortex is affected in the coronal section, where the case shows it)
  const L=lewyCortexLoad(x/1000,y/1000),far=1-detL(px,20,90);
  if(far&&stainMode==='abeta')oMarker=mx(oMarker,0.045*L*far*sstep(2.7,2.1,dc));
  if(far===1||!plaqueSpot(x,y,215,8780,dlbSpot,88))return;
  adRadius=dpR;adDense=dpD<0.14;
  const l=gLab;
  if(!adDense&&stainMode!=='abeta'&&stainMode)return;
  adPlaque(x,y,x-dpX,y-dpY,px,stainMode==='abeta',false);
  if(gLab!==l)gLab=gLab.replace(adLabel,LBL[2]);
  if(stainMode==='abeta')oMarker*=1-far
}
