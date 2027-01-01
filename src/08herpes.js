// Herpes simplex virus in two organs of the coronal section. Punched-out
// ulcers in the lower esophagus keep infected squamous cells at their
// edges. In the temporal lobe the cortex is inflamed, necrotic and
// hemorrhagic, much more on the left side of the body than on the right.
const HVL='Herpes encephalitis · ',HVE='Herpes esophagitis · ';
// An infected nucleus. q: µm inside its border, n: its radius. The
// chromatin is pushed against the membrane. The rest is an even, glassy
// field, or a dense inclusion in a clear zone (Cowdry type A).
let hvNE=0,hvNH=0,hvNC=0;
function hvNucleus(q,n,cowdry,px){
  hvNC=aa(q,px+0.15);
  if(hvNC<=0)return;
  const k=det(px,0.5,2),rim=line(abs(q-0.36),0.36+0.08*speck(gX/2,gY/2)*secDetail,px+0.1);
  if(cowdry){
    const c=aa(q-0.40*n+0.25*speck(gX/2,gY/2)*secDetail,px+0.15);
    hvNE=mix(0.10,0.98,c);hvNH=mix(0.05,0.36,c)
  }else{
    hvNE=0.27;hvNH=0.40+0.05*k*speck(gX/3,gY/3)
  }
  hvNH=mix(hvNH,1.30,rim*mix(0.75,1,k));hvNE=mix(hvNE,0.25,rim)
}
// The same nucleus in a neuron, added to the soma drawn by enNeuron.
function hvInclusion(x,y,n,tint,px,c){
  hvNucleus(n-hyp(x,y*1.06),n,tint>0.34,px);
  const m=hvNC*c;
  cxE=mix(cxE,hvNE,m);cxH=mix(cxH,hvNH,m);
  if(stainMode==='hsv')oMarker=mx(oMarker,1.05*m)
}
// ---- temporal cortex ----
function hvCerebrum(x,y,px,d,o){
  const X=x/1000,Y=y/1000,A=abs(X);
  if(A<9||A>45||Y<96||Y>121)return false;
  const dc=cerDepth(X,Y,o);
  if(dc<0||dc>2.35)return false;
  if(dc<0.017&&piaSheet(x,y,px,dc*1000,12,0,1,1,o))return true;
  enK=2;
  return enCortex(x,y,px,dc,o)
}
// Small lymphocytes cuff the vessels in one or several layers.
function hvCuff(x,y,px,vx,vy,vf,vr,vs){
  const w=det(px,1.6,6.5);
  oH+=(1-w)*0.50;oE+=(1-w)*0.05;
  if(!w)return;
  voro(x,y,6.9,0.5,9070);
  const i=vI,j=vJ,dx=vDx,dy=vDy,q=hyp(vx-dx,vy-dy),r=mn(mn(q-vr,vs-q)-0.2,mn(2.35+0.45*h2(i,j,9071),cellInr(i,j,6.9,0.5,9070)));
  if(r>1.7&&h2(i,j,9072)<0.88){
    oH+=w*nucl(dx,dy,r,r*0.93,1,0,px,2.45,0.12);
    if(nM>0.5)gLab='Lymphocyte'
  }
}
// Microglia: rod-shaped nuclei through the neuropil, and nodules of them.
let hnR=0,hnF=0;
const hvS=Array.from({length:64},()=>({i:1e9,j:0,r:0,o:null}));
function hvNodule(x,y,o){
  voro(x,y,390,0.7,9073);
  const a=hvS[(vI+13*vJ)&63];hnF=vF;
  if(a.i!==vI||a.j!==vJ||a.o!==o){
    const i=vI,j=vJ,h=hi(i,j,9073),X=(i+0.5+((h&65535)/65536-0.5)*0.7)*390,Y=(j+0.5+((h>>>16)/65536-0.5)*0.7)*390,
      l=enAt(X,Y,o),R=30+17*h2(i,j,9074);
    a.i=i;a.j=j;a.o=o;a.r=l>0.3&&h2(i,j,9075)<0.66&&enOut(X,Y,o)>R+8&&cerDepth(X/1000,Y/1000,o)*1000>R+90?R:0
  }
  return hnR=a.r
}
function hvClear(x,y,r,o){return !hvNodule(x,y,o)||hnF>hnR+r}
function hvParenchyma(x,y,px,load,o){
  const w=det(px,1.8,7),R=hvNodule(x,y,o),f=hnF;
  if(R&&f<R+6){
    if(f<R&&px>1)oH+=(1-w)*0.26;
    if(w>0.5&&f<R-5&&!gLab.includes('euron'))gLab=HVL+'microglial nodule'
  }
  if(stainMode==='hsv')oMarker=mx(oMarker,(px<14?0.10*vnoise(x/40,y/40,9076):0)+0.25*load*(1-det(px,3,14)));
  if(!w)return;
  voro(x,y,9.2,0.72,9077);
  const i=vI,j=vJ,dx=vDx,dy=vDy,F=vF;
  if(F>6.4)return;
  const X=x-dx,Y=y-dy,in1=R&&hvNodule(X,Y,o)&&hnF<R-3,z=h2(i,j,9078);
  if(z>(in1?0.74:0.10*load))return;
  const fit=cellInr(i,j,9.2,0.72,9077),a=TAU*h2(i,j,9079),lng=mn(in1?3.6:4.9,fit+1.2),nar=mn(in1?1.75:1.25,fit-0.4);
  if(nar<0.8||!cxClear(X,Y,lng)||enOut(X,Y,o)<lng+0.5||cerDepth(X/1000,Y/1000,o)*1000<12.2+lng)return;
  const n=nucl(dx,dy,lng,nar,cos(a),sin(a),px,2.0,0.2);
  oH=mix(oH,mx(oH,n),w);oR*=1-c01(nM)*w;
  if(nM>0.5)gLab=in1?HVL+'microglial nodule':'Microglia'
}
// Lymphocytes in the leptomeninges close to the injured cortex.
function hvMenLoad(X,Y,g){return sstep(1,0.6,hyp((abs(X)-27)/16,(Y-109)/10))*(X<0?0.4:1)*sstep(340,150,g)}   // how inflamed, g um off the brain
function hvMeninges(x,y,px){
  const X=x/1000,Y=y/1000,A=abs(X);
  if(A<11||A>43||Y<98||Y>119)return false;
  const g=sdf(S.cortex.pia,X,Y)*1000;
  if(g<0||g>340)return false;
  const load=hvMenLoad(X,Y,g);
  if(!load)return false;
  csfVessels(x,y,px);
  if(px<40&&lmFind(x,y)<0)return true;   // (inside a vessel)
  oE+=0.05*load;
  const w=det(px,1.6,6.5),m=0.30*vnoise(x/85,y/60,9080);
  oH+=(1-w)*load*m*0.85;
  if(load>0.4)gLab=HVL+'inflamed leptomeninges';
  if(!w)return true;
  voro(x,y,8.4,0.7,9081);
  const i=vI,j=vJ,dx=vDx,dy=vDy,G=sdf(S.cortex.pia,(x-dx)/1000,(y-dy)/1000)*1000;
  if(G>4&&lmFind(x-dx,y-dy)>3&&h2(i,j,9082)<hvMenLoad((x-dx)/1000,(y-dy)/1000,G)*(0.12+0.95*vnoise((x-dx)/85,(y-dy)/60,9080)*sstep(0.35,0.7,vnoise((x-dx)/85,(y-dy)/60,9080)))){
    const r=mn(2.3+0.45*h2(i,j,9083),cellInr(i,j,8.4,0.7,9081));
    if(r>1.7){oH+=w*nucl(dx,dy,r,r*0.93,1,0,px,2.4,0.12);if(nM>0.5)gLab='Lymphocyte'}
  }
  return true
}
// ---- esophagus ----
// t runs along the lining, g down from the surface. Each ulcer has a
// center and a half-width along t. hvA is µm inside the nearest one.
const hvU=[[363200,430],[357300,1050],[351700,560],[386600,720],[393300,1180]];
let hvA=-1e9,hvC=0,hvW=0;
function hvUlcer(t){
  hvA=-1e9;
  for(const u of hvU){const a=u[1]-abs(t-u[0]);if(a>hvA){hvA=a;hvC=u[0];hvW=u[1]}}
  return hvA
}
// Undermined, slightly ragged margin of the squamous epithelium.
function hvEdge(t,v){return hvUlcer(t)+22*(vnoise(v/47,hvC,9084)-0.5)+16*(vnoise(v/15,hvC+t/40,9085)-0.5)+9*sin(v/90+hvC)}
function hvJ0(t){return (330+(sqE?esoWave(t):sqWave(t)))*esoK}
// The floor lies in the lamina propria, where the papillae have gone.
// Fibrin and pus cover it, thickest away from the margin.
function hvFloor(t){return 318+58*(vnoise(t/310,2,9086)-0.5)+17*(vnoise(t/63,4,9086)-0.5)}
function hvTop(t){return hvFloor(t)-20-(62+140*vnoise(t/190,5,9086))*sstep(-20,260,hvUlcer(t))-15*vnoise(t/29,6,9086)}
// The same shapes for the far view: 0 no change, 1 lumen, 2 exudate, 3 the
// ulcer bed. The tones are the mean light of the fine drawing.
let hvBE=0,hvBH=0;
function hvBand(t,g){
  const a=hvUlcer(t);
  if(a<0||g<0)return 0;
  if(g<hvTop(t))return 1;
  const f=g-hvFloor(t);
  if(f<0){hvBH=0.20;hvBE=0.315;return 2}
  const l=hvLoad(t,g);
  hvBH=0.09+0.16*l;hvBE=0.315;return 3
}
// The base of the epithelium runs on a slope beside every papilla, so what must keep clear of it asks in all directions, once for each cell: a multinucleated
// cell in the epithelium above it, a cell or a capillary in the stroma below it.
function hvAbove(T,G){let m=1e9;for(let a=-32;a<=32;a+=4)m=mn(m,hyp(a,mx(0,hvJ0(T+a)-G)));return m}
function hvBelow(T,G){let m=1e9;for(let a=-10;a<=10;a+=2.5)m=mn(m,hyp(a,mx(0,G-hvLid(T+a))));return m}
function hvBelowFar(T,G){let m=1e9;for(let a=-28;a<=28;a+=4)m=mn(m,hyp(a,mx(0,G-hvLid(T+a))));return m}
// The multinucleated cells. They stay near the margin, or are shed.
let hmR=0;
function hvGiantAt(t,g){
  voro(t,g,43,0.5,9087);
  const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF,T=t-dx,G=g-dy,J=hvJ0(T),a=hvEdge(T,G),R=mn(13+8*h2(i,j,9088),cellInr(i,j,43,0.5,9087)-1);
  hmR=0;vI=i;vJ=j;vDx=dx;vDy=dy;vF=f;
  const z=h2(i,j,9089);
  if(a<0){
    if(a< -R*0.6&&a> -430&&G>R+16&&G<J-R-10&&z<0.86*exp((a+R)/135)&&unitOnce(i,j,9107,T,G,hvAbove)>R+11)hmR=R
  }else if(G>hvTop(T)+R*0.8&&G<hvFloor(T)-R*0.7&&z<0.34&&a>R)hmR=0.86*R;
  return hmR
}
// Would a cell of radius r, with its middle here, reach under one of them?
function hvUnder(t,g,r){return hvGiantAt(t,g)>0&&vF<hmR+r}
function hvGiant(px,w){
  const i=vI,j=vJ,R=hmR,dx=vDx,dy=vDy,n=3+floor(5.4*h2(i,j,9090)),z=TAU*h2(i,j,9091),
    d=R-hyp(dx*(0.94+0.12*h2(i,j,9092)),dy)+1.7*speck(gX/9,gY/9)*secDetail,c=aa(d,px+0.4)*w;
  if(c<=0)return false;
  let e=0.56+0.05*speck(gX/3,gY/3)*secDetail,h=0.12;
  h+=0.22*line(abs(d-0.4),0.4,px)*det(px,0.8,3);
  // The nuclei press against one another and flatten where they meet.
  let q1=-1e9,q2=-1e9;const r=mn(5.9,1.12*(R-1.2)/sqrt(n));
  for(let k=0;k<n;k++){
    const p=(R-r-1.1)*sqrt((k+0.12)/(n-0.6+0.12)),t=z+k*2.4,s=r*(0.9+0.2*h2(i+k,j,9093)),
      q=s-hyp(dx-mn(p,R-s-0.8)*cos(t),dy-mn(p,R-s-0.8)*sin(t));
    if(q>q1){q2=q1;q1=q}else if(q>q2)q2=q
  }
  const q=mn(q1,(q1-q2)*0.5-0.22);
  hvNucleus(q,r,h2(i,j,9094)<0.24,px);
  e=mix(e,hvNE,hvNC);h=mix(h,hvNH,hvNC);
  oE=mix(oE,e,c);oH=mix(oH,h,c);
  if(stainMode==='hsv')oMarker=mix(oMarker,mix(0.74,1.08,hvNC),c);
  if(c>0.5)gLab='Multinucleated infected cell';
  return c>=1
}
// A cell of the epithelium with its middle at T, and at V in the stretched depth of squamous(): how far it lies inside the edge of an ulcer (hvEdge),
// the size of its nucleus if it is infected, otherwise 0, and whether a multinucleated cell hides its nucleus (sqU, sqV, hvNR: see sqNucleus).
let hvNR=0;
function hvCellEdge(T,V){return hvEdge(T,sqDepth(V,hvJ0(T)))}
function hvSwollen(T,V,i,k){
  const J=hvJ0(T),G=sqDepth(V,J);
  return G>0.12*J&&h2(i,k,9096)<0.56*exp((mn(-1,hvEdge(T,G))+18)/120)&&cellInr(i,k,12.5,0.85,392)>3.5?3.9+0.9*h2(i,k,9097):0
}
function hvBare(T,V){return hvUnder(T+sqU,sqDepth(V+sqV,hvJ0(T+sqU)),hvNR+0.4)?1:0}
function hvEsophagus(t,g,px,x,y,tm){
  const a0=hvUlcer(t);
  if(a0< -720)return false;
  if(g<0){gLab='Lumen';return true}
  const j=hvJ0(t),near=exp(mn(0,a0)/150);
  if(g>tm-70)return false;
  // ----- epithelium -----
  if(g<j&&a0<60){
    // A multinucleated cell on the margin stays whole.
    const whole=px<9&&a0> -30&&hvGiantAt(t,g)&&vF<hmR+1&&hvEdge(t-vDx,g-vDy)<0;
    esoAt(t);   // (the basal row follows the papillae: see esoFoot)
    const isle=ewO&&hvUlcer(ewR[ewI+4])< -90,foot=esoFoot(t,j-g,true),T0=efT;
    if(isle&&foot>=9&&esoIsland(t,g,px))return true;
    if(foot<9){
      const T=T0;
      if(hvEdge(T,hvJ0(T)-4)<0){squamous(t,g,px);return true}
    }else{
      const f=g/j,fl=1+2.2*(1-f)*(1-f),v=g+2.2*j*(1-(1-f)*(1-f)*(1-f))/3;
      voroB(t,v,12.5,0.85,392);
      // Every point of a cell gets the same answers, found once at its middle (T,V).
      const i=vI,k=vJ,dx=vDx,dy=vDy,b=vB,T=t-dx,V=v-dy,fine=px<9,a=whole?-1:fine?unitOnce(i,k,9083,T,V,hvCellEdge):hvEdge(T,g-dy/fl);
      if(a<0){
        // Cells swell and part from one another beside the ulcer.
        const w=det(px,2,7),gap=0.45+1.5*exp(a/60)*h2(i,k,9095),sick=a> -420?unitOnce(i,k,9096,T,V,hvSwollen):0,r=sick||3;
        if(px<2.5){sqNucleus(t,j-g,r,sick?r:2.5);if(isle&&sqS)esoClear(T,V)}else{sqU=sqV=0;sqS=1}
        const nx=dx-sqU,ny=dy-sqV,nr=hvNR=sqS*r,
          bare=!nr||fine&&a> -470&&hyp(nx,ny)<(sick?16:4)+px&&unitOnce(i,k,px<2.5?9090:9091,T,V,hvBare)>0;
        gLab='Stratified squamous epithelium';
        oE+=mix(0.62,0.3,sstep(0.75,0.3,f))-(0.2+0.18*exp(a/60))*line(b,gap,px)*w-SQE*(1-w);
        if(bare)oH+=0.08+(1-w)*SQH;
        else if(sick&&w){
          const B=nr/sqrt(fl);
          hvNucleus((1-hyp(nx/nr,ny/fl/B))*B,B,h2(i,k,9098)<0.36,px);
          oH+=0.08+mix(SQH,hvNH*hvNC,w);oE=mix(oE,hvNE,hvNC*w);
          if(stainMode==='hsv')oMarker=mx(oMarker,w*mix(0.72*aa(b-0.3,px),1.05,hvNC));
          if(hvNC>0.5)gLab='Infected squamous cell'
        }else oH+=0.08+mix(SQH,nucl(nx,ny/fl,nr,2.5*sqS/sqrt(fl),1,0,px,1.7,0.5),w);
        if(stainMode==='hsv')oMarker=mx(oMarker,(1-w)*0.52*near);
        if(near>0.2&&gLab==='Stratified squamous epithelium')gLab=HVE+'ulcer margin';
        if(px<9&&hvGiantAt(t,g)&&vF<hmR+3)hvGiant(px,det(px,2.6,9));
        return true
      }
    }
  }
  // ----- the defect: fibrin, neutrophils and shed cells -----
  const bed=a0> -60;
  if(bed&&g<mx(j,hvFloor(t))+22){
    voro(t,g,10.8,0.55,8715);
    const T=t-vDx,G=g-vDy;
    if(hvUlcer(T)<0?G<hvJ0(T)-8:G<hvFloor(T)){   // (under the epithelium beside it the stroma of a papilla may reach higher than the floor)
      if(G<hvTop(T)){gLab='Lumen';return true}
      ibdSlough(t,g,px,px<9&&hvUnder(T,G,4.2));
      if(stainMode==='hsv')oMarker=mx(oMarker,0.05);
      if(px<9&&hvGiantAt(t,g)&&vF<hmR+3)hvGiant(px,det(px,2.6,9));
      return true
    }
  }
  // ----- lamina propria -----
  // Its own cells stand where the new ones leave them whole.
  if(px<CELL_PX)cellEdge=true;
  gLab='Lamina propria';lamina(x,y,px);
  hvInfiltrate(t,g,px,x,y,tm,a0);
  return true
}
// Extra cells and dilated capillaries over the native lamina propria. They
// thin out to nothing with distance from the ulcer.
function hvLoad(t,g){return sstep(-700,-60,hvUlcer(t))*(1-0.62*sstep(400,760,g))}
// The upper limit of the lamina propria at a cell of the infiltrate.
// A last ridge of epithelium can hang below the floor at the margin.
function hvLid(t){
  const a=hvUlcer(t);
  if(a<0)return hvJ0(t);
  const j=a<60?hvJ0(t):0;
  return mx(hvFloor(t),j&&hvEdge(t,j-9)<11?j:0)
}
function hvInfiltrate(t,g,px,x,y,tm,a0){
  const load=hvLoad(t,g),w=det(px,1.5,6.5);
  if(!load)return;
  if(a0>0&&g<650)gLab=HVE+'ulcer base';else if(load>0.4)gLab=HVE+'inflamed lamina propria';
  oH+=(1-w)*0.185*load;oR+=(1-w)*0.03*load;
  if(!w)return;
  voro(t,g,83,0.7,9099);
  const vx=vDx,vy=vDy,vf=vF,vr=h2(vI,vJ,9100)<0.72*hvLoad(t-vx,g-vy)?5+6*h2(vI,vJ,9101):0,vk=vI+17*vJ,G=g-vy;
  let R=0;
  if(vr&&G<tm-70-vr-6&&unitOnce(vI,vJ,9108,t-vx,G,hvBelowFar)>vr+13){
    R=vr;
    if(vf<vr){
      const e=oE,h=oH;oE=oH=0;vesselRing(x,y,px,vx,vy,vf,vr,1.9,vk);
      oE=mix(e,oE,w);oH=mix(h,oH,w);oR*=w;gLab='Capillary';cellSeen=false;return
    }
  }
  voro(0.8*t-0.6*g,0.6*t+0.8*g,9.6,0.66,9102);
  const i=vI,k=vJ,f=vF,dx=0.8*vDx+0.6*vDy,dy=0.8*vDy-0.6*vDx,T=t-dx,g1=g-dy,z=h2(i,k,9103),p=0.74*hvLoad(T,g1);
  if(z>p||f>6||g1>tm-77||R&&hyp(vx-dx,vy-dy)<R+5||unitOnce(i,k,9109,T,g1,hvBelow)<5.6)return;
  const s=z/p,fit=cellInr(i,k,9.6,0.66,9102),h=oH,e=oE;
  if(s<0.36&&fit>3.2){
    const q=6.3/mn(4.7,fit),m=leuko(q*dx,q*dy,q*f,q*px,0.59*h2(i,k,9104));
    oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);if(m>0.5){gLab='Neutrophil';cellSeen=false}
  }else if(s<0.80){
    const r=mn(2.3+0.45*h2(i,k,9105),fit);
    oH=mix(h,mx(h,nucl(dx,dy,r,r*0.94,1,0,px,2.4,0.14)),w);if(nM>0.5)gLab='Lymphocyte'
  }else{
    const c=TAU*h2(i,k,9106);
    oH=mix(h,mx(h,nucl(dx,dy,mn(4.6,fit+0.1),1.6,cos(c),sin(c),px,1.7,0.3)),w)
  }
}
