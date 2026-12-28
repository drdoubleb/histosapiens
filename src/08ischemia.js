// Brain without enough blood, in the coronal section. After global ischemia (isMode 1) the neurons that need most oxygen die first: CA1, the middle
// layers of the cortex and the Purkinje cells. An infarct in the territory of a branch of the left middle cerebral artery takes everything, and is
// shown after a day (2), after two weeks (3) and after years (4). All start from the neurons, vessels and layers of the normal slide.
let isMode=0;
const ISL=['','Global ischemia · ','Acute infarct · ','Subacute infarct · ','Old infarct · '];
const ISN='Eosinophilic neuron';
function ischemiaSelect(){isMode=pathOn('global-ischemia')?1:pathOn('acute-infarct')?2:pathOn('subacute-infarct')?3:pathOn('old-infarct')?4:0}
// ---- where ----
// um inside the infarct (negative outside): the insula, both opercula and the superior temporal gyrus, down to the extreme capsule.
function infarctIn(x,y){
  const X=x/1000,Y=y/1000;
  if(X<32||Y<44||Y>108)return -9999;
  return (1-hyp((X-62.4)/21.8,(Y-75.2)/20.6))*20600+1700*(vnoise(x/5200,y/4700,8900)-0.5)+760*(vnoise(x/1500,y/1350,8901)-0.5)+230*(vnoise(x/330,y/290,8902)-0.5)
}
// The border zone between the anterior and middle cerebral arteries, high on both hemispheres, 0 to 1.
function borderZone(X,Y){const A=abs(X);return sstep(1,0.45,hyp((A-33)/12.5,(Y-23)/15)+0.25*(vnoise(X/3.1,Y/2.9,8903)-0.5))}
// The share of neurons that die in global ischemia. dq: mm below the pia.
function hypoxicShare(X,Y,dq){
  const z=borderZone(X,Y),mid=sstep(0.42,0.70,dq)*sstep(2.35,1.75,dq);
  return mn(0.96,mix(0.10,0.52,mid)+z*mix(0.18,0.44,mid)+0.22*(vnoise(X/1.9,Y/1.7,8904)-0.5)*mid)
}
// CA1 loses almost all its neurons, CA2 and the dentate granule cells hardly any. s: how far along the band, 0 to 1.
function hypoxicField(s){return mix(mix(0.50,0.94,sstep(0.10,0.21,s)),0.07,sstep(0.565,0.590,s))+0.24*sstep(0.66,0.72,s)+0.14*sstep(0.84,0.90,s)}
// ---- the neuron ----
// Is the neuron now being drawn dead? By its own middle.
function neuronDies(a){
  const X=gX-vDx,Y=gY-vDy,z=h2(vI,vJ,8905);
  if(isMode===1){
    if(gPl)return false;
    if(a.ca){
      if(a.hilar)return z<0.42;
      curveBand(a.ca,abs(X)/1000,Y/1000);
      return z<hypoxicField(cvS/a.ca.L)
    }
    if(cxL)return z<hypoxicShare(X/1000,Y/1000,cerDepth(X/1000,Y/1000,cxO));
    return z<(gOrg==='Putamen'||gOrg==='Caudate nucleus'?0.40:gOrg==='Thalamus'?0.16:0.05)
  }
  return isMode===2&&!gPl&&z<0.97*sstep(-350,500,infarctIn(X,Y))
}
// Shrunken, evenly and brightly eosinophilic, without Nissl substance, its nucleus small, dark and smudged. The space it has drawn away from is
// clear, wide around some cells and missing around others. edge: um inside the outline it had before.
function deadNeuron(a,u,v,px,E,edge,margin){
  const r=a.r,k=a.tint,b=a.cut,z=h2(vI,vJ,8915),t=atan2(v,u),w=sstep(0,0.24,margin),e=edge-(0.03+(0.09+0.11*k)*sstep(1.2,0.75,hyp(u,v)))*r-0.2,
    c=aa(e,px+0.45)*w,gap=mx(c,aa(e+3.3*sstep(0.10,0.85,z)*(0.10+0.90*sstep(-0.8,1.0,cos(t-b*17)+0.35*cos(3*t+k*20))),px+0.6)*w*sstep(0.02,0.35,z));
  cxE=mix(E,0.10,gap);cxH=0;cxBody=gap;cxCov=mx(cxCov,gap);
  if(gap>0.5||c>0)gLab=ISN;
  if(c<=0)return;
  const f=det(px,0.6,2.6),n=mn(3.2,0.32*r+0.35),x=r*u-0.5*n*a.lean,y=r*v+0.22*n,C=cos(k*9),S=sin(k*9),p=atan2(y,x),
    q=hyp((x*C+y*S)*(1.02+0.42*z),(y*C-x*S)*0.94)*(1+0.11*cos(3*p+b*19)+0.05*cos(5*p+k*31)),
    m=aa(n-q,px+0.25),pale=b>0.78?0.45:1;   // (in a few the nucleus is already fading)
  cxE=mix(cxE,mix(0.93+0.09*f*speck(gX/2.9,gY/2.9),0.70,m),c);
  cxH=mix(cxH,mix(0.10+0.03*k,pale*(1.45+0.35*f*speck(gX/1.7,gY/1.7)),m),c);
  cxCov=mx(cxCov,c)
}
// ---- global ischemia ----
function hypoxicCerebrum(x,y,px,d,o){
  cerebrum(x,y,px,d,o);
  const X=x/1000,Y=y/1000,dc=cerDepth(X,Y,o);
  if(dc<0.02||dc>2.9||gLab==='Pia mater')return;
  // The middle layers of the border zone turn pale: laminar necrosis.
  const z=borderZone(X,Y),mid=sstep(0.42,0.66,dc+0.14*(vnoise(x/300,y/270,8906)-0.5))*sstep(1.75,1.25,dc+0.2*(vnoise(x/330,y/300,8907)-0.5)),s=mid*(0.10+0.90*z),dead=hypoxicShare(X,Y,dc);
  if(px>=3){const k=1-det(px,3,14);oH*=1-0.30*dead*k;oE*=1+0.05*dead*k}
  const v=vacuoles(x,y,px,0.92*s)*(1-c01(cxCov));
  oE=mix(oE*(1-0.13*s),0.05,v);oH*=1-v;
  if(s>0.4&&gLab.startsWith('Layer'))gLab=ISL[1]+'laminar necrosis';
  ischemicGlia(x,y,px,0.35*dead*sstep(0.1,0.3,dc)+0.35*s,o)
}
// Rods and commas of microglia among the dying cells.
function ischemicGlia(x,y,px,load,o){
  const w=det(px,1.8,7);
  if(!w||load<0.02)return;
  voro(x,y,15,0.74,8908);
  const i=vI,j=vJ,dx=vDx,dy=vDy,k=h2(i,j,8916);
  if(vF>6.6||h2(i,j,8909)>0.25*load)return;
  const a=TAU*h2(i,j,8910),l=mn(2.9+3.5*k,cellInr(i,j,15,0.74,8908)-0.2);
  if(!cxClear(x-dx,y-dy,l)||cerDepth((x-dx)/1000,(y-dy)/1000,o)*1000<14+l)return;
  const u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a)+(k-0.4)*1.5*(u*u/(l*l)-0.35),n=nucl(u,v,l,1.75-0.13*l+0.35*h2(j,i,8916),1,0,px,1.85,0.25);
  oH=mix(oH,mx(oH,n),w);if(nM>0.5&&px<2)gLab='Microglia'
}
function hypoxicHippocampus(x,y,px,d,o){
  cxCov=0;
  if(hippocampus(x,y,px,d,o)===false)return false;
  if(gLab==='Alveus'||gLab==='Pia mater'||gLab==='Hippocampal sulcus')return;
  const n=curveBand(o.ca,abs(x)/1000,y/1000),s=cvS/o.ca.L;
  if(n>620)return;
  const dead=hypoxicField(s),near=sstep(600,250,n)*sstep(0.3,0.9,dead);
  if(px>=3){ // from far off the band turns from purple to pink
    const k=(1-det(px,3,14))*sstep(hipW(s)+40,hipW(s)*0.8,n)*dead;oH*=1-0.62*k;oE*=1+0.12*k
  }
  const v=vacuoles(x,y,px,0.30*near)*(1-c01(cxCov));
  oE=mix(oE*(1-0.05*near),0.05,v);oH*=1-v;
  if(s<0.58&&gLab==='Stratum pyramidale'&&dead>0.8)gLab=ISL[1]+'CA1'
}
// Purkinje cells, on both sides. Three in four die. Some of these have gone, and glial nuclei crowd the row they leave.
function purkinjeDies(k,side){return isMode===1&&!gPl&&h2(k,side,8911)<0.76}
function deadPurkinje(x,y,px,k,u,v,edge,r){ // k: which cell. edge: um inside the outline it had. True if something is drawn.
  const b=h2(k,x<0?1:2,8912),w=det(px,3,7);
  if(b<0.26)return false;
  const gap=aa(edge+1.9+1.6*sin(2.3*atan2(v,u)+b*20),px+0.6)*w,c=aa(edge-0.17*r+0.4*secDetail*speck(x*0.3,y*0.3),px+0.4)*w;
  if(gap<=0)return false;
  oE=mix(oE,0.06,gap);oH*=1-gap;cxCov=mx(cxCov,gap);gLab='Eosinophilic Purkinje cell';
  if(c>0){
    const n=3.1+0.9*b,q=hyp(r*u*1.15,r*(v+0.1)),m=aa(n-q*(1+0.15*cos(3*atan2(v,u)+b*9)),px+0.25);
    oE=mix(oE,mix(1.0+0.08*secDetail*speck(x/3,y/3),0.72,m),c);oH=mix(oH,mix(0.11,b>0.8?0.55:1.45,m),c)
  }
  return true
}
function bergmannGlia(x,y,px,um,o){
  const w=det(px,1.8,7);
  oH+=0.05*(1-w)*sstep(268,290,um)*sstep(330,312,um);
  if(!w)return;
  voro(x,y,12.6,0.76,8913);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(vF>5.2||h2(i,j,8914)>0.42)return;
  const at=cblUm(x-dx,y-dy,o);
  if(at<283||at>309)return;
  const r=mn(3.5,cellInr(i,j,12.6,0.76,8913)-0.15),n=nucl(dx,dy,r,0.86*r,1,0,px,1.35,0.80);
  if(nM>0){oH=mix(oH,n,nM*w);oE=mix(oE,0.28,nM*w);if(nM>0.5&&px<2)gLab='Bergmann glia'}
}
