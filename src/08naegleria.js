// Primary amebic meningoencephalitis (Naegleria fowleri) in the sagittal
// section. Trophozoites follow the olfactory nerve bundles through the
// cribriform plate. Pus fills the subarachnoid space under the frontal
// lobe, and the cortex above it is necrotic and hemorrhagic.
const NGL='Naegleria · ',NGT='Naegleria fowleri trophozoite';
// One trophozoite, 10 to 15 µm across, drawn over what lies behind it. It
// has a blunt pseudopod, foamy cytoplasm and a nucleus with a clear halo
// round one large central karyosome.
function ngTroph(dx,dy,i,j,R,px,w,back){
  const a=TAU*h2(i,j,9020),z=h2(i,j,9021),c=cos(a),s=sin(a),u=dx*c+dy*s,v=dy*c-dx*s,
    d=sMax(R*(0.80-0.10*z)-hyp(u+0.18*R,v),R*(0.50+0.12*z)-hyp(u-(0.44-0.1*z)*R,v-(z-0.5)*0.5*R),0.3*R)+0.35*speck(gX/2.2,gY/2.2)*secDetail;
  if(d< -1.6-px)return false;
  const cv=aa(d,px+0.25)*w,halo=aa(d+1.1,px+0.4)*w;
  oE=mix(oE,back,halo);oH=mix(oH,0.015,halo);oR*=1-halo;
  if(cv<=0)return halo>0.5;
  const k=det(px,0.45,2.2);
  let e=0.33+0.10*k*speck(gX*0.9,gY*0.9),h=0.17+0.05*k*speck(gX/1.7,gY/1.7),m=0.66;
  if(k){
    voro(gX,gY,2.15,0.85,9022);
    const o=k*aa(0.35+0.62*h2(vI,vJ,9023)-vF,px)*(h2(vI,vJ,9024)<0.62?1:0);
    e=mix(e,0.10,o);h=mix(h,0.03,o);m=mix(m,0.32,o)
  }
  h+=0.16*k*line(abs(d-0.25),0.22,px);
  if(z>0.18){
    // A few sections miss the nucleus.
    const x=u+0.20*R,y=v+(z-0.5)*0.18*R,q=hyp(x,y),n=mn(2.55,0.40*R),g=det(px,0.7,3.2),
      ring=aa(n-q,px)*g,dot=aa(n*0.52+0.12*speck(gX,gY)*secDetail-q,px+0.05)*g;
    e=mix(e,0.10,ring);h=mix(h,0.03+0.22*line(abs(q-n+0.15),0.14,px),ring);m=mix(m,0.24,ring);
    e=mix(e,0.46,dot);h=mix(h,1.75,dot);m=mix(m,1.25,dot);
    h+=0.12*(1-g)
  }
  if(z>0.80&&R>5.6){
    // A red cell being digested.
    const y=aa(1.35-hyp(u-0.42*R,v-(z-0.5)*0.5*R),px)*k;
    oR+=0.62*y*cv;h*=1-0.8*y
  }
  oE=mix(oE,e,cv);oH=mix(oH,h,cv);
  if(stainMode==='naegleria')oMarker=mx(oMarker,cv*mn(1,0.45+0.62*m));
  else if(stainMode==='giemsa')oMarker=mx(oMarker,cv*m);
  if(cv>0.5)gLab=NGT;
  return true
}
// ---- cortex ----
function ngCerebrum(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  if(X< -83||X> -38||Y<80||Y>108)return false;
  const dc=cerDepth(X,Y,o);
  if(dc<0||dc>2.35)return false;
  if(dc<0.017&&piaSheet(x,y,px,dc*1000,12,0,1,1,o))return true;
  enK=1;
  return enCortex(x,y,px,dc,o)
}
// Trophozoites crowd the perivascular spaces, with hardly any reaction.
function ngPerivascular(x,y,px,vx,vy,vf,vr,vs){
  const w=det(px,2.2,9);
  oH+=(1-w)*0.13;oE+=(1-w)*0.12;
  if(stainMode==='naegleria'||stainMode==='giemsa')oMarker=mx(oMarker,(1-w)*0.4);
  if(!w)return;
  voro(x,y,13.6,0.58,9025);
  const i=vI,j=vJ,dx=vDx,dy=vDy,q=hyp(vx-dx,vy-dy),R=mn(mn(q-vr,vs-q)-0.5,mn(7.2,cellInr(i,j,13.6,0.58,9025)+0.7));
  if(R>4.1&&h2(i,j,9026)<0.84)ngTroph(dx,dy,i,j,R,px,w,0.085);
  else if(h2(i,j,9026)>0.6){
    // A few neutrophils and fragments of nuclei.
    const r=mn(mn(q-vr,vs-q),1.3);
    if(r>0.7)oH+=w*nucl(dx,dy,r,r*0.8,1,0,px,2.2,0.1)
  }
}
// Single organisms and loose groups in the neuropil.
let ngR=0;
function ngSite(i,j,X,Y,o){ // radius of the trophozoite of this site, 0 if none
  const l=enAt(X,Y,o);
  if(l<0.25||h2(i,j,9028)>0.50*l*sstep(0.32,0.66,vnoise(X/190,Y/170,9029)))return 0;
  const R=5+1.9*h2(i,j,9030);
  return mn(enOut(X,Y,o)-1,cellInr(i,j,27,0.7,9027))>R&&cxClear(X,Y,R)&&cerDepth(X/1000,Y/1000,o)*1000>R+16?R:0
}
const ngS=Array.from({length:128},()=>({i:1e9,j:0,r:0,o:null}));
function ngNear(x,y,o){
  voro(x,y,27,0.7,9027);
  const a=ngS[(vI+23*vJ)&127];
  if(a.i!==vI||a.j!==vJ||a.o!==o){
    const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF,h=hi(i,j,9027);
    a.i=i;a.j=j;a.o=o;a.r=ngSite(i,j,(i+0.5+((h&65535)/65536-0.5)*0.7)*27,(j+0.5+((h>>>16)/65536-0.5)*0.7)*27,o);
    vI=i;vJ=j;vDx=dx;vDy=dy;vF=f
  }
  return ngR=a.r
}
function ngClear(x,y,r,o){return !ngNear(x,y,o)||vF>ngR+r+0.8}
function ngParenchyma(x,y,px,load,o){
  const w=det(px,2.2,9);
  if(!w)return;
  if(ngNear(x,y,o)&&vF<ngR+2+px){ngTroph(vDx,vDy,vI,vJ,ngR,px,w,0.12);return}
  // Neutrophils are few in the cortex itself.
  voro(x,y,19,0.8,9031);
  if(vF>6||h2(vI,vJ,9032)>0.13*load)return;
  const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF,X=x-dx,Y=y-dy;
  if(cxClear(X,Y,5)&&enOut(X,Y,o)>5.5&&ngClear(X,Y,4.6,o)&&cerDepth(X/1000,Y/1000,o)>0.0165){
    const h=oH,e=oE,k=1.36,m=leuko(k*dx,k*dy,k*f,k*px,0.59*h2(i,j,9033));
    oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);oR*=1-m*w;
    if(m>0.5)gLab='Neutrophil'
  }
}
// ---- meninges ----
// µm to the nearer of the pia and the inner face of the dura.
let ngPia=null;
function ngRoom(x,y){
  const X=x/1000,Y=y/1000;
  return mn(1000*sdf(ngPia,X,Y),250-1000*sdf(S.cavS,X,Y))
}
function ngPus(x,y,px){
  const X=x/1000,Y=y/1000;
  if(X< -88||X> -30||Y<70||Y>112)return false;
  const load=sstep(1,0.55,hyp((X+60)/25,(Y-95)/16)+0.2*(vnoise(X/3,Y/3,9034)-0.5));
  if(!load)return false;
  const w=det(px,1.5,6.5),z=vnoise(x/57,y/49,9035)*0.7+0.3*vnoise(x/17,y/19,9036),dens=load*(0.50+0.52*z);
  if(load>0.3)gLab=NGL+'purulent exudate';
  // Fibrin in a loose net, thicker toward the brain.
  const net=px<9?sstep(0.09,0.0,abs(vnoise(x/21+2*vnoise(x/40,y/40,9037),y/16,9038)-0.5))*det(px,1.5,9):0;
  oE+=mix(CSE,0.15+0.20*z+0.24*net,load);oH+=load*(0.03+(1-w)*0.155*dens);
  if(px<60)voro(x,y,470,0.7,9039);else return true;
  const vx=vDx,vy=vDy,vf=vF,vk=vI*7+vJ,v0=17+34*h2(vI,vJ,9041),vr=h2(vI,vJ,9040)<0.55&&vf<v0+60&&ngRoom(x-vx,y-vy)>v0+16?v0:0;
  if(vr&&vf<vr){
    const c=det(px,25,60),e=oE,h=oH;
    oE=oH=0;vesselRing(x,y,px,vx,vy,vf,vr,3+0.07*vr,vk);
    oE=mix(e,oE,c);oH=mix(h,oH,c);oR*=c;gLab='Meningeal vessel';return true
  }
  if(!w)return true;
  // Trophozoites lie among the neutrophils and round the vessels.
  const am=ngAmong(x,y,load,vx,vy,vr),ax=vDx,ay=vDy,af=vF,i=vI,j=vJ;
  if(am&&af<am+1.2+px&&ngTroph(ax,ay,i,j,am,px,w,0.16))return true;
  voro(0.8*x-0.6*y,0.6*x+0.8*y,8.5,0.70,9045);
  const p=vI,q=vJ,dx=0.8*vDx+0.6*vDy,dy=0.8*vDy-0.6*vDx,f=vF,t=h2(p,q,9046);
  if(t<dens&&f<5.2){
    const X0=x-dx,Y0=y-dy,s=t/dens,r=mn(s<0.84?4.7:s<0.92?4.2:3.3,cellInr(p,q,8.5,0.70,9045));
    if(r<2.7)return true;
    if(ngRoom(X0,Y0)<r+0.8||vr&&hyp(vx-dx,vy-dy)<vr+r)return true;
    const o=ngAmong(X0,Y0,load,vx-dx,vy-dy,vr);
    if(o&&vF<o+r)return true;
    const h=oH,e=oE,k=(s<0.84?6.3:7.8)/r;let m=0;
    if(s<0.84)m=leuko(k*dx,k*dy,k*f,k*px,0.59*h2(p,q,9047));
    else if(s<0.92)m=leuko(k*dx,k*dy,k*f,k*px,0.9);
    else oR+=0.95*redFree(dx,dy,px,r,hi(p,q,9048))*w;
    oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);
    if(m>0.5)gLab=s<0.84?'Neutrophil':'Macrophage'
  }
  return true
}
// Radius of the trophozoite nearest to a point of the exudate, or 0.
function ngAmong(x,y,load,vx,vy,vr){
  voro(x,y,25,0.7,9042);
  const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF,R=5+1.7*h2(i,j,9043),v=vr?hyp(vx-dx,vy-dy)-vr:1e3;
  if(h2(i,j,9044)>(v<40?0.36:0.13)*load||v<R+1||ngRoom(x-dx,y-dy)<R+3)return 0;
  vI=i;vJ=j;vDx=dx;vDy=dy;vF=f;return R
}
// ---- olfactory mucosa and cribriform plate ----
// What tissue a site lies in, read from the native drawing at its center
// and at four points round it: 1 a nerve bundle, 2 the lamina propria,
// 3 the epithelium, 0 anything else or a join. Kept for each site.
let ngIn=0,ngU=0,ngV=0;
const ngK=Array.from({length:256},()=>({i:1e9,j:0,s:0,k:0}));
function ngTissue(i,j,s,r,T,G,look){
  const a=ngK[(i+29*j+61*s)&255];
  if(a.i===i&&a.j===j&&a.s===s)return a.k;
  const e=oE,h=oH,q=oR,y=oY,m=oMarker,l=gLab,g=gOrg;
  a.i=i;a.j=j;a.s=s;a.k=0;ngIn=1;
  for(let n=0;n<5;n++){
    const u=T+(n===1?r:n===2?-r:0),v=G+(n===3?r:n===4?-r:0);
    gLab='';look(u,v);
    const k=gLab.startsWith('Olfactory nerve')?1:gLab==='Lamina propria'?2:gLab.startsWith('Olfactory epi')?3:0;
    if(!n)a.k=k;else if(k!==a.k){a.k=0;break}
  }
  ngIn=0;oE=e;oH=h;oR=q;oY=y;oMarker=m;gLab=l;gOrg=g;
  return a.k
}
function ngScatter(x,y,px,T,G,s,look,share){
  // The bundles turn a little darker from far off.
  const w=det(px,2.2,8);
  if(gLab.startsWith('Olfactory nerve')){
    oH+=0.05*share*(1-w);
    if(stainMode==='naegleria'||stainMode==='giemsa')oMarker=mx(oMarker,0.22*share*(1-w))
  }
  if(!w)return;
  voro(T,G,15.5,0.62,9050+s);
  let i=vI,j=vJ,dx=vDx,dy=vDy,z=h2(i,j,9052+s);
  const R=mn(5+1.8*h2(i,j,9054),cellInr(i,j,15.5,0.62,9050+s));
  if(vF<R+2+px&&z<0.62*share&&R>4.4){
    const k=ngTissue(i,j,s,R+0.8,T-dx,G-dy,look);
    if(k===1||z<(k===2?0.10:k===3?0.05:0)*share){ngTroph(dx,dy,i,j,R,px,w,0.17);return}
  }
  if(s)return;
  // Neutrophils in the lamina propria, away from the trophozoites.
  voro(T,G,12.4,0.7,9056);
  i=vI;j=vJ;dx=vDx;dy=vDy;z=h2(i,j,9057);
  if(vF<5&&z<0.30*share&&ngTissue(i,j,2,4.8,T-dx,G-dy,look)>1){
    const f=vF;
    voro(T-dx,G-dy,15.5,0.62,9050);
    if(h2(vI,vJ,9052)<0.62&&vF<12)return;
    const h=oH,e=oE,k=1.36,m=leuko(k*dx,k*dy,k*f,k*px,0.59*h2(i,j,9058));
    oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);if(m>0.5)gLab='Neutrophil'
  }
}
let ngX=0,ngY=0,ngTm=0,ngO=null,ngC=false;
const ngLookM=(u,v)=>mucOlf(u,v,3,ngX+u-ngU,ngY+v-ngV,ngTm,ngC),ngLookB=(u,v)=>cribriform(u,v,3,0,ngO);
function ngOlf(t,gm,px,x,y,tm,concha){
  ngIn=1;mucOlf(t,gm,px,x,y,tm,concha);ngIn=0;
  if(gm<0||px>=8&&gm<OLH)return;
  ngX=x;ngY=y;ngU=t;ngV=gm;ngTm=tm;ngC=concha;
  ngScatter(x,y,px,t,gm,0,ngLookM,0.55+0.45*vnoise(t/700,3,9059))
}
function ngCrib(x,y,px,d,o){
  ngIn=1;const r=cribriform(x,y,px,d,o);ngIn=0;
  if(r===false)return false;
  if(!gLab.startsWith('Olfactory nerve'))return;
  ngO=o;ngScatter(x,y,px,x,y,1,ngLookB,0.85)
}
