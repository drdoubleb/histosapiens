// What injured brain has in common, whatever the cause: clotted blood, red cells that have strayed into the tissue, edema, macrophages, reactive
// astrocytes, neutrophils and new capillaries. Amyloid angiopathy, infarction, global ischemia and meningitis draw them from here. Every cell is
// judged at its own middle, by a rule the caller supplies, so that none is cut where a lesion fades out.

// ---- clot ----
// at(X,Y) lays the clot out and sets four numbers for a place: clS (um along its layers), clT (um across them), clP (the share that is platelets and
// fibrin, 0 to 1; the rest is red cells) and clE (um inside its edge, or more where the edge does not matter). Red and pale lines alternate unevenly,
// with white cells along the borders between them. clW: how far the point lies in a pale line.
const CLE=0.50,CLH=0.075;
let clW=0,clS=0,clT=0,clP=0,clE=1e3;
function clotAcross(){return clT+34*(vnoise(clS/250,clT/210,8800)-0.5)+11*speck(clS/57,clT/41)}
function clotLine(W){return 0.6*vnoise(clS/430,W/50,8801)+0.4*vnoise(clS/125,W/17,8802)}
function clotTissue(x,y,px,at,lab){
  clE=1e3;at(x,y);
  const s=clS,W=clotAcross(),f=clotLine(W),w=clW=sstep(0.055,-0.055,f-clP),k=det(px,1.1,7),e=oE,h=oH,r=oR;
  oE=oH=oR=0;
  if(w<1)blood(x,y,px);
  let E=oE,H=oH,R=oR;
  // A loose mesh of fibrin runs between the red cells too.
  if(w<1&&k){const m=0.55*k*(1-w)*line(abs(vnoise(s/19,W/8.5,8803)-0.5)*9,0.55,px);E=mix(E,0.62,m);R*=1-0.8*m;H*=1-m}
  if(w>0){
    const plate=sstep(0.50,0.66,vnoise(s/95,W/52,8804)),
      a=mix(0.56+k*0.42*(vnoise(s/27,W/2.5,8805)-0.5),0.36+k*0.20*speck(x/1.7,y/1.7),plate),b=0.045+0.075*plate+0.03*k*speck(x/2.3,y/2.3)*plate;
    E=mix(E,mix(CLE,a,k),w);H=mix(H,mix(CLH,b,k),w);R*=1-w
  }
  gLab=lab+(w>0.5?' · platelets and fibrin':' · red cells');
  const q=det(px,1.4,5.5);
  if(q){
    voro(x,y,13.5,0.7,8806);
    const i=vI,j=vJ,z=h2(i,j,8807);
    if(vF<5.4&&z<0.47&&cellInr(i,j,13.5,0.7,8806)>5&&cellOnce(i,j,8806,x-vDx,y-vDy,(X,Y)=>{
      clE=1e3;at(X,Y);
      return clE>6.4&&z<0.05+0.42*sstep(0.12,0.02,abs(clotLine(clotAcross())-clP))
    })){
      const o=oH,p=oE,m=leuko(1.25*vDx,1.25*vDy,1.25*vF,1.25*px,z<0.36?0.59*h2(i,j,8808):0.7)*q;
      H=mix(H,oH-o,m);E=mix(E,0.30,m);R*=1-m;oH=o;oE=p
    }
  }
  oE=e+E;oH=h+H;oR=r+R
}
// ---- red cells in the tissue ----
// How much of the pixel single red cells cover. share(X,Y): how many of the places are filled there, 0 to 1. For px below 5.
function strayRed(x,y,px,seed,share){
  const size=7.7,qx=x/size,qy=y/size,ix=floor(qx),iy=floor(qy),lim=3.97+0.5*px+0.5;let m=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const a=ix+i,b=iy+j,h=hi(a,b,seed),X=(a+0.5+((h&65535)/65536-0.5)*0.78)*size,Y=(b+0.5+((h>>>16)/65536-0.5)*0.78)*size,dx=x-X,dy=y-Y;
    if(dx*dx+dy*dy>lim*lim||!cellOnce(a,b,seed,X,Y,(u,v)=>h2(a,b,seed+1)<share(u,v)))continue;
    m=mx(m,redFree(dx,dy,px,3.45,hi(a,b,seed+2)))
  }
  return m
}
// ---- edema ----
// Small empty spaces in the neuropil, single and in groups. s: how severe, 0 to 1. Returns how much of the pixel they take.
function vacuoles(x,y,px,s){
  if(s<=0)return 0;
  if(px>=6)return 0.24*s;
  const X=x+2.4*speck(y/11,x/11),Y=y+2.4*speck(x/11+40,y/11);
  voro(X,Y,7.4,0.9,8810);
  const z=h2(vI,vJ,8811),u=X-vDx,v=Y-vDy;let c=0;
  if(z<1.07*s&&z<0.56*s*sstep(0.22,0.72,vnoise(u/9,v/8,8812)*0.4+vnoise(u/31,v/27,8813)*0.6)*1.9){const a=1.9*h2(vI,vJ,8819)*h2(vJ,vI,8819);voroB(X,Y,7.4,0.9,8810,1.5);c=sstep(-0.1,1.0,vBS-a)}
  return mix(0.24*s,c,det(px,1.2,6))
}
// ---- cells ----
// Each draws one cell over what lies there: (dx,dy) from its middle, i and j its place in a lattice, R its radius, w how far cells are resolved.
// A macrophage full of debris: pale, foamy, its small nucleus to one side. iron: how much hemosiderin it holds.
function foamCell(dx,dy,i,j,R,px,w,iron,seed){
  const a=TAU*h2(i,j,seed),k=h2(i,j,seed+1),f=hyp(dx*(1+0.13*k),dy)+0.5*secDetail*speck(gX/3.7,gY/3.7),c=aa(R-f,px+0.2)*w;
  if(c<=0)return 0;
  const g=det(px,0.6,2.8);let E=0.23,H=0.045,o=0;
  if(g){voro(gX,gY,2.5,0.9,8815);o=g*aa(0.62+0.72*h2(vI,vJ,8816)-vF,px)*sstep(0.5,1.7,R-f);const q=iron?0.55*o:o;E=mix(E+0.07*g,0.07,q);H=mix(H+0.02*g,0.02,q)}
  E+=0.11*line(abs(R-f-0.5),0.45,px)*g;
  const u=dx-0.42*R*cos(a),v=dy-0.42*R*sin(a),n=nucl(u,v,mn(3.3,0.44*R),mn(2.7,0.36*R),-sin(a),cos(a),px,1.95,0.30),m=nM;
  oE=mix(oE,mix(E,0.22,m),c);oH=mix(oH,mix(H,n,m),c);oR*=1-c;oY*=1-c;oK*=1-c;
  if(stainMode==='cd163')oMarker=mix(oMarker,(1-m)*(mix(0.52+0.10*g+0.16*g*speck(gX/1.3,gY/1.3),0.10,0.9*o)+0.22*line(abs(R-f-0.6),0.6,px)*g),c);
  if(iron>0){ // golden-brown grains
    let y=0.55;
    if(g){voro(gX,gY,1.75,0.95,8817);y=mix(0.55,0.22+(h2(vI,vJ,8818)<0.45+0.5*iron?0.78*sstep(1.15,0.45,vF):0),g)}
    const s=c*y*iron*(1-m)*aa(R-0.7-f,px);
    oY=mix(oY,1.75,s);oK=mix(oK,0.16,s);oE=mix(oE,0.42,s)
  }
  return c
}
// A reactive (gemistocytic) astrocyte: a plump, glassy pink body with a few stout processes and a large pale nucleus at its edge. Returns its cover.
function gemistocyte(dx,dy,i,j,R,px,w,seed){
  const a=TAU*h2(i,j,seed),k=h2(i,j,seed+1),r=hyp(dx,dy);
  if(r>R*1.9)return 0;
  const t=atan2(dy,dx);let rho=0.86+0.10*cos(2*(t-a));
  const n=4+floor(k*3.99);
  for(let e=0;e<n;e++){const q=h2(i*7+e,j,seed+2),d=wrapA(t-a-(e+0.5+0.6*(q-0.5))*TAU/n),s=0.17+0.12*q;rho+=(0.22+0.50*q)*exp(-d*d/(s*s))}
  const d=(rho-r/R)*R*0.8+0.4*secDetail*speck(gX/3.1,gY/3.1),c=aa(d,px+0.3)*w;
  if(c<=0)return 0;
  const u=dx-0.44*R*cos(a),v=dy-0.44*R*sin(a),m0=nucl(u,v,mn(4.7,0.42*R),mn(3.9,0.36*R),-sin(a),cos(a),px,1.25,0.86),m=nM,
    E=0.71+0.05*secDetail*speck(gX/2.7,gY/2.7)+0.06*line(abs(d-0.6),0.6,px);
  oE=mix(oE,mix(E,0.26,m),c);oH=mix(oH,mix(0.045,m0,m),c);oR*=1-c;
  return c
}
// Neutrophils one by one. share(X,Y): how many of the places hold one. size: um between places. Returns the cover.
function strayNeutrophils(x,y,px,w,size,seed,share){
  voro(x,y,size,0.8,seed);
  const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF;
  const inr=cellInr(i,j,size,0.8,seed);
  if(f>5.2||inr<4||!cellOnce(i,j,seed,x-dx,y-dy,(u,v)=>h2(i,j,seed+1)<share(u,v)))return 0;
  const h=oH,e=oE,k=mx(1.36,6.4/inr),m=leuko(k*dx,k*dy,k*f,k*px,0.59*h2(i,j,seed+2));
  oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);oR*=1-m*w;
  if(m>0.5&&px<1.5)gLab='Neutrophil';
  return m*w
}
// ---- new capillaries ----
// Short stretches of capillary with plump endothelium, cut along or across, one to a place of a lattice. share(X,Y): how many of the places hold one.
// spFind: um outside the nearest one (1e9: none near). spDraw draws it and returns its cover.
let spI=0,spJ=0,spT=0,spU=0,spR=0,spL=0;
function spFind(x,y,size,seed,share){
  voro2(x,y,size,0.72,seed);
  const i0=vI,j0=vJ,ax=vDx,ay=vDy,i1=wI,j1=wJ,bx=wDx,by=wDy;let g=1e9;
  for(let k=0;k<2;k++){
    const i=k?i1:i0,j=k?j1:j0,dx=k?bx:ax,dy=k?by:ay;
    if(dx*dx+dy*dy>size*size*0.8||!cellOnce(i,j,seed,x-dx,y-dy,(X,Y)=>h2(i,j,seed+1)<share(X,Y)))continue;
    const a=PI*h2(i,j,seed+2),z=h2(i,j,seed+3),r=4.6+3.6*z*z,L=mx(0,(cellInr(i,j,size,0.72,seed)-r-2)*(1.6*h2(i,j,seed+4)-0.55)),c=cos(a),s=sin(a),
      t=dx*c+dy*s,e=mn(abs(t),L),u=dy*c-dx*s-(L?(h2(j,i,seed+4)-0.5)*0.42*(e*e/L-0.4*L):0),d=hyp(abs(t)-e,u)-r;
    if(d<g){g=d;spI=i;spJ=j;spT=t;spU=u;spR=r;spL=L}
  }
  return g
}
function spDraw(px,g,seed,lab){
  const c=aa(-g,px);
  if(c<=0)return 0;
  const f=det(px,1.4,5.5),sd=(spI*131+spJ*17+seed)|0,wall=2.0,L=spL,q=spR-1.5,e=abs(spT)-L;
  let E=0.50,H=0.07,R=0;
  if(-g>wall){
    const rad=mn(3.1,spR-wall-0.3);
    E=0.09;R=0.30;
    if(f){
      const n=floor(L/6.9),k=mx(-n,mn(n,Math.round(spT/6.9))),z=hi(k+40,sd,8831);
      R=mix(0.30,(z&255)<175?1.2*redFree(spT-6.9*k-1.1*(((z>>>8)&255)/255-0.5),spU,px,rad,z):0,f)
    }
  }
  if(f){
    // The nuclei bulge into the lumen. They are counted once round the outline: along one side, round the end, back along the other.
    const s=e<0?(spU>0?spT+L:3*L+PI*q-spT):(spT>0?2*L+q*atan2(e,spU):4*L+PI*q+q*atan2(e,-spU)),P=4*L+TAU*q,m=mx(3,Math.round(P/12)),a=((s+P)%P)/P*m,k=floor(a)%m,z=hi(k,sd,8832),
      n=(z&255)<205?nucl((a-floor(a)-0.5-0.24*(((z>>>8)&255)/255-0.5))*P/m,-g-1.5,mn(3.4+1.4*(z>>>24)/255,0.36*P/m),1.75,1,0,px,1.6,0.45):0;
    if(n>0){H=mix(H,n,f);R*=1-c01(n)}
  }
  oE=mix(oE,E,c);oH=mix(oH,H,c);oR=mix(oR,R,c);oY*=1-c;oK*=1-c;if(c>0.5)gLab=lab;
  return c
}
// ---- room among the cells that Normal shows ----
// Is a place in the cerebrum clear of them by r um? dc: mm below the pia.
function nativeClear(X,Y,r,dc){
  cxO=S.cortex;
  if(dc<2.9&&!cxClear(X,Y,r))return false;
  if(dc<3.4){
    voro2(X,Y,24,0.9,116);
    if(vF<r+3.4&&h2(vI,vJ,120)<0.3||vF2<r+3.4&&h2(wI,wJ,120)<0.3)return false;
    voro(X,Y,130,0.9,121);
    if(vF<r+5.6&&h2(vI,vJ,122)<0.4)return false
  }
  if(dc>2.3){voro2(X,Y,17,0.9,117);if(vF<r+4.9&&h2(vI,vJ,118)<0.4||vF2<r+4.9&&h2(wI,wJ,118)<0.4)return false}
  return true
}
