// What injured brain has in common, whatever the cause: clotted blood, red cells that have strayed into the tissue, edema, macrophages, reactive
// astrocytes, neutrophils and new capillaries. Amyloid angiopathy, infarction, global ischemia and meningitis draw them from here. Every cell is
// judged at its own middle, by a rule the caller supplies, so that none is cut where a lesion fades out.

// ---- clot ----
// s: um along its layers, t: um across them. pale: the share that is platelets and fibrin, 0 to 1; the rest is red cells. The two alternate in uneven
// lines, with white cells along the borders between them.
const CLE=0.50,CLH=0.075;
let clW=0;
function clotTissue(x,y,px,s,t,pale,lab){
  const W=t+34*(vnoise(s/250,t/210,8800)-0.5)+11*speck(s/57,t/41),f=0.6*vnoise(s/430,W/50,8801)+0.4*vnoise(s/125,W/17,8802),
    w=clW=sstep(0.055,-0.055,f-pale),k=det(px,1.1,7),e=oE,h=oH,r=oR;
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
    const i=vI,j=vJ,z=h2(i,j,8807),near=sstep(0.12,0.02,abs(f-pale));
    if(vF<5.4&&z<0.05+0.42*near){
      const o=oH,p=oE,m=leuko(1.25*vDx,1.25*vDy,1.25*vF,1.25*px,z<0.36?0.59*h2(i,j,8808):0.7)*q;
      H=mix(H,oH-o*(1-0),m);E=mix(E,0.30,m);R*=1-m;oH=o;oE=p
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
  if(z<0.56*s*sstep(0.22,0.72,vnoise(u/9,v/8,8812)*0.4+vnoise(u/31,v/27,8813)*0.6)*1.9){voroB(X,Y,7.4,0.9,8810,1.5);c=sstep(-0.1,1.0,vBS)}
  return mix(0.24*s,c,det(px,1.2,6))
}
// ---- cells ----
// Each draws one cell over what lies there: (dx,dy) from its middle, i and j its place in a lattice, R its radius, w how far cells are resolved.
// A macrophage full of debris: pale, foamy, its small nucleus to one side. iron: how much hemosiderin it holds.
function foamCell(dx,dy,i,j,R,px,w,iron,seed){
  const a=TAU*h2(i,j,seed),k=h2(i,j,seed+1),f=hyp(dx*(1+0.13*k),dy)+0.5*secDetail*speck(gX/3.7,gY/3.7),c=aa(R-f,px+0.2)*w;
  if(c<=0)return 0;
  const g=det(px,0.6,2.8);let E=0.23,H=0.045;
  if(g){voro(gX,gY,2.5,0.9,8815);const o=g*aa(0.62+0.72*h2(vI,vJ,8816)-vF,px)*sstep(0.5,1.7,R-f);const q=iron?0.55*o:o;E=mix(E+0.07*g,0.07,q);H=mix(H+0.02*g,0.02,q)}
  E+=0.11*line(abs(R-f-0.5),0.45,px)*g;
  const u=dx-0.42*R*cos(a),v=dy-0.42*R*sin(a),n=nucl(u,v,mn(3.3,0.44*R),mn(2.7,0.36*R),-sin(a),cos(a),px,1.95,0.30),m=nM;
  oE=mix(oE,mix(E,0.22,m),c);oH=mix(oH,mix(H,n,m),c);oR*=1-c;oY*=1-c;oK*=1-c;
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
    E=0.68+0.05*secDetail*speck(gX/2.7,gY/2.7);
  oE=mix(oE,mix(E,0.26,m),c);oH=mix(oH,mix(0.045,m0,m),c);oR*=1-c;
  return c
}
// Neutrophils one by one. share(X,Y): how many of the places hold one. size: um between places. Returns the cover.
function strayNeutrophils(x,y,px,w,size,seed,share){
  voro(x,y,size,0.8,seed);
  const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF;
  if(f>5.2||!cellOnce(i,j,seed,x-dx,y-dy,(u,v)=>h2(i,j,seed+1)<share(u,v)))return 0;
  const h=oH,e=oE,k=1.36,m=leuko(k*dx,k*dy,k*f,k*px,0.59*h2(i,j,seed+2));
  oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);oR*=1-m*w;
  if(m>0.5&&px<1.5)gLab='Neutrophil';
  return m*w
}
