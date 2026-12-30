// ===== medical kidney disease under the electron microscope =====
// Called from 04c_tissues_tuft_em.js. q and s are the distance from a membrane and the length along it, in um. Each function returns an electron
// density and names the part, or returns -1 where it draws nothing.
// Podocytes whose feet have fused into a sheet. Long, dense strands of actin run along its sole, few slits are left, and thin villi stand on it.
// How thick the sheet is at the place s, with this much room above it, and the room there above the sheet's sole.
function emSheet(free,s,id){return mn(free*0.62,0.24+0.46*vnoise(s*0.42,id,2341)+0.14*vnoise(s*1.7,id,2342))}
function emHead(O,id,s){return mn(0.8*(emAt(O,O.room,id,s)-(tfT.out?0.75:0)),1.85)}   // (emLook reaches 2 um)
// The radius of a villus cut across, 0 if none stands in this square. (dx,dy): from the point on view to its middle.
function emVillus(dx,dy,i,j){
  const q=emQ,s=emS,v=emV,c=emI,k=emK,r=0.045+0.05*h2(i,j,2349),O=tfT.em.gbm;let on=false;
  if(h2(i,j,2350)<0.45&&emLook(O,emPu+dx*glC+dy*glS,emPv+dy*glC-dx*glS)){
    const R=emHead(O,emI,emS),Q=emQ-(tfT.out?0.75:0);
    on=Q>emSheet(R,emS,emI)+r+0.07&&Q<R*(0.6+0.5*h2(i,j,2348))}
  emQ=q;emS=s;emV=v;emI=c;emK=k;return on?r:0
}
function emEffaced(x,y,px,O,q,s,id,room,body){
  const L=O.len[id],n=mx(1,Math.round(L/5.4)),p=L/n,w=det(px,0.05,0.2),free=mn(room*0.8,2.4),
    H=emSheet(free,s,id);
  let d=mn(q-0.012,H-q),slit=0,cut=-9;
  const k=Math.round(s/p),j=((k%n)+n)%n,g=abs(s-(k+0.5*(h2(j,id,2343)-0.5))*p)-0.026;
  if(n>1&&g<0.12){d=mn(d,0.09-hyp(mx(0,0.09-g),mx(0,q-H+0.09)));if(g<0&&px<0.02)slit=0.5*line(abs(q-0.05),0.0045,px)}
  if(w&&q>H-0.1){ // villi, along their length and cut across
    const m=mx(3,Math.round(L/0.46)),e=L/m,i0=Math.round(s/e);
    for(let k=-2;k<3;k++){
      const i=i0+k,z=((i%m)+m)%m;
      if(h2(z,id,2344)>0.3)continue;
      // Its length is settled once, by the room above its foot.
      const c0=(i+0.5*(h2(z,id,2346)-0.5))*e,R=emHead(O,id,c0),h0=emSheet(R,c0,id),t=h0+0.3+(R-h0-0.3)*h2(z,id,2345),f=h2(z,id,2347),a=q-h0,
        g=5+4*f,b=0.07*sstep(0,0.2,a),c=c0+a*0.7*(f-0.5)+b*sin(a*g+9*f),slope=0.7*(f-0.5)+b*g*cos(a*g+9*f);
      if(R>0.9&&q<t)d=mx(d,mn(0.043*sqrt(mn(1,(t-q)/0.06))-abs(s-c)/sqrt(1+slope*slope),q-H+0.1))}
    if(q>H+0.05){
      voro(x,y,0.42,0.5,2348);
      const far=vF,r=far<0.1+px?unitOnce(vI,vJ,2349,x-vDx,y-vDy,(X,Y,a,b)=>emVillus(X-x,Y-y,a,b)):0;
      if(r)cut=r-far}}
  const all=mx(cut,body<0.6?-sMin(-d,body,0.16):d),cover=aa(all,px),
    mat=sstep(0.20,0.05,q)*(0.17+0.10*(vnoise(s*2.4,q*19,2351)-0.5)*det(px,0.02,0.1));
  let D=0.52+mat+0.12*(vnoise(x*17,y*17,2352)-0.5)*det(px,0.02,0.06)+0.07*(vnoise(x*4,y*4,2353)-0.5);
  const deep=mx(mn(q-0.25,H-q),-body);
  if(deep>0)D=mix(D,emCytoplasm(x,y,px,deep,0.49,1),sstep(0,0.12,deep));
  D+=0.4*emSkin(all,px);
  emDen=mix(0.035,D,cover)+slit*(1-cover);
  gLab=slit>0.1&&cover<0.5?'Slit diaphragm':cover>0.5?body<-0.1?'Podocyte':q<H?'Effaced foot processes':'Podocyte villus':'Urinary space';
  if(w<1){const far=mix(0.035+0.42*sstep(0.75,0.35,q),0.50,aa(-body,px));emDen=mix(far,emDen,w)}
  return cover
}
// Immune deposits: homogeneous and darker than the membrane.
function emDeposit(x,y,px,base){return base+0.05*(vnoise(x*3.1,y*3.1,2354)-0.5)+0.07*(vnoise(x*21,y*21,2355)-0.5)*det(px,0.015,0.05)}
// Membranous nephropathy: deposits side by side on the outer face, spikes of membrane between them. emTop: how high they reach at this place.
let emTop=0,emSpike=0;   // emSpike: um inside the nearest deposit
function emSpikes(x,y,px,O,q,s,id,room){
  const L=O.len[id],n=mx(2,Math.round(L/0.98)),p=L/n,k0=floor(s/p),lim=mn(0.74,room*0.55);
  let d=-9,h=0;
  for(let e=-1;e<=1;e++){
    const k=k0+e,j=((k%n)+n)%n,c=(k+0.5+0.26*(h2(j,id,2361)-0.5))*p,a=p*(0.39+0.10*h2(j,id,2362)),t=lim*(0.66+0.34*h2(j,id,2363)),u=abs(s-c)/a,z=abs(q-0.44*t)/(0.60*t);
    if(h2(j,id,2364)>0.94)continue;
    // Rounded, a little uneven, broadest on the membrane
    d=mx(d,(1-Math.cbrt((u*(1+0.16*(q/t-0.4)))**3+z*z*z))*mn(a,0.6*t)*1.15+0.13*(vnoise(x*2.1,y*2.1,2365)-0.5)+0.05*(vnoise(x*6,y*6,2367)-0.5));
    if(u<1.15)h=mx(h,1.05*t*sqrt(sqrt(mx(0,1-u*u*u*u*0.57))))}
  // The spikes are nearly as tall as the deposits, and in places bend over them.
  emSpike=d;
  emTop=sMax(h,lim*(0.70+0.2*vnoise(s*0.9,id,2366)),0.12)+0.02;
  if(q>=emTop)return -1;
  const c=aa(d,px),M=emMembrane(x,y,px,-0.17,0.33,s);
  gLab=d>0?'Subepithelial deposit':q>0.05?'Spike of basement membrane':'Glomerular basement membrane';
  return mix(M,emDeposit(x,y,px,0.66),c)
}
// Humps: few, large, on the unchanged outer face, with the podocyte stretched over them. emHump: um from the nearest, negative inside.
let emHump=9;
function emHumps(x,y,px,O,q,s,id,room){
  const L=O.len[id],n=mx(1,Math.round(L/6.2)),p=L/n,k0=floor(s/p);emHump=9;
  for(let e=0;e<3;e++){
    const k=k0+(e===2?-1:e),j=((k%n)+n)%n;
    if(h2(j,id,2371)>0.72)continue;
    const c=(k+0.5+0.5*(h2(j,id,2372)-0.5))*p,at=emAt(O,O.room,id,((c%L)+L)%L),t=mn(0.70+0.85*h2(j,id,2373),at*0.72),a=mn(0.55+0.45*h2(j,id,2374),0.4*p),u=(s-c)/a;
    if(t<0.4)continue;
    const d=(sqrt(u*u*(1+0.25*sstep(0.35,0,q/t))+(q/t)**2)-1)*mn(a,t);if(d<emHump)emHump=d}
  if(emHump>=0||q<0)return -1;
  gLab='Subepithelial hump';return emDeposit(x,y,px,0.72)+0.10*line(abs(emHump),0.01,px)
}
// Deposits in the matrix of the stalk, most of them right beneath the membrane. (u,v): the point in the frame of the tuft T. Returns um inside one.
function emLumps(T,x,y,u,v,share){
  voro(x,y,2.15,0.85,2381);
  const i=vI,j=vJ,dx=vDx,dy=vDy,z=h2(i,j,2382),r=(0.42+0.62*z)*(1+0.42*(vnoise(x*0.8,y*0.8,2383)-0.5)+0.16*(vnoise(x*2.4,y*2.4,2384)-0.5)),d=r-hyp(dx,dy*(1.15-0.3*z));
  if(d< -0.45)return -1;
  // u and v are x and y turned by the angle of the corpuscle.
  tuftField(T,u-(dx*glC+dy*glS),v-(dy*glC-dx*glS));
  const deep=-tfF-T.gbm;
  return h2(i,j,2385)<share*mix(0.10,1.25,sstep(2.8,0.7,deep))&&tfC>-0.2?d:-1
}
// The typical place: half-moons beneath the membrane where it passes over the stalk. deep: um below its inner face.
function emBeneath(x,y,O,s,id,deep,share){
  const L=O.len[id],n=mx(1,Math.round(L/2.1)),p=L/n,k0=floor(s/p);let d=-9;
  if(deep>1.6)return d;
  for(let e=-1;e<=1;e++){
    const k=k0+e,j=((k%n)+n)%n;
    if(h2(j,id,2386)>share)continue;
    const c=(k+0.5+0.5*(h2(j,id,2387)-0.5))*p,a=0.55+0.62*h2(j,id,2388),t=0.38+0.62*h2(j,id,2389),u=(s-c)/a,w=deep/t;
    d=mx(d,(1-sqrt(u*u+w*w))*mn(a,t)+0.16*(vnoise(x*1.7,y*1.7,2383)-0.5)+0.06*(vnoise(x*5,y*5,2384)-0.5))}
  return d
}
// Amyloid: straight fibrils about 10 nm thick without order. Further away they are a pale felt.
function emFibrils(x,y,px){
  const w=det(px,0.004,0.022);let m=0;
  if(w)for(let k=0;k<3;k++){
    const g=0.115,X=x+k*13.7,Y=y-k*7.9,i0=floor(X/g),j0=floor(Y/g);
    for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
      const i=i0+a,j=j0+b,h=hi(i,j,2391+k),t=(h&1023)/1024*PI,c=cos(t),s=sin(t),dx=X-(i+((h>>>10)&255)/256)*g,dy=Y-(j+((h>>>18)&255)/256)*g,
        u=dx*c+dy*s,v=dy*c-dx*s,e=0.0045-hyp(v+0.9*u*u,mx(0,abs(u)-0.12));
      if(e>-px)m=mx(m,aa(e,px)*(0.72+0.28*((h>>>26)&15)/15))}}
  const far=0.345+(0.11*(vnoise(x*8+3*vnoise(x*2,y*2,2396),y*8,2394)-0.5)+0.09*(vnoise(x*21,y*21,2393)-0.5)*det(px,0.02,0.06))*det(px,0.05,0.22)+0.12*(vnoise(x*1.1,y*1.1,2395)-0.5)*(0.4+vnoise(x*0.31,y*0.31,2397));
  gLab=px<0.012?'Amyloid fibrils':'Amyloid';
  return mix(far,0.23+0.42*m,w)
}
// White cells in a capillary. d: um inside the cell. lobes: um inside the nucleus.
function emLeukocyte(x,y,px,d,lobes,pmn){
  let D=emCytoplasm(x,y,px,d-0.05,0.46,pmn?0.25:0.9);
  if(pmn&&px<0.3){ // granules
    voro(x,y,0.40,0.85,2401);
    const f=h2(vI,vJ,2402),r=0.055+0.075*h2(vI,vJ,2403),e=r-hyp(vDx,vDy*(1+0.5*f));
    if(f<0.7&&d>0.2&&lobes< -0.1)D=mix(D,0.66+0.2*f,aa(e,px)*det(px,0.08,0.3))}
  D+=0.34*emSkin(d,px);
  gLab=pmn?'Neutrophil':'Mononuclear cell';
  if(lobes>-0.02){
    const N=emChromatin(x,y,lobes,px,pmn?0:0.3)+(pmn?0.14:0);
    D=mix(D,N+0.25*line(abs(lobes-0.01),0.01,px),aa(lobes,px));if(lobes>0)gLab=pmn?'Nucleus of a neutrophil':'Nucleus of a mononuclear cell'}
  return D
}
// Clusters of fine tubules in the endothelium, seen in lupus and after interferon.
function emTubules(x,y,px,room,D){
  if(room<0.16||px>0.06)return D;
  voro(x,y,1.25,0.8,2411);
  const d=mn(0.17+0.15*h2(vI,vJ,2412)-hyp(vDx,vDy*1.2)+0.05*(vnoise(x*9,y*9,2415)-0.5),room-0.07);
  if(h2(vI,vJ,2413)>0.6||d<0)return D;
  const w=det(px,0.012,0.06),X=x+0.02*sin(y*61),Y=y+0.02*sin(x*57);
  voro(X,Y,0.040,0.55,2414);
  const ring=line(abs(vF-0.0125),0.004,px);
  gLab='Tubuloreticular inclusion';
  return mix(D,mix(0.55,0.30+0.52*ring,det(px,0.004,0.02)),w*aa(d,px))
}
