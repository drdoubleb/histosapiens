// ===== the glomerulus under the electron microscope =====
// The same tuft as in 04b, drawn as electron density: 0 for empty resin, 1 for black. On the first fine tile of a tuft two faces are traced as smooth
// closed curves, the outer face of the basement membrane and the face on which the endothelium rests. Whatever lies along a membrane is laid out by
// the length of its curve (s) and the distance from it (q), both in um: foot processes with their slits, fenestrae, and the deposits of disease.
// The density goes to the color in oMarker, plus 1, so that tissue drawn only for the light microscope can be told apart (emColor).
const EMG=2,EML=0.45;      // side of a square of the index of a curve; spacing of its points
// The last look at a curve: distance (positive on the outside of the region), length, number of the curve, and the piece of it with the share t along.
let emQ=0,emS=0,emV=0,emI=0,emK=0;
let emPu=0,emPv=0;   // the point on view, in the frame of the tuft
let emDen=0;
function emCurve(T,f,outer){
  const h=0.5,n=Math.ceil(2*T.w/h)+1,o=T.site,
    P=contour(k=>f((k%n)*h-T.w,floor(k/n)*h-T.w),n,n,-T.w,-T.w,h,(val,st)=>{
      // From each site look outwards for the curve, then halve the step to find the square that it passes through.
      for(let k=0;k<T.n;k++)for(let a=0;a<13;a++){
        const c=cos((a+0.3*(k%3))*TAU/13),s=sin((a+0.3*(k%3))*TAU/13),X=o[k*TFS],Y=o[k*TFS+1];let on=f(X,Y)<0;
        for(let d=1.1;d<15;d+=1.1){
          const z=f(X+d*c,Y+d*s)<0;
          if(z!==on){
            let p=d-1.1,q=d;for(let m=0;m<6;m++){const t=(p+q)/2;if(f(X+t*c,Y+t*s)<0===on)p=t;else q=t}
            const i=floor((X+q*c+T.w)/h),j=floor((Y+q*s+T.w)/h);
            for(let y=-1;y<=1;y++)for(let x=-1;x<=1;x++)st.push((j+y)*n+i+x);
            on=z}}}}),
    X=[],Y=[],start=[0],len=[];
  for(const p of P){
    const m=p.length/2;let L=0;const cum=[0];
    for(let i=0;i<m;i++){const j=(i+1)%m;L+=hyp(p[j*2]-p[i*2],p[j*2+1]-p[i*2+1]);cum.push(L)}
    if(L<2.5)continue;
    const N=mx(6,Math.round(L/EML));let i=0;
    for(let k=0;k<N;k++){
      const s=k*L/N;while(cum[i+1]<s)i++;
      const j=(i+1)%m,t=(s-cum[i])/((cum[i+1]-cum[i])||1);
      let x=p[i*2]+(p[j*2]-p[i*2])*t,y=p[i*2+1]+(p[j*2+1]-p[i*2+1])*t;
      { // onto the curve itself
        const a=f(x,y),gx=(f(x+0.02,y)-a)/0.02,gy=(f(x,y+0.02)-a)/0.02,g=gx*gx+gy*gy;
        if(g>0.02){const e=mx(-0.2,mn(0.2,a/g));x-=e*gx;y-=e*gy}}
      X.push(x);Y.push(y)}
    start.push(X.length)}
  const N=X.length,x=new Float64Array(X),y=new Float64Array(Y),id=new Uint16Array(N),nxt=new Int32Array(N),prv=new Int32Array(N),
    a=new Float64Array(N),b=new Float64Array(N),l=new Float64Array(N),m0=new Float32Array(N),m1=new Float32Array(N),s=new Float64Array(N),
    m=Math.ceil(2*T.w/EMG),head=new Int32Array(m*m).fill(-1),link=new Int32Array(N),room=new Float32Array(N);
  for(let c=0;c+1<start.length;c++){
    let L=0;
    for(let k=start[c];k<start[c+1];k++){
      id[k]=c;nxt[k]=k+1<start[c+1]?k+1:start[c];prv[k]=k>start[c]?k-1:start[c+1]-1;
      const j=nxt[k],dx=x[j]-x[k],dy=y[j]-y[k];l[k]=hyp(dx,dy)||1e-6;a[k]=dx/l[k];b[k]=dy/l[k];s[k]=L;L+=l[k]}
    len.push(L)}
  for(let k=0;k<N;k++){
    // The direction at a point is the mean of the two pieces that meet there.
    const slope=(e,p)=>{const c=a[p]+a[nxt[p]],d=b[p]+b[nxt[p]],r=c*a[e]+d*b[e];return r>0.1?(d*a[e]-c*b[e])/r:0};
    m0[k]=slope(k,prv[k]);m1[k]=slope(k,k);
    const i=mx(0,mn(m-1,floor((x[k]+T.w)/EMG))),j=mx(0,mn(m-1,floor((y[k]+T.w)/EMG)));
    link[k]=head[j*m+i];head[j*m+i]=k}
  // How far the outside is free, up to 4 um, before another wall is nearer.
  if(outer)for(let k=0;k<N;k++){
    // Go outwards while the distance from the nearest wall still grows. Between two walls it rises and falls like a tent.
    const c=b[k]+b[prv[k]],d=-a[k]-a[prv[k]],r=hyp(c,d)||1;let q=0.2,v=f(x[k]+c/r*q,y[k]+d/r*q);room[k]=4;
    while(q<3.6){
      const z=q<1.2?0.2:0.5,w=f(x[k]+c/r*(q+z),y[k]+d/r*(q+z));
      if(w<v+0.3*z){room[k]=q+mx(-0.1,mn(z,0.5*((w-v)*q/mx(v,0.05)+z)));break}
      q+=z;v=w}}
  const deep=new Float32Array(N);if(!outer)for(let k=0;k<N;k++){tuftField(T,x[k],y[k]);deep[k]=tfF}
  if(outer)for(let q=0;q<3;q++)for(let k=0;k<N;k++)room[k]=mn(room[k],0.5*(room[prv[k]]+room[nxt[k]])+0.1);
  return {N,x,y,a,b,l,m0,m1,s,id,nxt,prv,len,head,link,m,w:T.w,room,deep,start}
}
// A value kept with the points of a curve, at the length s.
function emAt(O,V,id,s){
  const a=O.start[id],n=O.start[id+1]-a,t=s/O.len[id]*n,k=floor(t),f=t-k;
  return mix(V[a+((k%n)+n)%n],V[a+(((k+1)%n)+n)%n],f)
}
// Nearest place on a curve within EMG um. Leaves the distance in emQ and the length in emS.
function emLook(O,u,v){
  const i=floor((u+O.w)/EMG),j=floor((v+O.w)/EMG),m=O.m;
  let best=EMG*EMG,k=-1;
  for(let b=mx(0,j-1);b<=mn(m-1,j+1);b++)for(let a=mx(0,i-1);a<=mn(m-1,i+1);a++)
    for(let p=O.head[b*m+a];p>=0;p=O.link[p]){const dx=u-O.x[p],dy=v-O.y[p],d=dx*dx+dy*dy;if(d<best){best=d;k=p}}
  if(k<0)return false;
  // Go to the curve along its normal, which turns evenly from one point to the next. So the length runs on without a jump on either side of a bend.
  let off=1e9;
  for(let e=0;e<2;e++){
    const p=e?k:O.prv[k],dx=u-O.x[p],dy=v-O.y[p],l=O.l[p],c=O.a[p],d=O.b[p],g=O.m0[p],h=O.m1[p]-g,X=dx*c+dy*d,Y=dy*c-dx*d;
    let t=X/l,n=Y;
    for(let i=0;i<4;i++){const z=1-t;n=Y-l*t*z*(z*g-t*O.m1[p]);t=(X+(g+h*t)*n)/l;t=t<-0.6?-0.6:t>1.6?1.6:t}
    const o=t<0?-t:t>1?t-1:0;
    if(o<off){
      off=o;t=t<0?0:t>1?1:t;const z=1-t,w=g+h*t;
      n=Y-l*t*z*(z*g-t*O.m1[p]);emQ=-n*sqrt(1+w*w);emS=O.s[p]+t*l;emV=t;emI=O.id[p];emK=p}}
  return true
}
// The two curves of a tuft take about 0.1 s to trace and 1.8 MB to keep, so only the last few tufts have theirs.
const emKept=[];
function emSet(T){
  if(!T.em){
    if(emKept.length>7)emKept.shift().em=null;
    emKept.push(T);
    const t=T.gbm;
    T.em={gbm:emCurve(T,(u,v)=>{tuftField(T,u,v);return tfF},true),
      cap:emCurve(T,(u,v)=>{tuftField(T,u,v);return tfC+t+(tfG<0?0:tuftInner(T,u,v,tfG))})}}
  return T.em
}
// Grain that stays with the tissue. Each scale fades before it is finer than a pixel.
function emGrain(x,y,px){
  let g=0;
  if(px<0.12)g+=0.030*det(px,0.03,0.12)*speck(x*9.1,y*9.1);
  if(px<0.04)g+=0.034*det(px,0.012,0.04)*speck(x*27+5,y*27);
  if(px<0.014)g+=0.032*det(px,0.004,0.014)*speck(x*79,y*79+9);
  if(px<0.005)g+=0.028*det(px,0.0015,0.005)*speck(x*211,y*211);
  return g
}
// A membrane: the dark line where a cell ends. d: um inside it.
function emSkin(d,px){return line(abs(d-0.006),0.0055,px)}
// A nucleus: a dark rim with gaps, clumps of heterochromatin and a finely granular ground. (dx,dy) from its middle; open: 0 dense to 1 pale.
function emNucleus(x,y,dx,dy,Q,q,px,open){
  const c=Q[q+4],s=Q[q+5],A=Q[q+2],B=Q[q+3],u=(dx*c+dy*s)/A,v=(dy*c-dx*s)/B,r=sqrt(u*u+v*v)+1e-9,
    bend=0.075*vnoise(x*0.62,y*0.62,2231)+0.03*vnoise(x*1.9,y*1.9,2232)-0.05;
  return (1-r-bend)*mn(A,B)
}
function emChromatin(x,y,d,px,open){
  const X=0.82*x+0.57*y,Y=0.82*y-0.57*x,w=det(px,0.05,0.4),g=vnoise(X*7,Y*7,2237),a=vnoise(X*0.95,Y*0.95,2233),b=vnoise(X*2.3+0.5*g,Y*2.3+0.5*g,2234),
    f=0.55*vnoise(X*23,Y*23,2235)+0.45*vnoise(X*51,Y*51,2229),
    // a rim of uneven depth, let through at the pores, and clumps that hang on it
    rim=sstep(0.02,-0.03,d-(0.10+0.34*(1-open)*a+0.30*sstep(0.45,0.8,b))),clump=sstep(0.555+0.10*open,0.60+0.10*open,0.52*a+0.40*b+0.08*g),
    pore=w*sstep(0.80,0.88,vnoise(x*3.3+y*2.1,y*3.3-x*2.1,2230))*sstep(0.10,0.02,d),dark=mx(rim*(1-pore),clump),
    core=sstep(0.735,0.76,vnoise(x*0.40+9,y*0.40,2236)+0.05*(g-0.5)-0.16*sstep(1.3,0.5,d))*(open>0.4?1:0.5),
    e=0.27+0.10*(1-open)+(0.22*(f-0.5)+0.10*(g-0.5))*w;
  return mix(mix(e,0.80+0.10*(f-0.5)*w,dark),0.87+0.10*(f-0.5)*w,core)
}
// Organelles in a cell body: mitochondria with cristae, rough reticulum, vesicles and ribosomes. room: um to the edge of the cytoplasm.
// flat: they lie along x, as in a thin cell when x runs along its wall.
function emCytoplasm(x,y,px,room,base,rich,flat=false){
  let D=base+0.06*(vnoise(x*1.9,y*1.9,2241)-0.5)+0.05*(vnoise(x*7,y*7,2239)-0.5)*det(px,0.05,0.15);
  if(px<0.03&&room>0.02){ // ribosomes, singly and in clusters
    voro(x,y,0.062,0.95,2242);D+=0.24*det(px,0.008,0.03)*aa(0.0115-vF,px)*(h2(vI,vJ,2240)<0.62?1:0)}
  if(px<0.3&&room>0.05){
    const w=det(px,0.1,0.3);
    voro(x,y,1.35,0.72,2243);
    const f=h2(vI,vJ,2244),g=h2(vI,vJ,2246),t=(flat?0.05:1)*TAU*h2(vI,vJ,2245),c=cos(t),s=sin(t),u=vDx*c+vDy*s,v=vDy*c-vDx*s;
    if(f<0.46*rich){
      // It gives way to the edge of the cell, so that it stays whole in a narrow branch.
      const B=0.15+0.07*h2(vI,vJ,2247),A=B+0.05+0.32*g*g,V=v+0.10*u*u-0.03,d=mn(B-hyp(mx(0,abs(u)-A+B),V),room-0.05);
      if(d>-0.03&&room>0.12){
        // Cristae: flat folds of the inner membrane that reach in from either side by turns
        const k=Math.round(u/0.066),q=k&1?V:-V,e=0.0095-hyp(u-k*0.066-0.012*sin(V*19+k*2.1),mx(0,q-B*(0.05+0.6*h2(vI*7+k,vJ,2249)))),z=det(px,0.006,0.022),
          cr=0.61+(0.26*line(abs(e),0.0045,px)-0.20*aa(e-0.002,px))*sstep(0.018,0.030,d);
        D=mix(D,mix(0.59,cr,z),w*aa(d,px));D+=0.26*w*(line(abs(d-0.004),0.0045,px)+0.8*line(abs(d-0.021),0.004,px))}
    }else if(f<0.66){
      const r=0.07+0.13*g*g,d=mn(r-hyp(u,v*1.15),room-0.04);
      if(d>-0.02&&room>0.1){D=mix(D,0.17+0.35*(h2(vI,vJ,2248)<0.25?1:0),w*aa(d,px));D+=0.36*w*line(abs(d),0.006,px)}
    }else if(f<0.66+0.2*rich&&room>0.1){ // long flat sacs, studded with ribosomes
      const z=v+0.09*sin(u*3.1+g*9)+0.03*sin(u*8),k=Math.round(z/0.135),q=z-k*0.135,len=0.62-0.09*abs(k+g-0.5)-0.22*g;
      if(abs(k)<1+3*g){
        const d=mn(0.021-hyp(q,mx(0,abs(u)-len)),room-0.06);
        if(d>-0.03){D=mix(D,0.27,w*aa(d,px));D+=0.30*w*line(abs(d),0.005,px)+0.22*det(px,0.008,0.03)*aa(0.011-hyp(d+0.016,(u*22-floor(u*22)-0.5)/22),px)}}}}
  return D
}
// ----- the urinary side -----
// Foot processes stand side by side along the membrane, a slit of about 40 nm between two. Some join a larger process that arches over them, the
// others belong to the next podocyte and end freely. Density at (s,q) in emDen; returns how much of the point a cell covers.
const EMP=0.50;
let emA=0,emB=0,emC=0,emE=0,emPod=99;
// The arch over the place s of a curve: how far from its middle, half its length, its height and its thickness.
function emArch(O,id,s,L){
  const n=mx(1,Math.round(L/3.6)),p=L/n,k0=floor(s/p);
  let best=0.35;
  for(let e=-1;e<2;e++){
    const k=k0+e,j=((k%n)+n)%n;
    if(h2(j,id,2251)>0.62)continue;
    const mid=(k+0.5+0.36*(h2(j,id,2252)-0.5))*p,half=p*(0.24+0.17*h2(j,id,2253)),a=s-mid,c=0.60+0.8*h2(j,id,2254)**1.5,t=0.12+0.19*h2(j,id,2255);
    // The room is judged once for the whole arch.
    if(abs(a)-half<best&&c+t<0.8*mn(emAt(O,O.room,id,mid),mn(emAt(O,O.room,id,mid-0.8*half),emAt(O,O.room,id,mid+0.8*half)))){best=abs(a)-half;emA=a;emB=half;emC=c;emE=t}}
  return best<0.35
}
function emEdge(j,id){return 0.42*(h2(j,id,2256)-0.5)}
function emFeet(x,y,px,O,q,s,id,room,body){
  // body: um from the cell body of a podocyte above, negative inside it
  const L=O.len[id],n=mx(2,Math.round(L/EMP)),p=L/n,w=det(px,0.05,0.2);
  let feet=-99,d=-99,slit=0;
  if(w){
    const k0=floor(s/p);
    for(let e=-1;e<=1;e++){
      const k=k0+e,j=((k%n)+n)%n,b0=(k+emEdge(j,id))*p,b1=(k+1+emEdge((j+1)%n,id))*p,f=h2(j,id,2257),g=h2(j,id,2258),
        lean=0.7*(g-0.5)*sstep(0.05,0.4,q),a=abs(s-(b0+b1)/2-lean*(q-0.05)),hw=(b1-b0)/2-0.021;
      let top=mn(0.8*emAt(O,O.room,id,(b0+b1)/2),0.16+0.62*f*f*f+0.12*g),W=hw*(1-0.24*sstep(0.10,0.36,q)*sstep(0.2,0.5,top));
      if(f>0.36&&emArch(O,id,(b0+b1)/2,L)&&abs(emA)<0.86*emB){ // a stem of the arch
        top=9;W=hw*(1-0.5*sstep(0.04,0.3,q));if(q>emC*(1-0.45*(emA/emB)**2))W=-1}
      const c=mn(W,0.13);
      let z=W<0?-9:top>8?W-a:c-hyp(mx(0,a-W+c),mx(0,q-top+c));
      if(z>0&&top<8)z=mn(W-a,top-q);
      // The sole is flat, with rounded corners.
      z=mn(z,q-0.010+0.03-hyp(0.03,mx(0,a-W+0.03)*0.9));
      feet=mx(feet,z)}
    d=feet;
    if(emArch(O,id,s,L)){
      const t=emA/emB,qc=emC*(1-0.45*t*t),e=emE*(1-0.45*t*t)-hyp(q-qc,mx(0,abs(emA)-emB))+0.05*(vnoise(s*2.2,id,2259)-0.5);
      d=-sMin(-d,-e,0.13)}
    if(px<0.02){ // the diaphragm of the slit
      const k=Math.round(s/p),j=((k%n)+n)%n,b=(k+emEdge(j,id))*p;
      if(abs(s-b)<0.05&&feet<0.003)slit=0.5*line(abs(q-0.05),0.0045,px)*det(px,0.004,0.02)}
  }
  const all=body<0.5?-sMin(-d,body,0.16):d,cover=aa(all,px),
    // actin runs along the soles
    actin=0.17*sstep(0.13,0.02,q)+0.09*sstep(0.6,0.1,q);
  let D=0.53+actin+0.12*(vnoise(x*17,y*17,2260)-0.5)*det(px,0.02,0.06)+0.06*(vnoise(x*5,y*5,2261)-0.5);
  if(body<0)D=mix(D,emCytoplasm(x,y,px,-body,0.49,1),sstep(0,-0.15,body));
  D+=0.42*emSkin(all,px);
  emDen=mix(0.035,D,cover)+slit*(1-cover);
  if(w<1){ // from further away the feet blend into one gray layer
    const far=mix(0.035+0.36*sstep(0.55,0.2,q),0.50,aa(-body,px));emDen=mix(far,emDen,w)}
  if(slit>0.1&&cover<0.5)gLab='Slit diaphragm';
  else gLab=cover*w+(1-w)*(q<0.4?1:0)>0.5?body<0?'Podocyte':feet>-0.02||w<0.5?'Podocyte foot process':'Podocyte process':q<0.2&&w>0.5?'Filtration slit':'Urinary space';
  return cover
}
// ----- the wall -----
function emMembrane(x,y,px,q,t,s,bare=1){
  // Lamina densa between two paler layers.
  const z=-q/t,w=det(px,0.02,0.09),f=vnoise(x*19,y*19,2262)-0.5,g=vnoise(s*2.6+4,q*17,2263)-0.5;
  gLab=px>0.03?'Glomerular basement membrane':z<0.2?'Lamina rara externa':z>0.82?'Lamina rara interna':'Lamina densa';
  return 0.405-w*(0.13*bare*sstep(0.22,0.06,z)+0.12*sstep(0.80,0.95,z))+w*0.09*f+0.035*g
}
let emWall=0,emGi=0;   // how thick the lining is here; the curve of the basement membrane last looked at
function emLining(s,id){return 0.062+0.05*vnoise(s*1.9,id,2265)+0.4*sstep(0.70,0.95,vnoise(s*0.5,id*3.7,2264))}
function emEndothelium(x,y,px,O,q,s,id,nuc){
  // q: um into the capillary. nuc: distance from the endothelial nucleus.
  const L=O.len[id],n=mx(3,Math.round(L/0.2)),p=L/n,w=det(px,0.025,0.1),stalk=sstep(0.6,1.5,-emAt(O,O.deep,id,s)),
    e=emLining(s,id)+0.09*stalk+0.5*sstep(1.6,0.2,nuc);
  let d=mn(q-0.004,e-q),gap=false;
  emWall=e;
  if(w){
    const k=Math.round(s/p),j=((k%n)+n)%n,g=abs(s-(k+0.34*(h2(j,id,2267)-0.5))*p)-0.037,c=e/2;
    // A pore is there or not as a whole, by the thickness of the lining at its middle.
    if(g<c&&nuc>1.7&&h2(j,id,2266)<0.72&&emLining(k*p,id)<0.15&&emAt(O,O.deep,id,k*p)>-0.75){
      gap=g<0&&q<e;d=mix(d,c-hyp(c-g,q-c),w)}}
  d=-sMin(-d,nuc-0.18,0.3);
  const c=aa(d,px),D=(d>0.12?emCytoplasm(s+17*id,q,px,d-0.05,0.55,0.7,true):0.56+0.11*(vnoise(x*14,y*14,2268)-0.5)*det(px,0.02,0.07))+0.36*emSkin(d,px),
    // Plasma: a fine, uneven precipitate.
    pl=0.11+(0.12*(vnoise(x*37,y*37,2269)-0.5)*det(px,0.012,0.05)+0.10*(vnoise(x*13,y*13,2270)-0.5)+0.035*(vnoise(x*3.1,y*3.1,2238)-0.5))*det(px,0.03,0.2),
    under=sstep(0.02,0.004,q)*det(px,0.004,0.02);
  emDen=mix(mix(pl,0.3,under),D,c*mix(0.72,1,w));
  gLab=c>0.5?'Endothelium':gap&&q<0.12?'Endothelial fenestra':'Capillary lumen';
  return c
}
// The stalk: matrix like the membrane, and between it the branches of the mesangial cells. nuc: distance from the nearest nucleus.
function emBranch(x,y){
  const X=x+0.5*vnoise(x*0.9,y*0.9,2274),Y=y+0.5*vnoise(x*0.9,y*0.9,2275);
  return 0.66*vnoise(X*0.62,Y*0.62,2271)+0.34*vnoise(X*1.5,Y*1.5,2272)
}
function emMesangium(x,y,px,edge,nuc,few=0){
  const g=emBranch(x,y),c=vnoise(x*9,y*9,2273),f=g-0.50-few+0.42*sstep(2.1,0.2,nuc)-0.34*sstep(0.45,0.03,edge);
  // Near the outline turn the value into a length, so that the membrane is equally thin everywhere.
  let d=f*1.1;if(px<0.08&&abs(d)<0.16)d=mix(f/mx(0.22,hyp(emBranch(x+0.012,y)-g,emBranch(x,y+0.012)-g)/0.012),d,sstep(0.10,0.16,abs(d)));
  const b=vnoise(x*1.5,y*1.5,2272),cell=aa(d,px),w=det(px,0.03,0.2),
    // fine strands without order
    M=0.40+0.05*(c-0.5)*w+0.075*(vnoise(x*3.1+2*b,y*1.3-x*0.9,2276)-0.5)+0.05*(vnoise(x*24+9*b,y*7,2277)-0.5)*det(px,0.015,0.05),
    C=emCytoplasm(x,y,px,d-0.03,0.60,0.75)+0.32*emSkin(d,px);
  gLab=cell>0.5?'Mesangial cell':'Mesangial matrix';
  return mix(M,C,cell)
}
function emTuft(x,y,px,u,v){
  const T=tfT;
  tuftField(T,u,v);emPu=u;emPv=v;
  const F=tfF,C=tfC,g=tfG,scar=T.sick&&tfL===T.adhere,far=px>0.35,rule=tfRule?tfRule.em||{}:{},G=T.gbm,what=g<0?0:T.fill[g];
  oMarker=1;
  const cr=T.cres?mn(crescentIn(T,u,v),F-1.1-T.out):-99;
  if(F>14&&cr<-1){gLab='Urinary space';oMarker=1.035;return}
  if(cr>-1)crescentBend(u,v,px);
  // cells near the point
  const a=floor((u+T.w)/TFB),b=floor((v+T.w)/TFB),k=b*T.m+a,Q=T.cells,near=T.wide||(T.wide=listCells(T,TFN_EM));
  let nuc=99,nk=-1,body=99,red=-99,white=-99,lobes=-99,pmn=false,nucE=9,nucM=9;   // nucE, nucM: the nearest nucleus of the endothelium and of the mesangium
  if(a>=0&&b>=0&&a<T.m&&b<T.m)for(let p=near.at[k];p<near.at[k+1];p++){
    const c0=near.list[p],q=c0*TFC,dx=u-Q[q],dy=v-Q[q+1],kind=Q[q+6];
    if(kind===3){
      redCut(dx*Q[q+4]+dy*Q[q+5],dy*Q[q+4]-dx*Q[q+5],mx(px,0.001),Q[q+2],hi(c0,T.i*3+T.j,2210),0.93);
      if(redSection.edge>red)red=redSection.edge;
      continue}
    if(kind===4||kind===5){
      const e=(kind===4?3.75:Q[q+2]+1.15)-hyp(dx,dy)+0.55*(vnoise(x*0.9,y*0.9,2284)-0.5);
      if(e>white){white=e;pmn=kind===4;lobes=pmn?pmnNucleus(dx,dy,hi(c0,T.i*3+T.j,2211),px):emNucleus(x,y,dx,dy,Q,q,px,0.2)}
      continue}
    if(kind===7&&cr>-1)crescentNear(dx,dy,Q,q);
    const d=kind===6?hyp(dx,dy)*0.27-0.9-1.25*speck(x/1.14,y/1.13):-emNucleus(x,y,dx,dy,Q,q,px,Q[q+8]);
    if(d<nuc){nuc=d;nk=q}
    if(!kind)nucE=mn(nucE,d);else if(kind===1)nucM=mn(nucM,d);
    if(kind===2){
      const l=hyp(dx,dy)/9.6,top=2.5*(1-l*l)+0.9+T.out,low=0.95+T.out+0.35*vnoise(x*0.7,y*0.7,2281),
        // The cytoplasm reaches out along the wall as a tongue between two levels. Where it is 0.26 um thick it ends in a round tip.
        end=1-(low-T.out-0.24)/2.5,tongue=l*l<end?abs(F-(top+low)*0.5)-(top-low)*0.5+0.2:hyp(F-low-0.33,(l-sqrt(mx(0,end)))*9.6)-0.13,
        z=sMin(d-0.75-0.4*vnoise(x*0.5,y*0.5,2282),tongue,0.9);
      if(z<body)body=z}}
  let D=0,done=false;
  if(nuc<0){
    const kind=Q[nk+6];
    D=kind===6?0.9:emChromatin(x,y,-nuc,px,kind===2||kind===7?0.8:0.25)+0.3*line(abs(nuc+0.012),0.010,px);
    gLab=kind===2?'Podocyte nucleus':kind===7?'Nucleus of a crescent cell':kind===1?'Mesangial cell nucleus':kind===6?'Karyorrhexis':'Endothelial nucleus';done=true}
  const E=far?null:emSet(T);
  if(!done&&cr>-0.35){D=emCrescent(x,y,px,T,u,v,cr);done=true}
  if(!done&&F>0){
    let q=F,s=0,id=0,room=4;
    if(E&&F<2.4&&emLook(E.gbm,u,v)&&emQ>0){q=emQ;s=emS;id=emI;room=mix(E.gbm.room[emK],E.gbm.room[E.gbm.nxt[emK]],emV)}
    if(E){
      let part=-1,up=0,flat=T.eff;
      if(q<2.4){
        if(rule.spikes&&!scar){part=emSpikes(x,y,px,E.gbm,q,s,id,room);up=emTop}
        else if(rule.humps){part=emHumps(x,y,px,E.gbm,q,s,id,room);if(emHump<0.34){flat=true;up=mx(0,q-emHump)}}}
      if(part>=0)D=part;
      else{(flat?emEffaced:emFeet)(x,y,px,E.gbm,rule.humps&&up?q-up+0.02:q-up,s,id,mx(0.3,room-up),mx(body,0.5+up-q));D=emDen}
    }else{
      const out=T.out*0.9,z=aa(-body,px),t=T.eff?0.75:0.55;
      D=F<out?0.56:mix(0.035+(T.eff?0.44:0.36)*sstep(t,0.2,F-out),0.50,z);
      gLab=F<out?'Subepithelial deposit':z>0.5?'Podocyte':F-out<0.45?T.eff?'Effaced foot processes':'Podocyte foot process':'Urinary space'}
    if(T.gaps&&gLab==='Urinary space'){const c=sstep(0.30,0.31+0.25*px,crescentFibrin(T,u,v));if(c>0){D=mix(D,emFibrin(x,y,px),c);if(c<0.5)gLab='Urinary space'}}
    done=true}
  if(!done){
    // inside the outline: capillary, membrane or stalk
    let q=F,s=0,cap=-C-G-(g<0?0:tuftInner(T,u,v,g)),cs=0,ci=0;emGi=0;
    if(E){
      if(F>-1.8-G&&emLook(E.gbm,u,v)){q=mix(emQ,F,sstep(-G-0.25,-G-1.4,mx(emQ,F)));s=emS;emGi=emI}
      if(cap<1.6&&cap> -1.6&&emLook(E.cap,u,v)){cap=-emQ;cs=emS;ci=emI}}
    // Where a loop borders on the urinary space, its wall is membrane all the way to the endothelium. Over the stalk matrix comes between.
    const wall=E&&g>=0&&!T.inn[g]?mix(mx(0.6*G,-q-cap),G,sstep(0.02,0.12,C-F)):G;
    if(cap>0&&(!what||what===FILL.cells)){
      if(red>0.02){D=mix(0.12,0.90+0.03*(vnoise(x*1.7,y*1.7,2283)-0.5),aa(red-0.02,px));gLab='Red blood cell'}
      else if(white>0&&cap>0.14)D=emLeukocyte(x,y,px,mn(white,cap-0.12),lobes,pmn);
      else if(E){
        emEndothelium(x,y,px,E.cap,cap,cs,ci,nucE);D=emDen;
        if(rule.tubules&&gLab==='Endothelium')D=emTubules(x,y,px,mn(emWall-cap,cap),D)}
      else{const c=aa(0.2-cap,px),n=aa(0.3-nucE,px);D=mix(0.12,0.56,mx(0.7*c,n));gLab=c>0.5?'Endothelium':'Capillary lumen'}
    }else if(cap>0){
      if(what===FILL.amyloid)D=emFibrils(x,y,px);
      else if(what===FILL.fibrin)D=emFibrin(x,y,px);
      else if(what===FILL.foam){ // droplets of lipid, washed out
        voro(x,y,0.95,0.8,2285);const d=0.30+0.16*h2(vI,vJ,2286)-vF;
        D=mix(emCytoplasm(x,y,px,cap,0.46,0.4),0.14,aa(d,px))+0.3*emSkin(d,px);gLab='Foam cell'}
      else{D=(what===FILL.hyaline?0.64:0.45)+0.05*(vnoise(x*2,y*2,2287)-0.5)+0.05*(vnoise(x*17,y*17,2288)-0.5)*det(px,0.02,0.06);
        gLab=what===FILL.hyaline?tfRule.names.hyaline:tfRule.names.scar}
    }else if(q>-wall){
      // Amyloid grows into the membrane from within, deeper in some places than in others. (from further away there are no curves to follow)
      const deep=rule.felt?1.35-1.5*T.sick*(E?vnoise(s*0.55,emGi*3.1,2289):vnoise(u*0.55,v*0.55,2289))-0.12*vnoise(x*9,y*9,2289):9,t=sstep(deep-0.08,deep+0.08,-q/wall);
      D=t<1?emMembrane(x,y,px,q,wall,s,T.out?0:1):0;
      if(t>0)D=mix(D,emFibrils(x,y,px),t)}
    else if(g>=0&&T.inn[g]&&(C< -G-0.01||C-F<0.1))if(rule.split)D=emSplit(x,y,px,E&&E.gbm,-q-wall,-cap,s,emGi,nucM);else if(rule.fluff)D=emFluff(x,y,px,-q-wall,-cap,s,emGi);else{D=rule.felt?emFibrils(x,y,px):emDeposit(x,y,px,0.70);if(!rule.felt)gLab='Subendothelial deposit'}
    else{
      const edge=mn(-q-wall,-cap);
      let lump=-1;
      if(rule.lumps&&!far){
        lump=q>-wall-1.6?emBeneath(x,y,E.gbm,s,emGi,-q-wall,rule.lumps*T.sick):-9;
        if(lump<0)lump=mx(lump,emLumps(T,x,y,u,v,0.42*rule.lumps*T.sick))}
      if(lump>0&&nucM>0.12){D=emDeposit(x,y,px,0.76);gLab='Mesangial deposit'}
      else if(rule.felt){
        D=emFibrils(x,y,px);
        if(nucM<0.9)D=mix(D,emMesangium(x,y,px,edge,nucM),aa(0.7-nucM,px))}
      else{
        D=emMesangium(x,y,px,edge,nucM,(scar?0.24:rule.few||0)+(lump>-0.5?0.55*sstep(-0.45,-0.1,lump):0));
        for(let n=0;n<T.nod.length;n+=3){const d=hyp(u-T.nod[n],v-T.nod[n+1]);if(d<T.nod[n+2])D+=0.045*sin(d*2.6+7*vnoise(x*0.22,y*0.22,2290))*sstep(T.nod[n+2],T.nod[n+2]-2,d)}
}}
  }
  if(T.gaps&&nuc>0){const k=aa(emTear(T,u,v),px);if(k>0){const part=gLab;D=mix(D,emFibrin(x,y,px),k);if(k<0.5)gLab=part}}
  oMarker=1+mx(0,mn(1,D+emGrain(x,y,px)))
}
// Gray of a print. Tissue without a drawing of its own takes its density from the light microscope.
function emColor(x,y,px){
  const D=oMarker>=1?oMarker-1:mn(0.95,0.035+0.40*oE+0.50*oH+0.62*oR+0.8*oK+0.5*oY+(oE+oH>0.05?emGrain(x,y,px):0));
  cR=cG=cB=252-236*mx(0,mn(1,D))
}
