// ===== interlacing bundles of smooth muscle =====
// The muscle of the bladder and of the uterus is woven from bundles that run in different directions. Each bundle is a patch of its own, longer
// along its fibers than across them. Some lie in the plane of the section, some pass through it obliquely and some are cut across. The connective
// tissue is what is left between them: a thin layer along their sides, wider where three or more meet, and there it carries small vessels.
// Its fibers run along the outline of the nearest bundle.
// A weave holds how the bundles of one organ lie: size, the usual distance between them (um); wide, half the usual width of the connective tissue;
// flat and cut, the shares that lie in the plane and that are cut across; part, the share of the coat that is connective tissue, and more, how much
// of it a pixel 300 um wide misses by looking at the nearest band alone (both measured, so that the coat keeps its tone); sh, the
// outline that most of them follow. top and end (um below that outline): the borders between which the connective tissue carries small vessels, if
// it does, and clear says of a place (mm) whether there may be one. Organs that run into each other share one weave.
// Where the muscle gives way to another tissue along its length, keep(X,Y,p) tells by the middle of a bundle (mm) whether it still belongs to the
// muscle, so that no bundle is cut there. fill draws that tissue where it takes the place of the connective tissue, and rim the one that lies
// against the coat from within, if that is not loose connective tissue. seam: the last bundles keep connective tissue on the side of those lost.
function weave(size,wide,flat,cut,part,more,sh,top,end,clear){
  return {size,wide,flat,cut,part,more,sh,top,end,clear,keep:null,zone:0,fill:null,rim:null,seam:false,seeds:new Map(),blocks:[],near:[],vessels:[]}}
// The muscle of the uterus. The deepest stroma of the endometrium lies directly on it and dips between its bundles.
function uterineWeave(sh){
  const b=weave(500,14,0.46,0.34,0.099,0.7,sh);
  b.rim=(x,y,px)=>uterineStroma(x,y,px,1,gOrg==='Cervix');
  return b}
// The end of a coat whose bundles lie at mm(X,Y) mm along it: they are lost over the last reach mm either way, larger ones together.
function weaveEnd(b,mm,reach){
  b.zone=reach+1.6;
  b.keep=(X,Y,p)=>mm(X,Y)>2*reach*(0.55*h2(p.g,3,1829)+0.45*h2(p.i,p.j,1829)-0.5)}
function mbKept(b,p){return p.kept===undefined?p.kept=b.keep(p.x/1000,p.y/1000,p):p.kept}
// The share of its neighbors that a bundle has lost (0 to 1). One that is left among few others is slimmer and tapers to its ends.
function mbLone(b,p){
  if(p.lone===undefined){
    let n=0,m=0;
    for(let k=-2;k<=2;k++)for(let l=-2;l<=2;l++){
      const q=mbSeed(b,p.i+k,p.j+l);
      if(q!==p&&hyp(q.x-p.x,q.y-p.y)<1.5*b.size&&mbStands(b,q)){m++;if(!mbKept(b,q))n++}}
    p.lone=m?n/m:0}
  return p.lone}
// The larger bundle a fascicle belongs to: the nearest of a coarser set of places, near being counted along the wall. All its fascicles run much
// the same way, whether that is in the plane or across it. a: the way the wall runs here.
function mbGroup(b,x,y,a){
  const S=b.size*2.3,c=cos(a),s=sin(a),i=floor(x/S),j=floor(y/S);
  let m=1e18,I=0,J=0;
  for(let n=-2;n<=2;n++)for(let k=-2;k<=2;k++){
    const h=hi(i+k,j+n,1802),dx=(i+k+0.5+((h&65535)/65536-0.5)*1.3)*S-x,dy=(j+n+0.5+((h>>>16)/65536-0.5)*1.3)*S-y,
      u=(dx*c+dy*s)/1.55,v=(dy*c-dx*s)*1.55,d=u*u+v*v;
    if(d<m){m=d;I=i+k;J=j+n}}
  return hi(I,J,1803)}
// One fascicle: its middle, the direction of its fibers and the three coefficients of the squared distance from it, which is short along the fibers.
function mbSeed(b,i,j){
  const key=(i+4096)*8192+j;
  let p=b.seeds.get(key);
  if(p)return p;
  const S=b.size,h=hi(i,j,1783),x=(i+0.5+((h&65535)/65536-0.5)*1.7)*S,y=(j+0.5+((h>>>16)/65536-0.5)*1.7)*S;
  let a=TAU*vnoise(x/2600,y/2600,1786);
  if(b.sh){
    const X=x/1000,Y=y/1000,m=sdf(b.sh,X+0.3,Y)-sdf(b.sh,X-0.3,Y),n=sdf(b.sh,X,Y+0.3)-sdf(b.sh,X,Y-0.3);
    if(m||n)a=atan2(m,-n)}
  // Most bundles follow the wall, give or take half a right angle. Some cross it.
  const g=mbGroup(b,x,y,a),t=h2(g,1,1785),k=h2(i,j,1784)<0.84?h2(g,2,1784):h2(i,j,1804),kind=k<b.flat?0:k<1-b.cut?1:2;
  a+=(t<0.78?1.3*(t/0.78-0.5):(t-0.89)/0.11*1.57)+0.55*(h2(i,j,1785)-0.5);
  const c=cos(a),s=sin(a),l=kind===0?1.5+0.55*h2(i,j,1787):1.1+0.4*h2(i,j,1787),r=0.76+0.48*h2(i,j,1788),A=1/(l*l*r*r),B=l*l/(r*r);
  p={i,j,x,y,g,kind,c,s,r,stands:undefined,a:A*c*c+B*s*s,b:2*c*s*(A-B),d:A*s*s+B*c*c,lip:l/r,len:S*l*r,
    kept:undefined,lone:undefined,turn:kind===1?1.8+1.9*h2(g,3,1789):1,off:b.wide*(0.3+2.6*h2(i,j,1790)*h2(i,j,1791)),
    ou:4096*h2(i,j,1792),ov:4096*h2(i,j,1793),tone:0.95+0.1*h2(i,j,1794)};
  if(b.seeds.size>9000)b.seeds.clear();
  b.seeds.set(key,p);return p}
// Whether this place holds a fascicle. It gives way to a larger one that is close by either one's measure, so that none lies inside another.
function mbStands(b,p){
  if(p.stands===undefined){
    p.stands=true;const m=0.24*b.size*b.size;
    for(let n=-3;n<=3&&p.stands;n++)for(let k=-3;k<=3;k++){
      if(!n&&!k)continue;
      const q=mbSeed(b,p.i+k,p.j+n);
      if(q.r<p.r||q.r===p.r&&q.i*9+q.j<p.i*9+p.j)continue;
      const x=p.x-q.x,y=p.y-q.y;
      if(q.a*x*x+q.b*x*y+q.d*y*y<m||p.a*x*x+p.b*x*y+p.d*y*y<m){p.stands=false;break}}}
  return p.stands}
// The fascicles that can matter anywhere in one small square: five numbers for each in v (middle and coefficients), the fascicles themselves in p.
// One counts if its border can come within reach (um) of a point here. The answer is exact, so the squares may be larger where samples lie far apart.
function mbNear(b,x,y,f){
  const S=b.size,q=S/f,i=floor(x/q),j=floor(y/q),k=(i&15)+16*(j&15)+256*(f>>1);
  let c=b.near[k];
  if(c&&c.i===i&&c.j===j)return c;
  const X=(i+0.5)*q,Y=(j+0.5)*q,I=floor(X/S),J=floor(Y/S),h=q*0.7072,l=(I&7)+8*(J&7);
  let all=b.blocks[l],up=1e9,lip=0;
  if(!all||all.i!==I||all.j!==J){
    all=b.blocks[l]={i:I,j:J,p:[],d:new Float64Array(81)};
    for(let n=-4;n<=4;n++)for(let m=-4;m<=4;m++){const p=mbSeed(b,I+m,J+n);if(mbStands(b,p))all.p.push(p)}}
  const P=all.p,d=all.d,near=[];
  for(let m=0;m<P.length;m++){
    const p=P[m],dx=X-p.x,dy=Y-p.y,e=sqrt(p.a*dx*dx+p.b*dx*dy+p.d*dy*dy);
    d[m]=e-h*p.lip;if(e+h*p.lip<up)up=e+h*p.lip}
  for(let m=0;m<P.length;m++)if(d[m]<up)lip=mx(lip,P[m].lip);
  for(let m=0;m<P.length;m++)if(d[m]<up+(P[m].lip+lip)*8.6*b.wide)near.push(P[m]);
  const v=new Float64Array(near.length*5);
  for(let m=0,n=0;m<near.length;m++){const p=near[m];v[n++]=p.x;v[n++]=p.y;v[n++]=p.a;v[n++]=p.b;v[n++]=p.d}
  return b.near[k]={i,j,p:near,v}}
// The fascicle whose place this is, before any are lost.
function mbOwner(b,x,y){
  const c=mbNear(b,x,y,4),v=c.v;let m=1e18,o=0;
  for(let i=0,l=0;i<c.p.length;i++,l+=5){const dx=x-v[l],dy=y-v[l+1],d=v[l+2]*dx*dx+v[l+3]*dx*dy+v[l+4]*dy*dy;if(d<m){m=d;o=i}}
  return c.p[o]}
// Half the width of the connective tissue between two fascicles, n (0 to 1) being how loose the muscle is here: wide between two larger bundles,
// and within one a thin layer that comes down to a hairline here and there.
function mbGap(b,p,q,n){
  const h=h2(p.i+q.i,p.j+q.j,1795);
  if(b.keep&&!b.seam&&mbKept(b,p)!==mbKept(b,q))return b.fill?b.size*(0.02+0.06*h):0.7;
  return p.g===q.g?mx(0.7,b.wide*(0.12+0.5*h)*sstep(0.3,0.8,n+0.5*(h-0.5))):b.wide*(0.4+1.3*h*h)*(0.3+1.4*n)}
// mbE: um inside the muscle, negative in the connective tissue. (mbX,mbY): the way it grows. mbP: the bundle whose place this is.
// gi and go: depth in the coat below its inner and its outer border, where the bundles round off as they do beside one another. far: half a wide
// pixel (um). The distance is then found that far into the muscle, and mbW is how wide the connective tissue nearest by is.
let mbE=0,mbX=0,mbY=0,mbP=null,mbW=0;
let mbSh=null,mbOn=null;   // the outline that gi and go are measured from: mbSh, which a tube sets for one call of detrusor, or that of the weave
const mbD=new Float64Array(81);
function mbAt(b,x,y,gi,go,f=4,far=0){
  // The outlines are bent a little, and where they shift one way the muscle is looser too (n).
  const S=b.size,k=2.1/S,n=vnoise(x*k,y*k,1781),X=x+0.17*S*(n-0.5),Y=y+0.17*S*(vnoise(x*k+37,y*k,1781)-0.5),
    c=mbNear(b,X,Y,f),v=c.v,N=c.p.length;
  let m=1e18,o=0;
  for(let i=0,l=0;i<N;i++,l+=5){const dx=X-v[l],dy=Y-v[l+1],d=v[l+2]*dx*dx+v[l+3]*dx*dy+v[l+4]*dy*dy;mbD[i]=d;if(d<m){m=d;o=i}}
  const p=c.p[o];
  if(b.keep&&!mbKept(b,p)){mbP=p;mbE=1e3;mbX=mbY=0;return}   // (the ground of a bundle that is lost)
  const D=sqrt(m)+1e-9,l0=o*5,dx=X-v[l0],dy=Y-v[l0+1],gx=(v[l0+2]*dx+0.5*v[l0+3]*dy)/D,gy=(0.5*v[l0+3]*dx+v[l0+4]*dy)/D,
    soft=b.wide*(0.6+1.3*n),reach=mx(3*soft,far)+2.9*b.wide;
  let se=0,nx=0,ny=0,e1=far+1;
  mbW=0;
  for(let i=0,l=0;i<N;i++,l+=5){
    if(i===o)continue;
    const lim=D+(p.lip+c.p[i].lip)*reach;
    if(mbD[i]>lim*lim)continue;
    const e=sqrt(mbD[i]),ex=X-v[l],ey=Y-v[l+1],hx=(v[l+2]*ex+0.5*v[l+3]*ey)/e-gx,hy=(0.5*v[l+3]*ex+v[l+4]*ey)/e-gy,q=hyp(hx,hy),t=(e-D)/q;
    if(t>reach)continue;
    const w=mbGap(b,p,c.p[i],n),r=(t-w)/soft;
    if(t-w<e1){e1=t-w;mbW=2*w}
    if(r<3){const z=exp(-r)-0.049787;se+=z;nx+=z*hx/q;ny+=z*hy/q}}
  if(b.fill&&b.keep&&mbLone(b,p)>0.15){
    const q=hyp(gx,gy),r=(S*(0.66-0.27*p.lone)-D)/(q*soft);
    if(r<3){const z=exp(-r)-0.049787;se+=z;nx-=z*gx/q;ny-=z*gy/q}}
  // The two borders of the coat undulate, and each bundle keeps its own distance from them.
  const lim=mx(3*soft,far)+0.3*S+p.off;let g=gi,u=go;
  if(g<lim)g-=0.3*S*vnoise(1.7*x/S,1.7*y/S,1825);
  if(u<lim)u-=0.3*S*vnoise(1.7*x/S,1.7*y/S,1826);
  const inner=g<u;g=mn(g,u)-p.off;
  if(g<e1){e1=g;mbW=(inner?gi:go)-g}
  if(g<3*soft){
    const z=exp(-g/soft)-0.049787;se+=z;
    if(mbOn){
      const xx=x/1000,yy=y/1000,u=sdf(mbOn,xx+0.1,yy)-sdf(mbOn,xx-0.1,yy),w=sdf(mbOn,xx,yy+0.1)-sdf(mbOn,xx,yy-0.1),q=(inner?z:-z)/(hyp(u,w)||1);
      nx+=q*u;ny+=q*w}}
  mbP=p;
  if(se>0){mbE=-Math.log(se*1.052396)*soft;const q=hyp(nx,ny)||1;mbX=nx/q;mbY=ny/q}else{mbE=3*soft;mbX=mbY=0}
  if(far){if(se<=0||e1<mbE)mbE=e1}
}
// The share of a wide pixel that is connective tissue, a band mbW um wide whose nearer edge lies mbE um away.
function mbCover(px){
  const h=px/2;
  if(mbE>=0)return mx(0,mn(mbW,h-mbE))/px;
  return (mn(h,-mbE)+mn(h,mx(mbW+mbE,-mbE)))/px}
const DTE=0.45*(0.9785-0.0174*0.45);   // the tone of the connective tissue between the bundles from far off (as fibro gives it)
// The outermost cells of a bundle do not end on one line.
function mbFray(x,y){return 7*(vnoise(x/31,y/31,1796)-0.5)+3*(vnoise(x/9,y/9,1797)-0.5)}
// How far inside its bundle the middle of a nucleus (X,Y) near the sample (x,y) lies.
function mbInside(b,x,y,gi,go,X,Y){
  const t=mbOn&&mn(gi,go)<200?1000*(sdf(mbOn,X/1000,Y/1000)-sdf(mbOn,x/1000,y/1000)):0;
  mbAt(b,X,Y,gi+t,go-t);return mbE+mbFray(X,Y)}
// fw: how far the tissue that b.fill draws takes the place of the connective tissue here. spare: whether a vessel (middle and radius, um) may stand.
// The answer is false, and nothing is drawn, where the nearest bundle is one that the muscle has lost to its neighbor.
function detrusor(x,y,px,lab,b,gi=1e6,go=1e6,fw=0,spare=null){
  gLab=lab;mbOn=mbSh||b.sh;mbSh=null;
  if(px>=300){const e0=oE,h0=oH;oE+=0.777-0.085*b.cut;oH+=0.049+0.017*b.cut;lobMix(b.part,DTE,FIBH,e0,h0);return}
  mbAt(b,x,y,gi,go,px<8?4:px<40?2:1,px<40?0:px/2);
  const p=mbP;
  if(b.keep&&!mbKept(b,p))return false;
  let e=mbE;
  if(px<12&&abs(e)<6)e+=det(px,4,12)*mbFray(x,y);
  if(b.end&&e<2&&px<40&&mbVessel(b,x,y,px,spare))return;
  const c=px<40?aa(-e,px):mn(1,mbCover(px)*(1+b.more*(px-30)/270)),e0=oE,h0=oH;
  if(c<1){if(p.kind===2)mbAcross(b,p,x,y,px,e,gi,go);else mbAlong(b,p,x,y,px,e,gi,go);oE=e0+(oE-e0)*p.tone}
  if(c>0){
    if(c>0.5)gLab='Interstitial connective tissue';
    const E=oE,H=oH;oE=e0;oH=h0;
    mbBetween(b,x,y,px,-e,gi,go,p,fw);
    if(c<=0.5)gLab=lab;
    if(c<1){const s=oE-e0,t=oH-h0;oE=E;oH=H;lobMix(c,s,t,e0,h0)}}
}
// At the neck of the bladder, beside the prostate, the outer connective tissue (tad um thick) thins away and the bundles end one by one in the
// fibromuscular stroma, which reaches in between them.
let neckIn=0;   // (0 outside the prostate, 1 well inside it)
function neckStroma(o,x,y,go,tad){ // how far its stroma takes the place of the connective tissue, go um from the outer border of the coat
  neckIn=sstep(0.3,-0.7,sdf(o.prostate,x/1000,y/1000));
  return neckIn*sstep(1100,200,go+tad*neckIn)}
function detrusorNeck(x,y,px,lab,o,gi,go,tad){
  const w=neckStroma(o,x,y,go,tad),k=neckIn;
  if(k<=0)return detrusor(x,y,px,lab,o.weave,gi,go);
  detrusor(x,y,px,lab,o.weave,gi,go+tad*k-k*620*vnoise(x/640,y/640,1828),w)
}
// A bundle in the plane of the section or oblique to it (p.turn: how much shorter that makes its nuclei). The fibers undulate and draw together
// towards both ends. A nucleus near the edge is drawn whole, if the bundle has room for it at its own place.
function mbAlong(b,p,x,y,px,e,gi,go){
  const dx=x-p.x,dy=y-p.y,k=p.turn,U=dx*p.c+dy*p.s,z=U/p.len,bend=1+0.8*mn(1,z*z),u=U*k+p.ou;
  let v=(dy*p.c-dx*p.s)*bend+p.ov,q=0,E=0.777,H=0.049;
  if(px<12){q=2.2*vnoise(u/190,v/70,50);v+=5*sin(u/41+q)}
  if(px>4&&px<390)E+=0.083*sstep(4,8,px)*lowGrain(u*0.18,v);
  if(px<12){E+=0.26*(vnoise(u/60,v/4.5,51)-0.5)*det(px,3,12);
    if(px<5){voro(u/7,v,7.5,0.9,52);const w=det(px,2,5);let h=0;
      if(abs(vDy)<3.2&&h2(vI,vJ,53)<0.55){
        const l=6.1+5*h2(vI,vJ,1820),n=1.2+0.5*h2(vI,vJ,1821),t=0.16*(h2(vI,vJ,1822)-0.5),r=vDx*7,o=vDy;
        h=nucl(r,o,l,n,1,t,px,1.6+0.3*h2(vI,vJ,1823),0.3);
        if(cellEdge&&(h>0||cellTry)){
          const w=k*(t-0.122*cos(u/41+q))/bend,m=hyp(1,w),a=r/k,g=dy*p.c-dx*p.s-(v-p.ov-o-5*sin((u-r)/41+q))/bend;
          if(!cellAsk(vI,vJ,52,a*p.c-g*p.s,a*p.s+g*p.c,l/k,n,(p.c-w*p.s)/m,(p.s+w*p.c)/m,true))h=0}
        if(h>0&&e<2*l+3){
          const uc=U-r/k,vc=(v-p.ov-o-5*sin((u-r)/41+q))/bend,d=mbInside(b,x,y,gi,go,p.x+uc*p.c-vc*p.s,p.y+uc*p.s+vc*p.c);
          if(mbP!==p||d<abs(mbX*p.c+mbY*p.s)*l/k+abs(mbY*p.c-mbX*p.s)*n+0.5)h=0}}
      H=mix(H,h,w)}}
  oE+=E;oH+=H;
}
// A bundle cut across.
function mbAcross(b,p,x,y,px,e,gi,go){
  let E=0.692,H=0.066;   // (measured: what the cell borders and nuclei come to)
  if(px>4&&px<390)E+=0.083*sstep(4,8,px)*lowGrain(x,y);
  if(px<5){voroB(x,y,7.2,0.8,54);const w=det(px,1.5,5);E+=(0.048-0.22*line(vB,0.4,px))*w;let h=0,r=0;
    if(vF<2.25+px&&h2(vI,vJ,55)<0.33)r=mn(1.55+0.7*h2(vI,vJ,1824),cellInr(vI,vJ,7.2,0.8,54)-0.1);   // (as in smusX: whole within its own cell)
    if(r>0.9&&vF<r+px){h=nucl(vDx,vDy,r,r*0.92,1,0,px,1.8,0.3);if(cellEdge&&(h>0||cellTry)&&!cellAsk(vI,vJ,54,vDx,vDy,r,r*0.92,1,0))h=0;if(h>0&&e<7&&(mbInside(b,x,y,gi,go,x-vDx,y-vDy)<r+0.4||mbP!==p))h=0}
    H=mix(H,h,w)}
  oE+=E;oH+=H;
}
// The connective tissue between the bundles, r um from the nearest. Its fibers keep a constant distance from that bundle. Towards the inner border
// of the coat (gi um away) it runs into the tissue there, and towards the end of the muscle into the one that takes over (fw: see detrusor). Each
// nucleus belongs to one of the two, by its own place.
// Where the muscle ends in other muscle (no keep), a thin layer of the connective tissue itself is left round each bundle.
let mbTaken=0;   // the share of the tissue that takes over in what is not connective tissue of the muscle
function mbShare(x,y,w){return w>0?sstep(0.42,0.58,1.6*w-0.3+0.6*(vnoise(x/85,y/85,1827)-0.5)):0}
function mbOther(b,x,y,gi,fw,r){ // the share of the other tissue, r um outside the nearest bundle
  const s=b.size,q=b.rim?mbShare(x,y,sstep(0.55*s,0.3*s,gi)):sstep(0.3*s,0,gi);
  let t=mbShare(x,y,fw);
  if(t>0&&r<30&&!b.keep)t*=mix(1,sstep(4,13,r+12*(vnoise(x/70,y/70,1831)-0.5)),sstep(0,20,gi));
  const f=t+(1-t)*q;
  mbTaken=t>0?t/f:0;
  return f}
function mbOtherAt(b,x,y,gi,go,fw,X,Y){
  const t=mbOn?1000*(sdf(mbOn,X/1000,Y/1000)-sdf(mbOn,x/1000,y/1000)):0;
  if(fw>0&&!b.keep)mbAt(b,X,Y,gi+t,go-t);
  return mbOther(b,X,Y,gi+t,fw,-mbE)}
function mbBetween(b,x,y,px,r,gi,go,p,fw){
  const f=mbOther(b,x,y,gi,fw,r),e0=oE,h0=oH,few=FIBH*(1-det(px,2,5));   // (few: what nuclei too small to see come to)
  let e1=0,h1=0,own=true;   // (own: no nucleus of the other tissue lies here)
  if(f>0){
    const t=mbTaken;
    if(t<1){if(b.rim){if(r<9&&px<CELL_PX)cellEdge=true;b.rim(x,y,px)}else fibro(x,y,px,0.42,0)}
    if(t>0){const e=oE,h=oH,g=gLab;oE=e0;oH=h0;b.fill(x,y,px,gi);if(t<0.5)gLab=g;oE=mix(e,oE,t);oH=mix(h,oH,t)}
    if(f>=1)return;
    e1=oE-e0;h1=oH-h0;oE=e0;oH=h0;
    if(px<4&&vF<9+px){const k=mbOtherAt(b,x,y,gi,go,fw,x-vDx,y-vDy)>=0.5;if(h1>few){own=!k;if(!k)h1=few}}}
  const l=gLab;
  gLab='Interstitial connective tissue';
  let E=px>4?fibFar(px,0.45,0.0112,0.0023,0.0083):0.45,h=0;
  if(px>8&&px<390)E*=1+0.135*sstep(8,20,px)*lowGrain(x,y);
  if(px<20){
    const d=det(px,4,20),q=r+p.ov+14*vnoise(x/120,y/120,1798)+3.5*vnoise(x/24,y/24,1799),t=3*vnoise(x/70,y/70,904),
      n=0.6*vnoise(q/4.3,t,905)+0.4*vnoise(q/2.4+17.3,9.1-t,906);
    E*=1+d*((n-0.5)*0.95+(vnoise(x/11,y/11,908)-0.5)*0.2);if(n<0.3)E*=1-d*0.62*sstep(0.3,0.17,n);
    if(px<5){
      voro(x,y,36,0.9,1800);
      if(vF<8.5&&h2(vI,vJ,1801)<0.45){
        // Ask at the middle of the nucleus which way the fibers run and whether there is room for it.
        const X=vDx,Y=vDy,i=vI,j=vJ;mbAt(b,x-X,y-Y,gi,go);
        if((!f||mbOtherAt(b,x,y,gi,go,fw,x-X,y-Y)<0.5)&&mbE< -1.8&&(mbX||mbY)&&(!cellEdge||cellAsk(i,j,1800,X,Y,6.5,1.25,-mbY,mbX)))
          h=nucl(X,Y,6.5,1.25,-mbY,mbX,px,1.9,0.15)*det(px,2,5)}}}
  if(f>0){
    if(f>=0.5)gLab=l;
    const n=own&&h>0?0:f;
    oE+=mix(E,e1,f);oH+=mix(few+h,h1,own?n:1)
  }else{oE+=E;oH+=few+h}
}
// In each square of a coarse grid the widest place between the bundles may hold a small vessel, which must fit there whole.
function mbVesselIn(b,i,j){
  const k=(i&15)+16*(j&15);
  let v=b.vessels[k];
  if(v&&v.i===i&&v.j===j)return v;
  v=b.vessels[k]={i,j,x:0,y:0,a:0,b:0,c:1,s:0,wall:0,sd:hi(i,j,1806)&65535,artery:false};
  if(h2(i,j,1805)>0.85)return v;
  const V=1.35*b.size,at=(x,y)=>{mbAt(b,x,y,1e6,1e6);return -mbE};
  let r=0,X=0,Y=0;
  for(let n=0;n<64;n++){
    const x=(i+0.17+0.66*((n&7)+h2(i,n,1807))/8)*V,y=(j+0.17+0.66*((n>>3)+h2(j,n,1808))/8)*V,q=at(x,y);
    if(q>r){r=q;X=x;Y=y}}
  for(let t=26;t>2;t/=1.7)for(let n=0;n<8;n++){
    const x=X+t*cos(n*PI/4),y=Y+t*sin(n*PI/4);
    if(abs(x/V-i-0.5)>0.33||abs(y/V-j-0.5)>0.33)continue;
    const q=at(x,y);if(q>r){r=q;X=x;Y=y}}
  const R=mn(r-3,8+0.075*b.size*h2(i,j,1809));
  if(R<6)return v;
  const dep=1000*sdf(b.sh,X/1000,Y/1000);
  if(mn(dep-b.top,b.end-dep)<2.2*R+20||b.clear&&!b.clear(X/1000,Y/1000))return v;
  // Let it lie along the cleft, where there is more room.
  let best=0,a=0;
  for(let n=0;n<8;n++){const c=cos(n*PI/8),s=sin(n*PI/8),q=mn(at(X+R*c,Y+R*s),at(X-R*c,Y-R*s));if(q>best){best=q;a=n*PI/8}}
  v.artery=h2(i,j,1810)<0.42;
  v.x=X;v.y=Y;v.c=cos(a);v.s=sin(a);v.b=R*(v.artery?1:0.72+0.28*h2(i,j,1811));v.a=R*(1+(v.artery?0.25:0.9)*c01(best/R-0.25));
  v.wall=v.artery?mn(0.5*R,3.2+0.27*R):mn(0.4*R,2.6+0.06*R);
  return v}
// Nuclei round the wall of a small vessel, unequal in length, in spacing and in tilt. b: depth of the point in the wall, bm: of the row.
function ringU(th,r,b,bm,n,a,l,px,dens,ves,sd){
  const t=(th/TAU+0.5)*n,m=floor(t);let h=0;
  for(let q=m-1;q<m+2;q++){
    const k=((q%n)+n)%n;if(h2(k,sd,1812)<0.24)continue;
    const s=0.44*(h2(k,sd,1813)-0.5),z=nucl(b-bm-0.7*a*(h2(k,sd,1814)-0.5),(t-q-0.5-0.72*(h2(k,sd,1815)-0.5))*TAU*r/n,
      a*(0.85+0.35*h2(k,sd,1816)),l*(0.6+0.75*h2(k,sd,1817)),sqrt(1-s*s),s,px,dens,ves);
    if(z>h)h=z}
  return h}
function mbVessel(b,x,y,px,spare){
  const V=1.35*b.size,v=mbVesselIn(b,floor(x/V),floor(y/V));
  if(!v.a)return false;
  const dx=x-v.x,dy=y-v.y,u=dx*v.c+dy*v.s,t=dy*v.c-dx*v.s,d=gutVenDepth(u,t,v.a,v.b,TAU*h2(v.sd,0,1818));
  if(d<=0||spare&&!spare(v.x,v.y,v.a))return false;
  const w=det(px,1.5,5),far=det(px,16,40),e0=oE,h0=oH,th=atan2(t/v.b,u/v.a),r=(v.a+v.b)/2;
  gLab=v.artery?'Arteriole':'Venule';
  if(d<v.wall){
    const lin=v.wall-d<2.3;   // the lining, and outside it muscle cells or a few pericytes
    oE+=lin?0.46:v.artery?0.8:0.62;
    oH+=lin?0.05+mix(0.2,ringU(th,r-v.wall,d,v.wall-1.25,mx(5,Math.round(TAU*r/15)),0.95,3.7,px,1.85,0.2,v.sd),w):
      0.06+mix(0.11,ringU(th,r-d,d,(v.wall-2.3)/2,mx(4,Math.round(TAU*r/(v.artery?17:26))),mn(1.2,(v.wall-2.3)*0.36),v.artery?5:4.4,px,1.75,0.28,v.sd+7),w);
  }else{
    oE+=0.05;let red=0;const occ=0.45+0.5*h2(v.sd,0,1819);
    if(w){
      voro2(u,t,7.36,0.57,v.sd);
      if(vF<5&&h2(vI,vJ,v.sd+1)<occ&&gutVenDepth(u-vDx,t-vDy,v.a,v.b,TAU*h2(v.sd,0,1818))>v.wall+3.6)red=redFree(vDx,vDy,px,3.37,hi(vI,vJ,v.sd+2));
      if(vF2<5&&h2(wI,wJ,v.sd+1)<occ&&gutVenDepth(u-wDx,t-wDy,v.a,v.b,TAU*h2(v.sd,0,1818))>v.wall+3.6)red=mx(red,redFree(wDx,wDy,px,3.37,hi(wI,wJ,v.sd+2)))}
    oR+=mix(0.39*occ*sstep(0,6,d-v.wall),1.36*red,w*w)}
  if(far<1){oE=e0+mix(DTE,oE-e0,far);oH=h0+mix(FIBH,oH-h0,far);oR*=far;if(far<0.5)gLab='Interstitial connective tissue'}
  return true}
