// A few compound tubuloalveolar glands caught along their ducts. Most
// of the surrounding acini are still cut across. Each list has its own
// opening into a prostatic sinus beside the urethral crest.
function prostaticPaths(sag){
  const trees=[];
  let branch;
  function start(...p){
    const b=branchList();trees.push(b.paths);branch=b.branch;
    branch('Prostatic duct',...p)}
  function twig(...p){branch('Branch of prostatic duct',...p)}
  // A narrow neck, then two or three irregular, communicating sacs.
  // Keep the terminal dilatations on the scale of the other acini.
  function end(x,y,angle,k){
    const n=2+(k%2);
    for(let i=0;i<n;i++){
      const t=angle+(i-(n-1)/2)*(0.83+0.14*h2(k,i,1031)),u=cos(t),v=sin(t);
      const d=0.39+0.18*h2(k,i,1032),a=0.088+0.049*h2(k,i,1033),w=i%2?0.064:-0.057;
      branch('Prostatic acinus',x,y,0.041, x+0.14*u,y+0.14*v,0.031,
        x+(d-0.13)*u-w*v,y+(d-0.13)*v+w*u,a*0.81,
        x+(d-0.068)*u,y+(d-0.068)*v,a*0.65, x+d*u+w*v,y+d*v-w*u,a);
      const tree=trees[trees.length-1];
      tree[tree.length-1].folds=(X,Y)=>0.042*sstep(0.18,0.36,hyp(X-x,Y-y))*(vnoise(X/0.066,Y/0.066,1036)-0.5)}}
  if(!sag){
    for(const side of [-1,1]){
      const r=side<0;
      start(1.41,906.98,0.121, 1.72,906.68,0.119, 2.6,905.8,0.1, 4.1,905,0.083, 5.25,903.3,0.069, r?7:6.4,901.8,0.048);
      twig(4.1,905,0.061, 5.6,905.31,0.053, 7.45,905.49,0.047, r?9.7:10.2,904.65,0.036);
      twig(7.45,905.49,0.04, 8.9,906.23,0.042, 10.8,906.34,0.038);
      twig(5.25,903.3,0.042, 6.24,902.99,0.04, 8.88,902.83,0.034);
      end(r?7:6.4,901.8,-0.64,r?1:2);end(r?9.7:10.2,904.65,-0.58,r?2:3);
      end(10.8,906.34,0.14,r?3:4);end(8.88,902.83,-0.14,r?4:5);
      start(1.93,907.6,0.112, 2.33,907.24,0.105, 3.4,906.98,0.091, 5.5,907.71,0.079,
        7.8,908.25,0.067, 10,908.06,0.053, r?12.4:12.8,907.79,0.039);
      twig(5.5,907.71,0.061, 6.01,909.46,0.057, 7.45,911.65,0.049, 8.68,r?913.24:912.87,0.039);
      twig(6.01,909.46,0.045, 5.15,910.87,0.044, 4.96,912.85,0.036);
      twig(7.8,908.25,0.049, 9.54,909.44,0.048, 11.23,910.25,0.037);
      end(r?12.4:12.8,907.79,-0.24,r?5:6);end(8.68,r?913.24:912.87,0.89,r?6:7);
      end(4.96,912.85,1.59,r?7:8);end(11.23,910.25,0.45,r?8:9);
      if(r)for(const tree of trees)for(const p of tree)for(const pt of p.pts)pt[0]*=-1}
  }else{
    start(-38.99,890.87,0.12, -38.52,891.09,0.112, -37.39,891.12,0.087, -35.76,890.07,0.067, -34.19,889.34,0.039);
    twig(-37.39,891.12,0.056, -36.8,890.19,0.047, -36.39,888.35,0.038);
    end(-34.19,889.34,-0.48,1);end(-36.39,888.35,-1.2,2);
    start(-42.17,896.88,0.127, -41.75,897.13,0.121, -40.66,897.35,0.101, -38.59,896.63,0.076, -36.9,895.34,0.061, -34.82,894.72,0.042);
    twig(-38.59,896.63,0.059, -37.26,896.92,0.052, -35.04,897.47,0.041);
    twig(-36.9,895.34,0.044, -36.12,894.25,0.041, -34.38,893.13,0.038);
    end(-34.82,894.72,-0.13,3);end(-35.04,897.47,0.29,4);end(-34.38,893.13,-0.49,5);
    start(-43.91,899.75,0.117, -43.49,900.01,0.111, -42.25,900.19,0.101, -40.61,899.91,0.081, -38.61,899.16,0.062, -36.94,899.35,0.045);
    twig(-40.61,899.91,0.054, -39.5,900.93,0.05, -38.28,901.56,0.038);
    twig(-42.25,900.19,0.062, -41.83,901.78,0.048, -41.06,903.29,0.041);
    end(-36.94,899.35,0.17,6);end(-38.28,901.56,0.53,7);end(-41.06,903.29,1.07,8)}
  return trees}

// Use the same combined outline for the lumen, the two rows of nuclei
// and the clearance test at the centre of each neighbouring gland.
// The two prostate boxes fit in 128 by 96 cells of the 430 µm lattice.
function prCell(i,j){return i+128*(j-2050)+120}
function prostaticTrees(sag){
  const trees=[],excluded=new Uint8Array(128*96),grid=[];
  for(const paths of prostaticPaths(sag)){
    const {edges}=ductOutline(paths,0.057,0.006,null,0.093);
    const [x,y]=paths[0].pts[1];
    const b=ductIndex(edges,0.042,0.46,(r,a)=>abs(a.x-x)<0.69&&abs(a.y-y)<0.69?0.31:0.18,false);
    b.x=x;b.y=y;
    // Measure a separate perimeter at the level of each nuclear row.
    // An inward fold gets fewer cells, an outward bend more.
    let S=0,B=0;
    for(const a of edges){
      const k=a.k0+a.k1;
      a.secret=S;a.basal=B;
      S+=mx(0,a.l*1000+16.3*k);B+=mx(0,a.l*1000+21.9*k)}
    b.S=S/Math.round(S/6.7);b.B=B/Math.round(B/11.5);b.rows=[];
    const occupied=new Set();
    for(const a of edges){
      const w=abs(a.x-x)<0.8&&abs(a.y-y)<0.8?0.57:0.32;
      for(let j=floor((a.y+mn(0,a.dy)-w-880)*4);j<=floor((a.y+mx(0,a.dy)+w-880)*4);j++)
        for(let i=floor((a.x+mn(0,a.dx)-w)*4);i<=floor((a.x+mx(0,a.dx)+w)*4);i++)occupied.add(i+j*300)}
    for(const k of occupied)(grid[k]||(grid[k]=[])).push(b);
    trees.push(b)}
  // Keep complete acini clear of the new wall. Include the full thickness
  // of the stroma round the oblique coronal urethra in the same test.
  for(const b of trees)for(const a of b.edges){
    const i0=floor(a.x/0.43),j0=floor(a.y/0.43),i1=floor((a.x+a.dx)/0.43),j1=floor((a.y+a.dy)/0.43);
    for(let j=mn(j0,j1)-2;j<=mx(j0,j1)+2;j++)for(let i=mn(i0,i1)-2;i<=mx(i0,i1)+2;i++){
      const id=prCell(i,j);
      if(excluded[id])continue;
      const h=hi(i,j,351),X=(i+0.5+((h&65535)/65536-0.5)*0.85)*0.43,Y=(j+0.5+((h>>>16)/65536-0.5)*0.85)*0.43;
      const x=X-a.x,y=Y-a.y,t=c01((x*a.dx+y*a.dy)*a.q);
      if(hyp(x-t*a.dx,y-t*a.dy)<0.045+cellInr(i,j,430,0.85,351)/1000)excluded[id]=1}}
  if(!sag)for(let j=2104;j<=2118;j++)for(let i=-10;i<=10;i++){
    const h=hi(i,j,351),X=(i+0.5+((h&65535)/65536-0.5)*0.85)*0.43,Y=(j+0.5+((h>>>16)/65536-0.5)*0.85)*0.43;
    const r=cellInr(i,j,430,0.85,351)/1000;
    if(hyp(X/2.3,(Y-906.5-0.25*X*X)/0.45)<1.6+hyp(r/2.3,r*(1+abs(X)*0.5+r*0.25)/0.45))excluded[prCell(i,j)]=1}
  return {grid,excluded,trees}}

// The lamina propria of the prostatic urethra has no border of its own. Smooth
// muscle of the stroma around it frays into it, strand by strand along the
// fibers. z is the depth past its end in µm, negative within it. k scales the
// breadth over which they mingle. Towards the bladder and the apex, bundles of
// the sphincter lie there instead, and prTake falls from 1 to 0.
let prTake=1;
function prFray(x,y,z,k,fine){
  const f=c01(1+z/(170*k)),b=4*f*(1-f),
    m=b?sstep(0.34,0.66,f+b*(0.62*(vnoise(x/85,y/85,1830)-0.5)+0.6*fine*(fibTex(x,y)-0.5))):f;
  return m&&prTake<1?m*mbShare(x,y,prTake):m}
function prMuscle(x,y){return 1.02-0.6*vnoise(x/150,y/150,352)-0.4*vnoise(x/61+7,y/61+3,358)>0.5}
// at(x,y) gives the depth for the centers of cells, up to a constant. duct
// rises from 0 to 1 where the paler, more cellular lamina propria of the
// ejaculatory duct takes over.
function prostaticLamina(x,y,px,z,k,at,duct=0){
  gLab='Lamina propria';
  const near=z> -170*k-12&&k>0,z0=near&&px<8?z-at(x,y):0;
  if(px<8&&duct<1){
    voro(x,y,110,0.9,142);
    if(vF<9&&h2(vI,vJ,143)<0.4*(1-duct)){
      const a=x-vDx,b=y-vDy,out=vF>6.5;
      if(!near||z0+at(a,b)< -12&&prFray(a,b,z0+at(a,b),k,1)<0.4){
        gLab='Capillary';
        if(out){oE+=0.5;oH+=0.4}else oR+=rbcM(x,y,px,146,0.7)*1.3;
        return}}}
  const m=near?prFray(x,y,z,k,det(px,4,12)):0,w=det(px,7,20),e=oE,h=oH;
  let E=0.48,H=0.05;
  if(w&&m<1&&duct<1){
    oE=oH=0;
    fibro(x,y,px,0.5,147);cellsN(x,y,px,22,0.2,2.3,1.9,0.2,148);
    E=mix(E,oE,w);H=mix(H,oH,w)}
  if(duct>0&&m<1){
    const v=det(px,1.5,6);
    oE=oH=0;if(v)lamina(x,y,px);
    E=mix(E,mix(0.278,oE,v),duct);H=mix(H,mix(0.09,oH,v),duct)}
  if(m>0){
    oE=oH=0;
    prostateStroma(x,y,px);
    E=mix(E,oE,m);H=mix(H,oH,m);
    if(m>0.5)gLab='Fibromuscular stroma'}
  if((near||duct>0)&&px<5)H=mix(H,prFrayNuclei(x,y,px,k,z0,near?at:null,duct),det(px,2,5));
  oE=e+E;oH=h+H}
// Every nucleus belongs to one tissue, by its own center.
function prFrayNuclei(x,y,px,k,z0,at,duct){
  let h=0;
  const own=(a,b)=>at&&prFray(a,b,z0+at(a,b),k,1)>0.5;
  voro(x,y,36,0.9,909);
  if(vF<8.5&&h2(vI,vJ,910)<0.45){
    const dx=vDx,dy=vDy,a=x-dx,b=y-dy;
    if(own(a,b)?!prMuscle(a,b):h2(vI,vJ,911)>=duct){fibDir(a,b);h=nucl(dx,dy,6.5,1.25,fbC,fbS,px,1.9,0.15)}}
  voro2(x,y,19,0.9,52);
  let dx=vDx,dy=vDy,hit=vF<9&&h2(vI,vJ,53)<0.5;
  const bx=wDx,by=wDy,hit2=vF2<9&&h2(wI,wJ,53)<0.5;
  for(let i=0;i<2;i++){
    if(hit&&prMuscle(x-dx,y-dy)&&own(x-dx,y-dy)){
      fibDir(x-dx,y-dy);h=mx(h,nucl(dx,dy,7.5,1.4,fbC,fbS,px,1.75,0.3))}
    dx=bx;dy=by;hit=hit2}
  if(duct<1)h=mx(h,prFrayCells(x,y,px,22,0.2*(1-duct),2.3,1.9,148,own));
  if(duct>0)h=mx(h,prFrayCells(x,y,px,9.6,0.42*duct,2.4,1.95,132,own));
  return h}
// The leukocytes of cellsN, those of the lamina propria alone.
function prFrayCells(x,y,px,size,occ,r,dens,seed,own){
  voro2(x,y,size,0.9,seed);
  let h=0,s=r*(0.85+0.3*h2(vI,vJ,seed+2));
  if(vF<s+px&&h2(vI,vJ,seed+1)<occ&&!own(x-vDx,y-vDy))h=nucl(vDx,vDy,s,s*0.88,1,0,px,dens,0.2);
  if(vF2<r*1.2+px&&h2(wI,wJ,seed+1)<occ&&!own(x-wDx,y-wDy)){
    s=r*(0.85+0.3*h2(wI,wJ,seed+2));h=mx(h,nucl(wDx,wDy,s,s*0.88,1,0,px,dens,0.2))}
  return h}
// Depths for the plain wall, and round the mouth of a prostatic duct.
let prWall=null,prMouth=null;
function prDepthWall(x,y){return 1000*sdf(prWall,x/1000,y/1000)}
function prDepthMouth(x,y){return sMin(1000*ductDistance(prMouth,x/1000,y/1000)-24,1000*sdf(prWall,x/1000,y/1000)-260,160)}
function urethralFray(o){
  return (x,y,px,z,tmp,tad)=>{
    prTake=tmp+tad>1?neckStroma(o,x,y,tmp,tad):1;
    if(prTake>0){prWall=o.sh;prostaticLamina(x,y,px,z,1,prDepthWall);prTake=1;return true}
    prTake=1;return false}}

// The urothelium turns into each duct of the sagittal cut round a lip, and
// thins there to the two rows of the ductal epithelium. Walk along both lips
// once. p is the length along the rounded surface every 10 µm of delta, the
// depth below the urethra less that beside the duct, and q the length along
// the plain outline there. The last urothelial cell ends at end.
function prLips(b,ur){
  const lips=[],e=0.001,at=(X,Y)=>{
    const u=1000*sdf(ur,X,Y),f=1000*ductDistance(b,X,Y);
    return {g:sMin(f,u,160),delta:u-f,s:1000*brS}};
  sdfD(ur,b.x,b.y,e);
  const tx=-sgY,ty=sgX;
  for(const side of [-1,1]){
    let X=b.x+0.6*side*tx,Y=b.y+0.6*side*ty,ex=-side*tx,ey=-side*ty;
    const P=[];
    for(let i=0;i<1000;i++){
      const gx=(at(X+e,Y).g-at(X-e,Y).g)/2,gy=(at(X,Y+e).g-at(X,Y-e).g)/2,l=hyp(gx,gy)||1,a=at(X,Y);
      const w=-gy*ex+gx*ey<0?-1:1;
      X-=a.g*gx/(l*l*1000);Y-=a.g*gy/(l*l*1000);
      ex=-w*gy/l;ey=w*gx/l;
      if(i>30){
        const c=at(X,Y);
        P.push({X,Y,L:2*i,delta:c.delta,duct:c.s,ur:1000*sarc(ur,X,Y)});
        if(c.delta>470)break}
      X+=ex*0.002;Y+=ey*0.002}
    const find=(d,k)=>{
      let i=1;while(i<P.length-1&&P[i].delta<d)i++;
      return mix(P[i-1][k],P[i][k],c01((d-P[i-1].delta)/(P[i].delta-P[i-1].delta)))};
    const track=(sign,k)=>{
      const far=find(160*sign,k),L=find(160*sign,'L'),way=far<find(0,k)?-1:1,p=[],q=[];
      for(let i=0;i<=17;i++){const d=10*mn(16,i)*sign;q.push(find(d,k));p.push(far-way*abs(L-find(d,'L')))}
      return {p,q,way}};
    const duct=track(1,'duct'),far=find(410,'duct');
    lips.push({x:find(0,'X'),y:find(0,'Y'),ur:track(-1,'ur'),duct,
      grade:250/(far-find(160,'duct')),end:Math.round(far/25)*25})}
  return lips}
function prDucts(o){
  if(!o.ducts){
    o.ducts=prostaticTrees(!!o.ur);
    if(o.ur)for(const b of o.ducts.trees)b.lips=prLips(b,o.ur)}
  return o.ducts}
function prLip(b,X,Y,delta,s){
  const [a,c]=b.lips;
  return (delta<0?hyp(X-a.x,Y-a.y)<hyp(X-c.x,Y-c.y):abs(s-a.duct.p[0])<abs(s-c.duct.p[0]))?a:c}
// This lining at depth g, T thick, s along the duct.
function prUrothelium(x,y,px,g,T,delta,s,l,ur){
  if(px>=20){gLab='Mucosa';oE+=0.48;oH+=0.05;if(immuneStain)uroBand(g,T,px);return}
  let t=delta<0?1000*sarc(ur,x/1000,y/1000):s,jit=0.85;
  const cell=g<13?25:9.8,d=abs(delta);
  if(d<160){
    // Put a cell border on the lip itself.
    const a=delta<0?l.ur:l.duct,i=floor(d/10),f=d/10-i,p=mix(a.p[i],a.p[i+1],f);
    t=p+(t-mix(a.q[i],a.q[i+1],f))*sstep(40,160,d)+(Math.round(a.p[0]/cell)*cell-a.p[0])*(1-d/160);
    jit*=sstep(4,22,abs(p-a.p[0]))}
  const z=abs(s-l.end);
  if(delta>160&&z<60){t+=(Math.round(l.end/cell)*cell-l.end)*sstep(60,4,z);jit*=sstep(4,22,z)}
  uroThin=64-T;
  if(uroThin)uroGrade=4*(sstep(410,120,delta-5*l.grade)-sstep(410,120,delta+5*l.grade));
  mucUro(t,g,px,x,y,260,null,0,jit);
  uroThin=0;
  const w=det(px,7,20);
  if(w<1){oE=mix(0.48,oE,w);oH=mix(0.05,oH,w);if(immuneStain)uroBand(g,T,px)}
}
// An oblique cut through the lining, as in the coronal section.
function uroOblique(x,y,px){
  gLab='Urothelium';oE+=0.42;oH+=0.06;
  const n=cellsN(x,y,px,9.5,0.85,2.5,1.75,0.4,356);
  if(immuneStain)uroMark(1,h2(vI,vJ,357),n,det(px,1.5,6))}

function prostaticDuct(x,y,px,o){
  const X=x/1000,Y=y/1000,sag=!!o.ur;
  const group=prDucts(o);
  const nearby=group.grid[floor(X*4)+floor((Y-880)*4)*300];
  if(!nearby)return false;
  for(const b of nearby){
    const f=ductDistance(b,X,Y);
    // Outside the indexed band a distant edge can be the only one
    // in a square and give a spurious negative distance. The deepest
    // point of any of these lumina is less than 0.25 mm from its wall.
    if(abs(f)>0.27)continue;
    let g=f*1000;
    const s=brS*1000,name=brName,mouth=abs(X-b.x)<0.66&&abs(Y-b.y)<0.66;
    let uro=0,u=1e4;
    if(mouth){
      const z=(Y-906.5-0.25*X*X)/0.45,q=hyp(X/2.3,z);
      if(!sag&&z>0)continue;
      u=sag?sdf(o.ur,X,Y)*1000:1000*(q-1)*q/(hyp(X/5.29-X*z/0.9,z/0.45)||1);
      const delta=u-g;
      if(delta< -160)continue;
      g=sMin(g,u,160);
      if(g>0)g/=sqrt(0.5+0.5*c01(abs(delta)/160)**2);
      // The urothelium turns a short way down each duct. Round the
      // outer border of its lamina propria independently of the lumen.
      const outer=sag?sMin(f*1000-24,u-260,160):sMin(f*1000-24,u-78,140);
      uro=sstep(410,120,delta);
      if(delta<0)gOrg='Prostatic urethra';else gOrg=name;
      if(g<0){gLab='Lumen';oE+=0.04*sstep(0,260,u);return true}
      if(sag&&g<24+40*uro){
        const l=prLip(b,X,Y,delta,s);
        if((s-l.end)*l.duct.way<0||delta<0){prUrothelium(x,y,px,g,24+40*uro,delta,s,l,o.ur);return true}
        uro=0}
      if(!sag&&uro===1&&g<64){uroOblique(x,y,px);return true}
      if(g>=24+40*uro){
        if(!sag&&(delta<0&&q<1.22||outer<0)){uroOblique(x,y,px);return true}
        if(sag&&outer<0){prWall=o.ur;prMouth=b;prostaticLamina(x,y,px,outer,1,prDepthMouth);return true}
        if(uro>0){gOrg='Prostate';return false}}}
    const gland=name==='Prostatic acinus';
    if(g>=24+40*uro){
      if(g>=47)return false;
      gOrg='Prostate';gLab='Fibromuscular stroma';
      const t=prostateStroma(x,y,px);
      if(px<5)prRim(x,y,px,0,0,0,x,y,0,t,b);
      return true}
    gOrg=gland?'Prostate':name;
    if(g<0){gLab=gland?'Gland lumen':'Lumen';oE+=0.04;return true}
    if(uro>0){uroOblique(x,y,px);return true}
    gLab=gland?'Glandular epithelium':'Ductal epithelium';
    const w=det(px,1.5,5);
    oE+=mix(0.52,0.3,sstep(9,14,24-g));oH+=0.05+mix(0.13,w?prDuctNuclei(x,y,px,b):0,w);
    if(ductStain)prMark(x,y,px,24-g,0.8,w);
    return true}
  return false}

// Lay out whole ellipses in slide coordinates. Intersect adjacent offset
// segments at their bisector, and discard a nucleus if a tighter fold
// would put it outside the epithelium. Keep only recently visited bins.
function prDuctCells(b,k){
  const cells=[];
  for(let i=b.first[k];i<b.first[k+1];i++){
    const a=b.edges[b.idx[i]],dx=a.dx/a.l,dy=a.dy/a.l;
    for(let row=0;row<2;row++){
      const z=row?21.9:16.3,base=row?a.basal:a.secret,pitch=row?b.B:b.S,l=a.l*1000+z*(a.k0+a.k1);
      for(let j=floor(base/pitch);j<=(base+l)/pitch;j++){
        const off=(j+0.5)*pitch+0.88*(h2(j,row,1034)-0.5)-base;
        if(off<0||off>=l)continue;
        const tang=off-z*a.k0,r=z+(h2(j,row,1035)-0.5)*(row?0.41:1.08);
        const x=a.x*1000+dx*tang+dy*r,y=a.y*1000+dy*tang-dx*r;
        if(abs(ductDistance(b,x/1000,y/1000)*1000-r)>0.45)continue;
        if(b.lips&&b.lips.some(c=>abs((1000*a.t+tang-c.end)*c.duct.way+5)<(row?8.2:7.5)))continue;
        cells.push({x,y,dx,dy,row})}}}
  return {k,cells}}
function prDuctNuclei(x,y,px,b){
  const k=floor((y/1000-b.y0)/b.step)*b.cols+floor((x/1000-b.x0)/b.step);
  let a=b.rows[k&63];if(!a||a.k!==k)a=b.rows[k&63]=prDuctCells(b,k);
  let h=0;
  prBasal=0;
  for(const c of a.cells){
    const dx=x-c.x,dy=y-c.y;
    if(abs(dx)<10&&abs(dy)<10){
      h=mx(h,nucl(dx,dy,c.row?1.05:2.92,c.row?3.04:2.32,c.dy,-c.dx,px,c.row?1.9:1.8,c.row?0.2:0.4));
      if(c.row&&ductStain)prBasalNucleus(c.x,c.y)}}
  return h}
