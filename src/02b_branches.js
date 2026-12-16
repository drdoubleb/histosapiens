// One path per branch, given as x, y and lumen radius (mm) at each knot.
// The dense centre lines are needed only while tracing the common outline.
function branchList(){
  const paths=[];
  function branch(name,...p){
    const pts=[],r=[];
    for(let i=0;i<p.length;i+=3){pts.push([p[i],p[i+1]]);r.push(p[i+2])}
    paths.push({name,pts,r})}
  return {paths,branch}}
function branchGrid(paths,step,cell,cols,pad){
  const grid=[];
  for(const p of paths){
    const xy=crSpline(p.pts,false,step),rad=radS(p.r);
    let i=0;
    for(let j=0;j<p.pts.length-1;j++){
      const [x,y]=p.pts[j],[u,v]=p.pts[j+1],m=Math.ceil(hyp(x-u,y-v)/step);
      for(let a=0;a<m;a++,i+=2){
        const X=xy[i],Y=xy[i+1],dx=xy[i+2]-X,dy=xy[i+3]-Y,r=rad((j+a/m)/(p.r.length-1)),dr=rad((j+(a+1)/m)/(p.r.length-1))-r;
        const e={X,Y,dx,dy,q:1/(dx*dx+dy*dy),r,dr,p},w=r+pad;
        for(let b=floor((Y-w)/cell);b<=floor((Y+w)/cell);b++)for(let c=floor((X-w)/cell);c<=floor((X+w)/cell);c++)
          (grid[c+b*cols]||(grid[c+b*cols]=[])).push(e)}}}
  return grid}

// The lung and the branching ducts both count cells along the shared
// outline. Only nearby stretches can contribute to any particular tile.
function branchBins(edges,x0,y0,step,cols,reach,divide){
  // At a vertex the bisector gives both adjacent edges the same count of
  // cells. Without it the nuclei fan out along the outside of each bend.
  const slope=(a,b)=>(a.dx*b.dy-a.dy*b.dx)/(a.l*b.l+a.dx*b.dx+a.dy*b.dy||1);
  const n=edges.length,bins=[];
  for(let i=0;i<n;i++){
    const a=edges[i],b=edges[(i+1)%n],w=reach(mx(a.r,b.r),a);
    a.k0=slope(edges[(i+n-1)%n],a);a.k1=slope(a,b);a.dr=b.r-a.r;
    for(let j=floor((mn(a.y,b.y)-w-y0)/step);j<=floor((mx(a.y,b.y)+w-y0)/step);j++)
      for(let k=floor((mn(a.x,b.x)-x0-w)/step);k<=floor((mx(a.x,b.x)-x0+w)/step);k++)
        (bins[j*cols+k]||(bins[j*cols+k]=[])).push(i)}
  // A segment farther from the bin centre than the nearest one by
  // more than the bin diagonal cannot win anywhere in that square.
  // This matters in the very curved walls on either side of a fork.
  function trim(b,X,Y,h){
    let best=Infinity;
    for(const i of b){
      const e=edges[i],x=X-e.x,y=Y-e.y,t=c01((x*e.dx+y*e.dy)*e.q);
      e.dist=hyp(x-t*e.dx,y-t*e.dy);best=mn(best,e.dist)}
    let n=0;
    for(const i of b)if(edges[i].dist<=best+1.415*h)b[n++]=i;
    b.length=n}
  // A tip or fork can put many short edges in one square. Subdivide
  // just those squares. Long stretches keep the coarse index.
  const count=bins.length,sub=divide?new Uint32Array(count):null;
  for(let k=0;k<count;k++){
    const b=bins[k];if(!b||b.length<3)continue;
    const X=x0+(k%cols+0.5)*step,Y=y0+(floor(k/cols)+0.5)*step;
    trim(b,X,Y,step);
    if(sub&&b.length>8){
      sub[k]=bins.length;
      const h=step/5;
      for(let j=-2;j<=2;j++)for(let i=-2;i<=2;i++){
        const a=b.slice();trim(a,X+i*h,Y+j*h,h);bins.push(a)}}}
  const first=new Uint32Array(bins.length+1),idx=new Uint16Array(bins.reduce((m,b)=>m+b.length,0));
  for(let k=0;k<bins.length;k++){
    const b=bins[k];first[k+1]=first[k]+(b?b.length:0);
    if(b)idx.set(b,first[k]);
  }
  return {first,idx,sub}}

let brS=0,brR=0,brNX=0,brNY=0,brName='';
function branchEdge(o,X,Y,k){
  let b=null,best=16,u=0,v=0;
  for(let i=o.first[k],end=o.first[k+1];i<end;i++){
    const a=o.edges[o.idx[i]],x=X-a.x,y=Y-a.y,p=(x*a.dx+y*a.dy)*a.q,t=c01(p),dx=x-t*a.dx,dy=y-t*a.dy,d=dx*dx+dy*dy;
    if(d<best){b=a;best=d;u=p;v=(x*a.dy-y*a.dx)*a.q}}
  if(!b)return 9;
  const t=c01((u+v*b.k0)/mx(0.5,1+v*(b.k0+b.k1)));
  brNX=o.sign*b.dy/b.l;brNY=-b.dx/b.l;
  brS=b.t+o.sign*t*b.l;brR=b.r+t*b.dr;brName=b.name;
  // Past an endpoint, use the bisector normal too. At a sharp carina
  // either edge alone can give the wrong sign inside the lumen.
  const side=u<0?v-u*b.k0:u>1?v+(u-1)*b.k1:v;
  return side<0?-sqrt(best):sqrt(best)}

// The same marching squares as contour, for a single connected lumen.
// Follow one crossing round to itself. No grid the size of a liver has
// to be allocated at the resolution of its smallest duct.
function ductLoop(field,x,y,h){
  let i=0,j=0,inlet=0;
  const value=(a,b)=>field(x+a*h,y+b*h);
  if(value(0,0)>=0)throw Error('Duct seed outside lumen');
  while(value(i+1,0)<0)i++;
  const start=i,P=[];
  do{
    const a=value(i,j),b=value(i+1,j),c=value(i,j+1),d=value(i+1,j+1);
    const q=(a<0?1:0)|(b<0?2:0)|(d<0?4:0)|(c<0?8:0);
    const pair=q===5?(a+b+c+d<0?'0123':'0321'):q===10?(a+b+c+d<0?'3012':'1032'):CT[q];
    const side=+(pair[+pair[0]===inlet?1:3]);
    if(!(side>=0))throw Error('Broken duct outline');
    const u=side===0?a/(a-b):side===2?c/(c-d):side===1?1:0;
    const v=side===3?a/(a-c):side===1?b/(b-d):side===2?1:0;
    P.push(x+(i+u)*h,y+(j+v)*h);
    if(side===0)j--;else if(side===1)i++;else if(side===2)j++;else i--;
    inlet=(side+2)%4;
  }while(i!==start||j!==0||inlet!==0);
  return P}

// Sweep tapering lumina, round each confluence, then lay out the wall
// once along the combined outline. root can join an existing outlet.
function ductOutline(paths,step,h,root,round=0){
  const cell=step*4,cols=Math.ceil(200/cell),grid=branchGrid(paths,step,cell,cols,step*3);
  let radius,which;
  function field(X,Y){
    const list=grid[floor(X/cell)+cols*floor(Y/cell)];
    let g=10;radius=0;
    if(!list)return g;
    for(let i=0;i<list.length;){
      const p=list[i].p;
      let d=10,r=0;
      do{
        const e=list[i++],x=X-e.X,y=Y-e.Y,t=c01((x*e.dx+y*e.dy)*e.q),R=e.r+t*e.dr,D=hyp(x-t*e.dx,y-t*e.dy)-R;
        if(D<d){d=D;r=R}
      }while(i<list.length&&list[i].p===p);
      if(p.folds)d+=p.folds(X,Y);
      if(root&&p===paths[0])d=root(X,Y,d);
      if(!radius){g=d;radius=r;which=p;continue}
      const k=mx(round,mn(r,radius)*1.12),u=sstep(k,-k,d-g);
      if(u>0.5)which=p;
      g=sMin(g,d,k);radius=mix(radius,r,u)}
    return g}
  const [X,Y]=paths[0].pts[1],P=thin(ductLoop(field,X,Y,h),h*(round?0.082:0.034)),edges=[];
  let t=0;
  for(let i=0;i<P.length;i+=2){
    const j=(i+2)%P.length,x=P[i],y=P[i+1],dx=P[j]-x,dy=P[j+1]-y,l=hyp(dx,dy);
    field(x,y);
    edges.push({x,y,dx,dy,l,q:1/(l*l),t,r:radius,name:which.name});t+=l}
  return {P,edges,length:t}}

function ductIndex(edges,step,pad,reach,divide=true){
  let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
  for(const a of edges){x0=mn(x0,a.x);x1=mx(x1,a.x);y0=mn(y0,a.y);y1=mx(y1,a.y)}
  x0-=pad;y0-=pad;x1+=pad;y1+=pad;
  const cols=Math.ceil((x1-x0)/step);
  return Object.assign({edges,step,cols,x0,x1,y0,y1,sign:1},branchBins(edges,x0,y0,step,cols,reach,divide))}
function ductDistance(b,X,Y){
  if(X<b.x0||X>b.x1||Y<b.y0||Y>b.y1)return 9;
  const x=(X-b.x0)/b.step,y=(Y-b.y0)/b.step,i=floor(x),j=floor(y),k=j*b.cols+i;
  if(b.sub&&k>=b.sub.length||b.first[k]===b.first[k+1])return 9;
  const s=b.sub&&b.sub[k];
  return branchEdge(b,X,Y,s?s+floor((y-j)*5)*5+floor((x-i)*5):k)}
