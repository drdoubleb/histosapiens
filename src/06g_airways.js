// Coronal teaching section. Each triplet gives lateral distance from the
// midline, height on the slide and luminal radius in mm. A branch starts
// inside its parent. Most small branches turn away from the section.
function bronchialPaths(right){
  const paths=[];
  function branch(name,...p){
    const pts=[],r=[];
    for(let i=0;i<p.length;i+=3){pts.push([p[i],p[i+1]]);r.push(p[i+2])}
    paths.push({name,pts,r})}
  const seg='Segmental bronchus',sub='Subsegmental bronchus',small='Small bronchus';
  if(right){
    branch('Right main bronchus',25,372.7,4.9, 29,377.45,5.42, 33,381,5.04, 41.3,383.35,4.28, 48.6,383.85,3.94, 54.2,389.4,3.61, 58.7,399,3.4, 62.9,410.8,3.16, 65.25,420,3.02);
    branch('Right upper lobar bronchus',31,379.2,3.35, 39,375.65,3.54, 51,368.8,3.01, 60.7,364.7,2.66);
    branch(seg,50.9,369.1,2.2, 55,355,1.97, 58.6,343.5,1.29, 56.5,331,0.72, 52.4,322,0.28);
    branch(sub,58.3,344,1.08, 68.5,335,0.77, 75,323.3,0.32);
    branch(small,54.5,356.4,0.81, 45,357,0.5, 39.8,365.8,0.25);
    branch(small,56.1,352.5,0.79, 46.5,343.6,0.55, 42.4,334.6,0.28);
    branch(seg,59,365.4,2.33, 74,357.9,2.07, 88,348.8,1.49, 95.7,340.8,0.88, 99.8,333.8,0.28);
    branch(sub,74,357.9,1.19, 79.6,345.2,0.8, 81.5,333.1,0.33);
    branch(sub,87.7,349,1.04, 99,349.6,0.79, 110.5,343.5,0.31);
    branch(seg,58,365.7,2.25, 73.7,369.2,1.85, 88,375.8,1.52, 104,379.6,1.0, 118,375,0.61, 126.4,366.2,0.25);
    branch(sub,73.7,369.2,1.24, 82.5,364.7,0.93, 97,362.3,0.72, 105.9,356.4,0.32);
    branch(sub,87.2,375.5,1.13, 94,387.4,0.77, 108,396.4,0.32);
    branch(small,117.9,375,0.47, 118.5,365.4,0.36, 115,359,0.22);
    branch(small,104,379.6,0.78, 119.1,386,0.5, 128.3,394.3,0.29);
    branch(sub,66.1,367,1.35, 71,382,1.02, 79,392.4,0.69, 89.4,396.5,0.28);
    branch(small,71,382,0.87, 67.5,393.7,0.52, 68.9,400.6,0.24);

    branch('Right middle lobar bronchus',63,410.7,2.35, 70.5,418,2.14, 82.8,423.5,1.76);
    branch(seg,81.5,423,1.58, 94,421.4,1.33, 111,419.2,0.78, 126,419.9,0.36);
    branch(small,110,419.4,0.62, 117.6,414.3,0.42, 124.5,413.5,0.23);
    branch(sub,95.6,421,0.9, 106.7,427.7,0.65, 118.6,430.1,0.32);
    branch(seg,81.3,423,1.3, 86.8,430.3,1.02, 98.3,436.1,0.31);
    branch(small,86.8,430.3,0.67, 85.6,435.8,0.46, 80.7,439,0.26);

    branch('Right lower lobar bronchus',65.1,418.5,3.01, 64.8,430.6,2.81, 64,443.3,2.52, 72,458.6,2.17, 81,474,1.82, 87,486.8,1.65);
    branch(seg,69.8,455.3,1.66, 88.1,456.6,1.29, 106,456.8,0.88, 116.5,450,0.46, 120,441.1,0.23);
    branch(sub,106,456.8,0.8, 117,459.3,0.62, 130.5,455.6,0.26);
    branch(seg,82.8,478,1.56, 97.4,475.5,1.22, 112,481.5,0.87, 124,480.6,0.48, 133.1,476.5,0.25);
    branch(sub,97.5,475.7,0.85, 107.2,467.6,0.62, 116,466.1,0.29);
    branch(small,124,480.6,0.37, 129.1,472.4,0.3, 129,466.8,0.21);
    branch(small,112,481.5,0.72, 123.6,492,0.53, 129,502.4,0.25);
    branch(seg,86,484,1.52, 98.3,500.5,1.24, 106.8,516.6,0.94, 119,531,0.58, 126.4,544.1,0.26);
    branch(sub,98.3,500.5,1.04, 111,504.1,0.7, 123,515,0.4, 131,517,0.24);
    branch(sub,106.8,516.6,0.81, 106,528,0.48, 111.6,540,0.26);
    branch(seg,86,484,1.37, 82.7,499.8,1.14, 82,515.4,0.87, 90.5,531.7,0.35);
    branch(sub,82,515.4,0.73, 76,527,0.43, 67,534,0.26);
    branch(seg,72,458.6,1.42, 67,474,1.22, 58.3,491.7,0.93, 60.1,508.4,0.61, 54,523,0.25);
    branch(small,60.1,508.4,0.5, 64.2,516.6,0.35, 64.6,524.9,0.21);
    branch(sub,67,474,0.86, 55,469,0.61, 50,457,0.27);
    branch(small,58.3,491.7,0.66, 51,496,0.45, 47.6,505,0.22);
    branch(small,58.3,491.7,0.65, 63,497,0.46, 68,500,0.34, 71,502,0.239, 73,505,0.207, 74,507.5,0.153, 75,510,0.115, 76,512.5,0.114);
    branch(small,67.8,500,0.31, 68,505,0.24, 65.7,509.2,0.19);
    branch(small,71,502,0.22, 74.4,502.5,0.18, 76.7,504,0.122);
    branch(small,74,507.5,0.145, 73.8,509.6,0.121, 72.4,511.7,0.114);
  }else{
    branch('Left main bronchus',32,380,5.5, 37.6,386.6,5.82, 42.2,391.5,4.55, 46.8,395.18,3.44, 50.3,398.2,3.45, 55.7,401.76,3.51, 61.7,401.85,3.8);
    branch('Left upper lobar bronchus',60.2,401.5,3.51, 67,395.5,3.05, 73,381.4,2.92, 77,366,2.68);
    branch(seg,77,366.7,2.5, 71.4,350.7,1.99, 70,336.6,1.45, 62.6,321.3,0.33);
    branch(sub,71.4,350.7,1.27, 61,347,0.87, 54.7,337.3,0.32);
    branch(small,71.4,350.7,1.15, 65,356,0.75, 59,363,0.4, 56,366,0.27, 54,369,0.21, 53,371.3,0.15, 52,372.85,0.115);
    branch(small,59,363,0.33, 62,369,0.27, 59.9,374,0.21);
    branch(small,56,366,0.24, 52.8,365.7,0.177, 50.7,363.8,0.119);
    branch(sub,70,336.6,1.09, 76,329.1,0.7, 86.3,324.9,0.29);
    branch(seg,76.7,367,2.21, 91,356,1.76, 98,342.2,1.04, 97,333,0.37);
    branch(sub,91,356,1.3, 104.1,351.8,0.73, 113,343.4,0.29);
    branch(seg,74.6,376.8,2.02, 90,376.9,1.77, 108,370,1.19, 121,371.3,0.7, 130,378,0.31);
    branch(sub,108,370,0.97, 113,362.7,0.72, 119,359,0.27);
    branch(small,90,376.9,0.73, 95,366.5,0.48, 100.1,362.4,0.24);
    branch('Lingular bronchus',71,387.3,2.18, 85,395.6,1.92, 102.4,402.6,1.54);
    branch(seg,101.6,402.3,1.5, 112,400,1.14, 121.3,390,0.8, 131.1,389,0.31);
    branch(small,121.3,390,0.52, 118.4,383,0.4, 111.4,380,0.23);
    branch(sub,112,400,0.83, 125,404,0.59, 132,410.8,0.28);
    branch(seg,101,402.3,1.31, 108,417,0.95, 116,426,0.69, 122.6,435,0.29);
    branch(sub,108,417,0.77, 104,427,0.53, 106.7,440,0.29);

    branch('Left lower lobar bronchus',60.4,401.85,3.54, 73.3,401.5,3.37, 83.6,410.3,3.06, 91.4,432,2.67, 94.5,451,2.42, 102.6,476.6,2.05, 112,493,1.62);
    branch(seg,97,459.4,1.7, 108.7,468.2,1.31, 120.4,465.7,0.92, 130.1,454.5,0.3);
    branch(small,120.4,465.7,0.63, 116.7,476.3,0.38, 110.7,480.6,0.21);
    branch(sub,120.4,465.7,0.76, 126.4,470.8,0.5, 132,470,0.26);
    branch(seg,103,477.5,1.55, 101,496.4,1.06, 104.7,512.5,0.77, 102.6,529.7,0.29);
    branch(sub,104.7,512.5,0.67, 112.4,524.1,0.47, 112.1,536,0.22);
    branch(seg,110,490,1.51, 120,488,1.09, 130,480,0.31);
    branch(sub,120,488,0.88, 125,495.4,0.59, 132.6,498,0.24);
    branch(seg,112,493,1.49, 117.8,510.7,1.15, 124,525,0.84, 126,540,0.29);
    branch(sub,117.8,510.7,0.87, 129.7,513.6,0.32);
  }
  return paths}

// Combine the tapering lumina before drawing any walls. The construction
// grid is temporary. Only the outline and a short list of nearby edges for
// each small square are needed when the user zooms in.
function bronchialTree(right,tr){
  const sign=right?-1:1,start=right?392:406,paths=bronchialPaths(right);
  const grid=[],id=(x,y)=>floor(x/5)+32*floor(y/5);
  for(const p of paths){
    const xy=crSpline(p.pts,false,1.1),rad=radS(p.r);
    let i=0;
    for(let j=0;j<p.pts.length-1;j++){
      const [x,y]=p.pts[j],[u,v]=p.pts[j+1],m=Math.ceil(hyp(x-u,y-v)/1.1);
      for(let a=0;a<m;a++,i+=2){
        const X=xy[i],Y=xy[i+1],dx=xy[i+2]-X,dy=xy[i+3]-Y,r=rad((j+a/m)/(p.r.length-1)),dr=rad((j+(a+1)/m)/(p.r.length-1))-r;
        const e={X,Y,dx,dy,q:1/(dx*dx+dy*dy),r,dr,p},w=r+4;
        for(let b=floor((Y-w)/5);b<=floor((Y+w)/5);b++)for(let c=floor((X-w)/5);c<=floor((X+w)/5);c++)
          (grid[c+b*32]||(grid[c+b*32]=[])).push(e)}}}
  const main=paths[0];
  let radius,which;
  function field(X,Y){
    const l=grid[id(X,Y)],z=(X+Y-start)*0.70710678;
    let g=X<51&&z<13?mx(sdf(tr.sh,sign*X,Y),-z-9):6;
    radius=right?6.15:6.8;which=main;
    if(!l)return g;
    for(let i=0;i<l.length;){
      const p=l[i].p;
      let d=8,r=0;
      do{
        const a=l[i++],u=X-a.X,v=Y-a.Y,t=c01((u*a.dx+v*a.dy)*a.q);
        const R=a.r+t*a.dr,D=hyp(u-t*a.dx,v-t*a.dy)-R;
        if(D<d){d=D;r=R}
      }while(i<l.length&&l[i].p===p);
      if(p===main&&z<13){
        const f=sstep(2,13,z);g=mix(g,d,f);radius=mix(radius,r,f);continue}
      const k=mn(mn(radius,r)*0.94,2.7),w=k?sstep(k,-k,d-g):0;
      if(w>0.5)which=p;
      if(k)g=sMin(d,g,k);radius=mix(radius,r,w)}
    return g}
  const h=0.1,nx=1301,ny=2381,x0=10,y0=315,row=Math.round(((right?370:377)-y0)/h);
  const loops=contour(k=>field(x0+(k%nx)*h,y0+floor(k/nx)*h),nx,ny,x0,y0,h,
    (val,q)=>{for(let k=row*nx;k<(row+1)*nx-1;k++)if((val(k)<0)!==(val(k+1)<0))q.push(k)});
  const P=thin(loops.sort((a,b)=>b.length-a.length)[0],0.003),n=P.length/2;
  const sh=mkShape(P,4,0.46),bins=[],edges=[];
  // Match the distance along the lining on each bank to the old
  // tracheal wall. The last rings and ciliary border continue across it.
  const cuts=[];
  let s=0;
  for(let i=0;i<n;i++){
    const j=(i+1)%n,x=P[2*i],y=P[2*i+1],dx=P[2*j]-x,dy=P[2*j+1]-y,l=hyp(dx,dy);
    field(x,y);
    const u=(start-x-y)/(dx+dy);
    if(x<39&&u>=0&&u<1)cuts.push({s:s+u*l,offset:sarc(tr.sh,sign*(x+u*dx),y+u*dy)-sign*(s+u*l)});
    edges.push({x,y,dx,dy,l,q:1/(l*l),s,r:radius,name:which.name});s+=l}
  // At a vertex the bisector gives both adjacent edges the same count of
  // cells. Without it the nuclei fan out along the outside of each bend.
  const slope=(a,b)=>(a.dx*b.dy-a.dy*b.dx)/(a.l*b.l+a.dx*b.dx+a.dy*b.dy||1);
  const step=0.56,cols=250;
  for(let i=0;i<n;i++){
    const a=edges[i],b=edges[(i+1)%n],w=mn(2.62,0.5+mx(a.r,b.r)*0.49);
    a.k0=slope(edges[(i+n-1)%n],a);a.k1=slope(a,b);a.dr=b.r-a.r;
    a.t=sign*a.s+cuts[+(a.s>(cuts[0].s+cuts[1].s)/2)].offset;
    for(let j=floor((mn(a.y,b.y)-w-y0)/step);j<=floor((mx(a.y,b.y)+w-y0)/step);j++)
      for(let k=floor((mn(a.x,b.x)-w)/step);k<=floor((mx(a.x,b.x)+w)/step);k++)
        (bins[j*cols+k]||(bins[j*cols+k]=[])).push(i)}
  // A segment farther from the bin centre than the nearest one by
  // more than the bin diagonal cannot win anywhere in that square.
  // This matters in the very curved walls on either side of a fork.
  for(let k=0;k<bins.length;k++){
    const b=bins[k];if(!b||b.length<3)continue;
    const X=(k%cols+0.5)*step,Y=y0+(floor(k/cols)+0.5)*step;
    let best=Infinity;
    for(const i of b){
      const e=edges[i],x=X-e.x,y=Y-e.y,t=c01((x*e.dx+y*e.dy)*e.q);
      e.dist=hyp(x-t*e.dx,y-t*e.dy);best=mn(best,e.dist)}
    let n=0;
    for(const i of b)if(edges[i].dist<=best+1.415*step)b[n++]=i;
    b.length=n}
  const first=new Uint32Array(bins.length+1),idx=new Uint16Array(bins.reduce((m,b)=>m+b.length,0)),inside=new Uint8Array(bins.length),names=[null];
  for(let k=0;k<bins.length;k++){
    const b=bins[k];first[k+1]=first[k]+(b?b.length:0);
    if(b)idx.set(b,first[k]);
    const x=(k%cols+0.5)*step,y=y0+(floor(k/cols)+0.5)*step;
    if(sdf(sh,x,y)<0.32){
      field(x,y);
      if(radius>0.64){
        const label=bronchusName(right,x,radius,which.name),i=names.indexOf(label);
        inside[k]=i<0?names.push(label)-1:i}}}
  const pockets=airwayAlveoli(edges,step,cols,y0);
  return NEW(add(right?'Right lung':'Left lung',right?mirS(sh):sh,2.56,bronchialWall,
    {right,sign,start,first,idx,inside,names,pockets,cols,step,baseY:y0,edges,tr}))}

// Place the alveoli in slide coordinates, so they keep their shape around
// a tight bend or at a fork. Leave the ridge between two daughters intact.
function airwayAlveoli(edges,step,cols,y0){
  const all=[],bins={};
  for(const e of edges){
    if(mn(e.r,e.r+e.dr)>=0.185)continue;
    for(let i=floor(e.s/0.228);i<=floor((e.s+e.l)/0.228);i++){
      const u=((i+0.5)*0.228+0.015*(h2(i,1,923)-0.5)-e.s)/e.l;
      if(u<0||u>=1)continue;
      const r=e.r+e.dr*u,a=i%2?sstep(0.185,0.168,r):sstep(0.155,0.132,r);
      if(a<0.24)continue;
      const R=(0.078+0.022*h2(i,0,923))*a,D=(0.042+0.03*h2(i,2,923))*a;
      const x=e.x+u*e.dx+D*e.dy/e.l,y=e.y+u*e.dy-D*e.dx/e.l;
      if(all.some(b=>hyp(b.x-x,b.y-y)<R+b.R+0.014))continue;
      const b={x,y,R,i};all.push(b);
      for(let j=floor((y-0.24-y0)/step);j<=floor((y+0.24-y0)/step);j++)
        for(let k=floor((x-0.24)/step);k<=floor((x+0.24)/step);k++)
          (bins[j*cols+k]||(bins[j*cols+k]=[])).push(b)}}
  return bins}

function bronchusName(right,x,r,name){
  if(r<0.132)return 'Alveolar duct';
  if(r<0.185)return 'Respiratory bronchiole';
  if(r<0.245)return 'Terminal bronchiole';
  if(r<0.52)return 'Bronchiole';
  if(r<1)return 'Small bronchus';
  if(right&&x>34&&name==='Right main bronchus')return 'Bronchus intermedius';
  return name}

let brS=0,brR=0,brNX=0,brNY=0,brName='';
function airwayEdge(o,X,Y,k){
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

function proximalAirway(x,y,px,d,o){
  if(abs(x)+y>=(x<0?392000:406000))return false;
  return tube(x,y,px,d,o)}

// The last rings break up into irregular plates outside the smooth muscle.
// The muscle persists past the last cartilage and seromucous glands.
function bronchialPlate(s,g,P,w,k,r){
  const i=floor(s/P),f=s-(i+0.5)*P,plate=k*sstep(0.52,1.25,r);
  const b=mix(540,plate*w*(0.145+0.105*h2(i,1,922)),k),rr=mn(b*0.88,mix(380,240,k));
  const qx=abs(f+k*P*0.12*(h2(i,2,922)-0.5))-(mix(P*0.36,P*(0.14+0.2*h2(i,3,922))*sstep(0.52,1,r),k)-rr);
  const qy=abs(g-mix(1000,w*(0.58+0.11*h2(i,4,922)+0.04*sin(s/287)),k))-(b-rr);
  return hyp(mx(qx,0),mx(qy,0))+mn(mx(qx,qy),0)-rr}

// Project each candidate nucleus onto the wall normal. Keep it whole or
// leave it out if its centre falls too close to either edge of the layer.
// smusX and fibro leave the displacement from the cell centre in vDx,vDy.
function airwayMuscle(x,y,px,g,lo,hi){
  smusX(x,y,px);
  if(px<5){
    const c=g-vDx*brNX-vDy*brNY;
    if(c<lo+2.3||c>hi-2.3)oH=0.11*(1-det(px,1.5,5))}}
function airwayStroma(x,y,px,g,lo,hi,amt){
  fibro(x,y,px,amt,151);
  if(px<5){
    const c=g-vDx*brNX-vDy*brNY;
    if(c<lo+7||c>hi-7)oH=FIBH*(1-det(px,2,5))}}

function bronchialWall(x,y,px,d,o){
  const X=x/1000*o.sign,Y=y/1000,p=(X+Y-o.start)*0.70710678;
  if(X<39&&p<0)return false;
  const bin=floor((Y-o.baseY)/o.step)*o.cols+floor(X/o.step);
  if(d< -0.36&&o.inside[bin]){gOrg=o.names[o.inside[bin]];gLab='Lumen';return}
  const f=airwayEdge(o,X,Y,bin),r=brR;
  if(f===9||d>0.33&&f<0)return false;
  const k=X<43&&Y>360?sstep(0,12,p):1;
  let g=f*1000,s=brS*1000;
  if(k<1){
    const j=sstep(0,4,p);
    if(j<1){g=mix(sdf(o.tr.sh,x/1000,Y)*1000,g,j);s=mix(sarc(o.tr.sh,x/1000,Y)*1000,s,j)}}
  const w=mix(2250,75+328*r,k);
  if(g>mx(w,215))return false;
  gOrg=bronchusName(o.right,X,r,brName);
  if(g< -7){if(g< -100&&o.inside[bin])gOrg=o.names[o.inside[bin]];gLab='Lumen';return}
  if(r<0.52)return bronchiole(x,y,px,g,s,r,w,o.pockets[bin]);
  const taper=sstep(0.52,1.04,r);
  const tm=mix(250,mix(w*0.25,66+24*r,taper),k),mus=mix(w*0.63,tm+k*(31+13*r),taper);
  const end=mix(1750,0.84*w,k);
  if(g>w)return false;
  if(g>=mus&&g<end){
    const P=o.tr.cP,dc=bronchialPlate(s,g,P,w,k,r);
    if(dc<0){cartilage(x,y,px,-dc);return}
    const thr=0.5+0.17*k*(1-sstep(0.78,2.5,r))+0.34*(1-taper);
    if(px>=12){
      if(px<40&&dc>34&&g>mus+28&&g<end-32&&glandF(x,y)>thr){gLab='Seromucous glands';oE+=GLE;oH+=GLH;return}}
    else if(glandCell(x,y,thr)){
      const A=o.sign*gaX/1000,B=gaY/1000;
      const z=airwayEdge(o,A,B,floor((B-o.baseY)/o.step)*o.cols+floor(A/o.step))*1000;
      if(z>mus+35&&z<end-35&&bronchialPlate(brS*1000,z,P,w,k,r)>35){glandDraw(x,y,px);return}}
    gLab='Submucosa';fibro(x,y,px,0.49,162);return}
  if(g<tm){
    if(px>=14){gLab=g<0?'Lumen':'Mucosa';if(g>=0){oE+=0.46;oH+=0.09+0.1*k*sstep(3,0.78,r)}return}
    // The pseudostratified lining gets shorter before the change to a single layer.
    const scale=1+0.84*sstep(1.1,0.52,r);
    mucResp(s,g*scale,px,x,y,tm*scale);return}
  if(g<mus){gLab='Bronchial smooth muscle';airwayMuscle(x,y,px,g,tm,mus);return}
  gLab='Adventitia';fibro(x,y,px,0.45,165)}

// Alveoli open first at intervals in the bronchiolar wall, then between
// nearly every pair of smooth muscle knobs along the alveolar duct.
function bronchiole(x,y,px,g,s,r,w,pockets){
  const duct=sstep(0.155,0.116,r);
  w*=1-0.82*duct;
  if(pockets){
    let q=1,al;
    for(const b of pockets){
      const d=hyp(abs(x)/1000-b.x,y/1000-b.y)-b.R;
      if(d<q){q=d;al=b}}
    q=q*1000+11*(vnoise(x/68,y/68,923)-0.5);
    const z=sMin(g,q,22);
    if(q<g&&z<6){
      if(z<0){gLab='Alveolus';return}
      gLab='Alveolar septum';oE+=0.66;oH+=0.04;
      if(px<6){
        const t=atan2(y-al.y*1000,abs(x)-al.x*1000)*al.R*1000,j=floor(t/12),f=t-(j+0.5)*12;
        if(h2(al.i,j,924)<0.43)oR+=rbcM(x,y,px,96,0.7)*1.35;
        else oH+=nucl(f,z-3,3.2,2.1,1,0,px,1.9,0.3)}
      return}
    if(g>w)return false;
    if(q<g){gLab=duct>0.5?'Alveolar septum':'Lamina propria';fibro(x,y,px,0.43,151);return}
    g=z}
  if(g>w)return false;
  const h=(10+16*sstep(0.18,0.56,r))*(1-0.74*duct);
  if(g<h){
    const i=floor(s/7.8),t=s-(i+0.5)*7.8,club=h2(i,0,925)<0.65*sstep(0.52,0.2,r);
    const c=club?3*mx(0,1-t*t/15.21):4*sstep(0.155,0.245,r);
    if(g< -c){gLab='Lumen';return}
    if(g<0&&!club){gLab='Cilia';oE+=px<0.6?0.16+0.14*sin(7*s+sin(g)):0.17;return}
    gLab=duct>0.5?'Alveolar septum':club?'Club cell':'Bronchiolar epithelium';
    oE+=club?0.41:0.53;
    const n=px<6?nucl(t,g-h*0.58+(h2(i,1,925)-0.5)*h*0.1,2.25,mn(3.6,h*0.28),1,0,px,1.85,0.36):0;
    oH+=0.06+mix(0.36,n,det(px,1.5,6));return}
  if(duct>0.5){
    if(g<w*0.63){gLab='Smooth muscle at alveolar opening';smusX(x,y,px);return}
    gLab='Alveolar septum';oE+=0.65;oH+=0.06;return}
  if(g<h+2){gLab='Basement membrane';oE+=0.72;return}
  if(g<w*0.25){gLab='Lamina propria';airwayStroma(x,y,px,g,h+2,w*0.25,0.44);return}
  if(g<w*0.63){gLab='Bronchiolar smooth muscle';airwayMuscle(x,y,px,g,w*0.25,w*0.63);return}
  gLab='Peribronchiolar adventitia';airwayStroma(x,y,px,g,w*0.63,w,0.48)}

// The smaller transverse profiles use the same fixed jittered grid as lung().
// Keep or omit each bronchiole and its artery together. Testing the centres
// once avoids slicing them off against a branch or a fissure at high power.
function lungProfiles(air,fis,node){
  const hidden=new Uint8Array(64*56);
  function blocked(x,y,r){
    const X=x*air.sign,d=sdf(air.sh,x,y);
    if(d<r+2.55){
      const f=airwayEdge(air,X,y,floor((y-air.baseY)/air.step)*air.cols+floor(X/air.step));
      if(d<r+0.36||f<r+0.25+0.36*brR)return true}
    return sdf(node,x,y)<r+0.11||fis.some(c=>curveAt(c,x,y)&&cvS>0&&cvS<c.L&&abs(cvN)<r+0.11)}
  for(let j=55;j<111;j++)for(let i=-28;i<=27;i++){
    const h=h2(i,j,92);
    if(h>=0.78||i*air.sign<0)continue;
    const seed=hi(i,j,91),x=5.2*(i+0.5+((seed&65535)/65536-0.5)*0.85),y=5.2*(j+0.5+((seed>>>16)/65536-0.5)*0.85);
    const r=0.19+0.43*h,l=1.55*r+0.006;
    if(blocked(x,y,r)||blocked(x+l*cos(h*70),y+l*sin(h*70),0.55*r))hidden[(j-55)*64+i+32]=1}
  return {fis,hidden}}
