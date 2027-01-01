// ===== shapes: splines, polygons, banded signed-distance grids with arc-length =====
function crSpline(P,closed,step){
  const n=P.length,out=[],m=closed?n:n-1;
  for(let i=0;i<m;i++){
    const p0=P[closed?(i-1+n)%n:Math.max(i-1,0)],p1=P[i%n],p2=P[(i+1)%n],p3=P[closed?(i+2)%n:Math.min(i+2,n-1)];
    const k=Math.max(1,Math.ceil(hyp(p2[0]-p1[0],p2[1]-p1[1])/step));
    for(let j=0;j<k;j++){const t=j/k,t2=t*t,t3=t2*t;
      out.push(0.5*(2*p1[0]+(-p0[0]+p2[0])*t+(2*p0[0]-5*p1[0]+4*p2[0]-p3[0])*t2+(-p0[0]+3*p1[0]-3*p2[0]+p3[0])*t3),
               0.5*(2*p1[1]+(-p0[1]+p2[1])*t+(2*p0[1]-5*p1[1]+4*p2[1]-p3[1])*t2+(-p0[1]+3*p1[1]-3*p2[1]+p3[1])*t3));}
  }
  if(!closed)out.push(P[n-1][0],P[n-1][1]);
  return out;
}
function mirrorHalf(h){const o=h.slice();for(let i=h.length-2;i>=1;i--)o.push([-h[i][0],h[i][1]]);return o}
function flipX(P){return P.map(p=>[-p[0],p[1]])}
function xform(P,cx,cy,rot,fx){const c=cos(rot),s=sin(rot);return P.map(p=>{const x=fx?-p[0]:p[0],y=p[1];return [cx+x*c-y*s,cy+x*s+y*c]})}
function ellP(cx,cy,rx,ry,rot){const sg=mn(1.5,mx(0.25,mn(rx,ry)*0.04)),n=Math.max(24,Math.ceil(TAU*mx(rx,ry)/sg)),o=[],c=cos(rot||0),s=sin(rot||0);
  for(let i=0;i<n;i++){const a=i/n*TAU,x=rx*cos(a),y=ry*sin(a);o.push(cx+x*c-y*s,cy+x*s+y*c)}return o}
// thick polyline with round caps; R = radius or array of radii along the control points
// (R may also be a function of the share of the way along, 0 to 1. radS makes one from a list of radii: a curve through them with no corner at any of
// them and level at both ends, so that the sides of the stroke bend smoothly and run into the end caps without an angle. It never overshoots.)
function radS(A){const n=A.length,m=new Float64Array(n);
  for(let k=1;k<n-1;k++){const a=A[k]-A[k-1],b=A[k+1]-A[k];m[k]=a*b<=0?0:Math.sign(a)*mn(abs(a+b)/2,3*mn(abs(a),abs(b)))}
  return t=>{const u=c01(t)*(n-1),k=mn(n-2,floor(u)),f=u-k,f2=f*f,f3=f2*f;return (2*f3-3*f2+1)*A[k]+(f3-2*f2+f)*m[k]+(3*f2-2*f3)*A[k+1]+(f3-f2)*m[k+1]}}
function strokeP(C,R,step,fine){
  const c=crSpline(C,false,step||1.2),n=c.length/2,L=[],Rt=[];
  const rad=i=>{if(typeof R==='number')return R;if(typeof R==='function')return R(i/(n-1));const t=i/(n-1)*(R.length-1),k=Math.min(R.length-2,floor(t));return R[k]+(R[k+1]-R[k])*(t-k)};
  let tx0=0,ty0=0,tx1=0,ty1=0;
  for(let i=0;i<n;i++){const a=Math.max(0,i-1),b=Math.min(n-1,i+1);let tx=c[b*2]-c[a*2],ty=c[b*2+1]-c[a*2+1];const l=hyp(tx,ty)||1;tx/=l;ty/=l;
    if(i===0){tx0=tx;ty0=ty}if(i===n-1){tx1=tx;ty1=ty}
    const r=rad(i);L.push(c[i*2]-ty*r,c[i*2+1]+tx*r);Rt.push(c[i*2]+ty*r,c[i*2+1]-tx*r)}
  const o=L.slice();
  // An end cap is a half circle of twelve straight pieces. Round a wide end those are long enough to leave corners that the folds of a wall drawn
  // inside the outline cannot turn smoothly; `fine` asks for as many pieces as the width needs.
  const cap=(x,y,tx,ty,r)=>{const a0=atan2(tx,-ty),m=fine?Math.max(12,Math.ceil(PI*r/0.45)):12;for(let k=1;k<m;k++){const a=a0-k/m*PI;o.push(x+cos(a)*r,y+sin(a)*r)}};
  cap(c[(n-1)*2],c[(n-1)*2+1],tx1,ty1,rad(n-1));
  for(let i=n-1;i>=0;i--)o.push(Rt[i*2],Rt[i*2+1]);
  cap(c[0],c[1],-tx0,-ty0,rad(0));
  return o;
}
// A stroke's shape that knows at each point how far along the stroke it lies (sarc, mm): the same at both sides of it, so that what is laid out
// along a tendon or a ligament (its fibres and cells) runs on across its middle. Counted round its outline, the distance would jump there from
// one side to the other, and a wide tendon showed a seam down its middle. Each point of the outline takes the count of the nearest point of the
// stroke's own line (its caps, the counts of its ends); the count repeats only after twice the stroke's length, so it never wraps along it.
function axisShape(C,R,band,h){const o=strokeP(C,R,1,true),c=crSpline(C,false,1),n=c.length/2,S=[0],m=o.length/2,cnt=new Float64Array(m+1);
  for(let i=1;i<n;i++)S.push(S[i-1]+hyp(c[i*2]-c[i*2-2],c[i*2+1]-c[i*2-1]));
  for(let k=0;k<m;k++){let b=1e9,j=0;for(let i=0;i<n;i++){const d=hyp(o[k*2]-c[i*2],o[k*2+1]-c[i*2+1]);if(d<b){b=d;j=i}}cnt[k]=S[j]}
  cnt[m]=cnt[0];return mkShape(o,band,h,true,null,cnt,2*S[n-1]+2)}
function mkShape(poly,band,h,arc,lat,cnt,Lp,cst){   // (lat: a point of the grid an earlier outline was measured on, so that redrawing one part of it leaves the rest exactly as it was)
  // (cnt, Lp: distance along the outline counted otherwise than by its own length: cnt[i] at each point, Lp the length it repeats after;
  // cst: if given, only the segments i with cst[i] are counted from cnt[i] to cnt[i+1]: along any other the count runs on from cnt[i] by the
  // segment's own length, summed as it would have been without cnt, so that an outline redrawn in part counts exactly as before elsewhere)
  const n=poly.length/2;let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
  for(let i=0;i<n;i++){const x=poly[i*2],y=poly[i*2+1];if(x<x0)x0=x;if(x>x1)x1=x;if(y<y0)y0=y;if(y>y1)y1=y}
  const bx0=x0,by0=y0,bx1=x1,by1=y1;
  if(!h){h=mx(x1-x0,y1-y0)/220;h=h<0.1?0.1:h>2?2:h}
  const pad=band+2*h;x0-=pad;y0-=pad;x1+=pad;y1+=pad;
  if(lat){x0=lat[0]+floor((x0-lat[0])/h)*h;y0=lat[1]+floor((y0-lat[1])/h)*h}
  const nx=Math.ceil((x1-x0)/h)+1,ny=Math.ceil((y1-y0)/h)+1,N=nx*ny;
  const d2=new Float32Array(N).fill(band*band),ss=arc?new Float32Array(N):null;
  const cum=new Float64Array(n+1);
  for(let i=0;i<n;i++){const j=(i+1)%n;cum[i+1]=cum[i]+hyp(poly[j*2]-poly[i*2],poly[j*2+1]-poly[i*2+1])}
  const L=Lp||cum[n],bc=Math.ceil(band/h)+1;
  // This is where most of the time to set a plane up goes: every point of the grid within the band of a segment has its distance to that segment
  // worked out. What does not change along a row of the grid is worked out once for the row (gxs, py, pe), by the same operations in the same
  // order, so every number comes out as it did.
  const gxs=new Float64Array(nx);for(let gx=0;gx<nx;gx++)gxs[gx]=x0+gx*h;
  for(let i=0;i<n;i++){const j=(i+1)%n,ax=poly[i*2],ay=poly[i*2+1],bx=poly[j*2],by=poly[j*2+1],ex=bx-ax,ey=by-ay,el2=ex*ex+ey*ey||1e-12;
    const s0=cnt?cnt[i]:cum[i],sl=cnt&&(!cst||cst[i])?cnt[i+1]-cnt[i]:sqrt(el2);   // (the count at the segment's start, and what it adds along it)
    const gx0=Math.max(0,floor((mn(ax,bx)-x0)/h)-bc),gx1=Math.min(nx-1,Math.ceil((mx(ax,bx)-x0)/h)+bc);
    const gy0=Math.max(0,floor((mn(ay,by)-y0)/h)-bc),gy1=Math.min(ny-1,Math.ceil((mx(ay,by)-y0)/h)+bc);
    for(let gy=gy0;gy<=gy1;gy++){const py=y0+gy*h-ay,pe=py*ey,r=gy*nx;
      for(let gx=gx0;gx<=gx1;gx++){
        const px=gxs[gx]-ax;let t=(px*ex+pe)/el2;t=t<0?0:t>1?1:t;
        const dx=px-t*ex,dy=py-t*ey,dd=dx*dx+dy*dy,k=r+gx;
        if(dd<d2[k]){d2[k]=dd;if(ss)ss[k]=s0+t*sl}
      }}}
  // Inside or outside: along each row of the grid, the places where the outline crosses it. Only the segments that reach a row are asked about
  // it (rA: for each row, where its segments start in the list rL), each by the test and the sum it always had, so the crossings are the same.
  const d=new Float32Array(N),xs=[],rA=new Int32Array(ny+1),r0=new Int32Array(n),r1=new Int32Array(n);
  for(let i=0;i<n;i++){const ay=poly[i*2+1],by=poly[(i+1)%n*2+1];
    let a=floor((mn(ay,by)-y0)/h)-1,b=Math.ceil((mx(ay,by)-y0)/h)+1;if(a<0)a=0;if(b>ny-1)b=ny-1;   // (a row more at each end than it can cross: the test below decides)
    r0[i]=a;r1[i]=b;for(let g=a;g<=b;g++)rA[g+1]++}
  for(let g=0;g<ny;g++)rA[g+1]+=rA[g];
  const rL=new Int32Array(rA[ny]),rN=rA.slice(0,ny);
  for(let i=0;i<n;i++)for(let g=r0[i];g<=r1[i];g++)rL[rN[g]++]=i;
  for(let gy=0;gy<ny;gy++){const yy=y0+gy*h+1e-7,r=gy*nx;xs.length=0;
    for(let q=rA[gy];q<rA[gy+1];q++){const i=rL[q],j=(i+1)%n,ay=poly[i*2+1],by=poly[j*2+1];
      if((ay<=yy)!==(by<=yy))xs.push(poly[i*2]+(yy-ay)/(by-ay)*(poly[j*2]-poly[i*2]))}
    xs.sort((a,b)=>a-b);let c=0,ins=false;
    for(let gx=0;gx<nx;gx++){const xx=gxs[gx];while(c<xs.length&&xs[c]<=xx){ins=!ins;c++}const k=r+gx,v=sqrt(d2[k]);d[k]=ins?-v:v}
  }
  let cs=null,sn=null;
  if(arc){cs=new Float32Array(N);sn=new Float32Array(N);for(let k=0;k<N;k++){const a=ss[k]/L*TAU;if(a===0)cs[k]=1;else{cs[k]=cos(a);sn[k]=sin(a)}}}   // (beyond the band no point of the outline was near: the count is 0 there, whose cosine and sine need no working out)
  return {ox:x0,hx:h,y0,nx,ny,d,band,cs,sn,L,x0,h,bx0,by0,bx1,by1,poly:arc?poly:null,cum:arc?cum:null};   // (ox, hx: where a point's place in the grid is counted from along x, and by what step: see mirS. What sdf() reads comes first, to lie together.)
}
// The mirror image of a shape in the midline (x = 0), for the left one of a pair: not a second grid but the same one read from the other side,
// counted along x from its far edge by a step of -h (ox, hx). It costs no memory but the object itself, and sdf() does the same work for it as
// for any shape. Distance along the outline, where the shape keeps it, runs the other way round in the mirror image, as it does along the body's
// own outline on the other side: for that the sines are kept again with their sign changed (the cosines are shared).
// (Written out key for key as mkShape writes it, so that the engine sees one kind of object in sdf() and not two: a copy made with Object.assign
// is another kind to it, and once it has met both, sdf() and everything that calls it run more slowly everywhere on the slide.)
function mirS(sh){let sn=null;if(sh.sn){const N=sh.sn.length;sn=new Float32Array(N);for(let k=0;k<N;k++)sn[k]=-sh.sn[k]}
  const r={ox:-sh.ox,hx:-sh.hx,y0:sh.y0,nx:sh.nx,ny:sh.ny,d:sh.d,band:sh.band,cs:sh.cs,sn,L:sh.L,x0:-(sh.x0+(sh.nx-1)*sh.h),h:sh.h,bx0:-sh.bx1,by0:sh.by0,bx1:-sh.bx0,by1:sh.by1,poly:null,cum:null};
  if(sh.hz)r.hz=sh.hz;return r}
// A shape moved as a whole by (dx,dy) mm. It shares the grid of the original. (Written out for the same reason as mirS.)
function shiftS(sh,dx,dy){
  const r={ox:sh.ox+dx,hx:sh.hx,y0:sh.y0+dy,nx:sh.nx,ny:sh.ny,d:sh.d,band:sh.band,cs:sh.cs,sn:sh.sn,L:sh.L,x0:sh.x0+dx,h:sh.h,bx0:sh.bx0+dx,by0:sh.by0+dy,bx1:sh.bx1+dx,by1:sh.by1+dy,
    poly:sh.poly&&sh.poly.map((v,i)=>v+(i&1?dy:dx)),cum:sh.cum};
  if(sh.hz)r.hz=sh.hz;return r}
// signed distance (mm), negative inside; +band when outside the grid
function sdf(sh,X,Y){
  const hx=sh.hx,gx=(X-sh.ox)/hx,gy=(Y-sh.y0)/abs(hx);   // (hx is the step h, or -h in a mirror image: see mirS. Its size is taken here rather than h read as well: this is the function the slide spends most of its time in, and a number read from a shape is not free)
  if(gx<0||gy<0||gx>=sh.nx-1||gy>=sh.ny-1)return sh.band;
  const ix=gx|0,iy=gy|0,fx=gx-ix,fy=gy-iy,i=iy*sh.nx+ix,d=sh.d,a=d[i],b=d[i+1],c=d[i+sh.nx],e=d[i+sh.nx+1];
  return a+(b-a)*fx+(c-a)*fy+(a-b-c+e)*fx*fy;
}
// The gradient of a shape's distance (sgX, sgY: per unit distance), from its distance f at the point and one step of its grid on in x and in y:
// unlike the slope within one cell of the grid, it does not jump from cell to cell.
let sgX=0,sgY=0;
function sdfD(sh,X,Y,f){const e=sh.h;sgX=(sdf(sh,X+e,Y)-f)/e;sgY=(sdf(sh,X,Y+e)-f)/e}
// arc-length coordinate (mm) of the nearest boundary point; valid inside the band
let sarcR=0;
function sarc(sh,X,Y){
  const hx=sh.hx,gx=(X-sh.ox)/hx,gy=(Y-sh.y0)/abs(hx);
  if(gx<0||gy<0||gx>=sh.nx-1||gy>=sh.ny-1)return 0;
  const ix=gx|0,iy=gy|0,fx=gx-ix,fy=gy-iy,i=iy*sh.nx+ix,nx=sh.nx,w0=(1-fx)*(1-fy),w1=fx*(1-fy),w2=(1-fx)*fy,w3=fx*fy;
  const c=sh.cs[i]*w0+sh.cs[i+1]*w1+sh.cs[i+nx]*w2+sh.cs[i+nx+1]*w3,s=sh.sn[i]*w0+sh.sn[i+1]*w1+sh.sn[i+nx]*w2+sh.sn[i+nx+1]*w3;
  let a=atan2(s,c);if(a<0)a+=TAU;a=a/TAU*sh.L;sarcR=a;return sh.sK&&a>sh.sK[0]?a-sh.sK[1]:a;   // (sh.sK: beyond this point of a redrawn outline, distance along it is counted as it was before; sarcR: as it is now)
}
// open curve -> grids of arc length s (mm) and signed offset n (mm; positive on the +x side of a curve that runs down the page)
function mkCurve(pts,band,h){
  const n=pts.length/2;let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
  for(let i=0;i<n;i++){const x=pts[i*2],y=pts[i*2+1];if(x<x0)x0=x;if(x>x1)x1=x;if(y<y0)y0=y;if(y>y1)y1=y}
  const pad=band+2*h;x0-=pad;y0-=pad;x1+=pad;y1+=pad;
  const nx=Math.ceil((x1-x0)/h)+1,ny=Math.ceil((y1-y0)/h)+1,N=nx*ny,d2=new Float32Array(N).fill(band*band),ss=new Float32Array(N),sn=new Float32Array(N).fill(band);
  const cum=new Float64Array(n);for(let i=1;i<n;i++)cum[i]=cum[i-1]+hyp(pts[i*2]-pts[i*2-2],pts[i*2+1]-pts[i*2-1]);
  const bc=Math.ceil(band/h)+1;
  for(let i=0;i<n-1;i++){const ax=pts[i*2],ay=pts[i*2+1],ex=pts[i*2+2]-ax,ey=pts[i*2+3]-ay,el2=ex*ex+ey*ey||1e-12;
    const gx0=Math.max(0,floor((mn(ax,ax+ex)-x0)/h)-bc),gx1=Math.min(nx-1,Math.ceil((mx(ax,ax+ex)-x0)/h)+bc);
    const gy0=Math.max(0,floor((mn(ay,ay+ey)-y0)/h)-bc),gy1=Math.min(ny-1,Math.ceil((mx(ay,ay+ey)-y0)/h)+bc);
    for(let gy=gy0;gy<=gy1;gy++)for(let gx=gx0;gx<=gx1;gx++){
      const px=x0+gx*h-ax,py=y0+gy*h-ay;let t=(px*ex+py*ey)/el2;t=t<0?0:t>1?1:t;
      const dx=px-t*ex,dy=py-t*ey,dd=dx*dx+dy*dy,k=gy*nx+gx;
      if(dd<d2[k]){d2[k]=dd;ss[k]=cum[i]+t*sqrt(el2);sn[k]=(ex*py-ey*px<=0?1:-1)*sqrt(dd)}
    }}
  return {x0,y0,h,nx,ny,s:ss,n:sn,L:cum[n-1],band,pts,cum};
}
let cvS=0,cvN=0;
function curveAt(c,X,Y){
  const gx=(X-c.x0)/c.h,gy=(Y-c.y0)/c.h;
  if(gx<0||gy<0||gx>=c.nx-1||gy>=c.ny-1)return false;
  const ix=gx|0,iy=gy|0,fx=gx-ix,fy=gy-iy,i=iy*c.nx+ix,nx=c.nx,w0=(1-fx)*(1-fy),w1=fx*(1-fy),w2=(1-fx)*fy,w3=fx*fy;
  cvS=c.s[i]*w0+c.s[i+1]*w1+c.s[i+nx]*w2+c.s[i+nx+1]*w3;cvN=c.n[i]*w0+c.n[i+1]*w1+c.n[i+nx]*w2+c.n[i+nx+1]*w3;return true;
}
// point on the curve at arc length s, displaced by n to its +x side
function curvePt(c,s,n){
  const m=c.pts.length/2;let i=1;while(i<m-1&&c.cum[i]<s)i++;
  const ax=c.pts[i*2-2],ay=c.pts[i*2-1],ex=c.pts[i*2]-ax,ey=c.pts[i*2+1]-ay,l=hyp(ex,ey)||1,t=(s-c.cum[i-1])/l;
  return [ax+ex*t+ey/l*n,ay+ey*t-ex/l*n];
}
function rrectP(cx,cy,w,h,rot,r){const o=[],c=cos(rot),s=sin(rot),q=[[w/2-r,h/2-r,0],[-(w/2-r),h/2-r,PI/2],[-(w/2-r),-(h/2-r),PI],[w/2-r,-(h/2-r),1.5*PI]];
  for(const k of q)for(let j=0;j<=6;j++){const a=k[2]+j/6*PI/2,x=k[0]+r*cos(a),y=k[1]+r*sin(a);o.push(cx+x*c-y*s,cy+x*s+y*c)}return o}
// An outline pushed in over part of its length, as a papilla raises the wall of a tube into its lumen: within W (mm along the outline) of its point
// nearest (cx,cy), each point moves inwards by up to H in a smooth bell. The rest of the outline, and the grid it is measured on, stay exactly as they
// were; sK (um) is the place beyond which distance along the new outline is to be counted less the length the bulge added (see o.sK in the tube).
function bulge(sh,band,cx,cy,H,W){   // (W: one length, or [before, after] the point along the outline)
  const Wa=W.length?W[0]:W,Wb=W.length?W[1]:W;
  const P=sh.poly,n=P.length/2,C=sh.cum;let k=0,b=1e9;
  for(let i=0;i<n;i++){const d=hyp(P[i*2]-cx,P[i*2+1]-cy);if(d<b){b=d;k=i}}
  const s0=C[k],o=[],os=[];
  for(let i=0;i<n;i++){const j=(i+1)%n,ax=P[i*2],ay=P[i*2+1],ex=P[j*2]-ax,ey=P[j*2+1]-ay,l=hyp(ex,ey);o.push(ax,ay);os.push(C[i]);
    if(C[i]+l>s0-Wa-1.5&&C[i]<s0+Wb+1.5){const m=Math.ceil(l/0.1);for(let q=1;q<m;q++){o.push(ax+ex*q/m,ay+ey*q/m);os.push(C[i]+l*q/m)}}}
  const m=o.length/2,q=o.slice();
  for(let i=0;i<m;i++){const u=(os[i]-s0)/(os[i]<s0?Wa:Wb);if(abs(u)>=1)continue;
    const a=(i+m-1)%m,c=(i+1)%m;let tx=o[c*2]-o[a*2],ty=o[c*2+1]-o[a*2+1];const l=hyp(tx,ty)||1;tx/=l;ty/=l;
    let nx=-ty,ny=tx;if(sdf(sh,o[i*2]+nx*0.2,o[i*2+1]+ny*0.2)>0){nx=-nx;ny=-ny}
    const h=H*(1-u*u)*(1-u*u);q[i*2]+=nx*h;q[i*2+1]+=ny*h}
  // Counted as the old outline was, and along the bulge by what it adds.
  const c=new Float64Array(m+1);let add=0,e=0;
  for(let i=0;i<m;i++){
    const j=(i+1)%m;c[i]=os[i]+add;
    if(!e&&os[i]>=s0+Wb)e=[c[i]*1000,add*1000];
    if(abs(os[i]-s0)<mx(Wa,Wb)+1.5&&i<m-1)add+=hyp(q[j*2]-q[i*2],q[j*2+1]-q[i*2+1])-(os[i+1]-os[i])}
  c[m]=C[n]+add;
  const out=mkShape(q,band,sh.h,true,[sh.x0,sh.y0],c,c[m]);out.cum=c;out.hid=sh.hid;
  return {sh:out,sK:e};
}

// The outlines of the region where a field is negative, on a grid (nx by ny points, h apart, from x0, y0): a list of closed outlines, each a flat
// list of x, y. f(k) gives the field at point k of the grid, and is asked only for the points beside an outline: seed(val, st) puts on the list
// st a square of the grid that each outline passes through (k: the square whose first corner is point k; val(k): the field there, kept once
// worked out), and each is followed from there square by square. Each outline runs with the region on its left, so every crossing of a grid
// line has one piece of outline coming in and one going out, and following them from any crossing comes back to it. Round its edge the grid
// counts as outside the region.
// (A square's sides: 0 the one from its first corner along x, 1 the far one along y, 2 the far one along x, 3 the one from its first corner along y.)
const CT=['','03','10','13','21','','20','23','32','02','','12','31','01','30',''];
function contour(f,nx,ny,x0,y0,h,seed){
  const N=nx*ny,F=new Float32Array(N).fill(NaN),nxt=new Int32Array(2*N).fill(-1),seen=new Uint8Array(N),st=[],ks=[],out=[],key=(k,e)=>e===0?2*k:e===1?2*k+3:e===2?2*(k+nx):2*k+1,
    val=k=>{let v=F[k];if(v!==v){const i=k%nx;v=F[k]=i===0||i===nx-1||k<nx||k>=N-nx?1:f(k)}return v};
  seed(val,st);
  while(st.length){const k=st.pop(),i=k%nx;if(k<0||seen[k]||i===nx-1||k>=N-nx)continue;seen[k]=1;
    const a=val(k),b=val(k+1),c=val(k+nx),e=val(k+nx+1),q=(a<0?1:0)|(b<0?2:0)|(e<0?4:0)|(c<0?8:0);if(q===0||q===15)continue;
    const t=q===5?(a+b+c+e<0?'0123':'0321'):q===10?(a+b+c+e<0?'3012':'1032'):CT[q];   // (two corners across from each other: joined through the middle or not, by the mean)
    for(let u=0;u<t.length;u+=2){const s=key(k,+t[u]);nxt[s]=key(k,+t[u+1]);ks.push(s)}
    if((a<0)!==(b<0))st.push(k-nx);if((b<0)!==(e<0))st.push(k+1);if((c<0)!==(e<0))st.push(k+nx);if((a<0)!==(c<0))st.push(k-1)}
  for(const s of ks){if(nxt[s]<0)continue;const P=[];let k=s;
    while(nxt[k]>=0){const n=k>>1,a=F[n],t=a/(a-F[n+(k&1?nx:1)]),i=n%nx,j=(n-i)/nx;P.push(x0+(i+(k&1?0:t))*h,y0+(j+(k&1?t:0))*h);const q=nxt[k];nxt[k]=-1;k=q}
    if(P.length>=6)out.push(P)}
  return out;
}
// A closed outline without the points that lie within e of the straight line between the neighbours that are kept.
function thin(P,e){const n=P.length/2,o=[P[0],P[1]];let a=0;
  for(let i=2;i<=n;i++){const ax=P[a*2],ay=P[a*2+1],ex=P[i%n*2]-ax,ey=P[i%n*2+1]-ay,l=hyp(ex,ey)||1;let ok=true;
    for(let k=a+1;k<i&&ok;k++)ok=abs((P[k*2]-ax)*ey-(P[k*2+1]-ay)*ex)<=e*l;
    if(!ok){a=i-1;o.push(P[a*2],P[a*2+1])}}
  return o}
