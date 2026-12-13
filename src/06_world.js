// ===== anatomy: a coronal whole-mount, all coordinates in mm (x: midline 0, viewer's left negative; y: vertex 0, soles 1753) =====
const S={},PL=[];let ORG=[],seedOff=0;
function SP(pts,band,arc,h){return mkShape(crSpline(pts,true,1.2),band,h,arc)}
function EL(cx,cy,rx,ry,rot,band,arc){return mkShape(ellP(cx,cy,rx,ry,rot),band,0,arc)}
function ST(pts,R,band,arc,fine){return mkShape(strokeP(pts,R,0,fine),band,0,arc)}
// Redraw a stretch of a stroke's outline (ST, without `fine`), leaving the rest of it, and the grid it is measured on, exactly as they were: each
// point of either side moves sideways by f(y, side) mm (side -1: the side of lesser x; +1: the other), which must be 0 beyond the stretch and come
// to it smoothly. Distance along the outline is counted as it was outside each redrawn stretch, and in proportion within it (fm: from the new
// count to the old), so the wall's pattern elsewhere stays exactly where it was and runs on through the stretch without a step.
function reshape(o,f){const sh=o.sh,P=sh.poly.slice(),n=P.length/2,nc=(n-22)/2,mv=[[n,-1],[n,-1]];   // (a stroke's outline: one side, eleven points of the end cap, the other side, eleven of the start cap)
  let ya=1e9,yb=-1e9;
  for(let i=0;i<n;i++){const sd=i<nc?-1:i>=nc+11&&i<2*nc+11?1:0;if(!sd)continue;const dx=f(P[i*2+1],sd);if(dx){P[i*2]+=dx;const m=mv[sd<0?0:1];if(i<m[0])m[0]=i;if(i>m[1])m[1]=i}}
  const N=mkShape(P,sh.band,sh.h,false,[sh.x0,sh.y0]),cn=new Float64Array(n+1),co=sh.cum,K=[0,0];
  for(let i=0;i<n;i++){const j=(i+1)%n;cn[i+1]=cn[i]+hyp(P[j*2]-P[i*2],P[j*2+1]-P[i*2+1])}
  for(const [a,b] of mv)if(b>=0){K.push(cn[a-1],co[a-1],cn[b+1],co[b+1]);for(let i=a-1;i<=b+1;i++){const y=P[i*2+1];if(y<ya)ya=y;if(y>yb)yb=y}}
  K.push(cn[n],co[n]);   // (the two counts agree, but for a constant, outside the stretches)
  const fm=a=>{let i=2;while(i<K.length-2&&a>K[i])i+=2;const a0=K[i-2],b0=K[i-1];return b0+(a-a0)*(K[i+1]-b0)/(K[i]-a0||1)};
  // Distance along the outline is kept from the old outline wherever it cannot have changed: further than the band from every redrawn segment.
  // Within that, it is found again exactly as mkShape finds it but kept in full, then counted as before and stored as mkShape stores it, so that
  // outside the stretches each point of the grid is exactly what it was. (Only those rows are measured again: this runs too seldom to be
  // compiled, and the whole grid took eight times as long as making the shape.)
  const {x0,y0,h,nx,ny,band}=N,same=x0===sh.x0&&y0===sh.y0&&nx===sh.nx&&ny===sh.ny,bc=Math.ceil(band/h)+1,
    r0=same?Math.max(0,floor((ya-band-y0)/h)-1):0,r1=same?Math.min(ny-1,Math.ceil((yb+band-y0)/h)+1):ny-1,o0=r0*nx,
    d2=new Float32Array((r1-r0+1)*nx).fill(band*band),ss=new Float64Array(d2.length);
  N.cs=same?sh.cs:new Float32Array(nx*ny).fill(1);N.sn=same?sh.sn:new Float32Array(nx*ny);
  for(let i=0;i<n;i++){const j=(i+1)%n,ax=P[i*2],ay=P[i*2+1],bx=P[j*2],by=P[j*2+1],ex=bx-ax,ey=by-ay,el2=ex*ex+ey*ey||1e-12;
    const gy0=Math.max(r0,floor((mn(ay,by)-y0)/h)-bc),gy1=Math.min(r1,Math.ceil((mx(ay,by)-y0)/h)+bc);if(gy0>gy1)continue;
    const gx0=Math.max(0,floor((mn(ax,bx)-x0)/h)-bc),gx1=Math.min(nx-1,Math.ceil((mx(ax,bx)-x0)/h)+bc);
    for(let gy=gy0;gy<=gy1;gy++)for(let gx=gx0;gx<=gx1;gx++){const px=x0+gx*h-ax,py=y0+gy*h-ay;let t=(px*ex+py*ey)/el2;t=t<0?0:t>1?1:t;
      const dx=px-t*ex,dy=py-t*ey,dd=dx*dx+dy*dy,k=gy*nx+gx-o0;if(dd<d2[k]){d2[k]=dd;ss[k]=cn[i]+t*sqrt(el2)}}}
  for(let k=0;k<ss.length;k++){const a=Math.fround(fm(ss[k]))/sh.L*TAU;N.cs[k+o0]=cos(a);N.sn[k+o0]=sin(a)}
  N.L=sh.L;N.poly=P;N.cum=cn;o.sh=N;return o}
// The same outline measured further from it (band, mm), on the same grid: within the old band, at grid points, the distances are exactly what they
// were. (A shape knows its distance only as far as its band, and keeps its own band so that what is drawn from it elsewhere does not change.)
// Given h, it is measured on a grid that fine instead (a small outline's own grid can be much finer than a copy needs, and the cost goes with
// the band over the grid, squared).
const widen=(sh,band,arc,h)=>mkShape(sh.poly,band,h||sh.h,arc,[sh.x0,sh.y0]);
// The lumen of a vessel that shows where other things lie in front of it: its own (the union of the outlines P, with a fillet of k mm where two
// of them meet) less each of those (C: see o.cf in the vessel; bx: only inside this box, mm) with room for the vessel's own wall (w, um) against it, and
// with every corner that leaves rounded to the radius r (mm). So the vessel keeps a whole wall where it passes behind something, and its lumen
// closes there round a curve, as a vessel's does where it leaves the plane. The answer is a list of closed outlines, each a shape like any
// other: the wall is then drawn from it as any vessel's is, by true distance from the lumen and distance along it, so its layers keep their
// thickness round every corner and its pattern runs on round the end.
// (w and r may be functions of the place, X, Y in mm: r should change only along the vessel, not across it. bx: only inside this box. h: the
// grid the work is done on, mm; band, hf: the band and the grid of the shapes returned.)
//   Three outlines are followed in turn (see contour): the lumen that shows, with its corners; that lumen drawn in by r, which loses the corners
// and whatever is narrower than 2r; and the points within r of that, which is the rounded lumen. The first is looked for along rows of the
// grid a little less than 2r apart, over the box of each of P (what lies between two rows will not outlast the drawing in). For the other two,
// distance from the outline before is measured as mkShape measures it, on the same grid, and each is looked for r to the proper side of the
// points of the outline before. An island in the lumen, where something small lies wholly in front of the vessel, is left out: the lumen runs
// on behind it, as the vessels of the chest do behind one another.
function shown(P,k,C,w,r,bx,h,band,hf){
  const wf=typeof w==='function'?w:()=>w,rf=typeof r==='function'?r:()=>r,nc=C.length,np=P.length;let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9,rm=0,rn=1e9;
  for(const s of P){x0=mn(x0,s.bx0);y0=mn(y0,s.by0);x1=mx(x1,s.bx1);y1=mx(y1,s.by1)}
  if(bx){x0=mx(x0,bx[0]);y0=mx(y0,bx[1]);x1=mn(x1,bx[2]);y1=mn(y1,bx[3])}
  x0-=3*h;y0-=3*h;const nx=Math.ceil((x1-x0)/h)+4,ny=Math.ceil((y1-y0)/h)+4;
  for(let j=0;j<=8;j++)for(let i=0;i<=8;i++){const R=rf(x0+(x1-x0)*i/8,y0+(y1-y0)*j/8);rm=mx(rm,R);rn=mn(rn,R)}   // (the greatest and least rounding, near enough: r changes slowly)
  for(const c of C){const t=2.6+c.w/1000,f=(g,m)=>g(...c.P.map(m));c.q=[f(Math.min,s=>s.bx0)-t,f(Math.min,s=>s.by0)-t,f(Math.max,s=>s.bx1)+t,f(Math.max,s=>s.by1)+t];if(c.bx){c.q[0]=mx(c.q[0],c.bx[0]);c.q[1]=mx(c.q[1],c.bx[1]);c.q[2]=mn(c.q[2],c.bx[2]);c.q[3]=mn(c.q[3],c.bx[3])}}   // (c.q: the box outside which a cover is too far off to count, taking the wall as at most 2.5 mm)
  const bd=rm+4*h,
    at=(g,seed)=>contour(g,nx,ny,x0,y0,h,seed).filter(p=>{let a=0;for(let i=0,n=p.length;i<n;i+=2)a+=p[i]*p[(i+3)%n]-p[(i+2)%n]*p[i+1];return a>h*h}).map(p=>thin(p,0.0007)),   // (not the islands, which run the other way round, nor specks)
    // the field round some outlines: the distance from the nearest, negative inside one, less sg times r; and the squares to look for its zero line in
    near=(L,sg)=>{const S=L.map(p=>mkShape(p,bd,h,false,[x0,y0])),O=S.map(s=>[Math.round((s.x0-x0)/h),Math.round((s.y0-y0)/h)]);
      return [k=>{const i=k%nx,j=(k-i)/nx;let v=bd;for(let u=0;u<S.length;u++){const s=S[u],a=i-O[u][0],b=j-O[u][1];if(a>=0&&b>=0&&a<s.nx&&b<s.ny){const d=s.d[b*s.nx+a];if(d<v)v=d}}return v-sg*rf(x0+i*h,y0+j*h)},
        (val,st)=>{for(const p of L)for(let i=0,n=p.length;i<n;i+=2){const ax=p[i],ay=p[i+1],ex=p[(i+2)%n]-ax,ey=p[(i+3)%n]-ay,l=hyp(ex,ey)||1,m=Math.ceil(l/h);
          for(let u=0;u<m;u++){const X=ax+ex*u/m,Y=ay+ey*u/m,q=-sg*rf(X,Y)/l,gi=floor((X-ey*q-x0)/h),gj=floor((Y+ex*q-y0)/h);   // (an outline runs with its inside on its left)
            for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++)if(gi+a>=0&&gj+b>=0&&gi+a<nx-1&&gj+b<ny-1)st.push((gj+b)*nx+gi+a)}}}]};
  const L=at(n=>{const X=x0+n%nx*h,Y=y0+floor(n/nx)*h;let v=sdf(P[0],X,Y);
    for(let i=1;i<np;i++)v=sMin(v,sdf(P[i],X,Y),k);
    if(bx)v=mx(v,mx(mx(bx[0]-X,X-bx[2]),mx(bx[1]-Y,Y-bx[3])));
    if(v<0){const ww=wf(X,Y)/1000;for(let i=0;i<nc;i++){const c=C[i],b=c.q;if(X<b[0]||Y<b[1]||X>b[2]||Y>b[3])continue;const q=ww+(c.wf?c.wf(X,Y):c.w)/1000-cvD(c,X,Y);if(q>v)v=q}}
    return v},(val,st)=>{const dj=mx(1,floor(1.7*rn/h)),di=mx(1,floor(1.5*rn/h));   // (what outlasts the drawing in holds a disc of radius r: a row finds it, and so does every di-th point of that row)
      for(const s of P){const i0=mx(0,floor((s.bx0-x0)/h)-1),i1=mn(nx-2,Math.ceil((s.bx1-x0)/h)+1),j1=mn(ny-2,Math.ceil((s.by1-y0)/h));
        for(let j=dj*Math.ceil(mx(1,(s.by0-y0)/h)/dj);j<=j1;j+=dj)for(let i=i0;i<i1;i+=di)if(val(j*nx+i)<0!==val(j*nx+mn(i1,i+di))<0)for(let u=i;u<i+di&&u<i1;u++)st.push(j*nx+u)}});
  return at(...near(at(...near(L,-1)),1)).map(p=>mkShape(p,band,hf,true))}
const bump=(y,c,h)=>{const u=(y-c)/h;return u>-1&&u<1?(1-u*u)*(1-u*u):0};   // a smooth rise and fall, 1 at c, 0 beyond h either side
function add(name,sh,ext,fn,extra){const o=Object.assign({name,sh,ext,fn},extra||{});ORG.push(o);return o}
// Tube organs take the seed of their patterns from their place in the list, so an organ added later in the project is passed through NEW(),
// which keeps every older organ's seed, and with it its exact appearance, as it was.
function NEW(o){seedOff++;return o}
function tubeOrg(name,sh,kind,p){
  const L=sh.L*1000,o=Object.assign({name,sh,fn:tube,kind,seed:300+ORG.length-seedOff,vil:0,fA:0,fP:1,fN:2,axial:false,sero:true,tsm:400,tmp:700,tad:150},p);
  if(o.fA){o.fN=Math.max(2,2*Math.round(L/o.fP/2));o.fP=L/o.fN}
  o.cP=L/Math.max(1,Math.round(L/3800));
  if(o.ext===undefined)o.ext=(o.tm+o.tsm+o.tmp+o.tad)/1000;
  o.jm=(o.fA+o.vil)/1000+0.25;   // how far its mucosa reaches into its own lumen (see `join` in the sampler)
  ORG.push(o);return o;
}
function buildCoronal(){
  ORG=[];seedOff=0;
  const half=[[0,0],[38,5],[65,32],[77,78],[76,122],[70,158],[62,190],[54,212],[51,238],[53,266],
    [80,286],[135,296],[190,308],[226,336],[241,392],[249,470],[251,560],[262,640],[274,720],[280,790],
    [292,832],[300,884],[298,936],[284,968],[262,972],[244,940],[236,880],[232,802],
    [218,722],[204,642],[196,572],[186,502],[178,442],[171,402],[165,388],
    [159,412],[157,470],[156,540],[154,610],[156,680],[164,750],[175,820],[181,880],
    [179,960],[171,1060],[159,1160],[149,1240],[146,1300],[150,1370],[142,1460],[124,1560],[116,1630],
    [122,1690],[140,1725],[136,1749],[100,1753],[70,1741],[62,1700],
    [64,1640],[66,1560],[64,1460],[62,1360],[56,1280],[52,1220],[46,1130],[38,1030],[27,953],[0,926]];
  S.body=mkShape(crSpline(mirrorHalf(half),true,2),22,2,true);
  // Where which hair grows (see the kinds of hair, HKP): the scalp; in the male the beard on the side of the face and jaw; coarse hair in the armpit
  // and round the perineum; body hair on the forearm and the leg, and in the male on the upper arm and thigh; vellus everywhere else.
  S.body.hz=hairZones(S.body,(sx,X,Y)=>{const ax=abs(X);
    if(Y<98&&ax<90)return 3;
    if(Y<228)return sx&&Y>118?4:1;
    if(Y<300)return 1;
    if(ax>150&&ax<186&&Y>378&&Y<452)return 4;
    if(ax<48&&Y>895&&Y<1045)return 4;
    if(ax>186&&Y<1000)return Y>560||sx?2:1;
    if(Y<880)return 1;
    if(Y<1240)return sx?2:1;
    if(Y<1640)return 2;
    return 1});
  const both=f=>{f(1);f(-1)};
  const V=(n,pts,R,w,art,ex,fine)=>NEW(add(n,ST(pts,R,4,true,fine),w/1000,vessel,Object.assign({w,art},ex||{})));   // a vessel added in a later pass (fine: round ends of as many pieces as the width needs; see strokeP)
  const sgn=(pts,s)=>s<0?flipX(pts):pts;
  // A vessel drawn from its lumen as it shows where other things lie in front of it (shown, above; lumen, o.cf and o.tr in the vessel). V: the
  // outlines that are together its course (k: the fillet where two of them meet, mm), the first giving its name and wall. Each stands in the list
  // as an organ that draws the pieces of that lumen which lie near it (org: those organs, sharing o.lm; the lumen is worked out when a point near
  // the vessel is first asked for, not when the plane is built). C: what lies in front; r: the rounding of the lumen where it closes against one
  // of them, mm; h, hf: the grid the lumen is worked out on, and the grid of each piece; ex: the rest of what a piece is, with tr if the vessel
  // divides; bx: only inside this box. (cv: the vessel as something that lies in front of another.)
  const lum=(V,k,C,r,h,hf,ex,bx)=>{const v=V[0],T=ex&&ex.tr,e=(v.w+2*VFC)/1000,P=V.map(o=>o.sh),bad=C.find(c=>c.P.some(s=>s.band<(v.w+c.w)/1000+(c.k||0)+0.2)),
      w=T?(X,Y)=>{const ux=X-T[0],uy=Y-T[1],dw=(hyp(ux,uy)-T[2])*1000;return uy<0&&dw>0?mix(T[4],v.w,sstep(T[3],0,dw)):v.w}:v.w,
      lm={pc:null,mk:()=>shown(P,k,C,w,r,bx,h,v.w/1000+0.6,hf).map(sh=>Object.assign({name:v.name,sh,ext:e,w:v.w,art:v.art,x0:sh.bx0-e,y0:sh.by0-e,x1:sh.bx1+e,y1:sh.by1+e,
        cf:C.filter(c=>c.q[0]<sh.bx1+1&&c.q[2]>sh.bx0-1&&c.q[1]<sh.by1+1&&c.q[3]>sh.by0-1)},ex))};
    if(bad)throw new Error(v.name+': something in front of it is measured only to '+Math.min(...bad.P.map(s=>s.band))+' mm from its outline, less than the two walls and its fillet. Give that shape a wider band.');
    return {org:V.map(o=>({name:v.name,sh:o.sh,ext:e+k/4,fn:lumen,lm,yB:bx&&bx[3]})),cv:{P,k,w:v.w,wf:T&&w,lm}}};   // (ext: a fillet carries the lumen up to k/4 beyond the outlines)
  const mb=(o,bx,own,r)=>Object.assign(Object.create(o),{bx,own,r});   // a tube whose wall is shared with another only inside the box bx (mm); own, r: see `mrg` in the tube
  const me=(o,bx,ee)=>Object.assign(mb(o,bx,false,0),{ee});   // the same, for two tubes that meet end to end (ee: where, and the direction of the bowel there; see J.ee in the tube)
  // A tube that leaves the plane of section at its far end: its folds die away over the last few mm, where the narrowing lumen would crowd them (pts: its course, as stroked; p: its measures)
  const tipF=(name,pts,p)=>{const c=crSpline(pts,false,0.5),cv=mkCurve(c,5,0.25),n=c.length/2;let L=0;for(let i=1;i<n;i++)L+=hyp(c[i*2]-c[i*2-2],c[i*2+1]-c[i*2-1]);
    const r=Object.assign({name},p);return {arcs:[{l0:0,r},{l0:L-5,r:Object.assign({},r,{fA:0.15*(p.fA||0)})}],cv,blend:4}};

  // ---- airway, thyroid, neck vessels ----
  // The trachea begins at the lower border of the cricoid cartilage. Its upper end stands a little way inside the lumen of the larynx, and the end
  // of the larynx inside the trachea's: where the two outlines cross, the wall passes from one to the other (see `mrg` in the tube).
  S.trachea=SP([[0,254.6],[6.3,254.8],[8,256],[8.44,258],[8.5,260.5],[8.5,270],[8.5,300],[9,338],[17,352],[38,377],[47,391],[42,397],[31,389],[12,368],[0,361],[-11,367],[-27,384],[-35,392],[-40,387],[-32,372],[-16,352],[-9,338],[-8.5,300],[-8.5,270],[-8.5,260.5],[-8.44,258],[-8,256],[-6.3,254.8]],4,true,0.3);
  // Larynx, cut coronally, with the pharynx it opens into. Above, the laryngopharynx; its lining runs down on each side into the piriform recess, between
  // the thyroid cartilage and the aryepiglottic fold, and over the top of the fold into the vestibule. The vestibule narrows to the vestibular (false)
  // folds, the ventricle runs out sideways beneath them, and below it the vocal folds almost meet. The free edge of each vocal fold, and a few
  // millimetres of the surface above and below it, is covered by thin squamous epithelium over Reinke's space and the vocal ligament; the pharynx and
  // the aryepiglottic folds are squamous too; everywhere else the lining is respiratory, with glands. Regions are measured along the wall, so each
  // ends square to the surface. The muscle of the fold is a shape of its own, drawn under the wall (below).
  const reinke=(x,y,px)=>{gLab="Reinke's space";oE+=mix(0.4,0.2,sstep(0,1.6,arcD))+0.06*vnoise(x/60,y/60,602);cellsN(x,y,px,30,0.25,2.3,1.8,0.2,603)};   // (loose and pale; denser towards each end of the fold)
  const rPhx={name:'Laryngopharynx',muc:mucSqA,eK:1,eEnd:0.24,eTap:2.5,tm:600,tsm:500,tmp:0,tad:0,cut:30,mH:0.21,mE:0.38};
  const rAe={name:'Aryepiglottic fold',muc:mucSqA,eK:0.6,eEnd:0.4,eTap:1,tm:300,tsm:1700,tmp:0,tad:300,cut:30,mH:0.21,mE:0.38,sub:airSub,gl:true};
  const rVe={name:'Larynx · vestibule',muc:mucResp,tm:250,tsm:2400,tmp:0,tad:400,cut:14,mH:0.09,mE:0.46,sub:airSub,gl:true};
  const rVn={name:'Larynx · ventricle',muc:mucResp,tm:250,tsm:900,tmp:0,tad:150,cut:14,mH:0.09,mE:0.46,sub:airSub,gl:true};
  const rIn={name:'Larynx · infraglottic',muc:mucResp,tm:250,tsm:1800,tmp:0,tad:400,cut:14,mH:0.09,mE:0.46,sub:airSub,gl:true};
  const rVo={name:'Vocal fold',muc:(t,gm,px,x,y)=>{if(gm<0){gLab='Lumen';return}if(!squamous(t,gm,px))reinke(x,y,px)},eK:0.42,eEnd:0.42,eTap:0.9,tm:150,tsm:1410,tmp:0,tad:0,cut:14,mH:0.25,mE:0.4,
    sub:(x,y,px,zs,t)=>{if(zs<t*mix(1,0.55,sstep(0,2.2,arcD)))reinke(x,y,px);else{gLab='Vocal ligament';fibro(x,y,px,0.78,604)}return true}};   // (the ligament thins to nothing at each end of the fold)
  const lxH=[[0,206.5],[5,206.6],[10,206.9],[14.2,208],[16.6,210.6],[17,214],[16.2,218],[15.2,222],[14.7,226],[14.3,228.4],[13.5,229.9],[12.8,228.6],[12.7,225],[12.75,221],[12.5,217.5],[11.8,215],[10.5,213.9],[9.3,214.6],
    [8.75,216.8],[8.7,220],[8.8,224],[7.6,228.5],[4.6,231.9],[3.3,233.1],[3.3,234.1],[4.2,234.7],[7.6,234.7],[8.1,235.6],[7.6,236.4],[3.6,236.6],[1.6,237.2],[1.3,238.3],[1.9,240],[4.2,245],[7.2,251.5],
    [8.2,254.9],[8.5,256.9],[8.46,259.2],[8,261.6],[6.5,262.8],[4,263.2],[0,263.3]];
  const lxS=mkShape(crSpline(mirrorHalf(lxH),true,0.35),7.5,0.2,true),lxAt=(x,y)=>{const a=sarc(lxS,x,y);return mn(a,lxS.L-a)};   // (lxAt: how far round the wall from the top a point lies)
  both(s=>NEW(add('Thyroid cartilage',ST(sgn([[18,220.5],[17.1,228],[16.9,236],[16.6,246.5]],s),1.3,2),0,(x,y,px,d)=>{cartilage(x,y,px,-d*1000)})));
  both(s=>NEW(add('Cricoid cartilage',EL(s*11.5,251.5,1.3,3.2,0,2),0,(x,y,px,d)=>{cartilage(x,y,px,-d*1000)})));
  const lx=NEW(tubeOrg('Larynx',lxS,'gi',{arcs:[{l0:0,r:rPhx},{l0:lxAt(13.5,229.9),r:rAe},{l0:lxAt(8.72,218.5),r:rVe},{l0:lxAt(7.85,235.15),r:rVn},{l0:lxAt(5.1,236.5),r:rVo},{l0:lxAt(2.9,242.2),r:rIn}],
    blend:1.2,wob:0.5,subW:true,ext:3.2,tm:250,tsm:1800,tmp:0,tad:400,sero:false,seed:946,advF:true,mrgR:0,lumN:(X,Y)=>Y<214?'Laryngopharynx':'Larynx'}));
  // The thyroarytenoid muscle fills the fold from the floor of the ventricle down to the cricoid and out to the thyroid cartilage; the part of it beside
  // the ligament is the vocalis. Its fibres run from front to back, so here they are cut across. The wall of the larynx and the cartilages lie over its edges.
  both(s=>NEW(add('Larynx',SP(sgn([[16.2,231.9],[16.4,236],[16.2,240],[15.7,244],[14.6,246.9],[11.8,248.6],[9,248.2],[6.6,245.5],[4.4,241.8],[2.6,239.2],[2.2,237.8],[4.5,237.3],[7.5,237],
    [9.2,236.2],[8.9,234.4],[8.4,232.9],[10,231.7],[13,231.3]],s),1.5),0,(x,y,px,d)=>{
    if(d>-0.2){gLab='Perimysium';fibro(x,y,px,0.5,605);return}
    muscleX(x,y,px);if(abs(x)<5200){gOrg='Vocal fold';gLab='Vocalis muscle'}else gLab='Thyroarytenoid muscle';
    if(px<70){voroB(x,y,1700,0.75,606);const w=line(vB,15,px)*det(px,24,70);if(w>0){if(w>0.5)gLab='Perimysium';oE=mix(oE,0.5,w);oH=mix(oH,0.05,w)}}})));   // fascicles
  both(s=>NEW(add('Larynx',SP(sgn([[8.2,228.8],[11,229.6],[14,230.7],[16.9,229.8],[17.1,232.6],[12.5,232.7],[8.6,233.6]],s),1),0,(x,y,px)=>{gLab='Loose connective tissue';fibro(x,y,px,0.42,613)})));   // (the paraglottic space, under the floor of the piriform recess)
  const tr=tubeOrg('Trachea and bronchi',S.trachea,'resp',{muc:mucResp,tm:250,tsm:1500,tmp:0,tad:500,ext:2.5,cut:14,mH:0.09,mE:0.46,axial:true,sero:false,mrgR:0});
  lx.join=[S.trachea];tr.join=[lxS];lx.mrg=[tr];tr.mrg=[lx];
  // Four parathyroid glands, two to each lobe of the thyroid: the upper beside the cricoid and the first rings of the trachea, the lower at the lower
  // pole. Each lies half sunk in the surface of the lobe, inside the sheath of the gland but outside its capsule.
  const ptS=s=>EL(s*13,262.6,1.45,2.7,0,2),ptI=s=>EL(s*22.5,298.4,1.5,2.7,s*0.7,2),ptSh=[[ptS(1),ptI(1)],[ptS(-1),ptI(-1)]];
  both(s=>add('Thyroid',SP(sgn([[12.2,252],[19,245],[28,251],[32.5,270],[29,290],[20,299],[13,292],[12,272]],s),2),0,thyroid,{pt:ptSh[s>0?0:1]}));
  both(s=>add('Superior parathyroid gland',ptSh[s>0?0:1][0],0,parathyroid));
  both(s=>NEW(add('Inferior parathyroid gland',ptSh[s>0?0:1][1],0,parathyroid)));
  both(s=>add('Common carotid artery',ST(sgn([[40,232],[41,262],[39,289]],s),3.3,3,true),0,vessel,{w:1000,art:true}));
  both(s=>add('Internal jugular vein',ST(sgn([[52,236],[54,264],[51,289]],s),5.2,2,true),0,vessel,{w:450,art:false}));
  for(const o of ORG)if(o.fn===vessel)o.ext=o.w/1000;

  // ---- heart and great vessels ----
  // Drawn as the heart is seen from the front. The pulmonary trunk leaves the right ventricle in front of the root of the aorta and divides beneath
  // the arch: the left pulmonary artery arches over the left main bronchus, the right passes behind the ascending aorta and the superior vena cava.
  // The aorta leaves the left ventricle behind the trunk, and its arch ends behind the left main bronchus. Bronchi are drawn in front of vessels.
  // Valves, as in diastole: the cusps of the aortic and pulmonary valves meet across the root of each artery, and the leaflets of the mitral and
  // tricuspid valves hang open into the ventricles.
  const leaf=(n,pts,R)=>NEW(add(n,ST(pts,R,1.5),0,(x,y,px)=>{gLab='Valve leaflet';fibro(x,y,px,0.8,631)}));
  leaf('Aortic valve',[[31.6,435.3],[27.7,437.8],[21.1,437.8]],[0.4,0.32,0.3]);leaf('Aortic valve',[[19.4,448.5],[21.6,444.4],[21.1,437.8]],[0.4,0.32,0.3]);
  leaf('Pulmonary valve',[[4.9,458],[0.8,455.1],[-2,448.8]],[0.4,0.32,0.3]);leaf('Pulmonary valve',[[-13.3,450.8],[-8.3,451.5],[-2,448.8]],[0.4,0.32,0.3]);
  leaf('Tricuspid valve',[[-12.9,447],[-13.5,455],[-15.5,462]],[0.45,0.35,0.25]);leaf('Tricuspid valve',[[-24.5,446],[-21.5,454.5],[-19,462]],[0.45,0.35,0.25]);
  leaf('Mitral valve',[[38.6,441],[40,451],[43,459]],[0.45,0.35,0.25]);leaf('Mitral valve',[[49.4,441],[49.5,449],[48,455]],[0.45,0.35,0.25]);
  const pt=V('Pulmonary trunk',[[-8,464],[-1,446],[7,426],[14,408],[18,396],[27,386],[39,382],[51,380],[62,383]],[9,10.5,10.5,10,8.5,6.5,5.5,5,4.5],1000,true,
    {nameAt:(X,Y)=>X>23&&Y<395?'Left pulmonary artery':'Pulmonary trunk'});
  const aoT=add('Aorta',ST([[32,448],[19,436],[8,414],[3,382],[9,356],[22,349],[32,360],[33,378]],[8.5,9.5,11,11.5,11.5,11.5,11.5,11],4,true),1.8,vessel,{w:1800,art:true});
  const svc=V('Superior vena cava',[[-19.5,318],[-19.5,360],[-20,395],[-21,416]],6.2,600,false);
  const rpa=V('Right pulmonary artery',[[18,397],[2,398],[-14,399],[-28,400],[-37,402],[-47,406]],[6.5,6,5.5,5.5,5,4.5],800,true);
  const lpv=V('Pulmonary vein',[[72,413],[60,417],[47,422]],[3.5,4,4.5],400,false);
  const cLV=add('Left ventricle',EL(46,478,20,37,-0.4,2,true),0.31,chamber,{pk:true}),cRV=add('Right ventricle',EL(-14,484,16,31,0.15,2,true),0.31,chamber,{pk:true});   // (pk: Purkinje fibres under the endocardium)
  const cRA=add('Right atrium',EL(-22,426,12,15,0,2),0.05,chamber),cLA=add('Left atrium',EL(39.5,423,11.5,10,0,2),0.05,chamber);
  const avR=NEW(add('Right ventricle',ST([[-21,437],[-16.5,456]],6,2),0.05,chamber)),avL=NEW(add('Left ventricle',ST([[43,431],[44,452]],5.5,2),0.05,chamber));   // the atrioventricular orifices
  avR.join=[cRA.sh,cRV.sh];avL.join=[cLA.sh,cLV.sh];cRA.join=[avR.sh];cRV.join=[avR.sh];cLA.join=[avL.sh];cLV.join=[avL.sh];
  pt.join=[cRV.sh,rpa.sh,avR.sh];rpa.join=[pt.sh];aoT.join=[cLV.sh,avL.sh];svc.join=[cRA.sh];lpv.join=[cLA.sh];
  // The coronary vessels, cut across where they run round the heart in the grooves between atria and ventricles, in fat: on the right the right
  // coronary artery with the small cardiac vein, on the left the circumflex artery with the great cardiac vein.
  NEW(add('Right coronary artery',EL(-34.66,446.56,1.55,1.4,0.3,2,true),0.38,vessel,{w:380,art:true,xs:true}));NEW(add('Small cardiac vein',EL(-35.93,449.96,0.85,1,0.2,2,true),0.15,vessel,{w:150,art:false,xs:true}));
  NEW(add('Circumflex artery',EL(69.3,441,1.45,1.6,-0.3,2,true),0.38,vessel,{w:380,art:true,xs:true}));NEW(add('Great cardiac vein',EL(71.05,444.85,1.5,1.75,0.4,2,true),0.18,vessel,{w:180,art:false,xs:true}));
  add('Heart',SP([[-6,392],[18,388],[42,398],[62,420],[77,455],[84,492],[80,520],[63,533],[30,537],[-5,534],[-29,521],[-39,492],[-38,452],[-30,416]],4),0,heart,{grv:[[-37.6,447.75,4800,5],[72.5,441.9,4800,5.5]]});
  V('Pulmonary vein',[[-52,424],[-42,425],[-30,427]],[3.5,4,4.5],400,false);   // the right pulmonary veins reach the left atrium behind the right atrium
  // hilar lymph nodes, with carbon in their sinuses
  const hilar=(x,y,px,d,o)=>{lymphNode(x,y,px,d,o);const md=gLab==='Medullary sinus'||gLab==='Medullary cord';if(md||gLab==='Paracortex'){
    const k=sstep(md?0.47:0.6,md?0.58:0.69,0.6*vnoise((x+30*sin(y/140))/90,(y+30*sin(x/155+1))/90,621)+0.4*vnoise((x+y)/127,(x-y)/127,623));if(k>0)oK+=k*2.4*sstep(0.42,0.62,vnoise(x/3.4,y/3.4,622))}};   // (the patches of carbon are bent out of the squareness of the noise they are cut from)
  NEW(add('Hilar lymph node',EL(-46.5,393,2.6,3.2,0.2,2),0,hilar));NEW(add('Hilar lymph node',EL(55.5,392.5,2.6,3.2,-0.2,2),0,hilar));

  // ---- lungs, diaphragm ----
  // Fissures as they lie a little in front of the hila: on the right the horizontal fissure runs out from the hilum and the oblique fissure runs
  // down and medially from where it ends, with the middle lobe between them; on the left the oblique fissure alone.
  const FIS=pts=>mkCurve(crSpline(pts,false,0.5),1.5,0.25);
  add('Left lung',SP([[44,312],[72,314],[106,330],[131,364],[139,430],[138,500],[135,558],[112,551],[97,544],[93,515],[89,470],[76,428],[56,402],[49,380],[48,345]],2),0,lung,
    {fis:[FIS([[145,414],[136,440],[124,492],[108,538],[102,556]])]});
  add('Right lung',SP([[-45,312],[-72,314],[-106,330],[-131,364],[-139,430],[-138,500],[-135,558],[-110,550],[-70,541],[-44,537],[-43,500],[-44,455],[-39,418],[-34,396],[-30,370],[-29,338]],2),0,lung,
    {fis:[FIS([[-57,411],[-80,410],[-112,408],[-145,407]]),FIS([[-145,411],[-128,438],[-98,490],[-68,530],[-54,548]])]});
  add('Diaphragm',ST([[-137,566],[-100,556],[-55,547],[0,543.5],[40,545],[90,553],[137,566]],2,2),0,(x,y,px)=>{muscle(x,y,px,1,0)});

  // ---- skeleton ----
  const B=(name,sh,ct,red)=>add(name,sh,0,(x,y,px,d)=>{bone(x,y,px,-d,ct,red,1,sh)});
  // A long bone, from y0 to y1: in the shaft a thick shell of compact bone round a marrow cavity; towards each end the shell thins and the cavity fills with spongy bone.
  const BL=(name,sh,ct,red,y0,y1)=>add(name,sh,0,(x,y,px,d)=>{const u=(y/1000-y0)/(y1-y0),m=sstep(0.1,0.3,u)*sstep(0.9,0.7,u);bone(x,y,px,-d,mix(mn(ct,1),ct,m),red,1-0.92*m,sh)});
  const ribY=[332,358,384,410,436,462,488,514,540,566],ribX=[116,137,143,146,147,147,146.5,145.5,144,143];
  both(s=>{for(let i=0;i<10;i++)B('Rib',EL(s*ribX[i],ribY[i],4.3,7.5,0,2),0.9,0.85)});
  both(s=>B('Clavicle',ST(sgn([[30,297],[88,301],[150,312]],s),5.2,3),1.3,0.8));
  both(s=>BL('Humerus',mkShape(strokeP(sgn([[196,336],[200,356],[206,440],[213,540],[221,598]],s),[20,15,10.5,10.5,19],0,true),7),3.4,0.25,316,617));
  both(s=>BL('Radius',ST(sgn([[240,622],[256,720],[268,790]],s),[7,6,8],4),2,0,615,798));
  both(s=>BL('Ulna',ST(sgn([[218,618],[234,720],[247,792]],s),[8,6,5.5],4),2,0,610,798));
  both(s=>B('Carpal bones',EL(s*262,813,16,10,0,3),0.7,0));
  both(s=>{for(let i=0;i<4;i++)B('Metacarpal and phalanges',ST(sgn([[250+i*8.5,829],[248.5+i*10.5,890],[247+i*12,944]],s),3.6,3),1,0)});
  both(s=>B('Ilium',ST(sgn([[146,812],[132,848],[110,876]],s),[5,7,10],4),1.5,0.85));
  // The knee, cut through both condyles of the femur. The shaft of each bone is the stroke it always was. Its end at the knee is an outline of its
  // own (the two condyles with the notch between them; the plateau of the tibia with its eminence), and shaft and end are drawn as one bone: depth
  // is reckoned inside the two together, so no line shows where they overlap. Round and between them, the joint (see kneeJoint).
  both(s=>{
    const fm=mkShape(strokeP(sgn([[96,896],[110,904],[128,920],[128,952],[120,1050],[108,1160],[101,1215],[100,1232]],s),[21,13,15,15,13.5,14.5,26,33],0,true),8);
    const fc=SP(sgn([[79,1203],[73,1219],[68,1231],[65.8,1240],[66.2,1249],[66.9,1255.5],[69.5,1259.6],[74.5,1262.4],[81,1263.6],[87.5,1262.5],[91.8,1260],[94,1255.8],[95.3,1252],[97.2,1249.8],[99.5,1249],
      [101.8,1249.8],[103.7,1252],[105,1255.8],[107.2,1260],[111.5,1262.4],[118,1263.5],[124.5,1262.4],[129.5,1259.6],[132.1,1255.5],[132.9,1249],[133.4,1240],[132,1231],[128,1219],[122,1203],[110,1197],[99.5,1195],[89,1197]],s),8);
    const tb=mkShape(strokeP(sgn([[96,1298],[97.5,1378],[98,1458],[95,1540],[92,1622]],s),[29,17,13,13,17],0,true),7);   // (control points evenly spaced: a short last span made the outline fold on itself)
    const tp=SP(sgn([[65.6,1269.1],[72,1268.2],[80,1268.5],[88,1268.2],[92.6,1267.4],[94.8,1264.6],[96.4,1263.2],[98,1264.2],[99.4,1265.2],[100.8,1264.4],[102.3,1263.6],[104,1265],
      [106.2,1268.2],[111,1269],[118.5,1268.65],[126,1269],[132.2,1269.8],[133.6,1272.5],[132.8,1280],[130,1288],[127,1296],[125.6,1306],[124,1318],[112,1324],[97,1326],[82,1324],[70,1318],[67.6,1306],[66.4,1296],[65.2,1286],[64.6,1276],[64.8,1272]],s),8);
    const K={s,fm,fc,tb,tp};
    // inside the femur (mm): the shaft above the level where its end takes over, or the end; and the same for the tibia
    K.dF=(X,Y)=>mx(mn(-sdf(fm,X,Y),1238-Y),-sdf(fc,X,Y));K.dT=(X,Y)=>mx(mn(-sdf(tb,X,Y),Y-1293),-sdf(tp,X,Y));
    const kb=(sh,ct,red,y0,y1,fem)=>(x,y,px,d)=>{const X=x/1000,Y=y/1000;let dep=-d,cw=0,np=0;
      if(fem?Y>1190:Y<1332){dep=fem?K.dF(X,Y):K.dT(X,Y);if(dep<=0)return false;   // (away from the knee the bone is its shaft alone)
        if(dep<1.2){cw=kneeCart(K,X,Y,fem);np=fem?sstep(1241,1245,Y):sstep(1274,1270,Y)}}   // (cw: under articular cartilage; np: within the joint. Neither surface has a periosteum)
      const u=(Y-y0)/(y1-y0),m=sstep(0.1,0.3,u)*sstep(0.9,0.7,u);
      bone(x,y,px,dep+0.07*mx(cw,np),mix(mn(ct,1),ct,m),red,1-0.92*m,dep===-d?sh:null);if(cw>0.5&&gLab==='Cortical bone')gLab='Subchondral bone'};
    add('Femur',fm,0,kb(fm,5,0.3,875,1265,true));NEW(add('Femur',fc,0,kb(fc,5,0.3,875,1265,true)));
    add('Tibia',tb,0,kb(tb,4.5,0.1,1269,1639,false));NEW(add('Tibia',tp,0,kb(tp,4.5,0.1,1269,1639,false)));
    BL('Fibula',ST(sgn([[131,1304],[124,1450],[113,1612]],s),[6,5.5,7],4),2,0,1298,1619);   // (after the tibia as it always was, and before the joint, whose lateral ligament ends on its head)
    seedOff--;   // (the lens of cartilage that stood for the joint is gone)
    NEW(add('Knee joint',SP(sgn([[60,1234],[99.5,1232],[139,1234],[141.5,1263],[139,1302],[104,1305],[76,1318],[60,1316],[57.5,1272]],s),3),0,kneeJoint,{K}))});
  both(s=>B('Tarsal bones',EL(s*94,1672,22,26,0,3),1,0));

  // ---- abdomen ----
  // The pancreas and duodenum lie in front of the kidneys and adrenals: the head of the pancreas in the curve of the duodenum, its tail towards the spleen.
  const pan=add('Pancreas',mkShape(strokeP([[-25.5,705],[-6,701],[22,699],[50,695],[76,690]],[13,11.5,10,9,8,5.5],0,true),2),0,pancreas);   // (the head is one rounded end: a short hooked first span made the outline fold into a slit)
  const duo=NEW(tubeOrg('Duodenum',ST([[35,667],[12,672],[-16,676],[-38,681],[-45,696],[-44,716],[-36,729],[-10,732],[10,729],[22,718],[25,711]],4.5,4,true),'gi',
    {seed:941,muc:mucSmall,tm:300,tsm:900,vil:680,fA:1500,fP:6500,cut:30,mH:0.175,mE:0.41,sub:brunner,axial:true}));
  {const b=bulge(duo.sh,5.5,-40.8,710.3,2.8,[4,6.5]);duo.pap=duo.sh;duo.papB=[-49000,700000,-32000,721000];duo.sh=b.sh;duo.sK=b.sK;duo.ext+=2.8}   // the major duodenal papilla, on the medial wall of the second part (the ampulla opens at its tip: below)
  // Brunner glands fill the submucosa of the first and second parts, thin out along the third and are gone by the fourth.
  {const dC=mkCurve(crSpline([[35,667],[12,672],[-16,676],[-38,681],[-45,696],[-44,716],[-36,729],[-10,732],[10,729],[22,718],[25,711]],false,0.5),10,0.25),at=(X,Y)=>{curveAt(dC,X,Y);return cvS},l0=at(-41,724),l1=at(8,730.5);
   duo.sub=(x,y,px)=>brunner(x,y,px,0,0,(u,v)=>curveAt(dC,u/1000,v/1000)===false?1:1-sstep(l0,l1,cvS))}
  // The fourth part of the duodenum rises to the duodenojejunal flexure, below the body of the pancreas, and turns sharply forward and down as the
  // jejunum, which leaves the plane of section. Its wall has no Brunner glands; its circular folds stand taller and closer.
  const jP=[[24.2,714.5],[26,709.8],[30,708.6],[35,712],[38.6,719],[40.2,727.5],[40,735]],jM={muc:mucSmall,tm:300,tsm:400,tmp:700,tad:150,vil:680,fA:1700,cut:30,mH:0.175,mE:0.41};
  const jej=NEW(tubeOrg('Jejunum',ST(jP,[4.5,4.5,4.4,4.3,4.1,3.6,2.8],6,true),'gi',Object.assign({seed:956,fP:5200,axial:true},jM,tipF('Jejunum',jP,jM))));
  obSet(jej,jP,4.5,0.6,14,22);
  // the right kidney sits lower than the left, under the liver; each adrenal caps the upper pole of its kidney
  // In this plane an adrenal is a thin plate bent on itself: the right an inverted V, the left a crescent over the pole of its kidney. Its limbs are 4 to 6 mm
  // thick, of which the cortex takes about 1.8 mm on each face, so that the medulla is a narrow core, widest in the body of the gland.
  S.adR=mkShape(crSpline([[-65.5,693.5],[-62,686.5],[-57,679.5],[-52.3,683.5],[-50.6,687.6],[-52.3,690.4],[-54.2,687.3],[-56.7,685.7],[-59.6,690],[-62.6,695.2]],true,0.3),3,0,true);
  S.adL=mkShape(crSpline([[66,690.5],[69,683.5],[75.5,678.5],[84,677],[90.5,681.5],[89,684.5],[84,681.8],[77.5,683],[72.5,687],[69.5,692]],true,0.3),3,0,true);
  add('Adrenal gland',S.adR,0,adrenal);add('Adrenal gland',S.adL,0,adrenal);
  const K=[[0,-55],[15,-47],[25,-27],[23,-12],[18,0],[23,12],[25,27],[15,47],[0,55],[-16,48],[-27,27],[-30,0],[-27,-27],[-16,-48]];
  const kid=(cx,cy,rot,fl)=>{const sh=mkShape(crSpline(xform(K,cx,cy,rot,fl),true,1.2),13),c=xform([[11,0]],cx,cy,rot,fl)[0];
    // nine pyramids around the sinus, of somewhat unequal width, the first pointing straight away from the hilum
    const pn=9,p0=atan2(cy-c[1],cx-c[0]),pc=[],ps=[],pj=[];for(let k=0;k<pn;k++){pc.push(cos(p0+k*TAU/pn));ps.push(sin(p0+k*TAU/pn));pj.push((h2(k,fl?1:0,128)-0.5)*0.34)}
    return add('Kidney',sh,0,kidney,{cx,cy,sx:c[0],sy:c[1],pn,p0,pc,ps,pj,sin:mkShape(ellP(c[0],c[1],9,19,rot),5),pel:mkShape(ellP(c[0],c[1],6,16,rot),2)})};
  const kR=kid(-79,752,-0.12,false),kL=kid(80,740,0.12,true);
  add('Spleen',SP([[124,588],[134,594],[140,620],[137,650],[128,668],[120,661],[123,638],[122,608]],2),0,spleen);
  S.stomach=SP([[54,573],[82,569],[105,582],[113,610],[105,642],[85,665],[56,676],[31,673],[27,662],[41,654],[57,647],[69,632],[73,612],[65,596],[51,589],[45.7,577.3],[36.7,565.05],[27.7,552.8],[28.4,550],[31.3,550.2],[40.3,562.45],[49.3,574.7]],6,true);
  duo.join=[S.stomach];   // the pylorus opens into the duodenum
  tubeOrg('Stomach',S.stomach,'gi',{join:[duo.sh],muc:mucStomach,tm:1000,tsm:900,tmp:2600,tad:300,fA:2200,fP:9000,cut:40,mH:0.21,mE:0.54,
    alt:(X,Y)=>sstep(1,3,(X-47.5)*-0.592+(Y-576)*-0.806),altMuc:mucEso,altName:'Esophagus'});
  const loops=[[-36,772,10,9,0],[-6,766,11,9,0.5],[24,774,10,10,0],                    // (placed to leave the ureters a clear run down to the bladder)
    [-66,864,9.5,9,0],[-72,800,15,9,-0.25],[-30,802,10.5,9.5,0],[30,804,11,9,0.3],[60,826,10,9.5,0],[92,836,10,9,0],
    [-80,838,10,9,0],[-57,836,11,9.5,0.4],[-16,830,10,9,0],[16,834,11,9,0],[-44,862,10,8.5,0]];
  // pelvic organs that depend on sex (0 female, 1 male); four bowel loops give way to the uterus and adnexa
  tubeOrg('Uterus',mkShape(crSpline([[-8.5,829],[0,828],[8.5,829],[2,840],[0.9,848],[-0.9,848],[-2,840]],true,0.4),15.5,0.25,true),'gi',{muc:mucEndo,tm:3600,tsm:0,tmp:10500,tad:300,cut:30,mH:0.2,mE:0.23,lace:'Myometrium',sex:0});
  both(s=>tubeOrg('Fallopian tube',ST(sgn([[20,821],[31,818],[40,826],[42,836]],s),1.1,3.5,true),'gi',{muc:mucTubal,tm:260,tsm:0,tmp:650,tad:200,vil:1050,cov:mfCovT,cut:25,mH:0.14,mE:0.32,axial:true,sex:0}));
  add('Ovary',EL(-40,846,9.5,6.5,0.2,2),0,ovary,{cx:-40,cy:846,sg:-1,sex:0});add('Ovary',EL(42,844,9.5,6.5,-0.2,2),0,ovary,{cx:42,cy:844,sg:1,sex:0});
  add('Prostate',EL(0,906.5,17,10.5,0,2),0,prostate,{cx:0,cy:906.5,sex:1});
  S.scrot=mkShape(crSpline(mirrorHalf([[0,920],[9,921.5],[19,935],[24,956],[21,976],[11,986.5],[0,988.5]]),true,1),6,0.5,true);
  both(s=>add('Testis',EL(s*11.5,958,9.3,15.5,s*-0.1,2),0,testis,{sex:1,app:1}));
  both(s=>add('Epididymis',EL(s*12,938.5,5.6,3.2,0,2),0,epididymis,{sex:1,app:1}));
  const maleOnly=l=>(l[0]===-16&&l[1]===830)||(l[0]===16&&l[1]===834)||(l[0]===-57&&l[1]===836)||(l[0]===-44&&l[1]===862);
  for(const l of loops){const p={muc:mucSmall,tm:300,vil:680,fA:1700,fP:6500,cut:30,mH:0.175,mE:0.41};if(maleOnly(l))p.sex=1;tubeOrg('Small intestine',EL(l[0],l[1],l[2],l[3],l[4],3.5,true),'gi',p)}
  const colon={muc:mucColon,tm:520,tsm:500,tmp:1300,tad:250,fA:2400,fP:14000,cut:26,mH:0.155,mE:0.33,axial:true};
  // The ascending colon ends below in the caecum, from whose inner side the appendix hangs: a narrow tube with a wall full of lymphoid follicles.
  const follSub=(x,y,px)=>{voroB(x,y,820,0.7,611);const r=vF,Lx=vDx,Ly=vDy,inr=cellInr(vI,vJ,820,0.7,611);tubeDepth(tbO,x-Lx,y-Ly,tbFA);   // lymphoid follicles in a submucosa: each as large as its own centre's place there allows
    const R=mn(mn(inr-30,tdGm-tbTm-12),tbEnd-tdG-12),Rn=R*0.8;if(R<110||tdJ<3000)return false;   // (none where the wall is merging with another tube's)
    const f=Rn*lyO(x,y)-r;if(f<-60)return false;
    lwTon=false;lwRp=45;lymphWall(x,y,px,f,R>170?Rn*0.45:1e9,Rn,Lx,Ly,f+40);return true};   // (drawn cell by cell, as in a lymph node: see lymphWall)
  const apx=NEW(tubeOrg('Appendix',ST([[-116,826],[-106,834],[-97,846],[-94.5,860]],0.9,7.5,true),'gi',
    {muc:mucColon,tm:420,tsm:950,tmp:550,tad:160,fA:0,cut:26,mH:0.16,mE:0.34,axial:true,seed:947,
     sub:follSub}));
  // The ileum opens into the medial wall where the caecum becomes the ascending colon; its wall carries Peyer's patches.
  const ile=NEW(tubeOrg('Ileum',ST([[-91,814],[-100,809],[-108,805],[-114.5,803.5]],3.2,7.5,true),'gi',
    {muc:mucSmall,tm:300,vil:680,tsm:750,tmp:600,tad:160,fA:450,fP:3000,cut:30,mH:0.175,mE:0.41,axial:true,seed:950,sub:follSub}));
  const asc=tubeOrg('Ascending colon',ST([[-124,716],[-125,760],[-123,800],[-122,823]],[10,10,10.3,11.5],4.5,true,true),'gi',Object.assign({join:[apx.sh,ile.sh]},colon));
  apx.join=[asc.sh];ile.join=[asc.sh];apx.mrg=[asc];ile.mrg=[asc];asc.mrg=[apx,ile];apx.ext=ile.ext=asc.ext=asc.ext+0.45;   // (their walls are drawn as one: see `mrg` in the tube)
  {const f=asc.fn;asc.fn=(x,y,px,d,o)=>{const r=f(x,y,px,d,o);if(y>803000&&gOrg===o.name)gOrg='Caecum';return r}}   // below the ileocaecal level it is the caecum
  // Under the liver the ascending colon turns in, as the hepatic flexure, and under the spleen the descending colon does the same, as the splenic
  // flexure: from each the transverse colon runs forward, out of this plane, to hang in front of the stomach, duodenum and pancreas. Cut more and
  // more obliquely as it leaves, the lumen of each narrows to its end. Below, the descending colon runs on as the sigmoid colon, down and in across
  // the pelvic brim towards the midline, where, beside the bladder, it passes back out of the plane to become the rectum, which lies behind
  // this plane (as the vagina or the prostate lie between it and the bladder): it is cut in the sagittal section. Each of these four ends leaves the
  // plane as a real tube does, the wall cut more and more obliquely to the end of the lumen and beyond it (see obSet).
  const fB=[-141,686,-93,736],hP=[[-124,716],[-123.93,713.08],[-123.66,710.17],[-122.85,707.36],[-121.48,704.79],[-119.6,702.56],[-117.3,700.76],[-114.67,699.48],[-111.84,698.77],[-108.93,698.6],[-106,698.6]],
    hfl=NEW(tubeOrg('Hepatic flexure',mkShape(strokeP(hP,radS([10,10,9.88,9.49,9.01,8.32,7.62,6.68,5.76,4.85,4]),0.3,true),9,0,true),'gi',Object.assign({},colon,{seed:957},tipF('Hepatic flexure',hP,colon))));
  obSet(hfl,hP,10,0.45,8,16,1.5);
  asc.join.push({sh:hfl.sh,bx:fB});hfl.join=[asc.sh];{const e=[-124,716,0.0227,-0.9997];asc.mrg.push(me(hfl,fB,e));hfl.mrg=[me(asc,fB,e)]}hfl.mrgR=0;
  const dsc=tubeOrg('Descending colon',ST([[126,690],[127,760],[125,815]],9.5,4.5,true,true),'gi',colon);
  const sB=[95,654,143,710],sP=[[126,690],[125.89,686.87],[125.31,683.79],[124.05,680.93],[122.16,678.43],[119.75,676.44],[116.95,675.05],[113.9,674.34],[110.77,674.2],[107.64,674.2],[104.5,674.2]],
    sfl=NEW(tubeOrg('Splenic flexure',mkShape(strokeP(sP,radS([9.5,9.41,8.86,8.17,7.37,6.55,5.73,5.11,4.53,3.96,3.4]),0.3,true),9,0,true),'gi',Object.assign({},colon,{seed:958},tipF('Splenic flexure',sP,colon))));
  const gB=[106,796,143,844],gP=[[125,815],[124.75,822],[121.5,832],[114,846],[100,857],[84,863],[68,866.5],[54,869.5],[42,874]],sig=tubeOrg('Sigmoid colon',ST(gP,[9.5,9.5,9.2,8.7,8.3,8,7.6,6.3,4.4],9,true,true),'gi',Object.assign({},colon,tipF('Sigmoid colon',gP,colon)));
  obSet(sfl,sP,9.5,0.45,8,16,1.5);
  obSet(sig,gP,8,0.5,70,90);   // (beside the bladder the sigmoid colon turns back, out of the plane, to the rectum behind it)
  dsc.join=[{sh:sfl.sh,bx:sB},{sh:sig.sh,bx:gB}];sfl.join=[dsc.sh];sig.join=[dsc.sh];{const e=[126,690,-0.0143,-0.9999],f=[125,815,-0.0363,0.9993];dsc.mrg=[me(sfl,sB,e),me(sig,gB,f)];sfl.mrg=[me(dsc,sB,e)];sig.mrg=[me(dsc,gB,f)]}sfl.mrgR=sig.mrgR=dsc.mrgR=0;
  tubeOrg('Urinary bladder',EL(0,880,16,11,0,7,true),'uro',{muc:mucUro,tm:600,tsm:0,tmp:4200,tad:400,fA:1400,fP:5000,cut:20,mH:0.05,mE:0.48,sero:false,lace:'Detrusor muscle'});
  // ---- the liver and the biliary tree ----
  // The gallbladder lies in its bed on the under surface of the right lobe: its fundus shows below the lower border of the liver, its body runs up
  // and in, and its neck turns towards the porta hepatis. Only its free surface has a serosa; where it lies in the liver its outer coat is adventitia.
  S.liver=SP([[-134,574],[-100,561],[-52,552],[-6,553],[14,560],[24,571],[18,587],[5,606],[-30,629],[-70,661],[-105,691],[-128,701],[-137,672],[-139,622]],2);
  const gb=tubeOrg('Gallbladder',mkShape(strokeP([[-81,674],[-74.5,660],[-67,648],[-60,640],[-53.5,634.5]],[10.5,10,8,5,2.6],0,true),3,0,true),'gi',
    {muc:mucGB,lum:bileLum,tm:230,tsm:0,tmp:450,tad:350,vil:820,cov:mfCovG,cut:25,mH:0.135,mE:0.322,mB:[0.109,0.305],lace:'Muscularis propria',bed:S.liver});   // (mB: the band under the folds is mostly lamina propria, paler than the folds; measured)
  // The right and left hepatic ducts leave the liver at the porta hepatis and join as the common hepatic duct. The cystic duct, from the neck of
  // the gallbladder, joins it to make the common bile duct, which runs down behind the first part of the duodenum and through the head of the
  // pancreas. There the pancreatic duct, which runs the length of the gland, comes to it, and the two pass together obliquely through the wall of
  // the second part of the duodenum, narrowing, as the hepatopancreatic ampulla, to open at the tip of the major duodenal papilla.
  const bw=(k,g)=>(x,y,px,gg,t,o,t0)=>ductWall(x,y,px,gg,t,o,t0,k,g);
  const prof=(C,f)=>{const c=crSpline(C,false,1.2),n=c.length/2,l=[0];for(let i=1;i<n;i++)l.push(l[i-1]+hyp(c[i*2]-c[i*2-2],c[i*2+1]-c[i*2-1]));return l.map(v=>f(v,l[n-1]))};   // (a radius for each point of the stroke, from distance along it and its length)
  const BD={lum:bileLum,muc:mucBile,tm:110,tsm:0,tmp:430,tad:260,cut:25,mH:0.145,mE:0.337,sero:false,axial:true};   // (mH, mE: the lining and its lamina propria from far off, measured)
  const rRH=Object.assign({name:'Right hepatic duct',wf:bw(0.06,0.74)},BD),rCH=Object.assign({},rRH,{name:'Common hepatic duct'}),
    rCB=Object.assign({},BD,{name:'Common bile duct',tmp:480,wf:bw(0.14,0.72)}),rCP=Object.assign({},rCB,{name:'Common bile duct · in the pancreas',wf:bw(0.2,0.75)}),
    rAm=Object.assign({},BD,{name:'Hepatopancreatic ampulla',tmp:650,lace:'Sphincter of Oddi'});
  const bdC=[[-44,621],[-39,625.5],[-34,630.5],[-33,642],[-33.5,656],[-33,670],[-32,686],[-31,697],[-33.5,702],[-37,704],[-39.3,705.4],[-40.3,706.8],[-40.9,708.2],[-41.7,709.4],[-42.8,710.2],[-43.8,710.6]],
    bdV=mkCurve(crSpline(bdC,false,0.5),5,0.25),bdAt=(X,Y)=>{curveAt(bdV,X,Y);return cvS},lAm=bdAt(-38.8,705);
  const cbd=NEW(tubeOrg('Common bile duct',ST(bdC,prof(bdC,(l,L)=>l<12?1.45+0.04*l:l<lAm-4?mn(1.9,1.9+0.002*(l-12)):l<lAm?mix(1.9,1.1,sstep(lAm-4,lAm,l)):mix(1.1,0.35,sstep(lAm,L,l))),4.5,true),'gi',Object.assign({},BD,
    {arcs:[{l0:0,r:rRH},{l0:bdAt(-34,630.5),r:rCH},{l0:bdAt(-33.4,662.5),r:rCB},{l0:bdAt(-31.5,694),r:rCP},{l0:lAm,r:rAm}],cv:bdV,blend:2,ext:1.05,seed:951})));
  const lhd=NEW(tubeOrg('Left hepatic duct',ST([[-21,619],[-26,623.5],[-30.5,627.5],[-34.5,630.5]],1.45,3,true),'gi',Object.assign({},BD,{wf:bw(0.06,0.74),seed:952})));
  const cyd=NEW(tubeOrg('Cystic duct',ST([[-54.5,635],[-50,635],[-46,638],[-43,644],[-41,651.5],[-38.5,658],[-35,662]],1.15,3,true),'gi',
    Object.assign({},BD,{tmp:320,fA:720,fP:2300,fK:7,wf:bw(0.12,1),subName:'Lamina propria',seed:953})));
  const pdC=[[74,694],[50,696.6],[22,699.5],[-4,701.5],[-18,703.5],[-27,707.5],[-32,708.2],[-35.5,707.2],[-38.4,705.6]];
  const pdu=NEW(tubeOrg('Pancreatic duct',ST(pdC,prof(pdC,(l,L)=>mn(0.5+0.004*l,0.85)-0.2*sstep(L-5,L,l)),3,true),'gi',Object.assign({},BD,{tm:90,tmp:300,tad:150,wf:bw(0.03,1),seed:954,lum:(x,y,px,g)=>bileLum(x,y,px,mx(g,sdf(cbd.sh,x/1000,y/1000)*1000-600))})));   // (pancreatic juice leaves nothing in the lumen: what bile there is comes from the bile duct, and fades out half a millimetre into this one)
  const amB=[-46,702,-37,716];   // (where the ampulla passes through the wall of the duodenum: there, and only there, the two lumens join)
  gb.join=[cyd.sh];cyd.join=[gb.sh,cbd.sh];lhd.join=[cbd.sh];pdu.join=[cbd.sh];cbd.join=[lhd.sh,cyd.sh,pdu.sh];duo.join=[S.stomach,{sh:cbd.sh,bx:amB},{sh:jej.sh,bx:[14,700,36,724]}];jej.join=[duo.sh];
  gb.mrg=[cyd];cyd.mrg=[gb,cbd];lhd.mrg=[cbd];pdu.mrg=[Object.assign(Object.create(cbd),{yl:1})];cbd.mrg=[lhd,cyd,pdu,Object.assign(mb(duo,amB,false,120),{fill:1.05})];duo.mrg=[Object.assign(mb(cbd,amB,true,120),{ext:1.05,j0:700,j1:2200,mt:1200}),mb(jej,[14,700,36,724],false)];jej.mrg=[mb(duo,[14,700,36,724],false)];jej.mrgW=1;jej.ext=mx(jej.ext,2.45);   // (by the flexure the jejunum takes on the thicker wall of the duodenum: drawn as far as that goes)
  
  for(const o of [cyd,lhd,pdu])o.mrgW=1;cbd.mrgW=0;duo.mrgW=0;
  for(const o of [cbd,lhd,cyd,pdu])o.ext=1.45;   // (where two ducts meet, a thin one takes on the wall of the common bile duct, and the rounded corner carries the outer layers further out: each duct is drawn as far as they go)
  cbd.cap={sh:duo.sh,e:2.05,k:1800,bx:[-40,664,-24,692]};   // (the common bile duct passes behind the first part of the duodenum)
  pan.under=[cbd];cbd.uR=0.86;   // (the pancreas gives way to the common bile duct as far as its wall reaches there)
  ORG.splice(ORG.indexOf(pdu),1);ORG.splice(ORG.indexOf(pan),0,pdu);   // the pancreatic duct runs only in the pancreas: drawn just before it, so that nothing the pancreas covers shows round it
  // The portal vein forms behind the neck of the pancreas and runs up and to the right, behind the first part of the duodenum and then in the free
  // edge of the lesser omentum, behind the bile duct and the hepatic artery, to the porta hepatis. There it divides into right and left branches,
  // which run into the liver with the ducts. The common hepatic artery leaves the coeliac trunk in front of the aorta and runs to the right above the
  // pancreas; the hepatic artery proper goes up to the porta on the left of the bile duct, in front of the portal vein, and divides there too.
  // Ducts lie in front of arteries, arteries in front of the portal vein, and all of them in front of the inferior vena cava: each keeps a whole
  // wall where it passes behind another, its lumen closing there round a curve (lum, below).
  const haN=(X,Y)=>X>3?'Coeliac trunk':Y>683?'Common hepatic artery':'Hepatic artery proper';
  const cs=(name,pts,R,w,art)=>({name,sh:mkShape(strokeP(pts,R),art?3.6:5,art?0.25:0.4),w,art});   // (a course: an outline that is not itself drawn, measured only as far as what lies behind it needs: its wall, the other's, and the fillet between its branches)
  const haP=cs('Hepatic artery',[[8,690],[1,688.5],[-6,687],[-11,684],[-14.6,676],[-16.7,665],[-18.6,653],[-20,642],[-20.9,633],[-21,627]],[3,2.1,2,1.9,1.85,1.8,1.75,1.7,1.65,1.6],550,true),
    haR=cs('Right hepatic artery',[[-21,627],[-25.5,622.6],[-31,619],[-37,615.6],[-44,612.2],[-52,609.8]],[1.5,1.45,1.4,1.35,1.25,1.1],450,true),
    haL=cs('Left hepatic artery',[[-21,627],[-17,622.2],[-12,617.3],[-6,612.7],[0.5,609]],[1.45,1.4,1.35,1.25,1],450,true);
  const pvT=cs('Portal vein',[[-4,705],[-9,696],[-14,686],[-18.5,675],[-22,663],[-24.5,651],[-26.2,640],[-27.3,631.5]],[5.6,5.8,6,6.1,6.1,6,5.9,5.6],600,false),
    pvR=cs('Right portal vein',[[-27.3,631.5],[-31,626],[-37,620.4],[-44.5,616],[-53,613.4],[-62,612.5]],[4.5,4.4,4.2,3.9,3.4,2.7],400,false),
    pvL=cs('Left portal vein',[[-27.3,631.5],[-23.5,624.5],[-17.5,617],[-10.5,610.3],[-2.5,604.5]],[3.9,3.8,3.6,3.2,2.5],400,false);
  // Each of these is drawn from its lumen as it shows (lum, and shown): the outlines above only say where the vessel runs. Trunk and branches are
  // one lumen and one wall, which eases from the trunk's to the branches' beyond the fork (o.tr in the vessel); where the vessel passes behind a
  // duct, an artery, the duodenum or the pancreas its lumen closes round a curve, with a whole wall (r: the rounding, mm, less in the narrow
  // branches than in the trunk).
  const cv=(o,w,bx)=>({P:[o.sh],w,bx}),dB=[-34,655,0,698],dC=[-50,600,0,700];   // (cv: something in front, and how far its outer surface stands from its outline, um)
  const dct=[cv(cbd,800,dC),cv(lhd,800,dC),cv(cyd,700,dC)],
    haT=lum([haP,haR,haL],1.2,dct.concat([cv(duo,2050,dB),cv(pan,0)]),(X,Y)=>mn(mix(0.95,1.55,sstep(627,637,Y)),mix(1.55,0.9,sstep(-6,-1,X))),0.2,0.2,   // (less again along the upper border of the pancreas, which hides the lower half of the artery)
      {tr:[-21,627,2.6,2500,450,0],nameAt:(X,Y)=>Y<627?X<-21?'Right hepatic artery':'Left hepatic artery':haN(X,Y)}),
    pvS=lum([pvT,pvR,pvL],2.4,dct.concat([haT.cv,cv(duo,2050,dB),cv(pan,0)]),(X,Y)=>mix(2.4,3,sstep(631,646,Y)),0.3,0.3,
      {tr:[-27.3,631.5,6.6,3000,400,0],nameAt:(X,Y)=>Y<631.5?X<-27.3?'Right portal vein':'Left portal vein':'Portal vein'});
  for(const o of haT.org.concat(pvS.org))ORG.push(NEW(o));
  // at the porta the hepatic ducts and vessels go into the liver wrapped in a sheath of connective tissue, which the hepatocytes end against
  add('Liver',S.liver,0,liver,{sheath:(x,y)=>{const X=x/1000,Y=y/1000;if(Y>637||Y<598||X<-68||X>4)return 1e9;
    const q=mn(mn(sdf(cbd.sh,X,Y),sdf(lhd.sh,X,Y))*1000-1500,mn(mn(sdf(pvR.sh,X,Y),sdf(pvL.sh,X,Y)),sdf(pvT.sh,X,Y))*1000-1100,mn(sdf(haR.sh,X,Y),sdf(haL.sh,X,Y))*1000-1000);
    return q-400*(vnoise(x/600,y/600,955)-0.5)}});
  // Ureters: from each renal pelvis down behind the bowel, over the iliac vessels, into the wall of the bladder.
  const uP={muc:mucUro,tm:380,tsm:0,tmp:900,tad:300,fA:330,fP:1500,cut:20,mH:0.05,mE:0.48,sero:false,axial:true,subName:'Lamina propria'};
  const urR=NEW(tubeOrg('Ureter',ST([[-66,763],[-60,774],[-54,792],[-46,815],[-35,838],[-25,858],[-15,871]],1.3,4,true),'uro',Object.assign({join:[kR.pel],seed:942},uP)));
  const urL=NEW(tubeOrg('Ureter',ST([[67,752],[61,763],[55,782],[47,808],[36,834],[25,858],[15,871]],1.3,4,true),'uro',Object.assign({join:[kL.pel],seed:943},uP)));
  // The great vessels and their branches. Arteries lie in front of veins, except that the renal veins lie in front of their arteries and the left
  // renal vein crosses in front of the aorta; the left common iliac vein passes behind the right common iliac artery; in the thigh the vein is
  // medial to the artery.
  const seg=(a,b,c)=>(X,Y)=>Y<850?a:Y<902?b:c;
  // The renal vessels. The left renal vein is long: from the hilum it arches up to run on under the lower edge of the duodenum where it crosses
  // in front of the aorta, so that no aorta shows between the two (the duodenum's edge climbs steeply over the aorta's right half, and the vein
  // with it), narrowed where it passes between the aorta and the superior mesenteric artery, and widens as it opens into the left side of the
  // vena cava. The left renal artery leaves the side of the aorta just below it and runs up and out behind its vein to the hilum. The right
  // renal artery leaves the other side of the aorta, crosses the narrow space between the aorta and the vena cava, and passes behind the vena
  // cava to its kidney, rising a little on the way; the right renal vein is short, and opens, widening, into the right side of the vena cava
  // below the artery. (Radii are spread evenly along each course: see radS.)
  const lrv=V('Renal vein',[[58,744],[50,745.3],[42,745.6],[36,742.8],[30,739],[25.6,736.3],[23.3,735.3],[21,735],[18.8,735.25],[17.2,735.85],[13,737.9],[8,739.6],[4,740.75],[1,742.5],[-2,744],[-8,744.6],[-12,745]],
    radS([3.6,3.75,3.85,3.95,4.1,4.2,4.2,4.0,3.7,3.45,3.35,3.6,3.4,3.75,4.25,4.35]),400,false,null,true);
  const lra=V('Renal artery',[[11,754.4],[17,754.2],[24,753],[32,750.4],[40,746.2],[47,741.7],[53,738.4],[59,736]],radS([2.6,2.6,2.6,2.55,2.5]),600,true,null,true);
  const iaN=seg('Common iliac artery','External iliac artery','Femoral artery'),ivN=seg('Common iliac vein','External iliac vein','Femoral vein');
  const iaE=(X,Y)=>sstep(862,822,Y);   // the common iliac artery is elastic like the aorta; by the external iliac the wall is muscular
  const iaL=V('Iliac artery',[[9,794],[27,821],[45,848],[55,876],[58,903],[57,960],[57,1040],[58,1108]],[5.8,5.2,4.6,4.2,4,3.8,3.4,2.6],800,true,{nameAt:iaN,elAt:iaE});
  const iaR=V('Iliac artery',[[6,794],[-13,820],[-36,845],[-52,874],[-58,903],[-57,960],[-57,1040],[-58,1108]],[5.8,5.2,4.6,4.2,4,3.8,3.4,2.6],800,true,{nameAt:iaN,elAt:iaE});
  const ao=add('Abdominal aorta',ST([[8,552],[9,650],[8,792]],8.5,3,true),1.5,vessel,{w:1500,art:true});
  const ivc=add('Inferior vena cava',ST([[-15,548],[-14,650],[-13,792]],9.5,2,true),0.6,vessel,{w:600,art:false});
  // At the renal vessels the aorta bends a little to the left and the vena cava to the right, which opens the space between them where the right
  // renal artery crosses it; the vena cava is fuller where the right renal vein opens into it.
  reshape(ao,(Y,s)=>s<0?0.6*bump(Y,752,16):0.6*bump(Y,758,18));
  reshape(ivc,(Y,s)=>s>0?-1.4*bump(Y,750,13):-1*bump(Y,757,15));
  const rrv=V('Renal vein',[[-14,758.4],[-20,758.2],[-26,757.7],[-33,756.8],[-40,756.2],[-47,755.9],[-53,755.9],[-57,756]],radS([4.6,4.45,4.15,3.95,4,3.85,3.6]),400,false,null,true);
  const rra=V('Renal artery',[[4,751.7],[-1,751.75],[-6,751.4],[-14,750.3],[-24,749.2],[-33,748.6],[-42,748.8],[-50,749.4],[-58,750]],radS([2.5,2.5,2.5,2.45,2.4]),600,true,null,true);
  const ivL=V('Iliac vein',[[-12,796],[6,813],[27,833],[41,857],[49,882],[50,904],[49,960],[49,1040],[53,1106]],[7,6.5,6,5.5,5,4.8,4.4,4,3],400,false,{nameAt:ivN});
  const ivR=V('Iliac vein',[[-15,796],[-30,829],[-44,856],[-51,882],[-50,904],[-49,960],[-49,1040],[-53,1106]],[7,6.5,6,5.5,5,4.8,4.4,3.8,3],400,false,{nameAt:ivN});
  // The iliac and femoral veins run beside their arteries and partly behind them: each keeps a wall of its own along its artery.
  ivL.over=iaL;ivR.over=iaR;
  // Valves of the femoral veins: a point of the lumen at each one's level (mm), and which way the heart lies. The lumen's axis and half-width there are measured.
  const vv=(o,L)=>{o.valves=L.map(([X,Y,dx,dy])=>{const l=hyp(dx,dy),ux=dx/l,uy=dy/l,A=o.over;let t0=1e9,t1=-1e9;
    for(let t=-9;t<=9;t+=0.01){const qx=X-uy*t,qy=Y+ux*t;if(sdf(o.sh,qx,qy)<0&&(!A||sdf(A.sh,qx,qy)*1000-A.w>o.w)){if(t<t0)t0=t;if(t>t1)t1=t}}
    const m=(t0+t1)/2;return [X-uy*m,Y+ux*m,ux,uy,(t1-t0)*500]})};
  vv(ivL,[[48.5,940,1,-56],[48.4,1010,0,-1],[50.6,1080,-4,-66]]);vv(ivR,[[-48.5,940,-1,-56],[-48.4,1010,0,-1],[-50.6,1080,4,-66]]);
  ao.join=[iaL.sh,iaR.sh];for(const a of [iaL,iaR])a.join=[ao.sh];
  ivc.join=[ivL.sh,ivR.sh];for(const v of [ivL,ivR])v.join=[ivc.sh];
  // Each renal vessel opens into the aorta or the vena cava through a rounded mouth, the two sharing one wall (o.vj in the vessel): the branch takes
  // on the parent's wall at its mouth and eases back to its own over the first few millimetres (bx: where, mm; K: the rounding, um; ml: the easing;
  // wb: how far from the parent's outline the branch must know its distance for that, mm; gm, gp: deeper than the rounding in the parent's lumen,
  // the point is the parent's, which then need not look at the branch at all).
  // Each now reaches further from its outline than its wall (ext; o.reach, um): as far as the rounded corner carries the wall. The kidney gives way
  // to the branch only as far as its own wall (uR). (The list keeps the box round all of a vessel's mouths, and the least gm: see vjF.)
  const jn=(P,Q,bx,K,ml,wb)=>{(P.vj||(P.vj=[])).push({o:Q,bx,K,t:0,ml:0,gm:-K-10});Q.vj=[{o:P,bx,K,t:1,ml,gp:-K-10,wsh:widen(P.sh,wb,false)}];Q.uR=Q.w/1000;Q.reach=P.w+K/4;Q.ext=Q.reach/1000+0.02;
    P.reach=P.w+K/4;P.ext=P.reach/1000+0.02;for(const o of [P,Q]){const V=o.vj,f=(g,k)=>g(...V.map(k));V.m=f(Math.min,J=>J.gm===undefined?-1e9:J.gm);V.x0=f(Math.min,J=>J.bx[0]);V.y0=f(Math.min,J=>J.bx[1]);V.x1=f(Math.max,J=>J.bx[2]);V.y1=f(Math.max,J=>J.bx[3])}};
  // (The left renal artery was made before the aorta; in the list, put it after, as the right one is: inside the aorta, where a point could be
  // either's, the aorta, being looked at first, settles it without asking the branch. The left renal vein, in front of the aorta, stays before it.)
  ORG.splice(ORG.indexOf(lra),1);ORG.splice(ORG.indexOf(ivc)+1,0,lra);
  jn(ao,lra,[6,744,28,764],1600,3500,7.5);jn(ao,rra,[-12,742,9,762],1600,3500,7.5);jn(ivc,lrv,[-18,734,4,754],1600,3000,6);jn(ivc,rrv,[-34,748,-8,768],1600,3000,6);
  // The aorta and the vena cava keep a whole wall where an organ or vessel lies in front of them (see o.over in the vessel).
  {const cA=o=>({sh:o.sh,P:[o.sh],w:o.fn===tube?o.tm+o.tsm+o.tmp+o.tad:o.fn===vessel?o.w:0,sex:o.sex,ob:o.ob,ext:o.ext,vs:o.fn===vessel?1:0}),   // (ob: a tube that leaves the plane, whose wall is not where its outline says: see obSet; vs: a vessel)
    bb=o=>[o.sh.x0,o.sh.y0,o.sh.x0+o.sh.nx*o.sh.h,o.sh.y0+o.sh.ny*o.sh.h],
     hit=(a,b)=>{const p=bb(a),q=bb(b);return p[0]<q[2]&&q[0]<p[2]&&p[1]<q[3]&&q[1]<p[3]},si=ORG.filter(o=>o.name==='Small intestine'),liv=ORG.find(o=>o.fn===liver);
   // Round the renal vessels, what lies in front of a vessel is a cover with rounded corners whose wall's pattern runs along it (cK: see c.k and
   // c.sa in the vessel): the left renal vein in front of the aorta and of the left renal artery, the vena cava and the right renal vein in front of
   // the right renal artery, the duodenum and a loop of small bowel in front of the aorta, the vena cava and their branches. Near a mouth both
   // vessels look at the same covers, so that their shared wall is the same on either side of the line between them: each branch has all of its
   // parent's (the precomputed rows below keep only those near enough to matter).
   const cK=(o,k,bx)=>Object.assign(cA(o),{k,sa:1},bx?{bx}:{},o.sh.band<(cA(o).w+1900+k)/1000?{sh:widen(o.sh,(cA(o).w+1900+k)/1000+0.3,true,mx(o.sh.h,0.2))}:{}),   // (a cover must measure distance as far as it can round a corner: where its own band is too narrow, a copy of its outline with a wider one, on a grid no finer than 0.2 mm)
    lp=si.filter(o=>{const c=(o.sh.by0+o.sh.by1)/2;return c>755&&c<770}),
    frt=[Object.assign(cA(duo),{bx:[-99,0,99,693]}),cK(duo,1200,[-99,693,99,2000])].concat(lp.map(o=>cK(o,1200)));   // (higher up, where the duodenum lies in front of them again, it is as it was: they are clear of it at 693 mm)
   // Above the third part of the duodenum, which hides both from 726 to 731 mm, the aorta and the vena cava are drawn from their lumens as
   // they show (lum, and shown): behind the liver, the vessels and duct of the porta, the first part of the duodenum, the pancreas and the upper
   // edge of the third part, each lumen closes round a curve, and its wall is laid out by true distance from it. Below, they are as they were
   // (the outline, its covers and its mouths), and stop at that line (top: a cover that takes all of the vessel above it; o.yT: where its box ends).
   const YS=728.5,top={sh:mkShape([-40,530,40,530,40,YS,-40,YS],3,1),w:0},low=o=>si.filter(q=>hit(q,o)&&!lp.includes(q)).map(cA).concat(top,frt.slice(1));
   for(const [v,F] of [[ao,[liv,pan,duo]],[ivc,[liv,pan,duo,lhd]]]){ORG.splice(ORG.indexOf(v),0,lum([v],0,F.map(cA).concat(haT.cv,pvS.cv),(X,Y)=>3-1.5*sstep(668,676,Y)*sstep(702,694,Y),0.3,0.3,null,[-99,0,99,YS]).org[0]);seedOff++}   // (rounded less between the first part of the duodenum and the pancreas, where the aorta shows only as a low band above the coeliac trunk)
   ao.over=low(ao).concat([cK(lrv,1600)]);ivc.over=low(ivc);ao.yT=ivc.yT=YS-2.5;
   lra.over=frt.concat([cK(lrv,1600)]);rra.over=frt.concat([cK(ivc,1600),cK(rrv,1600),cK(lrv,1600)]);lrv.over=frt;rrv.over=frt;
   for(const v of [iaL,ivL])v.over=[cA(v.over||sig)].concat(v.over?[cA(sig)]:[])}   // (the sigmoid colon lies in front of the left iliac vessels)
  // Each vessel looks at what lies in front of it only where that can change its wall (w - sdf + c.w > -50 in vessel()). That is found here on a
  // millimetre grid, with room to spare (a grid's distance changes by at most 1.415 times the distance moved), and kept as one box per cover
  // for each 8 mm row (o.overR), so a point looks only at the covers near its own row, each once.
  for(const v of [ao,ivc,lra,rra,iaL,ivL,lrv,rrv]){const S=v.sh,C=v.over,n=C.length,W=v.reach||v.w,r=W/1000+2,G=8,
      X0=Math.floor(S.bx0-r),X1=S.bx1+r,Y0=Math.floor(S.by0-r),Y1=S.by1+r,r0=Math.floor((Y0-1)/G),nr=Math.floor((Y1+1)/G)-r0+1,M=C.map(()=>new Array(nr).fill(null)),
      T=C.map(c=>(c.w+W+1100+(c.k||0))/1000+(c.ob?c.ext-c.w/1000+1:0)),B=C.map((c,i)=>{const h=c.sh,t=T[i]+0.1;let b=[h.bx0-t,h.by0-t,h.bx1+t,h.by1+t];if(c.bx)b=[mx(b[0],c.bx[0]-1),mx(b[1],c.bx[1]-1),mn(b[2],c.bx[2]+1),mn(b[3],c.bx[3]+1)];return b});   // (B: where each cover can be near enough at all)
    for(let Y=Y0;Y<=Y1;Y++)for(let X=X0;X<=X1;X++){let ok=false;for(let i=0;i<n;i++){const b=B[i];if(X>=b[0]&&Y>=b[1]&&X<=b[2]&&Y<=b[3]){ok=true;break}}
      if(!ok||sdf(S,X,Y)*1000>=W+1050)continue;
      for(let i=0;i<n;i++){const c=C[i],b=B[i];if(X<b[0]||Y<b[1]||X>b[2]||Y>b[3]||sdf(c.sh,X,Y)>=T[i])continue;
        const Mi=M[i];for(let q=Math.floor((Y-1)/G);q<=Math.floor((Y+1)/G);q++){const b=Mi[q-r0];   // (a row's box: the points within a millimetre of it)
          if(b){if(X<b[0])b[0]=X;if(Y<b[1])b[1]=Y;if(X>b[2])b[2]=X;if(Y>b[3])b[3]=Y}else Mi[q-r0]=[X,Y,X,Y]}}}
    const R=[],L=[];let a=-1,z=-1;
    for(let q=0;q<nr;q++){const row=[];
      for(let i=0;i<n;i++){const c=C[i],b=M[i][q];if(!b)continue;const e=[b[0]-1,mx(b[1]-1,(q+r0)*G-1),b[2]+1,mn(b[3]+1,(q+r0+1)*G+1)];
        row.push(Object.assign({},c,{bx:c.bx?[mx(e[0],c.bx[0]),mx(e[1],c.bx[1]),mn(e[2],c.bx[2]),mn(e[3],c.bx[3])]:e}))}
      R.push(row);L.push(...row);if(row.length){if(a<0)a=q;z=q}}
    v.over=L;v.overG=G;v.overY0=r0+a;v.overR=R.slice(a,z+1);
    const gv=o=>!o.art&&o.w>=600;v.vjR=gv(v)||(v.vj||[]).some(J=>gv(J.o))?700:60;   // (vjR: how far from a line where its wall's pattern changes a vessel must know of it: a great vein's bundles of muscle are long)
    // Deep in the lumen a point is blood whatever lies in front of the vessel or opens into it (o.clr, read first in vessel()). On a grid of
    // millimetre cells, each cell keeps the depth (um) below which that is sure. A cover gives at most a depth Q there (q in vessel(): its value
    // at the cell's centre, plus a millimetre for the grid's slope); a smooth maximum of depth g with it, of size k, stays at or below B wherever
    // g stays at or below Q + 2 sqrt(k (B - Q)) - k (or B, if Q is k or more below B). Going back from the last cover, with B = -59 um after it,
    // gives the depth the point must lie below; a cover that lies flat in front (no rounding) must stay below -50 um, and a tube that leaves the
    // plane is not counted on. Near a mouth, the parent's point must also lie deeper than its least depth for it, and the branch's deeper than
    // the parent's depth there, which must not be deep in the parent's lumen. (Only for the six vessels of the crossing, and only as far up and
    // down as a rounded cover or a mouth reaches: elsewhere their lumens cost what they did before.)
    if(v===ao||v===ivc||v===lra||v===rra||v===lrv||v===rrv){const T=-59,sl=1.001,Wm=Math.max(v.w,...(v.vj||[]).map(J=>J.o.w)),V=v.vj||[],OR=v.overR,Q0=v.overY0;
      L.forEach(c=>c.ci=C.findIndex(d=>d.sh===c.sh&&d.k===c.k&&d.w===c.w));
      const K=L.filter(c=>c.k).map(c=>c.bx).concat(V.map(J=>J.bx)),cY0=mx(Y0,Math.floor(Math.min(...K.map(b=>b[1])))),cY1=mn(Y1,Math.max(...K.map(b=>b[3]))),
        nx=Math.ceil(X1-X0),ny=mx(0,Math.ceil(cY1-cY0));
      const chain=(cx,cy,hh,sl)=>{   // the depth below which every point within hh mm of (cx, cy) is blood (NaN: none can be named)
        if((sdf(S,cx,cy)-sl)*1000>=T)return T;
        const a=cx-hh,b=cy-hh,e=cx+hh,f=cy+hh,U=[];
        for(let q=Math.floor(b/G)-Q0;q<=Math.floor(f/G)-Q0;q++){const row=OR[q];if(row)for(const c of row)if(!(c.bx&&(e<c.bx[0]||f<c.bx[1]||a>c.bx[2]||b>c.bx[3]))&&!U.includes(c.ci))U.push(c.ci)}
        U.sort((p,q)=>q-p);let B=T;
        for(const k of U){const c=C[k];if(c.ob)return NaN;const Q=Wm-(sdf(c.sh,cx,cy)-sl)*1000+(c.w||0);
          if(!c.k){if(Q>-50)return NaN;continue}
          if(Q>B)return NaN;if(Q>B-c.k)B=Q+2*Math.sqrt(c.k*(B-Q))-c.k}
        for(const J of V){const D=J.bx;if(e<D[0]||f<D[1]||a>D[2]||b>D[3])continue;const p=J.gm!==undefined?J.gm:(sdf(J.o.sh,cx,cy)-sl)*1000;if(J.gm===undefined&&p<J.gp)return NaN;B=mn(B,p)}
        return B};
      // A cell is worked out the first time a point in it asks (o.clF), not here: most are never needed, and it is the same whenever it is done.
      // (One that gives little this way is tried again as nine smaller ones, whose centres stand nearer their points; 32767: not yet worked out.)
      v.clF=(i,j)=>{const cx=X0+i+0.5,cy=cY0+j+0.5;let B=chain(cx,cy,0.5,1.001);
        if(!(B>-300)){let m=T;for(let u=-1;u<=1&&m===m;u++)for(let t=-1;t<=1&&m===m;t++){const r=chain(cx+u/3,cy+t/3,1/6,0.334);m=r===r?mn(m,r):NaN}if(m===m&&!(B>=m))B=m}
        return B===B?Math.floor(B):-32768};
      v.clr=new Int16Array(nx*ny).fill(32767);v.clX=X0;v.clY=cY0;v.clN=nx;v.clM=ny}}
  kR.under=[urR,rra,rrv];kL.under=[urL,lra,lrv];
  // (hil: where a node's hilum is, mm, and the direction inwards from it: here the lower end of the short axis)
  both(s=>add('Axillary lymph node',EL(s*152,399,6.5,4.2,s*-0.5,3),0,lymphNode,{hil:[s*(152+4.2*sin(0.5)),399+4.2*cos(0.5),-s*sin(0.5),-cos(0.5)]}));
  both(s=>add('Inguinal lymph node',EL(s*38,918,6,4,0,3),0,lymphNode,{hil:[s*38,922,0,-1]}));   // medial to the femoral vein

  both(s=>add('Sciatic nerve',ST(sgn([[68,965],[66,1090],[68,1195]],s),3.2,2),0,nerve));
  both(s=>add('Parotid gland',EL(s*48,178,7,15,s*0.1,2),0,parotid));
  both(s=>NEW(add('Submandibular gland',EL(s*31,213,6.5,8.5,s*0.3,2),0,parotid,{muc:0.3,fat:0.05})));   // a mixed gland: mostly serous acini, some mucous
  both(s=>NEW(add('Sympathetic ganglion',EL(s*30,236,2.4,6.5,s*0.1,2),0,ganglion)));   // superior cervical ganglion, behind the carotid sheath
  // ---- head ----
  // The cerebrum is cut through the thalamus. In the midline, from above: the corpus callosum, the septum pellucidum between the lateral ventricles, the
  // fornix, and the third ventricle between the two thalami. Lateral to each thalamus the internal capsule runs down to the cerebral peduncle; then the
  // globus pallidus and putamen, the claustrum, and the insula in the depth of the lateral fissure. The caudate lies in the wall of the lateral ventricle.
  const wm=n=>(x,y,px)=>{whiteM(x,y,px);gLab=n};
  both(s=>NEW(add('Substantia nigra',EL(s*5.2,103.2,1.3,4.2,s*-0.3,2),0,deepGrey,{k:4})));
  both(s=>NEW(add('Cerebral peduncle',EL(s*9.8,105.5,4.6,7,s*-0.25,2),0,wm('Corticospinal and corticopontine fibres'))));
  // The floor of the third ventricle: hypothalamus, with the mammillary bodies in front of the midbrain.
  both(s=>NEW(add('Mammillary body',EL(s*2.3,100.3,1.9,1.9,0,2),0,deepGrey,{k:3})));
  NEW(add('Hypothalamus',SP(mirrorHalf([[0,89.4],[3.2,88.4],[6.6,90.6],[8,96],[5.6,101.6],[0,102.6]]),2),0,deepGrey,{k:3}));
  add('Brainstem',SP(mirrorHalf([[0,100],[9,104],[13,110],[15.5,118],[15.5,130],[13,138],[9.5,144],[8.8,152],[8.4,160],[8,168],[7.5,176],[6.9,183],[5.6,188.5],[3.2,192],[0,193.2]]),2),0,brainstem,{cor:true});
  // Below the foramen magnum the section follows the spinal cord down inside its dural sac, between the lateral masses of the atlas and the axis with
  // their joints, the vertebral artery climbing from one transverse process to the next. Then it comes forward: it leaves the cord and the canal, passes
  // through the body of the axis and the muscle and fascia in front of the spine, and so reaches the back wall of the pharynx, above the larynx.
  const cBone=(n,sh)=>NEW(add(n,sh,0,(x,y,px,d)=>{bone(x,y,px,-d,0.6,0.85,1,sh)}));
  const joint=(n,pts,s)=>NEW(add(n,ST(sgn(pts,s),0.8,1),0,(x,y,px,d)=>{if(-d>0.68){gLab='Joint cavity';return}cartilage(x,y,px,300);gLab='Articular cartilage'}));
  const band=(n,pts,R,a)=>NEW(add(n,ST(pts,R,1,true),0,(x,y,px,d,o)=>{gLab=a<0.5?'Loose connective tissue':'Dense connective tissue';fibroD(x,y,px,a,o,-d*1000)}));
  both(s=>{
    V('Vertebral artery',sgn([[26.8,190.2],[27.7,185.2],[31.3,180],[33.3,175.2]],s),1.6,420,true);                    // from the transverse process of the axis to that of the atlas
    NEW(add('Vertebral artery',EL(s*10.7,162.8,1.25,1.6,0,2,true),0.35,vessel,{w:350,art:true,xs:true}));                       // and again inside the dura, beside the medulla
    for(const r of [[[7,169.55],[7.9,170.4],[9.6,172],[11.4,174],[12.3,175]],[[6.35,180.15],[7.2,181.2],[9,183.4],[10.9,186],[11.7,187.1]]])   // rootlets of the first and second cervical nerves, crossing the fluid
      NEW(add('Spinal nerve rootlets',ST(sgn(r.slice(1,4),s),0.32,1),0,(x,y,px,d,o)=>{gLab='Nerve root';if(curveAt(o.cv,x/1000,y/1000))axons(cvS*1000,cvN*1000,px);else axons(y,x,px)},
        {cv:mkCurve(crSpline(sgn(r,s),false,0.4),1.2,0.12)}));   // (its fibres follow its course, which is run on a little past both ends)
    joint('Atlanto-occipital joint',[[15.3,169.3],[17.6,170.1],[20.4,170.4],[23.6,169.95],[25.9,169]],s);
    joint('Lateral atlanto-axial joint',[[15,178.4],[19.5,179.2],[24,180.15]],s)});
  NEW(add('Spinal canal',SP(mirrorHalf([[0,157],[8,157.3],[11.8,159.5],[13.1,163.5],[13.4,168],[13.4,174],[13,178.5],[12.75,182],[12.7,186],[12.1,189.4],[10.4,192.6],[6.4,195.1],[0,196]]),2),0,(x,y,px,d,o)=>{
    const k=sstep(163.5,167.5,y/1000);   // (the sac takes shape below the foramen magnum; above it this is the fluid of the cranial cavity)
    if(-d<0.45*k){gLab='Epidural fat';fat(x,y,px);return}
    if(-d<0.9*k){gOrg='Dura mater';gLab='Dense connective tissue';fibroD(x,y,px,0.8,o,-d*1000);return}
    gOrg='Meninges';csf(x,y,px)}));
  both(s=>{
    NEW(add('Occipital bone',EL(s*20.3,166.2,6.8,3.5,0,2),0,(x,y,px,d)=>{const q=sdf(S.cav,x/1000,y/1000);gLab='';bone(x,y,px,mx(-d,q>1.2&&q<7.4?mn(q-1.2,7.4-q):-1),0.8,0.8);gLab='Occipital condyle · '+gLab.charAt(0).toLowerCase()+gLab.slice(1)}));   // (one bone with the skull above it: no shell between them)
    cBone('C1 (atlas)',SP(sgn([[14.2,169.7],[17,170.7],[20.4,171.1],[24,170.6],[27,169.5],[29.2,171.6],[32,172.4],[35.5,173],[37.6,174.6],[36.6,176.8],[33,177.4],[29.6,177.6],[26.6,179.6],[20.5,178.6],[14.9,177.6],[13.4,175.4],[13.2,172]],s),2))});
  cBone('C2 (axis)',SP(mirrorHalf([[0,201.2],[7,200.9],[12.5,199.2],[18,195.6],[22.6,192],[25.5,193.2],[29,192.6],[30.2,190],[28.8,187.6],[26,186.4],[25.2,182.8],[23.6,180.9],[18.5,179.9],[13.9,179],[12.7,180.6],[12.6,185],[12.1,189],[10.5,192.4],[6.5,195],[0,195.9]]),2));
  band('Prevertebral fascia',[[-24,204.2],[-12,203.3],[0,203.1],[12,203.3],[24,204.2]],0.25,0.78);
  band('Retropharyngeal space',[[-22,204.9],[-12,204.05],[0,203.85],[12,204.05],[22,204.9]],0.5,0.3);
  NEW(add('Pharynx',ST([[-17.8,218.6],[-18.65,214.2],[-18.2,210.1],[-15.2,206.6],[-10,205.2],[-5,204.9],[0,204.85],[5,204.9],[10,205.2],[15.2,206.6],[18.2,210.1],[18.65,214.2],[17.8,218.6]],0.55,1),0,
    (x,y,px)=>{if(abs(x)>14500)muscleX(x,y,px);else muscle(x,y,px,1,0);gLab='Pharyngeal constrictor'}));
  both(s=>{cBone('Hyoid bone',EL(s*21,212.3,1.5,2,0,1.5));band('Thyrohyoid membrane',sgn([[20.6,214.2],[19.4,216.8],[18.3,219.3]],s),0.35,0.78)});
  both(s=>add('Cerebellum',EL(s*29,126,22,13.5,s*-0.15,2),0,cerebellum,{cx:s*8,cy:127,sg:s}));
  NEW(add('Corpus callosum',ST([[-26,61.5],[-14,58.8],[0,58.2],[14,58.8],[26,61.5]],2.1,3),0,wm('Commissural fibres')));
  NEW(add('Septum pellucidum',ST([[0,60],[0,66.2]],0.4,2),0,(x,y,px)=>{cortexG(x,y,px,100);gLab='Glial sheet'}));
  both(s=>NEW(add('Fornix',EL(s*1.8,67.9,1.5,1.6,0,2),0,wm('White matter'))));
  both(s=>NEW(add('Caudate nucleus',EL(s*16.6,64.3,2.8,2.2,s*0.3,2),0,deepGrey,{k:1})));
  // Choroid plexus of the lateral ventricle: a tuft that hangs into the ventricle from the choroid fissure, the cleft between the fornix and the thalamus,
  // on a stalk of tela choroidea.
  both(s=>{const tela=ST(sgn([[3.5,67.3],[4.7,66.3],[6.3,65.5]],s),0.09,1.5);
    NEW(add('Choroid plexus',EL(s*6.3,65.4,2.9,0.95,s*-0.3,2),0,choroid,{at:tela}));
    NEW(add('Tela choroidea',tela,0,(x,y,px)=>{gLab='Loose connective tissue';fibro(x,y,px,0.6,583)}))});
  both(s=>add('Lateral ventricle',SP(sgn([[0.5,60.6],[9,60.9],[17.8,60.6],[15.5,64],[8,66.2],[2.2,67],[0.6,66]],s),2),0.012,ventricle));
  // Hippocampus, in the floor of the temporal horn, with the fimbria on its upper medial edge; choroid plexus in the ventricles.
  const hpC=(pts,s)=>mkCurve(crSpline(pts.map(p=>[s*(27.5+p[0]),101.8+p[1]]),false,0.3),7,0.12);   // (the band reaches past the whole hippocampus, so every point in it reads a true distance)
  both(s=>{const tela=ST(sgn([[24.5,96.55],[25.7,96.4],[26.9,96.35]],s),0.07,1.5);   // in the temporal horn the fissure is at its medial end, above the fimbria
    NEW(add('Choroid plexus',EL(s*26.9,96.38,1.7,0.4,s*-0.03,2),0,choroid,{at:tela}));
    NEW(add('Tela choroidea',tela,0,(x,y,px)=>{gLab='Loose connective tissue';fibro(x,y,px,0.6,583)}))});
  both(s=>NEW(add('Lateral ventricle',ST(sgn([[24.3,96.5],[28,96.2],[31.5,97.2],[33.8,100.3],[34,103.6]],s),0.5,2),0.012,ventricle,{lum:'Temporal horn'})));
  both(s=>NEW(add('Fimbria',EL(s*23.1,97.9,1.2,0.8,s*0.5,2),0,wm('White matter'))));
  both(s=>NEW(add('Hippocampus',EL(s*27.5,101.8,5.9,4.9,0,2),0,hippocampus,{cx:s*27.5,cy:101.8,sg:s,
    ca:hpC([[-4.4,2.9],[-2.5,3.8],[0.8,3.9],[3.4,2.6],[4.3,0.2],[3.4,-2.2],[1,-3.3],[-1.6,-3.1],[-3.1,-1.9],[-2.7,-0.5],[-1.3,0.3],[-0.2,0.6]],s),
    dg:hpC([[-3.7,0.5],[-3.1,1.8],[-1.2,2.5],[0.9,2.1],[2,0.6],[1.6,-0.9],[0.3,-1.6]],s)})));
  NEW(add('Third ventricle',ST([[0,69.6],[0,88]],0.8,2),0.012,ventricle,{lum:'Third ventricle'}));
  // The thalamus in parts (u to the side and v downward along the axes of its oval): the internal medullary lamina wraps the mediodorsal nucleus and
  // forks round the anterior nucleus; the reticular nucleus is a shell on the lateral side, outside the external medullary lamina.
  const thalPt=(X,Y,dep)=>{const dx=abs(X)-10.5,dy=Y-76.5,u=dx*0.9928-dy*0.1197,v=dx*0.1197+dy*0.9928,qm=hyp((u+4.6)/3.6,(v-0.6)/4.7),qa=hyp((u+3)/2.2,(v+6.4)/1.7),lat=sstep(-2,0.5,u);
    const tm=(qm-1)*4.1,ta=(qa-1)*1.95,we=lat*sstep(0.5,0.62,dep)*sstep(1,0.88,dep),wt=sstep(0.7,0.5,hyp(u+3.5,v-6.9));
    dgN=qa<1?'Anterior nucleus':qm<1?'Mediodorsal nucleus':dep<0.6&&lat>0.5?'Reticular nucleus':'Ventral lateral nucleus';
    dgL='Internal medullary lamina';dgW=mx(sstep(-0.08,0.06,tm)*sstep(0.5,0.34,tm)*sstep(-7.2,-5.6,u)*sstep(4.9,2.9,v),sstep(-0.08,0.06,ta)*sstep(0.38,0.24,ta));   // the lamina fades out below the mediodorsal nucleus
    if(we>dgW){dgW=we;dgL='External medullary lamina'}
    if(wt>dgW){dgW=wt;dgL='Mammillothalamic tract'}};
  both(s=>NEW(add('Thalamus',EL(s*10.5,76.5,8.6,10.5,s*-0.12,2),0,deepGrey,{k:0,pt:thalPt})));
  both(s=>NEW(add('Internal capsule',ST(sgn([[23.5,63],[22,75],[17.5,89],[11,100.5]],s),[2.1,2,1.9,2.2],2),0,wm('Projection fibres'))));
  // The globus pallidus in its two segments: the medial medullary lamina runs down its length, the lateral one divides it from the putamen.
  const gpPt=(X,Y,dep)=>{const dx=abs(X)-26.8,dy=Y-79.5,u=dx*0.9759+dy*0.2182,v=dy*0.9759-dx*0.2182,m=u+0.55-0.35*v*v/43.6,wl=sstep(0.2,0.6,u)*sstep(0.42,0.3,dep);   // m: mm lateral to the medial lamina
    dgN=m>0?'External segment':'Internal segment';dgL='Medial medullary lamina';dgW=sstep(0.26,0.1,abs(m))*sstep(5.9,5.2,abs(v));
    if(wl>dgW){dgW=wl;dgL='Lateral medullary lamina'}};
  both(s=>NEW(add('Globus pallidus',EL(s*26.8,79.5,3.1,6.6,s*0.22,2),0,deepGrey,{k:2,pt:gpPt})));
  both(s=>NEW(add('Putamen',EL(s*32.2,76.8,3.9,9.6,s*0.22,2),0,deepGrey,{k:1})));
  both(s=>NEW(add('Claustrum',ST(sgn([[37.6,67],[38.6,77],[37.4,87]],s),0.45,2),0,deepGrey,{k:3})));
  S.cerebrum=SP(mirrorHalf([[0,13.3],[34.5,15.2],[54,33.8],[63.8,70],[62.6,100],[49,112.5],[28,109],[13,111.5],[0,113]]),20,true,0.7);
  const cl=[];both(s=>{cl.push(ST(sgn([[45.2,66],[45.8,78],[44.8,89.5]],s),0.7,4),ST(sgn([[45.8,80],[55,79],[68,76.5]],s),[0.6,0.8,1.6],4),   // lateral (Sylvian) fissure over the insula
    ST(sgn([[15.5,115],[17.5,108],[21.5,102]],s),[1.2,0.9,0.5],4))});                                                                        // the cistern between the peduncle and the temporal lobe
  add('Cerebrum',S.cerebrum,0,cerebrum,{sP:S.cerebrum.L/Math.round(S.cerebrum.L/13),fiss:true,cl});
  S.cav=SP(mirrorHalf([[0,12],[35,14],[55,33],[65,70],[64,104],[56,130],[38,142.5],[25,147.5],[17.5,153],[14,160],[9,164],[0,165]]),9);   // (the floor of the posterior fossa funnels down to the foramen magnum)
  // ---- ear ----
  // The section passes through the external acoustic meatus on each side. From without inwards: the auricle (a plate of elastic cartilage under thin
  // skin, and below the canal the fatty lobule); the canal, its outer part walled by cartilage and its inner part by bone; the tympanic membrane with the
  // handle of the malleus in it; the tympanic cavity with the ossicles, the stapes in the oval window; in the petrous bone the vestibule, a semicircular
  // canal, the facial nerve in its canal, and the cochlea cut along its modiolus; and the internal acoustic meatus, through which the facial and
  // vestibulocochlear nerves run to the brainstem. Behind and below, the mastoid air cells.
  const earApps=[];
  both(s=>{
    const E={s,ax:55.3,ay:143.5,bx:53.15,by:151,L:hyp(53.15-55.3,151-143.5)},app0=2+earApps.length;   // (E: the line of the tympanic membrane; appendages are numbered from 1, after the scrotum)
    earApps.push({sh:ST(sgn([[74,137],[79.5,135.5],[84,130.5],[87,124],[88,117],[86,111.5],[83,110]],s),[3.4,2.6,2.3,2.2,2.2,2.4,2.2],3,true),wall:auricleWall},   // (the hair of the auricle is vellus: hk, set below)
      {sh:ST(sgn([[72.4,154.4],[76.3,157.3],[79.2,162.8],[78.3,167]],s),[2.7,2.9,3,2.4],3,true),wall:auricleWall,lob:true});
    const elastic=(x,y,px,d)=>{cartilage(x,y,px,-d*1000);if(gLab==='Hyaline cartilage')gLab='Elastic cartilage'};
    NEW(add('Auricle',ST(sgn([[76,137.3],[80,135],[84,130.3],[86.8,124],[87.7,117.5],[86.2,113]],s),0.5,1),0,elastic,{app:app0}));
    const oss=(n,sh)=>NEW(add(n,sh,0,ossicle));
    oss('Malleus',EL(s*52.6,139.7,1.15,1.45,0,1));oss('Malleus',ST(sgn([[52.9,141],[54.9,144.3],[54.7,145.4],[53.98,148.1]],s),0.33,1));
    oss('Incus',EL(s*50.9,139.9,1,1.25,0,1));oss('Incus',ST(sgn([[50.8,141],[50.5,142.6],[50.35,143.5]],s),0.28,1));
    oss('Stapes',ST(sgn([[50.3,143.55],[48.9,143.55]],s),0.2,1));oss('Stapes',ST(sgn([[48.74,142.9],[48.74,144.15]],s),0.12,1));   // (its footplate closes the oval window in the wall of the vestibule)
    NEW(add('Tympanic membrane',ST(sgn([[55.3,143.5],[53.15,151]],s),0.3,1),0,drum,E));
    NEW(add('Facial nerve (CN VII)',EL(s*48.75,141.25,0.55,0.5,0,1),0,(x,y,px,d)=>{if(-d<0.07){gLab='Epineurium';fibro(x,y,px,0.6,412);return}
      gLab='Nerve fibres, cut across';voroB(x,y,9.5,0.8,678);oE+=0.5-0.28*aa(3.4-vF,px)*det(px,1.5,6)+0.3*aa(1.2-vF,px)*det(px,1,4);oH+=0.05}));   // (in its canal above the oval window)
    NEW(add('Lateral semicircular canal',EL(s*47.75,139.75,0.55,0.55,0,1),0,innerSpace,{s,cx:47.97,cy:139.75,rx:0.2,ry:0.17,wall:'Semicircular duct',inner:'Semicircular duct'}));
    // The vestibule holds two sacs: above, the utricle, its macula on its floor; below and medial, the saccule, its macula upright on its medial wall
    // and bound to the bone. Over the vestibule lies the ampulla of a semicircular canal, with its crista. Branches of the vestibular nerve reach the
    // three patches of sensory epithelium from the fundus of the internal meatus, in fine canals through the bone.
    const twig=(n,pts,R)=>NEW(add(n,mkShape(strokeP(sgn(pts,s),R,0.15),0.5,0.025),0,nerveTwig,{cv:mkCurve(crSpline(sgn(pts,s),false,0.15),0.4,0.04)}));
    {const g=sgn([[39.4,148.25],[40.1,147.95],[40.8,147.65],[41.3,147.45]],s);   // (the vestibular ganglion, on the nerve where it leaves the trunk)
      NEW(add('Vestibular ganglion',mkShape(strokeP(g,[0.22,0.42,0.44,0.3],0.15),0.5,0.03),0,vestGanglion,{cv:mkCurve(crSpline(g,false,0.15),0.6,0.05)}))}
    twig('Utricular nerve',[[41.1,147.55],[41.9,146.9],[42.9,145.6],[43.35,144.4],[43.65,143.78],[44.1,143.62],[44.6,143.62],[45.3,143.72]],[0.17,0.16,0.14,0.11,0.08,0.07,0.065]);
    twig('Saccular nerve',[[41.15,147.65],[42.2,147.35],[43,146.3],[43.45,145.2],[43.7,144.75]],[0.15,0.14,0.12,0.11]);
    twig('Ampullary nerve',[[43.2,144.6],[43.3,143.3],[43.6,142.3],[44.3,141.72],[45.1,141.5],[45.55,141.44]],[0.1,0.1,0.09,0.08]);
    {const A=NEW(add('Ampulla of a semicircular canal',mkShape(ellP(s*45.75,140.72,0.88,0.72,0),1,0.04),0,ampulla,{s,cx:45.75,cy:140.75,rx:0.73,ry:0.58})),a0=1.82,
        nx=-cos(a0)/A.rx,ny=-sin(a0)/A.ry,l=hyp(nx,ny);
      A.wx=A.cx+A.rx*cos(a0);A.wy=A.cy+A.ry*sin(a0);A.nx=nx/l;A.ny=ny/l;A.tx=-ny/l;A.ty=nx/l}   // (where the crista stands on its floor, and the directions up from the wall and along it)
    NEW(add('Vestibule',mkShape(crSpline(sgn([[44.7,142.05],[46.5,141.92],[47.9,142.1],[48.62,142.95],[48.68,144.15],[48.15,145.05],[46.9,145.5],[45.3,145.55],[44.15,145.2],[43.6,144.4],[43.95,143.6],[43.8,142.8]],s),true,0.2),1,0.04),0,vestibule,
      {s,sacs:[{nm:'utricle',cx:46,cy:143,rx:1.55,ry:0.7,a0:1.35,da:0.85,ct:110,R:1125},{nm:'saccule',cx:44.72,cy:144.62,rx:0.78,ry:0.74,a0:PI,da:0.95,ct:450,R:760}]}));
    NEW(add('Cochlea',EL(s*44.9,150.5,5.4,4.9,0,1),0,cochlea,{s,bx:41.8,by:149.6,ax:0.94,ay:0.342}));
    const cavSh=SP(sgn([[51.4,137.4],[53.2,138],[54.6,140.2],[55.3,143.5],[53.15,151],[52.2,153.6],[50.6,154],[49.6,152],[49.5,148.5],[49.9,145.5],[49.05,144.35],[49.05,142.8],[49.8,141.6],[49.6,139],[50.2,137.6]],s),2),
      iamSh=ST(sgn([[27.5,146.6],[33.5,147.5],[41,148.3]],s),[2.1,1.9,1.7],2,true),canalSh=ST(sgn([[76.5,146.5],[70,146.1],[64,147.2],[58.5,147.6],[54.8,147.3]],s),[3.9,3.8,3.6,3.5,3.4],2.5,true);
    NEW(add('Tympanic cavity',cavSh,0.07,tympCavity,E));
    for(const [n,r,R] of [['Vestibulocochlear nerve (CN VIII)',[[10,138.2],[13.2,139.6],[20,142.6],[27,145.6],[33,147.3],[39.2,148.5],[42.1,149.7],[44,150.4]],0.85],['Facial nerve (CN VII)',[[10,136.5],[13.4,137.9],[20,140.7],[27,143.9],[33,145.6],[40.6,146.6],[42.5,146.8]],0.5]])
      NEW(add(n,ST(sgn(r.slice(1,r.length-1),s),R,1),0,(x,y,px,d,o)=>{gLab='Nerve fibres';if(curveAt(o.cv,x/1000,y/1000))axons(cvS*1000,cvN*1000,px);else axons(x,y,px)},{cv:mkCurve(crSpline(sgn(r,s),false,0.5),2,0.15)}));
    NEW(add('Internal acoustic meatus',iamSh,0,iam));
    for(const c of [[[74.5,141.6],[70,141.3],[66.5,142.3]],[[74.5,151.5],[70,151.1],[66.5,152]]])NEW(add('Cartilage of the acoustic meatus',ST(sgn(c,s),0.5,1),0,elastic));
    NEW(add('External acoustic meatus',canalSh,1.75,earCanal,Object.assign({open:true,any:true},E)));
    NEW(add('External acoustic meatus',ST(sgn([[75,146.5],[70,146.1],[66.2,146.8]],s),[7,6.8,6.2],1),0,(x,y,px)=>{gLab='Fibrous tissue';fibro(x,y,px,0.6,679)}));
    NEW(add('Temporal bone',SP(sgn([[24,146],[30,141],[40,137],[50,131],[58,125],[64,118],[69.5,119],[71,128],[70.5,137],[67,141.5],[66,147],[66.5,152.5],[69,156],[68,162],[63.5,166.5],[59,166],[56.5,161],[52,158.5],[46,158.5],[40,157.5],[33,154.5],[27,151.5],[22.5,149.5]],s),2),0,temporalBone,{holes:[canalSh,cavSh,iamSh]}))});
  add('Skull',S.cav,7.4,skullFn);
  // ---- body cavities (loose fat between organs) ----
  const cavFat=(x,y,px)=>{fatLob(x,y,px)};
  add('Mediastinum and pleural space',SP(mirrorHalf([[0,300],[46,307],[108,325],[134,362],[142,430],[141,500],[138,566],[60,551],[0,546]]),2),0,cavFat);
  add('Mesentery',SP(mirrorHalf([[0,548],[60,551],[137,568],[142,620],[143,690],[147,760],[151,820],[140,872],[100,902],[50,914],[0,916]]),2),0,cavFat);
  for(const e of earApps)e.sh.hk=1;
  return finishPlane({name:'Coronal',body:S.body,ORG,wall:bodyWall,apps:[{sh:S.scrot,sex:1,wall:scrotalWall}].concat(earApps)});
}

function skullFn(x,y,px,d){
  if(d<0.25){gOrg='Meninges';csf(x,y,px);return}
  if(d<1.2){gOrg='Dura mater';gLab='Dense connective tissue';fibro(x,y,px,0.8,301);return}
  gOrg='Skull';bone(x,y,px,mn(d-1.2,7.4-d),1.6,0.8);
}
function finishPlane(P){
  // An organ draws as far as `ext` from its outline, and a shape knows its distance only as far as its band: beyond that, sdf() answers "band".
  // So an organ whose reach is not less than its band would claim every point further away than the band, in whichever tiles it is looked at.
  for(const o of P.ORG)if(o.ext>=o.sh.band)throw new Error(o.name+': reaches '+o.ext.toFixed(2)+' mm from its outline, but its shape measures distance only to '+o.sh.band+' mm. Give mkShape a wider band.');
  for(const o of P.ORG){const s=o.sh,e=mx(o.ext,0)+0.01;o.x0=s.bx0-e;o.y0=mx(s.by0-e,o.yT||-1e9);o.x1=s.bx1+e;o.y1=mn(s.by1+e,o.yB||1e9)}   // (o.yT, o.yB: an organ that is drawn only below, or only above, this line, whatever its outline)
  for(const a of P.apps.concat(P.more||[])){a.x0=a.sh.bx0;a.y0=a.sh.by0;a.x1=a.sh.bx1;a.y1=a.sh.by1}
  for(const o of P.ORG)if(o.mrg&&!o.mrgB&&o.mrg.every(J=>J.bx)){const B=[1e9,1e9,-1e9,-1e9];   // a tube whose shared walls are all boxed: one box round them all (um), so the rest of it does not look
    for(const J of o.mrg){B[0]=mn(B[0],J.bx[0]);B[1]=mn(B[1],J.bx[1]);B[2]=mx(B[2],J.bx[2]);B[3]=mx(B[3],J.bx[3])}
    o.mrgB=[B[0]*1000-1,B[1]*1000-1,B[2]*1000+1,B[3]*1000+1]}
  return P;
}
