// ===== biopsies: a slide made of pieces cut out of a section =====
// A biopsy is a list of samples. Each names the instrument and the two ends of its stroke in the section: {tool, x0, y0, x1, y1}, in mm. Everything
// else follows from these numbers: the outline of each piece, how it broke and bent, and where it lies on the glass. So a link only has to carry the
// samples. The page uses the same functions to draw the cut on the section and to find its way between the two slides.
// Each piece has coordinates of its own in mm: u along the stroke and v across it. Its outline is a distance in them, negative inside.
//   core      a needle. The tissue comes from the end of the stroke and is never longer than the notch (len). w: the width
//   punch     a round blade pressed into the skin, from the surface to the end of the stroke. w: the width, len: the greatest depth
//   shave     a blade drawn beneath the skin, from one end of the specimen to the other. w: the depth
//   bite      a pair of cups closing on a mucosa, from the surface into the wall. w: the width, len: the depth
//   block     whatever lies between two corners, at most w by len
const BX_TOOLS={
  core14:{kind:'core',w:1.6,len:20},core16:{kind:'core',w:1.2,len:20},core18:{kind:'core',w:0.9,len:18},
  stereotactic:{kind:'core',w:1.5,len:10},trephine:{kind:'core',w:2.4,len:20},
  punch:{kind:'punch',w:4,len:6.2},shave:{kind:'shave',w:1},
  forceps:{kind:'bite',w:2.6,len:1.3},cup:{kind:'bite',w:3.2,len:2},cervical:{kind:'bite',w:3.8,len:3},
  excision:{kind:'block',w:34,len:19}
};
const BX_GLASS=[75,25],BX_ROOM=[23.5,2.2,72.5,22.8];   // the slide, and the part of it beside the label (mm)
const BX_UP=4;   // how far above the skin a punch or a shave takes what stands there
// One-dimensional noise from -0.5 to 0.5 for the edges of a piece.
function bxN(t,s){const i=floor(t);let f=t-i;f=f*f*(3-2*f);const a=h2(i,0,s);return a+(h2(i+1,0,s)-a)*f-0.5}
// The edge of a cut: long waves, then shorter ones down to a few cells. At most 0.078k to either side.
function bxRag(t,s,k){return k*(0.085*bxN(t/1.9,s)+0.042*bxN(t/0.41,s+1)+0.02*bxN(t/0.11,s+2)+0.009*bxN(t/0.034,s+3))}
// The larger of two distances, with the corner between them rounded over k.
function bxMax(a,b,k){const t=mx(0,k-abs(a-b));return mx(a,b)+t*t/(4*k)}
// Where a core ends or broke, as an offset of u across it. The two faces of a break fit together, because both parts ask for the same one.
function bxFace(p,i,v){
  const s=p.seed+50*i,t=v/p.w;
  return p.w*((0.9*h2(s,0,61)-0.45)*t+0.3*bxN(t*1.7,s+62)+0.13*bxN(t*5,s+63))+bxRag(v,s+64,1.5)
}
function bxEdge(p,u,v){
  const s=p.seed,k=p.kind;
  if(k==='core'){
    // Well inside the core the answer is not needed any closer.
    const a=abs(v),room=0.347*p.w-0.14;
    if(a<room&&u>p.u0+0.8*p.w&&u<p.u1-0.8*p.w)return a-room-0.05;
    // A core is a cylinder. Where the section strays from its axis it looks narrower.
    const off=0.72*(bxN(u/4.3,s+5)+0.5),w=p.w*sqrt(1-off*off);
    const side=a-w/2-bxRag(u,s+(v<0?10:20),1)+0.3*mx(0,bxN(u/0.62,s+(v<0?14:24))-0.32)*p.w;
    return bxMax(side,mx(p.u0+bxFace(p,p.part,v)-u,u-p.u1-bxFace(p,p.part+1,v)),0.22*p.w)
  }
  if(k==='punch'){
    const side=abs(v)-p.w/2*(1-0.035*c01(u/p.len))-bxRag(u,s+(v<0?10:20),0.55);
    const base=u-p.len+0.55*bxN(v/1.1,s+30)+0.3*bxN(v/0.34,s+31)+bxRag(v,s+32,1);
    return mx(bxMax(side,base,0.25),-BX_UP-u)
  }
  if(k==='shave'){
    const t=abs(2*u/p.len-1),deep=t<1?p.w*Math.pow(1-Math.pow(t,2.4),0.75):-8*(t-1)*p.w;
    return mx(v-deep+0.1*p.w*bxN(u/0.9,s+30)+bxRag(u,s+31,0.7),mx(mx(-u,u-p.len)-0.03,-BX_UP-v))
  }
  if(k==='bite'){
    const a=p.w/2,b=p.len,q=atan2(v/a,u/b),r=u>0?hyp(v/a,u/b):abs(v)/a;
    return mx((r-1)*(u>0?mix(a,b,c01(u/b)):a)+0.065*p.w*bxN(q*2.1,s+30)+0.035*p.w*bxN(q*6.3,s+31)+bxRag(u+2*v,s+32,1.3),-1.15-u)
  }
  const a=p.w/2,b=p.len/2,f=Math.pow(Math.pow(abs(u)/a,3.2)+Math.pow(abs(v)/b,3.2),1/3.2);
  return (f-1)*mn(a,b)+0.3*bxN(atan2(v/b,u/a)*4.2,s+30)+bxRag(u-v,s+31,1)
}
// The parts that one sample comes in. In the section (x,y) is where u and v are zero, and (c,s) the direction of u.
function bxParts(q,n){
  const {kind,w,len}=BX_TOOLS[q.tool],dx=q.x1-q.x0,dy=q.y1-q.y0,l=mx(0.01,hyp(dx,dy));
  const seed=hi(Math.round(q.x0*100),Math.round(q.y0*100),Math.round(q.x1*100)*31+Math.round(q.y1*100))&0xffffff,R=k=>h2(seed,k,7);
  const p={kind,seed,n,w,len,x:q.x0,y:q.y0,c:dx/l,s:dy/l,turn:0,bow:0,gap:0,drop:0};
  if(kind==='core'){
    // A long core tends to break, and each part bends a little.
    const size=mn(l,len),cuts=[0],breaks=size<7?0:size<13?(R(1)<0.35?1:0):R(1)<0.3?0:R(1)<0.8?1:2;
    for(let i=1;i<=breaks;i++)cuts.push(size*(i/(breaks+1)+0.34*(R(1+i)-0.5)));
    cuts.push(size);
    return cuts.slice(1).map((e,i)=>({...p,part:i,u0:l-size+cuts[i],u1:l-size+e,turn:0.07*(R(8+i)-0.5),bow:(R(12+i)-0.5)/26,gap:0.25+0.6*R(16+i),drop:0.5*(R(20+i)-0.5)}))
  }
  if(kind==='punch')return [{...p,len:mn(len,mx(1.5,l)),turn:PI/2+0.09*(R(1)-0.5)}];
  if(kind==='shave')return [{...p,len:l,turn:0.05*(R(1)-0.5),bow:(R(2)<0.5?-1:1)*(0.012+0.03*R(3))}];
  if(kind==='bite')return [{...p,turn:PI/2+0.5*(R(1)-0.5)}];
  return [{...p,x:q.x0+dx/2,y:q.y0+dy/2,c:1,s:0,w:mn(w,abs(dx)),len:mn(len,abs(dy)),turn:0.03*(R(1)-0.5)}]
}
// The glass. (X,Y) is the middle of a piece there. A point of the glass becomes u and v, in bxU and bxV, and a u and v a point of the glass.
let bxU=0,bxV=0;
function bxInto(p,X,Y){
  const a=X-p.X,b=Y-p.Y,t=a*p.tc+b*p.ts;
  bxU=p.mu+t;bxV=p.mv+b*p.tc-a*p.ts-p.bow*t*t/2
}
function bxOut(p,u,v){
  const t=u-p.mu,b=v-p.mv+p.bow*t*t/2;
  return [p.X+t*p.tc-b*p.ts,p.Y+t*p.ts+b*p.tc]
}
// What a piece can cover in u and v. With `seen`, leave out most of the empty space above a surface, for a piece that is to be centered.
function bxSpan(p,seen){
  const k=p.kind,w=p.w/2;
  return k==='core'?[p.u0,p.u1,-w,w]:k==='punch'?[seen?-0.3:-BX_UP,p.len,-w,w]:k==='shave'?[0,p.len,seen?-0.3:-BX_UP,p.w]:
    k==='bite'?[seen?-0.6:-1.15,p.len,-w,w]:[-w,w,-p.len/2,p.len/2]
}
function bxBounds(p,[u0,u1,v0,v1],e){
  let a=1e9,b=1e9,c=-1e9,d=-1e9;
  for(let i=0;i<=8;i++)for(const v of [v0-e,v1+e]){const [X,Y]=bxOut(p,mix(u0-e,u1+e,i/8),v);a=mn(a,X);b=mn(b,Y);c=mx(c,X);d=mx(d,Y)}
  return [a,b,c,d]
}
// Lay the samples out: cores one below the other, smaller pieces side by side. Each piece comes with its box on the glass.
function bxLay(samples){
  const pieces=[],rows=[];
  samples.forEach((q,n)=>{
    const parts=bxParts(q,n),core=parts[0].kind==='core';let w=0,top=0,low=0;
    for(const p of parts){
      const s=bxSpan(p,true);p.mu=(s[0]+s[1])/2;p.mv=(s[2]+s[3])/2;p.tc=cos(p.turn);p.ts=sin(p.turn);p.X=p.Y=0;
      const [a,b,c,d]=bxBounds(p,s,0);
      if(p.part)w+=p.gap;
      p.X=w-a;p.Y=p.drop;w+=c-a;top=mn(top,b+p.drop);low=mx(low,d+p.drop);pieces.push(p)
    }
    const r=rows[rows.length-1];
    if(r&&!core&&!r.core&&r.w+1.8+w<=BX_ROOM[2]-BX_ROOM[0]){for(const p of parts)p.X+=r.w+1.8;r.parts.push(...parts);r.w+=1.8+w;r.top=mn(r.top,top);r.low=mx(r.low,low)}
    else rows.push({core,parts,w,top,low})
  });
  const full=rows.reduce((h,r)=>h+r.low-r.top,0),gap=mn(2.4,(BX_ROOM[3]-BX_ROOM[1]-full)/mx(1,rows.length-1));
  let y=(BX_ROOM[1]+BX_ROOM[3]-full-gap*(rows.length-1))/2;
  for(const r of rows){
    const x=(BX_ROOM[0]+BX_ROOM[2]-r.w)/2+(r.core&&rows.length>1?1.8*(h2(r.parts[0].seed,3,5)-0.5):0);
    for(const p of r.parts){p.X+=x;p.Y+=y-r.top;p.box=bxBounds(p,bxSpan(p,false),0.3);p.seen=bxBounds(p,bxSpan(p,true),0)}
    y+=r.low-r.top+gap
  }
  return pieces
}
// Whether all of it goes on one slide
function bxFits(pieces){
  return pieces.every(p=>p.seen[0]>20.5&&p.seen[1]>0.3&&p.seen[2]<BX_GLASS[0]-0.3&&p.seen[3]<BX_GLASS[1]-0.3&&
    pieces.every(q=>q.n===p.n||p.seen[0]>=q.seen[2]||q.seen[0]>=p.seen[2]||p.seen[1]>=q.seen[3]||q.seen[1]>=p.seen[3]))
}
// The biopsy to draw, or null for the sections themselves.
let bxNow=null,bxKey='';
function setBiopsy(samples){
  const key=samples?JSON.stringify(samples):'';
  if(key===bxKey)return;
  bxKey=key;bxNow=samples?bxLay(samples):null
}
// The point of the section (um) that lies at (X,Y) mm on the glass, if piece p is there, and how far inside its outline that is (um). The last few
// micrometers follow the tissue, so that the edge looks torn and not cut with scissors.
let bxX=0,bxY=0,bxD=0;
function bxAt(p,X,Y){
  bxInto(p,X,Y);const u=bxU,v=bxV;
  bxX=(p.x+u*p.c-v*p.s)*1000;bxY=(p.y+u*p.s+v*p.c)*1000;
  bxD=-1000*bxEdge(p,u,v);
  if(bxD<30&&bxD>-30)bxD+=5*(vnoise(bxX/15,bxY/15,771)-0.5)+2.6*(vnoise(bxX/5.3,bxY/5.3,772)-0.5)+1.1*(vnoise(bxX/1.9,bxY/1.9,773)-0.5)
}
function bxFind(X,Y){
  for(const p of bxNow){const b=p.box;if(X<b[0]||X>b[2]||Y<b[1]||Y>b[3])continue;bxAt(p,X,Y);if(bxD>0)return p}
  return null
}
// An opening with nothing in it. On the slide of a biopsy it is clear glass.
function bxEmpty(){return GL_G>200&&cG>247.4&&cR>249.4}
function renderBiopsy(x0,y0,px,n,out){
  sectionLevel(px);
  for(let k=0,e=n*n*4;k<e;k+=4){out[k]=GL_R;out[k+1]=GL_G;out[k+2]=GL_B;out[k+3]=255}
  const B=64,m=px*0.5+(px<CELL_PX?26:0),soft=mx(px,1.3),rim=GL_G>200?0.3*det(px,8,40):0;
  for(const p of bxNow){
    const b=p.box,i0=mx(0,floor((b[0]*1000-x0)/px)),i1=mn(n,Math.ceil((b[2]*1000-x0)/px)),j0=mx(0,floor((b[1]*1000-y0)/px)),j1=mn(n,Math.ceil((b[3]*1000-y0)/px));
    // In blocks, so that the organs to ask about stay few even where the piece lies aslant in the section.
    for(let bj=j0;bj<j1;bj+=B)for(let bi=i0;bi<i1;bi+=B){
      const ei=mn(i1,bi+B),ej=mn(j1,bj+B);let x=1e9,y=1e9,r=-1e9,l=-1e9,near=false;
      for(const j of [bj,(bj+ej)/2,ej])for(const i of [bi,(bi+ei)/2,ei]){
        bxAt(p,(x0+i*px)/1000,(y0+j*px)/1000);
        x=mn(x,bxX);r=mx(r,bxX);y=mn(y,bxY);l=mx(l,bxY);if(bxD>-B*px-60)near=true}
      if(!near)continue;
      cull((x-m)/1000,(y-m)/1000,(r+m)/1000,(l+m)/1000,px);
      const smp=plane().tsub?sampleS:sample;
      for(let j=bj;j<ej;j++)for(let i=bi;i<ei;i++){
        bxAt(p,(x0+(i+0.5)*px)/1000,(y0+(j+0.5)*px)/1000);
        const c=c01(bxD/soft+0.5),d=bxD;if(c===0)continue;
        smp(bxX,bxY,px);if(bxEmpty())continue;
        // The edge of a section takes up more stain.
        if(rim&&d<42){const e=1+rim*sstep(42,4,d);cR=GL_R*Math.pow(cR/GL_R,e);cG=GL_G*Math.pow(cG/GL_G,e);cB=GL_B*Math.pow(cB/GL_B,e)}
        const k=(j*n+i)*4;
        out[k]=GL_R+(cR-GL_R)*c;out[k+1]=GL_G+(cG-GL_G)*c;out[k+2]=GL_B+(cB-GL_B)*c
      }
    }
  }
}
// The cut that a piece leaves in the section, as a list of points in mm. Above a surface the line stays open.
function bxCut(p){
  const [u0,u1,v0,v1]=bxSpan(p,false),h=p.kind==='block'?0.16:p.kind==='bite'?0.03:0.05,e=0.35,nx=Math.ceil((u1-u0+2*e)/h)+1,ny=Math.ceil((v1-v0+2*e)/h)+1;
  const f=k=>bxEdge(p,u0-e+k%nx*h,v0-e+floor(k/nx)*h),lines=contour(f,nx,ny,u0-e,v0-e,h,(val,st)=>{for(let k=0;k<nx*ny;k+=2)if(val(k)<0&&(val(k-1)>0||val(k+1)>0))st.push(k,k-1,k-nx,k-nx-1)});
  const P=thin(lines.sort((a,b)=>b.length-a.length)[0]||[0,0],0.005),out=[];
  for(let i=0;i<P.length;i+=2)out.push([p.x+P[i]*p.c-P[i+1]*p.s,p.y+P[i]*p.s+P[i+1]*p.c,p.kind==='punch'&&P[i]<-0.5||p.kind==='shave'&&P[i+1]<-0.5||p.kind==='bite'&&P[i]<-0.7]);
  return out
}
// How far a point lies outside the skin (mm), negative inside.
function bxSkin(X,Y){
  const P=plane();let d=sdf(P.body,X,Y);
  if(P.sub)d=subOut(P.sub,X,Y,d);
  for(const L of [P.more,P.apps])if(L)for(const a of L)if((a.sex===undefined||a.sex===gSex)&&X>a.x0-9&&X<a.x1+9&&Y>a.y0-9&&Y<a.y1+9)d=mn(d,sdf(a.sh,X,Y));
  return d
}
// Where an instrument that works from a surface would touch down near (X,Y), no further than `reach` away: a point on the surface and one that lies
// 1 mm deeper, all in mm, or null. The skin is the outline of the body. A lining is where tissue borders on an opening.
function bxSurface(skin,X,Y,reach){
  let inside=null;
  if(skin){
    if(gPl===2)return null;
    inside=(x,y)=>bxSkin(x,y)<0
  }else{
    sectionLevel(16);cull(X-reach-2,Y-reach-2,X+reach+2,Y+reach+2,16);
    const smp=plane().tsub?sampleS:sample;
    inside=(x,y)=>{smp(x*1000,y*1000,16);return gOrg==='Glass'?null:!(cG>247.4&&cR>249.4)}
  }
  // The direction into the wall, from how tissue and opening lie around a point on the border. Along a wall they are on opposite sides, which gives a
  // length of 220 to 440. Glands, small vessels and fat cells give far less.
  const wall=(x,y)=>{
    let u=0,v=0;const s=(skin?1.6:1)/7;
    for(let j=-7;j<=7;j++)for(let i=-7;i<=7;i++)if(i*i+j*j<=49){const q=inside(x+i*s,y+j*s);if(q===true){u+=i;v+=j}else if(q===false){u-=i;v-=j}}
    const l=hyp(u,v);
    return l<150?null:[x,y,x+u/l,y+v/l]
  };
  // Walk outwards along rays. The first border that is a wall is the one that is meant.
  const n=64,step=skin?0.25:0.1,was=new Array(n).fill(inside(X,Y)),tried=[];
  for(let r=step;r<=reach;r+=step)for(let i=0;i<n;i++){
    const c=cos(TAU*i/n),s=sin(TAU*i/n),q=inside(X+r*c,Y+r*s),old=was[i];was[i]=q;
    if(q===null||old===null||q===old)continue;
    let a=r-step,b=r;
    for(let k=0;k<6;k++){const t=(a+b)/2;if(inside(X+t*c,Y+t*s)===old)a=t;else b=t}
    const x=X+b*c,y=Y+b*s;
    if(tried.some(p=>hyp(p[0]-x,p[1]-y)<0.35))continue;
    const w=wall(x,y);
    if(w)return w;
    tried.push([x,y]);if(tried.length>90)return null
  }
  return null
}
