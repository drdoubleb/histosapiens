// In a honeycomb field the spaces share thick scarred walls. Fit large
// spaces first, then smaller profiles in the gaps. Reserve both discs
// of each native bronchiole and artery pair before placing the spaces.
const HONEY='UIP · ';
function honeyFit(cx,cy,a,b,seed,o){
  const cols=Math.ceil(2*a/1300),bins=[],sites=[];
  for(let i=floor((cx-a-1400)/5200);i<=(cx+a+1400)/5200;i++)
    for(let j=floor((cy-b-1400)/5200);j<=(cy+b+1400)/5200;j++){
      const h=h2(i,j,92);if(h>=0.78)continue;
      const z=hi(i,j,91),x=5200*(i+0.5+((z&65535)/65536-0.5)*0.85)-cx,
        y=5200*(j+0.5+((z>>>16)/65536-0.5)*0.85)-cy,r=190+430*h,l=1.55*r+6;
      sites.push({x,y,r},{x:x+l*cos(70*h),y:y+l*sin(70*h),r:0.55*r})
    }
  // Walk the banks of the long airways too, leaving room for the
  // bronchiolar musculature and the outside of each cartilage plate.
  for(const e of o.air.edges){
    const x=e.x*1000*o.air.sign-cx,y=e.y*1000-cy;
    if(abs(x)>a+2000+abs(e.dx*1000)||abs(y)>b+2000+abs(e.dy*1000))continue;
    const count=Math.ceil(e.l/0.33);
    for(let j=0;j<count;j++){
      const t=j/count;
      sites.push({x:x+e.dx*t*1000*o.air.sign,y:y+e.dy*t*1000,r:130+395*(e.r+e.dr*t)})
    }
  }
  const first=sites.length;
  for(let i=0;i<420;i++){
    const x=a*(2*h2(i,1,seed)-1),y=b*(2*h2(i,2,seed)-1);
    let r=mn((1-hyp(x/a,y/b))*mn(a,b),740+(1-i/420)*1060*h2(i,3,seed));
    for(const p of sites)r=mn(r,hyp(p.x-x,p.y-y)-p.r);
    if(r>1160-491*sstep(0,250,i))sites.push({x,y,r})
  }
  // Truncate each radial profile against the supporting planes of the
  // field edge and the neighbouring discs. Smooth into a periodic spline
  // and measure its perimeter once, to keep the same cells around a fold.
  for(let i=first;i<sites.length;i++){
    const p=sites[i],cuts=[],sd=p.sd=hi(i,0,seed),phase=TAU*h2(i,5,seed),
      gap=165+97*h2(i,6,seed),radii=p.rad=new Float32Array(64),arc=p.arc=new Float32Array(65);
    for(let j=0;j<sites.length;j++)if(j!==i){
      const q=sites[j],u=q.x-p.x,v=q.y-p.y,d=hyp(u,v);
      if(d-q.r<2.4*p.r)cuts.push({u:u/d,v:v/d,h:j<first?d-q.r-233:(d+p.r-q.r)/2-gap})
    }
    for(let j=0;j<32;j++){
      const u=cos(j*TAU/32),v=sin(j*TAU/32);
      cuts.push({u,v,h:hyp(a*u,b*v)-p.x*u-p.y*v-310})
    }
    let maximum=0;
    for(let j=0;j<64;j++){
      const t=j*TAU/64,u=cos(t),v=sin(t);
      let r=p.r*1.38;
      for(const q of cuts){const w=q.u*u+q.v*v;if(w>0)r=mn(r,q.h/w)}
      r*=0.938+0.039*sin(5*t+phase)+0.042*cos(8*t-phase)+0.023*sin(13*t+4*phase);
      radii[j]=r;maximum=mx(maximum,r)
    }
    let last=0;
    for(let j=-1;j<64;j++){
      const r=(radii[(j+63)&63]+4*radii[j&63]+radii[(j+1)&63])/6;
      if(j>=0)arc[j+1]=arc[j]+hyp(last-r,0.049087*(last+r));
      last=r
    }
    p.n=Math.round(arc[64]/7.92);
    // Retained secretions vary in depth and orientation between spaces.
    const angle=2.2*(h2(sd,2,4200)-0.5),level=h2(sd,1,4200);
    p.c=cos(angle);p.s=sin(angle);
    p.level=p.r*(level>0.65?0.64-1.74*(level-0.65):1.33);
    const w=p.w=maximum+235;
    for(let j=floor((p.y+b-w)/1300);j<=(p.y+b+w)/1300;j++)
      for(let k=floor((p.x+a-w)/1300);k<=(p.x+a+w)/1300;k++){
        if(k<0||k>=cols||j<0)continue;
        const index=k+cols*j;
        (bins[index]||(bins[index]=[])).push(p)
      }
  }
  const f={cols,bins,cx,cy,a,b};
  o.honey.set(seed,f);return f
}
function uipHoney(x,y,px,cx,cy,a,b,seed,o){
  const u=x-cx,v=y-cy;
  if(hyp(u/a,v/b)>=1)return false;
  if(!o.honey){o.honey=new Map();retainGeometry('uip',()=>{o.honey=null})}
  let f=o.honey.get(seed);
  if(!f||cx!==f.cx||cy!==f.cy||a!==f.a||b!==f.b)f=honeyFit(cx,cy,a,b,seed,o);
  const bin=f.bins[floor((u+a)/1300)+f.cols*floor((v+b)/1300)];
  if(!bin)return false;
  for(const p of bin){
    const X=u-p.x,Y=v-p.y,g=honeyDepth(X,Y,p);
    if(g>120)continue;
    honeyWall(x,y,px,g,honeyArc,honeyHeight,p,X,Y);return true
  }
  return false
}
// Project a point onto the gently scalloped border of one cyst. The same
// projection tests whole inflammatory cells for enough space in the wall.
let honeyArc=0,honeyHeight=0;
function honeyDepth(X,Y,p){
  const r=hyp(X,Y);if(r>=p.w)return 1e9;
  const z=atan2(Y,X)*64/TAU+64,i=floor(z),j=i&63,t=z-i,k=1-t,h=p.rad,
    r0=h[j],r1=h[(j+1)&63],l=(h[(j+63)&63]-2*r0+r1)*k,q=(r0-2*r1+h[(j+2)&63])*t,
    R=mix(r0,r1,t)+(k*l+t*q)/6,slope=(r1-r0+(q-l)*0.5)*64/TAU,
    ratio=slope/R,d=(r-R)/sqrt(1+ratio*ratio);
  if(d>131)return 1e9;
  honeyArc=mix(p.arc[j],p.arc[j+1],t)+ratio*d;
  const th=TAU*honeyArc/p.arc[64];
  honeyHeight=17.4+2.7*sin(15*th)+2.6*cos(6*th);
  return d+5.1*sin(18*th)+3.5*cos(26*th+2)+1.5*sin(42*th+2)
}
function honeyInfiltrate(x,y,g){
  return sstep(95,35,g)*(0.14+0.67*sstep(0.35,0.67,vnoise(x/176,y/159,4205)))
}
function honeyWall(x,y,px,g,s,height,p,X,Y){
  // A single pixel can straddle the lumen, the lining and its supporting
  // collagen. Include each layer in proportion to the width it occupies.
  const size=mn(px,162);
  if(px>=6&&g> -size/2&&g<height+2+size/2){
    const wall=aa(g-height-2,size),air=aa(-g,size),lining=bandC(g,0,height,size),
      mucus=air*sstep(-48,47,honeyPool(x,y,p,X,Y));
    gLab=HONEY+(g<0?(mucus>air/2?'luminal mucus':'honeycomb space'):
      g<height?'bronchiolar metaplasia':g<height+2?'basement membrane':'honeycomb wall');
    oE+=0.025*air+0.18*mucus+0.426*lining+0.72*(1-wall-air-lining)
      +wall*(0.61-0.13*sstep(106,35,g));
    oH+=0.091*mucus+0.237*lining+wall*(FIBH+0.18*honeyInfiltrate(x,y,g)*sstep(height+7,height+13,g));
    return
  }
  if(g>=height+2){
    gLab=HONEY+'honeycomb wall';
    const w=det(px,1.6,5),base=oH;
    fibro(x,y,px,0.61-0.13*sstep(106,35,g),4150);
    let H=0;
    if(w){
      if(vF<8.5&&oH>base+FIBH){
        const d=honeyDepth(X-vDx,Y-vDy,p);
        if(d<honeyHeight+13||honeyInfiltrate(x-vDx,y-vDy,d)>0.36)oH=base+FIBH*(1-w)
      }
      voro(x,y,10.8,0.55,4206);
      if(vF<6){
        const i=vI,j=vJ,d=honeyDepth(X-vDx,Y-vDy,p);
        if(d>honeyHeight+10&&h2(i,j,4207)<honeyInfiltrate(x-vDx,y-vDy,d)){
          const fit=cellInr(i,j,10.8,0.55,4206);
          if(fit>4.45&&h2(i,j,4208)<0.23){
            H=plasmaCell(vDx,vDy,px,w,fit,h2(i,j,4209)*TAU);
            if(gLab==='Plasma cell')gLab=HONEY+'plasma cell'
          }else{
            const r=mn(fit,2.35+0.36*h2(i,j,4209));
            H=nucl(vDx,vDy,r,r*0.95,1,0,px,2.41,0.12);
            if(nM>0.5)gLab=HONEY+'lymphocyte'
          }
        }
      }
    }
    oH+=mix(0.18*honeyInfiltrate(x,y,g)*sstep(height+7,height+13,g),H,w);
    return
  }
  if(g< -5.5){honeyLumen(x,y,px,g,p,X,Y);return}
  if(g>=height){gLab=HONEY+'basement membrane';oE+=0.72;return}
  const sd=p.sd,q=s*p.n/p.arc[64],k=floor(q),i=(k+p.n)%p.n,u=(q-k-0.5)*7.92,
    c=h2(i,1,sd),b=h2(i,2,sd),gob=c<0.18;
  if(g<0){
    honeyLumen(x,y,px,g,p,X,Y);
    if(c>0.34){
      const a=aa(g+4.1+0.57*sin(q*TAU*3)+0.92*(b-0.5),px);
      if(a>0.5)gLab=HONEY+'cilia';
      oE+=a*(0.134+0.112*det(px,0.2,0.7)*sin(q*TAU*10+(1.2*b-0.46)*g))
    }
    return
  }
  gLab=HONEY+'bronchiolar metaplasia';
  const w=det(px,1.5,6);
  const z=g/height,cm=gob?aa(3.4*(1-hyp(u/3.42,(z-0.33)/0.294)),px):0,
    yN=g-(gob?height-3.54:height*(0.53+0.17*b)),
    h=nucl(u+0.73*(b-0.5)+yN*(c-0.61)*0.23,yN,gob?2.72:2.26,gob?1.84:3.52,1,0,px,1.91,0.33);
  if(cm>0.5)gLab=HONEY+'goblet cell';
  oE+=mix(0.428,0.474-0.368*cm+0.103*line(3.96-abs(u),0.17,px)+0.13*line(g-0.63,0.52,px),w);
  oH+=mix(0.237,0.059+0.076*cm+0.037*b+h*(1-0.19*sstep(0.25,2.5,px)),w)
}
function honeyPool(x,y,p,X,Y){
  return X*p.s+Y*p.c-p.level+67*sin(x/128)+158*(vnoise(x/311,y/238,4201)-0.5)
}
function honeyLumen(x,y,px,g,p,X,Y){
  const pool=honeyPool(x,y,p,X,Y),mucus=sstep(-48,47,pool),w=det(px,2,12);
  gLab=HONEY+(mucus>0.5?'luminal mucus':'honeycomb space');
  let e=0.025+0.172*mucus,h=0.069*mucus;
  if(mucus>0&&px<17){
    const f=Y*p.c+X*p.s+11*sin(x/74)+9*sin(y/59);
    e+=mucus*0.118*det(px,5,17)*(vnoise(x/42,f/6,4202)-0.5)
  }
  if(w&&pool> -46&&g< -8){
    voro(x,y,23.6,0.6,4203);
    if(vF<11&&h2(vI,vJ,4204)<0.25&&honeyPool(x-vDx,y-vDy,p,X-vDx,Y-vDy)> -6&&
        honeyDepth(X-vDx,Y-vDy,p)< -25){
      const a=TAU*h2(vI,vJ,4205),r=mn(9.34,cellInr(vI,vJ,23.6,0.6,4203)),d=mn(r-4,2.5),
        m=aa(r-vF,px),k=nucl(vDx-d*cos(a),vDy-d*sin(a),3.64,2.81,cos(a),sin(a),px,1.84,0.6);
      e+=w*m*(0.18+0.23*speck(x*0.34+y*0.23,y*0.34-x*0.23));h+=w*(0.073*m+k);
      oK+=w*m*0.29*sstep(0.74,0.95,vnoise(x*0.71-y*0.39,y*0.71+x*0.39,4204));
      if(m>0.5)gLab=HONEY+'alveolar macrophage'
    }
  }
  oE+=e+0.008*mucus*(1-w);oH+=h+0.022*mucus*(1-w)
}
