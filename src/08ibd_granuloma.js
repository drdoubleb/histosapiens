// A small, non-necrotizing granuloma away from damaged crypts. The rim
// blends into the underlying inflammatory infiltrate. Each seed gives a
// different outline and an odd seed includes a giant cell in the section.
function ibdGranDepth(u,v,key){
  return 97-hyp(0.94*u+0.24*v,v*1.15)+
    66*(vnoise(u/56,v/52,key)-0.5)+26*(vnoise(u/21,v/23,key+1)-0.5)
}
function ibdGiantEdge(u,v,key){
  return 22-hyp(u-26+(v+15)*0.27,(v+15)*1.15)+
    5.5*(vnoise(u/8,v/9,key)-0.5)+2.5*(vnoise(u/4,v/3,key+1)-0.5)
}
// Several vesicular nuclei crowded towards one pole in shared cytoplasm.
const ibdGiantGroup=[[-11,9],[-4,12],[4,10],[12,5],[15,-3],[10,-10],[3,-13],[4,1],[-4,4]];
function ibdGranuloma(x,y,px,cx,cy,seed){
  const u=x-cx,v=y-cy,key=8840+seed*32;
  if(u*u+v*v>190*190)return false;
  const depth=ibdGranDepth(u,v,key),cover=sstep(-28,9,depth)*sstep(190,166,hyp(u,v))*detL(px,51,232);
  if(!cover&&(px>=5.6||depth< -55))return false;
  const variation=vnoise(u/42,v/49,key+2),rim=sstep(56,-10,depth),
    w=det(px,1.1,5.6),giant=seed&1,edge=giant?ibdGiantEdge(u,v,key+3):-100;
  let e=0.434-0.133*rim+0.113*(variation-0.5),h=0,opacity=cover,part='Non-necrotizing granuloma';
  if(w){
    voro(u,v,10.7,0.81,key+5);
    const p=u-vDx,q=v-vDy,i=vI,j=vJ,z=h2(i,j,key+6),
      center=ibdGranDepth(p,q,key),outer=sstep(56,-10,center),
      lymph=z<0.085+outer*(0.40+0.64*vnoise(p/42,q/49,key+2)),
      free=cellInr(i,j,10.7,0.81,key+5),
      r=mn(free,lymph?3.31:4.45+1.47*h2(i,j,key+7));
    if(free>2.16&&z<0.87+0.12*outer&&(!giant||ibdGiantEdge(p,q,key+3)< -r)){
      // Decide membership at the nuclear center, allowing intact
      // peripheral lymphocytes to spill into the adjacent wall.
      if(lymph){
        h=nucl(vDx,vDy,r,0.94*r,1,0,px,2.51,0.15);
        if(vF<r+0.74)part='Lymphocyte'
      }else{
        // Small streams of histiocytes with indistinct cytoplasmic borders.
        const a=5.1*vnoise(p/56,q/45,key+8)+1.76*(h2(i,j,key+9)-0.5),
          l=vDx*cos(a)+vDy*sin(a),b=vDy*cos(a)-vDx*sin(a),
          t=h2(i,j,key+10),bend=(t-0.5)*0.22;
        h=nucl(l,b+bend*(l*l-5),r,mn(0.84*r,2.26+0.81*t),1,0,px,1.71+0.4*z,0.77);
        if(r>3.7&&t>0.46)h+=1.08*aa(0.68-hyp(l-1,b),px)*det(px,0.47,1.22);
        if(vF<r+1.7)part='Epithelioid histiocyte'
      }
      const use=sstep(-23,-14,center)*sstep(180,164,hyp(p,q));
      opacity=mix(cover,use,sstep(r+2,r-1,vF)*w);
      const body=aa((lymph?4.4:r+3.8)-vF+1.3*(vnoise(u/2,v/2,key+15)-0.5),1.2+px);
      e+=(lymph?-0.088:0.071)*body*w
    }
    e+=w*(0.15*(z-0.5)*sstep(6.5,1,vF)+0.24*(vnoise(u/7,v/5,key+11)-0.5)+0.079*speck(u/1.8,v/1.8))
  }
  // Match transmitted light averaged over the resolved aggregate.
  e-=0.018*(1-w);
  h=0.043+mix(0.197+0.068*rim,h,w)-0.117*w*(1-w)-
    0.016*sstep(0.38,1.19,px)*det(px,1.2,3.8);
  if(edge> -10){
    const c=aa(edge,px+1.3)*detL(px,5,31),a=TAU*h2(seed,0,key+12),
      dx=u-26+(v+15)*0.27,dy=(v+15)*1.15,X=dx*cos(a)+dy*sin(a),Y=dy*cos(a)-dx*sin(a);
    let n=0;
    if(w)for(let k=0;k<ibdGiantGroup.length;k++){
      const pos=ibdGiantGroup[k],t=h2(seed,k,key+13);
      if(k>6&&t<0.4)continue;
      const b=2.8*t;
      n=mx(n,nucl(X-pos[0]+1.72*(t-0.5),Y-pos[1],3.63+0.66*t,2.91,cos(b),sin(b),px,2.06,0.58))
    }
    h=mix(h,0.045+mix(0.201,n,w),c);
    e=mix(e,0.721+0.31*(vnoise(u/9,v/8,key+14)-0.5)+0.13*secDetail*speck(u/2,v/2),c);
    if(c>0.5)part='Multinucleated giant cell'
  }
  oE=mix(oE,e,opacity);oH=mix(oH,h,opacity);oR*=1-opacity;
  oY=mix(oY,0.019*(1-w),opacity);
  if(opacity<=0.5)return false;
  gLab=part;
  return true
}
