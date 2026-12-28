// A second trimester villous tree in section. Branches crossing the plane
// give small isolated profiles. Oblique cuts catch a stem and several
// daughter branches together, under one continuous mantle of trophoblast.
// Every location, including a cell centre, sees the same outer contour.
//
// Cache the disks which can reach each 114 um square. The main branch has
// radius at most 66, each daughter extends by less than 103 more, and the
// surface and edge filter reach less than 40 um beyond that. Only the two
// adjacent rows on either side can contribute. The coarser lattice carries
// the much larger stem villi. At most 25 triples and 4 stems per square.
let villusSites=null;
function villusPatch(ix,iy,k){
  const a=villusSites,ox=114*(ix+0.5),oy=114*(iy+0.5);
  a[k]=ix;a[k+1]=iy;let t=k+3;
  for(let j=iy-2;j<=iy+2;j++)for(let i=ix-2;i<=ix+2;i++){
    const h=hi(i,j,8150),x=114*(i+0.07+0.86*(h&65535)/65536),y=114*(j+0.07+0.86*(h>>>16)/65536);
    const lush=vnoise(x/526,y/491,8151),size=h2(i,j,8152),r=23+33*size+10*lush;
    if(h2(i,j,8153)>0.76+0.33*lush)continue;
    const limit=hyp(mx(0,abs(x-ox)-57),mx(0,abs(y-oy)-57))-40;
    if(limit<r){a[t++]=x;a[t++]=y;a[t++]=r}
    if(limit>2.6*r)continue;
    const f=h2(i,j,8154),n=f<0.44?0:f<0.83?1:2;
    for(let m=0;m<n;m++){
      const th=TAU*h2(i,j,8155+m),d=r*(0.74+0.93*h2(i,j,8157+m)),
        u=x+d*cos(th),v=y+d*sin(th),b=r*(0.46+0.43*h2(i,j,8159+m));
      if(abs(u-ox)<97+b&&abs(v-oy)<97+b){a[t++]=u;a[t++]=v;a[t++]=b}
    }
  }
  a[k+2]=t;
  const i0=floor((ox-300)/823),j0=floor((oy-300)/823);
  for(let j=j0;j<=j0+1;j++)for(let i=i0;i<=i0+1;i++){
    const h=hi(i,j,8161),x=823*(i+0.19+0.62*(h&65535)/65536),y=823*(j+0.19+0.62*(h>>>16)/65536),
      r=78+118*h2(i,j,8162);
    if(h2(i,j,8195)<0.14)continue;
    if(abs(x-ox)<97+r&&abs(y-oy)<97+r){a[t++]=x;a[t++]=y;a[t++]=r}
  }
  a[k+243]=t
}
let vilStem=0;
function villusDepth(x,y){
  const i=floor(x/114),j=floor(y/114),k=((i+17*j)&31)*244;
  if(!villusSites)villusSites=new Float64Array(32*244).fill(NaN);
  const a=villusSites;
  if(a[k]!==i||a[k+1]!==j)villusPatch(i,j,k);
  const end=a[k+243];
  let top=-36,second=-36,stem=-36;
  for(let l=k+3;l<end;l+=3){
    const d=a[l+2]-hyp(x-a[l],y-a[l+1]);
    if(l>=a[k+2]&&d>stem)stem=d;
    if(d>top){second=top;top=d}else if(d>second)second=d
  }
  vilStem=stem;
  if(top<-34)return top;
  const curve=mx(0,17-top+second);
  return top+curve*curve/68+15*(vnoise(x/36,y/39,8163)-0.5)
    +4.1*speck(x/12,y/13)+0.74*speck(y/3.1+22,x/3.3)
}

// Most maternal erythrocytes have drained from this specimen. Irregular
// pools of residual blood lie outside the continuous syncytial surface.
function placentalBlood(x,y,px,free=false){
  const dense=sstep(0.44,0.86,vnoise(x/167,y/175,8164));
  gLab='Intervillous space';
  const w=det(px,0.88,4.8);
  let red=0;
  if(w){
    voro(x,y,7.98,0.63,8165);
    if(vF<4.7){
      const u=x-vDx,v=y-vDy;
      if(h2(vI,vJ,8166)<0.025+0.51*sstep(0.44,0.86,vnoise(u/167,v/175,8164))&&
         (!free||villusDepth(u,v)<-3.85)){
        const r=mn(3.59,cellInr(vI,vJ,7.98,0.63,8165)+0.41);
        red=redFree(vDx,vDy,px,r,hi(vI,vJ,8167));
        if(red*w>0.32)gLab='Intervillous space · maternal red blood cell'
      }
    }
  }
  oE+=0.019+0.024*dense;
  oR+=mix(0.008+0.17*dense,1.93*red,w)
}

// Neighbouring samples often belong to the same nucleus or vessel.
// Keep the depth, orientation and vessel fit at each lattice centre.
// Free villi have the same contours in all sections. Anchoring villi
// share the same base in all three lesions. Keep the two deeper
// surfaces separate, including when returning to a previously drawn tile.
let vilNuclei=null;
function villusBank(surface){return surface===villusDepth?0:surface.invasive?(pathOn('percreta')?4:3):(pathOn('placenta')||pathOn('chorioamnionitis'))?1:2}

// At the margin a single eosinophilic syncytium contains irregularly
// spaced groups of dark nuclei. Separate pale cytotrophoblasts interrupt
// its inner margin. Test each candidate at its own centre and align its
// long axis with the surface, even on a small projecting bud.
function villusMantle(x,y,px,depth,surface,cap){
  const thick=7.6+4.3*speck(x/24,y/22),w=det(px,1.14,5.38);
  let hn=0,pale=0,cn=0,marker=0;
  if(w){
    voro2(x,y,5.97,0.68,8168);
    if(!vilNuclei)vilNuclei=new Float64Array(5*128*6).fill(NaN);
    const a=vilNuclei,bank=128*villusBank(surface);
    for(let j=0;j<2;j++){
      const dx=j?wDx:vDx,dy=j?wDy:vDy;
      if(dx*dx+dy*dy>35)continue;
      const i=j?wI:vI,k=j?wJ:vJ,b=6*(bank+((i+17*k)&127)),kind=h2(i,k,8169);
      if(a[b]!==i||a[b+1]!==k){
        const h=hi(i,k,8168),cx=5.97*(i+0.5+0.68*((h&65535)/65536-0.5)),
          cy=5.97*(k+0.5+0.68*((h>>>16)/65536-0.5)),d=surface(cx,cy),m=7.6+4.3*speck(cx/24,cy/22);
        a[b]=i;a[b+1]=k;a[b+2]=0;
        const inner=d>m-0.3;
        if(d>=2.64&&d<=m+5.1&&(inner?d>=m+1.1&&kind<=0.30:kind<=0.92+0.40*speck(cx/26+51,cy/24))){
          const ang=atan2(surface(cx+1.9,cy)-d,d-surface(cx,cy+1.9))+0.69*(h2(i,k,8170)-0.5);
          a[b+2]=inner?2:1;a[b+3]=cos(ang);a[b+4]=sin(ang)
        }
        a[b+5]=m
      }
      if(cap){
        // Near a plate lacking a normal, use continuous coverage of the
        // syncytial layer. A hard decision by depth would cut a nucleus.
        const cover=sstep(0.09,2.66,depth)*sstep(a[b+5]+1.93,a[b+5]-1.1,depth);
        if(cover&&kind<0.70){
          const turn=TAU*h2(i,k,8170);
          hn=mx(hn,cap*cover*nucl(dx,dy,2.82,2.21,cos(turn),sin(turn),px,2.33,0.22))
        }
      }
      if(!a[b+2])continue;
      const inner=a[b+2]===2,c=a[b+3],s=a[b+4],q=h2(i,k,8171),z=h2(i,k,8172);
      if(inner){
        const cell=aa((1-hyp((dx*c+dy*s)/5.71,(dy*c-dx*s)/4.79))*4.79,px+0.5);
        if(cell*(1-cap)>pale)pale=cell*(1-cap);
        const n=nucl(dx,dy,3.04+0.83*q,2.42+0.6*z,c,s,px,1.53+0.42*z,0.76);
        if(stainMode==='p57')marker=mx(marker,nM*(0.85+0.14*q)*(1-cap));
        cn=mx(cn,n*(1-cap))
      }else{
        const n=nucl(dx,dy,2.49+1.03*q,1.72+0.78*z,c,s,px,2.02+0.51*z,0.14+0.29*q);
        hn=mx(hn,n*(1-cap))
      }
    }
  }
  const q=aa(thick-depth,px+1.05),lip=line(abs(depth-0.61),0.57,px+0.37),m=mx(mx(q,pale*w),c01((hn+cn)*w*2));
  if(m>0){
    const grain=secDetail*(0.115*speck(x/4.6,y/4.1)+0.061*speck(y/1.1,x/1.3));
    const stain=mix(0.461,0.087+mx(hn,cn),w),pink=mix(0.508,0.765-0.49*pale+grain,w);
    oH=mix(oH,stain,m);oE=mix(oE,pink,m);oR*=1-m;
    if(m>0.5)gLab=pale*w>0.5&&cn>=hn?'Villous cytotrophoblast':'Syncytiotrophoblast'
  }
  // In normal villi p57 labels the individual cytotrophoblast nuclei
  // beneath the negative syncytium. Retain their mean as they resolve.
  if(stainMode==='p57')oMarker=mix(oMarker,cn>=hn?marker*w:0,m)
    +(1-w)*0.19*line(abs(depth-10.7),2,px);
  oE+=0.24*lip+0.094*line(abs(depth-thick-0.9),0.4,px+0.45)
}

// Each fitted vessel records lattice indices, absolute centre, axes,
// orientation, outer coat and two cell traits.
let vilFits=null;
function vilFit(x,y,surface,large){
  const pitch=large?97:21.6,seed=large?8178:8183,jit=large?0.62:0.59;
  voro(x,y,pitch,jit,seed);
  const i=vI,j=vJ,z=h2(i,j,seed+1);
  if(vF>(large?53:17)||(!large&&z>0.64))return -1;
  if(!vilFits)vilFits=new Float64Array(5*128*11).fill(NaN);
  const f=vilFits,k=(128*villusBank(surface)+((i+j*17)&63)+(large?64:0))*11;
  if(f[k]===i&&f[k+1]===j)return f[k+4]?k:-1;
  f[k]=i;f[k+1]=j;f[k+4]=0;
  const hash=hi(i,j,seed),u=pitch*(i+0.5+jit*((hash&65535)/65536-0.5)),
    v=pitch*(j+0.5+jit*((hash>>>16)/65536-0.5)),
    dep=surface(u,v);
  if(large?dep<48:dep>41&&z>0.27)return -1;
  const room=mn(cellInr(i,j,pitch,jit,seed)-0.33,0.83*(dep-(large?12:8.6)));
  if(room<(large?23:5.4))return -1;
  const q=h2(i,j,seed+2),ang=PI*h2(i,j,seed+3),c=cos(ang),s=sin(ang),
    wall=large?4.8+6.6*q:1.04,
    a=mn(room,large?29+17*z:6.7+8.7*z)-wall,b=a*(0.55+0.44*q);
  if(b<3.43)return -1;
  if(!large&&vilClear(u,v,surface,true)<a+wall+0.36)return -1;
  f[k+2]=u;f[k+3]=v;f[k+4]=a;f[k+5]=b;f[k+6]=c;f[k+7]=s;
  f[k+8]=wall;f[k+9]=q;f[k+10]=z;
  return k
}
function vilClear(x,y,surface,large){
  const k=vilFit(x,y,surface,large);
  if(k<0)return 1e6;
  const f=vilFits,dx=x-f[k+2],dy=y-f[k+3],a=f[k+4],b=f[k+5],c=f[k+6],s=f[k+7];
  return (hyp((dx*c+dy*s)/a,(dy*c-dx*s)/b)-1)*b-f[k+8]
}

// Loose, cellular villous stroma. Large stem profiles have a more
// collagenous core. Pale, plump stromal cells alternate with thinner
// spindle nuclei and occasional larger macrophages with clear cytoplasm.
function villusStroma(x,y,px,depth,stem,surface){
  const dense=stem?sstep(12,64,depth):0,w=det(px,1,6.2);
  let hn=0,cell=0;
  if(w){
    voro(x,y,10.2,0.7,8173);
    const i=vI,j=vJ,dx=vDx,dy=vDy,cx=x-dx,cy=y-dy;
    if(vF<6.5&&h2(i,j,8174)<0.76){
      const dep=surface(cx,cy);
      if(dep>13.9&&h2(i,j,8174)<0.76-0.19*sstep(24,63,dep)){
        const room=mn(vilClear(cx,cy,surface,false),vilClear(cx,cy,surface,true)),
          q=h2(i,j,8175),big=q<0.077&&room>5.6,a=PI*h2(i,j,8176),
          z=h2(i,j,8177),c=cos(a),s=sin(a),u=c*dx+s*dy,v=c*dy-s*dx;
        const space=mn(room-0.2,cellInr(i,j,10.2,0.7,8173)),rad=mn(space,3.53+1.23*z);
        if(rad>2.25){
          hn=nucl(u+0.32*speck(x/3,y/3),v+(big?0.65-0.1*u*u:0.042*u*u),rad,
            rad*(big?0.78:0.32+0.37*q),1,0,px,big?1.54:1.72+0.47*z,big?0.77:0.23+0.25*q);
          if(stainMode==='p57'&&!big)oMarker=nM*(0.85+0.14*z);
          cell=big?-aa(mn(space,6.4)-hyp(u,v),px):aa(mn(space,4.7)-hyp(u,v*1.67),px);
          if(cell< -0.5)gLab='Villous stroma · Hofbauer cell'
        }
      }
    }
  }
  const grain=secDetail*(0.15*speck(x/8.5,y/8.4)+0.118*speck(y/3,x/3.2)+0.125*speck(x/24+22,y/24));
  oE+=0.248+0.197*dense+grain+w*cell*0.135;
  oH+=0.043+mix(0.094,hn,w)
}

// Blood remains in fetal vessels. Each endothelium and its lumen share
// a contour, and the red cells fit within it. Stem vessels have a wider
// lumen and a smooth-muscle coat.
function villusVessel(x,y,px,surface,large){
  const k=vilFit(x,y,surface,large);
  if(k<0)return false;
  const f=vilFits,i=f[k],j=f[k+1],dx=x-f[k+2],dy=y-f[k+3],a=f[k+4],b=f[k+5],c=f[k+6],s=f[k+7],
    wall=f[k+8],q=f[k+9],z=f[k+10],u=dx*c+dy*s,v=dy*c-dx*s,
    r=(hyp(u/a,v/b)-1)*b+0.64*speck(x/4.64+32,y/4.52),
    body=aa(wall-r,px+0.51),lumen=aa(-r,px+0.52);
  if(body<=0)return false;
  const w=det(px,1.05,5.3);
  let nucleus=0,red=0;
  if(w){
    if(q<0.84||large){
      const off=large?abs(v):v;
      nucleus=nucl(u,off-b+0.72+0.045*u*u,mn(4.1,0.77*a),1.33+0.49*z,1,0,px,2.06,0.32)
    }
    if(lumen&&z>0.076){
      if(large){
        voro(x,y,6.97,0.47,8188);
        if(hyp((u-vDx*c-vDy*s)/a,(v-vDy*c+vDx*s)/b)<1-3.45/b&&h2(vI,vJ,8189)<0.86)
          red=redFree(vDx,vDy,px,mn(3.53,cellInr(vI,vJ,6.97,0.47,8188)+0.16),hi(vI,vJ,8190))
      }else{
        const pair=a>7.21&&b>4.6,yy=v+0.66,xx=pair?u+(u<0?3.32:-3.32):u;
        red=redCut(xx,yy,px,mn(pair?3.31:3.55,b-0.71),hi(i,j,8187+(u<0&&pair?2:0)),0.98);
        if(b>7.55&&q>0.51)red=mx(red,redFree(u,v-4.12,px,3.17,hi(i,j,8191)))
      }
    }
    if(large&&r>0){
      const arc=atan2(v/b,u/a)*b;
      nucleus=mx(nucleus,wallRow(arc/b,b,Math.round(TAU*b/16),r-wall*0.57,0.12*wall,5.2,1.2,px,1.71,0.26,i*1523+j,0.92))
    }
  }
  const space=lumen*(1-c01(2*nucleus)),rim=line(abs(r-0.55),0.61,px+0.35);
  oE=mix(oE,mix(large?0.64:0.55,0.054,space)+0.14*rim,body);
  oH=mix(oH,0.062-0.055*space+mix(0.066,nucleus,w),body);
  oR=mix(oR,space*mix((large?0.46:0.49)*sstep(0.06,0.11,z),1.99*red,w),body);
  if(stainMode==='p57')oMarker*=1-body;
  if(body>0.5)gLab=large?'Stem villus · fetal vessel':'Fetal capillary';
  if(space*red*w>0.42)gLab=large?'Fetal vessel · red blood cell':'Fetal capillary · red blood cell';
  if(nucleus*w>0.53&&r<1.72)gLab='Fetal endothelium';
  return body>0.5
}

// The surface function gives depth within this villus at any position.
function placentalVillus(x,y,px,depth,stem,surface,cap=0){
  gLab=stem?'Stem villus · stroma':'Chorionic villus · stroma';
  const w=detL(px,1.75,12),big=detL(px,7,29);
  if(w){
    villusStroma(x,y,px,depth,stem,surface);
    if(depth>4.1)villusVessel(x,y,px,surface,false)
  }
  if(stainMode==='p57')oMarker=mix(0.058,oMarker,det(px,1,6.2));
  if(w<1){
    oE=mix(stem?0.351:0.23,oE,w);oH=mix(0.133,oH,w);oR=mix(0.054,oR,w)
  }
  if(big&&depth>7){
    const e=oE,h=oH,r=oR;
    villusVessel(x,y,px,surface,true);
    if(big<1){oE=mix(e,oE,big);oH=mix(h,oH,big);oR=mix(r,oR,big)}
  }
  if(cap&&depth<16){
    const edge=cap*sstep(16,7,depth);
    oE=mix(oE,0.29,edge);oH=mix(oH,0.071,edge);oR*=1-edge
  }
  if(depth<18+px*0.5)villusMantle(x,y,px,depth,surface,cap)
  // Partly resolved dark nuclei darken the field when spread over a
  // pixel. Match the mean light of the resolved section through this band.
  const fog=sstep(0.34,1.66,px)*det(px,2.6,6);
  if(fog){oH*=1-0.112*fog;oE*=1-0.063*fog}
}

function placentalVilli(x,y,px,clearance=1e6,surface=null){
  const detail=detL(px,8,62);
  if(detail){
    // Mold the free surface round the plate or an adjacent anchoring
    // villus. The intervillous space persists between the two surfaces.
    const raw=villusDepth(x,y),stem=vilStem>0,
      gap=surface?clearance:clearance<272?clearance-8-21*vnoise(x/46,y/43,8194):1e6,
      depth=gap<raw+34?sMin(raw,gap,34):raw;
    if(depth>0)placentalVillus(x,y,px,depth,stem,surface||villusDepth,surface?0:sstep(0,3.8,raw-depth));
    else{
      placentalBlood(x,y,px,raw<=0);
      if(gap<raw+34)oR*=sstep(0,3.95,-depth)
    }
  }
  if(px>3&&px<47){
    // Integrate unresolved red cells and crowded nuclei over the same
    // areas as the fine field. Conserve their mean transmitted light.
    const tone=sstep(3,6,px)*sstep(47,9,px);
    oH+=tone*0.004;oR+=tone*0.026;oE=mx(0,oE-tone*0.021)
  }
  if(detail<1)unresolvedVilli(x,y,detail)
}
function unresolvedVilli(x,y,detail){
  const variation=(vnoise(x/526,y/491,8151)-0.5)*0.073+lowGrain(x,y)*0.037;
  if(stainMode==='p57')oMarker=mix(0.032,oMarker,detail);
  oE=mix(0.109+variation,oE,detail);oH=mix(0.113+0.46*variation,oH,detail);oR=mix(0.109,oR,detail);
  if(!detail)gLab='Chorionic villi'
}
