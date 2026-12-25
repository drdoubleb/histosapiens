// A section through a branching frond can pass along its axis or slice
// off a terminal tuft. Fuse the cores first, then cover the entire relief
// in epithelium, so a fork doesn't acquire an internal row of tumor cells.
let rpAxes=null,rpCells=null;
function rpPrepare(tfe){
  rpAxes=new Float64Array(64*10);
  rpCells=new Float64Array(1024*11);
  retainGeometry(tfe?'tfe3rcc':'prcc',()=>{rpAxes=null;rpCells=null})
}

let rpLumen=0,rpFoam=0,rpStone=0,rpWidth=0,rpSolid=0,rpNX=0,rpNY=0;
function rpField(x,y,tfe,depth){
  const u=x+28*sin(y/74)+7.8*sin((x-y)/23)+14*sin(x/123+y/46),
    v=y+21*sin(x/81)+6*sin((u+y)/25)+9*sin((x-y)/39),
    pitch=tfe?111:71,I=floor(u/pitch),J=floor(v/pitch),A=rpAxes;
  let d=100,nearest=100,nx=0,ny=0,cap=100,foam=100;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const k=((i&7)+(j&7)*8)*10;
    if(A[k]!==i||A[k+1]!==j||A[k+2]!==pitch){
      const a=PI*h2(i,j,15740),b=h2(i,j,15741);
      A[k]=i;A[k+1]=j;A[k+2]=pitch;
      A[k+3]=(i+0.13+0.74*h2(i,j,15742))*pitch;
      A[k+4]=(j+0.13+0.74*h2(i,j,15743))*pitch;
      A[k+5]=cos(a);A[k+6]=sin(a);
      // Alongside tightly packed branches are fields of shorter,
      // separated profiles and broad macrophage-rich tufts.
      const field=vnoise(A[k+3]/650,A[k+4]/520,15770),
        open=sstep(0.37,0.11,field),broad=sstep(0.58,0.87,field);
      A[k+8]=3.8+7.6*h2(i,j,15744)+(tfe?3:1.7*broad);
      // Bound the farthest tip by the search neighborhood, including
      // room for its epithelial cover and the fillet at a confluence.
      const reach=pitch+mn(mn(A[k+3]-i*pitch,(i+1)*pitch-A[k+3]),
                         mn(A[k+4]-j*pitch,(j+1)*pitch-A[k+4]));
      A[k+7]=mn((tfe?61:46)*(1-b*b*b)*(1-0.57*open),
        (reach-A[k+8]-(tfe?49:34))/mx(abs(A[k+5]),abs(A[k+6])));
      A[k+9]=!tfe&&h2(i,j,15745)<0.14+0.19*broad-0.08*open?19+21*h2(i,j,15746):0
    }
    const dx=u-A[k+3],dy=v-A[k+4],ca=A[k+5],sa=A[k+6],
      along=dx*ca+dy*sa,across=dy*ca-dx*sa,len=A[k+7],
      tip=along>len?along-len:along< -len?along+len:0,r=hyp(tip,across),
      stem=r-A[k+8];
    if(stem<nearest){
      nearest=stem;
      const inv=1/mx(0.001,r);
      nx=(ca*tip-sa*across)*inv;ny=(ca*across+sa*tip)*inv
    }
    d=sMin(d,stem,9);
    cap=mn(cap,r-0.35*A[k+8]);
    if(A[k+9])foam=mn(foam,hyp(0.89*along,across)-A[k+9])
  }
  const fullness=vnoise(x/178,y/129,15747),ripple=vnoise(x/18,y/15,15748);
  let width=tfe?22+13*fullness:11.7+6.1*fullness+3.1*sstep(0.66,0.89,fullness);
  // In nested TFE3 RCC narrow septa replace the free papillary surfaces.
  const solid=tfe?sstep(0.48,0.71,vnoise(x/379,y/408,15749)):0;
  if(solid){
    unitBorder(u,v,109,0.87,15750,21,1);
    d=mix(d,vBS-4.6-4*fullness,solid);
    cap=mix(cap,vB-3.2,solid);
    if(solid>0.5){nx=vNx;ny=vNy}
    width+=85*solid*solid
  }
  // Expanded cores can be packed with pale macrophages. Keep mineral
  // concretions round even when the frond itself is sharply curved.
  if(foam<d+10){
    d=sMin(d,foam,9);
    cap=mx(cap,3-foam)
  }
  let stone=100;
  voro(x,y,tfe?249:218,0.84,15751);
  if(vF<78&&h2(vI,vJ,15752)<(tfe?0.348:0.18)){
    const r=10+15*h2(vI,vJ,15753);
    if(depth>230||renalMassFits(x-vDx,y-vDy,r+8)){
      stone=hyp(vDx+0.083*vDy,vDy*(0.94+0.14*h2(vI,vJ,15771)))-r+
        1.32*(vnoise(x/5.1,y/4.8,15772)-0.5);
      d=sMin(d,stone-3.2,7);cap=mx(cap,2-stone)
    }
  }
  // Taper capillaries into the pseudocapsule and let its inner surface
  // support the marginal layer of epithelium between fronds.
  cap+=2.72*(vnoise(x/27,y/19,15766)-0.42);
  if(depth<130){
    const gap=-1000*sdf(renalMassShape,x/1000,y/1000)-renalMassRim(x,y);
    if(gap<56){
      cap=sMax(cap,3-gap,5);foam=sMax(foam,4-gap,7);
      d=sMin(d,gap-3.5,7)
    }
  }
  rpLumen=cap;rpFoam=foam;rpStone=stone;rpSolid=solid;
  rpNX=nx;rpNY=ny;rpWidth=width+7.2*(ripple-0.5)+
    2.14*(vnoise((0.8*x+0.6*y)/6.12,(0.8*y-0.6*x)/5.25,15767)-0.5);
  return d+2.48*(ripple-0.5)
}

function renalPapillary(x,y,px,depth,tfe){
  const label=tfe?'TFE3 RCC · ':'Papillary RCC · ',
    tone=vnoise(x/546,y/458,15754),pink=tfe?sstep(0.29,0.78,0.53*tone+0.47*vnoise(x/92,y/123,15755)):0,
    w=detL(px,1.12,7.2),detail=detL(px,6,56),
    ck=stainMode==='ck7'&&!tfe,am=stainMode==='amacr',
    uptake=tfe&&am?sstep(0.31,0.79,vnoise(x/152,y/173,15756)):1,
    nuclear=tfe&&stainMode==='tfe3';
  gLab=label+(tfe?'papillary and nested growth':'papillary growth');
  if(detail){
    if(!rpAxes)rpPrepare(tfe);
    const d=rpField(x,y,tfe,depth),gap=rpWidth-d;
    if(rpStone<0){
      const t=rpStone+0.52*sin(x/5)+0.28*sin(y/2.9),
        rings=det(px,0.52,3.6)*sstep(-20,-8,t)*
          (0.44*cos(1.45*t+0.81*sin(t/1.28))+0.26*cos(2.81*t)+0.26*speck(x/2,y/2));
      oH=1.69+rings+0.56*sstep(-4,0,t);oE=0.47-0.21*rings;
      gLab=label+'psammoma body'
    }else if(d<0){
      if(rpFoam< -2.2)rpMacrophages(x,y,px,w,label,tfe,depth);
      else rpCore(x,y,px,w,label,tfe,depth)
    }else if(gap<0){
      oE=0.014+0.037*tone;oH=0.009;
      gLab=label+'interpapillary space'
    }else{
      gLab=label+(rpSolid>0.65?'solid nest':'papillary epithelium');
      rpEpithelium(x,y,px,w,depth,tfe,label,pink,mn(gap,d),ck,am,uptake,nuclear)
    }
  }
  if(detail<1){
    const h=(tfe?0.186:0.263)+0.075*tone+0.054*lowGrain(x,y),
      e=tfe?0.151+0.207*pink:0.232+0.069*tone;
    oH=mix(h,oH,detail);oE=mix(e,oE,detail);oR=mix(0.026,oR,detail);
    if(ck||am||nuclear)oMarker=mix(ck?0.29:am?(tfe?0.204:0.242)*uptake:0.121,oMarker,detail)
  }
}

function rpCore(x,y,px,w,label,tfe,depth){
  const edge=rpLumen;
  if(edge<0){
    gLab=label+'capillary';
    oE=0.235;oH=0.068;
    let red=0;
    if(w){
      // Admit an erythrocyte by its center. In the narrower channels
      // its long axis follows the vessel rather than cutting the wall.
      voro(x,y,7.08,0.57,15757);
      const dx=vDx,dy=vDy,key=hi(vI,vJ,15769);
      if(vF<3.82&&(key&255)<186){
        rpField(x-dx,y-dy,tfe,depth);
        if(rpLumen< -1.23){
          const a=rpNX,b=rpNY;
          red=redCut(dy*a-dx*b,dx*a+dy*b,px,3.09,key,mn(0.96,-rpLumen/3.04))
        }
      }
    }
    oR=mix(0.108,1.84*red,w)
  }else{
    gLab=label+(rpSolid>0.65?'vascular septum':'fibrovascular core');
    let n=0;
    if(w){
      voro(x,y,14.5,0.98,15758);
      n=nucl(vF,edge-1.61,4.52,1.26,1,0,px,2.18,0.25)
    }
    oH=mix(0.188,0.123+n,w);oE=0.51+0.126*speck(x/6,y/6)
  }
}

function rpMacrophages(x,y,px,w,label,tfe,depth){
  gLab=label+'foamy macrophages';
  let h=0,e=0;
  if(w){
    unitBorder(x,y,17.85,0.91,15759);
    const i=vI,j=vJ,a=TAU*h2(i,j,15760),dx=vDx-3.24*cos(a),dy=vDy-3.24*sin(a),
      membrane=line(vB,0.49,px);
    let n=0;
    if(dx*dx+dy*dy<29){
      rpField(x-dx,y-dy,tfe,depth);
      if(rpFoam< -6.4&&rpStone>4)n=nucl(dx,dy,3.52,2.69,cos(a),sin(a),px,1.72,0.43)
    }
    voro(x,y,3.65,0.88,15761);
    const vac=sstep(1.65,0.79,vF),grain=speck(x/1.45,y/1.36);
    h=0.143+0.057*membrane+0.066*grain-0.078*vac+n;
    e=0.13+0.122*membrane+0.108*grain-0.094*vac
  }
  oH=mix(0.178,h,w);oE=mix(0.122,e,w)
}

// Project each candidate onto the basal row of a papilla. Wider TFE3
// tufts and nests have room for several less orderly layers. Cache the
// centers, not a tile's cut through them, for identical serial sections.
function rpSite(i,j,pitch,depth,tfe){
  const k=((i&63)+(j&15)*64)*11,C=rpCells;
  if(C[k]===i&&C[k+1]===j&&C[k+2]===pitch)return k;
  C[k]=i;C[k+1]=j;C[k+2]=pitch;
  let x=(i+0.18+0.64*h2(i,j,15762))*pitch,y=(j+0.18+0.64*h2(i,j,15763))*pitch;
  const z=h2(i,j,15764),s=h2(i,j,15765);
  let d=rpField(x,y,tfe,depth);
  if(!tfe&&d> -0.36&&d<11.94){
    const shift=(5.21+2.18*z-d)*0.74;
    x+=rpNX*shift;y+=rpNY*shift;d=rpField(x,y,tfe,depth)
  }
  const r=mn(tfe?4.15+1.87*z:3.13+1.01*z,mn(0.87*d,0.71*(rpWidth-d)));
  C[k+3]=x;C[k+4]=y;C[k+5]=z;C[k+6]=s;
  C[k+7]=r>(tfe?3.29:2.52)&&(depth>90||renalMassFits(x,y,r+1))?r:0;
  C[k+10]=-1;
  return k
}

// Adjacent fronds can project two sites onto one point. Keep the better
// cut and move close neighbors apart along the row before drawing them.
function rpResolve(i,j,pitch,depth,tfe,k){
  const C=rpCells,x=C[k+3],y=C[k+4],r=C[k+7];
  let ux=0,uy=0;
  for(let a=j-1;a<=j+1;a++)for(let b=i-1;b<=i+1;b++){
    if(a===j&&b===i)continue;
    const n=rpSite(b,a,pitch,depth,tfe),s=C[n+7];
    if(!s)continue;
    const dx=x-C[n+3],dy=y-C[n+4],d=hyp(dx,dy);
    if(d>r+s)continue;
    if(d<0.56*(r+s)&&C[n+5]>C[k+5]){C[k+10]=0;return}
    const push=0.46*(r+s-d)/mx(0.1,d);
    ux+=dx*push;uy+=dy*push
  }
  C[k+8]=x+ux;C[k+9]=y+uy;C[k+10]=r;
  if(ux||uy){
    const d=rpField(x+ux,y+uy,tfe,depth);
    C[k+10]=mx(0,mn(r,mn(0.87*d,0.71*(rpWidth-d))))
  }
}

function rpEpithelium(x,y,px,w,depth,tfe,label,pink,margin,ck,am,uptake,nuclear){
  let h=0,e=0,m=0;
  if(w){
    const pitch=tfe?14.23:8.85,I=floor(x/pitch),J=floor(y/pitch),C=rpCells;
    let best=1e6,next=1e6,key=-1;
    for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
      const k=rpSite(i,j,pitch,depth,tfe);
      if(!C[k+7])continue;
      if(C[k+10]<0)rpResolve(i,j,pitch,depth,tfe,k);
      if(!C[k+10])continue;
      const dx=x-C[k+8],dy=y-C[k+9],d=dx*dx+dy*dy;
      if(d<best){next=best;best=d;key=k}else if(d<next)next=d
    }
    const grain=speck(x/1.9,y/2.14),z=key<0?0.5:C[key+5],s=key<0?0.5:C[key+6],
      membrane=line(mn(margin,0.5*(sqrt(next)-sqrt(best))),0.53,px);
    h=(tfe?0.032+0.086*pink:0.187)+0.107*z+0.086*grain+0.049*membrane;
    e=(tfe?0.043+0.453*pink:0.382)+0.096*s+0.149*grain+0.116*membrane;
    if(ck)m=0.526+0.29*z+0.36*membrane+0.21*grain;
    if(am)m=mx(0,uptake*(0.51+0.338*s+0.367*grain+0.208*speck(x*1.31,y*1.27))*(tfe?0.24+0.76*z:1));
    if(key>=0&&best<64){
      const r=C[key+10],dx=x-C[key+8],dy=y-C[key+9],
        a=s*PI,n=nucl(dx,dy,r,r*(0.76+0.211*s),cos(a),sin(a),px,tfe?1.91+0.52*z:2.07+0.46*z,tfe?0.92:0.36);
      h=h*(1-0.81*nM)+n;e*=1-0.71*nM;
      if(tfe&&nM&&px<1.2){
        // Emphasize the nucleolus already present in a vesicular
        // nucleus, with a small pink central body and clearing around it.
        const du=(dx*cos(a)+dy*sin(a))/r-0.36*speck(x*0.046,y*0.046),
          dv=(dy*cos(a)-dx*sin(a))/(r*(0.76+0.211*s))-0.39*speck(y*0.051,x*0.051),
          radius=hyp(du,dv),rise=nM*z*det(px,0.4,1.2);
        e+=rise*1.22*sstep(0.27,0.13,radius);
        h*=1-rise*0.38*sstep(0.47,0.27,radius)
      }
      if(nuclear)m=nM*(0.79+0.37*z+0.137*grain);
      else m*=1-0.951*nM;
      if(nM>0.5)gLab=label+'tumor cell'
    }
  }
  const texture=w<1?lowGrain(x,y):0;
  oH=mix((tfe?0.31+0.061*pink-(nuclear?0.046:0):0.544)+0.174*texture,h,w)-0.13*w*(1-w);
  oE=mix(tfe?0.127+0.352*pink:0.359,e,w);
  if(ck||am||nuclear){
    const avg=ck?0.569:am?(tfe?0.32:0.486)*uptake:0.209;
    oMarker=mix(avg*(1+0.25*texture),m,w)
  }
}
