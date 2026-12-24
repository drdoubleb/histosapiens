// The olecranon lies behind this coronal section. A subcutaneous nodule
// here lifts intact skin over the medial epicondyle of the left humerus.
// Restrict the change to the superficial part of the native arm wall.
const RA_SKIN={x0:177,x1:189,y0:594,y1:611,wall:raNoduleWall,
  relief(X,Y,dB){
    if(dB< -5.7||dB>2.8)return null;
    const h=raNoduleRise(Y);
    return h?dB-h/1000:null
  }};
function raNoduleRise(Y){
  const v=(Y-602.7)/8.15,t=1-v*v;
  return t>0?t*t*(2590-190*v+61*sin(9*v)):0
}
function raNoduleDepth(X,Y){return raNoduleRise(Y)-1000*sdf(S.body,X,Y)}
function raNoduleEdge(x,y){
  const v=y-602700,u=x-183590-0.112*v;
  return 2350-hyp(u,v*0.51)+277*(vnoise(x/908,y/731,15601)-0.5)
    +108*(vnoise(x/274,y/265,15602)-0.5)
}
// Between the expanding nodule and the native septa, classify adipocytes
// by their centers so the outer collagen bundles wrap around whole cells.
function raNoduleFat(x,y,px,dermal){
  const own=fatLobule(x,y),b=vBS,bank=b>13.5&&b<155;
  if(bank)fatBank(x,y,own,b-13.5);
  if(!bank||!flN)fatSeed(x,y);
  const outside=dermal?raNoduleDepth(fcX/1000,fcY/1000)>=2300+260*(vnoise(fcX/900,fcY/900,203)-0.5):
    raNoduleEdge(fcX,fcY)<0;
  if(outside){
    if(b>13.5+(px<16?0:px*0.5)){gOrg='Subcutis';gLab='Adipose tissue';fat(x,y,px)}
    else wallLobule(x,y,px)
  }
  if(bank)fcS=0;
  return outside
}
function raNoduleWall(x,y,px,dB){
  const X=x/1000,Y=y/1000,z=-1000*dB,
    j=2300+260*(vnoise(x/900,y/900,203)-0.5);
  // The raised skin carries its appendages with it. Retain a thin layer
  // of fat between the deep dermis and the fibrous cuff.
  if(px<30&&abs(z-j)<150){
    if(raNoduleFat(x,y,px,true))return
  }else if(z>=j){
    const d=raNoduleEdge(x,y);
    gOrg='Subcutis';
    if(px<30&&abs(d)<132){
      if(raNoduleFat(x,y,px,false))return
    }else if(d<0){wallLobule(x,y,px);return}
    gLab=raLabel+'rheumatoid nodule';
    if(px>=390){oH=0.116;oE=0.513;return}
    const v=y-602700;
    raNodule(x,y,px,x-183590-0.112*v,v,d);
    return
  }
  skDp=raNoduleDepth;skJz=1;
  skin(x,y,px,z,X,Y,0,S.body,2300);
  skDp=null;skJz=0
}
// Separate and confluent zones of necrobiotic collagen within one
// fibrous mass. Use the same curved interface to direct the palisade.
function raNecrosis(u,v){
  let d=1020-hyp(u+291+v*0.13,(v+361)*0.66);
  d=sMax(d,646-hyp(u-706,(v+1270)*0.76),354);
  d=sMax(d,766-hyp((u-826)*1.18,v-123),410);
  d=mx(d,712-hyp(u+261,(v-2510)*0.68));
  d=mx(d,382-hyp((u-1027)*0.8,v-1751));
  d=mx(d,531-hyp(u+498+0.47*(v+3096),(v+3096)*0.83));
  return d+384*(vnoise(u/582,v/551,15603)-0.5)+131*(vnoise(u/208,v/224,15604)-0.5)
    +62*(vnoise(u/79,v/81,15605)-0.5)+31*speck(u/44,v/39)
}
function raNodulePatch(x,y){return speck(x/176,y/157)+0.61*speck(y/81,x/77)}
function raNoduleCuff(d,patch){return sstep(-121,-236,d)*sstep(-603,-297,d)*sstep(-0.45,0.68,patch)}
// The center is largely acellular. Coarse strands and clumps of fibrin
// alternate with granular pink material and scattered nuclear dust.
function raFibrinoid(x,y,px,u,v,core,w){
  const streak=u+0.38*v+66*speck(u/349,v/323)+15*speck(u/78,v/93),
    clump=speck(streak/123,v/302)+0.5*speck(streak/46,v/133),
    grain=speck(streak/23,v/67)+0.5*speck(v/15,u/17),
    fibrin=sstep(0.17,1.04,clump+0.56*grain);
  oH+=core*(0.055+0.043*grain-0.069*fibrin);
  oE+=core*(-0.134+0.263*fibrin+0.073*grain
    +det(px,3,17)*(0.179*speck(streak/6,v/29)+0.093*speck(v/8,u/9)));
  if(w){
    voro(x,y,7.7,0.85,15615);
    if(h2(vI,vJ,15616)<0.059+0.19*sstep(-0.15,-0.77,clump)){
      const q=h2(vI,vJ,15617),r=0.43+1.03*q,a=PI*h2(vI,vJ,15618);
      oH+=w*core*nucl(vDx,vDy,r,r*0.66,cos(a),sin(a),px,0.49+q*0.85,0.04)
    }
  }
}
function raNodule(x,y,px,u,v,depth){
  const d=raNecrosis(u,v),w=det(px,1.03,5.5),
    patch=raNodulePatch(x,y),
    core=sstep(-38,34,d+11*patch),palisade=sstep(-213,-62,d+71*patch)*(1-core),
    cuff=raNoduleCuff(d,patch),
    // Wispy residual collagen bundles give way to finely granular material.
    strand=9*speck(x/32,y/26)+2.1*speck(y/8,x/7),
    grain=0.098*speck(x/16,y/15)*det(px,6,39)+0.075*speck(x/4,y/4)*det(px,2,11),
    fib=0.19*mix(speck((depth+strand)/7,y/59),speck((d+strand)/7,y/59),sstep(30,177,depth))*det(px,3,16);
  oE=0.55+0.091*patch+grain+(1-0.79*core)*fib-0.189*palisade-0.146*cuff+0.084*core;
  oH=0.044+0.025*core;
  if(core)raFibrinoid(x,y,px,u,v,core,w);
  if(px<=42)gLab=raLabel+(core>0.5?'fibrinoid necrosis':palisade>0.47?'palisading histiocytes':'fibrous cuff');
  // Histiocytes align with the local normal to the necrotic edge.
  // Sample at the nuclear center to keep each profile intact as it bends.
  let n=0;
  if(w&&d<85&&depth>1){
    voro(x,y,10.13,0.76,15606);
    const i=vI,j=vJ,dx=vDx,dy=vDy,r=cellInr(i,j,10.13,0.76,15606),
      t=h2(i,j,15607),q=h2(i,j,15608),a=u-dx+0.112*dy,b=v-dy,
      p=raNecrosis(a,b),local=raNodulePatch(x-dx,y-dy),radial=sstep(-191,-79,p+62*local),
      infiltrate=raNoduleCuff(p,local),
      occ=(0.155+0.795*radial+0.683*infiltrate)*sstep(36,-12,p);
    if(t<occ&&r>1.83&&(p> -206||synovialVessel(x-dx,y-dy,px,0,true,false)< -r)){
      const lymph=q<0.086+0.63*infiltrate;
      if(lymph){
        const l=mn(r,2.67+0.61*t);
        if(r>4&&q<0.16){
          n=plasmaCell(dx,dy,px,w,r,TAU*t);
          if(gLab==='Plasma cell')gLab=raLabel+'plasma cell'
        }else{
          n=nucl(dx,dy,l,l*0.92,1,0,px,2.27+q*0.51,0.13);
          oE-=0.128*w*aa(l+0.9-hyp(dx,dy),px)
        }
      }else{
        const gx=raNecrosis(a+60,b)-raNecrosis(a-60,b),
          gy=raNecrosis(a,b+60)-raNecrosis(a,b-60)-0.112*gx,
          angle=atan2(gy,gx)+1.57*(1-radial)+(q-0.5)*(1.98-1.1*radial),
          l=mn(r-0.11,4.46+1.13*q),s=mn(0.62*l,1.19+0.68*t+radial*0.77),
          m=dx*cos(angle)+dy*sin(angle),k=dy*cos(angle)-dx*sin(angle);
        n=nucl(m,k+(m*m-5)*(t-0.43)*0.073,l,s,1,0,px,1.97+0.39*q,0.37+radial*0.21);
        const body=aa(5.76-hyp(m+1.4,1.24*k)+1.15*speck(x/3,y/2),px+1.6);
        oE+=w*radial*(0.094*speck(x/2.6,y/2.7)-0.104*nM+0.118*body-0.059)
      }
      n*=sstep(occ+0.024,occ-0.081,t)*sstep(0,7,depth)
    }
  }
  oH+=mix((0.046+0.175*palisade+0.19*cuff)*(1-core),n,w);
  if(d< -182&&px<15)synovialVessel(x,y,px,mn(depth,-d-182),false,false)
}
