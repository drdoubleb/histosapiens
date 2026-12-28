// Two unequal tumors on CN VIII, proximal to the vestibular ganglion.
// The lateral ends lie in the meatus below CN VII. Only the right
// tumor has a bulbous component medial to the lip of the canal.
function addVestibularSchwannoma(s){
  const p=s<0?[[18.74,143.47],[19.53,142.02],[20.92,141.96],[23.43,143.22],
    [26.44,144.42],[29.91,145.55],[34.38,146.56],[37.78,147.28],[38.94,148.07],
    [38.32,149.03],[36.8,149.24],[32.48,148.91],[28.92,148.29],[26.42,147.12],
    [25.05,147.33],[23.05,148.73],[21.12,149.18],[19.41,148.42],[18.32,146.62]]
    :[[32.42,147.35],[33.27,146.64],[34.89,146.61],[37.61,147.09],
    [38.74,147.63],[39.23,148.5],[38.4,149.17],[36.29,149.19],[33.85,148.71]];
  NEW(add('Vestibulocochlear nerve (CN VIII)',mkShape(crSpline(p.map(([x,y])=>[s*x,y]),true,0.16),0.31,0.061),0,
    vsMass,{path:'vestibular-schwannoma'}))
}
const VST='Vestibular schwannoma · ';
function vsLoose(x,y){
  return sstep(0.491,0.585,0.58*vnoise(x/819,y/582,9010)+0.29*vnoise(x/416,y/294,9011)
    +0.13*vnoise(x/135,y/124,9012))
}
// The sweeping bundles follow the contours of this field. Use its
// gradient for the axis of each spindle at that spindle's own center.
function vsBundle(x,y){
  return 88*sin(y/122+x/204)+54*sin(x/74-y/158)+47*cos(y/62-x/203)+1.13*y
}
function vsAxis(x,y){
  const a=cos(y/122+x/204),b=cos(x/74-y/158),c=sin(y/62-x/203);
  return atan2(-0.431*a-0.73*b-0.232*c,0.721*a-0.342*b-0.758*c+1.13)
}
function vsSpindle(dx,dy,i,j,px,cache,sh){
  const k=8*((i&15)+16*(j&7));
  if(!cache[k+2]||cache[k]!==i||cache[k+1]!==j){
    const seed=hi(i,j,9016),
      u=(i+0.5+((seed&65535)/65536-0.5)*0.75)*9.61,
      v=(j+0.5+((seed>>>16)/65536-0.5)*0.75)*9.61,
      b=vsLoose(u,v),q=h2(i,j,9013),t=h2(i,j,9014),
      angle=vsAxis(u,v)+(0.5+2.3*b)*(q-0.5);
    cache[k]=i;cache[k+1]=j;cache[k+2]=-1;
    if(t>0.91-0.69*b+0.32*(vnoise(vsBundle(u,v)/22,v/139,9015)-0.5))return 0;
    if(-1000*sdf(sh,u/1000,v/1000)<45+53*vnoise(u/461,v/383,9020))return 0;
    const size=mn(1,0.48+0.147*cellInr(i,j,9.61,0.75,9016));
    cache[k+2]=size*(4.2+2.3*h2(i,j,9017)-1.5*b);
    cache[k+3]=1.72+0.44*t+0.42*b;cache[k+4]=cos(angle);cache[k+5]=sin(angle);
    cache[k+6]=0.083*(h2(i,j,9018)-0.5);cache[k+7]=1.63+0.68*h2(i,j,9019)
  }
  if(cache[k+2]<0)return 0;
  const a=dx*cache[k+4]+dy*cache[k+5],b=dy*cache[k+4]-dx*cache[k+5]+a*a*cache[k+6];
  return nucl(a,b,cache[k+2],cache[k+3],1,0,px,cache[k+7],0.31)
}
function vsMass(x,y,px,d,o){
  const depth=-1000*d,rim=38+53*vnoise(x/461,y/383,9020);
  if(depth<rim){
    gLab=VST+'fibrous capsule';fibroP(x,y,px,0.67,o.sh,depth);return
  }
  const b=vsLoose(x,y),z=vsBundle(x,y),stream=vnoise(z/22,y/139,9015)-0.5,
    fine=det(px,2,16),cells=det(px,1,5.3);
  gLab=VST+(b>0.5?'Antoni B':'Antoni A');
  oE=0.48-0.26*b+(0.15-0.082*b)*stream;
  oH=0.072+0.02*b;
  if(fine){
    const streak=vnoise(z/4+0.68*sin(x/14),x/65,9021)-0.5;
    oE+=fine*((0.26-0.13*b)*streak+0.11*speck(x/5,y/4))
  }
  let h=0;
  if(cells){
    if(!o.vsCache)o.vsCache=new Float64Array(8*128);
    voro2(x,y,9.61,0.75,9016);
    h=vsSpindle(vDx,vDy,vI,vJ,px,o.vsCache,o.sh);
    if(vF2<8.9)h=mx(h,vsSpindle(wDx,wDy,wI,wJ,px,o.vsCache,o.sh));
    oE-=cells*mn(h,1)*0.104
  }
  // At low power use the mean transmitted light of the two zones.
  oH+=mix((0.289-0.245*b+0.012*b*det(px,9,56))*(1+0.29*stream),h,cells)-cells*(0.041-0.032*b)*sstep(0.5,1.18,px);
  oE-=(1-cells)*(0.065-0.051*b+0.025*b*sstep(13,67,px))+0.012*cells*(1-cells);
  oY+=(1-cells)*(0.024-0.014*b);
  // Clear microcysts and delicate residual strands in Antoni B tissue.
  if(b>0&&px<63){
    const q=0.62*vnoise(x/29,y/32,9022)+0.38*vnoise(x/17,y/13,9023),
      hole=b*det(px,6,63)*sstep(0.6,0.72,q)*(1-sstep(0.1,0.74,h));
    oE=mix(oE,0.043,hole);oH=mix(oH,0.017,hole);
    if(hole>0.58)gLab=VST+'microcyst'
  }
  // Each site can contain either a vessel or a Verocay body. Keep
  // the whole structure clear of the capsule and adjacent sites.
  if(depth<87||px>90)return;
  voro(x,y,267,0.43,9024);
  if(vF>75)return;
  const u=x-vDx,v=y-vDy;
  if(depth<251&&sdf(o.sh,u/1000,v/1000)>-0.168)return;
  const t=h2(vI,vJ,9025);
  if(t<0.225)vsHyaline(vDx,vDy,px,vI,vJ);
  else if(t>=0.31&&t<0.606&&vsLoose(u,v)<0.12)vsVerocay(vDx,vDy,px,vsAxis(u,v),vI,vJ)
}
function vsHyaline(x,y,px,i,j){
  const a=PI*h2(i,j,9026),u=(x*cos(a)+y*sin(a))*(0.81+0.31*h2(i,j,9039)),v=y*cos(a)-x*sin(a),
    r=hyp(u,v),l=9+17*h2(i,j,9027),wall=4+20*h2(i,j,9028),d=r-l,
    w=det(px,11,90)*sstep(wall+7,wall-1,d);
  if(!w)return;
  const bloodW=aa(-d,px),detail=det(px,1.2,6.3),seed=hi(i,j,9029);
  let red=0.41,n=0;
  if(detail&&bloodW){
    voro2(u,v,7.4,0.62,9030);
    let f=hyp(u-vDx,v-vDy)<l-3?redFree(vDx,vDy,px,3.1,hi(vI,vJ,9031)):0;
    if(vF2<5.6&&hyp(u-wDx,v-wDy)<l-3)f=mx(f,redFree(wDx,wDy,px,3.1,hi(wI,wJ,9031)));
    red=mix(red,f,detail)
  }
  if(detail&&abs(d)<4)n=wallRow(atan2(v,u),l+1.1,Math.round(TAU*l/17),r-l-1.1,0.25,5.9,1.26,px,1.9,0.34,seed,0.92);
  oH=mix(oH,0.038+n*detail,w);
  oE=mix(oE,mix(0.88+0.22*(vnoise(x/18,y/21,9040)-0.5)+0.075*sin(r*1.34)*detail,0.13,bloodW),w);
  oR=1.75*red*bloodW*w;oY*=1-w;
  if(w>0.42)gLab=VST+(d<0?'vascular lumen':'hyalinized vessel wall')
}
// Two facing palisades enclose a fibrillary zone of cell processes.
// Vary the width and curvature, feathering each end into the fascicle.
function vsVerocay(x,y,px,a,i,j){
  const u=y*cos(a)-x*sin(a),t=x*cos(a)+y*sin(a),seed=hi(i,j,9032),
    v=t+0.0026*u*u*(2*h2(i,j,9033)-1)+2.8*sin(u/19+seed%13),
    half=34+24*h2(i,j,9034),gap=15.5+7.5*h2(i,j,9035)+1.8*sin(u/14),
    d=abs(v)-gap,weight=sstep(half+6,half-9,abs(u))*sstep(12,6,d)*det(px,8,68);
  if(!weight)return;
  const k=floor(u/5.1),s=seed+(v<0?1:0),q=h2(k,s,9036),p=h2(k,s,9037),
    dx=u-(k+0.5+0.23*(p-0.5))*5.1,dy=d+4.2*(q-0.5),detail=det(px,1,5.4),
    h=detail?nucl(dy,dx+dy*(p-0.5)*0.18,5.4+1.7*p,1.88+0.25*q,1,0,px,2.24,0.28):0,
    lineH=0.51*sstep(8,1,abs(d)),tex=vnoise(u/2.9+0.51*sin(v/13),v/18,9038)-0.5;
  oH=mix(oH,0.043+mix(lineH,h,detail),weight);
  oE=mix(oE,0.55+det(px,1,11)*0.44*tex-0.115*mn(1,h),weight);
  oY*=1-weight;
  if(weight>0.55)gLab=VST+(d< -6?'Verocay body':'nuclear palisade')
}
