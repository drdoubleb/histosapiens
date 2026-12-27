// Papillary thyroid carcinoma, invasive encapsulated follicular variant. The
// nodule, its capsule and the tongue that crosses it are those of the
// follicular carcinoma (ftcPrimary), so the two can be compared field for
// field and only the cells differ. No tumor enters the capsular vein here.
// Site seeds 33906 to 33920.
const FVP='Papillary carcinoma, follicular variant',FVPSEED=33906;

// Depth (um) of a point under the outline of the follicle whose sides are in
// slot k. u and v are measured from its site.
function fvpDepth(k,pitch,limit,u,v){
  let b=1e9,b2=1e9;
  for(let h=k+6;h<k+78;h+=3){
    const q=sides[h+2]-u*sides[h]-v*sides[h+1];
    if(q<b){b2=b;b=q}else if(q<b2)b2=q
  }
  const w=mx(0,0.27*pitch+b-b2);
  return sMin(b-w*w/(1.08*pitch),limit-hyp(u,v),6)-2.55
}

// Nuclei crowd round the follicle. Their centers stand closer than a nucleus
// is long, at different heights in the epithelium, so that neighbors overlap.
// Each is tested at its own center, whole and clear of the basement membrane
// and of the colloid. A record holds the center and a seed for its shape.
function fvpFit(p,m,i,j,pitch,limit,wall){
  const k=(FVPSEED&15)*80,id=hi(i,j,33907);
  let cx=0,cy=0,area=0;
  for(let z=0;z<8;z++){
    const a=z*PI/4,c=cos(a),s=sin(a),r=mn(limit,contourRay(k,c,s,0,0));
    cx+=c*r*r*r;cy+=s*r*r*r;area+=r*r
  }
  cx*=0.595/area;cy*=0.595/area;
  const reach=limit-hyp(cx,cy),n=pitch>100?150:84,shift=h2(i,j,33908);
  let end=m+6;
  // Many more directions are tried than there are nuclei, so that the row
  // is as close in a long corner as along a flat side.
  for(let z=0;z<n&&end<m+FTCSLOT-3;z++){
    const a=TAU*(z+shift)/n,c=cos(a),s=sin(a),aim=mix(4.6,wall-4.6,h2(z,id,33910)),apart=4.7+2.1*h2(z,id,33909);
    let r=mn(reach,contourRay(k,c,s,cx,cy))-aim-2.55,fit=false;
    for(let step=0;step<3&&r>0;step++){
      const d=fvpDepth(k,pitch,limit,cx+r*c,cy+r*s);
      if(d>4.5&&d<wall-4.5){fit=true;break}
      r+=d-aim
    }
    if(!fit)continue;
    const x=cx+r*c,y=cy+r*s;
    for(let h=m+6;h<end;h+=3)if(hyp(x-p[h],y-p[h+1])<apart)fit=false;
    if(!fit)continue;
    p[end++]=x;p[end++]=y;p[end++]=(id&65535)+z*65536
  }
  p[m+5]=end
}
// A droplet of resorption is judged at its own center: it lies in the colloid
// and just reaches the cells, which it leaves as a shallow scallop.
function fvpBubble(k,pitch,limit,wall,u,v,i,j,r,px){
  if(r>4.6+px||h2(i,j,33917)>0.6)return 0;
  const l=fvpDepth(k,pitch,limit,u,v)-wall;
  return l>1.1&&l<5.2?aa(mn(l+0.7,2.5+2*h2(i,j,33918))-r,px):0
}
// Follicles lie on a lattice turned against the section and gently warped.
let fvpU=0,fvpV=0;
function fvpWarp(x,y){
  fvpU=0.8*x+0.6*y+5.1*sin(y/41+x/67)+1.9*sin(y/17-x/29);
  fvpV=0.8*y-0.6*x+5.1*sin(x/38-y/71)+1.9*sin(x/16+y/27)
}
// Collagen between follicles. A fibroblast nucleus is kept where the stroma
// has room for the whole of it, judged once at its middle and both ends.
const fvpKept=[NaN,NaN,false];
function fvpStroma(x,y,px,o){
  const h=oH;
  fibro(x,y,px,0.49,33913);
  if(px>=5)return;
  voro(x,y,36,0.9,909);
  if(vF>=8.5||h2(vI,vJ,910)>=0.45)return;
  if(fvpKept[0]!==vI||fvpKept[1]!==vJ){
    const X=x-vDx,Y=y-vDy;let whole=true;
    fvpKept[0]=vI;fvpKept[1]=vJ;
    fibDir(X,Y);
    for(let s=-1;whole&&s<2;s++){
      const a=X+5.6*s*fbC,b=Y+5.6*s*fbS,wide=ftcZone(a,b,o)>0.637,k=(FVPSEED&15)*80;
      fvpWarp(a,b);
      unitBorder(fvpU,fvpV,wide?146:76,0.94,FVPSEED,0.27*(wide?146:76),1);
      whole=sMin(vBS,ftcLimit(sides[k+78],sides[k+79],o,wide)-vF,6)<1.1}
    fvpKept[2]=whole
  }
  if(!fvpKept[2])oH=h+FIBH*(1-det(px,2,5))
}
function fvpFollicles(x,y,px,o,label,room){
  // Smaller and larger follicles in irregular groups. The flat tones let
  // through the light of each pattern drawn at 0.35 um, its stroma included.
  const zone=ftcZone(x,y,o),wide=zone>0.637,pitch=wide?146:76,
    fine=detL(px,1.35,6),edge=detL(px,pitch*0.085,pitch*0.79),
    field=vnoise(x/772,y/611,33911),group=sstep(0.605,0.674,zone),
    grain=px>8&&px<200?lowGrain(x,y)*sstep(8,22,px)*sstep(200,43,px):0,
    H=mix(0.19,0.112,group)+0.04*(field-0.5)+0.07*grain,
    E=mix(0.386,0.583,group)+0.07*(field-0.5)+0.06*grain,R=mix(0.064,0.05,group);
  gLab=label;
  if(!edge){oH=H;oE=E;oR=R;return}
  fvpWarp(x,y);
  const u=fvpU,v=fvpV;
  unitBorder(u,v,pitch,0.94,FVPSEED,0.27*pitch,1);
  const i=vI,j=vJ,dx=vDx,dy=vDy,r=vF,border=vB,b=vBS,t=abs(u*vNy-v*vNx),
    m=((i+j*23)&63)*FTCSLOT,k=(FVPSEED&15)*80;
  if(!ftcCache)ftcCache=new Float64Array(64*FTCSLOT);
  const p=ftcCache;
  if(p[m]!==i||p[m+1]!==j||p[m+2]!==pitch){
    p[m]=i;p[m+1]=j;p[m+2]=pitch;
    p[m+3]=ftcLimit(sides[k+78],sides[k+79],o,wide);
    p[m+4]=13.2+3.1*h2(i,j,33912);
    p[m+5]=0
  }
  const limit=p[m+3],wall=p[m+4],d=sMin(b,limit-r,6)-2.55;
  if(d<0||limit<15){
    if(room>9&&border<3.2&&limit>r+3){
      ftcStroma(x,y,px,border,t,border-b,fine);gLab=label+' · capillary'
    }else{
      fvpStroma(x,y,px,o);gLab=label+' · stroma'
    }
  }else if(d<wall){
    let top=0,second=0;
    if(fine){
      if(!p[m+5])fvpFit(p,m,i,j,pitch,limit,wall);
      for(let z=m+6;z<p[m+5];z+=3){
        const a=dx-p[z],c=dy-p[z+1];
        if(a*a+c*c<31){
          const q=p[z+2],n=papN(a*0.92,c*0.92,q&65535,floor(q/65536),px);
          if(n>top){second=top;top=n}else if(n>second)second=n
        }
      }
    }
    // Pale cytoplasm, a crisp apical border and optically clear nuclei.
    const texture=fine?speck(x/1.85,y/1.98):0,n=c01((top+second)*3);
    oE=mix(0.357,0.4+0.09*fine*texture+0.13*line(wall-d,0.65,px)-0.14*n,fine)+0.05*(field-0.5);
    oH=mix(0.308,0.085+0.05*texture+top+0.31*second,fine);
    gLab=label+(top>0.1&&px<2?' · large, clear, overlapping nuclei':' · follicular cells')
  }else{
    // Dense colloid. Droplets of resorption scallop its edge, each a whole
    // bubble against the cells, and a narrow cleft may part the two.
    const density=h2(i,j,33914),gap=h2(i,j,33915),lumen=d-wall;
    let fill=aa(lumen-(gap>0.72?0.9+2.1*density:0),px);
    if(px<5&&lumen<10.4&&gap<0.66){
      voro2(u,v,8.6,0.9,33916);
      fill*=1-mx(fvpBubble(k,pitch,limit,wall,dx-vDx,dy-vDy,vI,vJ,vF,px),fvpBubble(k,pitch,limit,wall,dx-wDx,dy-wDy,wI,wJ,vF2,px))
    }
    oE=(0.83+0.4*density+0.06*field)*fill;
    oH=0.055*fill;gLab=label+' · dense colloid'
  }
  oH=mix(H,oH,edge);oE=mix(E,oE,edge);oR=mix(R,oR,edge)
}
