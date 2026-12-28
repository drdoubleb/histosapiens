// A moderately differentiated Sertoli–Leydig cell tumor. The capsule
// encloses the lateral pole and leaves the medial antral follicle in view.
function addSLCT(ov){
  const sh=SP([[-64.2,832],[-63.8,827.4],[-60.5,822.7],[-54.3,821.3],
    [-49,823.1],[-46.7,827.8],[-46.6,833],[-45.8,838.2],[-41.7,841.3],
    [-39.7,844.1],[-39.4,847.4],[-39,850.7],[-43.9,852.7],[-53.2,851.8],
    [-59.9,849.2],[-63.4,844.5],[-64.6,838.2]],0.6,false,0.14);
  NEW(add('Right ovary',sh,0.15,slctTumor,{ov,path:'slct',sex:0,tcl:slctPrepare}));
}
const SLCT='Sertoli–Leydig cell tumor · ';
// A single heterologous focus. Trace the basement membrane of each gland
// in section, preserving the arc length along the folds for its columnar row.
function slctPrepare(o){
  if(o.glands)return;
  retainFields(o,'glands','profiles');
  o.profiles=new Float64Array(2048*11);
  o.glands=[
    [-442,-204,165,85,0.45],[-152,-293,90,106,-0.74],[106,-319,132,82,-0.33],
    [344,-241,55,92,0.32],[-328,69,113,131,1.1],[-28,-45,140,97,0.34],
    [219,-70,64,117,-0.2],[445,-25,121,84,-0.54],[-82,219,136,75,-0.61],
    [226,191,142,86,0.49],[-391,352,114,62,-1.29],[-142,398,76,71,0.42],
    [140,386,78,59,1.25]
  ].map(([x,y,a,b,t],i)=>{
    const pts=[];
    for(let j=0;j<80;j++){
      const p=TAU*j/80,k=1+0.12*sin(3*p+2*i)+0.05*sin(5*p-i)+0.06*cos(2*p+i),
        u=a*k*cos(p),v=b*k*sin(p);
      pts.push(-52+(x+u*cos(t)-v*sin(t))/1000,835+(y+u*sin(t)+v*cos(t))/1000)
    }
    return mkShape(pts,0.13,0.008,true)
  })
}
function slctIntestinal(x,y,px,d,sh,i){
  const h=23+4*vnoise(x/64,y/64,8280);
  if(d>h){
    gLab=SLCT+'luminal mucin';oE=0.057;oH=0.032+0.024*vnoise(x/9,y/10,8281);return
  }
  const L=sh.L*1000,cw=L/Math.round(L/8.51),w=det(px,1.4,5);
  gLab=SLCT+'intestinal-type gland';
  if(w){
    colEpi(sarc(sh,x/1000,y/1000)*1000,h-d,h,px,cw,0.57,8282+i,0.368,0,0);
    oE+=0.19*line(d,0.87,px);
    if(gLab==='Goblet cell')gLab=SLCT+'goblet cell'
  }
  oH=mix(0.209,oH,w);oE=mix(0.282,oE,w);oY=0.015*(1-w)
}
// Fit a whole cord, tubule or interstitial nest in the space its
// neighbours leave. Shift a crowded centre inwards, then extend the
// two ends independently. The neighbours' bisectors are in sides[].
// Cache the fit by lattice site. It depends on neither tile nor zoom.
function slctProfile(p,m,i,j,o){
  const k=(8283&15)*80;
  unitSides(k,i,j,62,0.83,8283);
  let dx=0,dy=0,r=11.8+10.5*h2(i,j,8284);
  for(let z=k+6;z<k+30;z+=3){
    const a=sides[z],b=sides[z+1],u=mx(0,r+5-sides[z+2]+dx*a+dy*b);
    dx-=u*a;dy-=u*b
  }
  for(let z=k+6;z<k+78;z+=3)r=mn(r,sides[z+2]-dx*sides[z]-dy*sides[z+1]-1.65);
  const x=sides[k+78]+dx,y=sides[k+79]+dy,
    angle=PI*(vnoise(x/310,y/250,8285)+0.58*h2(i,j,8286)),
    c=cos(angle),s=sin(angle);
  let left=45,right=45;
  for(let z=k+6;z<k+78;z+=3){
    const a=sides[z],b=sides[z+1],along=a*c+b*s,
      space=sides[z+2]-a*dx-b*dy-r-1.64;
    if(along>0)right=mn(right,space/along);
    if(along<0)left=mn(left,-space/along)
  }
  const shift=(right-left)/2;
  p[m]=i;p[m+1]=j;p[m+2]=dx+c*shift;p[m+3]=dy+s*shift;
  p[m+4]=c;p[m+5]=s;p[m+6]=r;p[m+7]=(right+left)/2;
  // Local variation in the extent of tubular differentiation.
  p[m+8]=h2(i,j,8287)<0.06+0.68*sstep(0.28,0.78,vnoise(x/452,y/396,8288));
  // Invert the two shears to test the centre. Even the far end
  // of a long profile must stop short of a gland or the capsule.
  const u=x+c*shift,v=y+s*shift,b=v-8.6*sin(u/51)-4.2*cos(u/34),
    a=u-6.2*sin(b/39)-13*cos(b/83),reach=1.45*(r+p[m+7])+4;
  p[m+9]=0;p[m+10]=hi(i,j,8292);
  if(r<8.3||-sdf(o.sh,a/1000,b/1000)*1000<162+reach)return;
  if(abs(a+52000)<820&&abs(b-835000)<720)
    for(const sh of o.glands)if(sdf(sh,a/1000,b/1000)*1000<reach+10)return;
  const edge=slctEdge(a,b,vnoise(a/786,b/697,8291)),z=h2(i,j,8289);
  p[m+9]=z<0.038?1:edge<0?0:z>0.93||(edge<90&&z>0.66)?2:3
}
function slctEdge(x,y,loose){
  const X=x+218*sin(y/516)+94*cos(x/409+y/327),Y=y+269*cos(x/527)+66*sin(y/371-x/302);
  unitBorder(X,Y,1750,0.94,8290,780,1);
  return vBS-19-205*loose*loose+258*(vnoise(x/1774,y/1594,8304)-0.46)
}
// Pass around native follicles and medullary vessels by the side on
// which each centre falls. Match the lattices and radii used by ovary().
function slctMargin(x,y,dep,o,pushX=0,pushY=0){
  const depth=-1000*sdf(o.ov,x/1000,y/1000);
  if(depth<0)return dep;
  let r=0;
  if(depth<1700){
    voro(x,y,150,0.9,373);
    const h=h2(vI,vJ,374);
    if(h>=0.42)return dep;
    r=h<0.3?17:h<0.39?34:62;
    const t=-1000*sdf(o.ov,(x-vDx)/1000,(y-vDy)/1000);
    if(t<=95+r||t>=1555-r||cellInr(vI,vJ,150,0.9,373)<r+1)return dep
  }else{
    voro(x,y,380,0.9,376);
    if(h2(vI,vJ,377)>=0.6)return dep;
    r=mn(40+70*h2(vI,vJ,378),cellInr(vI,vJ,380,0.9,376)-8);
    const a=(x-vDx)/1000,b=(y-vDy)/1000;
    if(r<=14||-1000*sdf(o.ov,a,b)<=1812+r||!ovarianClear(-40-a,b-846,r/1000))return dep
  }
  const t=vF-r-2;
  return sdf(o.contour||o.sh,(x-vDx+pushX)/1000,(y-vDy+pushY)/1000)>0?mn(dep,t):mx(dep,-t)
}
function slctTumor(x,y,px,d,o){
  let dep=-1000*d;
  if(x> -50000&&abs(dep)<138)dep=slctMargin(x,y,dep,o);
  if(dep<=0)return false;
  if(dep<162){
    gLab=SLCT+'fibrous capsule';fibroP(x,y,px,0.663,o.sh,dep);return
  }
  let free=dep-162;
  if(abs(x+52000)<850&&abs(y-835000)<750){
    for(let i=0;i<o.glands.length;i++){
      const sh=o.glands[i],D=sdf(sh,x/1000,y/1000)*1000;
      if(D<0)return slctIntestinal(x,y,px,-D,sh,i);
      free=mn(free,D)
    }
  }
  // Broad edematous septa between the cellular lobules, with narrower
  // bands of collagen. A second, gentler bend affects individual cords.
  const loose=vnoise(x/786,y/697,8291),edge=slctEdge(x,y,loose),
    bulk=sstep(-62,103,edge)*sstep(19,87,free),w=detL(px,10,53);
  if(w)slctDetail(x,y,px,bulk,loose,free,o);
  else gLab=SLCT+(bulk>0.46?'cellular lobule':loose>0.56?'edematous stroma':'fibrous septum');
  if(w<1){
    oH=mix(mix(0.01,0.322,bulk),oH,w);oE=mix(mix(0.59-0.45*loose,0.326,bulk),oE,w);
    oH+=0.044*bulk*(1-w)*lowGrain(x,y);
    oY=mix(0.023*bulk,oY,w);oR*=w;
    if(stainMode==='inhibin')oMarker=mix(0.142*bulk,oMarker,w)
  }
}
function slctNearest(x,y,o){
  const u=x+6.2*sin(y/39)+13*cos(y/83),v=y+8.6*sin(u/51)+4.2*cos(u/34);
  voro(u,v,62,0.83,8283);
  const p=o.profiles,i=vI,j=vJ,m=((i+53*j)&2047)*11;
  if(p[m]!==i||p[m+1]!==j){
    slctProfile(p,m,i,j,o);
    voro(u,v,62,0.83,8283)
  }
  return m
}
function slctDetail(x,y,px,bulk,loose,free,o){
  const m=slctNearest(x,y,o),p=o.profiles,i=vI,j=vJ,
    dx=vDx-p[m+2],dy=vDy-p[m+3],c=p[m+4],s=p[m+5],kind=p[m+9],sd=p[m+10],
    R=p[m+6],L=p[m+7],along=dx*c+dy*s,across=dy*c-dx*s;
  let rim=free;
  if(kind===1){
    const rad=mn(R,8+6*h2(i,j,8293)),q=hyp(dx,dy);
    if(q<rad){
      gLab=SLCT+'stromal vessel';
      const w=det(px,1.2,5);
      if(w)vesselRing(x,y,px,dx,dy,q,rad,2.7,sd);
      oH=mix(0.281,oH,w);oE=mix(0.662,oE,w);oY=mix(0.147,oY,w);return
    }
    rim=q-rad
  }else if(kind){
    const r=hyp(mx(0,abs(along)-L),across);
    if(r<R){
      if(kind===2)return slctLeydig(x,y,px,along,across,R,L,sd);
      return slctSertoli(px,along,across,r,R,L,sd,p[m+8])
    }
    rim=r-R
  }
  slctStroma(x,y,px,bulk,loose,mn(rim,free),o)
}
// On a longitudinal section the nuclear row runs down each flank and
// turns around both ends. The full turns meet without a duplicated cell.
function slctSertoli(px,u,v,r,R,L,sd,open){
  const hollow=open&&R>13.6,lumen=hollow?mx(1.82,R-13.4):0,
    dep=R-r,w=det(px,1.2,5.4),dist=R-6.2;
  if(hollow&&r<lumen){
    gLab=SLCT+'tubular lumen';oE=0.063;oH=0.014;return
  }
  gLab=SLCT+(hollow?'Sertoli tubule':'Sertoli cord');
  let N=0,border=0;
  if(w){
    if(hollow){
      const a=abs(u)>L?atan2(abs(u)-L,abs(v)):0,
        s=u>L?2*L+dist*a:u< -L?-dist*a:L+u,
        length=4*L+TAU*dist,arc=s+PI/2*dist,
        n=Math.round(length/(8.5+1.3*h2(sd,0,8294))),pitch=length/n,
        t=(v>0?arc:length-arc)/pitch,k=floor(t),i=k%n,z=h2(i,sd,8295),
        cx=(i+0.5)*pitch,sy=cx<length/2?1:-1,q=(sy>0?cx:length-cx)-PI/2*dist-L,
        alpha=mx(0,abs(q)-L)/dist,c=(q<0?-1:1)*sin(alpha),b=sy*cos(alpha),
        h=R-5.8-(z-0.5)*2.2;
      N=nucl(u-mn(L,mx(-L,q))-h*c,v-h*b,3.6+0.78*z,2.68+0.4*h2(i,sd,8297),c,b,px,2.17,0.43);
      border=line((0.5-abs(t-k-0.5))*pitch,0.3,px)
    }else{
      voro(u,v,8.75,0.62,sd);
      const x=u-vDx,y=v-vDy,room=R-hyp(mx(0,abs(x)-L),y),
        a=mn(4.2,mn(room-0.18,cellInr(vI,vJ,8.75,0.62,sd))),angle=PI*h2(vI,vJ,8298);
      if(a>2.3)N=nucl(vDx,vDy,a,a*0.83,cos(angle),sin(angle),px,2.31,0.34)
    }
  }
  oH=mix(hollow?0.424:0.406,0.122+N*(1-0.16*sstep(0.46,1.8,px)),w)-0.16*w*(1-w);
  oE=mix(hollow?0.322:0.328,0.36+0.32*line(dep,0.86,px)-0.11*mn(1,N)-0.097*border,w);
  oY=(hollow?0.028:0.031)*(1-w);
  if(stainMode==='inhibin')oMarker=mix(0.32,sexCordDAB(gX,gY,px,0.31+0.44*h2(sd,0,16529),N?nM:0),w)
}
function slctLeydig(x,y,px,u,v,R,L,sd){
  gLab=SLCT+'Leydig cell';
  const w=det(px,1.3,6);
  let N=0,E=0;
  if(w){
    unitBorder(u,v,15.4,0.67,sd);
    const a=u-vDx,b=v-vDy,room=R-hyp(mx(0,abs(a)-L),b),
      r=mn(3.81,mn(room-0.18,cellInr(vI,vJ,15.4,0.67,sd)));
    if(r>2.61)N=nucl(vDx,vDy,r,r*0.93,1,0,px,2.06,0.61);
    E=0.847+0.28*(h2(vI,vJ,8299)-0.5)+0.13*speck(x/1.75,y/1.74)
      -0.34*line(vB,0.49,px)-0.47*mn(1,N)
  }
  oH=mix(0.152,0.038+N,w);oE=mix(0.69,E,w);oY=0.006*(1-w);
  if(stainMode==='inhibin')oMarker=mix(0.59,sexCordDAB(x,y,px,0.67+0.21*h2(sd,0,16530),N?nM:0),w)
}
// How cellular the stroma is at a place, 0 to 1, as slctTumor finds it.
function slctBulk(x,y,o){
  let free=-1000*sdf(o.sh,x/1000,y/1000)-162;
  if(abs(x+52000)<850&&abs(y-835000)<750)for(const sh of o.glands)free=mn(free,1000*sdf(sh,x/1000,y/1000));
  return sstep(-62,103,slctEdge(x,y,vnoise(x/786,y/697,8291)))*sstep(19,87,free)
}
function slctStroma(x,y,px,bulk,loose,room,o){
  const w=det(px,1.2,5.3),amt=mix(0.62-0.48*loose,0.291,bulk);
  gLab=SLCT+(bulk>0.46?'cellular stroma':loose>0.56?'edematous stroma':'fibrous septum');
  if(px<CELL_PX)cellEdge=true;
  // Where the cellular stroma sets in, each cell of either tissue is there or not.
  fibFew=1-bulk;fibro(x,y,px,amt,8300);fibFew=1;
  oH-=bulk*FIBH*(1-det(px,2,5));oE*=1-0.05*sstep(0.5,4,px);
  if(px<5&&px>=CELL_PX)oH*=sstep(0,8,room);
  if(bulk>0){
    let N=0;
    if(w){
      voro(x,y,10.62,0.69,8301);
      const i=vI,j=vJ,dx=vDx,dy=vDy,z=0.12+h2(i,j,8303)*0.88;
      if(z<bulk+0.12&&(z<bulk-0.12||z<slctBulk(x-dx,y-dy,o))){
        const ang=PI*vnoise((x-dx)/61,(y-dy)/79,8302),a=mn(4.21,cellInr(i,j,10.62,0.69,8301)),c=cos(ang),s=sin(ang);
        N=nucl(dx,dy,a,a*0.68,c,s,px,2.18,0.35);
        if(px<CELL_PX&&(N>0||cellTry)&&!cellAsk(i,j,8301,dx,dy,a,a*0.68,c,s))N=0;
        vI=i;vJ=j;vDx=dx;vDy=dy
      }
    }
    if(N>0&&px>=CELL_PX){
      // Reserve space for the entire nucleus at its centre.
      const m=slctNearest(x-vDx,y-vDy,o),p=o.profiles,kind=p[m+9];
      if(kind){
        const a=vDx-p[m+2],b=vDy-p[m+3],c=p[m+4],s=p[m+5],
          clearance=kind===1?hyp(a,b)-mn(p[m+6],8+6*h2(vI,vJ,8293)):
            hyp(mx(0,abs(a*c+b*s)-p[m+7]),b*c-a*s)-p[m+6];
        N*=sstep(2.7,3.75,clearance)
      }
    }
    oH+=sstep(0.1,4.2,room)*mix(0.297,0.064,w)*bulk+(px<CELL_PX?1:sstep(-0.5,1.55,room))*N*w;
    oY=0.029*bulk*(1-w)
  }
}
