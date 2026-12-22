// Langerhans cell histiocytosis, Erdheim–Chester disease and Rosai–Dorfman
// disease. Each has one population of cells, the same at every site. A
// site supplies o.room(x,y,o), the depth of a point within the lesion in
// µm. Every cell asks it once, at its own centre, and is drawn whole or
// left out. The host draws its stroma first and the cells are laid over it.
const LCHN='Langerhans cell histiocytosis · ',ECDN='Erdheim–Chester disease · ',RDDN='Rosai–Dorfman disease · ';
// Active marker: 1 S100, 2 CD1a, 3 langerin, 4 CD163, otherwise 0.
function hxStain(){
  return !immuneStain?0:stainMode==='s100'?1:stainMode==='cd1a'?2:stainMode==='langerin'?3:stainMode==='cd163'?4:0
}
// Each lattice is turned by its own angle, so that no two share a grain.
let hxCount=0;
// The cell that owns the last point asked about: lattice indices, offset
// from its centre and distance. Asking a site can look at other lattices.
let hbI=0,hbJ=0,hbX=0,hbY=0,hbF=0,hbK=0;
function hxOwner(){hbI=vI;hbJ=vJ;hbX=vDx;hbY=vDy;hbF=vF}
function hxSite(o){o.hx=++hxCount;return NEW(o)}
// Distance to the border of the cell that voro3 has just found at this
// point, with rounded corners. Every border of the cell is asked, so the
// outline runs smoothly from one neighbour to the next.
function hxGap(x,y,size,round){
  const qx=x/size,qy=y/size,fx=qx-floor(qx),fy=qy-floor(qy),bx=-vDx/size,by=-vDy/size;
  let m=1e9,n=1e9;
  for(let p=0;p<18;p+=2){
    const cx=lobSites[p]-fx,cy=lobSites[p+1]-fy,u=cx-bx,v=cy-by,l=u*u+v*v;
    if(l<1e-9)continue;
    const d=((bx+cx)*u+(by+cy)*v)/sqrt(l);
    if(d<m){n=m;m=d}else if(d<n)n=d
  }
  const c=mx(0,round-0.5*(n-m)*size);
  return 0.5*m*size-c*c/(4*round)
}

// ----- Langerhans cell histiocytosis -----
// Eosinophils gather in clusters, a few of them around a necrotic centre.
function lchEos(x,y){
  return sstep(0.37,0.82,0.55*vnoise((0.8*x-0.6*y)/305,(0.6*x+0.8*y)/264,8000)+0.45*vnoise(x/97,y/88,8011))
}
let hxAR=0,hxAbs=null;
function lchAbscess(x,y,o){ // µm inside an eosinophilic abscess. hxAR: its radius
  voro(x,y,1340,0.72,8012);
  hxAR=0;
  if(vF>390||h2(vI,vJ,8013)>0.52)return -400;
  const i=vI,j=vJ,f=vF,k=((i+j*3)&7)*4;
  if(!hxAbs)hxAbs=new Float64Array(8*4);
  const p=hxAbs;
  if(p[k]!==i||p[k+1]!==j||p[k+2]!==o.hx){
    const r=122+128*h2(i,j,8014),room=o.room(x-vDx,y-vDy,o);
    p[k]=i;p[k+1]=j;p[k+2]=o.hx;p[k+3]=room<r+130?0:r
  }
  const r=p[k+3];
  if(!r)return -400;
  hxAR=r;
  if(r-f< -90)return r-f;
  return r-f+52*(vnoise(x/84,y/79,8015)-0.5)+17*(vnoise(x/27,y/29,8016)-0.5)
}
// Osteoclast-like giant cells on a sparse lattice of their own.
let hgX=0,hgY=0,hgI=0,hgJ=0,hgR=0,hxGiants=null;
function lchGiant(x,y,o){
  voro(x,y,158,0.52,8020);
  hgX=vDx;hgY=vDy;hgI=vI;hgJ=vJ;hgR=0;
  if(vF>44)return 0;
  const i=vI,j=vJ,k=((i+j*7)&31)*4;
  if(!hxGiants)hxGiants=new Float64Array(32*4);
  const p=hxGiants;
  if(p[k]!==i||p[k+1]!==j||p[k+2]!==o.hx){
    const cx=x-hgX,cy=y-hgY,r=19+11*h2(i,j,8021);
    p[k]=i;p[k+1]=j;p[k+2]=o.hx;
    p[k+3]=h2(i,j,8022)<(o.giants===undefined?0.24:o.giants)&&o.room(cx,cy,o)>r+9&&lchAbscess(cx,cy,o)< -30?r:0
  }
  return hgR=p[k+3]
}
function lchGiantEdge(x,y){
  return hgR-hyp(hgX*1.09,hgY*0.94)+7*(vnoise(x/14,y/13,8023)-0.5)+2.1*speck(x*0.31,y*0.31)
}
// One lattice for the infiltrate. Kind: 0 none, 1 Langerhans cell,
// 2 eosinophil, 3 lymphocyte, 4 nuclear dust, 5 macrophage.
const LCS=12.9,LCJ=0.74;
let lchSites=null;
function lchSite(i,j,o){
  const k=((i+j*29)&255)*5;
  if(!lchSites)lchSites=new Float64Array(256*5);
  const p=lchSites;
  if(p[k]===i&&p[k+1]===j&&p[k+2]===o.hx)return k;
  const h=hi(i,j,8001),u=(i+0.5+((h&65535)/65536-0.5)*LCJ)*LCS,v=(j+0.5+((h>>>16)/65536-0.5)*LCJ)*LCS,
    x=(12*u-5*v)/13,y=(12*v+5*u)/13;
  p[k]=i;p[k+1]=j;p[k+2]=o.hx;p[k+3]=0;
  const fit=cellInr(i,j,LCS,LCJ,8001),r=p[k+4]=mn(6.2,fit),room=o.room(x,y,o);
  if(room<r+0.4)return k;
  if(lchGiant(x,y,o)&&lchGiantEdge(x,y)> -r-0.8)return k;
  const t=h2(i,j,8002),q=h2(i,j,8003),a=lchAbscess(x,y,o);
  let kind;
  if(a>0.46*hxAR&&hxAR)kind=t<0.27?2:t<0.72?4:0;
  else if(a>0)kind=t<0.84?2:t<0.93?1:0;
  else{
    const e=0.05+0.78*lchEos(x,y),s=(o.dense||1)*(0.90+0.12*sstep(6,60,room));
    kind=q>s?0:t<e?2:t>0.962?3:t>0.936?5:1
  }
  // A crowded site has no room for a whole granulocyte or macrophage.
  if((kind===2&&fit<4.1)||(kind===5&&fit<4.7))kind=1;
  p[k+3]=kind;
  return k
}
// Oval, reniform and folded nuclei with a fine longitudinal groove.
// Chromatin is open and the nucleoli are inconspicuous. A reniform or
// folded nucleus is two blunt lobes set at an angle about a notch.
function lchNucleus(dx,dy,i,j,fit,px){
  const a=TAU*h2(i,j,8005),c=cos(a),s=sin(a),z=h2(i,j,8006),f=h2(i,j,8007),q=h2(i,j,8008),
    g=mn(1,fit/5.6),u=(dx*c+dy*s)/g,v=(dy*c-dx*s)/g,dens=1.6+0.34*z;
  let h,w,A;
  if(f<0.36){
    A=4.55+0.55*z;w=v+0.022*(u*u-7);
    h=nucl(u,w,A,2.95+0.5*q,1,0,px/g,dens,0.64)
  }else{
    // The notch deepens from a bean to a sharply folded profile.
    const e=f<0.74?1.9:0.55,l=sqrt(u*u+e*e)-0.62*e,t=(f<0.74?0.30:0.47)+0.13*z,lop=1+(u<0?0.17:-0.1)*(q-0.3);
    A=4.9;w=v+t*(l-2.1);
    h=nucl(l-2.02,w,2.72*lop,(2.62+0.36*q)*lop,1,0,px/g,dens,0.64)
  }
  if(px<1.1&&nM>0&&z>0.15){
    const y=w-0.9*(q-0.5)-0.30*sin(1.1*u+6*z),m=nM*det(px,0.36,1.1)*sstep(A,0.62*A,abs(u));
    h+=m*(0.8*line(abs(y),0.16,px)-0.25*line(abs(y-0.5),0.2,px))
  }
  return h
}
// CD1a is strongest at the surface, but it fills the cytoplasm as well and
// gathers beside the nucleus. Its strength varies from cell to cell, and a
// little of the cytoplasm above and below the nucleus shows through it.
function lchCd1a(dx,dy,rim,q,n,grain,g2,i,j){
  const a=TAU*h2(i,j,8027),u=dx-3.1*cos(a),v=dy-3.1*sin(a),k=0.72+0.5*q,
    c=0.58+0.17*grain+0.11*g2+0.28*exp(-(u*u+v*v)/3.4)+0.33*sstep(2.3+0.7*grain,0.1,rim);
  return k*c*(1-0.86*n)
}
// Lay the infiltrate over the stroma. z is the room at this point. As the
// nuclei blur, the same stain passes less light, so haematoxylin gives way
// a little before the cells fade into their measured mean.
// amt and seed ask for a collagenous stroma, which is drawn only where the
// cells leave it in view.
function lchCells(x,y,px,z,o,amt,seed){
  const w=det(px,1.25,7),mk=hxStain(),a=lchAbscess(x,y,o),ar=hxAR,name=gLab;
  let m=0,h=0,e=0,r=0,pus=0;
  if(w){
    if(lchGiant(x,y,o)&&(m=aa(lchGiantEdge(x,y),px+0.3))>0){
      const n=5+floor(8*h2(hgI,hgJ,8024)),q=0.56*hgR/sqrt(n),t=TAU*h2(hgI,hgJ,8025);
      for(let l=0;l<n;l++){
        const b=t+2.4*l,R=q*sqrt(l+0.4)*1.18,H=nucl(hgX-R*cos(b),hgY-R*sin(b),mn(4.1,q*0.93),mn(3.2,q*0.73),cos(b*1.7),sin(b*1.7),px,1.66,0.6);
        h=mx(h,H)
      }
      h+=0.07;e=0.62+0.12*speck(x*0.7,y*0.7)+0.14*(vnoise(x/9,y/9,8026)-0.5);
      if(m>0.5)gLab=LCHN+'multinucleated giant cell'
    }else{
      const X=(12*x+5*y)/13,Y=(12*y-5*x)/13;
      voro3(X,Y,LCS,LCJ,8001);
      const i=vI,j=vJ,dx=vDx,dy=vDy,f=vF,gap=hxGap(X,Y,LCS,4.4),k=lchSite(i,j,o),kind=lchSites[k+3],fit=lchSites[k+4];
      if(kind===1){
        const grain=speck(x*0.62,y*0.62),rim=mn(gap,7.9-f)+0.42*grain-0.12,q=h2(i,j,8004);
        m=aa(rim,px+0.25);
        if(m){
          h=0.045+lchNucleus(dx,dy,i,j,fit,px);
          const n=nM;
          e=mix(0.30+0.10*q+0.075*grain+0.11*sstep(1.3,0,rim),0.17,n);
          if(n>0.5&&px<1.6)gLab=LCHN+'grooved nucleus';
          else if(m>0.5)gLab=LCHN+'Langerhans cell';
          if(mk&&mk<4){
            const g2=speck(x*1.7,y*1.7);
            oMarker=m*(mk===1?mix(0.47+0.22*q+0.10*grain,0.74+0.16*q,n):
              mk===2?lchCd1a(dx,dy,rim,q,n,grain,g2,i,j):
              (1-n)*c01(0.31+0.13*q+0.48*g2+0.34*grain+0.36*sstep(4.2,1,abs(f-4.6)*3)))
          }
        }
      }else if(kind===2){
        const s=6.05/mn(5.35,fit),oh=oH,oe=oE;
        oH=0;oE=0;oR=0;
        m=leuko(dx*s,dy*s,f*s,px*s,0.945+0.046*h2(i,j,8009));
        h=oH/mx(m,1e-3);e=oE/mx(m,1e-3);r=0.92*oR/mx(m,1e-3);
        oH=oh;oE=oe;oR=0;
        if(m>=0.5)gLab=px<1.5?'Eosinophil':LCHN+'Langerhans cells and eosinophils'
      }else if(kind===3){
        h=nucl(dx,dy,mn(fit*0.9,3.05),mn(fit*0.86,2.9),1,0,px,2.35,0.1);m=nM;
        if(m){h/=m;e=0.12;if(m>0.5&&px<1.6)gLab='Lymphocyte'}
      }else if(kind===4){
        const q=h2(i,j,8008),a=TAU*q,c=cos(a),s=sin(a),u=dx*c+dy*s,v=dy*c-dx*s;
        h=1.9;e=0.4;m=aa(mn(1.75,fit)*(0.42+0.6*q)-hyp(u*0.62,v)+0.5*speck(x,y),px)
      }else if(kind===5){
        const rim=mn(gap,7.2-f)+0.6*speck(x*0.4,y*0.4)-0.3;
        m=aa(rim,px+0.35);
        if(m){
          h=0.03+nucl(dx+1.1,dy,mn(3.3,fit*0.7),mn(2.7,fit*0.6),0.6,0.8,px,1.6,0.6);
          e=0.25+0.12*speck(x*0.55,y*0.55);
          if(mk===4)oMarker=m*(1-nM)*(0.58+0.22*speck(x,y));
          if(m>0.5&&px<1.6)gLab='Macrophage'
        }
      }
      if(kind!==4&&ar)pus=sstep(0.34*ar,0.62*ar,a)
    }
  }
  // Collagen is drawn only where the cells leave it in view.
  if(amt){if(m<1)hxFibrous(x,y,px,amt,seed,o);else{oH+=FIBH;oE+=0.98*amt}}
  let bH=oH,bE=oE,fH=0,fE=0,fR=0,fM=0;
  if(w<1){
    // Measured means for sheets, clusters of eosinophils and necrosis.
    // The stroma shows between the cells, more of it among eosinophils.
    const k=sstep(-5-0.5*px,9+0.5*px,z)*(o.dense||1),
      s=sstep(-20-px,14+px,a),e=mix(lchEos(x,y),1,s),n=ar?sstep(-20-px,20+px,a-0.46*ar):0;
    fH=mix(bH,0.189-0.046*e-0.03*s-0.025*n+(px>4?0.05*sstep(4,8,px)*lowGrain(x,y):0),k);
    fE=mix(bE,0.178-0.058*e+0.11*n+(0.335+0.20*e)*bE,k);
    fR=(0.036+0.10*e-0.075*n)*k;
    if(mk)fM=k*(1-n)*(1-0.59*e)*(mk===1?0.43:mk===2?0.418:mk===3?0.265:0.005);
    if(k>0.5&&!o.keepName&&gLab===name)gLab=LCHN+(n>0.5?'eosinophilic abscess':'Langerhans cells and eosinophils')
  }
  if(w){
    if(pus&&m<1){
      // Granular necrotic debris fills the centre of an abscess.
      bE=mix(bE,0.62+0.23*speck(x*0.9,y*0.9)+0.2*(vnoise(x/7,y/7,8017)-0.5),pus);bH=mix(bH,0.055,pus);
      if(m<0.5&&pus>0.5)gLab=LCHN+'eosinophilic abscess'
    }
    oH=mix(bH,h*(1-0.14*sstep(0.6,3,px)),m);oE=mix(bE,e,m);oR=r*m
  }
  if(w<1){
    oH=mix(fH,oH,w);oE=mix(fE,oE,w);oR=mix(fR,oR,w);
    // Halfway, an uneven stain and an even one together pass too much light.
    oMarker=mix(fM,oMarker,w)*(1+0.25*w*(1-w))
  }
}

// ----- Erdheim–Chester disease -----
// Foamy histiocytes in sheets and cords between bands of collagen.
function ecdFoam(x,y,o){ // share of the sites that hold a foam cell
  const u=0.8*x-0.6*y,v=0.6*x+0.8*y,t=0.6*vnoise(u/342,v/251,8200)+0.4*vnoise(u/93,v/108,8203);
  return c01((o.foam===undefined?0.72:o.foam)+2.5*(t-0.5))
}
// Touton cells: a wreath of nuclei about a homogeneous centre, with a
// foamy rim outside it.
let ecdGiants=null;
function ecdTouton(x,y,o){
  voro(x,y,176,0.52,8220);
  hgX=vDx;hgY=vDy;hgI=vI;hgJ=vJ;hgR=0;
  if(vF>45)return 0;
  const i=vI,j=vJ,k=((i+j*7)&31)*4;
  if(!ecdGiants)ecdGiants=new Float64Array(32*4);
  const p=ecdGiants;
  if(p[k]!==i||p[k+1]!==j||p[k+2]!==o.hx){
    const cx=x-hgX,cy=y-hgY,r=22+10.5*h2(i,j,8221);
    p[k]=i;p[k+1]=j;p[k+2]=o.hx;
    p[k+3]=h2(i,j,8222)<(o.giants===undefined?0.34:o.giants)&&o.room(cx,cy,o)>r+4&&ecdFoam(cx,cy,o)>0.42?r:0
  }
  return hgR=p[k+3]
}
const ECS=20.5,ECJ=0.84;
let ecdSites=null;
function ecdSite(i,j,o){
  const k=((i+j*29)&255)*5;
  if(!ecdSites)ecdSites=new Float64Array(256*5);
  const p=ecdSites;
  if(p[k]===i&&p[k+1]===j&&p[k+2]===o.hx)return k;
  const h=hi(i,j,8201),u=(i+0.5+((h&65535)/65536-0.5)*ECJ)*ECS,v=(j+0.5+((h>>>16)/65536-0.5)*ECJ)*ECS,
    x=0.96*u-0.28*v,y=0.96*v+0.28*u,
    fit=cellInr(i,j,ECS,ECJ,8201);
  p[k]=i;p[k+1]=j;p[k+2]=o.hx;p[k+3]=0;p[k+4]=fit;
  if(o.room(x,y,o)>fit*1.06+1.6&&h2(i,j,8202)<ecdFoam(x,y,o)&&!(ecdTouton(x,y,o)&&hyp(hgX,hgY)<hgR+fit+1))p[k+3]=1;
  return k
}
// µm inside the foam cell that owns this point, below zero outside.
function ecdBody(x,y,o){
  const u=x+1.5*speck(x*0.17,y*0.17)+0.35*speck(x*0.6,y*0.6),v=y+1.5*speck(y*0.17+41,x*0.17)+0.35*speck(y*0.6,x*0.6+23);
  const X=0.96*u+0.28*v,Y=0.96*v-0.28*u;
  voro3(X,Y,ECS,ECJ,8201);hxOwner();
  const g=hxGap(X,Y,ECS,5);
  hbK=ecdSite(hbI,hbJ,o);
  return ecdSites[hbK+3]?mn(g-0.05,13.6-hbF):-9
}
// Foam left by the extracted lipid. Vacuoles of uneven size are pressed
// together, and thin wisps of cytoplasm run between them. Each vacuole is
// clear to a different degree, because the section is thicker than most of
// them. fine: 0 large vacuoles, 1 small ones that read as granular
// cytoplasm. Returns the share that is clear.
function hxVacuoles(x,y,px,fine,small){
  const w=det(px,1.2,2.8),mean=0.487-0.226*fine; // measured
  if(!w)return mean;
  // Each vacuole is a soft-edged disc that reaches its nearest neighbour,
  // so their sizes vary as their spacing does. The lattice is gently bent.
  const X=x+1.5*speck(x*0.11,y*0.11),Y=y+1.5*speck(y*0.11+57,x*0.11),S=small?1.9:3.5;
  voro(X,Y,S,0.86,8205);
  const h=h2(vI,vJ,8206),r=cellInr(vI,vJ,S,0.86,8205)*(0.98+0.16*h),e=0.09*S+0.3*px,
    v=(0.50+0.46*h2(vI,vJ,8207))*sstep(-e,e,r-vF),
    // Smaller vacuoles above and below blur what lies between the discs.
    f=c01(0.46+0.62*speck(x*0.88+13,y*0.88)+0.34*speck(x*2.1,y*2.1+9)),
    c=mix(1-(1-v)*(1-0.55*f),0.30*v+0.36*f,fine);
  return w<1?mix(mean,c,w):c
}
let ecdLy=null;
function ecdLymph(i,j,o){ // sparse lymphocytes, clear of the larger cells
  const k=((i+j*17)&127)*4;
  if(!ecdLy)ecdLy=new Float64Array(128*4);
  const p=ecdLy;
  if(p[k]===i&&p[k+1]===j&&p[k+2]===o.hx)return p[k+3];
  const h=hi(i,j,8210),x=(i+0.5+((h&65535)/65536-0.5)*0.8)*12.5,y=(j+0.5+((h>>>16)/65536-0.5)*0.8)*12.5,
    d=0.07+0.45*sstep(0.62,0.8,vnoise(x/148,y/139,8211));
  p[k]=i;p[k+1]=j;p[k+2]=o.hx;
  let r=0;
  if(h2(i,j,8212)<d&&o.room(x,y,o)>4){
    r=mn(3.0,cellInr(i,j,12.5,0.8,8210)*0.95);
    if(ecdTouton(x,y,o)&&hyp(hgX,hgY)<hgR+r+2||ecdBody(x,y,o)> -r-1.5)r=0;
    else if(r){
      // Look at the four sides too. The nearest foam cell may lie across a border.
      for(let q=0;q<4&&r;q++)if(ecdBody(x+(q<2?(q?4:-4):0),y+(q>1?(q>2?4:-4):0),o)>0.6)r=0
    }
  }
  return p[k+3]=r
}
function ecdCells(x,y,px,z,o,amt,seed){
  const w=det(px,1.4,7.8),mk=hxStain(),name=gLab;
  let m=0,h=0,e=0;
  if(w){
    if(ecdTouton(x,y,o)){
      // The cell is seldom round. Squeeze it along an axis of its own and
      // let its outline and its ring of nuclei wander.
      const T=TAU*h2(hgI,hgJ,8226),ct=cos(T),st=sin(T),el=1+0.24*h2(hgI,hgJ,8227),
        gx=(hgX*ct+hgY*st)*el,gy=(hgY*ct-hgX*st)/sqrt(el),
        a=atan2(gy,gx),r=hyp(gx,gy),R=hgR,wob=vnoise(x/19,y/18,8223)-0.5,edge=R-r+8.5*wob+0.9*speck(x*0.3,y*0.3)-1;
      m=aa(edge,px+0.3);
      if(m){
        const c=(0.47+0.08*h2(hgI,hgJ,8228))*R,n=mx(7,floor(TAU*c/6.4)),t=(a/TAU+0.5)*n,
          open=0.2*h2(hgI,hgJ,8229)*n,rr=r-4.2*wob,inner=sstep(c+2.6,c-2.8,rr);
        let hn=0,nm=0;
        for(let q=floor(t)-1;q<=floor(t)+1;q++){
          const l=((q%n)+n)%n,k=hgI*31+l;
          if(l+0.5<open)continue;                              // the wreath is often incomplete
          const g=h2(k,hgJ,8224),z=h2(k,hgJ,8225),e=h2(k,hgJ,8230),b=((l+0.5+0.9*(g-0.5))/n-0.5)*TAU,
            d=c+5.4*(z-0.5),X=gx-d*cos(b),Y=gy-d*sin(b),B=b+1.5*(e-0.5),
            H=nucl(X*cos(B)+Y*sin(B),Y*cos(B)-X*sin(B),2.55+0.65*g,3.2+0.95*e,1,0,px,1.36+0.5*z,0.62-0.2*e);
          hn=H>hn?H:mx(hn,hn+0.35*H*(nM>0.5?1:0));nm=mx(nm,nM)
        }
        const g=speck(x*0.6,y*0.6),v=inner<1&&nm<0.95?hxVacuoles(x,y,px,0.75*sstep(c+6,c+1,rr),false)*sstep(0,1.1,edge)*(1-inner)*(1-0.5*nm):0;
        h=mix(0.05-0.035*v,0.085,inner)+hn;
        e=mix(0.40-0.36*v+0.05*g+0.05*sstep(1.4,0,edge),0.60+0.05*g+0.10*(vnoise(x/6,y/6,8231)-0.5),inner);
        e=mix(e,0.24,nm);
        if(m>0.5)gLab=ECDN+'Touton giant cell';
        if(mk===4)oMarker=m*(1-nm)*(1-0.9*v)*mix(0.72+0.12*g,0.42,inner)
      }
    }
    if(m<=0){
      const b=ecdBody(x,y,o);
      if(b>0||b> -1&&b> -px){
        // Some cells hold less lipid and look finely granular. The section
        // misses the nucleus of about one cell in six.
        const i=hbI,j=hbJ,dx=hbX,dy=hbY,fit=ecdSites[hbK+4],a=TAU*h2(i,j,8204),z=h2(i,j,8208),l=h2(i,j,8213),
          q=mn(4.6,mx(0,fit-4.4))*sqrt(h2(i,j,8207)),X=dx-q*cos(a),Y=dy-q*sin(a),grain=speck(x*0.7,y*0.7),
          fine=l>0.8?0.85:0.34*l;
        m=aa(b,px+0.2);
        let n=0,nm=0,R=9;
        if(h2(i,j,8209)>0.16){
          // Round to oval, a few of them indented by a vacuole.
          const c=cos(a*3),s=sin(a*3),U=X*c+Y*s,V=Y*c-X*s;
          n=nucl(U,V+(z<0.4?0.05*U*U-0.3:0),2.95+0.95*z,2.45+0.55*l,1,0,px,1.36+0.42*h2(i,j,8214),0.66-0.24*z);nm=nM;R=hyp(X,Y)
        }
        // Vacuoles are finer beside the nucleus.
        const v=nm<0.95?hxVacuoles(x,y,px,mx(fine,0.8*sstep(6.6,3,R)),fine>0.6)*sstep(-0.1,0.9,b)*(1-0.5*nm):0;
        h=0.045+n-0.032*v;
        e=mix(0.37+0.05*grain+0.07*sstep(1.0,0,b)-0.33*v,0.19,nm);
        if(m>0.5)gLab=ECDN+'foamy histiocyte';
        if(mk===4)oMarker=m*(1-nm)*(1-0.9*v)*c01(0.62+0.2*l+0.16*grain+0.2*sstep(1.4,0,b))
      }else{
        voro(x,y,12.5,0.8,8210);
        const dx=vDx,dy=vDy,i=vI,j=vJ;
        if(vF<3.4){
          const r=ecdLymph(i,j,o);
          if(r){h=nucl(dx,dy,r,r*0.94,1,0,px,2.35,0.1);m=nM;if(m){h/=m;e=0.12;if(m>0.5&&px<1.6)gLab='Lymphocyte'}}
        }
      }
    }
  }
  if(amt){if(m<1)ecdStroma(x,y,px,amt,seed,o);else{oH+=FIBH;oE+=0.98*amt}}
  const bH=oH,bE=oE;
  let fH=0,fE=0,fR=0,fM=0;
  if(w<1){
    const q=sstep(-7-0.5*px,11+0.5*px,z),f=ecdFoam(x,y,o),k=q*(0.16+0.84*f);
    fH=mix(bH,0.077+(px>4?0.03*sstep(4,8,px)*lowGrain(x,y):0),k);fE=mix(bE,0.252,k);
    fR=0.031*k*(1.7-0.7*k);
    if(mk===4)fM=q*f*0.40;
    if(k>0.5&&!o.keepName&&gLab===name)gLab=ECDN+'foamy histiocytes'
  }
  if(w){
    // Blurred nuclei and vacuoles let through a little more light.
    const t=sstep(1.8,4,px);
    oH=mix(bH,h*(1-0.09*sstep(0.6,3,px)-0.11*t),m);oE=mix(bE,e*(1-0.065*t),m)
  }
  if(w<1){oH=mix(fH,oH,w);oE=mix(fE,oE,w);oR=mix(fR,oR,w);oMarker=mix(fM,oMarker,w)}
}
// Collagen between the cells. A fibroblast that would reach into a foam
// cell is left out whole.
function ecdStroma(x,y,px,amt,seed,o){
  fibro(x,y,px,amt,seed);
  if(px<5&&oH>FIBH){
    const u=x-vDx,v=y-vDy,c=fbC,s=fbS;
    if(ecdBody(u,v,o)> -4||ecdBody(u+5*c,v+5*s,o)> -1||ecdBody(u-5*c,v-5*s,o)> -1||ecdTouton(u,v,o)&&hyp(hgX,hgY)<hgR+8)oH=FIBH
  }
}

// ----- Rosai–Dorfman disease -----
// Very large pale histiocytes with intact cells in their cytoplasm. Small
// lymphocytes and plasma cells lie between them, darker in some fields.
const RDS=43,RDJ=0.78;
function rddPale(x,y,o){ // share of the sites that hold a large histiocyte
  const u=0.8*x-0.6*y,v=0.6*x+0.8*y,t=0.62*vnoise(u/388,v/301,8100)+0.38*vnoise(u/137,v/151,8103);
  return c01((o.pale===undefined?0.66:o.pale)+3.1*(t-0.5))
}
let rddSites=null;
function rddSite(i,j,o){
  const k=((i+j*29)&127)*5;
  if(!rddSites)rddSites=new Float64Array(128*5);
  const p=rddSites;
  if(p[k]===i&&p[k+1]===j&&p[k+2]===o.hx)return k;
  const h=hi(i,j,8101),u=(i+0.5+((h&65535)/65536-0.5)*RDJ)*RDS,v=(j+0.5+((h>>>16)/65536-0.5)*RDJ)*RDS,
    x=0.96*u-0.28*v,y=0.96*v+0.28*u,
    fit=cellInr(i,j,RDS,RDJ,8101);
  p[k]=i;p[k+1]=j;p[k+2]=o.hx;p[k+3]=0;p[k+4]=fit;
  // The room bounds the radius, so a cell beside the edge is smaller.
  const room=(o.big||o.room)(x,y,o);
  if(room>12.5&&h2(i,j,8102)<rddPale(x,y,o))p[k+3]=mn(room-1.5,19+7*h2(i,j,8104));
  return k
}
function rddBody(x,y,o){ // µm inside a large histiocyte, below zero outside
  const X=0.96*x+0.28*y,Y=0.96*y-0.28*x;
  voro3(X,Y,RDS,RDJ,8101);hxOwner();
  const g=hxGap(X,Y,RDS,15);
  hbK=rddSite(hbI,hbJ,o);
  const r=rddSites[hbK+3];
  return r?sMin(g-0.9,r-hbF,3):-30
}
const RLS=8.9,RLJ=0.66;
let rddLy=null;
// Kind: 0 none, 1 lymphocyte, 2 plasma cell. Lattice turned against the first.
function rddLymph(i,j,o){
  const k=((i+j*29)&255)*5;
  if(!rddLy)rddLy=new Float64Array(256*5);
  const p=rddLy;
  if(p[k]===i&&p[k+1]===j&&p[k+2]===o.hx)return k;
  const h=hi(i,j,8110),u=(i+0.5+((h&65535)/65536-0.5)*RLJ)*RLS,v=(j+0.5+((h>>>16)/65536-0.5)*RLJ)*RLS,
    x=0.8*u-0.6*v,y=0.8*v+0.6*u,fit=cellInr(i,j,RLS,RLJ,8110),t=h2(i,j,8111);
  p[k]=i;p[k+1]=j;p[k+2]=o.hx;p[k+3]=0;p[k+4]=fit;
  const plasma=fit>3.45&&t<rddPlasma(x,y,o),r=plasma?mn(4.7,fit):mn(2.9,fit*0.94);
  if(!plasma&&t>(o.lymph||0.86)||o.room(x,y,o)<r+0.5||rddBody(x,y,o)> -r-0.4)return k;
  if(rddBody(x+r,y,o)>0||rddBody(x-r,y,o)>0||rddBody(x,y+r,o)>0||rddBody(x,y-r,o)>0)return k;
  p[k+3]=plasma?2:1;p[k+4]=r;
  return k
}
function rddPlasma(x,y,o){return 0.16+(o.plasma||0.5)*sstep(0.42,0.68,vnoise(x/171,y/159,8112))}
// zb is the room for histiocytes, where it is less than that of the rest.
function rddCells(x,y,px,z,o,zb,amt,seed){
  const w=det(px,1.3,8),mk=hxStain();
  if(amt&&w<1)hxFibrous(x,y,px,amt,seed,o);
  let bH=oH,bE=oE;
  let fH=0,fE=0,fM=0,fR=0;
  if(w<1){
    const k=sstep(-9-0.5*px,14+0.5*px,z),c=rddPale(x,y,o)*(zb===undefined?1:sstep(-0.5*px,14+0.5*px,zb));
    fH=mix(bH,(0.262-0.148*c)*(1-0.75*mx(0,bE-0.41))+(px>4?0.06*sstep(4,8,px)*lowGrain(x,y):0),k);
    fE=mix(bE,0.176*c-0.06+(0.872-0.58*c)*bE,k);fR=(0.080-0.046*c)*k;
    if(mk===1||mk===4)fM=k*c*(mk===1?0.435:0.327);
    if(k>0.5&&!o.keepName)gLab=RDDN+(c>0.45?'sheets of histiocytes':'lymphocytes and plasma cells')
  }
  if(w){
    let m=0,h=0,e=0;
    const b=rddBody(x,y,o);
    if(b> -0.8-px){
      const i=hbI,j=hbJ,dx=hbX,dy=hbY,R=mn(rddSites[hbK+3],rddSites[hbK+4]-0.5),a=TAU*h2(i,j,8105),c=cos(a),s=sin(a),
        u=dx*c+dy*s,v=dy*c-dx*s,grain=speck(x*0.42,y*0.42),fine=speck(x*1.3,y*1.3);
      m=aa(b+0.75*grain+0.3,px+0.5);
      if(m){
        // One large round nucleus, open chromatin and a prominent nucleolus.
        // The edge of a cell, caught by the cut, has none.
        const z1=h2(i,j,8106),A=R<11.5?0.01:mn(6.5,0.43*R)*(0.92+0.16*z1),X=u+0.36*R,nh=nucl(X,v,A,A*0.93,1,0,px,1.36,0.8),nm=nM;
        h=0.018+0.03*mx(0,grain)+nh;
        e=mix(0.232+0.075*grain+0.05*fine+0.16*(vnoise(x/6.5,y/6.5,8107)-0.5)+0.07*sstep(2,0,b),0.15,nm);
        if(nm&&px<2.4){
          const d=aa(0.98+0.5*z1-hyp(X-0.5,v+0.9*(z1-0.5)),px)*nm;
          h+=1.15*d;e+=0.75*d
        }
        if(nm>0.5&&px<1.6)gLab=RDDN+'vesicular nucleus';else if(m>0.5)gLab=RDDN+'large histiocyte';
        if(mk===1)oMarker=m*mix(0.70+0.12*grain+0.06*fine,0.80,nm);
        else if(mk===4)oMarker=m*(1-nm)*c01(0.52+0.21*grain+0.13*fine+0.32*sstep(2.2,0,b));
        // Emperipolesis. Up to five intact cells ride in clear vacuoles on
        // the side of the cell away from the nucleus.
        if(!nm&&R>13.2){
          const t=atan2(v,u),k=Math.round(t/0.78);
          if(abs(k)<=2){
            const g=hi(i*8+k,j,8108);
            if((g&255)<(o.emper===undefined?118:o.emper)){
              const d=mn(0.60*R,R-4.7)-(k&1?2.9:1.1)*((g>>16)&255)/255,T=0.78*k+0.17*((g>>>24)/255-0.5),U=u-d*cos(T),V=v-d*sin(T),r=hyp(U,V),
                f=0.89+0.16*((g>>8)&255)/255,hal=aa(4.05*f-r,px+0.25);
              if(hal){
                const l=nucl(U,V,2.78*f,2.66*f,1,0,px,2.3,0.12);
                h=mix(h,l,hal);e=mix(e,0.035+0.17*nM+0.16*aa(3.35*f-r,px+0.3),hal);
                if(mk)oMarker*=1-hal;
                if(hal>0.5)gLab=RDDN+(nM>0.5?'engulfed lymphocyte':'emperipolesis')
              }
            }
          }
        }
      }
    }
    if(m<1){
      const u0=0.8*x+0.6*y,v0=0.8*y-0.6*x;
      voro(u0,v0,RLS,RLJ,8110);
      const du=vDx,dv=vDy,i=vI,j=vJ,f=vF;
      if(f<5){
        const k=rddLymph(i,j,o),kind=rddLy[k+3],r=rddLy[k+4],dx=0.8*du-0.6*dv,dy=0.8*dv+0.6*du;
        if(kind===1){
          const n=nucl(dx,dy,r,r*(0.88+0.1*h2(i,j,8113)),1,0,px,2.2+0.3*h2(i,j,8114),0.14);
          if(nM){h=n/nM;e=0.13;m=nM;if(m>0.5&&px<1.6)gLab='Lymphocyte'}
        }else if(kind===2){
          const oh=oH,oe=oE;oE=0;
          h=plasmaCell(dx,dy,px,1,r,TAU*h2(i,j,8115));
          const s=5/r,g=TAU*h2(i,j,8115),c=aa((1-hyp((dx*cos(g)+dy*sin(g))*s/5,(dy*cos(g)-dx*sin(g))*s/4.2))*4.2,px);
          m=c;h/=mx(c,1e-3);e=0.29+oE/mx(c,1e-3);oE=oe;oH=oh
        }
      }
    }
    if(amt&&w===1&&m<1){hxFibrous(x,y,px,amt,seed,o);bH=oH;bE=oE}
    oH=mix(bH,h*(1-0.13*sstep(0.6,3,px)),m);oE=mix(bE,e,m)
  }
  if(w<1){oH=mix(fH,oH,w);oE=mix(fE,oE,w);oR=mix(fR,oR,w);oMarker=mix(fM,oMarker,w)}
}
// Haematoxylin and eosin of the lymphoplasmacytic fields, then of the
// sheets of histiocytes.

// ----- normal Langerhans cells -----
// An internal control for S100, CD1a and langerin: a small body in the
// middle of the stratum spinosum with dendrites between the keratinocytes.
// s runs along the surface. room: µm below the granular layer.
function epidermalLangerhans(s,dep,px,j,room){
  const mk=hxStain();
  if(!mk||mk>3)return;
  const mean=mk===3?0.026:0.036,w=det(px,3,11);
  if(!w){oMarker=mean;return}
  const k=floor(s/58),fine=mk===3?0.72:1;
  let m=0,core=99;
  for(let i=k-1;i<=k+1;i++){
    const h=h2(i,3,8500);
    if(h>0.83)continue;
    const u=s-(i+0.5+0.62*(h2(i,4,8501)-0.5))*58,
      v=room-7-0.42*mx(0,j-dep+room-26)-4*(h2(i,5,8502)-0.5);
    if(abs(u)>27||abs(v)>19)continue;
    const r=hyp(u,v),a=atan2(v,u);
    core=mn(core,r);
    m=mx(m,aa(3.5-hyp(u*0.86,v)+0.8*speck(gX*0.7,gY*0.7),px+0.2));
    // Four or five slender processes, longest towards the surface.
    const n=4+floor(2*h2(i,6,8503)),t=a/TAU*n+h2(i,7,8504),q=floor(t+0.5),f=(t-q)*TAU/n+0.10*sin(r/2.7+q),
      z=h2(i*8+((q%n)+n)%n,8,8505),len=7+12*z*(v<0?1:0.6);
    if(r<len)m=mx(m,aa(0.95*(1-0.66*r/len)-r*abs(f),px+0.15))
  }
  // Only S100 stains the nucleus as well.
  if(m&&mk!==1)m*=1-0.8*aa(1.9-core,px);
  oMarker=mix(mean,m*fine*(0.86+0.14*speck(gX*1.4,gY*1.4)),w)
}
