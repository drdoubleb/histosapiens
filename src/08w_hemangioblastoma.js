// A mural nodule on the lateral wall of a cerebellar cyst. The cyst
// displaces the folia but leaves the dentate ribbon in place.
function addHaemangioblastoma(cb){
  const sh=mkShape(crSpline([[-44.29,125.11],[-43.36,123.28],[-41.01,121.78],[-38.33,121.41],
    [-35.44,121.83],[-33.58,122.77],[-32.21,124.52],[-32.12,126.47],[-32.89,128.48],
    [-35.14,130.32],[-38.13,130.88],[-40.67,130.52],[-42.76,129.53],[-44.09,127.64]],true,0.36),2,0.18,false);
  NEW(add('Cerebellum',sh,1.7,hbField,{path:'hemangioblastoma',cb,tcl:hbPrepare}))
}
const HBL='Hemangioblastoma · ';

// Use the normal pial grid only in the vicinity of the cyst. The
// displaced tips of fissures curve around a rim of white matter. Reset
// Purkinje somata along the new granular border so the cells stay whole.
function hbPrepare(o){
  if(o.pia)return;
  o.nodule=mkShape(crSpline([[-44.63,125.54],[-43.91,123.72],[-42.85,122.24],[-41.04,122.59],
    [-40.76,123.1],[-39.85,123.82],[-39.63,124.99],[-40.01,125.7],[-40.54,126.76],
    [-41.65,127.36],[-42.43,127.22],[-43.58,127.26],[-44.75,126.54]],true,0.16),0.28,0.073,false);
  displaceFolia(o);
  o.hbN=new Float64Array(1024*3);o.hbR=new Float64Array(256*5)
}
// Shared with the solid hemispheric medulloblastoma in the same region.
function displaceFolia(o){
  retainFields(o,'pia','pkHead','pk','nodule','hbN','hbR');
  const src=o.cb.pia,h=src.h,[bx0,by0,bx1,by1]=o.box||[30,119.3,46.5,133],p=o.pia=mkShape([bx0,by0,bx1,by0,bx1,by1,bx0,by1],
    0.42,h,false,[src.x0,src.y0]),{d,nx,ny,x0,y0}=p;
  for(let j=0;j<ny;j++)for(let i=0;i<nx;i++){
    const x=x0+i*h,y=y0+j*h;
    d[i+j*nx]=sMin(sdf(src,x,y),sdf(o.sh,-x,y)-1.11,0.4)
  }
  const head=o.pkHead=Object.create(null),n=o.pkN=o.cb.pkN,pk=Array.from(o.cb.pk);
  function link(x,y,i){
    const k=floor(x/210)+n*floor(y/210);
    pk[i+4]=head[k]||0;head[k]=i
  }
  const old=o.cb.pk;
  for(let i=1;i<old.length;i+=5){
    const x=old[i],y=old[i+1],z=sdf(o.sh,-x/1000,y/1000);
    if(z>1.31&&z<1.86)link(x,y,i)
  }
  const rows=contour(i=>d[i]+0.303,nx,ny,x0,y0,h,(f,s)=>{
    for(let i=1;i<d.length;i++)if(d[i-1]>=-0.303&&d[i]<-0.303)s.push(i-1)
  });
  let j=0;
  for(const row of rows){
    let t=0.03;
    for(let i=0;i<row.length;i+=2){
      const x=row[i],y=row[i+1],dx=row[(i+2)%row.length]-x,dy=row[(i+3)%row.length]-y,l=hyp(dx,dy);
      while(t<l){
        const a=x+t*dx/l,b=y+t*dy/l;
        if(sdf(o.sh,-a,b)<1.273&&h2(j,5,153)<0.88){
          const u=sdf(p,a+0.032,b)-sdf(p,a-0.032,b),v=sdf(p,a,b+0.032)-sdf(p,a,b-0.032),r=hyp(u,v);
          if(r>0.038){pk.push(a*1000,b*1000,u/r,v/r,0);link(a*1000,b*1000,pk.length-5)}
        }
        t+=0.052+0.03*h2(++j,1,145)
      }
      t-=l
    }
  }
  o.pk=new Float32Array(pk)
}

// How rich in vessels the tumor is. (The seed was sought so that the fields of the findings stay as they were when the noise was turned off the axes.)
function hbRich(x,y){
  return sstep(0.28,0.76,0.68*vnoise((0.8*x+0.6*y)/720+0.22*speck(y/1100,x/1100),(0.8*y-0.6*x)/720+0.22*speck(x/1100+31,y/1100+7),384460)+0.32*vnoise(x/143,y/177,3944))
}
function hbField(x,y,px,d,o){
  if(d>0.31){cerebellum(x,y,px,-1,o);return}
  if(d>=0){
    // A reactive glial wall, without an epithelial lining.
    natGround(px,sstep(0.002,0.05,d));
    whiteM(x,y,px);
    const q=sstep(0.31,0.023,d),left=natShare(px,sstep(0.002,0.05,d));
    // (its fibers run along the wall)
    const along=speck(cystAlong(x,y)/17,(1000*d+6*speck(x/71,y/71)+2.5*speck(x/21,y/21))/1.7);
    oE+=q*(0.106+0.26*det(px,1,8)*along);
    const w=det(px,1.4,8);
    let h=0;
    if(w){
      voro(x,y,18,0.82,3940);
      // Astrocytes grow fewer away from the cavity, each by its own place.
      if(vF<4.5+px&&h2(vI,vJ,3941)<0.83){
        const g=sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000),a=PI*h2(vI,vJ,3939);
        if(g>0.004&&h2(vI,vJ,3938)<sstep(0.31,0.023,g))
          h=nucl(vDx,vDy,3.91,3.37,cos(a),sin(a),px,1.96,0.52)
      }
    }
    oH=oH*left+mix(0.083*q,h,w);
    if(gliStain===1)oMarker=mx(oMarker*left,q*(0.50+0.40*det(px,1,8)*along)*(1-c01(1.4*h)));
    if(q>0.23)gLab=HBL+'reactive gliosis';
    pzOpen(o);pzRodsDraw(x,y,px,o,HBL);   // (the scar round a slow tumor can hold Rosenthal fibers)
    return
  }
  const edge=1000*sdf(o.nodule,x/1000,y/1000);
  if(edge>=0){
    gLab=HBL+'cyst';
    oE=0.069+0.016*vnoise(x/835,y/1063,3942);
    return
  }
  const depth=mn(-edge,-d*1000);
  gLab=HBL+'mural nodule';
  const rich=hbRich(x,y),w=detL(px,6,30),cell=det(px,1.2,5.8);
  if(w)hbTissue(x,y,px,rich,cell,depth,o);
  // Area means of the more cellular and the more vascular regions.
  const v=rich*rich;
  oH=mix(0.205-0.067*rich,oH,w)-0.025*sstep(0.31,1.65,px)*cell;
  oE=mix(0.186+0.057*v,oE,w)-0.021*sstep(0.52,2.3,px)*w;
  oR*=w;oY+=(0.022+0.036*v)*(1-w);
  if(stainMode==='inhibin')oMarker=mix(0.285-0.12*v,oMarker,w)
}

// The section weaves in and out of the capillary plexus. Two sets
// of twisting channels join at forks and cut off in blind profiles,
// leaving broad, confluent areas of neoplastic stroma between them.
function hbBed(x,y,rich){
  // Align a capillary and its lining with the existing paired findings.
  x-=106;y-=10;
  const a=0.94*x+0.34*y+3.6*sin((x+y)/20),b=0.94*y-0.34*x+5*sin(x/23),
    u=58*(vnoise(a/37,b/33,3945)-0.5)+7*(vnoise(a/16,b/11,3957)-0.5),
    v=48*(vnoise((a+b)/42,(b-a)/45,3956)-0.5),
    w=-5.7+5.5*rich+8.4*vnoise(a/54,b/43,3946)+2.6*vnoise(a/23,b/31,3947);
  return sMin(abs(u)-w,abs(v)+11-6.5*rich-9.4*vnoise(a/76,b/49,3958),3.1)
}
// Fit each blood cell in the tangent direction of its own channel.
// The two caches hold only slide coordinates, independent of pixel size.
function hbRed(x,y,px,b,o){
  voro(x,y,6.44,0.45,3947);
  if(vF>4.15)return 0;
  const u=vDx,v=vDy,i=vI,j=vJ,key=hi(i,j,3948);
  if((key>>>24)<17)return 0;
  const F=o.hbR,k=((i+j*17)&255)*5;
  if(F[k]!==i||F[k+1]!==j){
    const h=hi(i,j,3947),cx=6.44*(i+0.5+0.45*((h&65535)/65536-0.5)),
      cy=6.44*(j+0.5+0.45*((h>>>16)/65536-0.5)),
      z=hbRich(cx,cy),room=-hbBed(cx,cy,z);
    F[k]=i;F[k+1]=j;F[k+2]=0;
    if(room>0.96&&hbInside(cx,cy,o)>7.7){
      const gx=hbBed(cx+2,cy,z)-hbBed(cx-2,cy,z),
        gy=hbBed(cx,cy+2,z)-hbBed(cx,cy-2,z),d=hyp(gx,gy);
      F[k+2]=mn(3.15,room*0.85/mx(0.92,d/4));
      F[k+3]=d?gx/d:1;F[k+4]=d?gy/d:0
    }
  }
  if(F[k+2]<0.89)return 0;
  const r=mn(3.47,cellInr(i,j,6.44,0.45,3947)+0.15),c=F[k+3],s=F[k+4];
  return redCut(v*c-u*s,v*s+u*c,px,r,key,mn(0.97,F[k+2]/r))*sstep(0,0.89,-b)
}
function hbTissue(x,y,px,rich,cell,depth,o){
  const b=mx(hbBed(x,y,rich),4.6-depth);
  if(b<0){
    gLab=HBL+'capillary';
    const red=cell?hbRed(x,y,px,b,o):0;
    if(red>0.44)gLab=HBL+'red blood cell';
    oE=0.087;oH=0.009;oR=mix(0.336,2.48*red*(1-0.22*sstep(0.3,1.7,px)),cell)
  }else if(b<2.73){
    // Bend each endothelial nucleus with its own stretch of wall.
    gLab=HBL+'capillary wall';
    let n=0;
    if(cell){
      voro(x,y,12,0.69,3949);
      const r=mn(5.46,cellInr(vI,vJ,12,0.69,3949)-0.19);
      if(vF<r+px&&depth>4)
        n=nucl(vF,b-1.38,r,1.21,1,0,px,2.12,0.3)*sstep(4,11,depth);
      if(n>0.8)gLab=HBL+'endothelium'
    }
    oH=mix(0.30,0.026+n,cell);oE=0.386
  }else hbStroma(x,y,px,cell,b,o)
}

function hbInside(x,y,o){
  return -1000*mx(sdf(o.nodule,x/1000,y/1000),sdf(o.sh,x/1000,y/1000))
}
// Some apparent sheets of clear cells are only a nucleus thick.
// Check the projected footprint before drawing any of that nucleus.
function hbNucleus(i,j,dx,dy,r,px,o,u,t){
  const a=PI*u;
  return hbFits(i,j,r,o,u)?nucl(dx,dy,r,r*(0.68+0.31*u),cos(a),sin(a),px,1.86+0.54*u,0.4+0.45*t):0
}
function hbFits(i,j,r,o,u){
  const F=o.hbN,k=((i&255)+256*(j&3))*3,a=PI*u,c=cos(a),s=sin(a),ratio=0.68+0.31*u;
  if(F[k]!==i||F[k+1]!==j){
    const h=hi(i,j,3950),v=15.4*(i+0.5+0.755*((h&65535)/65536-0.5)),
      w=15.4*(j+0.5+0.755*((h>>>16)/65536-0.5)),
      x=0.8*v-0.6*w,y=0.6*v+0.8*w;
    F[k]=i;F[k+1]=j;F[k+2]=0;
    if(hbBed(x,y,hbRich(x,y))>2.73+0.65*r&&hbInside(x,y,o)>8){
      const ca=0.8*c-0.6*s,sa=0.6*c+0.8*s;
      // Start with eight directions and halve the angular step
      // near a channel, twice where it could graze the nucleus.
      let fit=true,steps=8;
      for(let p=0;p<steps;p++){
        const z=p<16?p*PI*0.75+(p>=8?PI/8:0):(p+0.5)*PI/8,U=r*cos(z),V=r*ratio*sin(z),
          nx=x+U*ca-V*sa,ny=y+U*sa+V*ca;
        const d=hbBed(nx,ny,hbRich(nx,ny));
        if(d<3.65){fit=false;break}
        if(d<6.75)steps=32;else if(d<9.9&&steps===8)steps=16
      }
      if(fit)F[k+2]=r
    }
  }
  return F[k+2]
}
// From farther off each nucleus is a dot at its place: their share of the pixel. There one look at its middle tells well enough whether it has room.
function hbRoom(i,j,r,o,u){
  const F=o.hbN,k=((i&255)+256*(j&3))*3;
  if(F[k]!==i||F[k+1]!==-1-j){
    const h=hi(i,j,3950),v=15.4*(i+0.5+0.755*((h&65535)/65536-0.5)),w=15.4*(j+0.5+0.755*((h>>>16)/65536-0.5)),x=0.8*v-0.6*w,y=0.6*v+0.8*w;
    F[k]=i;F[k+1]=-1-j;F[k+2]=hbBed(x,y,hbRich(x,y))>3.65+r*(0.84+0.155*u)&&hbInside(x,y,o)>8?r:0}
  return F[k+2]
}
function hbDots(X,Y,px,o){
  const I=floor(X/15.4),J=floor(Y/15.4);let c=0;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const h=hi(i,j,3950),d=hyp(X-15.4*(i+0.5+0.755*((h&65535)/65536-0.5)),Y-15.4*(j+0.5+0.755*((h>>>16)/65536-0.5)));
    if(d>px+7)continue;
    const u=h2(i,j,3951),r=mn(3.85+2.8*h2(i,j,3952),cellInr(i,j,15.4,0.755,3950)-0.25);
    if(px<12?hbFits(i,j,r,o,u):hbRoom(i,j,r,o,u))c+=discShare(d,r*sqrt(0.68+0.31*u),px)}
  return mn(0.94,c)
}
// Lipid removed during processing leaves tiny clear vacuoles, often
// several within one stromal cell, beside an eccentric plump nucleus.
function hbStroma(x,y,px,cell,b,o){
  gLab=HBL+'stromal cell';
  const X=0.8*x+0.6*y,Y=0.8*y-0.6*x,dots=det(px,16,28);
  unitBorder(X,Y,15.4,0.755,3950);
  const i=vI,j=vJ,dx=vDx,dy=vDy,u=h2(i,j,3951),t=h2(i,j,3952),f=vF,e=vB;
  if(cell<1){
    lightMix(0.135,0.085,0.25,2,dots?mix(0.112,hbDots(X,Y,px,o),dots):0.112);oE=hepE;oH=hepH;
    if(stainMode==='inhibin')oMarker=mix(0.321,u<0.9?0.69*(0.30+0.42*t):0.04,dots)}
  if(!cell)return;
  const far=oMarker,r=mn(3.85+2.8*t,cellInr(i,j,15.4,0.755,3950)-0.25),n=f<r+px?hbNucleus(i,j,dx,dy,r,px,o,u,t):0;
  let vac=0;
  if(u>0.13&&e>0.2&&f>r-0.7){
    voro(x,y,5.12,0.54,3953);
    const rad=mn(cellInr(vI,vJ,5.12,0.54,3953),1.59+2.13*h2(vI,vJ,3954));
    vac=aa(rad-vF,px)*sstep(0,1.59,mn(e,mn(f-r,b-2.73)));
    if(vac>0.66)gLab=HBL+'lipid vacuole'
  }
  oE=mix(oE,mix(0.114+0.205*t+0.167*speck(x/2.4,y/2.1)+0.049*line(e,0.23,px),0.014,vac),cell);
  oH=mix(oH,0.052+0.047*t+n,cell);
  // Inhibin: granular in the cytoplasm of most stromal cells, stronger in some. Lipid leaves none.
  if(stainMode==='inhibin')oMarker=mix(far,(u<0.9?0.30+0.42*t+0.12*speck(x/1.7,y/1.7):0.06)*(1-0.9*c01(n))*(1-vac),cell)
}
