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
  const src=o.cb.pia,h=src.h,p=o.pia=mkShape([30,119.3,46.5,119.3,46.5,133,30,133],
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

function hbRich(x,y){
  return sstep(0.28,0.76,0.68*vnoise(x/689,y/641,3943)+0.32*vnoise(x/143,y/177,3944))
}
function hbField(x,y,px,d,o){
  if(d>0.31){cerebellum(x,y,px,-1,o);return}
  if(d>=0){
    // A reactive glial wall, without an epithelial lining.
    whiteM(x,y,px);
    const q=sstep(0.31,0.023,d);
    oE+=q*(0.106+0.26*det(px,1,8)*speck(x/7,y/2.1));
    const w=det(px,1.4,8);
    let h=0;
    if(w){
      voro(x,y,18,0.82,3940);
      if(h2(vI,vJ,3941)<0.83&&(d>0.018||sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)>0.004)){
        const a=PI*h2(vI,vJ,3939);
        h=nucl(vDx,vDy,3.91,3.37,cos(a),sin(a),px,1.96,0.52)
      }
    }
    oH=oH*sstep(0.002,0.05,d)+q*mix(0.083,h,w);
    if(q>0.23)gLab=HBL+'reactive gliosis';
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
  const rich=hbRich(x,y),w=detL(px,1.3,14),cell=det(px,1.2,5.8);
  if(w)hbTissue(x,y,px,rich,cell,depth,o);
  // Area means of the more cellular and the more vascular regions.
  const v=rich*rich;
  oH=mix(0.173-0.073*rich,oH,w)-0.01*sstep(0.32,1.25,px)*cell;
  oE=mix(0.239+0.092*v,oE,w)-0.021*sstep(0.52,2.3,px)*w;
  oR*=w;oY+=(0.017+0.074*v)*(1-w)
}

// Variable-calibre, branching capillaries. At the narrowest points
// some of the walls meet. Red cells align along each short segment.
function hbBed(x,y,rich){
  const a=x+9.7*sin(y/31)+6.9*sin((x-y)/36),b=y+13.4*sin(x/44)+3.95*sin((x+y)/19);
  unitBorder(a,0.91*b,43,0.89,3945,7.2,1);
  const width=-3.64+5.17*rich+4.7*vnoise(x/91,y/64,3946)+2.6*vnoise(x/29,y/34,3947);
  return vBS-mx(0.06,width)
}
function hbTissue(x,y,px,rich,cell,depth,o){
  const b=mx(hbBed(x,y,rich),4.6-depth);
  if(b<0){
    gLab=HBL+'capillary';
    let red=0;
    if(cell){
      voro(x,y,6.44,0.45,3947);
      const u=vDx,v=vDy,i=vI,j=vJ,key=hi(i,j,3948),r=mn(3.53,cellInr(i,j,6.44,0.45,3947)+0.37);
      if(vF<4.3&&(key>>>24)>23){
        const room=-hbBed(x-u,y-v,hbRich(x-u,y-v));
        if(room>1.37&&(depth>13||hbInside(x-u,y-v,o)>7.6)){
          red=redCut(v*vNx-u*vNy,v*vNy+u*vNx,px,r,key,mn(0.97,room/r*0.83));
          if(red>0.44)gLab=HBL+'red blood cell'
        }
      }
    }
    oE=0.087;oH=0.009;oR=mix(0.336,2.48*red*(1-0.22*sstep(0.3,1.7,px)),cell)
  }else if(b<2.73){
    gLab=HBL+'capillary wall';
    let n=0;
    if(cell){
      const a=7*(atan2(vDy,vDx)/TAU+0.5),i=floor(a);
      if(h2(i+vI,vJ,3949)<0.38&&depth>4)
        n=nucl((a-i-0.5)*vF*TAU/7,b-1.38,4.67,1.24,1,0,px,2.12,0.3)*sstep(6,10,vF)*sstep(4,11,depth);
      if(n>0.8)gLab=HBL+'endothelium'
    }
    oH=mix(0.13,0.026+n,cell);oE=0.53
  }else hbStroma(x,y,px,cell,b,depth,o)
}

function hbInside(x,y,o){
  return -1000*mx(sdf(o.nodule,x/1000,y/1000),sdf(o.sh,x/1000,y/1000))
}
// Lipid removed during processing leaves tiny clear vacuoles, often
// several within one stromal cell, beside an eccentric plump nucleus.
function hbStroma(x,y,px,cell,b,depth,o){
  gLab=HBL+'stromal cell';
  oH=0.181;oE=0.191;
  if(!cell)return;
  unitBorder(0.8*x+0.6*y,0.8*y-0.6*x,15.4,0.63,3950);
  const i=vI,j=vJ,dx=vDx,dy=vDy,u=h2(i,j,3951),t=h2(i,j,3952),r=mn(4.18+2.39*t,cellInr(i,j,15.4,0.63,3950)-0.25),
    f=vF,e=vB,cx=x-0.8*dx+0.6*dy,cy=y-0.6*dx-0.8*dy;
  let n=0;
  if(f<r+px&&(depth>16||hbInside(cx,cy,o)>8)&&hbBed(cx,cy,hbRich(cx,cy))>2.73+0.96*r){
    const a=PI*u;
    n=nucl(dx,dy,r,r*(0.68+0.31*u),cos(a),sin(a),px,1.86+0.54*u,0.4+0.45*t)
  }
  let vac=0;
  if(u>0.13&&e>0.2&&f>r-0.7){
    voro(x,y,5.12,0.54,3953);
    const rad=mn(cellInr(vI,vJ,5.12,0.54,3953),1.59+2.13*h2(vI,vJ,3954));
    vac=aa(rad-vF,px)*sstep(0,1.59,mn(e,mn(f-r,b-2.73)));
    if(vac>0.66)gLab=HBL+'lipid vacuole'
  }
  oE=mix(oE,mix(0.106+0.228*t+0.167*speck(x/2.4,y/2.1)+0.124*line(e,0.39,px),0.014,vac),cell);
  oH=mix(oH,0.052+0.047*t+n,cell)
}
