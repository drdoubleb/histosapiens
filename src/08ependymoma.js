// The cervical cord expands dorsally and to either side. Move its own
// contour, pinning the root entry and exit zones and the ventral fissure.
function addSpinalEpendymoma(cx,cy,native,grey){
  const g=CORD.C,p=ellP(cx,cy,g.rx,g.ry,0);
  for(let i=0;i<p.length;i+=2){
    const u=p[i]-cx,v=p[i+1]-cy;
    p[i]+=0.051*u*bump(v,-0.03,2.74);
    if(v<0)p[i+1]-=0.17*bump(u,0,2.27)
  }
  const sh=mkShape(p,1,native.h,false,[native.ox,native.y0]),
    outline=[[-2.66,-1.2],[-2.31,-1.84],[-1.83,-2.03],[-1.29,-2.02],[-0.69,-2.41],
      [0.06,-2.52],[0.72,-2.27],[1.47,-2.16],[2.04,-1.67],[2.11,-1.28],[2.47,-0.63],
      [2.31,0.02],[1.84,0.36],[1.16,0.42],[0.51,0.64],[-0.24,0.57],[-1.14,0.76],
      [-1.88,0.58],[-2.26,0.07],[-2.35,-0.33]],
    mass=mkShape(crSpline(xform(outline,cx,cy,0),true,0.062),0.52,0.028);
  NEW(add('Spinal cord · cervical enlargement',sh,0,epCord,{path:'ependymoma',open:true,cx,cy,g,grey,mass}));
  // P.sub supplies the expanded silhouette to the sampler only in this
  // case. The other sections and the roots keep their original contours.
  return [{sh,x0:sh.bx0-0.5,x1:sh.bx1+0.5,y0:sh.by0-0.5,y1:sh.by1+0.5,w:()=>1}]
}
// Classify each neuron at its centre in the displaced cord. The tissue
// map moves more than the surface. The somata and myelin rings themselves
// remain at their usual scale, even in the compressed dorsal horns.
function epCordK(qx,qy,o){
  const u=qx/1000-o.cx,v=qy/1000-o.cy,r=hyp(u/2.72,(v+0.52)/1.8),
    t=0.74*sstep(2.11,0.45,r),ventral=sstep(0.02,1.35,v);
  cordK(qx-1000*t*u,qy-1000*t*(v+0.33)*(1-0.71*ventral),o);
  // Retain the thin commissures between the mass and the fissure.
  // The compressed central grey is outside the motor neuron pools.
  if(v>0.4&&v<o.g.fs&&abs(u)<0.71){
    tvLg='Grey commissure';tvM=0;tvLw='Anterior white commissure';
    tvT*=1-sstep(0.85,0.97,v)*sstep(0.71,0.42,abs(u))
  }
}
function epMargin(sh,X,Y){
  const d=sdf(sh,X,Y);
  if(abs(d)>0.16)return d;
  return d+det(abs(d),0.043,0.16)*(0.037*(vnoise(8*X,8*Y,8921)-0.5)+0.012*(vnoise(27*X,27*Y,8922)-0.5))
}
function epCord(x,y,px,d,o){
  const X=x/1000,Y=y/1000,a=abs(X-o.cx),v=Y-o.cy;
  if(d> -0.035||v>o.g.fs-0.14&&a<0.32){cordT(x,y,px,d,o);return}
  const gap=epMargin(o.mass,X,Y);
  if(gap<0){spinalEpendymoma(x,y,px,gap,o);return}
  if(v<0&&gap>0.036&&a<mx(0.007,0.0005*px)&&px<50){cordT(x,y,px,d,o);return}
  const load=epLoad(x,y,gap);
  if(load<=0){tvBody(x,y,px,o,epCordK);return}
  let rest=1-load;
  if(rest){natGround(px,rest);tvBody(x,y,px,o,epCordK);rest=natShare(px,rest)}
  epGliosis(x,y,px,gap,o.mass,1-rest)
}
function epLoad(x,y,gap){return gap>0.31?0:sstep(0.117+0.186*vnoise(x/239,y/214,8923),0.034,gap)}
// The reaction is strongest along the margin. Plump astrocytes with
// eccentric vesicular nuclei and tapering pink processes lie in a more
// fibrillary matrix. Their matrix blends into surviving cord tissue, and
// they thin out one by one among its neurons and glia. load: the share of
// the matrix at this point.
function epGliosis(x,y,px,d,sh,load){
  const f=det(px,1.1,6),t=det(px,2.5,11);
  let E=0.428,H=0.042,lab='Ependymoma · reactive gliosis',cover=0,cell=0,nuclear=0;
  if(t){
    const b=d*1000+7*speck(x/77,y/77)+3*speck(x/23,y/23);
    E+=t*(0.129*speck(b/1.8,(x+y)/22)+0.055*speck(x/2.8,y/2.8))
  }
  if(f){
    voro(x,y,21.5,0.75,8924);
    const k=h2(vI,vJ,8925),dx=vDx,dy=vDy;
    if(k<0.82&&vF<13.5+px){
      // The nucleus and processes fit both the neighbouring cells and the
      // tumor edge. Re-evaluate the same distances at the cell centre.
      const gap=1000*epMargin(sh,(x-dx)/1000,(y-dy)/1000),
        room=h2(vI,vJ,8927)<epLoad(x-dx,y-dy,gap/1000)?mn(mn(13.5,cellInr(vI,vJ,21.5,0.75,8924)),gap-2):0,
        a=TAU*h2(vI,vJ,8926),c=cos(a),s=sin(a),
        u=dx*c+dy*s,v=dy*c-dx*s;
      if(k<0.48&&room>7.3){
        const p=atan2(v,u),tail=exp(-7*(1-cos(3*p+0.49*sin(2*p+a)))),
          r=6.35+0.5*cos(2*p)+(room-6.85)*tail,body=aa(r-vF,px);
        cover=body*f;
        nuclear=f*nucl(u-1.35,v,4.32,3.51,1,0,px,1.7,0.64);
        cell=0.708+0.08*speck(x/2,y/2)-0.25*nM;
        if(body>0.5)lab='Ependymoma · reactive astrocyte'
      }else if(room>3.1){nuclear=f*nucl(u,v,3.1,2.68,1,0,px,2.03,0.26);cover=0}
    }
  }
  H+=0.055*(1-f);
  E-=0.012*(1-f);
  oE=mix(mix(oE,E,load),cell,cover);oH=mix(oH,H,load)*(1-cover)+0.042*cover+nuclear;oR*=1-load;
  if(load>0.5||cover>0.5)gLab=lab
}
// Measure each candidate nucleus at its centre. Testing whether to keep a
// cell at each pixel instead would cut crescents out of the outermost row.
function epRow(row,a,k){
  return row*(1+0.11*cos(a)+0.055*sin(a))+1.7*sin(3*a+k)+0.85*sin(5*a-k)
}
function spinalEpendymoma(x,y,px,d,o){
  voro(x,y,179,0.83,8910);
  const dx=vDx,dy=vDy,i=vI,j=vJ,k=hi(i,j,8911),
    f=det(px,1,5.2),p=vnoise(x/110,y/110,8912),trueRing=(k&31)===0,
    tilt=0.46*(h2(i,j,8912)-0.5),stretch=1+0.41*h2(i,j,8913),u=dx+dy*tilt,v=dy*stretch,
    r=hyp(u,v);
  // A small minority of centres are lumina formed by the cells themselves.
  // Keep the entire cuff on the tumor side of the margin, allowing
  // for the extra 25 µm of surface undulation in epMargin.
  const rad=trueRing?5.6:5.5+6*h2(i,j,8913),
    reach=mn(cellInr(i,j,179,0.83,8910),-1000*sdf(o.mass,(x-dx)/1000,(y-dy)/1000)-25),
    row=trueRing?rad+8.4:mn(reach*0.77-8,rad+14+25*h2(i,j,8914)),
    cuff=reach>row+9&&row>rad+6&&(k&7)<5;
  let h=0;
  if(cuff){
    const a=atan2(v,u);
    if(r<rad){
      if(trueRing){
        gLab='Ependymoma · rosette lumen';
        oE+=0.065+0.54*aa(r-rad+0.9,px);return
      }
      gLab='Ependymoma · central vessel';
      if(r<rad-2.6)oR+=rbcM(x,y,px,8915,0.66)*1.25;
      else{
        oE+=0.68;
        oH+=mix(0.26,ringN(a,rad,r,rad-1.3,2,1.15,3.5,px,1.72,0.24,k),f)
      }
      return
    }
    const band=trueRing?row:epRow(row,a,k);
    if(r<band+5.6){
      gLab=trueRing?'Ependymoma · true rosette':'Ependymoma · perivascular pseudorosette';
      const edge=sstep(band-5,band-1,r);
      if(f){
        const count=Math.round(TAU*row/8.3),q=(a/TAU+0.5)*count,sector=floor(q),
          arc=(q-sector-0.5+0.18*(h2(sector,k,93)-0.5))*TAU*row/count,
          cellA=(sector+0.5)*TAU/count-PI,radial=trueRing?row:epRow(row,cellA,k),
          cut=h2(sector,k,95);
        if(trueRing||cut>0.08)h=nucl(r-radial+2.1*(h2(sector,k,94)-0.5),arc,
          3.44+0.63*cut,2.55+0.38*h2(sector,k,96),1,0,px,1.82,0.48);
        // The processes taper towards the vessel, leaving a pale,
        // fibrillary zone between its wall and the ring of nuclei.
        const t=a*Math.round(1.6*row)+0.21*r+0.48*sin(3*a+r*0.3);
        oE+=f*(0.062*cos(t+3*speck(x/10,y/10))+0.16*speck(x/3,y/3))*(1-edge)
      }
      oE+=0.38+0.09*edge;oH+=0.06+mix(0.38*edge,h,f);return
    }
  }
  gLab='Ependymoma · tumor cells';
  const occ=0.79+0.21*p;
  if(f){
    voro(x,y,9.3,0.66,8916);
    const X=x-vDx,Y=y-vDy,cu=u-vDx-tilt*vDy,cv=v-stretch*vDy;
    if(h2(vI,vJ,8917)<0.79+0.21*vnoise(X/110,Y/110,8912)&&
       (!cuff||r>row+27||hyp(cu,cv)>(trueRing?row:epRow(row,atan2(cv,cu),k))+9.9)&&
       (d< -0.015||epMargin(o.mass,X/1000,Y/1000)< -0.0055)){
      const t=PI*h2(vI,vJ,8918),a=mn(3.62,cellInr(vI,vJ,9.3,0.66,8916));
      h=nucl(vDx,vDy,a,a*0.81,cos(t),sin(t),px,1.84,0.45)
    }
    oE+=0.11*f*speck(x/8,y/8)
  }
  const blur=1-det(px,0.38,1.95);
  oH+=0.096+mix(0.274*occ,h-0.071*blur,f);
  oE+=0.405+0.12*(p-0.5)-0.022*blur
}
