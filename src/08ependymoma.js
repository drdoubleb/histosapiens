// The transverse cervical cord. A central intramedullary mass replaces
// the canal, leaving the ventral fissure and both pairs of roots intact.
function addSpinalEpendymoma(cx,cy){
  NEW(add('Spinal cord · cervical enlargement',EL(cx,cy-0.76,2.26,1.54,0,1),0,spinalEpendymoma,{path:'ependymoma',open:true}))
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
  // Keep the entire cuff on the tumor side of the margin.
  const rad=trueRing?5.6:5.5+6*h2(i,j,8913),
    reach=mn(cellInr(i,j,179,0.83,8910),-1000*sdf(o.sh,(x-dx)/1000,(y-dy)/1000)),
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
       (d< -0.015||sdf(o.sh,X/1000,Y/1000)< -0.004)){
      const t=PI*h2(vI,vJ,8918),a=mn(3.62,cellInr(vI,vJ,9.3,0.66,8916));
      h=nucl(vDx,vDy,a,a*0.81,cos(t),sin(t),px,1.84,0.45)
    }
    oE+=0.11*f*speck(x/8,y/8)
  }
  const blur=1-det(px,0.38,1.95);
  oH+=0.096+mix(0.274*occ,h-0.071*blur,f);
  oE+=0.405+0.12*(p-0.5)-0.022*blur
}
