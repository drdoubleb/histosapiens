// Left convexity. Preserve the outer dura and press the cortex away
// from the deep (pial) face, as for the dural plaque in Rosai–Dorfman.
function addMeningioma(){
  const sh=mkShape([16,9,36,9,36,34,16,34],1,0.5);
  NEW(add('Dura mater',sh,0,meningioma,{path:'meningioma',tcl:duraDeep}))
}
function meningiomaHeight(X){
  const u=(X-26)/9;
  return (6.45+0.42*vnoise(X/2.3,4,8900))*Math.pow(mx(0,1-u*u),0.62)
}
function meningiomaRoom(X,Y,o){
  const d=sdf(o.deep,X,Y);
  return 1000*mn(0.46-d,meningiomaHeight(X)+d-0.46)
}
function meningioma(x,y,px,d,o){
  const X=x/1000,Y=y/1000,u=(X-26)/9;
  if(abs(u)>=1)return false;
  const D=sdf(o.deep,X,Y);
  if(D>0.46||D< -17)return false;
  const h=meningiomaHeight(X),room=1000*mn(0.46-D,h+D-0.46);
  if(room<=0){
    const m=mx(0,h-0.65)*sstep(17,h-0.46,-D);
    if(m<0.0001)return false;
    return displacedCortex(x,y,px,o,X,Y,D,m)
  }
  if(room<25){
    gLab='Meningioma · fibrous margin';fibroD(x,y,px,0.72,o.deep,room);return
  }
  // Whorls at widely spaced centres in syncytial sheets. The last
  // revolution blends with the adjacent cells. Some cores mineralize.
  const dist=voro(x,y,184,0.78,8901),i=vI,j=vJ,dx=vDx,dy=vDy,k=hi(i,j,8902),
    // Different obliquities of section and an eccentric centre.
    tilt=0.57*(h2(i,j,8903)-0.5),a0=dx+dy*tilt,stretch=1+0.24*h2(i,j,8904),b0=dy*stretch,
    r=hyp(a0,b0)+0.065*dx+0.06*dy,
    span=mn(32+38*h2(i,j,8903),0.78*cellInr(i,j,184,0.78,8901)-2),
    // Stop at a complete revolution. Keep any whorl on the inner side of the capsule.
    space=room>400?300:meningiomaRoom((x-dx)/1000,(y-dy)/1000,o)-25,
    limit=mn(span,0.68*space),
    ps=(k&15)<3&&limit>36?11+12*h2(i,j,8904):0,
    R=ps+8.2*floor((limit-ps)/8.2),wh=(k&15)<9&&R>22,cap=!wh&&(k&15)<=11&&space>16,
    f=det(px,1.25,6),p=vnoise(x/123,y/123,8905);
  if(wh&&r<ps){
    gLab='Meningioma · psammoma body';
    const lam=det(px,0.44,2.6)*cos(2.14*r+0.8*sin(0.86*r)+0.45*speck(x/4,y/4));
    oH+=1.43+0.62*lam+0.38*sstep(ps-3,ps,r);oE+=0.46-0.13*lam;return
  }
  if(cap&&dist<11){
    gLab='Meningioma · capillary';
    if(dist<8){oR+=rbcM(x,y,px,8906,0.65);return}
    oE+=0.65;oH+=mix(0.28,ringN(atan2(dy,dx),dist,dist,9.5,3,1.25,3.4,px,1.7,0.3,k),f);return
  }
  const curl=wh&&r<R;
  gLab=curl?'Meningioma · whorl':'Meningioma · meningothelial cells';
  let n=0;
  if(f){
    if(curl){
      const row=floor((r-ps)/8.2),rad=ps+8.2*(row+0.5);
      const a=wrapA(atan2(b0,a0)+row*2.4);
      n=ringN(a,rad,r,rad,mx(2,Math.round(TAU*rad/11.5)),2.34,4.16,px,1.54,0.65,k+row)
    }else{
      voro(x,y,10.65,0.66,8907);
      const u=dx-vDx,v=dy-vDy;
      if((room>50||meningiomaRoom((x-vDx)/1000,(y-vDy)/1000,o)>30)&&
         (wh?hyp(u+v*tilt,v*stretch)+0.065*u+0.06*v>R+4.8:!cap||hyp(u,v)>15)){
        const t=3.8*p+2.6*vnoise(x/57,y/57,8908)+1.45*(h2(vI,vJ,8908)-0.5),c=cos(t),s=sin(t);
        const fit=mn(4.22,cellInr(vI,vJ,10.65,0.66,8907));
        n=nucl(vDx,vDy,fit,fit*0.73,c,s,px,1.52,0.72);
        if(n&&px<1.6&&h2(vI,vJ,8909)<0.006){
          const hole=aa(1.57-hyp(vDx-0.75*c,vDy-0.75*s),px)*det(px,0.55,1.6);
          n*=1-hole;oE+=0.25*hole;gLab='Meningioma · intranuclear pseudoinclusion'
        }
      }
    }
  }
  const fibre=f?0.115*speck(x/12,y/12)+(curl?0.075*cos((r-ps)*TAU/8.2):0):0;
  // Keep transmitted light steady as the nuclei blur into the sheet.
  const blur=1-det(px,0.35,1.95);
  oE+=0.47+0.14*(p-0.5)+f*fibre-0.018*blur;
  oH+=0.092+mix(curl?0.218:0.194,n-0.057*blur,f)
}
