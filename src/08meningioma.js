// Left convexity. The deep surface of the dura defines z=0. There is
// no second dura along the sides of the tumor. The superficial bands
// of collagen continue into its foot and the free arachnoid is lifted
// away towards the brain, bridging the compressed sulci.
function addMeningioma(){
  const sh=mkShape([14,9,38,9,38,36,14,36],1,0.5);
  NEW(add('Meninges',sh,0,meningioma,{path:'meningioma',tcl:duraDeep}))
}
function meningiomaHeight(X){
  const u=(X-26)/9;
  if(abs(u)>=1)return 0;
  return (6390+435*vnoise(X/2.3,4,8900)+83*(vnoise(X/0.29,1,8901)-0.5))*
    Math.pow(1-u*u,0.62)*sstep(0,1.7,9-abs(X-26))
}
// Short tongues of meningothelial cells interleave with dural bundles.
// The depth and lateral extent of each group vary independently of
// the contour on the brain side. The outer dura remains intact.
function meningiomaBase(x,z){
  const reach=sstep(0,910,9000-abs(x-26000));
  if(z< -248*reach||z>119)return z;
  const ridge=z+33*(vnoise(x/260,5,8930)-0.5)+11*(vnoise(x/75,2,8931)-0.5);
  return z+reach*(24+139*vnoise(x/322,2,8932)+95*(vnoise(x/116,ridge/39,8933)-0.5)+
    64*(vnoise(x/76,ridge/22,8934)-0.5)-93*sstep(0.57,0.83,vnoise(x/217,ridge/46,8935)))
}
function meningioma(x,y,px,d,o){
  const X=x/1000,Y=y/1000,edge=9-abs(X-26);
  if(edge<=0)return false;
  const D=sdf(S.cav,X,Y),z=250-1000*D;
  if(z< -250)return false;
  const h=meningiomaHeight(X),gap=z-h;
  if(gap>=0){
    if(gap<350){
      const slope=(meningiomaHeight(X+0.01)-meningiomaHeight(X-0.01))/20,
        scale=hyp(1,slope),s=sarc(S.cav,X,Y)*1000;
      if(arachnoidSheet(x,y,px,s,gap/scale,0))return
    }
    // Leave the CSF cleft and shift the folded surface with its pia
    // and cortical layers. Fade displacement smoothly into white matter.
    const E=sdf(o.deep,X,Y),shift=mx(0,h/1000-0.79)*sstep(17,h/1000-0.25,-E);
    if(shift>0.0001)return displacedCortex(x,y,px,o,X,Y,E,shift);
    if(z<130){gOrg='Meninges';csf(x,y,px);return}
    return false
  }
  const base=meningiomaBase(x,z),load=sstep(-39,46,base)*sstep(0,47,h);
  if(!load&&z< -arachnoidRise(x,y))return false;
  const near=gap> -160,scale=near?hyp(1,(meningiomaHeight(X+0.01)-meningiomaHeight(X-0.01))/20):1,
    rim=-gap/scale;
  if(load<1){
    fibro(x,y,px,0.8,301);
    if(load<0.025){gOrg='Dura mater';gLab='Dense connective tissue';return}
  }
  // Keep individual nuclei whole at both borders. Vessels and whorls
  // have their own clearance. The fine rim is collagenous on the free side.
  const room=mn(rim,base);
  const e=oE,b=oH;
  oE=oH=0;
  meningiomaCells(x,y,px,room,z,rim);
  if(load<1){
    if(load<0.38){gOrg='Dura mater';gLab='Dense connective tissue'}
    oE=mix(e,oE,load);oH=mix(b,oH,load)
  }
}
function meningiomaCells(x,y,px,room,z,rim){
  // Each whorl bends a patch of the same cell sheet. Individual
  // nuclei are never assigned to circular rows. A skewed, off-centre
  // flow field opens into the surrounding sheet on one side.
  const dist=voro(x,y,184,0.78,8901),i=vI,j=vJ,dx=vDx,dy=vDy,k=hi(i,j,8902),
    tilt=0.82*(h2(i,j,8903)-0.5),stretch=0.96+0.37*h2(i,j,8904),
    u=dx+dy*tilt,v=dy*stretch,r=hyp(u,v),
    size=mn(42+59*h2(i,j,8937),0.77*cellInr(i,j,184,0.78,8901)),
    // Test the vessel or calcification at its centre so the edge
    // of the tumor cannot divide a vessel or truncate a lamella.
    X=(x-dx)/1000,Z=room>340?500:250-1000*sdf(S.cav,X,(y-dy)/1000),
    clear=room>340?500:mn(Z,meningiomaHeight(X)-Z),
    wh=(k&15)<10&&size>24&&clear>48,
    ps=(k&15)<3&&size>36?11+12*h2(i,j,8904):0,
    cap=(k&15)===11&&clear>29,
    f=det(px,1.25,6),p=vnoise(x/123,y/123,8905),
    grain=vnoise(x/48,y/56,8936);
  if(wh&&ps&&r<ps){
    gLab='Meningioma · psammoma body';
    const w=det(px,0.44,2.6),lam=w?w*cos(2.14*r+0.8*sin(0.86*r)+0.48*speck(x/4,y/4)):0;
    oH+=1.43+0.62*lam+0.38*sstep(ps-3,ps,r);oE+=0.46-0.13*lam;return
  }
  if(cap&&dist<11){
    gLab='Meningioma · capillary';
    if(dist<8){oR+=rbcM(x,y,px,8906,0.65);return}
    oE+=0.65;oH+=mix(0.28,ringN(atan2(dy,dx),dist,dist,9.5,3,1.25,3.4,px,1.7,0.3,k),f);return
  }
  const spiral=wh?sstep(size*1.18,size*0.45,r+19*(grain-0.5))*sstep(0,65,room):0,
    crowd=sstep(0.2,0.76,0.52*p+0.48*grain),margin=sstep(29,0,rim);
  gLab=margin>0.62?'Meningioma · fibrous margin':z<37?'Meningioma · dural attachment':
    spiral>0.49?'Meningioma · whorl':'Meningioma · meningothelial cells';
  let n=0;
  if(f){
    voro(x,y,10.65,0.73,8907);
    const a=dx-vDx,b=dy-vDy,U=a+b*tilt,V=b*stretch,rad=hyp(U,V),
      viable=(!ps||!wh||rad>ps+4.9)&&(!cap||hyp(a,b)>15);
    if(viable){
      const X=(x-vDx)/1000,Y=(y-vDy)/1000,Z=rim>60&&z>90?z:250-1000*sdf(S.cav,X,Y),
        side=rim>60?100:meningiomaHeight(X)-Z,
        keep=sstep(6,38,side)*(0.7+0.29*sstep(0.2,0.76,
          0.52*vnoise(X*1000/123,Y*1000/123,8905)+0.48*vnoise(X*1000/48,Y*1000/56,8936)));
      if(side>5&&h2(vI,vJ,8938)<keep){
        const turn=wh?sstep(size*1.15,size*0.49,rad+18*(grain-0.5))*sstep(0,63,room):0,
          dir=3.8*p+2.6*grain,theta=atan2(V,U)+PI/2+0.22+0.73*(grain-0.5),
          field=dir+turn*0.5*wrapA(2*(theta-dir)),
          t=mix(field,0.25*(p-0.5),sstep(46,-59,Z))+(1.48-1.13*turn)*(h2(vI,vJ,8908)-0.5),
          c=cos(t),s=sin(t),fit=mn(4.28+0.53*turn,cellInr(vI,vJ,10.65,0.73,8907)),
          width=fit*(0.71+0.11*h2(vI,vJ,8939)-0.22*turn);
        n=nucl(vDx,vDy,fit,width,c,s,px,1.48+0.26*(h2(vI,vJ,8947)-0.5),0.68);
        if(n&&px<1.6&&width>2.18&&h2(vI,vJ,8909)<0.006){
          const hole=aa(1.57-hyp(vDx-0.75*c,vDy-0.75*s),px)*det(px,0.55,1.6);
          n*=1-hole;oE+=0.25*hole;gLab='Meningioma · intranuclear pseudoinclusion'
        }
      }
    }
  }
  const fibre=f?0.105*speck(x/12,y/12)+spiral*0.085*speck((r+12*grain)/4,x/48):0,
    blur=1-det(px,0.35,1.95);
  oE+=0.47+0.14*(p-0.5)+f*fibre-0.018*blur+0.16*margin;
  oH+=0.092+mix((0.136+0.051*crowd-0.042*spiral)*(1-margin),n-0.045*blur,f)
}
