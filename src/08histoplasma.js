// Histoplasmosis in the coronal section: a healed necrotizing granuloma
// under the left pleura, and disseminated disease in the adrenal glands
// and the liver. Budding yeasts, 2 to 4 µm across, crowd the cytoplasm of
// macrophages in the two organs. In the lung they lie in the necrotic
// center, where only a silver stain shows them.
const HCL='Histoplasmosis · ',HCX=104800,HCY=336300;
// µm inside the outline of one yeast. A smaller daughter cell joins some
// of them by a narrow neck.
function hcBud(dx,dy,z,k){
  const a=TAU*k,c=cos(a),s=sin(a),p=dx*c+dy*s,q=dy*c-dx*s,l=1.27+0.33*z,b=1.0+0.24*z,
    d=b*(1-hyp(p/l,q/b));
  return z>0.62?mx(d,0.62+0.2*(z-0.62)-hyp(p-l-0.5,q)):d
}
// Every yeast whose body or bud may reach this point, not only the nearest:
// a bud often lies closer to its neighbor's center than to its own.
const hcY=new Float64Array(36);
function hcReach(x,y,size,jit,seed){
  const I=floor(x/size),J=floor(y/size);
  let n=0;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const h=hi(i,j,seed),dx=x-(i+0.5+((h&65535)/65536-0.5)*jit)*size,dy=y-(j+0.5+((h>>>16)/65536-0.5)*jit)*size;
    if(dx*dx+dy*dy<10.6){hcY[n]=i;hcY[n+1]=j;hcY[n+2]=dx;hcY[n+3]=dy;n+=4}
  }
  return n
}
function hcSilver(dx,dy,z,k,px,w){
  const m=aa(hcBud(dx,dy,z,k),px+0.05)*w;
  oMarker=mx(oMarker,m*(0.9+0.1*z));
  if(m>0.45)gLab='Histoplasma capsulatum'
}
// One yeast inside a macrophage. In H&E the cell wall does not stain:
// the organism is a small purple body in a clear space of its own.
function hcInside(dx,dy,t,c,px,w){
  const d=hcBud(dx,dy,t,c),k=det(px,0.75,3.4)*w,halo=aa(d+0.38,px)*k,body=aa(d-0.26,px)*k,
    dot=aa(0.46-hyp(dx-0.34*cos(c*40),dy-0.34*sin(c*40)),px)*k;
  oE=mix(mix(oE,0.09,halo),0.25,body);oH=mix(mix(oH,0.012,halo),0.24,body)+0.9*dot;
  if(body>0.5&&px<1.6)gLab='Histoplasma capsulatum';
  if(stainMode==='gms')hcSilver(dx,dy,t,c,px,det(px,0.9,4)*w)
}
// Tone of the crowded yeasts where single ones are too small to see.
function hcHaze(px,m){
  oH+=0.05*m*(1-det(px,0.75,3.4));
  if(stainMode==='gms')oMarker=mx(oMarker,0.23*m*(1-det(px,0.9,4)))
}
// A sheet of macrophages. The cells meet at their borders, and each keeps
// its yeasts and its nucleus to itself. load is the share of them that
// are infected. (vx,vy,R): a vessel nearby, seen from this point.
const HCM=21;
function hcSheet(x,y,px,w,load,small,vx,vy,R){
  voroB(x,y,HCM,0.80,8966);
  const i=vI,j=vJ,dx=vDx,dy=vDy,b=vB,z=h2(i,j,8970);
  oE=mix(oE,0.36+0.10*line(b,0.35,px)*det(px,0.7,3)+0.07*secDetail*speck(gX/2,gY/2)+0.05*(z-0.5),w);
  oH=mix(oH,0.045,w);
  if(z>1-small){hcSmall(x,y,px,w,i,j,vx,vy,R);return}
  const fit=cellInr(i,j,HCM,0.80,8966),a=TAU*h2(i,j,8931),r=mn(3.6+0.7*h2(i,j,8930),fit-1),off=mx(0,fit-r-0.8),
    ox=off*cos(a),oy=off*sin(a),k=0.68+0.2*z;
  if(R&&hyp(vx-dx+ox,vy-dy+oy)<R+r)return;
  const n=nucl(dx-ox,dy-oy,r,r*k,-sin(a),cos(a),px,1.55,0.62);
  oH=mix(oH,mx(oH,n),w);
  if(nM>0.5&&w>0.5)gLab=HCL+'parasitized macrophage';
  if(h2(i,j,8989)>load)return;
  const full=0.55+0.45*h2(i,j,8990);
  hcHaze(px,w*full*sstep(0,3,b));
  if(px>=4)return;
  for(let m=hcReach(x,y,3.75,0.6,8932)-4;m>=0;m-=4){
    const ii=hcY[m],jj=hcY[m+1],ex=hcY[m+2],ey=hcY[m+3],t=h2(ii,jj,8933),c=h2(ii,jj,8934),room=t>0.62?2.3:1.6;
    if(h2(ii,jj,8991)>full)continue;
    // The center of the yeast decides whose cytoplasm it lies in.
    const p=dx-ex,q=dy-ey;
    if(hyp(p-ox,q-oy)<r+room-0.6||R&&hyp(vx-ex,vy-ey)<R+room)continue;
    voroB(x-ex,y-ey,HCM,0.80,8966);
    if(vI===i&&vJ===j&&vB>room)hcInside(ex,ey,t,c,px,w)
  }
}
// Lymphocytes and plasma cells fill a gap between macrophages.
function hcSmall(x,y,px,w,i,j,vx,vy,R){
  voro(0.8*x-0.6*y,0.6*x+0.8*y,7.9,0.74,8975);
  const a=vI,b=vJ,dx=0.8*vDx+0.6*vDy,dy=0.8*vDy-0.6*vDx,r=mn(2.3+0.4*h2(a,b,8976),cellInr(a,b,7.9,0.74,8975)-0.1);
  if(r<1.7)return;
  if(R&&hyp(vx-dx,vy-dy)<R+r)return;
  voroB(x-dx,y-dy,HCM,0.80,8966);
  if(vI!==i||vJ!==j||vB<r)return;
  oH=mix(oH,mx(oH,nucl(dx,dy,r,r*0.94,1,0,px,2.4,0.14)),w);
  if(nM>0.5&&w>0.5)gLab='Lymphocyte'
}
// Yeasts free in necrotic debris, crowded in some fields and absent from
// others. They cannot be made out in H&E.
function hcFree(u,v,px,w,dens){
  if(stainMode!=='gms')return;
  const k=det(px,0.9,4.5)*w;
  if(k){
    for(let n=hcReach(u,v,4.9,0.72,8935)-4;n>=0;n-=4){
      const i=hcY[n],j=hcY[n+1],dx=hcY[n+2],dy=hcY[n+3],T=u-dx,G=v-dy;
      if(h2(i,j,8936)<dens*sstep(0.43,0.76,vnoise(T/83,G/76,8937)*0.72+0.28*vnoise(T/19,G/21,8938)))
        hcSilver(dx,dy,h2(i,j,8939),h2(i,j,8940),px,k)
    }
  }
  if(k<w)oMarker=mx(oMarker,0.16*dens*mix(0.36,sstep(0.43,0.76,vnoise(u/83,v/76,8937)),det(px,6,24))*(w-k))
}
// ---- the lung ----
// Fibrous layers wrap a round zone of old necrosis. Each ring of it is a
// former edge. The oldest part, at the center, has calcified.
function hcLung(x,y,px){
  const u=x-HCX,v=y-HCY,r=hyp(u,v),th=atan2(v,u),cx=cos(th),cy=sin(th),
    R=3930+95*sin(2*th+1.1)+72*sin(3*th+2.6)+38*sin(5*th+0.7)+21*sin(8*th+4)+13*sin(13*th+2),
    dep=R-r+(px<60?16*(vnoise(u/60,v/60,8943)-0.5):0);
  if(dep<=0)return false;
  const T=th*3700,wall=690+62*sin(2*th+4)+44*sin(5*th+1.9)+19*sin(9*th),
    nec=dep-wall-165-60*(vnoise(u/170,v/170,8945)-0.5);
  // Epithelioid cells and an occasional giant cell line the necrosis.
  const w=det(px,1.2,6);
  let inner=dep>wall;
  if(px<9&&abs(dep-wall)<16){
    voro(u,v,12.28,0.75,7030);
    const p=u-vDx,q=v-vDy;inner=R-hyp(p,q)>wall
  }
  if(!inner){
    // Lymphocytes keep to the outer layers of collagen, in loose groups.
    const crowd=sstep(0.40,0.72,vnoise(T/330,dep/150,8946))*sstep(330,120,dep)+0.5*sstep(120,30,wall-dep)*vnoise(T/90,2,8946);
    gLab=HCL+(crowd>0.45?'lymphocytes in the capsule':'fibrous capsule');
    fibroL(T,dep,px,0.70);
    // Old collagen is hyaline, with few nuclei.
    if(crowd>0.03&&dep>7){
      const h=oH;
      if(w){
        voro(u,v,8.1,0.6,8947);
        const p=u-vDx,q=v-vDy,g=R-hyp(p,q),z=h2(vI,vJ,8948),
          c=sstep(0.40,0.72,vnoise(atan2(q,p)*3700/330,g/150,8946))*sstep(330,120,g)+0.5*sstep(120,30,wall-g)*vnoise(atan2(q,p)*41.1,2,8946);
        if(z<0.78*c&&g>9){const rr=2.35+0.4*h2(vI,vJ,8949);oH=mx(oH,nucl(vDx,vDy,rr,rr*0.93,1,0,px,2.4,0.14));if(nM>0.5)gLab='Lymphocyte'}
      }
      oH=mix(h+0.25*crowd,oH,w)
    }
    if(px<20&&dep<230){
      // Carbon taken up in the lung before the scar formed.
      voro(u,v,31,0.9,8950);
      if(h2(vI,vJ,8951)<0.16&&vF<6)oK+=0.8*sstep(0.5,0.72,vnoise(u/1.7,v/1.7,130))*sstep(6,3.5,vF)*det(px,2,9)
    }
    return
  }
  if(nec<0){
    gLab=HCL+'epithelioid histiocytes';
    tbHistiocytes(u,v,px,false);
    const h=oH,e=oE;
    if(w){
      voro(u,v,92,0.55,8952);
      const p=u-vDx,q=v-vDy,g=R-hyp(p,q),t=h2(vI,vJ,8953),D=22+7*t;
      if(vF<D&&t<0.34&&g-wall>D+3&&g-wall<150-D)hcGiant(px,w,vI,vJ,vDx,vDy,vF,D,h,e)
    }
    return
  }
  // Necrosis. The outlines of old rings are still visible in it.
  const ring=0.5+0.5*sin(nec/61+3.4*vnoise(u/520,v/520,8954)+1.2*vnoise(u/90,v/90,8955)),
    calc=nec-1390+640*(vnoise(u/510,v/470,8956)-0.5)+150*(vnoise(u/97,v/88,8957)-0.5),k=sstep(-60,60,calc);
  tbCaseum(u,v,px,-nec*0.5,1);
  oE+=0.17*(ring-0.5);oH+=0.03*ring;
  gLab=HCL+'necrotic center';
  if(k){
    // Calcium salts in basophilic plates that follow the rings. The knife
    // has broken some of them into angular fragments.
    const p=0.8*u-0.6*v,q=0.6*u+0.8*v,fine=det(px,0.7,5),
      f=0.55*vnoise(p/230,q/210,8958)+0.27*vnoise(u/71,v/66,8959)+0.18*vnoise(p/23,q/25,8960)+0.13*(ring-0.5),
      m=k*sstep(0.40,0.52,f+0.05*fine*speck(u/2,v/2));
    let crack=0;
    if(px<14&&m){
      const c=det(px,2,14);
      voroB(u+17*speck(v/40,u/40),v+17*speck(u/40+9,v/40),97,0.95,8987);
      crack=c*line(vB,2.7*sstep(0.38,0.8,vnoise(u/170,v/160,8988)),px)
    }
    const g=0.72+0.34*f+0.20*fine*speck(u/3,v/3)+0.12*ring;
    // Cracks and gaps let light through where they are too fine to see.
    const far=1-det(px,2,14);
    oH=mix(oH,g-0.09*far,m);oE=mix(oE,0.38-0.085*far,m);
    if(crack){oH*=1-0.94*crack*m;oE*=1-0.92*crack*m}
    if(m>0.5)gLab=HCL+'dystrophic calcification'
  }
  hcFree(u,v,px,(1-0.7*k)*sstep(230,520,nec),0.95)
}
// A multinucleated giant cell with its nuclei scattered or in an arc.
function hcGiant(px,w,i,j,dx,dy,f,D,h,e){
  const a=TAU*h2(i,j,8961),n=6+floor(5*h2(i,j,8962)),c=aa(D-f-1.5*speck(gX/9,gY/9),px+0.8);
  let H=0.05;
  for(let k=0;k<n;k++){
    const t=a+4.3*k/n,q=(D-6.6)*(0.8+0.2*h2(i+k,j,8963)),X=dx-q*cos(t),Y=dy-q*sin(t);
    H=mx(H,nucl(X,Y,3.6,2.7,-sin(t),cos(t),px,1.7,0.5))
  }
  oH=mix(h,H,c*w);oE=mix(e,0.62+0.07*speck(gX/2,gY/2)*secDetail,c*w);
  if(c*w>0.5)gLab=HCL+'giant cell'
}
// ---- the adrenal glands ----
// Sheets of parasitized macrophages replace the medulla and most of the
// cortex and then necrose. A rim of cortex survives under the capsule.
function hcDeep(x,y,o,dep){
  return dep-690+560*(vnoise(x/1250,y/1250,8964)-0.5)+210*(vnoise(x/260,y/260,8965)-0.5)
}
function hcAdrenal(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<220)return false;
  let m=hcDeep(x,y,o,dep);
  if(m< -40)return false;
  const x0=x,y0=y,near=m<40;
  if(px<12){x+=hcWarp(y0,x0);y+=hcWarp(x0+190,y0)}
  const w=det(px,1.4,7);
  let p=x,q=y,D=dep;
  if(w){
    // The cells at the edge are drawn whole, each placed by its center.
    voro(x,y,HCM,0.80,8966);p=x-vDx;q=y-vDy;
    D=-1000*sdf(o.sh,p/1000,q/1000);m=hcDeep(p,q,o,D)
  }
  if(m<0)return false;
  if(w&&near&&px<6){
    // A nucleus of the cortex at the edge stays whole, in front.
    const X=x0+5.4*speck(x0/24,y0/24),Y=y0+5.4*speck(y0/24-8,x0/24+54);
    voro(X,Y,14,0.85,214);
    if(vF<3.4){
      const a=x0-vDx,b=y0-vDy,u=a+hcWarp(b,a),v=b+hcWarp(a+190,b);
      voro(u,v,HCM,0.80,8966);
      if(hcDeep(u-vDx,v-vDy,o,-1000*sdf(o.sh,(u-vDx)/1000,(v-vDy)/1000))<0)return false
    }
  }
  const nec=m-560-430*(vnoise(p/520,q/520,8967)-0.5)-120*(vnoise(p/110,q/110,8968)-0.5);
  if(nec>0){
    tbCaseum(x,y,px,-nec,1);
    oR+=0.05*sstep(0.55,0.8,vnoise(x/210,y/230,8969));
    gLab=HCL+'adrenal necrosis';
    hcFree(x,y,px,1,1);
    return
  }
  gLab=HCL+'macrophages in the adrenal';
  const mixed=0.16+0.30*sstep(90,0,m);
  oE+=0.328;oH+=0.140;
  hcTint(x,y);
  if(!w)return;
  // Dilated sinusoids and small vessels pass between the cells.
  voro(x,y,150,0.8,8971);
  const vx=vDx,vy=vDy,vf=vF,rr=vf<48&&h2(vI,vJ,8972)<0.6?8+11*h2(vI,vJ,8973):0,vk=vI+31*vJ;
  if(vf<rr){
    const e=oE,h=oH;oE=oH=0;
    vesselRing(x,y,px,vx,vy,vf,rr,2.1,vk);oE=mix(e,oE,w);oH=mix(h,oH,w);oR*=w;
    if(w>0.5)gLab='Sinusoid';
    return
  }
  hcSheet(x,y,px,w,0.88,mixed,vx,vy,rr)
}
// Macrophages have curved borders. The same slow bend serves the lattice
// of cells and all that lies in it.
function hcWarp(a,b){return 1.9*speck(a/15,b/17)}
function hcTint(x,y){const t=vnoise(x/61,y/55,8974)-0.5;oH*=1+0.35*t;oE+=0.07*t}
// ---- the liver ----
// Rounded groups of macrophages lie among the hepatocytes, and single
// swollen Kupffer cells in the sinusoids. Portal tracts, central veins
// and the capsule stay clear of both.
let hlR=0,hlI=1e9,hlJ=1e9,hlO=null;
function hcGroup(x,y,o){ // µm inside the nearest group (negative outside)
  voro(x,y,980,0.7,8977);
  const dx=vDx,dy=vDy;
  if(vI!==hlI||vJ!==hlJ||o!==hlO){
    const i=vI,j=vJ,h=hi(i,j,8977),
      X=(i+0.5+((h&65535)/65536-0.5)*0.7)*980,Y=(j+0.5+((h>>>16)/65536-0.5)*0.7)*980;
    hlI=i;hlJ=j;hlO=o;
    let R=h2(i,j,8978)<0.86?56+72*h2(i,j,8979):0;
    if(R){
      voro3(X,Y,1150,0.55,63);
      const cv=34+26*h2(vI,vJ,64);
      if(vF<cv+R+22||(vF3-vF-120)*0.5<R+14||-1000*sdf(o.sh,X/1000,Y/1000)<R+90||o.sheath&&o.sheath(X,Y)<R+30)R=0
    }
    hlR=R
  }
  if(!hlR)return -1e3;
  const f=hyp(dx,dy);
  return f>hlR+60?-60:hlR-f+17*(vnoise(dx/38+hlI,dy/38+hlJ,8980)-0.5)
}
function hcLiver(x,y,px,o){
  let g=hcGroup(x,y,o);
  if(g< -34)return false;
  const w=det(px,1.4,7);
  if(!w){
    if(g<0)return false;
    gLab=HCL+'macrophages in the liver';oE+=0.335;oH+=0.17;hcTint(x,y);return true
  }
  const x0=x,y0=y;
  x+=hcWarp(y0,x0);y+=hcWarp(x0+190,y0);
  voro(x,y,HCM,0.80,8966);
  g=hcGroup(x-vDx,y-vDy,o);
  if(g<0)return false;
  gLab=HCL+'macrophages in the liver';
  oE+=0.37;oH+=0.17;
  hcSheet(x,y,px,w,0.92,0.18+0.30*sstep(26,6,g),0,0,0);
  return true
}
// One swollen Kupffer cell for a site of the lattice, or none. It must
// lie in a sinusoid, clear of the vessels.
const hkS=Array.from({length:64},()=>({i:1e9,j:0,o:null,r:0,x:0,y:0,c:1,s:0}));
function hcKupffer(i,j,o){
  const a=hkS[(i+9*j)&63];
  if(a.i===i&&a.j===j&&a.o===o)return a;
  a.i=i;a.j=j;a.o=o;a.r=0;
  if(h2(i,j,8981)>0.62)return a;
  for(let k=0;k<5;k++){
    const X=(i+0.18+0.64*h2(i+7*k,j,8982))*66,Y=(j+0.18+0.64*h2(i,j+7*k,8983))*66;
    voro3(X,Y,1150,0.55,63);
    const cv=34+26*h2(vI,vJ,64),lx=vDx,ly=vDy,r=vF,s=vF2-vF,wx=wDx,wy=wDy;
    if(r<cv+22||vF3-vF<158||-1000*sdf(o.sh,X/1000,Y/1000)<70||o.sheath&&o.sheath(X,Y)<30)continue;
    const D=sinusDepth(X,Y,lx,ly,r,s,wx,wy);
    if(D> -1.6)continue;
    const gx=sinusDepth(X+1,Y,lx+1,ly,hyp(lx+1,ly),s,wx+1,wy)-D,gy=sinusDepth(X,Y+1,lx,ly+1,hyp(lx,ly+1),s,wx,wy+1)-D,l=hyp(gx,gy)||1;
    if(hcGroup(X,Y,o)> -22)continue;
    a.x=X;a.y=Y;a.c=-gy/l;a.s=gx/l;a.r=7.8+2.6*h2(i,j,8984);break
  }
  return a
}
// Room for the nucleus of a hepatocyte beside these cells.
function hcLivRoom(x,y,o){
  let m=-hcGroup(x,y,o)-9;
  if(m<0)return m;
  const I=floor(x/66),J=floor(y/66);
  for(let b=-1;b<=1;b++)for(let c=-1;c<=1;c++){
    const a=hcKupffer(I+c,J+b,o);
    if(a.r)m=mn(m,hyp(x-a.x,y-a.y)-a.r-0.6)
  }
  return m
}
function hcKup(x,y,px,w,o){
  const I=floor(x/66),J=floor(y/66),fx=x-I*66,fy=y-J*66;
  // The centers stay 12 µm inside their squares.
  const a=hcKupffer(I,J,o);
  if(!a.r)return;
  const dx=x-a.x,dy=y-a.y,u=dx*a.c+dy*a.s,v=dy*a.c-dx*a.s,q=hyp(u,v*1.32),c=aa(a.r-q,px+0.5);
  if(c<=0)return;
  gLab=HCL+'parasitized Kupffer cell';
  const m=c*w,R=a.r,side=h2(a.i,a.j,8992)<0.5?-1:1,ox=side*(R-3.1),r=2.9;
  oE=mix(oE,0.33+0.05*secDetail*speck(x/2,y/2),m);oH=mix(oH,0.05,m);
  oH=mix(oH,mx(oH,nucl(u-ox,v,2,r,1,0,px,1.8,0.45)),m);
  hcHaze(px,m);
  if(px>=4)return;
  for(let n=hcReach(u+91.7*(a.i&31),v+67.3*(a.j&31),3.5,0.5,8932)-4;n>=0;n-=4){
    const ii=hcY[n],jj=hcY[n+1],ex=hcY[n+2],ey=hcY[n+3],t=h2(ii,jj,8933),z=t>0.62?2.2:1.5,p=u-ex,k=v-ey;
    if(hyp(p,k*1.32)<R-z&&hyp((p-ox)*1.3,k)>r+z-0.3)hcInside(ex,ey,t,h2(ii,jj,8934),px,m)
  }
}
