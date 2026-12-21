// Partial mole. A small, relatively spared villus may contain several fetal
// capillaries. In the hydropic villi they are sparse. Test the capillary
// centre against both the trophoblastic mantle and any stromal cistern.
// Cache the fitted axes for nearby samples, including stromal cell centres.
let moleVessels=null;
function moleVessel(x,y,small){
  voro(x,y,27,0.61,9270);
  const i=vI,j=vJ;
  if(vF>17||h2(i,j,9271)>(small?0.64:0.031))return -1;
  if(!moleVessels)moleVessels=new Float64Array(64*8).fill(NaN);
  const f=moleVessels,k=((i+17*j)&63)*8;
  if(f[k]!==i||f[k+1]!==j){
    f[k]=i;f[k+1]=j;
    const h=hi(i,j,9270),u=27*(i+0.5+0.61*((h&65535)/65536-0.5)),
      v=27*(j+0.5+0.61*((h>>>16)/65536-0.5)),
      room=mn(cellInr(i,j,27,0.61,9270)-0.45,0.68*moleCoreDepth(u,v,true)-0.7),
      a=mn(room-1.31,6.2+6.66*h2(i,j,9272)),b=a*(0.57+0.39*h2(i,j,9273)),
      t=PI*h2(i,j,9274);
    f[k+2]=u;f[k+3]=v;f[k+4]=a;f[k+5]=b;f[k+6]=cos(t);f[k+7]=sin(t)
  }
  return f[k+5]<3.48?-1:k
}
function moleVesselGap(x,y,small){
  const k=moleVessel(x,y,small);
  if(k<0)return 1e6;
  const f=moleVessels,dx=x-f[k+2],dy=y-f[k+3],a=f[k+4],b=f[k+5],c=f[k+6],s=f[k+7];
  return (hyp((dx*c+dy*s)/a,(dy*c-dx*s)/b)-1)*b-1.31
}
function moleCapillary(x,y,px,small,detail){
  const k=moleVessel(x,y,small);
  if(k<0)return;
  const f=moleVessels,i=f[k],j=f[k+1],dx=x-f[k+2],dy=y-f[k+3],a=f[k+4],b=f[k+5],
    c=f[k+6],s=f[k+7],u=dx*c+dy*s,v=dy*c-dx*s,
    edge=(hyp(u/a,v/b)-1)*b+0.57*speck(x/4.4,y/4.6),
    lumen=aa(-edge,px+0.48);
  if(edge>2.6+0.5*px)return;
  let body=detail*aa(1.31-edge,px+0.47);
  const w=det(px,1,6),z=h2(i,j,9275),pair=a>8.14&&b>4.86,
    early=b>4.17&&z>0.49,occupied=z>0.09;
  let endo=0,red=0,nucleus=0,earlyCell=false;
  if(w){
    if(h2(i,j,9276)<0.85){
      endo=nucl(u,v-b+0.35+0.51*b*u*u/(a*a),mn(4.55,0.72*a),1.22+0.37*z,1,0,px,1.95,0.29);
      body=mx(body,nM*w*detail)
    }
    if(lumen&&occupied){
      // A pyknotic round nucleus within a cuff of hemoglobinized cytoplasm.
      // Oblique sections can also catch an adjacent mature red cell.
      const left=pair&&u<0,xx=pair?u+(left?3.77:-3.77):u,yy=v+0.68;
      earlyCell=early&&!left;
      if(earlyCell){
        const q=h2(i,j,9278),radius=mn(pair?3.75:3.96+0.41*q,b-0.76);
        nucleus=nucl(xx+1.13*(q-0.5),yy+1.2*(z-0.74),1.94+0.47*q,1.48+0.8*z,1,0,px,2.68,0.11);
        red=aa(radius-hyp(xx,yy*(1+0.19*q))+0.34*speck(x/3,y/3),px+0.22)*(0.76+0.19*z-0.82*nM)
      }else red=redCut(xx,yy,px,mn(3.38,b-0.76),hi(i,j,left?9277:9278),0.96)
    }
  }
  const blood=lumen*(1-c01(2*endo)),rim=line(abs(edge-0.54),0.57,px+0.42);
  oE=mix(oE,0.56-0.51*blood+0.14*rim,body);
  oH=mix(oH,0.056-0.048*blood+mix(0.068+(early?0.10:0),endo+nucleus,w),body);
  oR=mix(oR,blood*mix(occupied?0.51:0,1.94*red,w),body);
  oMarker*=1-body;
  if(body>0.5)gLab='Fetal capillary';
  if(endo*w*detail>0.53)gLab='Fetal endothelium';
  if(blood*w*detail*(red+nucleus)>0.39)
    gLab=earlyCell?'Fetal capillary · nucleated red blood cell':'Fetal capillary · red blood cell'
}

// Cache contour distances only near a cistern or the villous margin.
// Keep the three cell lattices separate when the case is changed.
let moleCellDepth=null;
function moleCellRoom(i,j,pitch,partial,small){
  if(!moleCellDepth)moleCellDepth=new Float64Array(3*64*3).fill(NaN);
  const f=moleCellDepth,k=3*(((i+19*j)&63)+(small?128:partial?64:0));
  if(f[k]!==i||f[k+1]!==j){
    const h=hi(i,j,9281);
    f[k]=i;f[k+1]=j;
    f[k+2]=moleCoreDepth(pitch*(i+0.5+0.71*((h&65535)/65536-0.5)),
      pitch*(j+0.5+0.71*((h>>>16)/65536-0.5)),partial)
  }
  return f[k+2]
}

// Fluid separates the stellate cells and fine strands of villous stroma.
// A denser fringe persists against the mantle and around the unlined
// cisterns. In a partial mole, small fibrous villi contrast with these.
function moleStroma(x,y,px,depth,partial,small,clearance){
  gLab=small?'Small villus · stroma':'Hydropic villus · stroma';
  // At the basal and chorionic plates the surface is also molded to the
  // plate. Leave a narrow zone of matrix between the plate and vessels.
  const w=det(px,1,6)*(clearance<70?sstep(0,5,depth):1),
    detail=det(px,4,16)*sstep(50,82,clearance),dense=small?1:0.56*sstep(59,1,depth),
    matrix=vnoise(x/67,y/72,9279)-0.5;
  let nucleus=0,marker=0,cell=0,mesh=0;
  if(secDetail){
    const u=0.84*x+0.54*y,v=0.84*y-0.54*x,
      a=u+14*speck(v/25,u/43)+2.8*speck(x/7,y/6),
      b=v+11*speck(u/31,v/26)+3.75*speck(y/8,x/9);
    voro3(a,1.46*b,19,0.92,9280);
    const strand=line(0.5*(vF2-vF),0.59,px+0.92)*sstep(-0.36,0.38,speck(x/12,y/17));
    mesh=secDetail*(0.32*(strand-0.07)+0.14*speck(a/23,b/2.6)+0.082*speck(a/3.4,b/17))
  }
  if(w){
    const pitch=small?11.35:15.7;
    voro(x,y,pitch,0.71,9281);
    const i=vI,j=vJ,dx=vDx,dy=vDy,cx=x-dx,cy=y-dy,choice=h2(i,j,9282);
    if(vF<9&&choice<(small?0.81:0.61)){
      const dep=depth<110?moleCellRoom(i,j,pitch,partial,small):110;
      if(dep>4.6&&(small||choice<0.24+0.37*sstep(61,0,dep))){
        const gap=partial?moleVesselGap(cx,cy,small):1e6,
          room=mn(mn(gap-0.34,dep*0.66),cellInr(i,j,pitch,0.71,9281)),
          z=h2(i,j,9283),angle=PI*h2(i,j,9284),q=h2(i,j,9285),c=cos(angle),s=sin(angle),
          u=dx*c+dy*s,v=dy*c-dx*s;
        if(room>2.52){
          if(!partial&&q<0.16){
            nucleus=mx(nucl(u+1.4,v-0.2,1.02+0.59*z,0.97,1,0,px,2.65,0.06),
              nucl(u-1.24,v+0.65,0.85+0.5*z,0.72+q,1,0,px,2.53,0.1));
            if(z<0.72)nucleus=mx(nucleus,nucl(u-0.48,v-1.7,0.8,0.56+q,1,0,px,2.32,0.11));
            if(nucleus*w>0.49)gLab='Stromal karyorrhexis'
          }else{
            const a=mn(room,3.49+1.57*q),b=mn(0.82*a,1.33+1.29*z);
            nucleus=nucl(u+0.25*speck(x/3,y/3),v+0.026*u*u,a,b,1,0,px,1.76+0.41*q,0.28+0.48*z);
            marker=nM*(0.89+0.11*q);
            if(nM*w>0.53)gLab='Villous stromal cell';
            const ray=mn(abs(v+0.031*u*u)+0.32*abs(u),abs(0.87*u-0.55*v)+0.54*abs(v));
            cell=aa(3.61-ray,px+1.1)*sstep(9,4,hyp(u,v))
          }
        }
      }
    }
  }
  oE+=mx(0.015,0.106+0.236*dense+0.11*matrix+mesh)+0.25*w*cell;
  oH+=0.021+0.017*dense+mix(0.019+0.071*dense,nucleus,w);
  if(partial){
    if(stainMode==='p57')oMarker=mix(0.018+0.072*dense,marker,w);
    if(detail)moleCapillary(x,y,px,small,detail);
    if(px>4)oR+=sstep(50,82,clearance)*(1-det(px,4,16))*(small?0.044:0.003)
  }
}
