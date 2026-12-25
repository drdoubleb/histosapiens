// A subacute eczematous patch with small, more acute foci. Compare
// the same stretch of the lateral knee with plaque psoriasis.
const EC_SK='Eczema · ';
function ecExtent(t){return sstep(8800,7030,abs(t))}
function ecActivity(t){
  return mx(sstep(430,97,abs(t+3840)),sstep(0.33,0.79,skinNoise(t/360,1,15800)))
}
function ecLift(t){return 25+23*ecActivity(t)+21*skinNoise(t/232,2,15800)+10*skinNoise(t/57,2,15801)}
function ecScale(t){return 16+ecActivity(t)*(15+24*skinNoise(t/123,3,15801))+11*skinNoise(t/51,0,15801)}
const ECZEMA_SKIN={x0:145,x1:149,y0:1255,y1:1273,wall:ecWall,
  relief(X,Y,dB){
    if(dB< -0.61||dB>0.17)return null;
    const t=1000*Y-1264000,w=ecExtent(t);
    return w?dB-w*(ecLift(t)+ecScale(t)-16)/1000:null
  }};
function ecWall(x,y,px,dB){
  const X=x/1000,Y=y/1000,d=-1000*sdf(S.body,X,Y),
    w=ecExtent(y-1264000),dep=mx(0,mix(-1000*dB*(1-0.22*w),d,sstep(222,580,d)));
  skHk=ecPatch;skJz=1;plaqueLoad=w;
  skin(x,y,px,dep,X,Y,0,S.body,2300);
  skHk=null;plaqueLoad=0;
  if(w<0.32){
    const f=sstep(0,0.32,w),H=oH,E=oE,R=oR,K=oK,Y0=oY,lab=gLab;
    oH=oE=oR=oK=oY=0;
    skin(x,y,px,dep,X,Y,0,S.body,2300);
    oH=mix(oH,H,f);oE=mix(oE,E,f);oR=mix(oR,R,f);oK=mix(oK,K,f);oY=mix(oY,Y0,f);
    if(f>0.5)gLab=lab
  }
  skJz=0
}
// t runs along the surface and z goes inward from the living epidermis.
// Broad, irregular acanthosis with foci of intercellular edema.
function ecBase(t){
  return 64+34*ecActivity(t)+87*skinNoise(t/121,1,15802)+31*skinNoise(t/52,2,15803)+7*skinNoise(t/22,3,15804)
}
function ecPatch(x,y,px,dep,cuff=-300,turn=1000){
  const X=x/1000,Y=y/1000,t=y-1264000,w=ecExtent(t),d=-1000*sdf(S.body,X,Y);
  if(d>=505||!w)return false;
  const z=d+w*ecLift(t)-16;
  if(z<0){ecCrust(px,t,z,mix(16,ecScale(t),w));return true}
  let edge=ecBase(t)-z;
  if(w<1){
    const j=skinProfile(sarc(S.body,X,Y)*1000,Y,0,false,px);
    edge=mix(j-skSC-z,edge,sstep(0.12,1,w))
  }
  edge=sMax(edge,cuff,38);
  if(edge>0){
    ecSpinous(t,z,px,edge,w*sstep(0,52,turn));
    if(cuff>0&&turn<76)gLab='Infundibulum'
  }else ecVenule(x,y,px,t,z,-edge,w,false);
  return true
}
// Serum and retained nuclei are patchy in the scale. Loose, paler
// flakes alternate with dense pink droplets of dried exudate.
function ecCrust(px,t,z,sc){
  const w=det(px,1,4),active=ecActivity(t),k=-z/sc;
  gLab=EC_SK+(active>0.59?'serum crust':'scale');
  oH=0.071+0.06*active;oE=0.35+0.29*active;
  if(!w)return;
  const u=z+3.7*sin(t/27+z/10)+1.8*speck(t/17,z/9),
    slit=line(abs(u-8*Math.round(u/8)),1.3,px)*sstep(0.12,0.75,k),
    serum=active*sstep(0.17,0.54,speck(t/25,z/9)+0.17*speck(t/8,z/2.8));
  oE+=w*(0.94*serum+0.06+0.14*speck(t/21,u/3)-0.49*slit*(1-serum));
  voro(t,2.7*u,13,0.78,15805);
  const a=mn(4.3,cellInr(vI,vJ,13,0.78,15805));
  oH+=w*((h2(vI,vJ,15806)<active*0.46?sstep(0,3,mn(sc+z,-z))*nucl(vDx,vDy,a,a*0.51,1,0,px,1.86,0.31):0)-0.042*active)
}
// Intercellular fluid coalesces locally into a few small vesicles.
// Leave a roof, floor and intervening strands of viable epidermis.
function ecPocket(t,z){
  const i=Math.round((t+3910)/1680),a=t+3910-i*1680-407*(h2(i,0,15807)-0.5)*(i?1:0),
    b=z-62+0.14*a;
  if(abs(a)>156)return -99;
  return sMax(31-hyp(a*0.61,b),18-hyp((a+34)*0.75,b+18),9)
    +13*(vnoise(t/19,z/16,15808)-0.5)+4*(vnoise(t/6,z/6,15809)-0.5)
}
function ecClear(t,z,edge,active){
  return active>0.5?mn(ecPocket(t,z)-75*(1-active),mn(edge-19,z-17)):-99
}
function ecWarpT(t,z){return 1.5*speck(t/11,z/10)+0.55*speck(t/4,z/4)}
function ecWarpZ(t,z){return 1.19*speck(t/14,z/15)+0.46*speck(t/4,z/7)}
function ecDepth(b){return (b-35+sqrt((b-35)*(b-35)+72*b))*0.5}
function ecSpinous(t,z,px,edge,w){
  const active=ecActivity(t)*w,f=det(px,1.6,6),base=sstep(21,4,edge),gran=sstep(17,6,z)*(1-0.73*active),
    pocket=ecClear(t,z,edge,active);
  if(pocket>0){
    gLab=EC_SK+'intraepidermal vesicle';
    oE=0.059+0.054*vnoise(t/24,z/21,15810);oH=0.023;
    if(f&&pocket>2){
      voro(t,z,21,0.93,15811);
      if(vF<6&&h2(vI,vJ,15812)<0.38&&ecClear(t-vDx,z-vDy,ecBase(t-vDx)-z+vDy,ecActivity(t-vDx)*w)>7){
        oE+=f*0.16*aa(4.9-vF,px+0.7);
        oH+=f*sstep(2,7,pocket)*nucl(vDx,vDy,3.33,3,1,0,px,2.37,0.19)
      }
    }
    return
  }
  const pool=0.53*active+0.94*vnoise(t/119,z/96,15813)-0.23,
    wet=mx(sstep(-44,0,pocket),c01(pool+0.22*vnoise(t/31,z/32,15814)))*sstep(11,39,z)*sstep(2,36,edge),
    space=0.17+(1.41+1.42*vnoise(t/24,z/32,15833))*wet;
  gLab=EC_SK+(wet>0.39?'spongiosis':gran>0.44?'granular layer':'acanthosis');
  oH=0.298+0.126*base+0.125*gran-0.061*wet;oE=0.452-0.223*wet;
  if(!f)return;
  // The thin cytoplasmic bridges on either side share one transverse
  // coordinate measured along their common cell border.
  const b=z+17*z/(18+z);
  const tx=t+ecWarpT(t,z),bz=b+ecWarpZ(t,z);
  voroB(tx,bz,13.2,0.74,15815,0.97);
  const i=vI,j=vJ,dx=vDx,dy=vDy,
    room=cellInr(i,j,13.2,0.74,15815),
    lymph=h2(i,j,15816)<0.032+0.165*active&&bz-vDy>22&&room>3.5,
    a=mn(room-0.19,lymph?3.05:3.2+0.79*h2(i,j,15817)),
    core=1-hyp(dx/a,dy/(a*(lymph?1:0.91-0.29*gran))),
    across=abs(dx*vNy-dy*vNx)+0.72*speck(t/3,z/4),
    pitch=2.3+1.76*h2(i+vNI,j+vNJ,15830),
    bridge=line(abs(across-pitch*Math.round(across/pitch)),0.31+0.21*speck(t/5,z/7),px)
      *sstep(0.78,0.21,abs(across)*0.1),
    body=mx(aa(vBS-space,px+0.39),aa(a+0.72-vF,px+0.24)),
    tissue=body+(1-body)*bridge*(0.66+0.27*speck(t/7,z/8))*wet,
    cell=0.49+0.114*(h2(i,j,15818)-0.5)-0.22*(lymph?aa(4.24-vF,px+0.44):0)+0.047*speck(t/3,z/2),
    grain=gran*sstep(0.29,0.71,speck(t/1.25,z/0.84));
  oE=mix(oE,mix(0.053,cell,tissue),f);
  let n=0;
  if(vF<a+px){
    if(w===1&&mn(-pocket,mn(edge,z))<16){
      // Suppress whole nuclear profiles that would straddle either
      // face of the epithelium or a microscopic fluid space.
      const a0=tx-dx,b0=bz-dy,z0=ecDepth(b0),
        tc=a0-ecWarpT(a0,z0),zc=ecDepth(b0-ecWarpZ(a0,z0)),ec=ecBase(tc)-zc;
      if(zc<2.1||ec<a+0.55||ecClear(tc,zc,ec,ecActivity(tc))> -a-0.9){
        oH=mix(oH,0.038+0.133*tissue+0.62*grain,f);return
      }
    }
    n=nucl(dx,dy,a,a*(lymph?1:0.91-0.29*gran),1,0,px,lymph?2.72:1.79+0.32*base,lymph?0.13:0.53)
  }
  oH=mix(oH,0.038+0.133*tissue+0.62*grain+n*sstep(0,2.1,mn(-pocket,mn(edge,z))),f);
  if(lymph&&core>0&&f>0.5)gLab=EC_SK+'lymphocyte exocytosis'
}
// Small superficial venules and the surrounding cuffs of lymphocytes.
// Vessel caliber, depth, orientation and cuff density vary independently.
function ecVenule(x,y,px,t,z,depth,w,check){
  const infl=w*sstep(471,296,z),f=det(px,1.4,6),
    k=Math.round(t/361),a=t-k*361-154*(h2(k,1,15819)-0.5),b=z-225-146*h2(k,2,15819),
    ang=(h2(k,3,15819)-0.5)*1.66,u=a*cos(ang)+b*sin(ang),v=b*cos(ang)-a*sin(ang),
    r=8+9*h2(k,4,15819),l=r*(1.43+1.93*h2(k,5,15819)),
    d=hyp(u*r/l,v+0.21*u*u/l)-r,
    cuff=sstep(100,31,hyp(u*0.91,v)+34*(vnoise(t/26,z/23,15820)-0.5))*infl;
  if(check)return mn(depth,d-2.7)>5?0.061*infl+0.97*cuff*sstep(0.01,0.72,vnoise(t/52,z/57,15823)):0;
  if(d<2.7&&w>0.25){
    gLab=EC_SK+'superficial vessel';
    if(d<0){oE=0.105;oR=mix(0.46,f?1.49*rbcM(x,y,px,15821,0.77):0,f)}
    else{
      const arc=(r+l)*atan2(v/r,u/l)*0.5;
      oE=0.42;oH=0.145+f*nucl(arc-19*Math.round(arc/19),d-1.31,5,1.45,1,0,px,1.73,0.39)
    }
    return
  }
  fibro(x,y,px,0.74-infl*(0.3+0.19*vnoise(t/127,z/112,15822)),219);
  const room=mn(depth,d-2.7);
  if(room<12)oH=mix(FIBH,oH,sstep(0,12,room));
  gLab=cuff>0.36?EC_SK+'perivascular inflammation':infl>0.55?EC_SK+'papillary edema':'Reticular dermis';
  if(infl<=0)return;
  const dense=0.061*infl+0.97*cuff*sstep(0.01,0.72,vnoise(t/52,z/57,15823));
  oH+=0.388*dense*(1-f);
  if(f&&room>0.5){
    voro(x,y,9.32,0.81,15824);
    if(vF>5)return;
    const tc=t-vDy,zc=z+vDx+0.07*vDy+w*(ecLift(tc)-ecLift(t));
    if(h2(vI,vJ,15825)>ecVenule(x,y,px,tc,zc,zc-ecBase(tc),w,true))return;
    const dx=vDx,dy=vDy,a1=mn(3.21,cellInr(vI,vJ,9.32,0.81,15824));
    voro(x-dx,y-dy,36,0.9,909);
    if(vF<9.8&&h2(vI,vJ,910)<0.45)return;
    oH=mx(oH,f*sstep(1,7,room)*nucl(dx,dy,a1,a1*0.916,1,0,px,2.51,0.21))
  }
}
