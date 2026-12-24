// Acute left intracapsular fracture. In µm, s runs up and out along
// the break, n toward the shaft. Both faces derive from one fracture
// trace. The head stays in its socket. Move the opposite cut surface,
// cortex, osteons and marrow together with the shaft fragment.
const hipFx='Femoral neck fracture · ';
function neckCrack(s){
  return -763+570*speck(s/2450,13)+340*speck(s/690,45)+151*speck(s/198,12)+
    41*speck(s/49,88)+16*speck(s/16,27)+4*speck(s/4.9,97)
}
function hipFracture(x,y,px,d,o){
  if(px>=390)return false;
  const u=x-114000,v=y-926000,s=0.8*u-0.6*v,n=0.6*u+0.8*v;
  if(n< -5500||n>13300||abs(s)>21200)return false;
  const end=o.end,J=end.J,slip=sstep(13300,2900,n)*sstep(21200,18800,abs(s)),
    rise=(1410+0.03*s)*slip,shear=420*slip,
    top=n-neckCrack(s),bottom=mx(186-top,rise+neckCrack(s-shear)-n),
    dist=mn(top,bottom),distal=bottom<top,
    a=distal?x-(0.6*rise+0.8*shear):x,b=distal?y-(0.8*rise-0.6*shear):y,
    other=distal||dist>0?sdf(J.head,(x-0.6*rise-0.8*shear)/1000,(y-0.8*rise+0.6*shear)/1000):d,
    surface=dist>0?mix(d,other,top/(top+bottom)):distal?other:d;
  // A little blood escapes through each cortical break into the recess.
  // Respect the outer capsule and the unaffected synovium beyond it.
  if(surface>0){
    const cap=sdf(J.cap,x/1000,y/1000);
    if(cap>=-J.wall)return false;
    const fold=hipWidth(x/1000),spill=dist+2820+455*speck(x/370,y/320)-560*surface;
    if(spill>0&&d<fold){
      gOrg='Hip joint';fractureClot(x,y,px,s,n);
      const fill=sstep(0,1710,spill);
      oR*=fill;oH*=fill;oE=mix(0.015,oE,fill);
      gLab=fill>0.35?hipFx+'blood in joint':'Joint cavity';return true
    }
    if(!distal||d>0.026&&surface>0.026)return false;
    gOrg='Hip joint';
    if(surface<0.026)synovium(a,b,px,0);
    else{gLab='Joint cavity';oE=0.015}
    return true
  }
  if(dist>0){
    const edge=neckChip(x,y,px,dist);
    if(edge>=0)return true;
    fractureClot(x,y,px,s,n,-edge);return true
  }
  if(!distal&&dist< -3250)return false;
  ballBone(a,b,px,surface,end);
  if(dist< -3250)return true;
  if(gLab==='Cortical bone'||gLab==='Haversian canal'){
    if(dist> -720)gLab=hipFx+'broken cortex';
    return true
  }
  if(gLab==='Trabecular bone'||gLab==='Osteocyte'||gLab==='Endosteum'||
      gLab==='Osteoblasts'||gLab==='Bone lining cells'||gLab==='Osteoclast'){
    if(dist> -368&&gLab==='Trabecular bone')gLab=hipFx+'broken trabecula';
    return true
  }
  // Marrow hemorrhage stops at the remaining bone. Let some islands
  // of native fat persist all the way to the cut surfaces.
  const flood=dist+1025+1090*speck(x/784,y/841)+560*speck(x/277,y/245)+258*speck(x/68,y/114);
  if(flood< -300)return true;
  let load=sstep(-300,468,flood);
  if(load){
    // Retain fat spaces on the same lattice as the surrounding marrow.
    const density=c01(0.45+0.43*sstep(-1040,-14,dist)+0.32*speck(x/406,y/380));
    if(px<48){
      voroB(a,b,78,0.9,36);
      if(h2(vI,vJ,37)<MWP&&h2(vI,vJ,14200)>density){
        const fat=aa(mn(vB-0.9,mwRad(vI,vJ)-vF),mn(px,16));
        load*=1-fat
      }
    }else load*=0.29+0.71*density;
    const h=oH,e=oE,r=oR,lab=gLab;
    oH=oE=oR=0;
    fractureClot(x,y,px,s,n,100,a-x,b-y);
    oH=mix(h,oH,load);oE=mix(e,oE,load);oR=mix(r,oR,load);
    gLab=load>0.47?hipFx+'marrow hemorrhage':lab
  }
  return true
}

// Splinters of old lamellar bone within the clot. Oblique faces meet in
// sharp corners. A few lacunae survive within the larger fragments.
// A zero pixel size requests only clearance at the centre of a cell.
function neckChip(x,y,px,dist){
  voro(x,y,458,0.91,14201);
  const i=vI,j=vJ,k=h2(i,j,14202);
  if(k<0.51||vF>240)return -100;
  const r=mn(0.81*cellInr(i,j,458,0.91,14201),54+145*h2(i,j,14203)),
    a=TAU*h2(i,j,14213),c=cos(a),s=sin(a),u=vDx*c+vDy*s,v=vDy*c-vDx*s,
    edge=mn(r-abs(u+v*0.28),r*(0.23+0.49*h2(i,j,14204))-abs(v+0.24*u)-0.28*abs(u+0.41*r)),
    z=mn(edge+11*speck(x/39,y/32)+3*speck(x/6,y/8),dist-21);
  if(z<0||!px)return z;
  const w=det(px,1.3,6);
  oE=1.08+w*(0.034+0.078*sin((v-0.0009*u*u)*TAU/7.7));oH=0.112;
  if(w){
    voro(x,y,24,0.76,14205);
    if(vF<6&&h2(vI,vJ,14206)>0.17){
      const slope=0.0018*u+0.34*(h2(vI,vJ,14215)-0.5),
        x1=c*vDx+s*vDy,y1=c*vDy-s*vDx-slope*x1,
        m=w*aa(1.93-hyp(x1*0.38,y1),px);
      if(z>21||neckChip(x-vDx,y-vDy,0,dist)>7){
        oE=mix(oE,0.09,m);oH=mix(oH,nucl(x1,y1,3.21,1.1,1,0,px,1.8,0.17),m)
      }
    }
  }
  gLab=hipFx+'bone fragment';return z
}

// Alternating erythrocyte-rich and fibrin-rich areas, with scattered
// neutrophils. Choose cells by the local density at their centres.
function neckBlood(s,n){
  const u=n+448*speck(s/1112,n/1271)+137*speck(s/367,n/415)+29*speck(s/86,n/132);
  return sstep(-0.43,0.72,speck(s/812,u/396)+0.68*speck(s/226,u/86)+0.3*speck(s/114,u/45))
}
function neckRed(x,y,rank,o,edge){
  if(edge<16&&neckChip(x,y,0,1000)>-3.25)return false;
  const a=x-114000,b=y-926000;
  return rank<233*(0.95-0.89*neckBlood(0.8*a-0.6*b,0.6*a+0.8*b))
}
// Check clearance from native bone at the cell centre in the original
// marrow coordinates. Keep the erythrocyte lattice fixed across the clot.
function neckFits(x,y,r){
  const t=trabN(x,y);
  if(t<mwTh+0.04&&trabD(x,y,mwTh,t)<r+liningWidth(x,y))return false;
  return mwDc>20||-sdf(mwSh,x/1000,y/1000)>mwCt+r/1000
}
function neckMarrowRed(x,y,rank,dx,dy){
  return neckFits(x+dx,y+dy,3.6)&&neckRed(x,y,rank,null,100)
}
function fractureClot(x,y,px,s,n,edge=100,dx0,dy0){
  const d=det(px,1.35,4.5),w=det(px,2.5,10),mesh=neckBlood(s,n),
    loose=0.28+0.67*vnoise(x/612,y/778,14214),fill=0.95-0.89*mesh,
    u=n+265*vnoise(s/376,n/440,14216)+81*vnoise(s/96,n/158,14217),
    h=u+22*vnoise(s/46,u/45,14218)+8*vnoise(s/19,u/27,14219),
    thread=w*(0.26*speck(s/39,h/5)+0.22*speck(s/19,h/1.55)+0.12*speck(x/5,y/6));
  const near=dx0!==undefined&&(mwDc<24||mwN<mwTh+0.046),
    red=d?mn(1,near?cardiacRed(x,y,px,neckMarrowRed,dx0,dy0):cardiacRed(x,y,px,neckRed,null,edge)):0;
  oE=0.115+loose*mesh*(0.53+thread)+thread*0.32+0.058*speck(s/62,u/41)+0.049*lowGrain(x,y);
  oH=0.026+0.043*mesh+0.024*speck(s/78,u/56);
  oR=mix(0.734*fill,0.115*fill-Math.log(1-0.71*red)/0.82,d);
  gLab=hipFx+(mesh>0.67?'fibrin':'hematoma');
  if(!d)return;
  voro(x,y,29,0.78,14210);
  if(vF>6.3+px||h2(vI,vJ,14211)>0.073+0.24*mesh)return;
  const dx=vDx,dy=vDy,r=vF,t=h2(vI,vJ,14212)*0.59;
  if(near&&!neckFits(x-dx+dx0,y-dy+dy0,6.3)||edge<24&&neckChip(x-dx,y-dy,0,1000)>-7)return;
  const lab=gLab,e=oE,h0=oH,m=leuko(dx,dy,r,px,t);
  oE=mix(e,oE-e,m*d);oH=h0*(1-m*d)+d*(oH-h0);oR*=1-m*d;
  gLab=m*d>0.5?hipFx+'neutrophil':lab
}
