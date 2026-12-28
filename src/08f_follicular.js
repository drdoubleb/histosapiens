// Encapsulated angioinvasive follicular thyroid carcinoma, left lobe.
// Keep the common gland, its parathyroids and the hip joints unchanged.
// The three outlines are in front of the native structures in this case only.
function addFtc(lobe){
  const sh=SP([[15.64,263.58],[18,259.8],[21.37,258.34],[25.1,259.41],[28.17,263.83],
    [29.28,269.9],[28.7,275.62],[26.7,279.52],[23,281.62],[19.5,281.21],[16.67,278.36],
    [14.91,273.55],[14.76,269.9]],3,false,0.23);
  // The follicular variant of papillary carcinoma keeps the same nodule.
  for(const fv of [false,true]){
    NEW(add('Thyroid',sh,2.6,ftcPrimary,{path:fv?'fvptc':'ftc',fv,lobe,tcl:ftcPrepare,pitch:50}));
    ORG.splice(ORG.indexOf(lobe),0,ORG.pop())
  }
  NEW(add('Ilium',SP([[-128.8,856.1],[-127.86,853.52],[-125.32,852.5],[-122.8,853.33],
    [-120.4,855.76],[-119.08,858.65],[-119.4,862.3],[-121.6,863.6],[-124.12,863.02],
    [-126.67,861.52],[-128.84,858.57]],1.55,false,0.19),0.4,ftcBone,{path:'ftc',pitch:68,red:0.85}));
  NEW(add('Femoral neck',SP([[108.47,919.15],[111.2,915.8],[115.18,915.24],[119.38,917.87],
    [122.02,920.03],[124.81,924.44],[124.63,929.23],[121.29,932.65],[117,932.34],
    [114.5,930.7],[110.4,929.24],[108.57,925.53],[107.48,922.34]],1.55,false,0.22),
    0.4,ftcBone,{path:'ftc',pitch:43,red:0.3}))
}

function ftcPrepare(o){
  if(o.tip)return;
  retainFields(o,'tip','cover','gland','plug');
  // A narrow stem traverses the capsule, then flares into the gland.
  const tongue=crSpline([[28.15,269.37],[28.92,269.51],[29.52,269.46],[29.9,269.04],
    [30.59,268.99],[31.14,269.51],[31.14,270.05],[31.31,270.5],[30.93,271.09],
    [30.23,271.22],[29.75,270.98],[29.45,270.53],[28.86,270.42],[28.19,270.7]],true,0.12);
  o.tip=mkShape(tongue,0.87,0.046);
  // The ordinary gland fits whole follicles to the outside of each
  // shape using the same rule as at an adjoining parathyroid.
  // Round the two corners where the outer surface reflects onto the
  // tongue. Use this field also for the distance of normal follicles.
  const rim=o.cover=mkShape(tongue,0.87,0.046);
  for(let j=0;j<rim.ny;j++)for(let i=0;i<rim.nx;i++){
    const k=i+j*rim.nx,x=rim.x0+i*rim.h,y=rim.y0+j*rim.h;
    rim.d[k]=sMin(rim.d[k],sdf(o.sh,x,y),0.35)
  }
  o.gland={sh:o.lobe.sh,pt:o.lobe.pt.concat([o.sh,rim])};
  // A second tongue enters a capsular vein on the opposite side.
  if(!o.fv)o.plug=mkShape(crSpline([[15.85,269.963],[15.55,270.008],[15.405,269.971],
    [15.32,269.872],[15.188,269.888],[15.082,270.023],[15.093,270.198],[15.17,270.279],
    [15.316,270.291],[15.419,270.222],[15.584,270.219],[15.84,270.315]],true,0.019),0.33,0.008,true)
}
const FTC='Follicular thyroid carcinoma',FTCM='Metastatic follicular thyroid carcinoma';
function ftcRim(x,y){
  return 356+202*vnoise(x/1690,y/1590,3141)+86*vnoise(x/472,y/455,3142)+
    396*bump(y,270100,2100)*bump(x,15250,2390)
}
function ftcDepth(x,y,o,d){
  let dep=-1000*d-ftcRim(x,y);
  if(x>27800&&abs(y-270000)<1800)dep=sMax(dep,-1000*sdf(o.tip,x/1000,y/1000),210);
  if(o.plug&&x<16200&&abs(y-270100)<850)dep=sMax(dep,-1000*sdf(o.plug,x/1000,y/1000),65);
  return dep
}

function ftcVein(x,y){
  const dy=(y-270100)*0.534;
  return 263-hyp(x-15240-0.056*dy,dy)+10*sin(dy/71)+5*sin(dy/34)
}
// The wall in layer coordinates, s along the lining and t outwards from it.
// Muscle cells lie singly and in loose bundles parted by collagen, so that
// no row of nuclei keeps an even spacing. The outer edge is ragged and its
// thickness varies. Each nucleus is drawn or left out by its own center.
let fvNx=0,fvNy=0;   // outward normal of the vein at the last depth
function ftcVeinDepth(x,y,wall){
  const q=(y-270100)*0.534,a=x-15240-0.056*q,r=hyp(a,q),
    gx=a/r,gy=0.534*((q-0.056*a)/r-0.141*cos(q/71)-0.147*cos(q/34)),g=hyp(gx,gy);
  fvNx=gx/g;fvNy=gy/g;return (1.2-wall)/g
}
function ftcVeinOuter(x,y){return 29+20*vnoise(x/187,y/187,3143)+9*vnoise(x/46,y/46,3144)}
function ftcVeinWall(x,y,px,o,wall,dep,gap,name){
  const t=ftcVeinDepth(x,y,wall),nx=fvNx,ny=fvNy,outer=ftcVeinOuter(x,y);
  if(t>outer+24)return false;
  const q=(y-270100)*0.534,f=atan2(q,x-15240-0.056*q),half=1213.4,
    s=386.23*f+56.58*sin(2*f)-2.12*sin(4*f),w=det(px,1.5,5),fine=det(px,3,14);
  gLab=name+' · capsular vein wall';
  if(t<2.4){
    // Flat endothelial nuclei at uneven intervals.
    const k=floor(s/29),u=s-(k+0.5+0.62*(h2(k,1,3143)-0.5))*29,z=h2(k,2,3143);
    oE=0.55;oH=0.05+mix(0.13,z<0.8&&abs(s-u)<half-9?nucl(u,t-1.25,4.3+3*z,0.86+0.35*h2(k,3,3143),1,0,px,1.85,0.2):0,w);
    return
  }
  // The collagen of the capsule closes in around the outer muscle bundles.
  const muscle=sstep(outer+6,outer-6,t);
  let E=0,H=0,h=0;
  if(muscle<1){
    fibroD(x,y,px,0.59+0.24*vnoise(x/163,y/212,3150),o.sh,-1000*gap);
    if(oH>FIBH&&px<5){
      const X=x-vDx,Y=y-vDy;
      if(ftcVeinDepth(X,Y,ftcVein(X,Y))<ftcVeinOuter(X,Y)+10)oH=FIBH
    }
    E=oE;H=oH;oE=oH=0
  }
  if(muscle>0){
    // Join the two ends of the texture where the layer meets itself.
    const lap=sstep(half-130,half,s),grain=(a,b,sd)=>{
      const n=vnoise(s/a,t/b,sd);
      return lap?mix(n,vnoise((s-2*half)/a,t/b,sd),lap):n};
    const bundle=fine?sstep(0.31,0.55,0.66*grain(88,12,3143)+0.34*grain(33,5.6,3144)):0.62;
    let e=mix(0.58,0.93,mix(0.62,bundle,fine));
    if(fine){
      e+=0.3*fine*(grain(57,4.3,3145)-0.5);
      e*=1-0.6*fine*(1-bundle)*sstep(0.78,0.9,grain(47,2.6,3146))
    }
    if(w){
      voro(s/5.6,t,8.4,0.93,3147);
      const i=vI,j=vJ,ds=vDx*5.6,dt=vDy,z=h2(i,j,3148),fit=cellInr(i,j,8.4,0.93,3147)-0.15,
        long=mn(5.6*fit,4.6+6.3*z),wide=mn(fit,0.94+0.75*h2(i,j,3149)),v=t-dt,X=x+ds*ny-dt*nx,Y=y-ds*nx-dt*ny;
      if(wide>0.7&&h2(i,j,3150)<0.83&&v>3.6+wide&&v<ftcVeinOuter(X,Y)-1&&abs(s-ds)<half-long&&
        (dep< -24||ftcDepth(X,Y,o,sdf(o.sh,X/1000,Y/1000))< -long-1)){
        // Lean and bend each cell a little.
        const lean=0.34*(h2(i,j,3151)-0.5);
        h=nucl(ds,dt+(h2(i,j,3152)-0.5)*0.019*ds*ds,long,wide,cos(lean),sin(lean),px,1.35+0.65*z,0.3)
      }
    }
    E=mix(E,e,muscle);H=mix(H,0.044+0.032*bundle,muscle)+mix(0.07*muscle,h,w)
  }
  oE=E;oH=H
}
function ftcLumen(x,y,px,o,wall,dep,name){
  // The exposed edge of the attached plug has a thin endothelial cap.
  // Fibrin collects at the lower pole and traps red cells.
  const fibrin=bump(y,270320,158)*bump(x,15200,291)*
    (47+21*vnoise(x/24,y/24,3145)+9*vnoise(x/7,y/7,3146));
  if(o.plug&&dep> -3.2){
    const s=sarc(o.plug,x/1000,y/1000)*1000,k=floor(s/24),u=s-k*24-8-8*h2(k,0,3147);
    oH=0.042+mix(0.16,nucl(u,dep+1.65,4.83,1.15,1,0,px,1.94,0.28),det(px,1.5,5));
    oE=0.49;gLab=FTC+' · endothelium over tumor thrombus';return
  }
  let red=0;
  const detail=det(px,1.25,5),trapped=o.plug&&dep+3.2+fibrin>0;
  if(detail){
    voro(0.8*x+0.6*y,0.8*y-0.6*x,6.9,0.56,3148);
    const dx=0.8*vDx-0.6*vDy,dy=0.6*vDx+0.8*vDy,u=x-dx,v=y-dy,
      h=hi(vI,vJ,3149),a=mn(3.49,cellInr(vI,vJ,6.9,0.56,3148));
    if((h&255)<210&&ftcVein(u,v)>a+1.9&&(!o.plug||sdf(o.plug,u/1000,v/1000)*1000>a+3.7))
      red=redFree(dx,dy,px,a,h)
  }
  if(trapped){
    oE=1.02+(detail?0.41*detail*speck(x/6,y/1.9):0);oH=0.049;
    oR=mix(0.15,red,detail);oE*=1-0.49*red*detail;
    gLab=FTC+' · fibrin'
  }else{
    oE=0.09;oR=mix(0.36,red*2.38,detail)-0.22*detail*(1-detail);
    gLab=name+' · capsular vein lumen'
  }
}

function ftcPrimary(x,y,px,d,o){
  const near=x>27800&&abs(y-270000)<1800,tip=near?sdf(o.cover,x/1000,y/1000):1,
    gap=mn(d,tip);
  if(gap>=0.07){
    if(gap>=0.5)return false;
    return thyroid(x,y,px,sdf(o.gland.sh,x/1000,y/1000),o.gland)
  }
  const dep=ftcDepth(x,y,o,d),vein=x<16200&&abs(y-270100)<850,name=o.fv?FVP:FTC;
  if(dep<=0){
    if(vein){
      const wall=ftcVein(x,y);
      if(wall>=1.2)return ftcLumen(x,y,px,o,wall,dep,name);
      if(wall> -80&&ftcVeinWall(x,y,px,o,wall,dep,gap,name)!==false)return
    }
    const sheath=tip<d?o.cover:o.sh;
    fibroD(x,y,px,0.59+0.24*vnoise(x/163,y/212,3150),sheath,-1000*gap);
    gLab=name+(tip<d?' · compressed stroma':' · fibrous capsule');
    return
  }
  const label=near&&d> -0.39?name+' · capsular invasion':
    o.plug&&vein&&x<15550?name+' · tumor thrombus':name;
  if(o.fv)fvpFollicles(x,y,px,o,label,dep);
  else ftcFollicles(x,y,px,o,label,dep)
}

// Both deposits are contained in cancellous bone. Use the original
// trabecular field, including the loss of bone towards the femoral
// shaft. Taper the plates over the first millimetre of replacement.
function ftcPlate(y,o,z){
  return 0.07*(o.red===0.3?1-0.92*sstep(914000,992000,y):1)*sstep(950,115,z)
}
function ftcFront(x,y,d){
  return -1000*d+314*(vnoise(x/645,y/649,3151)-0.5)+118*(vnoise(x/202,y/194,3152)-0.5)
}
// A marrow precursor may straddle two adipocyte sites. As at the
// edge of the giant cell tumor, test its own center near the join.
function marrowCordSide(x,y,o,keep,front,byPatch){
  if(mwRed!==o.red)mwSet(o.red);
  // In carcinoma the entire patch changes. Paratrabecular lymphoma
  // can surround a residual adipocyte, so use the precursor itself.
  if(mwEdge!==front||mwEdgeHost!==o){mwEdge=front;mwEdgeHost=o;mwByPatch=byPatch;mwGone.fill(0)}
  const a=floor(x/MWS),b=floor(y/MWS);
  let best=5.7*5.7;
  for(let i=a-1;i<=a+1;i++)for(let j=b-1;j<=b+1;j++){
    const h=hi(i,j,46),u=(i+(h&65535)/65536)*MWS,v=(j+(h>>>16)/65536)*MWS,
      dx=x-u,dy=y-v,dd=dx*dx+dy*dy;
    if(dd>=37.3)continue;
    const k=(i&127)|((j&7)<<7),r=mwSize(i,j,u,v,k,MWS);
    if(!r||fatRoom(u,v)<4.1)continue;
    const lost=mwLost(k,u,v);
    if(dd<best){best=dd;keep=lost}
    if(lost)continue;
    // One that stays is seen whole. In a sinusoid that is a red cell or the slender nucleus of its wall.
    const s=o.red>0.3?mwSD[k]:9,along=dx*mwSX[k]+dy*mwSY[k],across=dx*mwSY[k]-dy*mwSX[k];
    if(s>=2.4?dd<(1.08*r+2.3)**2:s< -2.5?dd<(mn(3.45,r)+0.3)**2:hyp(along/(r+0.3),across/1.6)<1)return false
  }
  return keep
}
function ftcBoneRoom(x,y,o,z){
  if(z>1100)return z;
  const a=ftcPlate(y,o,z),n=trabN(x,y);
  if(n<a)return z<=115?-1:-2;
  let room=z;
  if(z<155){
    // Give each entire marrow adipocyte and its rim to one side.
    const mk=mkSide(x,y,o,ftcFront);
    voroB(x,y,78,0.9,36);
    const u=x-vDx,v=y-vDy,b=vB,keep=mk?mk<0:ftcFront(u,v,sdf(o.sh,u/1000,v/1000))>0;
    if(!(b<6&&!mk?marrowCordSide(x,y,o,keep,ftcFront,true):keep))return -1;
    room=mx(b,z-91)
  }
  return mn(room,n>0.21||!a?1e3:mx(0,trabD(x,y,a,n)))
}
function ftcBone(x,y,px,d,o){
  mwClose(ftcFront,o,30);
  const z=d< -1.18?1500:ftcFront(x,y,d),
    room=ftcBoneRoom(x,y,o,z);
  if(room===-1)return obLeave(trabN(x,y),px);
  if(room===-2){
    ocNear=0;gLab='Trabecular bone';trabMatrix(x,y,px,trabN(x,y),ftcPlate(y,o,z));return
  }
  ftcFollicles(x,y,px,o,FTCM,room)
}

// A follicle owns a rounded patch. Fit an entire follicle on the
// tumor side of the capsule, vein, marrow front or last bone plate.
// Coordinates u,v are in a rotated orthonormal frame.
const FTCSEED=3154,FTCSLOT=332;
let ftcCache=null;
// Irregular groups of distended follicles. Small foci of fresh
// hemorrhage interrupt some lobules, especially in the metastases.
// Leave the two sites of invasion microfollicular.
function ftcZone(x,y,o){
  const z=0.69*vnoise(x/1427,y/1487,3168)+0.31*vnoise(x/512,y/474,3169);
  return o.red?z:mix(0.45,z,sstep(16500,18600,x)*sstep(28000,26400,x))
}
function ftcLimit(u,v,o,wide){
  const x=0.8*u-0.6*v,y=0.6*u+0.8*v,d=sdf(o.sh,x/1000,y/1000);
  const z0=ftcZone(x,y,o),a=o.fv?(wide?z0-0.637:0.637-z0):wide?z0-0.637:mn(0.637-z0,z0-(o.red?0.188:0.122)),
    band=a*965;
  if(!o.red)return mn(band,ftcDepth(x,y,o,d)*0.86);
  const z=ftcFront(x,y,d);
  if(z>1150)return band;
  if(z<85)return -1;
  // The local normal alone overestimates the space for a distended
  // follicle near a bend in a plate. Include the change in slope over
  // the radius and the taper of the plate towards the tumor.
  const gap=trabN(x,y)-ftcPlate(y,o,z);
  if(gap<0)return -1;
  const slope=hyp(trabA(x+3,y)-trabA(x-3,y),trabA(x,y+3)-trabA(x,y-3))/6+0.00024,
    radius=2*gap/(slope+sqrt(slope*slope+0.000055*gap));
  return mn(band,mn(radius-3,z-80))
}

// Keep nuclear axes in the section plane. Pick equally spaced sites
// along the curved basal row, then test each nucleus at its own center
// against the same two nearest borders as unitBorder.
function ftcFit(p,m,i,j,pitch,limit,wall){
  const k=(FTCSEED&15)*80,id=hi(i,j,3155);
  let cx=0,cy=0,area=0;
  for(let z=0;z<8;z++){
    const a=z*PI/4,c=cos(a),s=sin(a),r=mn(limit,contourRay(k,c,s,0,0));
    cx+=c*r*r*r;cy+=s*r*r*r;area+=r*r
  }
  cx*=0.595/area;cy*=0.595/area;
  const rad=mn(limit-hyp(cx,cy),pitch*0.545),n=mn(46,mx(4,Math.round(TAU*(rad-8)/(pitch>75?9.12:7.87)))),
    shift=h2(i,j,3157);
  let end=m+6;
  for(let z=0;z<n;z++){
    const a=TAU*(z+shift+0.18*(h2(z,id,3158)-0.5))/n,c=cos(a),s=sin(a),
      aim=2.6+mn(6.2,wall*0.47)+1.65*(h2(z,id,3159)-0.5);
    let r=mn(limit-hyp(cx,cy),contourRay(k,c,s,cx,cy))-aim;
    if(r<0)continue;
    let acceptable=false;
    for(let step=0;step<2;step++){
      const u=cx+r*c,v=cy+r*s;
      let b=1e9,b2=1e9;
      for(let h=k+6;h<k+78;h+=3){
        const q=sides[h+2]-u*sides[h]-v*sides[h+1];
        if(q<b){b2=b;b=q}else if(q<b2)b2=q
      }
      const w=mx(0,0.36*pitch+b-b2),d=sMin(b-w*w/(1.44*pitch),limit-hyp(u,v),6);
      if(d>6.55&&d<wall-1.42){acceptable=true;break}
      r+=d-aim
    }
    if(!acceptable)continue;
    const x=cx+r*c,y=cy+r*s;
    let clear=true;
    for(let h=m+6;h<end;h+=7)if(hyp(x-p[h],y-p[h+1])<6.28)clear=false;
    if(!clear)continue;
    const turn=a+1.4*(h2(z,id,3160)-0.5),q=h2(z,id,3161);
    p[end++]=x;p[end++]=y;p[end++]=cos(turn);p[end++]=sin(turn);
    p[end++]=3.37+0.52*q;p[end++]=2.86+0.61*h2(z,id,3162);p[end++]=2.21-0.42*q
  }
  p[m+5]=end
}

// Narrow capillaries share a common tangent on either side of the
// interfollicular space. Leave the point where three branches meet open.
function ftcStroma(x,y,px,b,t,branch,detail){
  const z=floor(t/8.91),id=hi(z,0,3163),open=sstep(5,1.2,branch),clear=sstep(3,2,b);
  let red=0;
  if(detail&&open&&b<3&&(id&255)<139)
    red=redCut(t-8.91*(z+0.5),b,px,3.18,id,0.74);
  const n=floor(t/37),a=t-37*(n+0.5);
  oH=0.045+mix(0.069,open*nucl(a,b-1.86,3.85,0.67,1,0,px,1.88,0.26),detail)*(1-clear*0.6);
  oE=mix(0.46,0.106,open*clear)+0.14*detail*speck(x/4,y/6);
  oR=mix(0.34*clear,1.92*red,detail)*open
}
function ftcFollicles(x,y,px,o,label,room){
  const zone=ftcZone(x,y,o),wide=zone>0.637;
  if(zone<(o.red?0.188:0.122)){
    blood(x,y,px);gLab=label+' · hemorrhage';return
  }
  // Flat H, E and Y fitted to the light transmitted at 0.35 um/px
  // across the whole of each pattern, including its stromal spaces.
  const pitch=o.pitch*(wide?2:1),fine=detL(px,1.35,6),edge=detL(px,pitch*0.085,pitch*0.79),
    field=vnoise(x/772,y/611,3164),large=o.pitch===68,small=o.pitch===43,
    group=sstep(0.605,0.674,zone),
    grain=px>8&&px<200?lowGrain(x,y)*sstep(8,22,px)*sstep(200,43,px):0,
    H=mix(large?0.206:small?0.264:0.247,large?0.078:small?0.126:0.11,group)+0.044*(field-0.5)+0.084*grain,
    E=mix(large?0.431:small?0.392:0.403,0.472,group)+0.069*(field-0.5)+0.061*grain,
    Y=mix(large?0.024:small?0.04:0.033,large?0.009:small?0.016:0.013,group);
  gLab=wide?label+' · larger follicles':label;
  if(!edge){oH=H;oE=E;oY=Y;return}
  const u=0.8*x+0.6*y+2.3*sin(y/23+x/42),v=0.8*y-0.6*x+2.3*sin(x/21-y/43);
  unitBorder(u,v,pitch,0.78,FTCSEED,0.36*pitch,1);
  const i=vI,j=vJ,dx=vDx,dy=vDy,r=vF,border=vB,b=vBS,t=abs(u*vNy-v*vNx),
    m=((i+j*23)&63)*FTCSLOT,k=(FTCSEED&15)*80;
  // Each pitch identifies one site and pattern. All six use the same
  // jitter but separate lattices. A cache hit is independent of zoom.
  if(!ftcCache)ftcCache=new Float64Array(64*FTCSLOT);
  const p=ftcCache;
  if(p[m]!==i||p[m+1]!==j||p[m+2]!==pitch){
    const w=h2(i,j,3156);
    p[m]=i;p[m+1]=j;p[m+2]=pitch;
    p[m+3]=ftcLimit(sides[k+78],sides[k+79],o,wide);
    p[m+4]=wide?9.42+1.73*w:10.51+3.33*w+4.12*w*w;
    p[m+5]=0
  }
  const limit=p[m+3],wall=p[m+4],d=sMin(b,limit-r,6)-2.55;
  if(d<0||limit<13){
    if(room>9&&border<3.2&&limit>r+3){
      ftcStroma(x,y,px,border,t,border-b,fine);
      gLab=label+' · capillary'
    }else{
      fibro(x,y,px,0.49,3165);gLab=label+' · stroma'
    }
  }else if(d<wall){
    let stain=0;
    if(fine){
      if(!p[m+5])ftcFit(p,m,i,j,pitch,limit,wall);
      for(let z=m+6;z<p[m+5];z+=7){
        const a=dx-p[z],c=dy-p[z+1];
        if(a*a+c*c<36)stain=mx(stain,nucl(a,c,p[z+4],p[z+5],p[z+2],p[z+3],px,p[z+6],0.43))
      }
    }
    const texture=fine?speck(x/1.85,y/1.98):0;
    oE=0.416+0.09*field+0.1*fine*texture+0.11*line(wall-d,0.65,px)-0.15*fine*mn(1,stain);
    oH=0.153+mix(wide?0.339:0.265,stain*(1-0.128*sstep(0.39,1.58,px)),fine)-0.11*fine*(1-fine);
    gLab=label+' · follicular cells'
  }else{
    // Resorption is scant. A narrow cleft separates some pink
    // droplets from the apical border of the surrounding cells.
    const density=h2(i,j,3166),gap=h2(i,j,3167),lumen=d-wall,
      fill=aa(lumen-(gap>0.58?0.76+2.54*density:0),px);
    oE=(0.42+0.47*density+0.09*field)*fill;
    oH=0.038*fill;gLab=label+' · colloid'
  }
  oH=mix(H,oH,edge);oE=mix(E,oE*(1-0.087*sstep(0.7,5,px)),edge);oR*=edge;
  oY=Y*(1-edge)+0.012*edge*(1-fine)
}
