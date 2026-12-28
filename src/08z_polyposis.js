// Follow both walls of the ascending, descending and sigmoid colon.
// Distances are in mm along the original lumen. Leave room for the
// ileocaecal valve, flexures and the two larger descending adenomas.
function fapRows(o){
  // Short gaps also avoid the sharpest turns of the semilunar folds.
  const asc=o.name==='Ascending colon',desc=o.name==='Descending colon',
    spans=asc?[[8,42],[45.8,69],[73.15,126],[173,179],[184,194],[199.05,224],[230.9,240]]:
    desc?[[8,28.9],[30.97,40.3],[44.93,51],[59,69],[71.14,116],[165,208],[217,272]]:
    [[9,52],[180,188],[211,228]];
  // A few larger round heads on short necks need more space. Use
  // selected crypt indices on straight stretches of the wall.
  const heads=asc?[440,1097,1169]:desc?[397,1010,1319,2432]:[241,2364];
  const rows=[];
  // Each lesion is measured in whole native crypts and fitted with an
  // integral number of tube pairs. Vary the interval, width and profile.
  for(const [a,b] of spans){
    let k=Math.round(a*1000/78);
    while(k*78<b*1000){
      const h=hi(k,o.seed,3900),p=1+floor(11*h2(h,1,3901)**1.38),
        n=Math.round(p*356/78),width=n*78;
      if((k+n)*78>b*1000)break;
      const r={start:k*78,width,half:p*178,flip:h&1?1:-1,
        neck:heads.includes(k)?176+width*0.072:0,
        rise:mn(1060,width*(0.20+0.34*h2(h,1,3902)))*(0.72+0.28*h2(h,2,3902)),
        top:0.13+0.29*h2(h,3,3902),phase:TAU*h2(h,4,3902)};
      for(let j=k-1;j<=k+n;j++)rows[j]=r;
      k+=n+4+floor(29*h2(h,5,3902)**1.65)
    }
  }
  return rows
}
function fapPolyps(x,y,px,g,t,o){
  if(g>478||g< -2670)return false;
  const rows=o.fap||(o.fap=fapRows(o)),r=rows[floor(t/78)];
  if(!r)return false;
  const u=t-r.start,v=u-r.width*0.5,edge=r.width*0.5-abs(v);
  if(edge<0){
    if(edge< -42||g<0||px>=26)return false;
    // End the last normal columnar cell at a cell boundary too.
    const a=v<0?r.start:r.start+r.width,b=6.6*Math.round(a/6.6);
    mucColon(t+(b-a)*sstep(-42,0,edge),g,px,x,y,520,b);
    const w=det(px,9.1,26);
    const cat=stainMode==='beta-catenin';
    oH=mix(cat?0.12:0.155,oH,w);oE=mix(0.33,oE,w);
    if(cat)oMarker=mix(0.128,oMarker,w);
    return true
  }
  if(r.neck)return fapHead(x,y,px,t,g,r);
  const z=r.flip*(2*u/r.width-1),h=fapRise(z,r);
  if(g+h<0)return false;
  const core=fapCore(v,r);
  if(g>478-core){
    fapProfiles(x,y,px,t,g,r);
    return true
  }
  // Let the glands fan out over the shoulders. Change the count of the
  // longitudinal rows smoothly where tangential profiles rise below them.
  const side=z<0?-1:1,k=0.22*sstep(100,-780,g),near=g+h<230&&px<16,dq=0.008*r.half*(1-k+3*k*z*z),a=near?fapRise(z+0.004,r):0,b=near?fapRise(z-0.004,r):0,
    dv=0.002*r.width*r.flip;
  adenomaGlands(x,y,px,g+h,z*r.half*(1-k*(1-z*z)),478+h-core,sstep(0,243,edge),side*r.half,undefined,0,
    (a-b)/dq,near?(a-b-fapCore(v+dv,r)+fapCore(v-dv,r))/dq:0,near?4*(a-2*h+b)/(dq*dq):0);
  return true
}
function fapRise(z,r){
  return r.rise*sstep(1,r.top,abs(z))*(1+0.088*sin(r.phase+z*6)+0.067*sin(z*12-r.phase))
}
// A layer of obliquely cut tubules deep in the larger polyps. Its
// thickness tapers to zero a short distance before the shoulders.
function fapCore(v,r){
  const a=v/(r.width*0.388),k=mx(0,1-a*a);
  return 0.77*r.rise*k*k*sstep(360,808,r.rise)
}
function fapProfiles(x,y,px,t,g,r){
  const v=g+12*cos(t/121),u=t*0.8+17*sin(v/148);
  unitBorder(u,v,116,0.56,2075,38,1);
  if(fapProfileFits(u,v,r))adenomaOblique(x,y,px,u,v,r);
  else adenomaLamina(x,y,px,u,v,0,0,r)
}
// Run immediately after unitBorder. Undo both displacements at the
// centre of the gland before checking clearance for its outer rim.
function fapProfileFits(u,v,r){
  const ct=(u-vDx-17*sin((v-vDy)/148))/0.8,cd=v-vDy-12*cos(ct/121),
    offset=abs(ct-r.start-r.width/2),margin=fapCore(offset+96,r);
  return cd<400&&(r.neck?fapWall(ct,cd,r)>114:cd>478-margin+77)
}
// The intervening lamina propria runs through any empty sites. Each
// nucleus checks the nearest gland and both borders at its own centre.
function fapLaminaSpace(u,v,r){
  if(fapProfileFits(u,v,r))return mx(5.6-vBS,vF-62);
  const t=(u-17*sin(v/148))/0.8,g=v-12*cos(t/121);
  return mn(478-g,r.neck?fapWall(t,g,r):g-478+fapCore(t-r.start-r.width/2,r))*0.58
}

// The larger polyps have an irregular cap and a short neck. Count
// distance along the cap and turn around a fillet onto the adjacent
// mucosa. The endpoints fall between both crypts and cell rows.
let fapD=0,fapLength=0,fapArc=0;
function fapWall(t,g,r){
  const w=r.width/2,u=r.flip*(t-r.start-w),b=w*0.25,R=w-b,
    v=-g-b-r.neck,side=u<0?-1:1;
  let arc,d,length=478;
  if(v>0){
    const a=atan2(u,v),k=sstep(1.56,0.98,abs(a));
    d=R-hyp(u,v)+k*R*(0.058*sin(6*a+r.phase)+0.038*sin(11*a-r.phase));
    arc=(R-205)*a;
    length+=k*(94+96*sin(4*a-r.phase))
  }else if(g< -b){
    d=R-abs(u);arc=side*((R-205)*PI/2-v)
  }else{
    const a=w-abs(u);
    d=hyp(a,b+g)-b;
    arc=side*((R-205)*PI/2+r.neck+(b+205)*atan2(g+b,a))
  }
  fapD=d;fapLength=length;fapArc=arc;
  return d-length
}
function fapHead(x,y,px,t,g,r){
  const core=fapWall(t,g,r);
  if(fapD<0)return false;
  if(core>0){fapProfiles(x,y,px,t,g,r);return true}
  const total=r.width*PI/4+r.neck,end=178*Math.round(total/178),
    arc=fapArc*end/total;
  adenomaGlands(x,y,px,fapD,arc,fapLength,sstep(0,270,end-abs(arc)),arc<0?-end:end);
  return true
}
