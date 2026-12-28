// Two intestinal-type adenomas on the lateral wall of D2. Count entire
// rows of villi from the native lining. The valleys between the broader
// dysplastic fronds continue down into open tubular glands.
const DUOA='Duodenal adenoma · ';
function duoRise(q,a){
  return sstep(0,a*0.77,a-abs(q))*
    (a===930?544+36*sin(q/125):1020+48*sin(q/214)+23*cos(q/116))
}
// Each half of a gland has one fixed integer count of cells. Estimate
// its length on the axis, then spread those cells over the actual wall.
// Recounting on each offset curve shears nuclei wherever the slope of
// the polyp changes the rounded count. Join rows between whole cells.
function duoWall(s,g,d,c,a,px){
  const gland=d>=-30,j=gland?Math.round(s/93):2*Math.round(s/186),
    q=93*j-c,border=abs(q)===a,w=h2(j,0,4013),
    b=s-93*j-(border?(h2(j*1.5,1,135)-0.5)*7:0),r=border?4.2:8.1+3.7*w;
  let dl,arc,n,L,seed;
  if(gland){
    const lo=j&1?66+58*w:-30,end=border?225.8:164+36*w,u=g-end;
    dl=hyp(b,d<lo?d-lo:mx(0,u))-r;
    if(!px||dl<0||dl>=26)return dl;
    // One quarter turn at the base, another only at a blind upper end.
    const base=end-lo+PI*(j&1?22:11);
    L=base+d-g;n=Math.round((base+duoRise(q,a))/adenomaPitch);
    arc=u>0?atan2(b,u)*22:d<lo?(b>0?L:-L)-atan2(b,lo-d)*22:
      (b>0?1:-1)*(PI*11-u);
    seed=j
  }else{
    const i=floor(s/186),v=s-(i+0.5)*186,z=h2(i,0,4012),
      h=a===930?176+195*z:326+235*z,R=73+5.2*sin(g/53+i),cap=R-h;
    dl=mix(R-hyp(v,mn(0,d-cap)),abs(b)-r,sstep(-105,-30,d));
    if(!px||dl<0||dl>=26)return dl;
    L=PI*29-30-cap;n=Math.round((PI*29-30+h-73)/adenomaPitch);
    arc=d>cap?(v>0?1:-1)*(d-cap+PI*29):atan2(v,cap-d)*58;
    seed=i
  }
  gLab=DUOA+(gland?'dysplastic tubule':'dysplastic frond');
  adenomaCells(adenomaPitch*n*arc/L,dl,px,seed,0,-n,n);
  return dl
}
function duoTubules(x,y,px,g,t,along){
  const upper=t<103500,c=upper?100440:106950,u=t-c,
    a=upper?930:1860,edge=a-abs(u);
  if(edge<0||g>=262)return false;
  // End each shoulder inside the lumen of an existing crypt. Its native
  // half keeps the adjoining villus and all its cells in place.
  // Gradually leave the fold's converging normals. Continuing to project
  // along them at this height would pinch the tips in the valley.
  t=mix(t,along,sstep(0,a*0.76,edge));
  const s=t+sstep(0,264,edge)*(12*sin(g/88+t/220)+14*(vnoise(t/195,g/137,4011)-0.5)+8*sin(g/61-t/193)),
    d=g+duoRise(s-c,a);
  if(d< -610){gLab='Lumen';return true}
  const k=detL(px,9,44),cover=sstep(-515,-53,d);
  if(k){
    const dl=duoWall(s,g,d,c,a,px);
    if(dl<0)gLab=d<0?'Lumen':DUOA+'gland lumen';
    else if(dl>=26){
      gLab=DUOA+'lamina propria';
      const fine=det(px,1,5);
      let n=0;
      if(fine){
        voro(s,g,10.3,0.45,4014);
        if(vF<3+px&&h2(vI,vJ,4015)<0.68){
          // Accept the whole stromal nucleus at its center or omit it.
          const t=s-vDx,l=g-vDy;
          if(l<259&&abs(t-c)<a-3&&duoWall(t,l,l+duoRise(t-c,a),c,a,0)>31)
            n=nucl(vDx,vDy,2.56,2.16,1,0,px,2.04,0.23)
        }
      }
      oE+=0.33+0.12*secDetail*speck(x*0.16,y*0.3);oH+=0.023+mix(0.078,n,fine)
    }
  }
  if(k<1){
    if(k<0.5)gLab=cover?DUOA+'low-grade dysplasia':'Lumen';
    const cat=stainMode==='beta-catenin';
    oH=mix((upper?0.28:0.33)*(cat?0.88:1)*cover,oH,k);oE=mix((upper?0.21:0.25)*cover,oE,k);
    if(cat)oMarker=mix((upper?0.18:0.214)*cover,oMarker,k);
    oY=mix(0.052*cover,oY,k)
  }
  return true
}
