// Synchronous, localized clear cell tumors and simple cysts. Keep the
// fine distance and arc grids for the walls off the normal slide.
function vhlKidneys(right,left){
  function focus(kid,x,y,a,b,t,solid){
    const p=ellP(x,y,a,b,t);
    if(solid)for(let i=0;i<p.length;i+=2){
      const u=TAU*i/p.length,v=1+0.082*sin(3*u+x)+0.044*sin(5*u+y)+0.027*cos(8*u);
      p[i]=x+(p[i]-x)*v;p[i+1]=y+(p[i+1]-y)*v
    }
    NEW(add('Kidney',mkShape(p,1.3,0.71),0.68,vhlRenalField,
      {path:'renal-vhl',kid,p,solid,tcl:vhlRenalPrepare}));
    ORG.splice(ORG.indexOf(kid),0,ORG.pop())
  }
  focus(right,-77.5,710.5,10.9,9.4,0.16,true);
  focus(right,-95.5,786,5.42,4.6,-0.43,true);
  focus(right,-96.6,725.7,3.5,4.2,0.21);
  focus(right,-100.6,747.1,4.35,5.1,-0.19);
  focus(right,-103.3,760.8,2.2,2.4,-0.41);
  focus(right,-79.2,799.8,2.2,2.6,0.3);
  focus(left,88.6,708.2,8.04,9.53,-0.43,true);
  focus(left,99.2,764,6.5,6.1,0.7,true);
  focus(left,63.2,707.2,3.6,4.33,0.31);
  focus(left,99.2,727,4.7,5.1,-0.34);
  focus(left,105,743,2.6,2.9,0.1);
  focus(left,89.5,786.5,4.47,4.15,0.36)
}
function vhlRenalPrepare(o){
  if(!o.tumour){
    retainFields(o,'tumour');
    o.tumour=o.solid?mkShape(o.p,1.6,0.18):mkShape(o.p,0.61,0.145,true)
  }
}
function vhlRenalField(x,y,px,d,o){
  const depth=-1000*sdf(o.tumour,x/1000,y/1000);
  if(depth< -175)return false;
  let D=depth;
  if(depth<175&&kjQ(o.kid,x,y)>180){
    D=renalContour(x,y,D,o);
    if(D<=0)return renalCortex(x,y,px,o.kid,60-D,false)
  }
  if(D<=0)return false;
  if(o.solid)return rccTumour(x,y,px,o,depth,D);
  // The luminal surface stays smooth beside bulges in the outer wall.
  const wall=141+45*vnoise(x/540,y/461,3951);
  if(depth<wall){
    fibroD(x,y,px,0.63,o.tumour,depth);
    gLab='Renal cyst · fibrous wall';return
  }
  const g=depth-wall;
  if(g<13){
    const L=o.tumour.L*1000,s=1000*sarc(o.tumour,x/1000,y/1000),n=Math.round(L/14),
      t=s*n/L,i=floor(t),z=h2(i,n,3952),u=(t-i-0.5-0.16*(z-0.5))*L/n,
      h=5+6*vnoise(x/152,y/178,3953)+1.3*z-0.03*u*u;
    if(g<h){
      const r=1.36+0.141*h,v=g-0.45*h;
      // Mean transmitted light across all eight linings. Ease the
      // nuclear stain as the chromatin resolves to solid profiles.
      const w=det(px,1,5),N=w?nucl(u,v,4.27-0.08*h,r,1,0,px,2.06,0.42):0;
      oH=mix(0.301,0.061+N*(0.8+0.2*det(px,0.4,1.7)),w);
      oE=mix(0.342,0.37-0.14*mn(1,N)+0.22*line(g-0.56,0.53,px),w);
      oY=0.018*(1-w);
      gLab='Renal cyst · epithelial lining';return
    }
  }
  oE=0.028;gLab='Renal cyst · lumen'
}
