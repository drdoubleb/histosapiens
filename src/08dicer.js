// Two multiseptated lesions. Each locule has its own smoothly rounded
// outline. Only the gross contours are registered on the normal slide.
function addPPB(){
  const sh=mkShape(crSpline([[-134.9,520.82],[-131.4,519.31],[-126.6,518],[-121.8,518.3],
    [-117.2,520.3],[-117,524],[-119.6,527.5],[-123.4,534],[-126,539],
    [-130,542],[-134.6,540.4],[-136.3,535.9],[-136.4,526]],true,0.4),1,0.15);
  NEW(add('Right lung',sh,0,dicerMass,{path:'ppb',tcl:dicerPrepare}))
}
function addCysticNephroma(kid){
  const tumour=mkShape(crSpline([[74.6,772],[78.6,767.3],[84.5,763.9],[91.1,764.3],
    [93.7,765.4],[98.3,766.9],[100.6,771.4],[99.9,775.8],[97,781.2],[94.1,784.2],
    [90.6,788.5],[83.2,789.7],[76.4,787.7],[74.8,784.2],[73.5,780.4]],true,0.4),1,0.16);
  NEW(add('Kidney',tumour,0.18,dicerMass,{path:'cystic-nephroma',kid,tumour,tcl:dicerPrepare}));
  ORG.splice(ORG.indexOf(kid),0,ORG.pop())
}
const DPPB='Pleuropulmonary blastoma · ',DCN='Cystic nephroma · ';
// A weighted partition in gently bent coordinates makes cysts of very
// different sizes share a narrow wall. Round the corners of the two
// opposing lumina separately. Trace each basement membrane once, so
// the same epithelial row follows it around a bend at every power.
function dicerPrepare(o,x,y,r){
  if(!o.cysts){o.cysts=dicerContours(o);o.nearby=[];retainFields(o,'cysts','nearby')}
  let k=0;
  const pad=r+0.24;
  for(const c of o.cysts)if(x+pad>=c.bx0&&x-pad<=c.bx1&&y+pad>=c.by0&&y-pad<=c.by1)o.nearby[k++]=c;
  o.nearby.length=k
}
function dicerContours(o){
  const points=o.kid?[
    [79,771,2.5],[83,768,2.1],[87,766,2.2],[91.6,767,2.3],[96.1,767.9,1.9],
    [76.4,774,1.9],[81.8,773.8,2.4],[86.6,772.2,3.9],[93.9,772,3.4],[98.4,773,1.2],
    [76.5,779,3.1],[81.3,777.5,1.1],[84.7,778,2.1],[89.5,777.9,2.2],[95,777.7,2.3],
    [78.3,784.1,2.2],[82,781.5,1.3],[87.8,782.7,3.5],[92.7,782,1.3],
    [81.8,786.8,2.2],[86.6,787.4,1.8],[90,786.4,1.1]
  ]:[
    [-133,523,2.4],[-127.8,521.1,2.3],[-121.9,522.3,4.2],[-118.5,522.8,1.3],
    [-133.6,528.5,1.8],[-127.7,527.8,4.2],[-122,528.2,1.3],
    [-133.5,533.3,2.3],[-128.6,534.4,2.5],[-125.3,533.8,1.1],
    [-133,538.2,1.7],[-129.2,538.9,2.1]
  ];
  const bendX=(x,y)=>x+0.41*sin(y/1.48)+0.18*sin(x*0.7+y*1.43),
    bendY=(x,y)=>y+0.54*sin(x/1.42)+0.19*cos(y*0.87-x*1.25),
    sites=points.map(([x,y,r])=>[bendX(x,y),bendY(x,y),r]);
  return sites.map(([u,v,r],i)=>{
    const cuts=[];
    for(const [a,b,c] of sites){
      const x=a-u,y=b-v,t=hyp(x,y);
      if(t)cuts.push([x/t,y/t,0.5*(t+(r*r-c*c)/t)])
    }
    const [x,y]=points[i],width=(o.kid?0.055:0.094)+0.032*h2(i,1,8250);
    const field=(X,Y)=>{
      const a=bendX(X,Y)-u,b=bendY(X,Y)-v;
      let d=-sdf(o.sh,X,Y)-(o.kid?0.235:0.071);
      for(let j=0;j<cuts.length;j++){
        const c=cuts[j];d=sMin(d,c[2]-a*c[0]-b*c[1],0.92)
      }
      return width-d
    };
    const path=thin(traceF(field,x-10,y-10,x+10,y+10,0.068,true),0.0008);
    return mkShape(path,0.24,0.061,true)
  })
}
function dicerMass(x,y,px,d,o){
  const X=x/1000,Y=y/1000,renal=o.kid,depth=-d*1000;
  // Wrap the renal margin around whole glomeruli as in the other
  // cortical masses. The luminal face of the capsule stays smooth.
  if(renal&&depth<175&&kjQ(renal,x,y)>180){
    const D=renalContour(x,y,depth,o);
    if(D<=0)return renalCortex(x,y,px,renal,60-D,false)
  }else if(depth<=0)return false;
  let gap=240,sh;
  for(const c of o.nearby){
    if(X<c.bx0-0.24||Y<c.by0-0.24||X>c.bx1+0.24||Y>c.by1+0.24)continue;
    const t=1000*sdf(c,X,Y);
    if(t<gap){gap=t;sh=c}
    if(t<0)break
  }
  const name=renal?DCN:DPPB;
  if(gap< -18){
    gLab=name+'cyst lumen';oE=renal?0.036:0.009;return
  }
  if(gap<=0){
    dicerLining(x,y,px,-gap,sh,renal);return
  }
  if(renal&&depth<168){
    gLab=DCN+'fibrous capsule';fibroP(x,y,px,0.68,o.sh,depth);return
  }
  dicerSeptum(x,y,px,gap,sh,o)
}
// Flattened and low cuboidal cells in the kidney give way to stretches
// of hobnail cells. In lung, bland cuboidal respiratory epithelium with
// small foci of taller ciliated cells overlies the neoplastic stroma.
function dicerLining(x,y,px,gap,sh,renal){
  const name=renal?DCN:DPPB,L=sh.L*1000,n=Math.round(L/(renal?13.7:9.4)),
    s=1000*sarc(sh,x/1000,y/1000),q=s*n/L,i=floor(q),z=h2(i,n,8251),
    u=(q-i-0.5)*L/n,a=abs(u)*2*n/L,
    patch=vnoise(x/159,y/197,8252),t=sstep(0.34,0.73,patch),
    hob=renal&&z>0.72,cilia=!renal&&patch>0.59,
    base=renal?4.1+3.4*t:6.2+6*t,
    height=base+(1-a*a)*(hob?6.1+z:0.71+1.1*z);
  if(gap>height){
    if(cilia&&gap<height+3.7+0.36*sin(q*18.85)){
      gLab=DPPB+'cilia';oE=0.16+0.11*det(px,0.22,0.75)*sin(8.2*u+0.39*gap);return
    }
    gLab=name+'cyst lumen';oE=renal?0.036:0.009;return
  }
  gLab=renal?DCN+(hob?'hobnail cell':t<0.28?'flattened lining':'cuboidal lining'):DPPB+'respiratory lining';
  const w=det(px,0.94,5.5),r=renal?(hob?3.25:4.2-0.88*t):2.84,
    b=renal?(hob?3.02:1.56+1.14*t):2.62+0.78*t,
    v=gap-(hob?base+1.19:0.52*base+0.23),p=u+1.1*(z-0.5),
    N=w?nucl(p,v,r,b,1,0,px,1.97,0.41):0;
  oH=mix(renal?(hob?0.244:0.383-0.091*t):0.317,0.045+N*(1-0.17*sstep(0.25,1.81,px)),w)-0.099*w*(1-w);
  oE=mix(0.331,0.359+0.18*line(gap,0.72,px)+0.11*line(height-gap,0.5,px)+
    0.091*line(L/(2*n)-abs(u),0.41,px)-0.17*mn(1,N),w);
  oY=0.018*(1-w)
}
function dicerSeptum(x,y,px,gap,sh,o){
  const renal=o.kid,name=renal?DCN:DPPB;
  gLab=name+'fibrous septum';
  if(gap>25){
    voro(x,y,119,0.76,8254);
    const r=7.3+6.1*h2(vI,vJ,8255);
    if(vF<r&&h2(vI,vJ,8256)<0.52&&
       (!sh||sdf(sh,(x-vDx)/1000,(y-vDy)/1000)>0.046)&&
       sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)<(renal?-0.185:-0.016)){
      const w=det(px,1.2,5);
      if(w)vesselRing(x,y,px,vDx,vDy,vF,r,2.36,hi(vI,vJ,8257));
      oH=mix(0.28,oH,w);oE=mix(0.687,oE,w);oY=mix(0.16,oY,w);
      gLab=name+'septal vessel';return
    }
  }
  const amount=0.41+0.19*vnoise(x/127,y/151,8258);
  fibro(x,y,px,amount,8259);
  oE*=1-0.044*sstep(0.5,4,px);
  if(px<5&&gap<19&&oH>0&&sdf(sh,(x-vDx)/1000,(y-vDy)/1000)<0.008)oH=0;
  if(!renal&&gap<90)ppbCambium(x,y,px,gap,sh)
}
// Both sides of a septum can carry primitive mesenchymal cells. The
// band dies away well short of the midline, leaving bare stretches and
// a loose vascular core. Decide membership at each cell's own center.
function ppbLoad(x,y,g){
  const a=0.67*vnoise(x/272,y/185,8260)+0.33*vnoise(x/123,y/97,8261);
  return sstep(0.48,0.68,a)*sstep(15+76*a,7,g)
}
function ppbCambium(x,y,px,gap,sh){
  const load=ppbLoad(x,y,gap),w=det(px,1.26,6);
  if(load>0.23)gLab=DPPB+'primitive subepithelial cells';
  const H=0.459*load;
  oY+=0.055*load*(1-w);
  oH*=1-load;oE*=1-0.51*load;
  if(!w){oH+=H;return}
  let h=0,rx=0,ry=0,rc=0,rs=0;
  voro(x,y,57,0.61,8262);
  if(vF<22&&h2(vI,vJ,8263)<0.44){
    const dx=vDx,dy=vDy,i=vI,j=vJ,depth=sdf(sh,(x-dx)/1000,(y-dy)/1000)*1000;
    if(depth>16&&ppbLoad(x-dx,y-dy,depth)>0.32){
      // A larger cell with an eccentric nucleus and a dense pink tail.
      const ang=PI*2*h2(i,j,8264),c=cos(ang),s=sin(ang),u=c*dx+s*dy,v=c*dy-s*dx,
        r=hyp(u/13.8,v/(6.4-0.14*u)),cover=aa((1-r)*5,px);
      rx=u;ry=v;rc=c;rs=s;
      if(cover){
        const N=nucl(u+4.93,v,4.27,3.63,1,0,px,2.1,0.44);
        oE=mix(oE,0.96+0.12*speck(x*0.59,y*0.61)-0.58*nM,cover*w);
        oH=mix(oH,0.08+N,cover*w);
        if(cover>0.5)gLab=DPPB+'rhabdomyoblast';
        return
      }
    }
  }
  voro(x,y,8.41,0.71,8265);
  const i=vI,j=vJ,dx=vDx,dy=vDy,a=h2(i,j,8266)*PI,
    dep=sdf(sh,(x-dx)/1000,(y-dy)/1000)*1000;
  // Leave room beside a rhabdomyoblast for an entire nucleus.
  const u=rx-rc*dx-rs*dy,v=ry-rc*dy+rs*dx;
  if(dep>4.1&&h2(i,j,8267)<ppbLoad(x-dx,y-dy,dep)&&
     ((!rc&&!rs)||hyp(u/17.6,v/(10.1-0.14*u))>=1)){
    const r=mn(3.9,cellInr(i,j,8.41,0.71,8265)+0.07);
    h=nucl(dx,dy,r,r*(0.72+0.26*h2(i,j,8268)),cos(a),sin(a),px,2.45,0.15);
    if(nM>0.52)gLab=DPPB+'primitive subepithelial cells'
  }
  oH+=mix(H,h+0.12*load,w)-0.17*load*w*(1-w)
}
