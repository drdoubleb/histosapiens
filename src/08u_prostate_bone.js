// Osteoblastic metastases. The host trabeculae remain in place. Build
// woven bone on their surfaces and add irregular bridges across the
// marrow spaces. The rib has the stronger of the two bone responses.
function pcaDeposits(){
  NEW(add('Ilium',EL(116,867.5,7.65,4.8,-0.68,1.5),0.32,pcaBone,
    {path:'pca',sex:1,red:0.85,crib:1}));
  NEW(add('Rib',EL(145.5,514,2.5,4.8,0,1.4),0.32,pcaBone,
    {path:'pca',sex:1,red:0.85,crib:0}))
}
const PCAM='Metastatic prostatic adenocarcinoma · ';
function pcaFront(x,y,d){
  return -1000*d+312*(vnoise(x/694,y/679,3600)-0.5)+104*(vnoise(x/201,y/216,3601)-0.5)
}
// Positive in a marrow space, negative in trabeculae. Taper the new
// bone down to the original surface just inside the infiltrating front.
function pcaField(x,y,o,n,z){
  const k=sstep(140,910,z);
  if(!k)return 1000*(n-0.07);
  const t=k*mx(0,(o.crib?12:29)+63*vnoise(x/857,y/821,3602)+35*(vnoise(x/111,y/118,3603)-0.5)),
    ridge=501*abs(vnoise(x/434,y/448,3604)-0.5)+285*(1-k);
  return sMin(1000*(n-0.07),ridge,33)-t
}
// The two perturbations in pcaFront displace the edge by at most
// 208 µm. Beyond 1.15 mm we can skip them entirely (k is already 1).
function pcaLevel(x,y,o){
  const d=sdf(o.sh,x/1000,y/1000);
  return pcaField(x,y,o,trabN(x,y),d< -1.15?1500:pcaFront(x,y,d))
}
// Fit each malignant gland at its own centre. Reserve space for the
// lining cells and allow for a bend in the nearby trabecular surface.
function pcaBoneLimit(x,y,o){
  const d=sdf(o.sh,x/1000,y/1000),z=d< -1.15?1500:pcaFront(x,y,d),q=pcaField(x,y,o,trabN(x,y),z);
  if(q<=0||z<107)return -1;
  const a=pcaLevel(x+3,y,o)-pcaLevel(x-3,y,o),b=pcaLevel(x,y+3,o)-pcaLevel(x,y-3,o),
    s=mx(0.21,hyp(a,b)/6);
  return mn((z-102)*0.68,2*q/(s+sqrt(s*s+0.052*q))-15)
}
function pcaWoven(x,y,px,o,d,n,z){
  // The new matrix is less orderly than the lamellar host. Its
  // osteocytes sit in plumper, irregularly oriented lacunae.
  const seam=5.8+7.5*vnoise(x/130,y/119,3605),a=sstep(-seam-2,-seam+1,d),
    w=det(px,1.3,5),base=0.51+0.56*vnoise(x/161,y/174,3606);
  let H=mix(0.15+0.046*base,0.081,a),E=mix(1.11+0.16*base,0.84,a);
  gLab=PCAM+(a>0.5?'osteoid seam':'reactive woven bone');
  if(w){
    E+=w*(0.16*speck(x/4.5,y/4.5)+0.09*(fibTex(x,y)-0.5));
    H+=w*(0.23*line((n-0.07)*1000,1.8,px)-0.038)*(1-a);
    voro(x,y,18.5,0.87,3607);
    if(vF<6&&h2(vI,vJ,3608)<0.84){
      const u=x-vDx,v=y-vDy,t=trabN(u,v);
      if(t>0.079&&(z>960?pcaField(u,v,o,t,z):pcaLevel(u,v,o))< -16){
        const b=PI*h2(vI,vJ,3609),r=mn(4.85,cellInr(vI,vJ,18.5,0.87,3607)),
          X=vDx*cos(b)+vDy*sin(b),Y=vDy*cos(b)-vDx*sin(b),
          m=w*aa((1-hyp(X/r,Y/(0.62*r)))*0.62*r,px);
        H=mix(H,nucl(X,Y,r*0.69,r*0.42,1,0,px,1.94,0.35),m);E=mix(E,0.16,m);
        if(m>0.5)gLab=PCAM+'osteocyte'
      }
    }
  }
  oH=H;oE=E-0.099*(1-w)*(1-a)
}
function pcaBone(x,y,px,d,o){
  mwClose(pcaFront,o,30);
  const z=d< -1.15?1500:pcaFront(x,y,d);
  if(z< -130)return false;
  const n=trabN(x,y);
  if(n<0.07){
    if(z<0)return false;
    // Keep the lamellar core. The native edge otherwise mixes with
    // the old marrow even where woven bone now abuts it.
    ocNear=0;gLab='Trabecular bone';trabMatrix(x,y,px,n,0.07);return
  }
  if(z<157){
    // Assign an entire fat cell and, at its rim, each individual
    // precursor to one side, as in a follicular thyroid deposit.
    const mk=mkSide(x,y,o,pcaFront);
    voroB(x,y,78,0.9,36);
    const u=x-vDx,v=y-vDy,keep=mk?mk<0:pcaFront(u,v,sdf(o.sh,u/1000,v/1000))>0;
    if(!(vB<6&&!mk?marrowCordSide(x,y,o,keep,pcaFront,true):keep))return obLeave(n,px)
  }
  const q=pcaField(x,y,o,n,z);
  // As the gland profiles disappear, retain the greater relative
  // amount of new bone in the rib. Soften the bone edge at low power.
  if(px>18){
    const band=0.48*px,bone=sstep(band,-band,q),
      h=mix(o.crib?0.055:0.069,0.162,bone),e=mix(0.452,1.023,bone)-0.095*bone*(1-bone),
      w=detL(px,18,96);
    if(!w){
      oH=h;oE=e;gLab=PCAM+(bone>0.5?'reactive woven bone':'tumor in marrow');return
    }
    pcaBoneDetail(x,y,px,o,n,z,q);
    oH=mix(h,oH,w);oE=mix(e,oE,w);oY*=w;return
  }
  pcaBoneDetail(x,y,px,o,n,z,q)
}
function pcaBoneDetail(x,y,px,o,n,z,q){
  ocNear=0;
  if(q<35){
    let b=q;
    if(q>= -49){
      // The two adjacent samples suffice to orient the lining.
      // Deep in either deposit the amount of bone is independent of
      // distance to the infiltrating front.
      const a=(z>914?pcaField(x+1,y,o,trabN(x+1,y),z):pcaLevel(x+1,y,o))-q,
        c=(z>914?pcaField(x,y+1,o,trabN(x,y+1),z):pcaLevel(x,y+1,o))-q,
        h=mx(1e-5,hyp(a,c));
      tbX=a/h;tbY=c/h;
      b/=mx(0.21,h)
    }
    if(b<0)return pcaWoven(x,y,px,o,b,n,z);
    const w=3.1+7.4*sstep(0.21,0.59,vnoise(x/136,y/151,3610)),
      a=z>=309?w:mix(liningWidth(x,y),w,sstep(142,309,z));
    if(b<a){
      trabLine(x,y,px,b,a);
      if(z>200&&a>6.4)gLab=PCAM+'osteoblastic rimming';
      return
    }
  }
  if(pcaGland(x,y,px,mx(0,mn(q,z)),o.crib,o)){
    gLab=PCAM+gLab.slice(PCA.length);return
  }
  fibro(x,y,px,0.43+0.15*vnoise(x/225,y/229,3611),3612);
  gLab=PCAM+'marrow fibrosis'
}
