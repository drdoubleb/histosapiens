// Coronal Alzheimer example. Both hippocampi and the temporal association
// cortex are involved. Keep the original caudate, deep nuclei and cerebellum.
const adLabel='Alzheimer · ',adNFT=adLabel+'neurofibrillary tangle';
function adTemporalHorns(shape){
  // Passive enlargement over the hippocampal formation. Keep the plexus
  // and let the alveus follow the expanded ependymal surface.
  const sh=shape([[23.94,96.31],[25.96,94.26],[29.56,93.95],[33.29,95.32],[35.56,97.78],
    [35.61,100.66],[34.15,102.56],[33.43,100.56],[32.93,99.69],[31.4,98.66],
    [29.43,97.63],[27.66,97.18],[24.43,97.45]],true);
  for(const side of [1,-1])NEW(add('Lateral ventricle',side>0?sh:mirS(sh),0.022,ventricle,
    {path:'alzheimers',lum:adLabel+'enlarged temporal horn'}));
  return sh
}

// Recede from the existing folded pia, then fit all six layers into
// the thinner ribbon. The same depth locates each pyramidal cell and
// directs its apical process. The affected cortex has its own cache key.
function adLoad(X,Y){
  return sstep(18,37,abs(X))*(0.32*sstep(24,52,Y)+0.68*sstep(65,94,Y))
}
function adDepth(X,Y,d){
  const f=adLoad(X,Y);
  return (d-f*(1.12+0.38*sin(0.31*X+0.12*Y)))/(1-0.24*f)
}
function adCerebrum(x,y,px,d,o){
  const X=x/1000,Y=y/1000,f=adLoad(X,Y);
  if(!f)return false;
  const depth=cerDepth(X,Y,o);
  if(depth>3.4)return false;
  cerebrum(x,y,px,d,o);
  if(depth<0){
    if(f>0.4&&sdf(o.pia,X,Y)<0)gLab=adLabel+'widened subarachnoid space';
    return
  }
  if(gLab==='Pia mater'||depth<0.012||gLab==='White matter'||gLab==='Perivascular space'||gLab.startsWith('Cortical '))return;
  if(f>0.46&&gLab.startsWith('Layer '))gLab=adLabel+'thinned cortex · '+gLab;
  adNeuropil(x,y,px,f,o,depth)
}

// CA1 and the subiculum lose far more neurons than CA2 and CA3.
// Match low-power density to the fraction of somata retained. Decide
// survival from the site, independent of zoom, tile and current stain.
function adSurvival(t){return 0.32+0.57*sstep(0.55,0.61,t)}
function adSurvives(a){
  const vulnerable=a.field==='CA1'||a.field==='Subiculum';
  return h2(vI,vJ,8220)<(vulnerable?0.32:0.89)
}
function adHipLoad(n,s){return (1-0.68*sstep(0.51,0.69,s))*sstep(1550,490,n)}
function adHippocampus(x,y,px,d,o){
  if(hippocampus(x,y,px,d,o)===false)return false;
  if(gLab==='Alveus'||gLab==='Pia mater'||gLab==='Hippocampal sulcus'||gLab.startsWith('Dentate gyrus'))return;
  const n=curveBand(o.ca,abs(x)/1000,y/1000),s=cvS/o.ca.L;
  if(n>1550)return;
  const f=adHipLoad(n,s);
  if(s<0.57&&(gLab==='Stratum pyramidale'||gLab==='Pyramidal layer'||gLab==='Subiculum'))
    gLab=adLabel+(s<0.17?'subicular neuronal loss':'CA1 neuronal loss');
  adNeuropil(x,y,px,f,o,-1)
}

// Soft-edged deposits sit at fixed centers. The nearest edge of the
// sampling square is farther from the center than the largest deposit.
let adX=0,adY=0,adRadius=0,adDense=false;
function adRadiusAt(i,j){return 17+20*h2(i,j,8224)}
function adFocus(x,y,o){
  const i=floor(x/200),j=floor(y/200),z=h2(i,j,8221);
  if(z>0.78)return false;
  adX=(i+0.23+0.54*h2(i,j,8222))*200;
  adY=(j+0.23+0.54*h2(i,j,8223))*200;
  if(abs(x-adX)>46||abs(y-adY)>46)return false;
  // Gate whole plaques at their centers, even on the steep CA1 gradient.
  if(o){
    const n=curveBand(o.ca,abs(adX)/1000,adY/1000),s=cvS/o.ca.L;
    if(n<=525||n>=1390||z>0.78*adHipLoad(n,s)||curveBand(o.dg,abs(adX)/1000,adY/1000)<460)return false
  }else if(z>0.78*adLoad(adX/1000,adY/1000)||pvFind(adX,adY)<adRadiusAt(i,j)+9)return false;
  adRadius=adRadiusAt(i,j);adDense=h2(i,j,8225)<0.54;
  return true
}
function adLost(i,j,X,Y,layer){
  const f=adLoad(X,Y);
  if(h2(i,j,8226)<f*(layer===3||layer===5?0.36:0.14))return true;
  const x=X*1000,y=Y*1000;
  return adFocus(x,y,null)&&adDense&&hyp(x-adX,y-adY)<adRadius*0.78+9
}

// Tangled fibrils fan out at the base and converge toward the apical
// process. Displace the nucleus to one side of the existing soma.
function adTangle(a,u,v,px,c,E){
  const vulnerable=a.ca&&(a.field==='CA1'||a.field==='Subiculum'),
    chance=a.ca?vulnerable?0.46:0.09:0.26*adLoad((gX-vDx)/1000,(gY-vDy)/1000);
  if(h2(vI,vJ,8227)>chance||a.r<6.1)return;
  const r=a.r,b=a.lean,k=a.tint,
    f=u-0.31*b*v+0.145*(1-sstep(0,1.24,v))+0.05*sin(v*4+k),
    width=(0.44+0.28*k)*a.width*mx(0.16,1-0.62*v),
    wave=f/width+0.11*sin(v*5+k*8)+0.044*sin(v*11+b),
    t=aa((1-hyp(wave,(v-0.12)*0.82))*width*r,px+0.24),
    grain=det(px,0.26,1.45),
    rib=0.6+grain*(0.25*sin(19*wave+1.2*b)+0.22*sin(38*wave+v)+0.35*speck(gX,gY)),
    n=aa(0.62*a.n-r*hyp(1.32*(u-0.38*a.width),v+0.25),px+0.36)*(1-t),
    fil=t*(0.45+0.67*rib),h=mix(0.17+0.41*fil,0.88,n);
  cxE=mix(E,mix(0.53+0.63*fil,0.27,n),c);cxH=h*c;
  if(stainMode==='ptau')oMarker=c*t*(0.59+0.49*rib)*det(px,1.8,8);
  if(t*c>0.28)gLab=adNFT
}

function adNeuropil(x,y,px,f,o,depth){
  const tau=stainMode==='ptau',amy=stainMode==='abeta',hip=depth<0,
    soma=gLab===adNFT||gLab==='Pyramidal neuron'||gLab==='Neuron'||gLab.endsWith('pyramidal neuron');
  if(!soma&&gLab!=='Capillary'){
    // Additional small glial nuclei among the remaining neurons.
    const w=det(px,1.6,6.4);
    oH+=0.016*f*(1-w);
    if(w){
      voro(x,y,17.9,0.64,8228);
      if(vF<3.4+px*0.5&&h2(vI,vJ,8229)<0.24*f){
        const dx=vDx,dy=vDy,r=2.15+0.8*h2(vI,vJ,8240);
        // Test clearance once for the entire glial nucleus. Count the
        // vacant pyramidal sites as available space for reactive cells.
        const clear=hip?gmClear(x-dx,y-dy,r,100,1,o.ca)||!adSurvives(gmSite(vI,vJ,1,o.ca)):
          cxClear(x-dx,y-dy,r)&&cerDepth((x-dx)/1000,(y-dy)/1000,o)*1000>12.2+r;
        if(clear)oH+=w*nucl(dx,dy,r,r*0.92,1,0,px,2.12,0.26)
      }
    }
    if(tau&&px<5)adThreads(x,y,px,f);
    if(px<75&&adFocus(x,y,hip?o:null)){
      const center=hip?1:cerDepth(adX/1000,adY/1000,o);
      if(center>0.11&&center<2.51)adPlaque(x,y,x-adX,y-adY,px,amy,tau)
    }
  }
  if(tau)oMarker+=f*(hip?0.056:0.033)*(1-det(px,0.9,6));
  if(amy)oMarker=mix((hip?0.005:0.017)*f,oMarker,detL(px,7,75))
}

// Delicate curving tau-positive processes run between the cell bodies.
function adThreads(x,y,px,f){
  voro(x,y,16,0.56,8230);
  if(vF>7.2||h2(vI,vJ,8231)>0.62*f)return;
  const t=PI*h2(vI,vJ,8232),u=vDx*cos(t)+vDy*sin(t),v=vDy*cos(t)-vDx*sin(t),
    w=aa(0.39+0.46*h2(vI,vJ,8241)-hyp(v+0.083*(h2(vI,vJ,8233)-0.5)*u*u+0.37*sin(u*0.8+t*4),u*0.124),px+0.29);
  oMarker=0.64*w*det(px,0.65,5)*sstep(1,0.11,oH)
}

function adPlaque(x,y,dx,dy,px,amy,tau){
  const r=adRadius,t=hyp(dx,dy),f=detL(px,8,75);
  if(t>r+8)return;
  const g=det(px,0.6,3.1),grain=vnoise(x/3.8,y/3.8,8234)-0.5,
    q=t+r*0.32*(vnoise(x/10,y/10,8235)-0.5)+3*grain,
    haze=sstep(r+4,r*0.28,q),density=c01(haze*(0.74+0.58*grain+0.21*g*speck(x,y)));
  if(!adDense){
    // Diffuse Aβ is inconspicuous in H&E. Keep the neuropil visible.
    oE+=0.061*density*f;
    if(amy)oMarker=f*density*0.81;
    if(haze>0.51)gLab=adLabel+'diffuse plaque';
    return
  }
  const core=aa(0.39*r-q,px+1.7),band=sstep(0.39*r,0.65*r,q)*sstep(r+5,0.83*r,q);
  // Club-shaped dystrophic neurites around a compact extracellular core.
  voro(x,y,6.5,0.71,8236);
  const a=PI*h2(vI,vJ,8237),u=vDx*cos(a)+vDy*sin(a),v=vDy*cos(a)-vDx*sin(a),
    bead=aa(1.65+2.2*(h2(vI,vJ,8238)-0.5)-hyp(0.66*u,v+0.13*u*u),px+0.35)*
      (0.34+0.66*h2(vI,vJ,8239)),
    swollen=band*mix(0.18,bead,det(px,1,5)),fib=grain+g*0.23*speck(x,y);
  oE=mix(oE,0.167+0.53*swollen+core*(0.66+0.37*fib),sstep(r+6,0.78*r,q)*f);
  oH=mix(oH,core*0.046+swollen*0.26,f*sstep(r*0.87,r*0.62,q));
  if(amy)oMarker=f*mx(core*(0.93+0.11*fib),density*0.64+0.13*swollen);
  if(tau)oMarker=mix(oMarker,1.18*swollen,f*sstep(r+5,r*0.85,q));
  if(core>0.42)gLab=adLabel+'amyloid core';
  else if(swollen>0.41)gLab=adLabel+'dystrophic neurite';
  else if(q<r)gLab=adLabel+'neuritic plaque'
}
