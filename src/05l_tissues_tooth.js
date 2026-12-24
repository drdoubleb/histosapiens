// ===== a tooth in its socket =====
// The section is decalcified, as a tooth must be to be cut at all, so the enamel has dissolved and left a space. What remains:
//   dentin, its tubules running from the pulp to the surface, with a pale seam of predentin on the pulp;
//   the pulp: a row of odontoblasts on the predentin, a zone with few cells under them, a zone with many, then loose tissue with vessels. The pulp
//     follows the form of the tooth, a horn towards the incisal edge and a canal down the root that opens at the apex;
//   cementum over the root: thin and without cells near the neck, thick and with cementocytes towards the apex;
//   the periodontal ligament, between cementum and bone: bundles of collagen that slant from the bone down to the tooth, so the tooth hangs in its
//     socket; vessels nearer the bone, and near the cementum the epithelial rests of Malassez;
//   the alveolar bone proper, the thin plate of bone that lines the socket;
//   above the crest of the bone, the fibres that bind the neck of the tooth to the gum.
// The tooth has an axis from its incisal edge (o.ex,o.ey) to its apex: al is mm along it, o.crown the level of the neck. Its pulp is a canal of
// varying width about a centre line: o.pr its radius and o.pc the centre's distance from the axis, every 20 um along the axis from o.hs on (measured
// from the tooth's outline when the world is built). o.bone is the outline of the bone that holds the tooth.
// From far off each tissue is the mean of its detail (TOP: the pulp with its zones; TOL: the ligament, whose eosin rises with the density of its
// fibres. E, H, R; measured).
const TOP=[0.202,0.047,0.01],TOL=[0.652,0.036,0.002];
let toQ=0;   // set by toPulp: um along the wall of the pulp, for the row of odontoblasts
function toPulp(o,X,Y){ // um inside the pulp at a point (negative: outside it, that far from it)
  const lx=X-o.ex,ly=Y-o.ey,al=lx*o.ux+ly*o.uy,ac=-lx*o.uy+ly*o.ux,P=o.pr,C=o.pc,n=P.length-1;
  let t=(al-o.hs)*50;t=t<0?0:t>n-0.001?n-0.001:t;
  let k=floor(t),f=t-k;const c=C[k]+(C[k+1]-C[k])*f,a=abs(ac-c);
  let s=(P[k+1]-P[k])*50;s=s<-0.8?-0.8:s>0.8?0.8:s;   // the wall is not parallel to the axis: its nearest point lies a little up or down the canal
  let t2=t+s*a*50;t2=t2<0?0:t2>n-0.001?n-0.001:t2;k=floor(t2);f=t2-k;
  const r=P[k]+(P[k+1]-P[k])*f,c2=C[k]+(C[k+1]-C[k])*f,da=al-o.hs-t2*0.02;
  toQ=al<o.hs?1000*P[0]*atan2(ac-c,o.hs-al):(ac>c?1:-1)*1000*(P[0]*1.5708+al-o.hs);
  return (r-hyp(da,ac-c2))*1000;
}
let toVI=1e9,toVJ=1e9,toVO=null,toVR=0;
function toothPulp(x,y,px,o,dp,te){
  if(px>=20){gLab='Dental pulp';oE+=TOP[0];oH+=TOP[1];oR+=TOP[2];return}
  const e0=oE,h0=oH,r0=oR;
  if(dp<te){gLab='Odontoblast layer';   // tall cells side by side, their nuclei at the end away from the dentin and, where the cells are tallest, at staggered heights
    const c=floor(toQ/5.2),f=toQ-(c+0.5)*5.2,st=(te-15)*0.62*h2(c,3,1074);
    oE+=0.5;oH+=0.06+mix(7.2/te,nucl(dp-(te-5.4-st),f,4.2,1.7,1,0,px,2,0.3),det(px,1.5,5))}
  else if(dp<te+24){gLab='Cell-free zone';oE+=0.16;oH+=0.015}
  else if(dp<te+66){gLab='Cell-rich zone';oE+=0.24;cellsN(x,y,px,7.5,0.62,2.1,1.9,0.2,1050)}
  else{gLab='Dental pulp';
    // its vessels: each whole or absent, and only where the core of the pulp is wide enough to hold it
    voro(x,y,210,0.9,1051);const i=vI,j=vJ,r=vF,dx=vDx,dy=vDy;
    if(i!==toVI||j!==toVJ||o!==toVO){toVI=i;toVJ=j;toVO=o;toVR=0;
      if(h2(i,j,1052)<0.6){const h=hi(i,j,1051),R=mn(7+22*h2(i,j,1053)*h2(i,j,1054),cellInr(i,j,210,0.9,1051)-6);
        if(toPulp(o,(i+0.5+((h&65535)/65536-0.5)*0.9)*0.21,(j+0.5+((h>>>16)/65536-0.5)*0.9)*0.21)>108+R)toVR=R}}   // (clear of the zones under the odontoblasts, wherever along the tooth)
    if(toVR>0&&r<toVR){gLab='Pulp vessel';vesselRing(x,y,px,dx,dy,r,toVR,h2(i,j,1055)<0.25?toVR*0.36:toVR*0.1+1.6,i*5+j)}
    else{oE+=0.2*(1+0.3*(vnoise(x/60,y/22,1056)-0.5));cellsN(x,y,px,17,0.42,2.3,1.8,0.3,1057)}}
  if(px>10){const k=det(px,10,20);oE=e0+mix(TOP[0],oE-e0,k);oH=h0+mix(TOP[1],oH-h0,k);oR=r0+mix(TOP[2],oR-r0,k);if(k<0.5)gLab='Dental pulp'}
}
function toFib(px,g,s,o,amt){ // the principal fibres: bundles that leave the bone and run down and in to the cementum, slanting at every level except round the apex, where
  // they run straight out. xi: um round the root from its apex; u along the fibres, n across them
  const e0=oE,h0=oH,r0=oR;
  if(px<25){let xi=s-o.sa;const Ls=o.sh.L*1000;if(xi>Ls/2)xi-=Ls;else if(xi<-Ls/2)xi+=Ls;
    const ph=0.68*sstep(0,1500,abs(xi))*(xi<0?-1:1),c=cos(ph),sn=sin(ph);fibroL(g*c+xi*sn,xi*c-g*sn,px,amt)}
  if(px>8){const k=det(px,8,25);oE=e0+mix(TOL[0]+0.83*(amt-0.66),oE-e0,k);oH=h0+mix(TOL[1],oH-h0,k);oR=r0+mix(TOL[2],oR-r0,k)}
}
function toW(s){return 200+30*sin(s/1700)+25*vnoise(s/400,1.5,1060)}   // the width of the ligament, um, s um round the root
function toothOut(x,y,px,g,o,al){ // outside the tooth, g um from its surface: the ligament and the wall of the socket where the tooth stands in bone, the fibres of the gum above it
  const X=x/1000,Y=y/1000,s=sarc(o.sh,X,Y)*1000;
  if(sdf(o.bone,X,Y)>=0){const cz=al-o.crown;   // above the crest of the bone: a wedge of dense fibres from the cementum of the neck out into the gum
    if(cz<-0.04||cz>2||g>(160+720*sstep(0,1.4,cz))*sstep(2,1.55,cz)*(0.9+0.2*vnoise(s/700,2.5,1073)))return false;
    gOrg='Periodontium';gLab='Gingival fibres';toFib(px,g,s,o,0.7);return}
  const W=toW(s);
  if(g>W+250)return false;
  gOrg='Periodontium';
  if(g>W){gLab='Alveolar bone proper';   // bundle bone: lamellae that follow the socket, crossed by the fibres of the ligament that are built into it
    let E=1.1,H=0.09;
    if(px<6){const w=det(px,1.5,6),gb=g-W;E*=1+0.06*sin(gb*TAU/8.5+1.5*vnoise(s/90,gb/30,1061))*w-0.07*line(abs((s/14-floor(s/14)-0.5)*14)+2.5*vnoise(s/9,gb/40,1062),0.6,px)*w*sstep(120,20,gb);
      voro(s/1.9,gb,24,0.85,1063);if(h2(vI,vJ,1064)<0.42&&gb-vDy>7&&gb-vDy<243&&cellInr(vI,vJ,24,0.85,1063)>3){E=mix(E,0.12,aa((1-hyp(vDx*1.9/5,vDy/2))*2,px)*w);H+=w*nucl(vDx*1.9,vDy,3.2,1.1,1,0,px,2,0.1)}}   // osteocytes
    oE+=E;oH+=H;return}
  gLab='Periodontal ligament';
  if(px<25){
    // vessels, in the half of the ligament nearer the bone
    voro(s,g,150,0.85,1065);
    if(h2(vI,vJ,1066)<0.5){const R=mn(8+13*h2(vI,vJ,1067),cellInr(vI,vJ,150,0.85,1065)-5),gc=g-vDy;
      if(R>6&&gc-R>70&&gc+R<toW(s-vDx)-22){   // (each vessel whole or absent, judged at its own centre)
        if(vF<R){gLab='Ligament vessel';const e0=oE,h0=oH,r0=oR;vesselRing(x,y,px,vDx,vDy,vF,R,R*0.1+1.5,vI*5+vJ);
          if(px>8){const k=det(px,8,25);oE=e0+mix(TOL[0],oE-e0,k);oH=h0+mix(TOL[1],oH-h0,k);oR=r0+mix(TOL[2],oR-r0,k)}return}}}
    // epithelial rests of Malassez: small nests of epithelial cells left from the sheath that shaped the root, close to the cementum
    if(px<12){voro(s,g,260,0.9,1068);
      if(h2(vI,vJ,1069)<0.45){const gc=g-vDy,R=mn(9+5*h2(vI,vJ,1070),cellInr(vI,vJ,260,0.9,1068)-2);
        if(gc>R+12&&gc<60&&vF<R){const dx=vDx,dy=vDy,k=det(px,4,12),e0=oE,h0=oH;gLab='Epithelial rest of Malassez';oE+=0.42;oH+=0.03;voro(dx,dy,6.2,0.8,1071);if(hyp(dx-vDx,dy-vDy)<R-3)oH+=nucl(vDx,vDy,2.3,2.1,1,0,px,2,0.2);
          if(k<1){const e1=oE-e0,h1=oH-h0;oE=e0;oH=h0;toFib(px,g,s,o,0.66);oE=e0+mix(oE-e0,e1,k);oH=h0+mix(oH-h0,h1,k)}return}}}
  }
  toFib(px,g,s,o,0.66);
}
function tooth(x,y,px,d,o){
  const X=x/1000,Y=y/1000,lx=X-o.ex,ly=Y-o.ey,al=lx*o.ux+ly*o.uy;
  if(d>0)return toothOut(x,y,px,d*1000,o,al);
  const dep=-d*1000,t=(al-o.crown)/(o.L-o.crown),dp=toPulp(o,X,Y),te=al<o.crown?30:mix(30,15,sstep(0,1,t));
  if(dp>=0){toothPulp(x,y,px,o,dp,te);return}
  if(al<o.crown){const k=1-al/o.crown;if(dep<1050*Math.pow(k>0?k:0,0.75)+(px<6?3.5*sin(al*1000/37):0)){gLab='Enamel (space after decalcification)';oE+=0.03;oH+=0.04+0.05*vnoise(x/40,y/40,484);return}}   // (the border with the dentin is scalloped)
  else{const ct=28+70*t+170*sstep(0.55,1,t);
    if(dep<ct){const cel=sstep(0.5,0.62,t)>0.5&&dep>20;gLab=cel?'Cellular cementum':'Acellular cementum';
      let E=0.8,H=0.13;
      if(px<6){const w=det(px,1.5,6),s=sarc(o.sh,X,Y)*1000;E*=1+0.07*sin(dep*TAU/9+1.2*vnoise(s/120,dep/20,1058))*w;   // incremental lines, parallel to the surface
        if(cel){voro(s/1.5,dep,27,0.85,1059);if(h2(vI,vJ,1072)<0.45&&dep-vDy>26&&dep-vDy<ct-6&&cellInr(vI,vJ,27,0.85,1059)>3.4){E=mix(E,0.15,aa((1-hyp(vDx*1.5/4.6,vDy/2.6))*2.6,px)*w);H+=w*nucl(vDx*1.5,vDy,2.6,1.5,1,0,px,2,0.15)}}}   // cementocytes in their lacunae
      oE+=E;oH+=H;return}}
  gLab='Dentin';
  let E=0.9*(1+0.13*sin(al*1000*TAU/4.6+2.2*sin(dep/150)+1.2*sin(dep/47))*det(px,0.6,2.2)+0.035*sin(dep/21)),H=0.07+0.04*sstep(-70,-16,dp);   // tubules, gently S-curved; faint lines of growth; the front where the dentin mineralises
  if(dp>-16&&px<12){const k=det(px,4,12);E=mix(E,0.5,k);H=mix(H,0.03,k);if(k>0.5)gLab='Predentin'}   // the seam not yet mineralised, pale
  oE+=E;oH+=H;
}
// The gum, and the mucosa that runs on from it over the bone to the fornix. The region tells it where the point is (see the vestibule in the
// sagittal world): gvA, mm from the gum's margin towards the root; gvQ, mm out from the tooth's surface; gvS, 1 on the face turned to the tooth
// (the sulcus); gvJ, mm short of the neck; gvT, mm of gum between the sulcus and the outer face (the two epithelia share it, so neither is cut off by the other). The outer face of the gum wears a thick epithelium with a layer of parakeratin over dense lamina
// propria bound to the tooth and the bone; the sulcus a thin one, bare of keratin, which at its bottom lies against the enamel (junctional
// epithelium). Past the gum, 3.5 mm from its margin, the alveolar mucosa: thinner epithelium, no keratin, on a loose lamina propria.
const GVE=0.45,GVH=0.31;   // the gum's epithelium from far off, as one flat band (measured)
let gvA=0,gvQ=0,gvS=0,gvJ=0,gvT=9,gvE=0.55;   // (gvE: how thick the epithelium is where it is not the gum's, as a share of the full)
function mucGing(t,gm,px,x,y,tm){
  if(gm<0){gLab=gvS&&gvA>0?'Gingival sulcus':'Lumen';return}
  const gum=1-sstep(3.3,3.8,gvA),kr=gvS?0:11*gum;
  esoK=gvS?mn(mix(0.2,0.3,sstep(0,0.6,gvJ)),0.5*gvT):mn(mix(gvE,0.85,gum),0.85*gvT);   // (of a free gum 1 mm thick the outer epithelium takes up to 0.28, the sulcus's 0.17)
  if(px>24){ // from far off: bands, each by the share of the pixel it covers (keratin, epithelium, and under them the lamina propria as it is drawn)
    const A=bandC(gm,0,kr,px),B=bandC(gm,kr,kr+330*esoK,px),r=mx(0,1-A-B),e0=oE,h0=oH;
    if(gum>=1)fibro(x,y,px,0.66,1081);else{lamina(x,y,px);if(gum>0){const e1=oE-e0,h1=oH-h0;oE=e0;oH=h0;fibro(x,y,px,0.66,1081);oE=e0+mix(e1,oE-e0,gum);oH=h0+mix(h1,oH-h0,gum)}}
    oE=e0+r*(oE-e0)+A*0.82+B*GVE;oH=h0+r*(oH-h0)+A*0.07+B*GVH;gLab=gm<kr+330*esoK?'Stratified squamous epithelium':'Lamina propria';return}
  if(gm<kr){gLab='Parakeratinised layer';oE+=0.82+0.1*sin(gm*TAU/5.5)*det(px,1,3.5);oH+=0.07;return}
  if(squamous(t,gm-kr,px)){if(gvS&&gLab==='Stratified squamous epithelium')gLab=gvJ<0.45?'Junctional epithelium':'Sulcular epithelium';return}
  gLab='Lamina propria';
  if(gum>=1){fibro(x,y,px,0.66,1081);return}
  const e0=oE,h0=oH;lamina(x,y,px);if(gum>0){const e1=oE-e0,h1=oH-h0;oE=e0;oH=h0;fibro(x,y,px,0.66,1081);oE=e0+mix(e1,oE-e0,gum);oH=h0+mix(h1,oH-h0,gum)}
}

// At the front of the mouth the vestibular end of the oral cavity
// overlaps the longer pharyngeal outline. Use their shared contour for
// both basal and surface layers. The palate carries masticatory mucosa
// anteriorly, losing its keratin as it gives way to the soft palate.
function palateCover(x,y,px,d,o){
  const X=x/1000,Y=y/1000,front=X< -82,roof=Y<166.6;
  if(X> -79&&X< -63&&Y>155&&Y<164&&pathOn('pbl')&&pblPalate(x,y,px,o))return;
  if(!roof&&X> -83.4||roof&&Y>165.5||!front&&Y>o.tgMid(X))return false;
  const a=sdf(o.gut.sh,X,Y)*1000,b=front?sdf(o.oral2.sh,X,Y)*1000:1e4,
    g=front?sMin(a,b,roof?700:350):a;
  if(X> -73&&X< -66&&pathOn('papilloma')&&oralPapillomas(x,y,px,sAlong(o.gut,x,y),g,true))return;
  if(g< -180||g>(roof?1100:600))return false;
  if(g>600){
    // Keep vessels whole as the firm fibrous bed loosens posteriorly.
    const k=sstep(-45,-48.5,X);
    if(!front&&px<40){tbO=o.gut;tbFA=0;tbFM=1;tbTm=600;tbEnd=1100;
      submucosa(x,y,px);if(gLab!=='Submucosa')return;oH=0;oE=0}
    gLab=k>0.5?'Mucoperiosteum':'Submucosa';fibro(x,y,px,0.4+0.3*k,161);return
  }
  if(g<0){gLab='Lumen';return}
  let t=sAlong(o.gut,x,y);
  if(front){
    // The two outlines count in opposite directions and have different
    // origins. Measure across the turn before returning to the long outline.
    if(roof){
      if(t>50000)t=0;
      const arc=2061-(x+84000)-0.088*(y-164200);
      t=X< -84?mix(sAlong(o.oral2,x,y),arc,sstep(-85.4,-84,X)):sMax(arc,t,130)
    }else{
      const arc=tgTip-0.67*(x+84000)+0.74*(y-169390);
      t=mix(arc,t,sstep(-83950,-83400,x))
    }
  }
  if(!roof){
    if(px>=30){gLab='Mucosa';oE+=0.38;oH+=0.21;return}
    esoK=1;mucSquam(t,g,px,x,y,600);
    if(px>10.5){const f=det(px,10.5,30);oE=mix(0.38,oE,f);oH=mix(0.21,oH,f);oR*=f}
    return
  }
  palateMucosa(x,y,px,t,g,X)
}
function palateMucosa(x,y,px,t,g,X){
  const k=sstep(-45,-48.5,X),kr=k*(12+6*sstep(-85.4,-83,X));
  const w=det(px,10.5,30);
  if(w<=0){gLab='Mucosa';oE+=0.38+0.2*k;oH+=0.21-0.05*k;return}
  if(g<kr){gLab='Keratin layer';oE+=0.83+0.09*sin(g*TAU/5.5)*det(px,1,3.5);oH+=0.04}
  else{
    esoK=1-0.15*k;sqG=1-0.62*k*sstep(-85.4,-83,X);
    const ep=squamous(t,g-kr,px);sqG=1;esoK=1;
    if(ep){if(g-kr<17*k)oH+=0.18*k}
    else{gLab='Lamina propria';
      if(k>=1)fibro(x,y,px,0.66,1081);
      else{lamina(x,y,px);if(k>0){const e=oE,h=oH;oE=0;oH=0;fibro(x,y,px,0.66,1081);oE=mix(e,oE,k);oH=mix(h,oH,k)}}}
  }
  if(w<1){oE=mix(0.38+0.2*k,oE,w);oH=mix(0.21-0.05*k,oH,w);oR*=w}
}
