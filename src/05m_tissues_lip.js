// ---- the cover of the lips (sagittal slide) ----
// From the hairy skin of the face, over the red margin, to the lining of the vestibule there is one epithelium and one bed of fibres under it,
// and nothing in either changes along a line. At the border of the red margin the epidermis thickens and the hairs stop. On the red margin the
// epithelium is thick but thinly keratinised, and tall slender papillae of the bed stand up into it, each with a capillary loop: the blood shows
// through, which is the red of the lip. Where the two lips meet the keratin thins away, the papillae shorten, the upper cells turn pale, and the
// epithelium becomes that of the mouth's lining, on a looser and more cellular bed.
//   k: 1 on the skin, 0 on the red margin;   m: 0 on the red margin, 1 on the lining.
let lpF=0;   // towards a fornix of the vestibule (0 to 1): there the loose layer under the lining takes the wall's whole depth, as the gum's does
let lpT=2100,lpW=0;   // the depth of the lip's wall here, from the lining to the lip's core; and how far towards the core this point is (0 to 1: see lipBed)
const LPP=118;   // um from one papilla of the red margin to the next
const LPE=[0.5,0.45],LPH=[0.34,0.31];   // the epithelium from far off, as one flat band: on the red margin (papillae and all) and on the lining (measured)
function lipM(x,y){return sstep(1000,2400,-gDb*1000+350*(vnoise(x/900,y/900,171)-0.5))}   // the red margin gives way to the lining 1 to 2.4 mm in from the face
// The bed. dd: um below the epithelium; w: 0 to 1 towards the core of the lip, where the fibres are as dense under the lining as under the skin.
function lipBed(x,y,px,dd,m,w){
  if(dd<110&&px<8){voro(x,y,75,0.9,221);
    if(h2(vI,vJ,222)<0.35*(1-0.7*m)&&vF<6){gLab='Capillary';if(vF>4.2){oE+=0.3;oH+=0.5}else oR+=rbcM(x,y,px,223,0.8)*1.4;return}}
  const q=m*mix(sstep(380,120,dd),1,lpF),e0=oE,h0=oH;   // q: how loose and cellular (the lining's lamina propria)
  fibro(x,y,px,mix(mix(0.46,0.74,sstep(50,260,dd)),mix(0.4,0.74,w),m),219);
  if(q>0){oE=e0+mix(oE-e0,0.3,q);oH=h0+mix(oH-h0,0.02,q);cellsN(x,y,px,9.6,0.42*q,2.4,1.95,0.2,132)}
}
function lipWave(a){return 28*sin(TAU*a/230+3*vnoise(a/600,1,1101))}
function lipCover(a,d,px,x,y,k0,m){ // a: um along the surface; d: um below it
  // (for the last part of the way to the skin the epithelium already has the skin's own measures, ridge for ridge, so that the caller can fade one
  // into the other there without two outlines showing)
  const k=k0>=0.85?1:k0/0.85,sb=k>0?sarc(PL[gPl].body,x/1000,y/1000)*1000:0,red=(1-m)*(1-k),eK=mix(mix(0.8,1,sstep(1500,4300,-gDb*1000)),0.55,lpF);   // (towards a fornix the lining thins to the alveolar mucosa's)
  const sj=k>0?skinProfile(sb,y/1000,0,false,px):0,sc=k>0?skSC:0;
  const kr=mix(9*(1-sstep(0.1,0.55,m)),sc,k);   // keratin: thin on the red margin, none on the lining
  // the base of the living layers, um below the keratin: the lining's (as squamous gives it), the red margin's, the skin's
  const J=mix(mix(205+lipWave(a),(330+sqWave(a))*eK,m),sj-sc,k);
  const g=d-kr;
  if(px>24){ // from far off: bands, each by the share of the pixel it covers; the papillae by their share of the epithelium
    const A=bandC(d,0,kr,px),B=bandC(d,kr,kr+mix(mix(205,330*eK,m),sj-sc,k),px),r=mx(0,1-A-B),e0=oE,h0=oH,r0=oR;
    lipBed(x,y,px,mx(0,g-J),m,lpW);
    oE=e0+r*(oE-e0)+A*mix(0.82,0.27,k)+B*mix(mix(LPE[0],LPE[1],m),0.53,k);oH=h0+r*(oH-h0)+A*0.07*(1-k)+B*mix(mix(LPH[0],LPH[1],m),0.30,k);oR=r0+r*(oR-r0);
    gLab=d<kr+J?'Stratified squamous epithelium':'Lamina propria';return}
  if(g<0){gLab='Parakeratinised layer';oE+=0.82+0.1*sin(d*TAU/5.5)*det(px,1,3.5);oH+=0.07;return}
  let c=0,c2=0;
  if(red>0.02&&g<J+45){ // a papilla: a finger of the bed with a rounded tip, a row of basal cells round it, a capillary up its middle
    const i=floor(a/LPP),da=a-(i+0.5+0.44*(h2(i,3,1102)-0.5))*LPP,Hp=red*(100+75*h2(i,7,1103)),r=15+6*h2(i,9,1104);
    if(Hp>2&&abs(da)<r+9.5+px){
      const cy=J-Hp+r,q=(g<cy?hyp(da,g-cy):abs(da))-r;   // um outside the finger
      if(px<3){
        if(q<0){
          const qc=g<cy+1.5?hyp(da,g-(cy+1.5)):abs(da);
          if(qc<5.4&&r>12){gLab='Capillary';if(qc>3.7){oE+=0.3;oH+=0.5}else oR+=rbcM(x,y,px,223,0.8)*1.4;return}
          gLab='Lamina propria';fibro(x,y,px,0.46,219);return}
        if(q<8.5&&g<J-8.5){gLab='Basal layer';oE+=0.5;oH+=0.25;
          const u=g<cy?cy-(r+4.4)*(PI/2-atan2(abs(da),cy-g)):g,f=u-(floor(u/6.3)+0.5)*6.3;
          oH+=mix(0.8,nucl(q-4.4,f,3.4,2.1,1,0,px,2,0.3),det(px,1.5,5));return}}
      else{c=aa(-q,px);c2=g<J-8.5?aa(8.5-q,px)-c:0}}}
  if(c>=1){gLab='Lamina propria';fibro(x,y,px,0.46,219);return}
  const e0=oE,h0=oH;
  sqJ=J;sqG=m;sqA=eK*m*(1-k);sqC=(1-m)*(1-k);const ep=squamous(a,g,px);sqJ=sqA=sqC=0;sqG=1;
  if(!ep){lipBed(x,y,px,g-J,m,lpW);if(gLab!=='Capillary')gLab='Lamina propria';return}
  if(c>0||c2>0){const e1=oE-e0,h1=oH-h0;oE=e0;oH=h0;fibro(x,y,px,0.46,219);   // (too small to draw: the finger and its basal row by the share of the pixel each covers)
    oE=e0+c*(oE-e0)+c2*0.5+(1-c-c2)*e1;oH=h0+c*(oH-h0)+c2*1.05+(1-c-c2)*h1;if(c>0.5)gLab='Lamina propria'}
}
