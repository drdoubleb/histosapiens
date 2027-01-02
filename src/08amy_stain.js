// Deposit fraction travels with a single sample. The three views use the
// same tissue geometry and the same fractional cover at an unresolved edge.
let oAmy=0;
function amyloidDeposit(x,y,px,m){
  if(m<=0)return;
  m=mn(1,m);
  const fine=secDetail?secDetail*(0.075*(vnoise(x/7,y/6,4670)-0.5)+0.033*speck(x/2,y/2)):0;
  oE=mix(oE,0.445+fine,m);oH=mix(oH,0.035,m);
  oR*=1-m;oK*=1-m;oY*=1-m;
  oAmy+=m*(1-oAmy)
}

// A teaching approximation of Congo red with a hematoxylin counterstain
// and the same section under crossed polars. Only explicit amyloid deposits
// bind the dye. Red cells, muscle and collagen keep their own appearance.
// Immunostains and organism stains share the coverage of the active
// marker. Only the selected stain uses it, even in a long panel.
let oMarker=0;
// The direction of the amyloid fibrils at this point, where a vessel wall lays them out round its lumen. Set for polarized light only; used once.
let oFib=-10;
const stains=stainLibrary();
let stainMode='',immuneStain=false,nodeStain=false,nuclearStain=false,tubuleStain=false,ductStain=false;
function setStain(id=''){
  const mode=stains.get(id);
  if(!mode)throw new RangeError('Unknown stain '+id);
  const {ihc}=mode;
  if(id!==stainMode)cellForget();
  stainMode=id;immuneStain=!!ihc;myStain=MYST.indexOf(id)+1;brsMode=mx(0,BRS.indexOf(id));
  nodeStain=ihc==='node';
  renalStain=RENAL.indexOf(id)+1;hepStain=HEPS.indexOf(id)+1;gliStain=GLS.indexOf(id)+1;gliSet=0;gliCoat=id==='cd34'?1:id==='reticulin'?2:0;
  ductStain=id==='ck7'||id==='gata3';
  tubuleStain=ductStain||id==='amacr'||id==='cd117';
  nuclearStain=id==='oct4'||id==='er'||id==='pr'||id==='tfe3'||id==='cyclind1'||id==='mdm2'||id==='cdk4'||id==='eber'||id==='p16'||id==='hpv-hr'||id==='pax5'||id==='ki67'||id==='p53'||id==='ini1'||id==='p57'||id==='p63'||id==='s100'||id==='beta-catenin'||id==='gata3'||id==='atrx'||id==='ttf1';
  if(id==='urate'){GL_R=193;GL_G=42;GL_B=115;return}
  if(id==='em'){GL_R=GL_G=GL_B=252;return}
  const dark=id==='polarized'||id.endsWith('-fish')||renalStain>2;
  GL_R=dark?7:247;GL_G=dark?9:246;GL_B=dark?13:249
}
function specialColor(x,y,px){
  if(hepStain&&gOrg!=='Liver')hepAround();
  if(gliStain||gliCoat)gliAround(px);
  if(immuneStain)return immuneColor(x,y,px);
  if(stainMode==='em')return emColor(x,y,px);
  if(renalStain)return renalColor(x,y,px);
  if(stainMode==='mdm2-fish'||stainMode==='her2-fish'||gliStain>5)return wdFishColor(x,y);
  if(stainMode==='reticulin')return mpnSilver();
  if(stainMode==='gram')return gramColor();
  if(stainMode==='urate')return crystalColor();
  if(stainMode==='afb')return tbColor();
  if(stainMode==='giemsa')return giemsaColor();
  if(stainMode==='warthin-starry')return warthinColor();
  if(stainMode==='gms')return gmsColor();
  if(myStain)return myoColor();
  if(hepStain)return livColor();
  const m=oAmy,h=mx(0,oH-0.035*m),e=mx(0,oE-0.445*m);
  if(stainMode==='congo'){
    // Nuclear blue on a warm, lightly counterstained background. Average
    // transmitted light across a pixel containing both tissue and dye.
    const t=1/mx(0.05,1-m),a=0.82*h+oK;
    cR=250*exp(-t*(a+0.065*e+0.045*oR+0.12*oY));
    cG=248*exp(-t*(0.65*h+0.245*e+0.38*oR+oK+0.32*oY));
    cB=248*exp(-t*(0.33*h+0.32*e+0.61*oR+oK+0.76*oY));
    if(m){
      const depth=detL(px,3,58)*(vnoise(x/23,y/21,4671)-0.5),
        grain=secDetail?secDetail*speck(x/1.8,y/1.6):0;
      cR=mix(cR,232-24*depth+11*grain,m);
      cG=mix(cG,80-70*depth+23*grain,m);
      cB=mix(cB,57-34*depth+19*grain,m)
    }
    return
  }
  // Weak neutral to straw-colored background. A fixed local orientation
  // field modulates brightness by sin²(2θ), with dim sectors near
  // extinction and a range of green to yellow-green interference colors.
  const ground=mn(1,e+0.18*oR+0.12*oY)/(1+1.9*h);
  cR=7+33*ground;cG=9+30*ground;cB=13+24*ground;
  if(m){
    const w=detL(px,3,64),angle=oFib>-9?2*oFib+1.5*(vnoise(x/21,y/19,4672)-0.5):TAU*vnoise(x/39,y/34,4672),
      q=sin(angle),tint=0.5+w*(vnoise(x/24,y/31,4673)-0.5),
      grain=secDetail?secDetail*speck(x/1.7,y/1.3):0,
      light=m*(0.62+w*0.72*(q*q-0.5)+grain*0.19);
    cR+=light*(31+166*tint);
    cG=mn(255,cG+light*(235-19*tint));
    cB+=light*(124-112*tint)
  }
  oFib=-10
}
