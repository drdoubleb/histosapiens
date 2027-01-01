// ===== midsagittal section of the head and trunk (x: anterior negative, mm; y: vertex 0) =====
// The eye and the breast lie lateral to the midline and are shown in projection, as an atlas plate would.
function spineTable(L){
  const v=[];let s=0;
  const put=(name,h,hd,A,sp,sl,st,cw,fused)=>{v.push({name,s0:s,h,hd,A,sp,sl,st,cw,fused:!!fused});s+=h+hd};
  // Sizes in mm, growing steadily down the column with no jump between regions: body height, disc height, front-to-back depth of the body,
  // spinous process length, its slope and its thickness, and half the width of the canal.
  // The atlas has no body and no disc: its level is held by the dens of C2. It is given in mm as built, outside the scaling below, so that
  // every vertebra beneath it stays exactly where it was before the atlas was added.
  const C1H=17.0000177;put('C1',C1H,0,19.3,0,0,0,7.8);
  put('C2',20,4.5,15.5,17,0.25,9,7.8);
  const csp=[15,15,16,20,27],csl=[0.3,0.3,0.3,0.28,0.2];
  for(let i=3;i<=7;i++){const t=(i-3)/4;put('C'+i,13.5+1.5*t,4.5,15.5+2*t,csp[i-3],csl[i-3],8,7.8)}
  for(let i=1;i<=12;i++){const t=(i-1)/11;put('T'+i,16.5+7*t,4+2.2*t*t,18.5+12.5*t,27-4*t,0.3+0.65*sin(PI*t),7.5+3*t,7.6-0.6*sin(PI*t))}
  for(let i=1;i<=5;i++){const t=(i-1)/4;put('L'+i,25.5+3*t,i<5?8+2.5*t:10,32+3*t,26,0.15,13+4*t,7.8+0.4*t)}
  const sh=[28,24,20,18,16],sA=[30,26,22,18,14];
  for(let i=1;i<=5;i++)put('S'+i,sh[i-1],i<5?1.2:2,sA[i-1],i<5?9:0,0.1,sh[i-1]*0.9,5.5-0.5*i,true);   // S5 has no arch: the canal opens there, at the sacral hiatus
  put('Coccyx',26,0,12.4,0,0,0,2.5,true);
  const f=(L-1-C1H)/(s-C1H);
  for(let i=0;i<v.length;i++){const c=v[i];if(i>0){c.s0=C1H+(c.s0-C1H)*f;c.h*=f;c.hd*=f}
    c.disc=c.fused?'Sacrum and coccyx':c.name+'–'+v[i+1].name+' intervertebral disc';
    c.spMax=mx(c.sp,i>0?v[i-1].sp:0);c.sc=c.s0+c.h/2}
  const idx=new Uint8Array(Math.ceil(L*2)+4);let k=0;
  for(let i=0;i<idx.length;i++){const ss=i/2;while(k<v.length-1&&v[k+1].s0<=ss)k++;idx[i]=k}
  v[0].spMax=v[1].spMax;
  return {v,idx,c1:C1H,cs0:v[v.length-1].s0,at:ss=>v[idx[Math.max(0,Math.min(idx.length-1,(ss*2)|0))]]};
}
function buildSagittal(){
  ORG=[];seedOff=0;
  const body=fitVault(crSpline([[5,0],[-25,4],[-55,18],[-78,40],[-91,68],[-96,92],[-92,108],[-104,128],[-116,145],[-108,153],[-98,155],
    [-102,165],[-98,173.5],[-100,182],[-93,192],[-94.5,205],[-86.5,219.5],[-72,222.5],[-60,223.5],[-54.5,229],[-52,239],[-50.3,250],[-49,262],[-48,290],[-50,312],
    [-62,335],[-80,385],[-88,440],[-90,500],[-93,560],[-98,640],[-100,700],[-98,780],[-92,840],[-90,880],
    [-78,914],[-48,931],[-10,939],[16,941],[40,938],[62,927],[86,902],[97,862],[96,825],
    [100,780],[100,740],[96,690],[96,640],[100,580],[108,520],[112,460],[108,400],[100,340],[88,292],
    [70,258],[66,228],[70,196],[84,160],[90,118],[86,72],[70,34],[40,10]],true,2),22,2,true);
  // (the front of the neck was redrawn when the larynx was moved up: beyond it, distance along the skin is counted as before, so the skin elsewhere is unchanged)
  {const P=body.poly,C=body.cum,at=(X,Y)=>{for(let i=0;i<P.length/2;i++)if(P[i*2]===X&&P[i*2+1]===Y)return C[i];throw new Error('outline point')};
    body.sK=[at(-60,223.5),at(-48,290)-396.14815381523704]}
  // Where which hair grows: the scalp, down to the nape; the sebaceous follicles of the forehead, the nose and, in the female, the ground that
  // the beard covers in the male (upper lip, chin, under the chin); in the male body hair down the chest and belly; coarse hair on the pubis in both; no hair over the clitoral glans
  // or vestibule; body hair on the male perineum; vellus elsewhere. The hairs of the forehead and the eyebrow point up from the root of the nose.
  body.hz=hairZones(body,(sx,X,Y)=>{
    if((Y<72||X>28&&Y<186)&&X>-78)return 3;
    if(X<-84&&Y>96&&Y<106.5)return 6;
    if(X<0&&Y<157)return Y>118?10:5;
    if(X<0&&Y<246)return sx?8:5;
    if(Y<300)return 1;
    if(!sx&&Y>912&&X>-63&&X< -20)return 0;
    if(X<-55&&Y>848)return 4;
    if(Y>895&&X>-55&&X<65)return sx?2:X<-28?4:1;
    if(X<0&&Y<848)return sx?2:1;
    return 1},(X,Y)=>X<-80&&Y<112?1:0,
    (X,Y)=>Y<300?0.85:Y>848&&X<65?0.9:X<0?mix(0.52,0.62,sstep(480,560,Y)):0.66);   // (how many body hairs: fewer on the chest than on the back)
  body.hz.deep={at:(X,Y)=>X>-79&&Y<72||X>28&&Y<190||gSex&&X<-45&&Y>152&&Y<252||X<-50&&Y>843&&Y<932,low:(X,Y)=>{const ft=sagFat(X,Y)*(0.8+0.4*vnoise(X/30,Y/30,541));return scalpZone(X,Y)?scalpLow(X,Y,ft):2300+ft}};
  const B=(name,sh,ct,red)=>add(name,sh,0,(x,y,px,d)=>{bone(x,y,px,-d,ct,red,1,sh)});
  const C=(name,sh)=>add(name,sh,0,(x,y,px,d)=>{cartilage(x,y,px,-d*1000)});
  const hmus=(x,y,px)=>{muscle(x,y,px,1,0)};

  // ---- upper digestive tract as one lumen: mouth, pharynx, oesophagus, stomach ----
  // The mouth, the nasal cavity and the pharynx are one lumen. The nasal cavity opens backwards through the choana into the nasopharynx, above the soft
  // palate: both are lined by respiratory epithelium, and in the roof and back wall of the nasopharynx lies the pharyngeal tonsil. From the level of
  // the palate down, and over the back of the soft palate towards the uvula, the lining is squamous. The back of the tongue carries the lingual tonsil.
  const rOral={name:'Oral cavity',muc:mucSquam,tm:600,tsm:500,tmp:0,tad:0,cut:30,mH:0.21,mE:0.38};
  const rPhar=Object.assign({},rOral,{name:'Pharynx',wf:esophagealWall}),rPhN=Object.assign({},rPhar,{muc:mucSqA});   // (rPhN: where it nears the respiratory lining above)
  const rsN={muc:mucResp,tm:250,tsm:500,tmp:0,tad:0,cut:14,mH:0.09,mE:0.46};
  const rNas=Object.assign({name:'Nasal cavity'},rsN),rNph=Object.assign({},rsN,{name:'Nasopharynx',tsm:900,gl:true,sub:(x,y,px)=>px>=40&&glTh<1&&glands(x,y,px,glTh)});
  // In the roof of the nasal cavity, towards the back, the lining is olfactory: a taller epithelium on a lamina propria that runs down to the bone, with no
  // submucosa. The respiratory mucosa either side takes on that build as it nears the area, so the two meet without a step.
  const rOlf=Object.assign({},rsN,{name:'Nasal cavity',mucName:'Olfactory mucosa',muc:mucOlf,tm:OLTM,tsm:0,cut:60,mH:0.115,mE:0.465}),olf=(X,Y)=>Y<134&&abs(olU(X,Y))<7.4;
  const rOlfQ={tm:250,tsm:OLTM-250,tmp:0,tad:0};   // (what the respiratory wall comes to where it meets the area: its own mucosa, over a submucosa that reaches the bone at the same depth)
  // The front of the nasal cavity is the vestibule, lined by skin with vibrissae and glands, which passes through a stretch of squamous epithelium into
  // the respiratory lining (see mucVest). Its wall eases from the skin's depth to the cavity's own.
  const rVst=Object.assign({},rsN,{name:'Nasal vestibule',muc:mucVest,tm:2100,tsm:400,cut:1e9}),vst=(X,Y)=>X<-86.8||X<-86.2&&vestSide(X,Y);
  const rAd=Object.assign({},rsN,{name:'Pharyngeal tonsil',tm:110,tsm:2600,fA:800,fM:2.6,sub:tonsilSub,mH:0.3,mE:0.36});   // (no crypts: its surface is thrown into pleats)
  const ltCr={P:1900,D:1000,r:62,seed:641};   // the crypts of the lingual tonsil: one to each cluster of follicles
  const rLT=Object.assign({},rOral,{name:'Lingual tonsil',muc:mucSqA,tm:270,tsm:2400,sub:tonsilSub,crypt:ltCr});
  // The upper surface of the tongue, from the front of the mouth back to the soft palate, carries papillae (see mucTongue): its mucosa has no
  // submucosa, and deepens round the circumvallate papilla to hold the trench.
  const rTg={name:'Tongue',lumName:'Oral cavity',muc:mucTongue,tm:700,tsm:0,tmp:0,tad:0,cut:300,mH:0.11,mE:0.495,vil:880,cov:tgCov},rCV=Object.assign({},rTg,{tm:2000});
  const tgM=[[-88,167],[-84,166.8],[-80,164.5],[-76,162],[-70,160],[-62,158.5],[-54,159.3],[-46,161],[-40,164],[-37,166.2],[-36,167.6],[-35,169.45],[-34.5,170.1],[-33,171.9]];
  const tgMid=X=>{let i=1;while(i<tgM.length-1&&X>tgM[i][0])i++;const a=tgM[i-1],b=tgM[i];return a[1]+(b[1]-a[1])*c01((X-a[0])/(b[0]-a[0]))};   // the middle of the mouth's lumen: below it, the tongue's side
  const onTg=(X,Y)=>X>-84.3&&X<-34.5&&Y>tgMid(X),cvX=-39.15,cvY=168.05,cvD=(X,Y)=>abs((X-cvX)*0.894+(Y-cvY)*0.447);   // (cvD: mm along the surface from the middle of the circumvallate papilla)
  const palY=X=>X<-47?152.5:152.5+0.5*(X+47);                // the level of the middle of the palate
  const naso=(X,Y)=>Y<157&&(X>-37||Y<palY(X));               // above the palate and behind it, down to where the lining becomes squamous
  const adW=(X,Y)=>mn(sstep(-34,-30,X),sstep(144,136,Y));    // how far into the pharyngeal tonsil (0.5 at its edge)
  const rEso={name:'Esophagus',muc:mucEso,wf:esophagealWall,sub:esophagealGland,tm:600,tsm:500,tmp:1500,tad:250,fA:450,cut:30,mH:0.21,mE:0.38};
  const rSto={name:'Stomach',muc:mucStomach,tm:1000,tsm:900,tmp:2600,tad:300,fA:2200,cut:40,mH:0.21,mE:0.54};
  const tract=[[-84,164.5],[-76,160],[-62,156.5],[-46,157],[-38,161.5],[-33.5,168],[-31.5,173.5],                 // palate, uvula
    [-28.5,168],[-29.8,160.8],[-33.8,154.5],[-39.5,150.6],[-46,149.3],                                            // the upper side of the soft palate
    [-56,149.1],[-70,149],[-84,149.3],[-97,149],[-93,137],[-85,131.5],[-66,132.5],[-50,128],[-44,125.2],          // nasal cavity: floor, vestibule, roof
    [-38,124.2],[-32,125.6],[-27,127.6],[-22,128.3],[-18.3,131],                                                  // through the choana; roof of the nasopharynx
    [-15.5,145],[-14.5,175],[-14.5,205],[-13.5,232],[-11.5,250],                                                  // posterior pharyngeal wall
    [-10.9,262],[-8.9,300],[-5.3,350],[-2.8,400],[-3.3,450],[-5.8,500],[-11.8,540],[-18.8,562],[-21.5,572],       // oesophagus, posterior wall
    [-21.5,580],[-25,594],[-36,608],[-50,622],[-56,636],[-62,646],[-70,641],[-74.5,626],[-73.5,606],[-63,594],[-46,588],[-33,584],[-27.5,577], // stomach, its back wall clear of the pancreas and vessels
    [-26.5,569],[-23.2,562],[-16.2,540],[-10.2,500],[-7.7,450],[-7.2,400],[-9.7,350],[-13.3,292.38],[-14.46,267],[-14.9,259.5],[-15.03,256.3],   // oesophagus, anterior wall, up to the cricoid
    // From here to the base of the tongue the front of the pharynx is the larynx's (below): this outline runs free in the lumen, clear of its walls,
    // behind the cricoid, over the arytenoids and above the epiglottis, and takes up the wall again on the tongue.
    [-14.85,253.6],[-14.45,250],[-14.6,245.5],[-14.85,241],[-15.05,237],[-15.45,233.8],[-16.2,219.78],[-17,209.46],[-17.9,205],[-18.5,199.65],[-18.7,194.97],[-19.6,192.92],[-22.5,191.65],[-25.4,191.38],[-26.85,190.94],
    [-27.17,190.14],[-26.87,189.24],[-26.3,187.18],[-26,184.8],[-29.5,177],[-35,170.5],[-45,165.5],[-60,160.5],[-76,164],[-84,169.5]];
  const tonsilArc=(X,Y)=>Y>160?Y-177.5:mn(X+32,140-Y);   // (mm inside the region of the lingual or the pharyngeal tonsil)
  const tractMix=(X,Y,r)=>{ // weight of the neighbouring region's wall thickness and folds, so the regions meet without a step
    if(r===rCV){rgQ=rTg;return 0.5*sstep(1.3,2.4,cvD(X,Y))}
    if(r===rTg){const dc=cvD(X,Y);if(dc<3.5){rgQ=rCV;return 0.5*sstep(3.5,2.4,dc)}
      if(X>-36){rgQ=rOral;return 0.5*sstep(-36,-34.5,X)}if(X<-82.8){rgQ=rOral;return 0.5*sstep(-82.8,-84.3,X)}return 0}
    if(r===rOral&&Y>tgMid(X)){if(X>-34.5&&X<-33){rgQ=rTg;return 0.5*sstep(-33,-34.5,X)}if(X<=-84.3&&X>-85.8){rgQ=rTg;return 0.5*sstep(-85.8,-84.3,X)}}
    if(r===rSto){rgQ=rEso;return 0.5*(1-sstep(576,583,Y))}
    if(r===rEso){if(Y>569){rgQ=rSto;return 0.5*sstep(569,576,Y)}if(Y<274){rgQ=rPhar;return 0.5*(1-sstep(267,274,Y))}return 0}
    if(r===rPhar&&Y>260){rgQ=rEso;return 0.5*sstep(260,267,Y)}
    if(r===rNph)glTh=0.5+0.5*mx(mx(sstep(153,156.6,Y),sstep(-35.5,-39,X)),sstep(0,0.45,adW(X,Y)));   // (its glands thin out towards the nasal cavity, the tonsil and the squamous lining)
    if(r===rVst){rgQ=rNas;const w=sstep(-90.5,-87,X);arcD=-86.5-X;esoK=mix(0.14,1,sstep(0,1.8,arcD));return w}   // (the squamous epithelium thins to meet the respiratory, to its height at the line: see mucVest)
    if(r===rNph||r===rNas){if(Y>153&&X>-37){rgQ=rPhar;return 0.5*sstep(153,157,Y)}
      if(r===rNas&&Y<134&&abs(olU(X,Y))<9){rgQ=rOlfQ;return sstep(9,7.4,abs(olU(X,Y)))}
      if(r===rNas){rgQ=rNph;return 0.5*sstep(-43,-39,X)}if(X<-35){rgQ=rNas;return 0.5*(1-sstep(-39,-35,X))}rgQ=rAd;return adW(X,Y)}
    if(r===rAd){arcD=mx(0,tonsilArc(X,Y));rgQ=rNph;return 1-adW(X,Y)}
    if(r===rPhN){arcD=Y-157;esoK=mix(0.24,1,sstep(0,2.5,arcD));rgQ=rNph;return 0.5*(1-sstep(157,161,Y))}   // (the squamous epithelium thins to meet the respiratory)
    if(r===rLT){arcD=tonsilArc(X,Y);esoK=mix(1,0.6,sstep(0,2.5,arcD));rgQ=rPhar;return 0.5*(1-sstep(177.5,181,Y))}
    if((r===rPhar||r===rOral)&&X<-22&&Y>174){rgQ=rLT;return 0.5*sstep(174,177.5,Y)}
    return 0};
  const gut=tubeOrg('Digestive tract',mkShape(crSpline(tract,true,1),6.5,0.55,true,[-92.56,113.83994140625]),'gi',{regMix:tractMix,tonsilArc,
    // Only the anterior face of the short abdominal oesophagus carries peritoneum in this section.
    // Between the hiatus and the cardia the two outer surfaces straddle x = -21.5 mm.
    seroAt:(X,Y,muc)=>muc===mucStomach||Y>550&&X<-21.5,
    reg:(X,Y)=>Y>576?rSto:Y>267?rEso:naso(X,Y)?(X<-39?(vst(X,Y)?rVst:olf(X,Y)?rOlf:rNas):adW(X,Y)>0.5?rAd:rNph):X<-22&&Y>177.5?rLT:onTg(X,Y)?(cvD(X,Y)<2.4?rCV:rTg):X<-33&&Y>152?rOral:Y<165&&X>-37?rPhN:rPhar,   // (the oesophagus begins at the lower border of the cricoid)
    lumN:(X,Y)=>naso(X,Y)?(X<-88.4?'Nasal vestibule':X<-39?'Nasal cavity':'Nasopharynx'):Y<195&&Y>160&&X>-33?'Oropharynx':'',
    ext:4.8,fA:1,fP:7000,tm:600,tsm:500,tmp:0,tad:0});
  // The folds of the oesophagus and stomach, and every pattern that is counted along the wall, stay where they were before the outline was redrawn in the
  // neck, before the nasal cavity became part of it and before the stomach was redrawn: distance along the outline beyond the nose is counted less the length that was added (sK).
  gut.fN=178;gut.fP=7019.452236407868;
  {const P=gut.sh.poly,C=gut.sh.cum,at=(X,Y)=>{for(let i=0;i<P.length/2;i++)if(P[i*2]===X&&P[i*2+1]===Y)return C[i];throw new Error('outline point')};
    const o0=(at(-14.5,175)-179.67980857756385)*1000;gut.sK=[at(-97,149)*1000,o0,at(-26.5,569)*1000,o0-6567.046822771886]}   // (and beyond the stomach, less the 6.6 mm its redrawn outline gave up)
  vsSh=gut.sh;gut.sh.hz=hairZones(gut.sh,(sx,X,Y)=>X<-91&&Y>128&&Y<153?7:0,()=>1);   // the vibrissae
  // The last basal cell on the roof and the floor, aligned to gaps between nuclei.
  vsRoof=6.2*Math.round(sarc(vsSh,-86.48,131.822)*1000/6.2);vsFloor=6.2*Math.round(sarc(vsSh,-86.49,149.43)*1000/6.2);
  tgCV=sAlong(gut,cvX*1000,cvY*1000);tgTip=sAlong(gut,-84000,169500);
  addMucosalSCC(gut,true);
  olG=gut;olT0=sAlong(gut,(-54-0.943*7.4)*1000,(129.41+0.3335*7.4)*1000);olT1=sAlong(gut,(-54+0.943*7.4)*1000,(129.41-0.3335*7.4)*1000);
  // Larynx and trachea, cut in the midline. One outline carries every wall the airway shares with the pharynx: from the base of the tongue down into the
  // vallecula, up the front of the epiglottis, over its tip and down its back into the vestibule; down the front wall past the anterior commissure
  // (where the two vocal folds meet: a midline cut passes between the folds themselves), the cricoid arch and the rings of the trachea; then up the
  // back wall, where the trachea has no cartilage but the trachealis muscle, past the lamina of the cricoid and over the arytenoids, and down behind the
  // cricoid as the front wall of the laryngopharynx. Between those two ends it runs free in the lumen of the pharynx. Regions are told off along the wall.
  const epiC=[[-21.3,195.3],[-22.8,198.31],[-25,201.99],[-27.8,205.74],[-31,209.83],[-34.5,224.58],[-37.3,234.6],[-38.6,236.5]];   // the leaf of the epiglottis, tip to stalk
  const airO=[[-15.45,345],[-14.6,358],[-13.9,370],[-13.35,380],[-13,388],[-13.94,391.5],[-16.5,394.06],[-20,395],[-23.5,394.06],[-26.06,391.5],[-27,388],            // trachea: back wall down, round its end
    [-27.8,380],[-28.9,370],[-30.1,358],[-31.4,345],[-32.5,329.8],[-33.4,315.77],[-34.1,302.91],[-34.45,292.38],[-34.5,284.2],[-34.5,277.18],[-34.45,271.34],[-34.4,266.5],[-34.4,262],  // and up its front wall
    [-34.45,258],[-34.65,254.2],[-35.05,250.8],[-35.55,247.8],[-35.85,245.4],[-35.5,243.5],[-35.35,242.2],[-36,240.7],[-36.4,239.5],[-35.9,238.2],[-35.4,237],        // infraglottic wall, anterior commissure, vestibular folds
    [-34.95,235.6],[-34.2,233.6],[-33.11,227.67],[-29.66,211.35],[-26.39,206.31],[-23.54,202.43],[-21.48,198.63],[-20.11,195.57],[-20.9,194.5],[-22.49,195.04],         // tubercle and back of the epiglottis, its tip
    [-24.02,198.02],[-26.37,201.58],[-28.25,204.03],[-29.55,204.97],[-30.7,203.6],[-30.9,200.65],[-29.9,196.64],[-28.6,193.31],[-27.6,191.26],[-27.17,190.14],             // its front, the vallecula, the base of the tongue
    [-26.62,189.24],[-25.6,188.53],[-23.5,188.21],[-20.5,188.6],[-17.9,189.71],[-16.4,191.53],[-15.9,194.3],[-15.7,199.65],[-15.2,205],[-14.2,213.39],[-13.4,235],[-12.9,243],[-12.6,250],[-12.7,255],[-13.3,258.4],[-14.2,259.3],[-14.6,258.3],   // (free in the pharynx)
    [-15.03,256.3],[-15.35,251],[-15.6,246],[-15.85,241],[-16.05,237],[-16.5,233.8],[-17.25,231.44],[-18.15,230.8],[-19.05,231.76],[-19.75,234],                      // behind the cricoid, over the arytenoids
    [-20.3,237],[-20.55,241],[-20.6,245],[-20.4,251],[-20,259],[-19.7,267],[-19.3,276.02],[-18.9,284.2],[-18.55,292.38],[-17.8,306.42],[-16.9,321.62],[-16.1,334.48]];                  // back wall of larynx and trachea
  const airS=mkShape(crSpline(airO,true,0.4),4,0.25,true),at=(x,y)=>sarc(airS,x,y);   // (at: how far round the outline a point of the wall lies)
  const rs={muc:mucResp,cut:14,mH:0.09,mE:0.46,gl:true,sub:airSub};
  const sq={muc:mucSqA,cut:30,mH:0.21,mE:0.38,tmp:0,tad:0};
  const trM={muc:mucTracheal,mH:0.072,mE:0.421};
  const rTrP=Object.assign({name:'Trachea',tm:250,tsm:700,tmp:600,tad:500,wf:(x,y,px)=>{smusX(x,y,px);gLab='Trachealis muscle'}},rs,trM);
  const rTrA=Object.assign({name:'Trachea',tm:250,tsm:1500,tmp:0,tad:500,ring:true},rs,trM);
  const rInf=Object.assign({name:'Larynx · infraglottic',tm:250,tsm:1100,tmp:0,tad:250},rs);
  const rCom=Object.assign({},sq,{name:'Larynx · anterior commissure',eK:0.42,eEnd:0.45,eTap:1,tm:150,tsm:700,tad:0,cut:14,mH:0.25,mE:0.4});
  const rVes=Object.assign({name:'Larynx · vestibule',tm:250,tsm:1100,tmp:0,tad:250},rs);
  const rEpL=Object.assign({name:'Epiglottis',tm:250,tsm:550,tmp:0,tad:0},rs);
  const rEpS=Object.assign({},sq,{name:'Epiglottis',eK:0.6,eEnd:0.4,eTap:1,tm:300,tsm:500});
  const rVal=Object.assign({},sq,{name:'Vallecula',eK:1,eEnd:0.24,eN:0.6,eTap:2.5,tm:600,tsm:500});
  const rLTa=Object.assign({},sq,{name:'Lingual tonsil',eK:0.6,tm:270,tsm:2400,sub:tonsilSub,crypt:ltCr});
  const rHyp=Object.assign({},sq,{name:'Laryngopharynx',eK:1,eEnd:0.2,eTap:2,tm:600,tsm:500});
  const rPo=Object.assign({name:'Larynx · posterior wall',tm:250,tsm:600,tmp:0,tad:0},rs);
  const ltA=at(-30.85,201.66),ltB=at(-20.5,188.6);
  const air=tubeOrg('Larynx and trachea',airS,'gi',{tonsilArc:(X,Y)=>{const a=sarc(airS,X,Y);return mn(a-ltA,ltB-a)},arcFull:true,blend:1.2,wob:0.3,subW:true,advF:true,sero:false,ext:2.4,tm:600,tsm:500,tmp:0,tad:0,lumN:(X,Y)=>Y>267.3?'Trachea':Y>232.5||X<-21.5&&Y>200?'Larynx':'Pharynx',
    arcs:[{l0:0,r:rTrP},{l0:at(-20,395),r:rTrA},{l0:at(-34.4,267.3),r:rInf},{l0:at(-35.8,244.8),r:rCom},{l0:at(-35.7,241.3),r:rVes},{l0:at(-33.6,230.64),r:rEpL},{l0:at(-25.4,204.93),r:rEpS},
      {l0:at(-29.55,204.97),r:rVal},{l0:ltA,r:rLTa},{l0:ltB,r:rHyp},{l0:at(-20.38,237.6),r:rPo},{l0:at(-19.7,267.3),r:rTrP}]});
  air.cS=at(-34.4,267.3)*1000;   // (the rings are counted from the cricoid, so a gap, not a ring, lies under its lower border)
  // The vestibular and vocal folds lie to either side of this plane. They are shown as they would be seen on the wall beyond it: two pale bands across
  // the cavity, from the commissure in front to the arytenoid behind, with the slit of the ventricle between them. (They go first, to be drawn in the lumen.)
  const beyond=(n,pts,R)=>{const g=NEW(add('Larynx',ST(pts,R,1.2),0,(x,y,px,d)=>{if(sdf(airS,x/1000,y/1000)>-0.05)return false;gLab=n;oE+=0.1*sstep(0,-0.45,d)}));ORG.splice(ORG.indexOf(g),1);ORG.unshift(g)};
  beyond('Vestibular fold (on the wall beyond the section)',[[-35.3,237.1],[-28.5,236.5],[-21.5,236.2]],[1.4,1.9,1.8]);
  beyond('Vocal fold (on the wall beyond the section)',[[-35.4,242.5],[-28.5,242.7],[-21.3,243]],[1.3,2,2.2]);
  // The two lumens are one where they overlap, and each stretch of shared wall belongs to the nearer (see `mrg` in the tube): only in the neck, since
  // lower down trachea and oesophagus run side by side.
  gut.mrg=[air];air.mrg=[gut];gut.join=[airS];air.join=[gut.sh];gut.mrgR=air.mrgR=0;gut.mrgW=air.mrgW=0;gut.mrgB=air.mrgB=[-36000,180000,-8000,261000];
  // The conchae project from the lateral wall, one above another, with the shortest high and posterior.
  // Like the orbit these are shown in section beside the midline. Leave room for cilia in the air between them.
  const concha=(name,X,Y,A,B,angle,sensory=false)=>add(name,EL(X,Y,A,B,angle,2.5,true),0.0065,turbinate,{core:sensory?970:1200,sensory});
  for(const g of [concha('Inferior turbinate',-67,142.5,15,2.4,0.03),concha('Middle turbinate',-62,136.3,12,2,0.05),
    NEW(concha('Superior turbinate',-49.4,131.7,6.4,1.46,-0.15,true))]){ORG.splice(ORG.indexOf(g),1);ORG.unshift(g)}
  seedOff--;   // (the nasal cavity used to be a tube of its own here: keep the seeds of the tubes that follow as they were)
  add('Frontal sinus',EL(-85,93,2.4,6.5,0.1,1,true),0.25,airSinus);
  NEW(add('Sphenoid sinus',EL(-21,118.5,6,3.4,0.1,1,true),0.25,airSinus));

  // ---- teeth, larynx, neck ----
  // A tooth: its outline, its incisal edge, its apex, and how far from the edge its neck lies (mm). (The edge is ex,ey and not x0,y0: every organ is
  // given those for its bounding box.) Its pulp is laid out here from the outline: at each level the tooth's two edges are found, and the pulp is
  // given the middle and a share of the width, from a rounded horn in the crown down to a narrow canal that runs out through the apex.
  const toothAt=(name,poly,ex,ey,ax,ay,crown)=>{const L=hyp(ax-ex,ay-ey),ux=(ax-ex)/L,uy=(ay-ey)/L,o=add(name,mkShape(crSpline(poly,true,0.12),1.5,0.05,true),1.1,tooth,{ex,ey,ux,uy,L,crown});
    const hs=0.36*crown,n=Math.ceil((L+1.5-hs)/0.02)+2,c=new Float32Array(n),r=new Float32Array(n),at=(t,a)=>sdf(o.sh,ex+ux*t-uy*a,ey+uy*t+ux*a),
      edge=(t,a,b)=>{for(let i=0;i<10;i++){const m=(a+b)/2;if(at(t,m)<0)a=m;else b=m}return (a+b)/2};   // (a inside the tooth, b outside)
    for(let k=0;k<n;k++){const t=hs+k*0.02;let a0=1e9,a1=-1e9;
      for(let a=-6;a<=6;a+=0.05)if(at(t,a)<0){if(a<a0)a0=a;a1=a}
      if(a0>a1){c[k]=k?c[k-1]:0;r[k]=0}else{a0=edge(t,a0,a0-0.05);a1=edge(t,a1,a1+0.05);c[k]=(a0+a1)/2;r[k]=(a1-a0)/2}}
    const box=(v)=>{const w=new Float32Array(n);for(let k=0;k<n;k++){let m=0,q=0;for(let j=k-8;j<=k+8;j++)if(j>=0&&j<n){m+=v[j];q++}w[k]=m/q}return w};
    o.hs=hs;o.pc=box(box(c));const hw=box(box(r));o.pr=r;
    for(let k=0;k<n;k++){const t=hs+k*0.02,f=mn(1,(t-hs)/(0.5*crown)),sh=t<crown?0.42*(0.1+0.9*f*(2-f)):mix(0.42,0.27,sstep(crown,L,t));r[k]=t<crown?hw[k]*sh:sMax(mix(0.095,0.06,sstep(L-1.6,L-0.2,t)),hw[k]*sh,0.05)}
    o.sa=sarc(o.sh,ax+ux,ay+uy)*1000;   // (where on its outline the apex lies)
    return o};
  const tUp=toothAt('Upper central incisor',[[-92,172.8],[-90,170],[-88.5,164],[-86.3,158],[-85.55,155],[-85.25,153.6],[-85.45,152.6],[-86.05,152.1],[-86.75,152.4],[-87.35,153.4],[-88.15,154.8],[-89.5,157],[-93,163.5],[-93.5,169.5]],-92.2,172.3,-86,152,9.5);
  const tLo=toothAt('Lower central incisor',[[-91,173.6],[-93,177],[-92.5,184],[-90.3,191],[-88.9,195],[-88.4,196.6],[-88.05,197.4],[-87.5,197.72],[-87,197.3],[-86.92,196.4],[-87.15,194.5],[-87.8,189.5],[-88.6,181.5],[-89.6,175.2]],-91.3,174,-87.4,197,9);
  // The skeleton of the larynx in the midline, and what fills it. In front: the leaf of the epiglottis on its stalk, the hyoid, the thyroid cartilage at its
  // angle, the arch of the cricoid, and the membranes between them, with the pad of fat that lies in front of the epiglottis. Behind: the tall lamina of the
  // cricoid, and above it the muscle that runs from one arytenoid to the other, here cut across.
  const lig=(n,pts,R,a)=>NEW(add('Larynx',ST(pts,R,1,true),0,(x,y,px,d,o)=>{gLab=n;fibroD(x,y,px,a||0.78,o,-d*1000)}));
  add('Epiglottis',mkShape(strokeP(epiC,[0.55,0.8,0.95,1,1,0.95,0.75,0.5],0.5),1,0.12),0,elasticCartilage);
  C('Thyroid cartilage',mkShape(strokeP([[-41.4,233.2],[-40.6,239],[-39.9,244.5],[-39.3,249.3]],[1.2,1.35,1.35,1.2],0.6),1,0.12));
  C('Cricoid cartilage',EL(-36.8,262.2,1.45,3.6,0,1));
  B('Hyoid bone',EL(-38,210.2,4,2.8,0,1.5),0.7,0.3);
  addGravesIsthmus(add('Thyroid (isthmus)',EL(-39.3,280.11,2.3,6.5,0.05,2),0,thyroid));   // over the second to fourth rings
  NEW(C('Cricoid cartilage',mkShape(strokeP([[-18.2,246.3],[-18,253],[-17.6,260],[-17.3,266]],[1.6,1.65,1.65,1.2],0.6),1,0.12)));
  NEW(add('Larynx',mkShape(strokeP([[-18.2,235.3],[-18.25,240],[-18.3,245.2]],[1,1.55,1.65],0.5),1,0.12),0,(x,y,px,d)=>{
    if(d>-0.12){gLab='Perimysium';fibro(x,y,px,0.5,605);return}muscleX(x,y,px);gLab='Transverse arytenoid muscle'}));
  lig('Hyoepiglottic ligament',[[-35.2,208.94],[-32.5,207.75],[-30.1,206.93]],0.45);
  lig('Thyrohyoid membrane',[[-39.4,212.7],[-40.4,220],[-41.2,227],[-41.5,232.3]],0.4);
  lig('Cricothyroid ligament',[[-39.2,250.3],[-38.1,254.5],[-37,258.8]],0.5);
  lig('Anterior commissure tendon',[[-36.2,242.7],[-37.5,242.9],[-38.9,243.2]],[0.95,0.7,0.6],0.62);   // where the two vocal ligaments reach the cartilage
  lig('Thyroepiglottic ligament',[[-38.3,236.2],[-39.05,237.3],[-39.7,238.3]],0.38);
  NEW(add('Larynx',SP([[-29.9,206.63],[-33.5,207.45],[-36,209.46],[-38.5,219.78],[-41,226.17],[-41.2,235],[-40.3,238.6],[-38.9,238.8],[-36.8,236.4],[-34.4,232.56],[-31.8,219.78],[-29.4,209.46],[-28.4,207.45]],1),0,
    (x,y,px)=>{fatLob(x,y,px);if(gLab==='Adipose tissue')gLab='Pre-epiglottic fat'}));
  // (whatever of the larynx is none of these is loose connective tissue, which also runs on down between trachea and oesophagus)
  const loose=(x,y,px)=>{gLab='Loose connective tissue';fibro(x,y,px,0.42,613)};
  NEW(add('Larynx',SP([[-42.8,229.37],[-42.3,239],[-41.6,245],[-40.8,250.6],[-39.2,254.5],[-38.5,258.5],[-38.5,263],[-38.3,266.4],[-36.9,268.4],[-33,269.7],[-27,270.17],[-21,269.94],[-17.6,269.7],[-14.5,268.4],[-13,262],[-12.8,251],[-13.2,237],[-14.2,213.39],
    [-17,203.66],[-20,202.66],[-25.6,204.53],[-29.6,204.73],[-31.6,206.49],[-34.2,207.15],[-36.3,208.12],[-39.5,208.86],[-42.2,209.9],[-42.6,219.78]],1),0,loose));
  NEW(add('Trachea',ST([[-17.55,267],[-16.35,292.38],[-14.95,321.62],[-13.2,345],[-11.9,365],[-10.9,382]],0.55,1),0,loose));
  // ---- brain ----
  const pitO=add('Pituitary gland',EL(-13.5,111.8,5,3.6,0,2),0,pituitary,{cx:-13.5,cy:111.8});   // in its sella in the sphenoid, in front of the brainstem
  pitFX=-10300;pitFY=97500;
  add('Pituitary stalk',ST([[-13.2,108.4],[-11,100.5]],0.8,1),0,(x,y,px)=>{neuroHyp(x,y,px);if(gLab==='Pars nervosa')gLab='Infundibulum'});
  // Midline structures. Under the corpus callosum the septum pellucidum, seen flat, down to the fornix, which arches back over the thalamus and forward and
  // down in front of it to the mammillary body. Below the thalamus the hypothalamus, with the optic chiasm in front and the infundibulum beneath; behind
  // it the pineal gland and the posterior commissure. The aqueduct runs down through the midbrain to the tent of the fourth ventricle.
  seedOff--;   // (one organ that used to stand here, a slit of lateral ventricle, is gone: keep the seeds of the tubes that follow as they were)
  const wmS=n=>(x,y,px)=>{whiteM(x,y,px);gLab=n},gmS=n=>(x,y,px)=>{cortexG(x,y,px,1200);if(gLab==='Cerebral cortex')gLab=n;else if(gLab==='Pyramidal neuron')gLab='Neuron'};
  // The free faces of the callosum, fornix and stalk meet pia. The
  // septum and the forniceal commissure meet the callosum directly.
  const wet=(x,y)=>sdf(cerP.pia,x/1000,y/1000)>0,
    lined=(f,covered)=>(x,y,px,d,o)=>{if(d>-0.022&&px<CELL_PX)cellEdge=true;if(d>-0.017&&wet(x,y)&&(!covered||sdf(covered,x/1000,y/1000)>0)&&piaSheet(x,y,px,-1000*d,12,0,1,0,o.sh))return;f(x,y,px,d,o)};
  // The crest is shared with the callosal sulcus. A thin rostrum curls
  // back from the genu. The splenium turns down towards the pineal recess.
  const crest=[[-23,83.2],[-31,83.5],[-37,81.3],[-40.9,77],[-41.5,72],[-39.4,66.4],[-34.1,61.9],[-26,58.4],
    [-16,56.4],[-6,55.2],[4,55.5],[14,57.3],[23,58.8],[29.3,61.8],[32.9,67.3],[34,73.1],[32.7,77.1],[29.4,79.1]],
    callosum=mkShape(crSpline([...crest,[25.9,79.1],[23.3,77.1],[22.3,73],[20.5,69.2],[15,65.9],[6,63.5],[-3,62.8],[-14,63.8],
      [-23,66.1],[-30.1,69.9],[-32,74.6],[-29.7,78.1],[-22,80.3],[-18.6,81.7]],true,0.45),1,0.14);
  // The two crura leave the plane behind the body. The short bridge
  // linking them lies against the underside of the splenium. Anteriorly
  // the paired columns diverge behind the anterior commissure.
  const fornix=mkShape(crSpline([[-10.5,84],[-11.4,78],[-9.9,72.9],[-6.2,69.55],[-1,67.1],[6,65.5],[12,64.9],[16,65.35],
    [21,66.6],[25.7,72],[27.6,77.2],[25.7,79],[23,77.85],[18.5,73.1],[13.6,70.25],[8.2,69.5],[2,70.4],
    [-3.4,72.1],[-6.45,75.85],[-8.8,80.2],[-9.3,84.2],[-9.8,85.4]],true,0.35),1,0.1);
  add('Corpus callosum',callosum,0,lined((x,y,px)=>{whiteM(x,y,px);oE+=0.2*(1+0.3*(vnoise(x/60,y/7,582)-0.5)*det(px,2,14));if(gLab==='White matter')gLab='Commissural fibres'},fornix));
  // Lower leaf of the tela above the ventricular plexus. The narrow
  // space between the leaves opens posteriorly into the cistern.
  const roof3=[[-6.4,75.3],[-3,73],[2,71.65],[7,71.15],[11.5,71.55],[15,73.4]],
    tela3=mkShape(strokeP(roof3,0.1,0.22),1,0.06);
  NEW(add('Choroid plexus',ST(roof3.map(([x,y])=>[x,y+0.65]),0.7,2),0,(x,y,px,d,o)=>sdf(third,x/1000,y/1000)>0?false:choroid(x,y,px,d,o),{at:tela3}));
  NEW(add('Tela choroidea',tela3,0,(x,y,px)=>{gLab='Loose connective tissue';fibro(x,y,px,0.6,583)}));
  NEW(add('Anterior commissure',EL(-12.5,86,1.3,1.6,0,2),0,wmS('Commissural fibres')));
  NEW(add('Optic chiasm',EL(-17.6,101.6,2.6,1.4,-0.3,2),0,wmS('Optic nerve fibres')));
  NEW(add('Mammillary body',EL(0.5,100.6,2,2,0,2),0,deepGrey,{k:3}));
  // At the midline the interthalamic adhesion bridges the third ventricle.
  // Recesses point towards the chiasm, the infundibulum and the pineal.
  const adhesion=gmS('Interthalamic adhesion');
  add('Thalamus',SP([[-3,80.1],[-1.2,77.6],[2.8,76.1],[7.1,75.9],[10.1,77.2],[10.4,80.1],[8.8,82.6],[5.2,84.4],[0.2,85],[-2.6,83.4]],2,true),0,
    (x,y,px,d,o)=>{
      if(d>-0.012)return ependyma(px,-1000*d,ependymaS(o.sh,x,y));
      if(d>-0.022&&px<CELL_PX)cellEdge=true;
      if(px<14&&d>-0.04&&nearCell(x,y)&&sdf(o.sh,ncX/1000,ncY/1000)>-0.026)cxNo=1;
      adhesion(x,y,px);cxNo=0
    });
  const aqueduct=ST([[17.6,90],[20.35,93.5],[24.1,99.5],[26,105.25]],0.5,2,true);
  const third=mkShape(crSpline([[-8.7,77.8],...roof3.map(([x,y])=>[x,y+0.05]),
    [15.65,74.4],[15.6,77.6],[16.1,79.9],[19.1,82.1],[18.4,82.5],[15.8,82.4],[15.7,84.2],[18.8,85.65],[18.1,86.3],[15.5,86.6],
    [15.45,88.15],[17.2,88.9],[17.98,89.7],[18.04,90.18],[17.6,90.49],[17.18,90.27],[16.6,89.8],[13.6,89.3],[8,90],[2.5,91.9],
    [-3,93.6],[-8,95.6],[-10.4,97.4],[-10.9,99.25],[-11.5,98.85],[-12.2,96.7],[-14.3,96.5],[-16.2,98],[-15.7,96.3],
    [-12.8,92.4],[-9.8,87.6],[-9.2,82.8]],true,0.2),2,0.09,true);
  NEW(add('Third ventricle',third,0.022,(x,y,px,d,o)=>{
    if(y>88800&&sdf(aqueduct,x/1000,y/1000)<mx(0,d))return false;
    return ventricle(x,y,px,d,o)},{lum:'Third ventricle'}));
  NEW(add('Fornix',fornix,0,lined((x,y,px)=>{
    whiteM(x,y,px);
    if(x>17800&&gLab==='White matter')gLab='Forniceal commissure'
  })));
  NEW(add('Septum pellucidum',SP([[-35,72],[-29,64],[-15,61],[2,59],[16,63.9],[11,66.2],[-2,69.1],[-5,71],[-10.1,77.2],[-12.2,81.8],[-21,82],[-32,78]],1),0,
    (x,y,px)=>{cortexG(x,y,px,100);gLab='Glial sheet'}));
  NEW(add('Tela choroidea',third,0.15,(x,y,px)=>{
    if(x<14600||y>82400)return false;
    gLab='Loose connective tissue';fibro(x,y,px,0.6,583)}));
  const hypo=NEW(add('Hypothalamus',SP([[-15.5,80],[-4,80],[4.5,84],[5.5,94],[1,101.5],[-8,103],[-14.5,102.5],[-16.8,94],[-16.8,86]],2),0,deepGrey,{k:3,fornix}));
  const pinealO=NEW(add('Pineal gland',EL(22.5,86,3,2.2,0.4,2),0,pineal));
  NEW(add('Posterior commissure',EL(17.2,88,1,1.1,0,2),0,wmS('Commissural fibres')));
  // The floor of the fourth ventricle narrows at the obex into the central
  // canal. Keep both junctions open, with ependyma on the banks only.
  const fourth=mkShape(crSpline([[25.9,104.8],[26.5,105.15],[29,110.4],[32.8,116.2],[36.5,120],[33,122.7],[29.4,126.8],[25.5,131.5],
    [21.7,134],[18.8,136.2],[16.8,137.9],[16.25,138.7],[16.12,139.6],[15.88,139.6],[15.95,138.4],
    [16.5,137.3],[18.6,135],[21.1,132.1],[23.4,128.5],[25.5,123.5],[26.35,118],[26.15,111.8],[25.7,107.5],[25.55,105.6]],true,0.25),0.5,0.1,true);
  NEW(add('Cerebral aqueduct',aqueduct,0.022,(x,y,px,d,o)=>{
    if(y>104000&&sdf(fourth,x/1000,y/1000)<d)return false;
    return ventricle(x,y,px,d,o)},{lum:'Cerebral aqueduct'}));
  const med=addMedulloblastoma();
  // The tela ends just beyond the plexus. Between its free edge and
  // the dorsal medulla the median aperture opens into the cisterna magna.
  const tela4=ST([[36.6,120],[35.75,120.98],[33.1,122.8],[29.55,126.92],[27.92,129.03],[27.12,130.37]],0.51,1.5);
  NEW(add('Choroid plexus',ST([[31.32,123.61],[28.65,126.4],[26.41,129.15]],1.05,1.5),0,choroid,{at:fourth,inward:true}));
  NEW(add('Superior medullary velum',ST([[26.75,105.05],[29.3,110.2],[33.1,115.9],[36.6,120]],0.49,1.5),0,(x,y,px,d,o)=>{
    const v=sdf(fourth,x/1000,y/1000);if(v<0.016)return false;
    if((v<0.026||d>-0.022)&&px<CELL_PX)cellEdge=true;
    if(d>-0.017&&v>0.3&&sdf(bsO.sh,x/1000,y/1000)>0&&piaSheet(x,y,px,-1000*d,12,0,1,0,o.sh))return;
    whiteM(x,y,px);gLab='White matter'}));
  NEW(add('Inferior medullary velum',tela4,0,(x,y,px)=>{
    if(sdf(fourth,x/1000,y/1000)<0.016)return false;
    gLab='Tela choroidea';fibro(x,y,px,0.6,583)}));
  add('Fourth ventricle',fourth,0.026,(x,y,px,d,o)=>{
    // Only the banks carry ependyma. Mark the last 0.4 mm of fluid
    // for the probe and let the subarachnoid space meet it directly.
    if(y>129000&&x>22000&&d>-0.4&&sdf(tela4,x/1000,y/1000)>mx(0,-d)&&sdf(bsO.sh,x/1000,y/1000)>mx(0,-d)){
      if(d>=0)return false;
      gOrg='Foramen of Magendie';gLab='Cerebrospinal fluid';return
    }
    // The canal is narrower than the outline grid. Taper the terminal
    // half-millimetre analytically to its 50 µm radius at the join.
    if(y>139500)return false;
    if(y>138500){
      d=mx(d,(abs(x-16000)-50-290*sstep(139500,138500,y))/1000);
      if(d>0.026)return false}
    return ventricle(x,y,px,d,o)},{lum:'Fourth ventricle',tall:16});
  // The pons projects in front of the peduncles and overhangs the medulla.
  // Behind the aqueduct the superior and inferior colliculi occupy about 13 mm.
  const bsO=add('Brainstem',SP([[5.2,89.6],[4.4,95.1],[5.5,99.3],[7.5,103.7],[4.4,105.8],[1.85,109.3],[1.2,113.7],[2.3,118.8],[5.2,124.5],[8.7,127.8],[10.2,128.6],
    [9.5,131.6],[9.35,135],[9.8,141],[10.3,147],[10.4,151],[10.4,155],[10.4,159],[10.4,163],[21.6,163],[21.6,159],[21.6,155],[21.6,151],[21.7,147],
    [22.5,142],[23.5,137],[23.9,134.6],[23.75,133.55],[23.5,133.2],[23.22,133.11],[22.7,133.24],[22.5,132],[24.4,128],[26.2,125],
    [26.9,118],[26.65,111.5],[26.9,107],[29.1,104.4],[30,102],[29.4,99.7],[27.5,98.2],
    [26.85,95.2],[25,92.3],[22.1,90.55],[19.2,89.7],[12,89]],2),0,brainstem,{sag:true});
  // The commissures run in the two lips of the pineal recess. Between
  // them a glial bridge follows its blind end into the base of the gland.
  const stalk=lined((x,y,px)=>{
    const t=y-85600,r=x-17900-0.00084*t*t;
    // Keep the same glial lattice across the bundles and the bridge,
    // leaving whole nuclei on the stalk side of the attachment.
    if(px<6&&sdf(pinealO.sh,x/1000,y/1000)<0.01&&piaUnder(x,y,0)&&sdf(pinealO.sh,(x-vDx)/1000,(y-vDy)/1000)<0.005){
      oE+=WME;oH+=WMH
    }else whiteM(x,y,px);
    if(r>0){
      gOrg='Pineal stalk';gLab='Glial tissue';
      oE-=0.08*sstep(0,500,r)
    }else gLab='Commissural fibres'
  });
  const stalkO=NEW(add('Habenular commissure',SP([[14.5,82.2],[18.9,82.1],[20.8,82.9],[21.7,84.3],[22,85.6],[20.6,87.6],
    [19.3,88.1],[19.6,89.45],[21.1,90.3],[20.1,91],[18.5,91.4],[14.5,91]],1),0,
    (x,y,px,d,o)=>{if(y>85600)gOrg='Posterior commissure';stalk(x,y,px,d,o)}));
  pinealO.stalk=stalkO.sh;
  S.nigS=bsO;
  bsO.stalk=stalkO.sh;bsO.hypothalamus=hypo.sh;
  // The vermis, cut in the midline: it lies on the two medullary vela in front, with the fastigium of the fourth ventricle between them, under the
  // tentorium above, and clear of the occipital bone behind and below, where the cisterna magna lies. Its folia fan out from the white core behind the fastigium.
  // The anterior lobe climbs behind the superior medullary velum and the colliculi, a few millimetres of fluid between, with its crown (the culmen) near the notch.
  // The inferior lobules round off separately at the mouths of the
  // fissures. Preserve the culmen and the white core behind the ventricle.
  const vermis=crSpline([[31.4,110.8],[33.8,114.7],[38.3,119.8],[35.3,123],[30.9,128.2],[28.2,132.6],[28.7,137.6],[30.4,139.5],
    [32.5,142.8],[36.2,145.3],[39.7,145.1],[44.3,147],[48,147.4],[52,146.6],[56.4,146.3],[61.8,143.4],[68.5,137.4],
    [72.5,127.8],[72.8,121.4],[69.1,116.7],[60,109.4],[50,101.5],[42,95.4],
    [37.5,93],[34.1,93.5],[31.8,96.4],[32.4,101.6],[31.2,105.2],[30.6,108.1]],true,0.35);
  med.vermis=add('Cerebellum',mkShape(vermis,1,0.15),0,cerebellum,cerebellarFolds(vermis,[
    [[29.2,108],[34.8,109.9],[38.2,112.3],[41.1,117.2]],
    [[30.6,100.7],[35.6,102.5],[39.4,105.8],[42.2,110.2]],
    [[37.7,91.4],[39.2,97.5],[42.5,102.5],[45.3,109],[45.5,114]],
    [[46.2,96.6],[46,102.4],[48,108.4],[49.1,114],[48.2,118.1]],
    // Primary fissure between the culmen and declive. The posterior
    // branches turn from the tentorial surface onto the inferior one.
    [[55.5,103.4],[54.1,109.2],[52.6,116],[48.1,122.3]],
    [[63.6,109.8],[60.2,114.3],[55.5,119.5],[52.9,123.1]],
    [[71.1,115.4],[65.3,120.2],[60,123.4],[54.7,125.8],[48.4,126.9]],
    [[74.6,123.2],[68.1,126.1],[63.3,128.7],[58.1,130.1]],
    [[71.7,134],[64.3,133.7],[57.6,133.4],[51.3,131.6],[48,130.6]],
    [[63.7,146.5],[59.5,139.6],[53.1,136.4],[49.7,134.3]],
    [[52.2,150.5],[50.5,142.3],[46.7,137.4],[44,131]],
    [[39.4,149.4],[40.5,141.5],[39.5,136.7],[40.4,130.4]],
    [[28.6,140.3],[34,137.4],[36.1,134]],
    [[27.6,131.8],[32.2,132.4],[36,130.7],[38,127.5]]
  ],true));
  // The paired internal veins approach from either side of the section.
  // The common trunk comes into the plane obliquely over the pineal,
  // curves under the splenium, then joins the sinus in the tentorium.
  const outflow=crSpline([[22.8,81.6],[23.35,80.95],[25.5,80.37],[28.4,80.1],[31,80.55],[33.6,81.97],
    [36.65,86.15],[40.53,89.37],[44.46,92.52],[54.53,100.12],[64.63,107.8],[77.2,117.6],[77.7,118.5],[77.4,119.5],[76.6,119.85],[75.6,119.5],
    [63.37,109.4],[53.47,101.48],[43.54,93.68],[39.47,90.73],[35.35,87.85],[32,85.18],[30,84.28],[27.9,83.95],[25.5,83.5],[23.45,82.6]],true,0.2);
  NEW(add('Great cerebral vein',mkShape(outflow,0.8,0.13,true),0.42,galenicOutflow,{mouth:35600,w:60}));
  const cer=crSpline([[0,11.4],[-37.2,19.5],[-63,46],[-76,76],[-71,92],[-48,97],[-24,102],[-14,104],[-6,102],[0.8,101],[4.8,96.3],[9,96],
    [19,99],[27,97],[30.4,90],[33.4,84.9],[37,84.5],[45,91.25],[55.3,99.15],[65.6,107.15],[73.8,113.2],[77,111.1],[79.6,89],[71.7,47],[45.1,19.6]],true,1.2);
  // Close the frontal convexity towards the dura, keeping the lower
  // surface over the cribriform plate in place.
  for(let i=0;i<cer.length;i+=2)if(cer[i]<-45)cer[i]-=1.65*sstep(-45,-62,cer[i])*sstep(76,60,cer[i+1]);
  // Follow the undersurface of the fornix into the velum interpositum.
  // The remainder of the front border is buried under the posterior third
  // ventricle and tectum. Only the back wall meets the occipital cortex.
  const cistern=mkShape(crSpline([[-7.6,74.1],[-3.5,70.7],[5,67.8],[12,68.5],[18,71.1],[23,75],[28,77.4],
    [31.8,78.3],[34.4,79.6],[36.5,82.1],[38.8,86.6],[36,88],[36,96],[36,106],[33,113],[25,110],[24,101],
    [20,94],[17,89],[15,85],[13.6,81],[13.4,76],[10,74.4],[5,73.1],[0,73.9],[-6,76.2]],true,0.35),6,0.16);
  const scl=[
    sulcus(crest,0.82),
    // Cingulate sulcus and ascending marginal branch, just behind the
    // paracentral lobule. Its anterior edge is the short paracentral sulcus.
    sulcus([[-28,91],[-41,86],[-49,80],[-52,69],[-47,56],[-38,49],[-26,44],[-17,41],[-8,41],[0,38.5],[10,40],[17,38],[19,31],[17,19],[20,10]],radS([0.31,0.56,0.42,0.56,0.4,1.1])),
    // The parieto-occipital and calcarine sulci meet behind and below
    // the splenium. The cuneus lies above their fork, the lingual gyrus below.
    sulcus([[56,27],[53,40.5],[49,47.5],[50.5,61],[46,74.5]],radS([1.18,0.62,0.46,0.65])),
    sulcus([[35.8,82.5],[40.2,80.4],[46,74.5],[55,79],[63,82],[71,81.5],[81,85]],radS([0.31,0.54,0.45,0.45,0.48,1])),
    sulcus([[-8,41],[-11,34],[-9.5,27]],radS([0.53,0.31])),
    sulcus([[5,10],[4,16],[7.5,19],[8,24],[5,29]],radS([1.1,0.6,0.32])),   // medial end of the central sulcus
    // Medial frontal and orbital folds, including a segment of paracingulate sulcus.
    sulcus([[-61,65],[-58,53],[-54.5,47.5],[-47,42],[-39,39]],radS([0.25,0.48,0.33])),
    sulcus([[-21,10],[-17.5,19],[-18.5,25],[-22,33]],radS([1.05,0.57,0.24])),
    sulcus([[-33,16],[-32,25],[-26,28.2]],radS([1.22,0.55,0.35])),
    sulcus([[-51,24],[-45,33],[-39,32],[-36,33]],radS([1,0.54,0.24])),
    sulcus([[-66,41],[-59,44],[-54.5,47.5]],radS([0.94,0.42,0.31])),
    sulcus([[-75,55],[-68,61],[-69,68],[-65,72],[-54,79.5]],radS([1.2,0.36,0.57,0.25])),
    sulcus([[-79,76],[-70,78],[-65,85]],radS([0.95,0.52,0.34])),
    sulcus([[-57,100],[-55,90],[-48,85],[-43,85]],radS([1.05,0.52,0.41,0.24])),
    sulcus([[-42,100],[-37,93],[-29,91],[-25,85]],radS([1,0.39,0.52,0.23])),
    // Subparietal sulcus below the precuneus, with its ascending branches.
    sulcus([[17,38],[22,42],[29,42],[33,48],[40,52],[42,56.5]],radS([0.29,0.45,0.27])),
    sulcus([[29,42],[30,33.5],[28.5,23.5]],radS([0.43,0.29])),
    sulcus([[41,15],[39,27],[42,32.5],[40,40]],radS([1.16,0.62,0.3])),
    // Occipital and basal folds.
    sulcus([[72,42],[62,47],[60,54],[56,58]],radS([0.86,0.52,0.32])),
    sulcus([[79,65],[70,62],[67.8,59],[62,58]],radS([1,0.54,0.28])),
    sulcus([[81,94],[72,92.5],[64,94],[58,90.5],[53,87]],radS([1.1,0.5,0.4,0.5,0.27])),
    sulcus([[57,105],[60,100.5],[65,99.5]],radS([1.1,0.5,0.28])),
    sulcus([[80,104],[74.5,104.5],[70,107.5]],radS([1.1,0.5,0.28])),
    cistern];
  // ---- eye and orbit (projected from the orbit onto the midline) ----
  {const cx=-73,cy=118,R=12,p=[];for(let i=0;i<200;i++){const th=i/200*TAU-PI,at=abs(th),r=R+(at<0.72?1.3*Math.pow(cos(at/0.72*PI/2),2):0);p.push(cx-r*cos(th),cy+r*sin(th))}
    add('Eye',mkShape(p,3,0.12),0,eye,{cx,cy,R});}
  // The lids, and the conjunctival sac behind them. Their outline is the air in front of the eye: between the lids, and in the cleft between them and the
  // side of the nose (which in this projection lies in front of them). The lacrimal gland lies above, under the roof of the orbit.
  {const cx=-73,cy=118,P=(th,r)=>[cx-r*cos(th),cy+r*sin(th)],F=th=>P(th,elRs(th)+0.3+elT(th)),p=[];
    p.push(P(ELU,elRs(ELU)+0.05),P(ELU,elRs(ELU)+1.2),P(ELU-0.01,elRs(ELU)+2.3),F(ELU-0.035));   // the upper lid's margin, from the eye forwards
    for(const th of [-0.44,-0.52,-0.6,-0.68])p.push(F(th));                                     // up the front of the upper lid
    p.push([-84.75,108.25],[-85.4,108.6],[-86.7,110.3],[-88.2,113],[-89.4,116],[-90,119.5],[-89.9,123],[-88.8,125.9],[-87,127.6],[-85.4,128.05]);   // down the side of the nose
    for(const th of [0.7,0.64,0.57])p.push(F(th));                                              // up the front of the lower lid
    p.push(F(ELL+0.035),P(ELL+0.01,elRs(ELL)+2.1),P(ELL,elRs(ELL)+1.1),P(ELL,elRs(ELL)+0.05));  // its margin, back to the eye
    for(let th=0.42;th>-0.3;th-=0.07)p.push(P(th,elRs(th)));                                    // and up over the cornea
    NEW(add('Eyelid',mkShape(crSpline(p,true,0.25),7,0.1,true),6.2,eyelid,{cx,cy}));}
  NEW(add('Lacrimal gland',EL(-85.4,106.05,3,1.15,0.2,2),0,lacrimal,{muc:0,fat:0}));
  retinalSetup();
  // Follow the projected nerve through the optic canal to the chiasm.
  // The chiasm covers its posterior end and the globe covers the front.
  const opAxis=[[-63,118],[-61,118],[-58,118],[-55,117.83],[-50,117],[-41,114.5],[-35,111.4],[-28,106.5],[-23.5,104],[-18,101.8]];
  const opO=add('Optic nerve',ST(opAxis,2.4,1.5),0,opticNerve,{cv:mkCurve(crSpline([[-66,118],...opAxis,[-14,100.6]],false,0.35),3.5,0.18)});
  // Retain the frontal pole's sampling grid by the olfactory bulbs.
  // The Naegleria case follows this same pial surface.
  const cerS=mkShape(cer,6,0.7,false,[-83.84387755102041,5.6]),
    cerP={pia:foldedPia(cer,scl,[-82.76387755102041,6.68]),calc:scl[3]};
  ngPia=cerP.pia;bsO.forebrain=cerP.pia;
  // (what else the vessels of the cerebral surface keep clear of: the callosum, the brainstem, and the tentorium with its sinus)
  S.lmS=[[callosum,0],[bsO.sh,0],[ORG.find(o=>o.name==='Great cerebral vein').sh,0.62],[med.vermis.sh,0]];
  NEW(add('Quadrigeminal cistern',cistern,0,(x,y,px)=>{if(y>109000||!wet(x,y))return false;if(x<15600)gOrg='Velum interpositum';csf(x,y,px)}));
  NEW(add('Cerebrum',cerS,0,ngCerebrum,Object.assign({path:'naegleria'},cerP)));
  NEW(add('Cerebrum',cerS,0,bmCerebrum,Object.assign({path:'bacterial-meningitis'},cerP)));
  add('Cerebrum',cerS,0,cerebrum,cerP);
  // The recti narrow to flat tendons and follow the globe past its equator to
  // insert into the sclera. Carry the fibre coordinates beyond both end caps.
  function rectus(name,path){
    const [x,y]=path[0],[u,v]=path[1],[a,b]=path[path.length-2],[c,d]=path[path.length-1];
    const axis=crSpline([[2*x-u,2*y-v],...path,[c+(c-a)*0.3,d+(d-b)*0.3]],false,0.4);
    const cv=mkCurve(axis,2.3,0.2),start=hyp(x-u,y-v);curveAt(cv,c,d);
    return add(name,ST(path,t=>0.2+1.2*sstep(0.14,0.31,t),1),0,(X,Y,px,d,o)=>{
      curveAt(o.cv,X/1000,Y/1000);
      const s=(cvS-o.start)*1000,g=cvN*1000,u=320*sin(g/75);
      if(s<5600+u||s>o.back+u){gLab='Rectus tendon';fibroL(s,g,px,0.77)}
      else muscle(s,g,px,1,0)
    },{cv,start,back:(cvS-start)*1000-900})
  }
  const srP=[[-76.8,106.64],[-74.5,105.93],[-72,105.8],[-69,105.54],[-66,105.8],[-50,108.5],[-42,112]],srO=rectus('Superior rectus muscle',srP);
  const irP=[[-77.6,129],[-75.4,129.91],[-73,130.16],[-69,130.1],[-66,130],[-52,125],[-42,117]],irO=rectus('Inferior rectus muscle',irP);
  addGravesOrbit(srO,srP,irO,irP,opO);
  // At the apex both recti arise from the common tendinous ring, which is fixed to the bone round the mouth of the optic canal. Its fibres run on from the muscles' own.
  const ring=(r,P,R)=>NEW(add('Common tendinous ring',ST(P,R,1),0,(X,Y,px,d,o)=>{
    if(!curveAt(o.mus.cv,X/1000,Y/1000)||sdf(orO.sh,X/1000,Y/1000)>0)return false;
    gLab='Tendon of origin';fibroL((cvS-o.mus.start)*1000,cvN*1000,px,0.77)},{mus:r}));
  ring(srO,[[-42.6,111.75],[-41,112.45],[-39.4,113.2]],[1.4,1.3,1.2]);
  ring(irO,[[-42.8,117.6],[-41,116.2],[-39.4,115]],[1.4,1.4,1.4]);
  const orO=add('Orbit',SP([[-88,105],[-62,104],[-42,110],[-40,118],[-52,127],[-70,130.5],[-87,129.5],[-90,117]],2),0,(x,y,px)=>{fatLob(x,y,px)});
  // The plate of bone between the olfactory mucosa and the orbit, which on this slide lies over it: its outline here is only a strip that holds it.
  const ethO=NEW(add('Ethmoid bone',ST([[-65.7,132.2],[-54.4,128.2],[-43.1,124]],1.5,1.5),0,cribriform,{orb:orO.sh,rec:irO.sh}));

  // ---- tongue and facial skeleton ----
  // (the jaws hold the roots of the incisors: each rises on both sides of its tooth to a crest a millimetre and a half short of the neck)
  tUp.bone=B('Maxilla (alveolar process)',mkShape(crSpline([[-92.3,160.87],[-92.41,160.47],[-92.22,159.85],[-91.76,158.32],[-91.9,156.2],[-90.9,152.8],[-88.6,150.9],[-86,150.6],[-84.3,152],[-83.6,155],[-83.7,158.5],[-85.2,161.2],[-86.48,161.61],[-86.99,162.13],[-87.44,162.36],[-87.95,161.84],[-89.44,160.7],[-91.5,160.75]],true,0.15),2,0.06),0.6,0.4).sh;
  const palateO=B('Hard palate',ST([[-88,153.5],[-70,152],[-47,152.5]],[3,2.3,2],2),0.6,0.3);
  // Under the bone of the hard palate its mucoperiosteum, with fat in front and glands behind; behind the bone the soft palate: a sheet of muscle
  // hung from the palatine aponeurosis, with a thick layer of mucous glands on its oral side, ending in the uvula.
  const palG=(x,y,px,d,o)=>{if(-d<0.06){gLab='Connective tissue';fibro(x,y,px,0.5,631);return}parotid(x,y,px,d,o);if(gLab==='Serous acini')gLab='Mucous acini';else if(gLab==='Striated duct')gLab='Duct'};
  NEW(add('Palatine glands',ST([[-60,155.2],[-50,155.5],[-45,155.4],[-40.7,157],[-35.3,160.8],[-32,166.5],[-30.8,170.3]],[0.45,0.6,1.2,1.6,1.6,1.2,0.8],1.5),0,palG,{muc:1,fat:0.03}));
  NEW(add('Soft palate',ST([[-45.6,152.2],[-41.5,153],[-37.3,155.4]],0.42,1,true),0,(x,y,px,d,o)=>{gLab='Palatine aponeurosis';fibroD(x,y,px,0.8,o,-d*1000)}));
  const palateZone=NEW(add('Hard palate',SP([[-83,154.9],[-79,154],[-68,153.6],[-48.5,154.2],[-47,157.2],[-62,156.6],[-76,160.1],[-83,163.5]],1.5),0,(x,y,px)=>{
    if(x>-68900){gLab='Mucoperiosteum';fibro(x,y,px,0.7,632);return}
    fatSeed(x,y);if(palatalFat(fcX,fcY)){gLab='Adipose tissue';fat(x,y,px)}else{gLab='Mucoperiosteum';fibro(x,y,px,0.7,632)}}));   // (the fatty zone of the front of the palate: whole fat cells only)
  NEW(add('Soft palate',SP([[-47.5,150.4],[-46,149.3],[-39.5,150.6],[-33.8,154.5],[-29.8,160.8],[-28.5,168],[-31.5,173.5],[-33.5,168],[-38,161.5],[-46,157],[-49.5,156.8],[-49.3,153.5]],1.5),0,(x,y,px)=>{
    const X=x/1000,Y=y/1000,u=(X+46)*0.6+(Y-152.5)*0.8,v=(Y-152.5)*0.6-(X+46)*0.8;   // (u: mm along the palate from the bone; v: across it, towards the mouth)
    if(u>22.5){gLab='Loose connective tissue';fibro(x,y,px,0.4,634);return}
    if(u>7&&u<15&&v<1.2+0.6*vnoise(x/1400,y/1400,635)){muscleX(x,y,px);gLab='Levator veli palatini'}else{muscle(x,y,px,0.6,0.8);gLab=u>15?'Musculus uvulae':'Muscle of the soft palate'}}));
  // The mandible: its outline as it was, but for the alveolar process, which now rises on both sides of the incisor's root. The new part is a finer
  // curve from the front of the chin over both crests to the lingual side, set into the old outline and measured on the old grid, so that the rest of
  // the bone is drawn as before.
  const mdO=crSpline([[-90,188],[-85,186],[-80,197],[-77.3,208.5],[-80,216],[-87,214.5],[-90,205.5],[-91,196]],true,1.2),
    mdA=crSpline([[-91,196],[-90.93,192.6],[-91,191.1],[-91.25,190],[-91.6,189],[-92,188],[-92.3,187.2],[-92.62,186.2],[-92.84,185.2],[-92.69,184.79],[-92.06,185.03],[-90.16,185.37],[-88.49,184.43],[-87.89,183.97],[-87.5,184.26],[-87.15,184.86],[-86.1,185.3],[-85,186]],false,0.15),
    mdI=(X,Y)=>{for(let i=0;i<mdO.length;i+=2)if(mdO[i]===X&&mdO[i+1]===Y)return i;return -1};
  addOKC();
  tLo.bone=B('Mandible',mkShape(mdO.slice(mdI(-85,186),mdI(-91,196)).concat(mdA.slice(0,-2)),3,0.14078383838383826,false,[-94.28156767676768,182.19043232323233]),1.6,0.5).sh;
  NEW(add('Sublingual gland',SP([[-76.8,198.3],[-76.1,195.9],[-74.6,194.9],[-72.8,196.5],[-72.2,198.4],[-70.8,200.3],[-69.9,204.1],[-71.5,207.6],[-73.6,207.5],[-74.7,205.5],[-76.3,203.4],[-76.2,201.1]],2),0,parotid,{sal:3,muc:0.85,fat:0.02}));   // in the floor of the mouth against the mandible, just beside the midline: almost all mucous acini
  // ---- the lips, the vestibule and the gums ----
  // The vestibule is the slit between the lips and the teeth: it opens between the lips (the oral fissure) and runs up in front of the upper incisor
  // and its gum to a fornix, and down likewise. Behind the teeth the mouth proper reaches their inner faces, the gum of the palate above and the
  // floor of the mouth in front of the tongue below. Both outlines are laid out along each tooth (al: mm from the incisal edge along the tooth's
  // axis; q: mm out from the axis, towards the lips or the tongue). Over the crown the lumen lies against the enamel (its edge is drawn just inside
  // the tooth, which hides it); at the gum's margin the edge doubles back to leave the sulcus, a crevice between the crown and the free gum, then
  // runs up the gum's outer face, which stands off the tooth by the gum's thickness and, past the crest of the bone, off the bone by the mucosa's.
  const vsArm=(o,sd,aM,aF)=>{const sg=(o.uy<0?1:-1)*sd,nx=sg*o.uy,ny=-sg*o.ux,at=(al,q)=>[o.ex+o.ux*al+nx*q,o.ey+o.uy*al+ny*q];
    const reach=(sh,al,q0,q1)=>{let r=-1;for(let q=q0;q<=q1;q+=0.02){const p=at(al,q);if(sdf(sh,p[0],p[1])<0)r=q}return r};
    const n=Math.round((aF+0.6)/0.1)+1,R=new Float32Array(n),Q=new Float32Array(n);let aB=-1;
    for(let i=0;i<n;i++){const al=i*0.1;R[i]=mx(0,reach(o.sh,al,0,6))}                                  // the tooth's own surface
    for(let i=0;i<n;i++){const al=i*0.1,rb=reach(o.bone,al,R[i],R[i]+2.6);                              // the gum's outer face
      if(al<o.crown)Q[i]=R[i]+mix(0.42,1.05,sstep(aM,o.crown,al));
      else if(rb<0)Q[i]=-1;else{if(aB<0)aB=i;Q[i]=rb+0.7}}
    {const i0=Math.round(o.crown/0.1),q0=R[i0]+1.05;if(aB<0){aB=n-1;Q[aB]=q0+0.25*(aB-i0)*0.1}for(let i=i0;i<aB;i++)Q[i]=mix(q0,Q[aB],sstep(i0,aB,i))}
    for(let k=0;k<3;k++){const w=Q.slice();for(let i=Math.round(aM/0.1)+2;i<n-1;i++)Q[i]=(w[i-1]+2*w[i]+w[i+1])/4}   // (no kinks)
    const lut=(A,al)=>{const t=mn(n-1.001,mx(0,al/0.1)),i=floor(t);return A[i]+(A[i+1]-A[i])*(t-i)},aS=o.crown-0.2,gap=0.3,T=[],Lp=[];
    T.push(at(0.45,-0.55));                                                                             // (past the incisal edge, so that the two lumens overlap between the teeth)
    for(let al=0.5;al<aS;al+=0.2)T.push(at(al,lut(R,al)-0.3));                                          // tooth side: inside the crown,
    T.push(at(aS,lut(R,aS)-0.3),at(aS,lut(R,aS)+0.14));                                                 // out at the bottom of the sulcus,
    for(let al=aS-0.2;al>aM+0.2;al-=0.2)T.push(at(al,lut(R,al)+0.14));                                  // back along the crown to the gum's margin,
    for(let k=0;k<=6;k++){const a=PI*k/6,c=(0.14+0.42)/2,rr=(0.42-0.14)/2;T.push(at(aM+0.2-rr*sin(a),lut(R,aM+0.2)+c-rr*cos(a)))}   // round it,
    for(let al=aM+0.4;al<=aF;al+=0.2)T.push(at(al,lut(Q,al)));                                          // and up its outer face
    const qL=al=>al>=aM?lut(Q,al)+gap:lut(R,al)+mix(gap,0.42+gap,sstep(aM-1,aM,al));                    // (the lip's side of the slit: the same, a slit's width further out)
    for(let k=1;k<6;k++){const a=PI*k/6;Lp.push(at(aF+0.5*gap*sin(a),lut(Q,aF)+0.5*gap*(1-cos(a))))}    // (round the fornix)
    for(let al=aF;al>=0.3;al-=0.2)Lp.push(at(al,qL(al)));
    return {T,Lp,n:[nx,ny],M:aM,F:aF,R:al=>lut(R,al),Q:al=>al>=aM?lut(Q,al):lut(R,al),C:al=>al>=aM?lut(Q,al)+0.5*gap:lut(R,al)+0.15}};
  const flat=P=>{const o=[];for(const p of P)o.push(p[0],p[1]);return o},rev=P=>P.slice().reverse();
  const gumAt=(o,v,X,Y,lim)=>{const lx=X-o.ex,ly=Y-o.ey,al=lx*o.ux+ly*o.uy,q=lx*v.n[0]+ly*v.n[1];   // is the point on the tooth's side of the lumen? If so, where on the gum (see mucGing)
    gvE=0.55;gvA=al-v.M;if(al<0.2||al>v.F+0.3||q<0||q>lim(al))return false;
    gvQ=q-v.R(al);gvT=al<o.crown?mx(0.05,v.Q(al)-v.R(al)-0.14):9;gvS=al<o.crown+0.5&&gvQ<0.5*(0.14+v.Q(al)-v.R(al))?1:0;gvJ=o.crown-al;return true};
  const vU=vsArm(tUp,1,8.3,15.2),vL=vsArm(tLo,1,7.9,12.4),wU=vsArm(tUp,-1,8.5,9.7),wL=vsArm(tLo,-1,7.9,9.5);
  const inV=muc=>(t,gm,px,x,y,tm)=>{muc(t,gm,px,x,y,tm);if(gm<0)gOrg='Oral vestibule'},inO=muc=>(t,gm,px,x,y,tm)=>{muc(t,gm,px,x,y,tm);if(gm<0)gOrg='Oral cavity'};
  // The lips' own cover (lipCover): the red margin turns in where the lips meet and gives way to the lining; under it one bed of fibres, which
  // towards the core of the lip is as dense under the lining as under the skin.
  const mucLipV=(t,gm,px,x,y,tm)=>{
    if(gm<0){gOrg='Oral vestibule';gLab='Lumen';return}
    lpW=sstep(lpT-700,lpT-60,gm);lipCover(lipA(y<173500?0:1,x/1000,y/1000,t),gm,px,x,y,0,lipM(x,y));lpW=0};
  const lipSub=(x,y,px,z,T)=>{
    if(px>=40&&glands(x,y,px,glTh))return true;
    if(px<40){const e0=oE,h0=oH;submucosa(x,y,px);if(gLab!=='Submucosa')return true;oE=e0;oH=h0}   // (a vessel stands clear)
    lipBed(x,y,px,1e3,lipM(x,y),sstep(T-700,T-60,z));gLab='Submucosa';return true};
  const rLipU={name:'Upper lip',lumName:'Oral vestibule',mucName:'Labial mucosa',muc:mucLipV,tm:800,tsm:1300,tmp:0,tad:0,cut:1e9,mH:0.21,mE:0.38,gl:true,sub:lipSub},
    rLipL=Object.assign({},rLipU,{name:'Lower lip'}),
   rGng={name:'Gingiva',lumName:'Oral vestibule',mucName:'Gingiva',muc:inV(mucGing),tm:2100,tsm:0,tmp:0,tad:0,cut:1e9,mH:0.19,mE:0.52},   // (cut: the gum draws its own far view, see mucGing)
    rGngO=Object.assign({},rGng,{lumName:'Oral cavity',muc:inO(mucGing)}),rPalG=Object.assign({},rGngO,{tm:3600}),rFlo=Object.assign({},rOral,{lumName:'Oral cavity',muc:inO(mucSquam)});
  // (where the face of a lip that meets the other turns up or down into the vestibule, the turn is rounded: round a sharp one the cover would shear)
  const fillet=(P,i,R,n)=>{const a=P[i-1],b=P[i],c=P[i+1],ux=a[0]-b[0],uy=a[1]-b[1],vx=c[0]-b[0],vy=c[1]-b[1],lu=hyp(ux,uy),lv=hyp(vx,vy),th=Math.acos((ux*vx+uy*vy)/(lu*lv)),tl=R/Math.tan(th/2),
      bx=ux/lu+vx/lv,by=uy/lu+vy/lv,bl=hyp(bx,by),cx=b[0]+bx/bl*R/sin(th/2),cy=b[1]+by/bl*R/sin(th/2),a0=atan2(b[1]+uy/lu*tl-cy,b[0]+ux/lu*tl-cx);
    let da=atan2(b[1]+vy/lv*tl-cy,b[0]+vx/lv*tl-cx)-a0;if(da>PI)da-=TAU;if(da<-PI)da+=TAU;
    const out=[];for(let k=0;k<=n;k++){const t=a0+da*k/n;out.push([cx+R*cos(t),cy+R*sin(t)])}return P.slice(0,i).concat(out,P.slice(i+1))};
  // (so are the two where that face meets the crown: the first stretch of the lip's side of the slit gives way to the arc)
  const lpU=rev(vU.Lp),lpL=vL.Lp.slice();lpU.splice(1,3);lpL.splice(lpL.length-7,7);lpL.splice(lpL.length-4,3);   // (the lower lip leaves the crown lower down: the crown's edge leans in under it)
  let vsP=[[-100.6,173.42],[-96.5,173.42]].concat(lpU,rev(vU.T),vL.T,lpL,[[-96.5,173.58],[-100.6,173.58]]);
  {const n=vsP.length;vsP=fillet(vsP,n-2,1.5,10);vsP=fillet(vsP,n-3,1,10);vsP=fillet(vsP,2,1,10);vsP=fillet(vsP,1,1.5,10)}
  const vest=NEW(tubeOrg('Oral vestibule',mkShape(flat(vsP),2.5,0.05,true),'gi',
    {open:true,openBare:true,sero:false,seed:977,tm:800,tsm:1300,tmp:0,tad:0,ext:2.1,
    reg:(X,Y)=>{const up=Y<173.5;if(gumAt(up?tUp:tLo,up?vU:vL,X,Y,up?vU.C:vL.C))return rGng;
      const red=sstep(-94.4,-95.6,X),r=up?rLipU:rLipL;   // towards the red margin the wall thins and has no glands, and the lip's muscle comes nearer the surface
      lpF=sstep(-1.6,-0.2,gvA-(up?vU.F-vU.M:vL.F-vL.M));glTh=mix(0.5,1.02,red);r.tsm=mix(1300,500,red);lpT=r.tm+r.tsm;return r}}));   // (lpF, lpT: see lipBed)
  // (behind the teeth: from inside the old front end of the mouth, forward under the palate to the gum of the upper incisor, down the inner faces of
  // both crowns, round the gum of the lower one to the floor of the mouth, and back up the front of the tongue)
  const oral2=NEW(tubeOrg('Oral cavity',mkShape(flat([[-82.6,165.4],[-83.2,164.3],[-84.3,164.15],[-85.3,164.1]].concat(rev(wU.T),wL.T,
    [[-86.75,183.75],[-86.35,183.2],[-86.3,182],[-86.35,179],[-86.35,176],[-86.15,173.4],[-85.65,171.6],[-84.9,170.45],[-83.3,168.5]])),4,0.05,true),'gi',
    {sero:false,seed:978,tm:3600,tsm:0,tmp:0,tad:0,ext:3.6,join:[gut,vest],regMix:(X,Y,r)=>{if(r===rPalG&&X>-85.4){rgQ=rOral;return sstep(-85.4,-84.2,X)}return 0},   // (the palate's mucosa thins to meet the old mouth's)
    reg:(X,Y)=>{if(X>-86.95&&Y>169.4||X>-85.4&&Y>168.6)return rFlo;                                   // the tongue's side
      if(Y<173.2){if(!gumAt(tUp,wU,X,Y,al=>1e9)){gvE=0.55;gvA=1;gvQ=1;gvS=0;gvJ=-1;gvT=9}else if(gvA>3)gvA=3;   // (the palate's mucosa is as its gum, keratinised and dense,
        if(X>-85.4){gvA=mx(gvA,3.3+0.6*(X+85.4));gvE=1}return rPalG}                                  //  and eases into the old mouth's further back)
      if(!gumAt(tLo,wL,X,Y,al=>1e9)){gvQ=1;gvS=0;gvJ=-1;gvT=9}return rGngO}}));   // (further down the gum eases into the mucosa of the floor of the mouth: gvA)
  vest.join=[oral2];gut.join=gut.join.concat([oral2]);
  addLipNeuromas(vest);
  // The lining follows one surface over the union of the two lumens,
  // including where the tongue turns down and the gingiva meets the palate.
  const roof=NEW(add('Oral cavity',mkShape([-85.4,153,-45,153,-45,174,-85.4,174],1,0.14),0,palateCover,{gut,oral2,tgMid}));
  ORG.splice(ORG.indexOf(roof),1);ORG.splice(ORG.indexOf(gut),0,roof);
  palateBed={zone:palateZone.sh,bone:palateO.sh,jaw:tUp.bone,gut:gut.sh,oral:oral2.sh};
  // The fibrous bed between the nasal floor, the maxilla and the oral lining.
  // Only spaces left between those structures need filling.
  NEW(add('Hard palate',mkShape([-88,149.8,-47.3,149.6,-47.3,151,-74,155.5,-84,164.5,-85.6,164.1],1,0.17),0,
    (x,y,px)=>{gLab='Mucoperiosteum';fibro(x,y,px,0.7,632)}));
  // Each lip's own outline, for distance along its cover: the surface as it is drawn (the skin, the rounded turn where the lips meet, the lip's side
  // of the vestibule), found by casting rays from a point inside the lip. It is counted in the vestibule's own measure, so that the cover runs on
  // into the rest of the lining without a break.
  const lipDep=(X,Y)=>{const dS=-sdf(body,X,Y)*1000,g=sdf(vest.sh,X,Y)*1000,h=c01(0.5+0.5*(dS-g)/700);return mix(dS,g,h)-700*h*(1-h)};
  const lipOut=(cx,cy,t0,t1,close)=>{const P=[];let lx=1e9,ly=1e9;
    for(let i=0;i<=1600;i++){const t=(t0+(t1-t0)*i/1600)*PI/180,c=cos(t),sn=sin(t);let r0=0,r1=0;
      for(let r=0.05;r<9;r+=0.05)if(lipDep(cx+c*r,cy+sn*r)<0){r1=r;r0=r-0.05;break}
      if(!r1)continue;
      for(let k=0;k<24;k++){const m=(r0+r1)/2;if(lipDep(cx+c*m,cy+sn*m)<0)r1=m;else r0=m}
      const x=cx+c*r0,y=cy+sn*r0;if(hyp(x-lx,y-ly)>=0.06){P.push([x,y]);lx=x;ly=y}}
    const sh=mkShape(flat(P.concat(close)),0.9,0.05,true),n=P.length,q=j=>{const p=P[j];return [sarc(sh,p[0],p[1])*1000,sarc(vest.sh,p[0],p[1])*1000]},u=q(n-34),v=q(n-14);
    sh.lpS=(v[1]-u[1])*(v[0]-u[0])>0?1:-1;sh.lpC=((u[1]-sh.lpS*u[0])+(v[1]-sh.lpS*v[0]))/2;sh.lpErr=abs((u[1]-sh.lpS*u[0])-(v[1]-sh.lpS*v[0]));sh.lpN=n;return sh};
  const lipSh=[lipOut(-97.4,171.4,231.2,20,[[-94.6,170.6],[-97,168.3],[-99.4,166.2]]),lipOut(-97,175.9,113.7,338.5,[[-94.2,176.3],[-96.3,178.6],[-97.9,180.6]])];
  const lipA=(i,X,Y,t)=>X<-94.9?lipSh[i].lpS*sarc(lipSh[i],X,Y)*1000+lipSh[i].lpC:t;
  // The red of the lips: from the line where the lips meet out to where the face's own skin begins, a thin skin without hairs or glands.
  // On the face the red margin ends at a border (bd: a point on it and the way in from it, for each lip), across which the skin's epidermis and
  // the red margin's ease into each other over three quarters of a millimetre. A sweat gland belongs to the skin: one is drawn, whole, only if its
  // middle lies on the skin's side of that stretch.
  {const bd=[[-103.6,167.2,-0.0939,0.9956],[-103.4,179.9,-0.0286,-0.9996]],kAt=(b,X,Y)=>sstep(0.75,0.05,(X-b[0])*b[2]+(Y-b[1])*b[3]);
    const vm=(x,y,px,d,o)=>{const dep=-gDb*1000;if(dep>2300)return false;
      const X=x/1000,Y=y/1000,b=bd[o.lw],k=mx(kAt(b,X,Y),sstep(-0.3,-0.03,d)*sstep(600,300,dep));gOrg=o.name;
      if(k>=1){skin(x,y,px,dep,X,Y,0,PL[1].body,600);gOrg=o.name;return}
      if(dep>1000&&px<30){voro(x,y,1700,0.9,217);if(h2(vI,vJ,218)<SWP&&vF<125+px&&kAt(b,(x-vDx)/1000,(y-vDy)/1000)>0.5){skin(x,y,px,dep,X,Y,0,PL[1].body,600);gOrg=o.name;return}}
      const a=lipA(o.lw,X,Y,0);
      if(k>0.85&&dep<650){const e0=oE,h0=oH,r0=oR,y0=oY,q=(k-0.85)/0.15;skin(x,y,px,dep,X,Y,0,PL[1].body,600);const e1=oE,h1=oH,r1=oR,y1=oY,l1=gLab;oE=e0;oH=h0;oR=r0;oY=y0;
        lipCover(a,dep,px,x,y,k,0);oE=mix(oE,e1,q);oH=mix(oH,h1,q);oR=mix(oR,r1,q);oY=mix(oY,y1,q);if(q>0.5)gLab=l1;gOrg=o.name;return}
      lipCover(a,dep,px,x,y,k,0);if(dep>650&&gLab==='Lamina propria')gLab='Dense connective tissue'};
    NEW(add('Upper lip',SP([[-103.6,167.2],[-100.8,173.5],[-95.9,173.5],[-96.3,171.6],[-97.2,169.6],[-98.3,167.7]],2.5),0,vm,{open:true,lw:0}));
    NEW(add('Lower lip',SP([[-100.8,173.5],[-103.4,179.9],[-96.4,179.7],[-95.8,177.2],[-95.6,175],[-95.8,173.5]],2.5),0,vm,{open:true,lw:1}))}
  // The muscle of the lips runs round the mouth, so this section cuts it across. It fills each lip from under the skin to the glands of the mucosa.
  // Its edge is ragged: the bundles end among the fibres of the lip, not along a line.
  {const oo=(x,y,px,d,o)=>{if(d*1000+mix(270,400*vnoise(x/380,y/380,1093)+140*vnoise(x/110,y/110,1094),det(px,90,300))>-30){
      const dep=-gDb*1000;if(dep<2300||sdf(vest.sh,x/1000,y/1000)*1000>dep)return false;   // (towards the skin whatever lies there shows between the bundles; towards the mouth, the fibres of the lip)
      lipBed(x,y,px,1e3,0,0);gLab='Dense connective tissue';gOrg=o.name;return}
    muscleX(x,y,px);gLab='Orbicularis oris'};
    NEW(add('Upper lip',SP([[-96.1,158.6],[-97.7,161],[-98.9,164],[-98.75,167],[-97.6,169.6],[-96.6,171.5],[-95.3,172],[-94.2,170.6],[-93.9,168],[-93.9,160]],2.5),0,oo));
    NEW(add('Lower lip',SP([[-95.9,174.7],[-96.5,175.7],[-97,177.6],[-97.5,180],[-97.5,182],[-96.3,184.7],[-94.6,187],[-93.4,188.3],[-93,187],[-93.9,182],[-94,177.5],[-94.4,176.2],[-94.8,175.2],[-95.3,174.5]],2.5),0,oo))}
  add('Tongue',SP([[-85,170],[-76,163.8],[-60,160.3],[-45,165.3],[-35,170.6],[-29.5,178],[-26.5,185],[-26.5,192.3],[-28,200.4],[-33,206.9],[-48,207.7],[-66,212],[-77,205],[-83,196],[-86,181]],2),0,tongue,{gut});
  B('Nasal bone',ST([[-88.5,109],[-96,125]],1.5,1.5),0.5,0.2);
  C('Septal cartilage',ST([[-98,129],[-108,143]],1.5,1));
  S.cavS=SP([[0,10],[-38,18],[-66,44],[-79,76],[-74,95],[-50,100],[-24,105],[-13,113],[-11,119],[-4,121],[2,117],[4,111],[4,126],[7.5,148],[8.8,155.5],[24.6,156],[36,157.5],[58,152.5],[76,122],[81,88],[73,46],[46,18]],9,true);
  S.tabS=scalpTable(S.cavS,-1);
  // The lower forehead, the walls of the frontal sinus and the roof of the orbit are one bone. Its outline is traced round all three: the shell
  // of the skull (1.2 to 7.4 mm outside the cranial cavity), the bone that stands forward of it round the sinus, and what fills the angle between
  // the two above the orbit. It stops at the dura behind and at the orbit below, with a rounded upper rim to the orbit. Above the forehead it runs on past
  // the level where frontalBone hands over to the skull. Behind the orbit it is the roof of the optic canal, and ends where the nerve enters the cranial cavity.
  // (The join of the first two is rounded over 1.6 mm and no more: q goes no further than the band of S.cavS, 9 mm, which is 1.6 beyond 7.4.)
  // canal: how far a point lies within the optic nerve and its sheath (mm), whose outer face is the wall of the canal.
  const canal=(X,Y)=>{if(!curveAt(opO.cv,X,Y))return -3;const n=abs(cvN);return n>3.4?-3:opticSheath(cvS*1000-5000)/1000-0.02-n};
  const frS=skPoly(crSpline([[-82,72],[-90,84],[-92.5,98],[-89,105],[-80,103],[-79,86]],true,0.4)),frF=skPoly([-84,92,-84,105.5,-66,105.5,-66,96]),frA=skPoly([-54,104,-54,109,-46,113,-38,114,-29,107,-32,104]),
    frB={sh:mkShape(thin(traceF((X,Y)=>{const q=sdf(S.cavS,X,Y);return mx(mx(1.2-q,sMax(mn(sMin(sMin(q-7.4,frS.f(X,Y),1.6),frF.f(X,Y),1),frA.f(X,Y)),-sdf(orO.sh,X,Y),X<-80?0.8:0.001)),mx(55-Y,canal(X,Y)))},-93.5,54,-26,114,0.2),0.004),3,0.2)};
  add('Frontal bone',frB.sh,0.25,frontalBone,{orb:orO.sh,nv:opO.cv});
  // The ridge of the eyebrow: the skin stands out over the upper rim of the orbit, by 3.4 mm at most, rising and falling with no crease at either end.
  {const P=[],Q=[];for(let Y=92.9;Y<=109.11;Y+=0.3){let a=-101,b=-86;for(let k=0;k<40;k++){const m=(a+b)/2;if(sdf(body,m,Y)>0)a=m;else b=m}
      const e=0.3,gx=sdf(body,a+e,Y)-sdf(body,a-e,Y),gy=sdf(body,a,Y+e)-sdf(body,a,Y-e),gl=hyp(gx,gy)||1,h=3.4*Math.pow(0.5+0.5*cos(PI*c01(abs(Y-101)/8)),1.3)-0.25;
      P.push([a+gx/gl*h,Y+gy/gl*h]);Q.push([a-gx/gl*3,Y-gy/gl*3])}
    bwO={sh:mkShape(flat(P.concat(Q.reverse())),6,0.2),bone:frB.sh}}
  // The body of the sphenoid, from the orbital apex and the optic canal back to the clivus. It holds the sphenoid sinus and, on top, the sella with the
  // pituitary, whose back wall is the dorsum sellae. Its outline is traced like the frontal bone's: the shell of the skull, the body below it (spB) and
  // the dorsum (spD), less the canal of the nerve, the orbit, the ethmoid, the pituitary with its dura, and the lining of the nose and nasopharynx
  // (lining: how far a point lies within that lining, from the thickness it is drawn with). The clivus keeps clear of the pons, with its dura and the
  // cistern between, and runs on down past the level where sphenoidBone hands over to the skull.
  {const all=r=>r.tm+r.tsm+r.tmp+r.tad,lining=(X,Y)=>{const g=sdf(gut.sh,X,Y);if(g>4)return -3;const r=gut.reg(X,Y),w=gut.regMix(X,Y,r);return (w>0?mix(all(r),all(rgQ),w):all(r))/1000-0.03-g};
    const spB=skPoly(crSpline([[-54,122],[-46,112],[-30,105],[-18,106],[-8,113],[-4,121],[-4.5,127.2],[-9,128.1],[-13,128.8],[-18,130.3],[-24,131],[-40,127],[-52,130]],true,0.5)),
      spD=skPoly(crSpline([[-11,113],[-8.9,110],[-7.1,109.3],[-5.7,110.3],[-5,113],[-3.9,117],[-1.9,121.5],[-1,125],[-10,125],[-16,121],[-16.5,115],[-14,112.5]],true,0.4));
    const sph=mkShape(thin(traceF((X,Y)=>{const q=sdf(S.cavS,X,Y);
      let f=sMin(mx(1.2-q,sMin(q-7.4,spB.f(X,Y),1.6)),spD.f(X,Y),1);
      f=sMax(f,0.5-sdf(pitO.sh,X,Y),0.5);f=sMax(f,canal(X,Y),0.4);
      // Continue the slope of the dorsum down the clivus, anterior to
      // the basilar plexus. The bone must not grow into the prepontine
      // cistern when the ventral contour of the pons recedes.
      const t=Y-123;
      f=mx(sMax(f,lining(X,Y),1.8),X+1-t*(0.61+0.04*t));
      return mx(mx(f,-sdf(orO.sh,X,Y)-0.02),mx(ethmoidIn(X,Y,ethO)/1000-0.02,Y-142))},-56,103,12,143,0.2),0.004),3,0.2,true);
    const arc=sarc(S.cavS,-20.2,107.6)-sarc(sph,-20.2,107.6),mk=(P,b,h)=>mkShape(crSpline(P,true,0.1),b,h);
    // Venous channels between the layers of the dura. In front of the gland and behind it lie the intercavernous sinuses, which join the two
    // cavernous sinuses (those lie to either side of this section). On the clivus are channels of the basilar plexus.
    for(const [n,q] of [['Anterior intercavernous sinus',ellP(-17.5,108.93,0.5,0.19,0.33)],['Posterior intercavernous sinus',ellP(-9.52,109.07,0.35,0.13,-0.4)],
      ...[[[-3.57,116.3],[-3,118],[-2.28,119.6]],[[-1,122.4],[0.02,123.8],[0.95,124.9]],[[3.55,128.8],[3.85,131],[4.12,133]]].map(c=>['Basilar venous plexus',strokeP(c,[0.09,0.22,0.09],0.1)])])
      NEW(add(n,mkShape(q,0.5,0.06,true),0,duralChannel));
    // (the upper surface of the diaphragma: from the dura of the rim, over the gland, to the dura of the dorsum)
    const top=crSpline([[-19.1,107.7],[-18.55,108.07],[-18.05,108.34],[-17.4,108.52],[-16.7,108.54],[-16.1,108.49],[-15.6,108.45],[-15.1,108.365],[-14.4,108.215],[-13.5,108.17],[-12.6,108.215],[-11.9,108.36],
      [-11.4,108.46],[-10.9,108.56],[-10.2,108.7],[-9.6,108.78],[-9.1,108.79],[-8.7,108.7],[-8.3,108.53]],false,0.05);
    NEW(add('Diaphragma sellae',mk([[-18.65,107.86],[-18.05,108.2],[-17.4,108.38],[-16.7,108.4],[-16,108.35],[-15.1,108.23],[-14.4,108.08],[-13.5,108.03],[-12.6,108.08],[-11.9,108.22],[-10.9,108.42],[-10.2,108.56],[-9.6,108.64],[-9.1,108.65],[-8.5,108.48],
      [-8.45,108.75],[-9,109.4],[-9.6,109.9],[-10.6,109.5],[-12,109],[-13.5,108.7],[-15,108.9],[-16.4,109.5],[-17.5,110],[-18.1,109.5],[-18.6,108.5]],0.6,0.08),0,diaphragmaSellae,
      {top:mkCurve(top,1.8,0.06),bone:sph,arc:arc+sarc(sph,-18.55,108.07)-hyp(0.55,0.37)}));
    // The basilar artery crosses the section obliquely in front of the
    // pons. Bend its elliptical profile along the cistern. Measure the
    // wall in cross section so it broadens where the plane grazes it.
    // Draw before the clivus, which supplies part of the surrounding CSF.
    // Short segments keep the nuclei smooth around the two tight turns.
    const axis=u=>-0.38+u*(0.33+0.032*u),lum=[];
    for(let i=0;i<512;i++){const a=TAU*i/512,u=5.76*sin(a);lum.push(1.44*cos(a)+axis(u),117.5+u)}
    NEW(add('Basilar artery',mkShape(lum,1.2,0.06,true),1.1,(x,y,px,d,o)=>{
      const u=y/1000-117.5;
      return vessel(x,y,px,hyp(x/1000-axis(u),u/4)-1.44,o)
    },{art:true,w:190,intracranial:true}));
    NEW(add('Sphenoid bone',sph,2.5,sphenoidBone,{pit:pitO.sh,nv:opO.cv,arc}));S.sph=sph}

  // ---- vertebral column, spinal cord ----
  const cc=[[16,155],[16,172],[16,200],[18,240],[24,285],[40,340],[58,400],[64,460],[60,520],[50,580],[42,640],[38,700],[42,750],[52,790],[64,825],[68,860],[60,890],[48,908],[40,916]];
  const cv=mkCurve(crSpline(cc,false,1),52,1),tab=spineTable(cv.L),vi=n=>tab.v.find(c=>c.name===n);
  const sConus=vi('L1').s0+vi('L1').h+3,sDura=vi('S2').s0+vi('S2').h;
  // The lower end of the clivus. The outline of the bone runs up inside the skull's as far as y 138, so that its closed end is out of reach.
  S.tip=mkShape(crSpline([[-1.74,138],[-1.4,140],[-1.04,142],[-0.7,144],[-0.34,146],[0,148],[0.3,149.6],[0.72,151.1],[1.28,152.6],[2,154],[2.85,155.25],[3.85,156.25],[4.85,156.9],[5.75,157.15],[6.55,156.95],[7.08,156.35],[7.25,155.4],
    [7.13,154],[6.89,152],[6.6,150],[6.28,148],[5.96,146],[5.6,144],[5.24,142],[4.9,140],[4.56,138]],true,0.1),2.5,0.1);
  let arF,arB;
  {const lin=mkCurve(crSpline([[8.41,158.5],[8.37,157.5],[8.28,156],[8.09,154],[7.84,152],[7.55,150],[7.24,148],[6.92,146],[6.56,144],[6.22,142]],false,0.1),2.5,0.1);curveAt(lin,6.92,146);
   const arc=sarc(S.cavS,6.92,146)+cvS;
   curveAt(lin,8.37,157.5);arF=arc-cvS;curveAt(cv,8.37,157.5);arF=1000*(arF-cvS);   // (where the arachnoid of the skull becomes that of the canal, in front)
   NEW(add('Skull',mkShape([-9.2,146,9,146,9,157.5,7.4,157.5,7.4,162.4,-9.2,162.4],1,0.25),0,basion,{tip:S.tip,lin,arc,H:tab.v[0].h,c2:tab.v[1],rec:{bone:S.sph,cx:-0.27,sx:0.963},
     mem:mkCurve(crSpline([[-8.4,161.7],[-6.9,160.9],[-5.6,160.15],[-3.8,159],[-1.2,157.3],[1.2,155.7],[3,154.4]],false,0.1),7,0.12)}));
   const back=mkCurve(crSpline([[23.44,160],[23.534,159],[23.605,158],[23.72,157.35],[24.02,156.8],[24.5,156.47],[25.1,156.37],[25.8,156.39],[26.6,156.53],[27,156.61],[27.8,156.79]],false,0.08),2.5,0.1);curveAt(back,26.6,156.53);
   const arb=sarc(S.cavS,26.6,156.53)-cvS;curveAt(back,23.605,158);arB=arb+cvS;curveAt(cv,23.605,158);arB=1000*(arB+cvS);   // (and behind)
   NEW(add('Dura mater',mkShape([23,155.4,27,155.4,27,158,23,158],1,0.25),0,opisthion,{lin:back,arc:arb}))}
  add('Vertebral column',mkShape(strokeP(cc,47,2),2,1.5),0,spine,{cv,tab,sConus,sDura,arF,arB,
    cordR:s=>{if(s>=sConus)return 0;const r=4.4+1.2*(1-sstep(85+tab.c1,135+tab.c1,s))+0.8*sstep(sConus-95,sConus-60,s);return s>sConus-18?r*(sConus-s)/18:r}}); // cervical and lumbar enlargements ease in and out
  opO.skull=S.cavS;opO.M=opticMouth(opO);
  // The prepontine cistern continues beyond the clival arachnoid.
  // Across this gap the underlying skull outline lies behind the
  // true dorsum and would otherwise leave a second rim of bone.
  NEW(add('Meninges',SP([[-3.8,110],[-1,107],[6,107],[10,111],[12,123],[10,131],[5,131],
    [2.8,127],[-0.6,122],[-3.3,117]],1),0,csf));
  add('Skull',S.cavS,7.4,skullFn);

  // ---- thorax ----
  // The fibrocartilaginous joint at the sternal angle, and a cartilaginous
  // xiphoid continuous with the body above and the sternal fibres below.
  addSternalBone('Manubrium',ST([[-40,320],[-53.3,362]],5.5,2),-1);
  addSternalBone('Sternum',ST([[-54.18,362],[-66,420],[-72,468]],5,2),1);
  C('Xiphoid process',ST([[-73,472],[-74.3,483],[-73.5,492]],[2.25,2.35,1.15],2));
  // The thymus of an adult: a flat body of fat behind the manubrium and the upper sternum, in front of the aortic arch and the ascending aorta,
  // which run on behind it.
  const thy=NEW(add('Thymus',mkShape(crSpline([[-36.1,326.8],[-37.45,331],[-39.35,337],[-41.25,343],[-43.15,349],[-45.05,355],[-46.6,360],[-47.1,361],[-47.95,362],[-49.5,363],[-50.18,364],[-49.8,365.5],[-49.8,367.2],[-50.4,370],[-51.75,376],[-53.05,382],[-54,386.5],[-54.4,389.3],
    [-52.3,386.8],[-49.85,383.2],[-47.75,378.5],[-46.3,373.6],[-45.4,369],[-43.15,362.3],[-41.75,356.1],[-40.4,349.9],[-38.9,343.8],[-37.45,337.6],[-36,331.5]],true,0.3),4,0,true),0.35,thymus,{ax:1.88,w:350}));   // (w: the loose tissue round it, um)
  // The cut follows the left ventricular outflow tract. As in the coronal
  // section the aortic cusps meet and the mitral leaflets hang open.
  const ac1=cardiacLeaf('Aortic valve',[[-43.45,436.1],[-39.28,435.95],[-36,432.81]],[0.39,0.3,0.26],-1),
    ac2=cardiacLeaf('Aortic valve',[[-28.54,436.1],[-32.72,435.95],[-36,432.81]],[0.39,0.3,0.26],1);
  cardiacLeaf('Mitral valve',[[-25.88,437.9],[-26.15,445.3],[-27.28,451.97]],[0.46,0.32,0.19],1,true);
  cardiacLeaf('Mitral valve',[[-15.81,438.3],[-17.44,443.7],[-20.93,448.4]],[0.42,0.31,0.2],-1,true);
  const aoA=add('Ascending aorta',ST([[-36,434],[-41,398],[-41,372]],[7.66,10,9.5],3,true),1.8,vessel,{w:1800,art:true});
  cardiacOutlet(aoA,ac1,ac2,'Left ventricle');
  // The arch runs back over the root of the lung to become the descending aorta. It passes to the left of the trachea and the oesophagus, which lie in the
  // midline and so are drawn in front of it.
  const dAo=(i)=>{const s0=vi('T5').s0,s1=vi('L4').s0+vi('L4').h,s=s0+(s1-s0)*i/11,c=tab.at(s),r=9.5-2*i/11;return [curvePt(cv,s,-(c.cw+0.8+c.A+1.6+2+r)),r]};
  const aoR=NEW(add('Aortic arch',ST([[-41,374],[-39.5,358],[-31,349],[-14,346],[-1,350],[7,361],dAo(0)[0]],9.5,3,true),1.8,vessel,{w:1800,art:true}));
  // Leave a muscular septum in front of the outflow tract.
  const rvEdge=ellP(-52,458,8.5,26,0.1);
  for(let i=0;i<rvEdge.length;i+=2)rvEdge[i]-=2.95*sstep(455,440,rvEdge[i+1])*sstep(-57,-45,rvEdge[i]);
  add('Right ventricle',mkShape(rvEdge,2,0,true),0.31,chamber,{pk:true});
  const lv=add('Left ventricle',EL(-30,474,9,21,-0.1,2,true),0.31,chamber,{pk:true});
  const la=add('Left atrium',EL(-19,423,5.5,16,0,2,true),0.22,atrium,{left:true});
  // A shared chamber below the two orifices, with the aortomitral curtain
  // between them. Take both old end walls out of the new openings.
  const baseLV=NEW(add('Left ventricle',SP([[-43.41,436.08],[-41,430.9],[-35,429.3],[-29.98,431.5],[-28.44,436.08],
    [-27.33,437.9],[-25.92,437.96],[-23.12,432.51],[-19,429],[-15.84,432.02],[-15.8,438.24],[-17.3,446.19],[-21.61,458.5],
    [-21.8,468.5],[-26.77,472],[-34.32,472],[-39,467],[-40.25,452.7]],2,true,0.13),0.22,inlet,{atr:la}));
  baseLV.join=[lv.sh];lv.join=[baseLV.sh];la.ports=[baseLV];la.mouths=[];la.tcl=atriumTile;
  NEW(add('Heart',SP([[-28.61,436.03],[-28.36,433.13],[-26.16,434.19],[-24.6,435.6],[-25.97,438.17],[-27.71,438.83]],1,true,0.1),0,mitralCurtain,{u:0.81,v:0.586}));
  add('Heart',SP([[-51,392],[-36,381],[-16,388],[-11.9,412],[-12.2,455],[-18,498],[-42,510.7],[-61.5,502],[-65,470],[-60,425]],4,true),0.48,heart);
  {const pts=[],rad=[],s0=vi('T5').s0,s1=vi('L4').s0+vi('L4').h;
    for(let i=0;i<=11;i++){const s=s0+(s1-s0)*i/11,c=tab.at(s),r=9.5-2*i/11;pts.push(curvePt(cv,s,-(c.cw+0.8+c.A+1.6+2+r)));rad.push(r)}
    const aoD=add('Descending aorta',ST(pts,rad,3,true),1.5,vessel,{w:1500,art:true});aoR.join=[aoA.sh,aoD.sh];aoA.join=[aoR.sh,baseLV.sh];aoD.join=[aoR.sh];}
  addDiaphragm([[-73,494],[-56,512],[-30,516],[-14,528],[-6,548],[0,575],[4,600]],true);

  // ---- abdomen ----
  // The front of the liver leaves room for the abdominal wall. The rest of its outline is measured on the grid it always had.
  const liv=add('Liver',mkShape(crSpline([[-72,504],[-52,522],[-32,525],[-27,542],[-36,566],[-58,580],[-78,572],[-80.9,540],[-78.6,512]],true,1.2),2,0.34818905723905663,false,[-86.725892003367,500.9196218855219]),0,liver);
  // In the midline the body of the stomach lies in front, the lesser sac behind it, then the neck of the pancreas with the splenic vein on its back.
  // From the front of the aorta the coeliac trunk runs forward above the pancreas and divides: the left gastric artery rises behind the stomach to the
  // cardia, and the common hepatic and splenic arteries run out of the plane to either side. A centimetre lower the superior mesenteric artery leaves it and runs
  // down behind the neck of the pancreas, then in front of the left renal vein and the third part of the duodenum, each of which crosses the midline
  // in the angle between the artery and the aorta, cut across here; below that it leaves the plane in the root of the mesentery.
  const mainDuct=pancreaticDuct(EL(-34,635,0.78,0.91,0.24,1.5,true));
  const pan=add('Pancreas',EL(-35,634,6.5,10.5,0,2),0,pancreas,{main:mainDuct});
  const sb={muc:mucSmall,tm:300,vil:1090,fA:1700,fP:6500,cut:30,mH:0.175,mE:0.41};
  // (Flattened where it crosses between the superior mesenteric artery and the aorta: the two leave it little more than 7 mm. It lies behind the peritoneum, and here the
  // root of the mesentery crosses in front of it, so its outer coat is adventitia all the way round.)
  const duo=tubeOrg('Duodenum',mkShape(strokeP([[-27.95,682.6],[-28.28,687.6],[-28.62,692.6]],[1.68,1.76,1.9],0.4,true),3.8,0,true),'gi',Object.assign({},sb,{sero:false,height:800,gob:0.09,fA:640,fP:4600,tight:0.17,tsm:450,sub:(x,y,px,g,t)=>brunner(x,y,px,g,t,()=>0.2)}));   // (by the third part few Brunner glands are left)
  // Three longitudinal bands on the transverse colon. The mesocolic
  // band faces the mesocolon, the omental band the greater omentum and
  // the free band the cavity below. Thin longitudinal fibres link them.
  const colicCoat=(X,Y)=>{
    const a=atan2(Y-676,X+64);
    return 930+690*sstep(0.34,0.095,mn(abs(a+0.45),mn(abs(a+2.47),abs(a-1.57))))
  };
  const primaries=colicTumour();
  // Both stages meet the same folded mucosa.
  const early=NEW(add('Transverse colon',EL(-55.8,673.2,2.8,3.1,0,0.6),0,earlyColon,{path:'earlycolon'}));
  const tco=tubeOrg('Transverse colon',EL(-64,676,10,7.5,0,4.5,true),'gi',{muc:mucColon,tm:520,tsm:500,tmp:1620,bands:colicCoat,tad:250,fA:2400,fP:14000,cut:26,mH:0.155,mE:0.33});
  early.wall=tco;
  for(const lesion of primaries)lesion.wall=tco;
  // Here the entire circumference is in the section. Trace the four
  // folds once, inward along the normals of the ellipse. Even the tallest
  // fold (2.4 mm) is well short of its tightest radius of curvature (5.625 mm).
  {const {poly,cum}=tco.sh,n=poly.length,P=[];
    for(let i=0;i<n;i+=2){
      const j=(i+n-2)%n,k=(i+2)%n,dx=poly[k]-poly[j],dy=poly[k+1]-poly[j+1],
        u=cum[i/2]*1000/tco.fP,ph=TAU*u+2.4*vn1p(u*0.5,tco.fN/2,tco.seed),
        f=0.0005*tco.fA*(1+sin(ph))/hyp(dx,dy);
      P.push([poly[i]-dy*f,poly[i+1]+dx*f])
    }
    tco.lining=mkShape(crSpline(P,true,0.03),0.85,0.1,true);
    // Close the ring between crypts. Eleven crypts (78 µm apart)
    // span the same distance as 130 surface cells (6.6 µm apart).
    tco.cryptScale=858*Math.round(1000*tco.lining.L/858)/tco.lining.L
  }
  const loops=[],displaced=new Set();   // each [[x,y,rx,ry,male only,tilt],organ]: their mesenteries are drawn with the cavity, below
  for(const l of [[-64,718,9.5,8],[-40.25,725,10.4,7.1,0,-0.48],[-63,746,9.5,9],[-40,751.5,9.6,9.7,0,0.64],[-64,774,9.5,9],[-40.5,778,9.75,7.35,0,-0.22],[-16,768,7.3,9.7,0,-0.42],[-60,801,9.5,8.5],[-36,805,9.5,8.5],[-44,836,9,8.5,1],[-20,832,9,8,1]]){
    const k=sstep(718,836,l[1]),p=Object.assign({},sb,{height:950-510*k,gob:0.13+0.075*k});if(l[4])p.sex=1;loops.push([l,tubeOrg('Small intestine',EL(l[0],l[1],l[2],l[3],l[5]??0.2,3.5,true),'gi',p)])}
  {const aoD=ORG.find(o=>o.name==='Descending aorta');
   const cel=NEW(add('Coeliac trunk',ST([[-15,604],[-19.5,604.3],[-22.5,605.2]],[3,2.9,2.8],3,true),0.6,vessel,{w:600,art:true}));   // (it ends where it divides: the common hepatic and splenic arteries run out of the plane, to either side)
   const lga=NEW(add('Left gastric artery',ST([[-21,603],[-18.6,598],[-16.4,592],[-15.4,586],[-15.6,580.5]],[1,0.95,0.9,0.9,0.85],2.5,true),0.3,vessel,{w:300,art:true}));   // (up behind the stomach to the cardia, where it turns along the lesser curvature)
   const sma=NEW(add('Superior mesenteric artery',ST([[-17,617],[-22,621],[-26,628],[-28.5,637],[-30.5,648],[-32.5,662],[-34.5,680],[-36,697],[-36.8,708]],[3.1,3.05,3,2.95,2.9,2.8,2.7,2.6,2.5],3,true),0.6,vessel,{w:600,art:true}));
   const spv=NEW(add('Splenic vein',EL(-30,624.5,2.2,3,0,2,true),0.35,vessel,{w:350,art:false,xs:true}));
   const lrv=NEW(add('Left renal vein',EL(-24,645,1.6,4,0,2,true),0.35,vessel,{w:350,art:false,xs:true}));
   // The inferior mesenteric artery leaves the aorta at L3, caudal to
   // the crossing of D3. Only its proximal course lies in this plane.
   const ima=NEW(add('Inferior mesenteric artery',ST([[-22,699.4],[-25.7,700.2],[-28.45,702.7],[-29.8,706.3],[-30.3,710]],
     [1.48,1.45,1.38,1.25,0.9],2.5,true,true),0.38,vessel,{w:380,art:true}));
   // Carry the elastic aortic wall out onto each muscular branch at
   // its mouth. All three use the same wider grid for that transition.
   aoD.nameAt=(X,Y)=>Y<585?'Descending aorta':'Abdominal aorta';
   const rim=widen(aoD.sh,7,false);
   jn(aoD,cel,[-21,595,-8,614],1200,2350,rim);
   jn(cel,lga,[-25,594,-16,605],490,1600,3);
   jn(aoD,sma,[-26,609,-10,632],1350,3200,rim);
   jn(aoD,ima,[-33,694,-18,709],830,2450,rim)}

  // The vessels of the folds. Each loop's artery and vein reach its mesenteric border through the mesentery (mesD: the way the border faces, degrees),
  // and are cut across beside it; near the root lie mesenteric lymph nodes. The middle colic artery and vein run forward in the transverse
  // mesocolon, and the right gastro-omental artery and vein along the greater curvature in the greater omentum.
  const mesD=[-15,-67,-50,-83,-65,-83,-109,-74,-88,-86,-100];
  {const mv=(nm,x,y,r,w,art,sex)=>{const o=NEW(add(nm,EL(x,y,r,r,0,1.2,true),w/1000,vessel,{w,art,xs:true}));if(sex!==undefined)o.sex=sex;return o};
   loops.forEach(([l,o],i)=>{const ph=mesD[i]*PI/180,t=ph-(l[5]??0.2),re=1/hyp(cos(t)/l[2],sin(t)/l[3]),q=re+1.55+(i===6?1.1:2.3),px=-sin(ph),py=cos(ph),u=i===6?-2.4:0,cx=l[0]+q*cos(ph)+u*px,cy=l[1]+q*sin(ph)+u*py,sg=i%2||i===6?1:-1,j=i<4?'Jejunal':'Ileal';
     const art=mv(j+' artery',cx+sg*0.75*px,cy+sg*0.75*py,0.22,120,true,o.sex),vein=mv(j+' vein',cx-sg*0.75*px,cy-sg*0.75*py,0.35,60,false,o.sex);
     // In a gravid pelvis these loops, including their pedicles, pass out of this section.
     if(!o.sex&&l[1]>740){displaced.add(o);displaced.add(art);displaced.add(vein)}});
   mv('Jejunal artery',-44.3,703.4,0.55,230,true);mv('Jejunal vein',-41.6,705.2,0.85,110,false);
   mv('Middle colic artery',-49,661,0.45,200,true);mv('Middle colic vein',-46.5,663.5,0.7,100,false);
   mv('Right gastro-omental artery',-66,658.5,0.5,220,true);mv('Right gastro-omental vein',-69.5,659,0.8,100,false);
   const ln=(x,y,rx,ry,a)=>NEW(add('Mesenteric lymph node',EL(x,y,rx,ry,a,2),0,lymphNode,{hil:[x-ry*sin(a),y+ry*cos(a),sin(a),-cos(a)]}));   // (the hilum faces the root)
   ln(-50.5,699.5,3.2,2.2,-1.3);
   const low=ln(-50,790,2.5,1.8,-1.9);displaced.add(low);S.loops=loops.map(l=>l[1]);S.loopNode=low}

  // ---- pelvis ----
  const rRect={name:'Rectum',muc:mucColon,tm:520,tsm:500,tmp:1300,tad:250,fA:1800,cut:26,mH:0.155,mE:0.33};
  const rAnal={name:'Anal canal',muc:mucAnal,tm:600,tsm:500,tmp:2400,tad:200,cut:30,mH:0.21,mE:0.38,lace:'Internal anal sphincter'};
  const rcC=[[4,806],[8,825],[18,850],[22,875],[14,898],[5,910],[9,922],[14,933],[15.5,944]];
  const rcO={blend:7,ext:3.7,fA:1,fP:9000,tm:520,tsm:500,tmp:1300,tad:250,open:true,axial:true};
  const rcF=tubeOrg('Rectum',ST(rcC,[7,8.5,10,9,6,3,2.2,2,2],5,true),'gi',Object.assign({arcs:[{l0:0,r:rRect},{l0:111,r:rAnal}],cv:mkCurve(crSpline(rcC,false,1),16,0.5),sex:0},rcO));
  // In the male nothing lies between the rectum and the bladder: a wider ampulla fills the pelvis, its front wall against the seminal vesicle and the back of
  // the prostate, and the bowel turns back into the anal canal just behind the apex of the prostate, in front of which lies the perineal body.
  const rcM=[[4,806],[9,826],[10,848],[5,868],[1.5,881],[-3.5,889],[-14,897],[-19.5,903.5],[-21.5,910],[-19.5,915.5],[-13.5,921.5],[-6,932],[-0.5,940.5],[2.5,946.5]];
  const rcMo=NEW(tubeOrg('Rectum',ST(rcM,[7,8.2,9.4,10.8,12,13.5,15,15.4,14.6,12,9,4.8,2.7,2.2,2,2,2],5,true),'gi',
    Object.assign({arcs:[{l0:0,r:rRect},{l0:115,r:rAnal}],cv:mkCurve(crSpline(rcM,false,1),22,0.5),sex:1,seed:rcF.seed},rcO)));
  // At this bend the stroke's radius approaches the radius of curvature.
  // Its inside edge doubled back twice beside the seminal vesicle. Carry the
  // upper tangent into a single gradual turn so the crypts and the outer
  // muscle can follow it. Keep the wall coordinates elsewhere unchanged.
  reshape(rcMo,(Y,side,X)=>{
    if(side>0||Y<=873.25||Y>=883.87)return 0;
    const t=mx(0,Y-878.9);
    return -11.97-0.146*(Y-873.25)-0.065*t*t-X});
  // Around the anal canal the external sphincter; behind the anorectal junction the puborectalis sling, cut across; and from there the levator plate, on
  // which the rectum rests, running back to the coccyx.
  const xm=(x,y,px)=>{muscleX(x,y,px)};
  NEW(add('External anal sphincter',ST([[6.5,914],[9.5,922.5],[13,929.5]],[8.6,8.8,8],2),0,xm,{sex:0}));
  const easM=NEW(add('External anal sphincter',ST([[-20.5,914.5],[-14,921.5],[-7,930.5],[-4.5,934]],[8.6,8.8,8.6,7.6],2),0,xm,{sex:1}));
  NEW(add('Puborectalis',EL(15.5,908,3.4,6,-0.3,2),0,xm,{sex:0}));NEW(add('Puborectalis',EL(-10.5,909.5,3.4,6,-0.3,2),0,xm,{sex:1}));
  sagittalFloor();
  // Uterus and vagina. The uterine canal runs from the fundus down through the cervix, whose wall thins to a dome around the external os. That dome
  // stands in the vault of the vagina, which widens round it into the fornices; where the cervix faces the vagina it wears squamous epithelium.
  const rCx={name:'Cervix',muc:mucEndocx,tm:2800,tsm:0,tmp:7000,tad:300,cut:30,mH:0.04,mE:0.48,wf:(x,y,px,g)=>{gLab='Cervical stroma';fibro(x,y,px,0.62+0.08*sstep(0,600,g),581)}};
  const rUt={name:'Uterus',muc:mucEndo,tm:3600,tsm:0,tmp:10500,tad:300,cut:30,mH:0.2,mE:0.23,lace:'Myometrium'};
  const utC=[[-8.1,883.5],[-8.5,881],[-9.6,874],[-11.5,864],[-25,852],[-44,846]],vgC=[[-24,945],[-21,925],[-14.5,900],[-10.9,888.6],[-7.9,879.1]];
  const vag=mkShape(strokeP(vgC,radS([1.4,1.4,1.4,1.4,1.4,1.4,1.4,1.4,1.6,3.6,8.8,11.9]),0.5,true),4,0.3,true);   // (the vault widens along a smooth curve and is closed by a true half circle: a dome with no corner in its outline)
  const utO=tubeOrg('Uterus',mkShape(strokeP(utC,[0.6,0.7,0.8,0.9,0.9,0.9],0.5),15.5,0.3,true),'gi',
    {arcs:[{l0:0,r:rCx},{l0:21,r:rUt}],cv:mkCurve(crSpline(utC,false,0.5),17,0.5),blend:7,wob:11,taper:l=>l<9?sqrt(1-(9-l)*(9-l)/81):1,ecto:vag,ext:14.4,tm:3600,tsm:0,tmp:10500,tad:300,sex:0});
  // The part of the cervix that stands in the vagina, as two outlines: its front wall and its back wall, each traced from the vault down its outer
  // face (as the tapering wall draws it), round its lip (rounded here) and up its side of the canal. Its squamous epithelium is laid out along
  // these outlines, so many um under the surface and so far along it, which keeps its cells their own shape all the way to the os. It ends a
  // little way inside the os, where the endocervix begins (aJ: mm along the outline to that junction).
  {const cv=utO.cv,G=(X,Y)=>-sdf(utO.sh,X,Y),F=(X,Y)=>{curveAt(cv,X,Y);const l=cvS;return 10.1*(l<9?sqrt(mx(0,1-(9-l)*(9-l)/81)):1)+G(X,Y)},
      hit=(l,sg,f,n0,n1)=>{for(let k=0;k<30;k++){const m=(n0+n1)/2,q=curvePt(cv,l,sg*m);if(f(q[0],q[1])>0)n0=m;else n1=m}return n0};
    // (The outer face is followed step by step, from above the vault down the side of the cervix and over the dome towards the os: a tenth of
    // a millimetre along it, then back onto it. As the wall draws it, it has small steps, from the coarse grid its taper is read off; so the
    // outline is smoothed, and where it faces the vagina it is set 0.12 mm inside the wall, which is then cut back to it.)
    utO.ectoL=[1,-1].map(sg=>{const R=[],e=0.02,sm=A=>{for(let k=0;k<6;k++){const w=A.slice();for(let i=1;i<A.length-1;i++)A[i]=(w[i-1]+2*w[i]+w[i+1])/4}},
        on=l=>curvePt(cv,l,sg*hit(l,sg,F,hit(l,sg,G,0,2.5)+0.01,16)),nE=hit(0.05,sg,G,0,2.5)+1.4;
      let q=on(16),dx=0,dy=0,lE=0.3;{const p=on(15.8);dx=p[0]-q[0];dy=p[1]-q[1]}
      for(let k=0;k<900;k++){R.push(q);
        if(curveAt(cv,q[0],q[1])&&cvS<9&&sg*cvN<nE){lE=cvS;break}
        let gx=(F(q[0]+e,q[1])-F(q[0]-e,q[1]))/(2*e),gy=(F(q[0],q[1]+e)-F(q[0],q[1]-e))/(2*e),tx=-gy,ty=gx;if(tx*dx+ty*dy<0){tx=-tx;ty=-ty}
        const tl=hyp(tx,ty)||1;let X=q[0]+0.1*tx/tl,Y=q[1]+0.1*ty/tl;
        for(let it=0;it<5;it++){const f=F(X,Y);gx=(F(X+e,Y)-F(X-e,Y))/(2*e);gy=(F(X,Y+e)-F(X,Y-e))/(2*e);const m=gx*gx+gy*gy;if(m<1e-9)break;X-=f*gx/m;Y-=f*gy/m}
        dx=X-q[0];dy=Y-q[1];q=[X,Y]}
      {const A=R.map(q=>q[0]),B=R.map(q=>q[1]);sm(A);sm(B);for(let i=0;i<R.length;i++)R[i]=[A[i],B[i]]}
      const P=R.map((q,i)=>{const a=R[mx(0,i-1)],b=R[mn(R.length-1,i+1)];let tx=b[0]-a[0],ty=b[1]-a[1];const tl=hyp(tx,ty)||1;tx/=tl;ty/=tl;
        const sn=F(q[0]-ty*0.05,q[1]+tx*0.05)>F(q[0]+ty*0.05,q[1]-tx*0.05)?1:-1,d=0.12*sstep(0.1,-0.1,sdf(vag,q[0]+sn*ty*0.25,q[1]-sn*tx*0.25));return [q[0]-sn*ty*d,q[1]+sn*tx*d]});   // (set in only where the vagina's lumen lies just outside)
      let iv=P.length;P.push(curvePt(cv,lE+0.12,sg*hit(lE+0.12,sg,G,0,2.5)));
      for(let l=1.6;l<=16;l+=0.15)P.push(curvePt(cv,l,sg*hit(l,sg,G,0,2.5)));
      {const a=P[iv-1],a0=P[iv-5],c0=P[iv],c1=P[iv+1],ux=a[0]-a0[0],uy=a[1]-a0[1],vx=c1[0]-c0[0],vy=c1[1]-c0[1],D=ux*vy-uy*vx;   // (the corner to be rounded lies where the dome, carried straight on, meets the wall of the canal: so the dome runs into the lip without a bend)
        if(abs(D)>1e-9){const t=((c0[0]-a[0])*vy-(c0[1]-a[1])*vx)/D;
          if(t>0.6&&t<40){const B=[a[0]+ux*t,a[1]+uy*t],th=Math.acos(-(ux*vx+uy*vy)/(hyp(ux,uy)*hyp(vx,vy))),tl=1.25/Math.tan(th/2)+0.03;
            while(iv>8&&hyp(P[iv-1][0]-B[0],P[iv-1][1]-B[1])<tl){P.splice(iv-1,1);iv--}   // (the arc starts where the dome's last point is: none of the dome lies inside it)
            P[iv]=B}}}
      // End the columnar lining between two basal nuclei on each lip.
      // The two canal walls run in opposite directions along the outline.
      const sh=mkShape(flat(fillet(P,iv,1.25,14)),0.9,0.05,true);
      const lip=l=>curvePt(cv,l,sg*(hit(l,sg,G,0,2.5)+0.02)),j=lip(1.95),q1=lip(1.96);
      const col=p=>cervicalArc(sarc(utO.sh,p[0],p[1])*1000,p[0]*1000,p[1]*1000),t=col(j);
      const aJ=sarc(sh,j[0],j[1])+(6.4*Math.round(t/6.4)-t)*0.01/(col(q1)-t);
      return {sh,aJ}})}
  const vgO=tubeOrg('Vagina',vag,'gi',{muc:mucSquam,tm:700,tsm:300,tmp:1100,tad:300,cut:30,mH:0.19,mE:0.35,fA:380,fP:4300,subName:'Lamina propria',lace:'Vaginal smooth muscle',open:true,sex:0});
  // The fornices. In front of the cervix and behind it the vault ends where the vagina's wall meets the cervix; that angle is rounded by an arc
  // of half a millimetre that touches both (see o.fx in tube). For each: the centre of the arc, where round it the vagina's wall is touched
  // (aV) and how far round from there the cervix is (sw, turning by sg), and the distance along the vagina's wall at the first (t0, counted on
  // round the arc and then down the cervix towards the os, so that one epithelium is laid out along all three).
  {const r=0.5,e=0.01,wr=v=>v-TAU*Math.round(v/TAU),F=utO.ectoL.map(E=>{const sh=E.sh,P=sh.poly,n=P.length/2;
      let k=1;while(k<n-2&&!(sdf(vag,P[2*k],P[2*k+1])<0))k++;   // (the outline, followed down the cervix, enters the vault here)
      const at=u=>{let j=k,rem=u,l=0;for(;j<n-2;j++){l=hyp(P[2*j+2]-P[2*j],P[2*j+3]-P[2*j+1]);if(rem<=l)break;rem-=l}   // a point of the outline, so far beyond that one, and the way out of the cervix there
          const ex=(P[2*j+2]-P[2*j])/l,ey=(P[2*j+3]-P[2*j+1])/l,qx=P[2*j]+ex*rem,qy=P[2*j+1]+ey*rem;let nx=ey,ny=-ex;if(sdf(sh,qx+nx*0.05,qy+ny*0.05)<0){nx=-nx;ny=-ny}
          return [qx,qy,nx,ny]};
      let a=0,b=4;for(let it=0;it<40;it++){const m=(a+b)/2,q=at(m);if(sdf(vag,q[0]+r*q[2],q[1]+r*q[3])>-r)a=m;else b=m}
      const q=at(b),cx=q[0]+r*q[2],cy=q[1]+r*q[3];let gx=sdf(vag,cx+e,cy)-sdf(vag,cx-e,cy),gy=sdf(vag,cx,cy+e)-sdf(vag,cx,cy-e);const gl=hyp(gx,gy)||1;gx/=gl;gy/=gl;
      const tx=cx+r*gx,ty=cy+r*gy,aV=atan2(gy,gx);let sw=wr(atan2(-q[3],-q[2])-aV);if(wr(atan2(P[2*k+1]-cy,P[2*k]-cx)-aV)*sw<0)sw-=TAU*Math.sign(sw);   // (round by the angle itself)
      const t0=sarc(vag,tx,ty)*1000,ux=P[2*k]-tx,uy=P[2*k+1]-ty,ul=hyp(ux,uy)||1,dV=sarc(vag,tx+0.2*ux/ul,ty+0.2*uy/ul)*1000>t0?1:-1;
      E.tD=dV;E.tK=t0+dV*r*abs(sw)*1000-dV*sarc(sh,q[0],q[1])*1000;
      return {cx,cy,r,aV,sg:sw<0?-1:1,sw:abs(sw),t0,dV,wt:1700}});   // (wt: the vagina's wall under its mucosa, um)
    utO.fx=F;vgO.fx=F;vgO.fxV=true;vgO.fxH=[mn(F[0].t0,F[1].t0),mx(F[0].t0,F[1].t0)]}   // (fxH: the stretch of the vagina's outline between the two, which lies inside the cervix and above it)
  // Midline profile of the clitoris. The body turns down under the
  // symphysis; the paired crura diverge out of this section. A fibrous
  // tunic encloses the cavernous body and thins short of the glans.
  const clit=mkShape(strokeP([[-56,906],[-62,905],[-65,908],[-63,913.5],[-58,919],[-55,923.5]],
    [2.2,3.05,3,2.8,2.15,2.85],0.35),1,0.12,true);
  NEW(add('Clitoris',clit,0,(x,y,px,d)=>{
    const t=360*sstep(920500,917300,y),g=-1000*d;
    if(g<t){gLab='Tunica albuginea';fibro(x,y,px,0.82,575);return}
    cavernous(x,y,px,'Erectile tissue',g-t);
    gLab=(y>920000?'Glans':'Corpus cavernosum')+' · '+gLab.toLowerCase()
  },{sex:0}));
  // The urethra, drawn along its length. Male: from the neck of the bladder through the prostate, then the short membranous part inside its sphincter,
  // then the bulb of the penis, where it turns forward and up under the pubic symphysis to enter the shaft. Female: short and straight, down and
  // forward to open in front of the vagina.
  // In the male the bladder lies on the prostate, whose axis runs down and forward from the neck of the bladder to its apex behind the lower border of
  // the symphysis. Below the apex the urethra passes through its sphincter and the perineal membrane into the bulb of the penis, which hangs beneath
  // the membrane under the skin of the perineum and runs forward into the corpus spongiosum of the shaft.
  const blS=EL(-46,880,14,10,0,7,true),blM=EL(-44,869,15,10.5,0.25,7,true),uM={muc:mucUro,cut:20,mH:0.05,mE:0.48};
  const rPro=Object.assign({name:'Prostatic urethra',tm:260,tsm:0,tmp:0,tad:0,lace:'Internal urethral sphincter'},uM);
  const rMem={name:'Membranous urethra',tm:260,tsm:0,tmp:1500,tad:0,muc:mucUrethra,cut:20,mH:0.05,mE:0.456,
    wf:membranousSphincter};
  const rSpo=Object.assign({},rMem,{name:'Spongy urethra',tmp:0}); // the sphincter tapers out over the join
  // The shaft of the penis is a part joined to the outline, drawn along the course `pen`. Its root lies inside the body: there the corpus spongiosum runs on
  // from the bulb round the urethra, and the corpus cavernosum ends in a rounded tip under the pubic symphysis, where its two crura part to either side.
  const pen=[[-68,903],[-84,921],[-95,950],[-96,985]],penCv=mkCurve(crSpline(pen,false,1),20,0.5);
  // (the last three points of the urethra's course lie on the axis of the corpus spongiosum of the shaft, 5.6 mm behind `pen`, so the two meet in line)
  const umC=[[-35.5,877.5],[-36.5,884],[-40,892],[-44.5,900],[-48,906],[-49.6,910.5],[-50.4,914.5],[-52.5,916.5],[-55.5,914.8],[-59,912.3],[-62,909.5],curvePt(penCv,0.3,5.6),curvePt(penCv,5,5.6),curvePt(penCv,10.6,5.6)];
  const sv=EL(-23.5,881,4.5,10.5,0.5,2),pro=EL(-41.5,895,10,12.5,0.55,2);
  const us=mkShape(strokeP(umC,[0.75,0.7,0.7,0.65,0.6,0.55,0.5,0.5],0.4),6.5,0.2,true);
  const ej=ejaculatoryTract(us,sv,pro);
  const cowper=bulbourethral(us);
  const urM=NEW(tubeOrg('Urethra',us,'uro',{arcs:[{l0:0,r:rPro},{l0:31.5,r:rMem},{l0:40,r:rSpo}],cv:mkCurve(crSpline(umC,false,0.4),5,0.25),blend:2.5,wob:0.01,
    ext:1.8,tm:260,tsm:0,tmp:1500,tad:0,sero:false,join:[blM],seed:944,sex:1}));
  NEW(add('Perineal membrane',ST([[-62.5,906],[-41,916.1],[-22,925]],0.45,2),0,(x,y,px)=>{gLab='Dense connective tissue';fibro(x,y,px,0.85,576)},{sex:1}));
  const bulb=mkShape(strokeP([[-27,929.6],[-35,926.6],[-44,921.8],[-52,916.5],[-58.5,912.3],[-62.5,908.5]],[6.4,7.3,6.3,5,3.8,3],0.5),3,0.25);
  const inSpong=(x,y)=>curveAt(penCv,x/1000,y/1000)&&cvS>0.2&&abs(cvN-5.6)<3;   // inside the corpus spongiosum of the shaft, which the bulb opens into
  NEW(add('Bulb of penis',bulb,0,(x,y,px,d)=>{
    const margin=d> -0.55&&inSpong(x,y)?1e6:-1000*d-350;
    if(margin<0){gLab='Tunica albuginea';fibro(x,y,px,0.8,575);return}
    // Keep the sinuses back from the urethra and the duct as well as the tunica.
    const u=1000*sdf(us,x/1000,y/1000)-260;
    const wall=x> -58000&&x< -45000?sMin(u,1000*sdf(cowper,x/1000,y/1000)-114,180):u;
    cavernous(x,y,px,'Corpus spongiosum',mn(margin,wall))},{sex:1,any:true}));
  add('Root of penis',SP([[-76.35,895.85],[-60.29,910.12],[-72.11,923.42],[-88.17,909.15]],0.5),0,(x,y,px)=>penisBody(x,y,px,{cv:penCv,root:true}),{sex:1});
  const bsm=NEW(add('Bulbospongiosus muscle',bulb,1.8,(x,y,px)=>{muscleX(x,y,px)},{sex:1,any:true}));
  // The perineal body lies between the distal vagina (the bulb in
  // the male) and the anterior fibres of the external anal sphincter.
  const perineal=(x,y,px)=>{gLab='Fibromuscular stroma';fibMus(x,y,px,1.02-0.6*vnoise(x/150,y/150,577)-0.4*vnoise(x/61+7,y/61+3,578),0.7)};
  NEW(add('Perineal body',SP([[-12.5,915],[-7,917.8],[-2,920],[5,928.8],[-4,931.9],[-12,932.5],[-17.8,929],[-16,920]],1),0,perineal,{sex:0}));
  const pbO=NEW(add('Perineal body',EL(-15.5,929.5,4.2,5.5,0.3,2),0,perineal,{sex:1}));
  easM.under=[bsm,pbO];
  const rUf={name:'Urethra',muc:mucUro,tm:300,tsm:450,tmp:1100,tad:200,cut:20,mH:0.043,mE:0.449,wf:femaleUrethralMuscle,sub:femaleUrethralPlexus},
    rUc=Object.assign({},rUf,{muc:femaleUrethralLining}),rUd=Object.assign({},rUc,{mH:0.16,mE:0.415});
  const ufC=[[-45.6,888],[-44.6,897],[-40.5,912],[-34,926],[-29.5,935],[-28,938.5]];
  const urF=NEW(tubeOrg('Urethra',mkShape(strokeP(ufC,0.7,0.4),6.5,0.2,true),'uro',{arcs:[{l0:0,r:rUf},{l0:8,r:rUc},{l0:21.3,r:rUd}],cv:mkCurve(crSpline(ufC,false,0.4),5,0.25),blend:4,
    ext:2.05,tm:300,tsm:450,tmp:1100,tad:200,sero:false,join:[blS],open:true,seed:945,sex:0}));
  add('Seminal vesicle',sv,0,seminalVesicle,{sex:1,duct:ej});   // behind the base of the bladder, its lower end against the back of the prostate
  const blO={muc:mucUro,tm:600,tsm:0,tmp:4200,tad:400,fA:1400,fP:5000,cut:20,mH:0.05,mE:0.48,sero:false,lace:'Detrusor muscle',subName:'Lamina propria'};
  // Both halves of the shared neck must precede the prostate. Otherwise its base cuts between detrusor and sphincter.
  const blMo=NEW(tubeOrg('Urinary bladder',blM,'uro',Object.assign({join:[urM],sex:1,strands:[13,20,70,78]},blO)));
  // Leave a cuff of fibromuscular stroma at the base (the joined wall reaches 5.95 mm from the bladder)
  // and beside the urethra, widening where the external sphincter begins at the apex.
  const cuff=(X,Y,r)=>sdf(blM,X,Y)<6.05+r||sdf(urM.sh,X,Y)<0.4+r+1.5*sstep(902,907,Y+r)
    ||Y>885&&Y<897&&X> -43&&X< -29&&sdf(ej,X,Y)<0.48+r;
  const pr=add('Prostate',pro,0,prostate,{cx:-41.5,cy:895,cuff,ur:us,sex:1});
  blMo.prostate=urM.prostate=pr.sh;
  urM.fray=urethralFray(urM);
  urM.fn=(x,y,px,d,o)=>{
    if(y>890000&&y<901000&&d> -0.4&&d<0.26&&prostaticDuct(x,y,px,pr))return;
    // Match the depth and cell count of the shaft over the last few mm of bulb.
    if(x< -66000&&curveAt(penCv,x/1000,y/1000)&&cvS>4){
      if(cvS>=8)return false;
      const w=sstep(4,7,cvS),g=mix(d,abs(cvN-5.6)-0.45,w)*1000;
      if(g>=260)return false;
      gOrg='Spongy urethra';
      const t=mix(sarc(o.sh,x/1000,y/1000)*1000,urethralArc(cvS,cvN<5.6?1:-1),w);
      penileLining(x,y,px,t,g,0);return}
    return tube(x,y,px,d,o)};
  const blF=tubeOrg('Urinary bladder',blS,'uro',Object.assign({join:[urF],sex:0,strands:[22,29,66,74]},blO));
  blMo.seed=blF.seed;
  // At the neck of the bladder the walls of bladder and urethra are drawn as one (see `mrg` in the tube): the folds die away, the layers ease from one to
  // the other, and the corner is rounded.
  // The bladder keeps its wall; the urethra starts out with the bladder's and thins to its own, which makes the muscular funnel of the bladder neck.
  for(const [bl,ur] of [[blF,urF],[blMo,urM]]){
    bl.mrg=[ur];bl.mrgW=0;ur.mrg=[bl];ur.mrgW=1;
    ur.ext=bl.ext+0.45;   // 5.65 mm including the rounding, within the 6.5 mm band of the urethra
    ur.mrgL=6000}
  blMo.ext=urM.ext;   // the rounded corner extends beyond the unjoined wall on the bladder side too
  uroLips(blF,urF,[[-46.5,890.4],[-44.4,890.3]]);
  uroLips(blMo,urM,[[-36.8,879.6],[-34.5,878.8]]);
  // How the bundles of smooth muscle lie in each wall. Those of the internal anal sphincter run round the canal, so nearly all are cut across.
  // The bladder and the urethra share theirs, and the muscle runs on unbroken at the neck.
  const along=(o,l0)=>(X,Y)=>{curveAt(o.cv,X,Y);return cvS-l0};
  for(const r of [rcF,rcMo]){r.weave=weave(330,10,0.04,0.88,0.106,1,r.sh);weaveEnd(r.weave,along(r,r.arcs[1].l0),1.2)}
  utO.weave=uterineWeave(utO.sh);
  weaveEnd(utO.weave,along(utO,21),4.6);utO.weave.fill=rCx.wf;
  vgO.weave=weave(240,13,0.46,0.34,0.271,2.1,vag);
  for(const [bl,ur] of [[blF,urF],[blMo,urM]])bl.weave=ur.weave=weave(430,20,0.52,0.28,0.178,0.9,bl.sh,600,4800,(X,Y)=>sdf(ur.sh,X,Y)>6.4);
  urF.weave=Object.assign({},urF.weave,{part:0.366,more:1});   // (its coat is thinner, so more of it is border)
  blMo.weave.fill=(x,y,px)=>{gLab='Fibromuscular stroma';prostateStroma(x,y,px)};
  addProstaticUC(urM,pr,blM);addProstaticCIS(urM,pr);
  add('Pubic symphysis',EL(-71,885,6,12.5,0.2,3),0,pubicJoint);
  spermaticTract(true);
  neckNodes(true);

  // ---- cavities ----
  const fatFill=(x,y,px)=>{fatLob(x,y,px)};
  add('Mediastinum',SP([[-46,312],[-18,304],[8,322],[30,360],[34,420],[30,480],[22,540],[6,566],[-10,548],[-30,514],[-73,494],[-70,440],[-60,380],[-48,340]],2),0,fatFill);
  // The peritoneal cavity: a slit between serous surfaces (see periF), and the fat of the folds it runs between. In front of the liver and above it
  // is the falciform ligament, and from the underside of the liver to the lesser curvature of the stomach the lesser omentum. From the greater
  // curvature the greater omentum hangs down in front of the transverse colon and the small intestine to a free edge; the colon itself hangs from
  // the transverse mesocolon, which runs back to the front of the pancreas. Behind the stomach is the lesser sac, and behind that the
  // retroperitoneum, round the pancreas and the great vessels. Below the mesocolon the loops of small intestine hang from the mesentery, whose root
  // crosses the third part of the duodenum with the superior mesenteric artery in it; each loop is free in the cavity except along its mesenteric
  // border, where the mesentery reaches it. In front of the sacrum lies the root of the sigmoid mesocolon. The pelvic peritoneum runs from the wall
  // over the uterus and down its back into the rectouterine pouch (in the male over the bladder and into the rectovesical pouch), and up the front
  // of the rectum; below it lies extraperitoneal fat, and in the male the mesorectum behind the rectum.
  {const cavP=crSpline([[-76,500],[-30,518],[-8,552],[0,600],[-12,650],[-22,740],[-6,790],[10,806],[24,850],[26,885],[8,912],[-30,926],[-64,908],[-80,870],[-84,800],[-84,640],[-86,560]],true,1.2);
   // The upper front of the cavity lies deep to the rectus abdominis. It leaves the older outline at (-84,640) and meets it again at (-76,500).
   const at=(X,Y)=>{for(let i=0;i<cavP.length;i+=2)if(cavP[i]===X&&cavP[i+1]===Y)return i;throw new Error('outline point')},
     top=crSpline([[-84,680],[-84,640],[-83.4,605],[-82.6,570],[-81.8,540],[-80.3,515],[-76,500],[-66,494]],false,1.2),
     ta=top.findIndex((v,i)=>!(i&1)&&v===-84&&top[i+1]===640),tb=top.findIndex((v,i)=>!(i&1)&&v===-76&&top[i+1]===500),
     cav=mkShape(cavP.slice(0,at(-84,640)).concat(top.slice(ta,tb)),2,1.944254911298342,true,[-92.22812606528612,492.41241610332924]);
   abwTables(body,cav);
   const sl=(p,sex)=>{const P=crSpline(p,false,0.4),c=mkCurve(P,1.2,0.2);let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;
     for(let i=0;i<P.length;i+=2){x0=mn(x0,P[i]);x1=mx(x1,P[i]);y0=mn(y0,P[i+1]);y1=mx(y1,P[i+1])}c.P=P;c.bx=[x0-1,y0-1,x1+1,y1+1];if(sex!==undefined)c.sex=sex;return c};
   // Slits between two folds. Each starts and ends inside an organ or the wall; where it leaves an organ it passes through a point of that organ's
   // outer surface at which the slit beside the organ (below) begins or ends.
   const f2=sl([[-73.4,642.2],[-74.49,642.85],[-78,646.2],[-82,648.6],[-86.2,650.2]]),   // below the falciform ligament: the top of the greater omentum
     f3=sl([[-61.6,579],[-62.2,584],[-62,588.04],[-61.9,589.6]]),   // the front of the lesser omentum
     f4=sl([[-54.9,643.5],[-55.02,645.16],[-55.7,651],[-56,657],[-55.8,663.5],[-55.6,670.4]]),   // the lowest part of the lesser sac, behind the omentum where it runs from the stomach to the colon
     s1=sl([[-56.2,682.4],[-55.29,683.31],[-52.6,683.2],[-48.5,679.5],[-44,673.5],[-40,666.5],[-37,659.5],[-34.4,655.8]]),   // the underside of the transverse mesocolon
     g1=sl([[-71.9,682.6],[-72.7,683.3],[-74.9,689.5],[-75.9,697],[-75.5,704.5],[-73.3,712.42],[-72.5,713]]),   // the back of the greater omentum, from loop to loop,
     g2=sl([[-72.1,722.9],[-72.82,723.29],[-74.8,728],[-75.5,732],[-74.7,737],[-72.69,740.78],[-71.9,741.3]]),
     g3=sl([[-71.8,750.8],[-72.55,751.13],[-74.6,756],[-75.5,760.5],[-75.1,765],[-73.42,768.35],[-72.6,768.9]]),
     g4=sl([[-72.5,779.2],[-73.28,779.57],[-75.3,785.5],[-77.3,792.5],[-79.6,799.2],[-82.3,804.4],[-86.3,807.6]]),   // and round its free edge to the wall
     p5f=sl([[-85.8,848.6],[-80,849.3],[-72,849.6],[-64.5,849],[-59.17,848],[-58.2,847.8]],0),   // the pelvic peritoneum, from the wall to the front of the uterus
     p7f=sl([[3.6,876.6],[6.13,876.5],[9.6,876.6],[13.215,876.5],[14.2,876.6]],0),   // the bottom of the rectouterine pouch, from the posterior fornix to the rectum
     p5m=sl([[-85.8,844.8],[-78,848],[-69.5,852.3],[-62.2,855.8],[-56.97,858.22],[-55.9,859.1]],1),   // from the wall onto the bladder
     p7m=sl([[-27.4,869.2],[-26.39,869],[-20,868.6],[-13.082,867],[-12.1,866.8]],1);   // the bottom of the rectovesical pouch
   // Surfaces of organs that face the cavity. (T: mm from the outline to the outer surface; m: where the slit beside it is open)
   const gS=gut.sh,aoD=ORG.find(o=>o.name==='Descending aorta'),ang=(cx,cy,X,Y)=>atan2(Y-cy,X-cx);
   const utT=(X,Y)=>{curveAt(utO.cv,X,Y);const l=cvS,w=0.5*sstep(7,0,abs(l-21));return (l<21?mix(10.1,14.4,w):mix(14.4,10.1,w))*(l<9?sqrt(mx(0,1-(9-l)*(9-l)/81)):1)};   // (as the uterus's wall is laid out: see its arcs)
   // The transverse mesocolon meets the bowel between the end of the
   // lesser sac (f4) and the underside of the fold (s1). Start the
   // inferior slit where s1 actually meets the wall. Keep mesothelium
   // across the mouth of each slit and taper the fat as it approaches.
   const freeStart=0.7063;
   tco.mesocolicAt=(X,Y)=>{
     const a=ang(-64,676,X,Y);
     if(a>=freeStart||a< -0.75)return 0;
     if(abs(a)>0.66&&curveAt(a<0?f4:s1,X,Y))return sstep(PWG/1000,0.26,cvN);
     return 1
   };
   const os=[
     {sh:liv.sh,T:0,m:(X,Y)=>sstep(-80,-78.5,X)*sstep(-43.5,-45.5,X)*sstep(562,567,Y),bx:[-82,562,-42,583]},   // the underside of the liver, up to the fissure the lesser omentum is attached in
     {sh:gS,T:4.8,m:(X,Y)=>{const a=sarc(gS,X,Y);return a>=784.13&&a<=839.02?1:a>=712.46&&a<=769.25?sstep(712.46,714.5,a):0},bx:[-82,575,-19,653]},   // the stomach: in front, between the two omenta; behind, the lesser sac
     {sh:tco.sh,T:(X,Y)=>1.27+colicCoat(X,Y)/1000,m:(X,Y)=>{const a=ang(-64,676,X,Y);return a>=freeStart&&a<=2.4435?1:0},bx:[-78,672,-50,690]},   // the transverse colon, below, between its mesocolon and the omentum
     {sh:aoD.sh,T:1.5,m:(X,Y)=>sstep(713,718,Y)*sstep(749,744,Y),bx:[-27,710,-15,752]},   // the aorta, below the root of the mesentery
     {sh:utO.sh,T:utT,sex:0,m:(X,Y)=>{curveAt(utO.cv,X,Y);return cvN>0?sstep(20.8,23,cvS):1},bx:[-62,826,5,874]},   // the uterus, all but the front of the cervix
     {sh:vgO.sh,T:2.4,sex:0,m:(X,Y)=>X>2&&Y<876.5?1:0,bx:[1,868,8,878]},   // the posterior fornix of the vagina
     {sh:rcF.sh,T:2.57,sex:0,m:(X,Y)=>{curveAt(rcF.cv,X,Y);return cvS<0.05||cvN<0&&cvS<75.018?1:0},bx:[-10,794,16,878]},   // the rectum: its top, and its front down to the pouch
     {sh:blMo.sh,T:3,sex:1,m:(X,Y)=>{const a=ang(-44,869,X,Y);return a>=-2.4494&&a<=0?1:0},bx:[-64,850,-24,872]},   // the male bladder, from the front of its dome to the pouch
     {sh:rcMo.sh,T:2.57,sex:1,m:(X,Y)=>{curveAt(rcMo.cv,X,Y);return cvS<0.05||cvN<0&&cvS<66.591?1:0},bx:[-17,794,12,870]}];
   // Follow the same reflection on the organ and on the fat facing it. Below the
   // pouch and on the back of the rectum the connective tissue is adventitia.
   for(const o of [utO,vgO,rcF,rcMo])o.seroAt=os.find(c=>c.sh===o.sh).m;
   // Each loop of small intestine is free in the cavity but for its mesenteric border, which faces the root of the mesentery or the way to it.
   loops.forEach(([l,o],i)=>{const cx=l[0],cy=l[1],ph=mesD[i]*PI/180,r=mx(l[2],l[3])+3;
     os.push({sh:o.sh,T:1.55,sex:o.sex,m:(X,Y)=>sstep(0.33,0.44,abs(wrapA(atan2(Y-cy,X-cx)-ph))),bx:[cx-r,cy-r,cx+r,cy+r],loop:o})});
   // The regions of fat, each outlined through the slits that bound it (and elsewhere inside an organ or beyond the wall).
   const P=(...a)=>{const o=[];for(const q of a){if(q.P){for(let i=0;i<q.P.length;i+=2){const j=q.rev?q.P.length-2-i:i;o.push(q.P[j],q.P[j+1])}}else o.push(q[0],q[1])}return mkShape(o,1,0.5)};
   const rv=c=>({P:c.P,rev:true}),pc={cav,front:true},R=[],reg=(name,sh,pe,sex)=>{const o=add(name,sh,0,periF,{pc,pe,tcl:periCull});if(sex!==undefined)o.sex=sex;R.push(o);return o};
   NEW(reg('Falciform ligament',P([-100,480],[-32,480],[-32,528],[-40,545],[-50,560],[-61.6,577.5],f3,[-62.5,591],[-70,608],[-72.3,640],f2,[-100,651])));
   NEW(reg('Lesser omentum',P([-32,480],[5,480],[5,594],[-24.5,594],[-30,584],[-45,587],[-58,590.5],rv(f3),[-61.6,577.5],[-50,560],[-40,545],[-32,528])));
   NEW(reg('Retroperitoneum',P([-24.5,594],[5,594],[5,712],[-26,712],[-30,705],[-31,695],[-32.5,684],[-32,675],[-31.5,660],[-32,646],[-33.5,643],[-40,640],[-54.5,641],[-50.2,630.5],[-38.6,615.5],[-24.5,600])));
   NEW(reg('Transverse mesocolon',P(f4,[-58,676],s1,[-33.5,650],[-33.5,643],[-40,640],[-54.5,641])));
   hgPeritoneum();
   NEW(reg('Greater omentum',P(f2,[-100,650],[-100,808],rv(g4),[-66,774],rv(g3),[-66,746],rv(g2),[-66,718],rv(g1),[-62,676],rv(f4),[-60,647],[-68,645]),()=>1));
   NEW(reg('Extraperitoneal fat',P([-100,848.6],p5f,[-50,852],[-40,861],[-30,865.3],[-22,868.5],[-12,871],[-4,872],[2.8,874],p7f,[16,890],[12,930],[-100,930]),undefined,0));
   NEW(reg('Extraperitoneal fat',P([-100,844.8],p5m,[-50,860],[-35,860],[-29,866],p7m,[-8,872],[-4,890],[-4,925],[-100,925]),undefined,1));
   NEW(reg('Mesorectum',P([12,856],[40,856],[40,925],[12,925]),undefined,1));
   NEW(reg('Sigmoid mesocolon',P([-24,776],[2,776],[4,800],[6.5,840],[14.5,875],rv(p7f),[2.5,873],[-2,868],[-3,858],[-12,843],[-22,812]),undefined,0));
   NEW(reg('Sigmoid mesocolon',P([-14,776],[2,776],[4,800],[-4,850],rv(p7m),[-33,860],[-20,846],[-8,826],[-10,800]),undefined,1));
   reg('Mesentery',cav,(X,Y)=>mx(sstep(-58,-62,X),sstep(744,750,Y)));   // (what is left: the mesentery, in its old place in the list)
   const SL=[f2,f3,f4,s1,g1,g2,g3,g4,p5f,p7f,p5m,p7m];
   for(const o of R){const b=[o.sh.bx0-1,o.sh.by0-1,o.sh.bx1+1,o.sh.by1+1],hit=c=>c.bx[0]<b[2]&&c.bx[2]>b[0]&&c.bx[1]<b[3]&&c.bx[3]>b[1];o.pcS=SL.filter(hit);o.pcO=os.filter(hit)}
   S.folds={os,R};addMesentericDesmoid()}

  addBCC();

  // The breast, with the nipple standing on its outline and the areola round it. Its hair is vellus; on the areola and the nipple there are only
  // sebaceous glands without a hair (bare), and none where an areolar gland or a lactiferous duct opens. The areolar glands stand two to each side of the nipple in this plane.
  idcBreast();
  npO=nipBuild(crSpline([[-66,372],[-88,380],[-112,402],[-126,430],[-130,444],[-123,458],[-104,470],[-84,474],[-76,440],[-70,400]],true,1.2),-126,431);
  const brS=mkShape(npO.poly,6,0.3,true);npO.sh=brS;
  {const O=npO,sAt=v=>{let a=8,b=-8;for(let k=0;k<40;k++){const m=(a+b)/2;if(sdf(brS,O.ox+O.nx*m+O.tx*v,O.oy+O.ny*m+O.ty*v)>0)a=m;else b=m}return sarc(brS,O.ox+O.nx*a+O.tx*v,O.oy+O.ny*a+O.ty*v)*1000};
    O.mg=[-(NPW+10.3),-(NPW+4.2),NPW+5.1,NPW+11].map(sAt);
    brS.hz=hairZones(brS,(sx,X,Y)=>{const dx=X-O.ox,dy=Y-O.oy;return abs(dx*O.tx+dy*O.ty)<NPW+NPA&&dx*O.nx+dy*O.ny>-6?(nipMgNear(sarc(brS,X,Y)*1000,750)||nipDuctD(X*1000,Y*1000)<360?0:5):1},null,()=>0.55);for(const T of brS.hz)T.bare=true}
  // ---- parts joined to the outline ----
  addTrophoblastSites(ORG,utO);
  // In front of the spine. Longus capitis and, behind it, rectus capitis anterior are attached to the clivus; longus colli begins on the tubercle of the
  // atlas. Longus capitis ends where it leaves the section for the transverse processes. They stand last, so that all else is drawn over their edges.
  {const mk=(P,b,h)=>mkShape(crSpline(P,true,0.5),b,h),
     lc=mk([[-15.5,127.6],[-15.15,130.6],[-14.3,133.4],[-13.65,136],[-13.4,139],[-13.85,142.5],[-13.65,147],[-13.4,153],[-13.15,160],[-13.05,166],[-12.95,172],[-12.85,180],[-12.85,190],[-12.9,200],[-12.75,208],[-12.55,214],[-12.4,217],
       [-12.32,213],[-12,206],[-11.75,198],[-11.55,188],[-11.5,180],[-11.75,174],[-12.15,168.5],[-12.15,165],[-11.75,161.5],[-10.9,157],[-9.4,150],[-7.7,142],[-6.2,134],[-5.3,127.6]],1,0.2),
     ra=mk([[-4.95,127.6],[-5.85,134],[-7.35,142],[-9.05,150],[-10.1,156],[-10.4,160.5],[-8,161.5],[-4,160],[1.5,158.5],[2,150],[0.8,142],[-0.6,135],[-1.6,127.6]],1,0.2),
     co=mk([[-11.95,168.6],[-11.5,172.5],[-11.22,176],[-11.2,182],[-11.27,188],[-11.45,198],[-11.72,206],[-12.05,214],[-12.25,218.5],[-12.1,224],[-11.85,231],[-11.35,238],[-10.6,244],[-9.95,250],[-9.55,256],[-9.2,261],[-8.3,266],[-7.4,272],[-6.75,277],[-6.5,283],[-6.15,290],[-5.7,297],[-5.2,303],[-4.6,308],[-2,313],[2.8,317],
       [3.2,314],[2,309],[0.5,303],[-1,297],[-2.8,288],[-4.3,281],[-6,270],[-7,260],[-7.5,250],[-8.4,240],[-8.9,228],[-9,215],[-9.1,200],[-9.4,185],[-9.3,174],[-10.2,169.4]],1,0.2);
   NEW(add('Longus capitis',lc,0,prevertebral,{bone:S.sph,cx:0,sx:1}));
   NEW(add('Rectus capitis anterior',ra,0,prevertebral,{bone:S.sph,cx:-0.27,sx:0.963}));
   NEW(add('Longus colli',co,0,prevertebral,{bone:null,cx:0.05,sx:0.9987}));
   NEW(add('Retropharyngeal space',mk([[-17.4,127.6],[-15.6,133],[-14.7,137],[-15,142],[-14.6,153],[-14.2,165],[-14,185],[-14,205],[-13.4,220],[-12.7,235],[-11.6,245],[-10.7,255],[-10.3,261],[-8.7,270],[-7.8,280],[-7.2,290],[-6.4,303],[-5.6,312],[3,318.5],
     [4,316],[2,306],[-1.5,288],[-5,270],[-7,250],[-8.4,230],[-9,205],[-9,175],[-8,163],[-3,160],[3,158],[1.6,145],[-0.5,133],[-1,127.6]],0.6,0.25),0,retropharyngeal,{mus:[lc,ra,co]}))}
  const scrotum=SP([[-58,915],[-45,917],[-35,935],[-34,960],[-43,978],[-57,981],[-69,967],[-71,941],[-66,923]],6,true,0.5);
  scrotum.hz=hairZones(scrotum,()=>2);
  return finishPlane({name:'Sagittal',body,ORG,gravid:{displaced,uterus:utO},moved:desmoidMoved(ORG),wall:sagWall,apps:[
    {sh:brS,sex:0,wall:breastWall},
    {sh:mkShape(strokeP(pen,[12,12.5,13,13.5],1),6,0.5,true),sex:1,wall:penisWall,cv:penCv},
    {sh:scrotum,sex:1,wall:scrotalWall}],
    // the male perineum is fuller than the female: the bulb of the penis lies under its skin
    more:[{sh:bwO.sh},{sh:SP([[-62,921],[-54,929],[-46,935.5],[-37,941],[-27,945],[-17,946.5],[-8,945.6],[0,944.2],[7,942.6],[13,941.3],[19,939.5],[23,932],[8,925],[-20,918],[-45,912],[-60,912],[-66,916]],6,false,0.5),sex:1}]});
}
