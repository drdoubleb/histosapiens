// ===== anatomy: a coronal whole-mount, all coordinates in mm (x: midline 0, viewer's left negative; y: vertex 0, soles 1753) =====
const S={},PL=[];let ORG=[],seedOff=0;
function SP(pts,band,arc,h){return mkShape(crSpline(pts,true,1.2),band,h,arc)}
function EL(cx,cy,rx,ry,rot,band,arc){return mkShape(ellP(cx,cy,rx,ry,rot),band,0,arc)}
function ST(pts,R,band,arc){return mkShape(strokeP(pts,R),band,0,arc)}
function add(name,sh,ext,fn,extra){const o=Object.assign({name,sh,ext,fn},extra||{});ORG.push(o);return o}
// Tube organs take the seed of their patterns from their place in the list, so an organ added later in the project is passed through NEW(),
// which keeps every older organ's seed, and with it its exact appearance, as it was.
function NEW(o){seedOff++;return o}
function tubeOrg(name,sh,kind,p){
  const L=sh.L*1000,o=Object.assign({name,sh,fn:tube,kind,seed:300+ORG.length-seedOff,vil:0,fA:0,fP:1,fN:2,axial:false,sero:true,tsm:400,tmp:700,tad:150},p);
  if(o.fA){o.fN=Math.max(2,2*Math.round(L/o.fP/2));o.fP=L/o.fN}
  o.cP=L/Math.max(1,Math.round(L/3800));
  if(o.ext===undefined)o.ext=(o.tm+o.tsm+o.tmp+o.tad)/1000;
  o.jm=(o.fA+o.vil)/1000+0.25;   // how far its mucosa reaches into its own lumen (see `join` in the sampler)
  ORG.push(o);return o;
}
function buildCoronal(){
  ORG=[];seedOff=0;
  const half=[[0,0],[38,5],[65,32],[77,78],[76,122],[70,158],[62,190],[54,212],[51,238],[53,266],
    [80,286],[135,296],[190,308],[226,336],[241,392],[249,470],[251,560],[262,640],[274,720],[280,790],
    [292,832],[300,884],[298,936],[284,968],[262,972],[244,940],[236,880],[232,802],
    [218,722],[204,642],[196,572],[186,502],[178,442],[171,402],[165,388],
    [159,412],[157,470],[156,540],[154,610],[156,680],[164,750],[175,820],[181,880],
    [179,960],[171,1060],[159,1160],[149,1240],[146,1300],[150,1370],[142,1460],[124,1560],[116,1630],
    [122,1690],[140,1725],[136,1749],[100,1753],[70,1741],[62,1700],
    [64,1640],[66,1560],[64,1460],[62,1360],[56,1280],[52,1220],[46,1130],[38,1030],[27,953],[0,926]];
  S.body=mkShape(crSpline(mirrorHalf(half),true,2),22,2,true);
  const both=f=>{f(1);f(-1)};
  const sgn=(pts,s)=>s<0?flipX(pts):pts;

  // ---- airway, thyroid, neck vessels ----
  S.trachea=SP([[0,227],[7.5,229],[8.5,245],[8.5,300],[9,338],[17,352],[38,377],[47,391],[42,397],[31,389],[12,368],[0,361],[-11,367],[-27,384],[-35,392],[-40,387],[-32,372],[-16,352],[-9,338],[-8.5,300],[-8.5,245],[-7.5,229]],4,true);
  tubeOrg('Trachea and bronchi',S.trachea,'resp',{muc:mucResp,tm:250,tsm:1500,tmp:0,tad:500,cut:14,mH:0.5,mE:0.5,axial:true,sero:false});
  both(s=>add('Thyroid',SP(sgn([[12.2,252],[19,245],[28,251],[32.5,270],[29,290],[20,299],[13,292],[12,272]],s),2),0,thyroid));
  both(s=>add('Parathyroid gland',EL(s*26,303.5,2.4,3.4,s*0.3,2),0,parathyroid));
  both(s=>add('Common carotid artery',ST(sgn([[40,232],[41,262],[39,289]],s),3.3,3,true),0,vessel,{w:1000,art:true}));
  both(s=>add('Internal jugular vein',ST(sgn([[52,236],[54,264],[51,289]],s),5.2,2,true),0,vessel,{w:450,art:false}));
  for(const o of ORG)if(o.fn===vessel)o.ext=o.w/1000;

  // ---- heart and great vessels ----
  add('Aorta',ST([[6,410],[3,380],[9,356],[22,349],[32,360],[33,392]],11.5,4,true),1.8,vessel,{w:1800,art:true});
  add('Left ventricle',EL(46,478,20,37,-0.4,2),0.05,chamber);
  add('Right ventricle',EL(-14,484,16,31,0.15,2),0.05,chamber);
  add('Right atrium',EL(-22,426,12,15,0,2),0.05,chamber);
  add('Left atrium',EL(28,418,13,11,0,2),0.05,chamber);
  add('Heart',SP([[-6,392],[18,388],[42,398],[62,420],[77,455],[84,492],[80,520],[63,533],[30,537],[-5,534],[-29,521],[-39,492],[-38,452],[-30,416]],4),0,heart);

  // ---- lungs, diaphragm ----
  add('Left lung',SP([[44,312],[72,314],[106,330],[131,364],[139,430],[138,500],[135,558],[112,551],[97,544],[93,515],[89,470],[76,428],[56,402],[49,380],[48,345]],2),0,lung);
  add('Right lung',SP([[-44,312],[-72,314],[-106,330],[-131,364],[-139,430],[-138,500],[-135,558],[-110,550],[-70,541],[-44,537],[-43,500],[-44,455],[-39,418],[-28,394],[-16,368],[-15,336]],2),0,lung);
  add('Diaphragm',ST([[-137,566],[-100,556],[-55,547],[0,543.5],[40,545],[90,553],[137,566]],2,2),0,(x,y,px)=>{muscle(x,y,px,1,0)});

  // ---- skeleton ----
  const B=(name,sh,ct,red)=>add(name,sh,0,(x,y,px,d)=>{bone(x,y,px,-d,ct,red)});
  const ribY=[332,358,384,410,436,462,488,514,540,566],ribX=[116,137,143,146,147,147,146.5,145.5,144,143];
  both(s=>{for(let i=0;i<10;i++)B('Rib',EL(s*ribX[i],ribY[i],4.3,7.5,0,2),0.9,0.85)});
  both(s=>B('Clavicle',ST(sgn([[30,297],[88,301],[150,312]],s),5.2,3),1.3,0.8));
  both(s=>B('Humerus',mkShape(strokeP(sgn([[196,336],[200,356],[206,440],[213,540],[221,598]],s),[20,15,10.5,10.5,19]),7),3.4,0.25));
  both(s=>B('Radius',ST(sgn([[240,622],[256,720],[268,790]],s),[7,6,8],4),2,0));
  both(s=>B('Ulna',ST(sgn([[218,618],[234,720],[247,792]],s),[8,6,5.5],4),2,0));
  both(s=>B('Carpal bones',EL(s*262,813,16,10,0,3),0.7,0));
  both(s=>{for(let i=0;i<4;i++)B('Metacarpal and phalanges',ST(sgn([[250+i*8.5,829],[248.5+i*10.5,890],[247+i*12,944]],s),3.6,3),1,0)});
  both(s=>B('Ilium',ST(sgn([[146,812],[132,848],[110,876]],s),[5,7,10],4),1.5,0.85));
  both(s=>B('Femur',mkShape(strokeP(sgn([[96,896],[110,904],[128,920],[128,952],[120,1050],[108,1160],[101,1215],[100,1232]],s),[21,13,15,15,13.5,14.5,26,33]),8),5,0.3));
  both(s=>add('Knee joint cartilage',EL(s*99,1267,30,4.2,0,2),0,(x,y,px,d)=>{cartilage(x,y,px,-d*1000)}));
  both(s=>B('Tibia',mkShape(strokeP(sgn([[96,1298],[98,1340],[98,1450],[93,1600],[92,1622]],s),[29,17,13,13,17]),7),4.5,0.1));
  both(s=>B('Fibula',ST(sgn([[131,1304],[124,1450],[113,1612]],s),[6,5.5,7],4),2,0));
  both(s=>B('Tarsal bones',EL(s*94,1672,22,26,0,3),1,0));

  // ---- abdomen ----
  // The pancreas and duodenum lie in front of the kidneys and adrenals: the head of the pancreas in the curve of the duodenum, its tail towards the spleen.
  add('Pancreas',mkShape(strokeP([[-27,710],[-25,700],[-6,701],[22,699],[50,695],[76,690]],[11,12,10,9,8,5.5]),2),0,pancreas);
  const duo=NEW(tubeOrg('Duodenum',ST([[35,667],[12,672],[-16,676],[-38,681],[-45,696],[-44,716],[-36,729],[-10,732],[10,729],[22,718],[25,711]],4.5,4,true),'gi',
    {seed:941,muc:mucSmall,tm:300,tsm:900,vil:680,fA:1500,fP:6500,cut:30,mH:0.42,mE:0.42,sub:brunner,axial:true}));
  // the right kidney sits lower than the left, under the liver; each adrenal caps the upper pole of its kidney
  S.adR=SP([[-66,692],[-56,679],[-45,689],[-54,696]],3,true);S.adL=SP([[66,690],[72,679],[84,677],[90,684],[80,689]],3,true);
  add('Adrenal gland',S.adR,0,adrenal);add('Adrenal gland',S.adL,0,adrenal);
  const K=[[0,-55],[15,-47],[25,-27],[23,-12],[18,0],[23,12],[25,27],[15,47],[0,55],[-16,48],[-27,27],[-30,0],[-27,-27],[-16,-48]];
  const kid=(cx,cy,rot,fl)=>{const sh=mkShape(crSpline(xform(K,cx,cy,rot,fl),true,1.2),13),c=xform([[11,0]],cx,cy,rot,fl)[0];
    // nine pyramids around the sinus, of somewhat unequal width, the first pointing straight away from the hilum
    const pn=9,p0=atan2(cy-c[1],cx-c[0]),pc=[],ps=[],pj=[];for(let k=0;k<pn;k++){pc.push(cos(p0+k*TAU/pn));ps.push(sin(p0+k*TAU/pn));pj.push((h2(k,fl?1:0,128)-0.5)*0.34)}
    return add('Kidney',sh,0,kidney,{cx,cy,sx:c[0],sy:c[1],pn,p0,pc,ps,pj,sin:mkShape(ellP(c[0],c[1],9,19,rot),5),pel:mkShape(ellP(c[0],c[1],6,16,rot),2)})};
  const kR=kid(-79,752,-0.12,false),kL=kid(80,740,0.12,true);
  add('Spleen',SP([[124,588],[134,594],[140,620],[137,650],[128,668],[120,661],[123,638],[122,608]],2),0,spleen);
  S.stomach=SP([[54,573],[82,569],[105,582],[113,610],[105,642],[85,665],[56,676],[31,673],[27,662],[41,654],[57,647],[69,632],[73,612],[65,596],[51,589],[45.7,577.3],[36.7,565.05],[27.7,552.8],[28.4,550],[31.3,550.2],[40.3,562.45],[49.3,574.7]],6,true);
  duo.join=[S.stomach];   // the pylorus opens into the duodenum
  tubeOrg('Stomach',S.stomach,'gi',{join:[duo.sh],muc:mucStomach,tm:1000,tsm:900,tmp:2600,tad:300,fA:2200,fP:9000,cut:40,mH:0.32,mE:0.62,
    alt:(X,Y)=>sstep(1,3,(X-47.5)*-0.592+(Y-576)*-0.806),altMuc:mucEso,altName:'Esophagus'});
  const loops=[[-36,772,10,9,0],[-6,766,11,9,0.5],[24,774,10,10,0],                    // (placed to leave the ureters a clear run down to the bladder)
    [-98,827,9.5,9,0],[-72,800,15,9,-0.25],[-30,802,10.5,9.5,0],[30,804,11,9,0.3],[60,826,10,9.5,0],[92,836,10,9,0],
    [-80,838,10,9,0],[-57,836,11,9.5,0.4],[-16,830,10,9,0],[16,834,11,9,0],[-44,862,10,8.5,0]];
  // pelvic organs that depend on sex (0 female, 1 male); four bowel loops give way to the uterus and adnexa
  tubeOrg('Uterus',mkShape(crSpline([[-8.5,829],[0,828],[8.5,829],[2,840],[0.9,848],[-0.9,848],[-2,840]],true,0.4),15.5,0.25,true),'gi',{muc:mucEndo,tm:3600,tsm:0,tmp:10500,tad:300,cut:60,mH:0.55,mE:0.32,lace:'Myometrium',sex:0});
  both(s=>tubeOrg('Fallopian tube',ST(sgn([[20,821],[31,818],[40,826],[42,836]],s),1.1,3.5,true),'gi',{muc:mucTubal,tm:260,tsm:0,tmp:650,tad:200,fA:650,fP:700,cut:25,mH:0.45,mE:0.45,axial:true,sex:0}));
  add('Ovary',EL(-40,846,9.5,6.5,0.2,2),0,ovary,{cx:-40,cy:846,sg:-1,sex:0});add('Ovary',EL(42,844,9.5,6.5,-0.2,2),0,ovary,{cx:42,cy:844,sg:1,sex:0});
  add('Prostate',EL(0,906.5,17,10.5,0,2),0,prostate,{cx:0,cy:906.5,sex:1});
  S.scrot=mkShape(crSpline(mirrorHalf([[0,920],[9,921.5],[19,935],[24,956],[21,976],[11,986.5],[0,988.5]]),true,1),6,0.5,true);
  both(s=>add('Testis',EL(s*11.5,958,9.3,15.5,s*-0.1,2),0,testis,{sex:1,app:1}));
  both(s=>add('Epididymis',EL(s*12,938.5,5.6,3.2,0,2),0,epididymis,{sex:1,app:1}));
  const maleOnly=l=>(l[0]===-16&&l[1]===830)||(l[0]===16&&l[1]===834)||(l[0]===-57&&l[1]===836)||(l[0]===-44&&l[1]===862);
  for(const l of loops){const p={muc:mucSmall,tm:300,vil:680,fA:1700,fP:6500,cut:30,mH:0.42,mE:0.42};if(maleOnly(l))p.sex=1;tubeOrg('Small intestine',EL(l[0],l[1],l[2],l[3],l[4],3.5,true),'gi',p)}
  const colon={muc:mucColon,tm:520,tsm:500,tmp:1300,tad:250,fA:2400,fP:14000,cut:26,mH:0.45,mE:0.4,axial:true};
  tubeOrg('Ascending colon',ST([[-124,716],[-125,760],[-123,800]],10,4.5,true),'gi',colon);
  tubeOrg('Descending colon',ST([[126,690],[127,760],[125,815]],9.5,4.5,true),'gi',colon);
  tubeOrg('Sigmoid colon',EL(58,862,13,10,0.4,4.5,true),'gi',Object.assign({},colon,{axial:false}));
  tubeOrg('Urinary bladder',EL(0,880,16,11,0,7,true),'uro',{muc:mucUro,tm:600,tsm:0,tmp:4200,tad:400,fA:1400,fP:5000,cut:20,mH:0.3,mE:0.45,sero:false,lace:'Detrusor muscle'});
  tubeOrg('Gallbladder',EL(-57,662,6.5,12.5,0.64,3,true),'gi',{muc:mucGB,tm:230,tsm:0,tmp:450,tad:350,fA:520,fP:640,cut:25,mH:0.4,mE:0.45});
  add('Liver',SP([[-134,574],[-100,561],[-52,552],[-6,553],[14,560],[24,571],[18,587],[5,606],[-30,629],[-70,661],[-105,691],[-128,701],[-137,672],[-139,622]],2),0,liver);
  // Ureters: from each renal pelvis down behind the bowel, over the iliac vessels, into the wall of the bladder.
  const uP={muc:mucUro,tm:380,tsm:0,tmp:900,tad:300,fA:330,fP:1500,cut:20,mH:0.3,mE:0.45,sero:false,axial:true};
  const urR=NEW(tubeOrg('Ureter',ST([[-66,763],[-60,774],[-54,792],[-46,815],[-35,838],[-25,858],[-15,871]],1.3,4,true),'uro',Object.assign({join:[kR.pel],seed:942},uP)));
  const urL=NEW(tubeOrg('Ureter',ST([[67,752],[61,763],[55,782],[47,808],[36,834],[25,858],[15,871]],1.3,4,true),'uro',Object.assign({join:[kL.pel],seed:943},uP)));
  // The great vessels and their branches. Arteries lie in front of veins except where the left renal vein crosses the aorta; the left common
  // iliac vein passes behind the right common iliac artery; in the thigh the vein is medial to the artery.
  const seg=(a,b,c)=>(X,Y)=>Y<850?a:Y<902?b:c,V=(n,pts,R,w,art,ex)=>NEW(add(n,ST(pts,R,4,true),w/1000,vessel,Object.assign({w,art},ex||{})));
  const lrv=V('Renal vein',[[58,744],[34,745],[8,745],[-10,746]],[3.6,3.8,4,4.2],400,false);
  const lra=V('Renal artery',[[14,739],[38,738],[59,736]],2.6,600,true);
  const iaN=seg('Common iliac artery','External iliac artery','Femoral artery'),ivN=seg('Common iliac vein','External iliac vein','Femoral vein');
  const iaL=V('Iliac artery',[[9,794],[27,821],[45,848],[55,876],[58,903],[57,960],[57,1040],[58,1108]],[5.8,5.2,4.6,4.2,4,3.8,3.4,2.6],800,true,{nameAt:iaN});
  const iaR=V('Iliac artery',[[6,794],[-13,820],[-36,845],[-52,874],[-58,903],[-57,960],[-57,1040],[-58,1108]],[5.8,5.2,4.6,4.2,4,3.8,3.4,2.6],800,true,{nameAt:iaN});
  const ao=add('Abdominal aorta',ST([[8,552],[9,650],[8,792]],8.5,3,true),1.5,vessel,{w:1500,art:true});
  const ivc=add('Inferior vena cava',ST([[-15,548],[-14,650],[-13,792]],9.5,2,true),0.6,vessel,{w:600,art:false});
  const rrv=V('Renal vein',[[-18,756],[-40,755],[-57,756]],4,400,false);
  const rra=V('Renal artery',[[4,750],[-28,750],[-58,750]],2.6,600,true);
  const ivL=V('Iliac vein',[[-12,796],[6,813],[27,833],[41,857],[49,882],[50,904],[49,960],[49,1040],[53,1106]],[7,6.5,6,5.5,5,4.8,4.4,4,3],400,false,{nameAt:ivN});
  const ivR=V('Iliac vein',[[-15,796],[-30,829],[-44,856],[-51,882],[-50,904],[-49,960],[-49,1040],[-53,1106]],[7,6.5,6,5.5,5,4.8,4.4,3.8,3],400,false,{nameAt:ivN});
  ao.join=[lra.sh,rra.sh,iaL.sh,iaR.sh];for(const a of [lra,rra,iaL,iaR])a.join=[ao.sh];
  ivc.join=[lrv.sh,rrv.sh,ivL.sh,ivR.sh];for(const v of [lrv,rrv,ivL,ivR])v.join=[ivc.sh];
  kR.under=[urR,rra,rrv];kL.under=[urL,lra,lrv];
  both(s=>add('Axillary lymph node',EL(s*152,399,6.5,4.2,s*-0.5,3),0,lymphNode));
  both(s=>add('Inguinal lymph node',EL(s*38,918,6,4,0,3),0,lymphNode));   // medial to the femoral vein

  both(s=>add('Sciatic nerve',ST(sgn([[68,965],[66,1090],[68,1195]],s),3.2,2),0,nerve));
  both(s=>add('Parotid gland',EL(s*48,178,7,15,s*0.1,2),0,parotid));
  // ---- head ----
  add('Brainstem',SP(mirrorHalf([[0,100],[9,105],[11,126],[9,150],[6.5,176],[5.5,214],[0,217]]),2),0,brainstem);
  both(s=>add('Cerebellum',EL(s*29,126,22,13.5,s*-0.15,2),0,cerebellum,{cx:s*8,cy:127,sg:s}));
  both(s=>add('Lateral ventricle',EL(s*10,64,9,3.2,s*0.5,2),0.012,ventricle));
  S.cerebrum=SP(mirrorHalf([[0,13.3],[34.5,15.2],[54,33.8],[63.8,70],[62.6,100],[49,112.5],[28,109],[13,111.5],[0,113]]),20,true,0.7);
  add('Cerebrum',S.cerebrum,0,cerebrum,{sP:S.cerebrum.L/Math.round(S.cerebrum.L/13),fiss:true});
  S.cav=SP(mirrorHalf([[0,12],[35,14],[55,33],[65,70],[64,104],[56,130],[36,143],[12,147],[0,148]]),9);
  add('Skull',S.cav,7.4,skullFn);
  // ---- body cavities (loose fat between organs) ----
  const cavFat=(x,y,px)=>{fatLob(x,y,px)};
  add('Mediastinum and pleural space',SP(mirrorHalf([[0,300],[46,307],[108,325],[134,362],[142,430],[141,500],[138,566],[60,551],[0,546]]),2),0,cavFat);
  add('Mesentery',SP(mirrorHalf([[0,548],[60,551],[137,568],[142,620],[143,690],[147,760],[151,820],[140,872],[100,902],[50,914],[0,916]]),2),0,cavFat);
  return finishPlane({name:'Coronal',body:S.body,ORG,wall:bodyWall,apps:[{sh:S.scrot,sex:1,wall:scrotalWall}]});
}

function skullFn(x,y,px,d){
  if(d<0.25){gOrg='Meninges';csf(x,y,px);return}
  if(d<1.2){gOrg='Dura mater';gLab='Dense connective tissue';fibro(x,y,px,0.8,301);return}
  gOrg='Skull';bone(x,y,px,mn(d-1.2,7.4-d),1.6,0.8);
}
function finishPlane(P){
  for(const o of P.ORG){const s=o.sh,e=mx(o.ext,0)+0.01;o.x0=s.bx0-e;o.y0=s.by0-e;o.x1=s.bx1+e;o.y1=s.by1+e}
  for(const a of P.apps){a.x0=a.sh.bx0;a.y0=a.sh.by0;a.x1=a.sh.bx1;a.y1=a.sh.by1}
  return P;
}
