// ===== anatomy: a coronal whole-mount, all coordinates in mm (x: midline 0, viewer's left negative; y: vertex 0, soles 1753) =====
const S={},ORG=[];
function SP(pts,band,arc,h){return mkShape(crSpline(pts,true,1.2),band,h,arc)}
function EL(cx,cy,rx,ry,rot,band,arc){return mkShape(ellP(cx,cy,rx,ry,rot),band,0,arc)}
function ST(pts,R,band,arc){return mkShape(strokeP(pts,R),band,0,arc)}
function add(name,sh,ext,fn,extra){const o=Object.assign({name,sh,ext,fn},extra||{});ORG.push(o);return o}
function tubeOrg(name,sh,kind,p){
  const L=sh.L*1000,o=Object.assign({name,sh,fn:tube,kind,seed:300+ORG.length,vil:0,fA:0,fP:1,fN:2,axial:false,sero:true,tsm:400,tmp:700,tad:150},p);
  if(o.fA){o.fN=Math.max(2,2*Math.round(L/o.fP/2));o.fP=L/o.fN}
  o.cP=L/Math.max(1,Math.round(L/3800));
  o.ext=(o.tm+o.tsm+o.tmp+o.tad)/1000;ORG.push(o);return o;
}
(function build(){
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
  S.adR=SP([[-66,670],[-56,657],[-45,667],[-54,674]],3,true);S.adL=SP([[70,697],[80,684],[92,694],[82,701]],3,true);
  add('Adrenal gland',S.adR,0,adrenal);add('Adrenal gland',S.adL,0,adrenal);
  const K=[[0,-55],[15,-47],[25,-27],[23,-12],[18,0],[23,12],[25,27],[15,47],[0,55],[-16,48],[-27,27],[-30,0],[-27,-27],[-16,-48]];
  const kid=(cx,cy,rot,fl)=>{const sh=mkShape(crSpline(xform(K,cx,cy,rot,fl),true,1.2),13),c=xform([[11,0]],cx,cy,rot,fl)[0];
    add('Kidney',sh,0,kidney,{cx,cy,mx:1,my:0,sin:mkShape(ellP(c[0],c[1],9,19,rot),5)})};
  kid(-79,730,-0.12,false);kid(80,754,0.12,true);
  add('Pancreas',mkShape(strokeP([[-34,706],[-10,702],[26,699],[60,694]],[13,11,10,7]),2),0,pancreas);
  add('Spleen',SP([[124,588],[134,594],[140,620],[137,650],[128,668],[120,661],[123,638],[122,608]],2),0,spleen);
  S.stomach=SP([[54,573],[82,569],[105,582],[113,610],[105,642],[85,665],[56,676],[31,673],[27,662],[41,654],[57,647],[69,632],[73,612],[65,596],[51,589],[45.7,577.3],[36.7,565.05],[27.7,552.8],[28.4,550],[31.3,550.2],[40.3,562.45],[49.3,574.7]],6,true);
  tubeOrg('Stomach',S.stomach,'gi',{muc:mucStomach,tm:1000,tsm:900,tmp:2600,tad:300,fA:2200,fP:9000,cut:40,mH:0.32,mE:0.62,
    alt:(X,Y)=>sstep(1,3,(X-47.5)*-0.592+(Y-576)*-0.806),altMuc:mucEso,altName:'Esophagus'});
  const loops=[[-22,742,11,9.5,0.3],[10,735,10,9,-0.2],[38,748,10.5,8.5,0.6],[-36,772,10,9,0],[-6,766,11,9,0.5],[24,774,10,10,0],
    [-96,812,9.5,9,0],[-64,800,16,9,-0.25],[-30,802,10.5,9.5,0],[0,797,10,9,0],[30,804,11,9,0.3],[60,826,10,9.5,0],[92,836,10,9,0],
    [-80,838,10,9,0],[-48,832,11,9.5,0.4],[-16,830,10,9,0],[16,834,11,9,0],[-40,862,10,8.5,0]];
  // pelvic organs that depend on sex (0 female, 1 male); four bowel loops give way to the uterus and adnexa
  tubeOrg('Uterus',mkShape(crSpline([[-8.5,829],[0,828],[8.5,829],[2,840],[0.9,848],[-0.9,848],[-2,840]],true,0.4),15.5,0.25,true),'gi',{muc:mucEndo,tm:3600,tsm:0,tmp:10500,tad:300,cut:60,mH:0.55,mE:0.32,lace:'Myometrium',sex:0});
  both(s=>tubeOrg('Fallopian tube',ST(sgn([[20,821],[31,818],[40,826],[42,836]],s),1.1,3.5,true),'gi',{muc:mucTubal,tm:260,tsm:0,tmp:650,tad:200,fA:650,fP:700,cut:25,mH:0.45,mE:0.45,axial:true,sex:0}));
  add('Ovary',EL(-40,846,9.5,6.5,0.2,2),0,ovary,{cx:-40,cy:846,sg:-1,sex:0});add('Ovary',EL(42,844,9.5,6.5,-0.2,2),0,ovary,{cx:42,cy:844,sg:1,sex:0});
  add('Prostate',EL(0,906.5,17,10.5,0,2),0,prostate,{cx:0,cy:906.5,sex:1});
  S.scrot=mkShape(crSpline(mirrorHalf([[0,920],[9,921.5],[19,935],[24,956],[21,976],[11,986.5],[0,988.5]]),true,1),6,0.5,true);
  both(s=>add('Testis',EL(s*11.5,958,9.3,15.5,s*-0.1,2),0,testis,{sex:1,scr:true}));
  both(s=>add('Epididymis',EL(s*12,938.5,5.6,3.2,0,2),0,epididymis,{sex:1,scr:true}));
  const maleOnly=l=>(l[0]===-16&&l[1]===830)||(l[0]===16&&l[1]===834)||(l[0]===-48&&l[1]===832)||(l[0]===-40&&l[1]===862);
  for(const l of loops){const p={muc:mucSmall,tm:300,vil:680,fA:1700,fP:6500,cut:30,mH:0.42,mE:0.42};if(maleOnly(l))p.sex=1;tubeOrg('Small intestine',EL(l[0],l[1],l[2],l[3],l[4],3.5,true),'gi',p)}
  const colon={muc:mucColon,tm:520,tsm:500,tmp:1300,tad:250,fA:2400,fP:14000,cut:26,mH:0.45,mE:0.4,axial:true};
  tubeOrg('Ascending colon',ST([[-124,716],[-125,760],[-123,800]],10,4.5,true),'gi',colon);
  tubeOrg('Descending colon',ST([[126,690],[127,760],[125,815]],9.5,4.5,true),'gi',colon);
  tubeOrg('Sigmoid colon',EL(58,862,13,10,0.4,4.5,true),'gi',Object.assign({},colon,{axial:false}));
  tubeOrg('Urinary bladder',EL(0,880,16,11,0,7,true),'uro',{muc:mucUro,tm:600,tsm:0,tmp:4200,tad:400,fA:1400,fP:5000,cut:20,mH:0.3,mE:0.45,sero:false,lace:'Detrusor muscle'});
  tubeOrg('Gallbladder',EL(-18,635,6.5,12.5,0.55,3,true),'gi',{muc:mucGB,tm:230,tsm:0,tmp:450,tad:350,fA:520,fP:640,cut:25,mH:0.4,mE:0.45});
  add('Liver',SP([[-134,574],[-100,561],[-52,552],[-6,553],[14,560],[24,571],[18,587],[5,606],[-30,629],[-70,661],[-105,691],[-128,701],[-137,672],[-139,622]],2),0,liver);
  add('Abdominal aorta',ST([[8,552],[9,650],[8,792]],8.5,3,true),1.5,vessel,{w:1500,art:true});
  add('Inferior vena cava',ST([[-15,548],[-14,650],[-13,792]],9.5,2,true),0.6,vessel,{w:600,art:false});
  both(s=>add('Axillary lymph node',EL(s*152,399,6.5,4.2,s*-0.5,3),0,lymphNode));
  both(s=>add('Inguinal lymph node',EL(s*58,922,6,4,0,3),0,lymphNode));

  both(s=>add('Sciatic nerve',ST(sgn([[68,965],[66,1090],[68,1195]],s),3.2,2),0,nerve));
  both(s=>add('Parotid gland',EL(s*48,178,7,15,s*0.1,2),0,parotid));
  // ---- head ----
  add('Brainstem',SP(mirrorHalf([[0,100],[9,105],[11,126],[9,150],[6.5,176],[5.5,214],[0,217]]),2),0,brainstem);
  both(s=>add('Cerebellum',EL(s*29,126,22,13.5,s*-0.15,2),0,cerebellum,{cx:s*8,cy:127,sg:s}));
  both(s=>add('Lateral ventricle',EL(s*10,64,9,3.2,s*0.5,2),0.012,ventricle));
  S.cerebrum=SP(mirrorHalf([[0,13.3],[34.5,15.2],[54,33.8],[63.8,70],[62.6,100],[49,112.5],[28,109],[13,111.5],[0,113]]),20,true,0.7);
  add('Cerebrum',S.cerebrum,0,cerebrum,{sP:S.cerebrum.L/Math.round(S.cerebrum.L/13)});
  S.cav=SP(mirrorHalf([[0,12],[35,14],[55,33],[65,70],[64,104],[56,130],[36,143],[12,147],[0,148]]),9);
  add('Skull',S.cav,7.4,(x,y,px,d)=>{
    if(d<0.25){gOrg='Meninges';csf(x,y,px);return}
    if(d<1.2){gOrg='Dura mater';gLab='Dense connective tissue';fibro(x,y,px,0.8,301);return}
    gOrg='Skull';bone(x,y,px,mn(d-1.2,7.4-d),1.6,0.8)});
  // ---- body cavities (loose fat between organs) ----
  const cavFat=(x,y,px)=>{fatLob(x,y,px)};
  add('Mediastinum and pleural space',SP(mirrorHalf([[0,300],[46,307],[108,325],[134,362],[142,430],[141,500],[138,566],[60,551],[0,546]]),2),0,cavFat);
  add('Mesentery',SP(mirrorHalf([[0,548],[60,551],[137,568],[142,620],[143,690],[147,760],[151,820],[140,872],[100,902],[50,914],[0,916]]),2),0,cavFat);
  for(const o of ORG){const s=o.sh,e=mx(o.ext,0)+0.01;o.x0=s.bx0-e;o.y0=s.by0-e;o.x1=s.bx1+e;o.y1=s.by1+e}
})();

// ===== sampling =====
let cR=0,cG=0,cB=0;
const GL_R=247,GL_G=246,GL_B=249;
const tc=[];let tcN=0;
function cull(x0,y0,x1,y1){ // mm rect -> candidate organs
  tcN=0;for(let i=0;i<ORG.length;i++){const o=ORG[i];if(o.sex!==undefined&&o.sex!==gSex)continue;if(o.x1>=x0&&o.x0<=x1&&o.y1>=y0&&o.y0<=y1)tc[tcN++]=o}
}
function tissueAt(x,y,px,dB,scr){
  const X=x/1000,Y=y/1000;
  if(dB<-1.2){for(let i=0;i<tcN;i++){const o=tc[i];if(!o.scr!==!scr)continue;const d=sdf(o.sh,X,Y);if(d<o.ext){gOrg=o.name;gLab='';if(o.fn(x,y,px,d,o)!==false)return}}}
  gLab='';if(scr)scrotalWall(x,y,px,dB);else bodyWall(x,y,px,dB);
}
function sample(x,y,px){
  gX=x;gY=y;gP=px;oH=0;oE=0;oR=0;oK=0;oY=0;gOrg='Glass';gLab='';
  const X=x/1000,Y=y/1000,e=px/2000;let dB=sdf(S.body,X,Y),scr=false;
  if(gSex===1&&Y>912&&Y<996&&X>-32&&X<32){const ds=sdf(S.scrot,X,Y);if(ds<dB){dB=ds;scr=true}}
  if(dB>=e){cR=GL_R;cG=GL_G;cB=GL_B;return}
  tissueAt(x,y,px,dB<0?dB:0,scr);
  if(oH<0)oH=0;if(oE<0)oE=0;
  cR=250*exp(-(0.65*oH+0.045*oE+0.06*oR+oK+0.10*oY));
  cG=248*exp(-(0.70*oH+0.85*oE+0.82*oR+oK+0.35*oY));
  cB=250*exp(-(0.29*oH+0.47*oE+0.70*oR+oK+0.85*oY));
  if(dB>-e){const c=0.5-dB/(2*e);cR=GL_R+(cR-GL_R)*c;cG=GL_G+(cG-GL_G)*c;cB=GL_B+(cB-GL_B)*c}
}
// render a square tile: world origin (um), pixel size (um), n pixels per side, RGBA out
function renderTile(x0,y0,px,n,out){
  const m=px*0.5;cull((x0-m)/1000,(y0-m)/1000,(x0+n*px+m)/1000,(y0+n*px+m)/1000);
  const ss=px>250?2:1;let k=0;
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){
    if(ss===1){sample(x0+(i+0.5)*px,y0+(j+0.5)*px,px);out[k]=cR;out[k+1]=cG;out[k+2]=cB}
    else{let r=0,g=0,b=0;const q=px/ss;for(let b2=0;b2<ss;b2++)for(let a=0;a<ss;a++){sample(x0+i*px+(a+0.5)*q,y0+j*px+(b2+0.5)*q,q);r+=cR;g+=cG;b+=cB}
      out[k]=r/(ss*ss);out[k+1]=g/(ss*ss);out[k+2]=b/(ss*ss)}
    out[k+3]=255;k+=4}
}
function identify(x,y,px){cull(x/1000-1,y/1000-1,x/1000+1,y/1000+1);sample(x,y,px);return {organ:gOrg,part:gLab,rgb:[cR,cG,cB]}}
const API={renderTile,identify,setSex:function(v){gSex=v?1:0},W:{x0:-330,y0:-30,x1:330,y1:1790},organs:ORG.map(o=>({name:o.name,x0:o.x0,y0:o.y0,x1:o.x1,y1:o.y1}))};
